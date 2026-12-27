use rayon::prelude::*;

use crate::drainage::neighbours;
use crate::{Error, Raster, fill_sinks, multiple_flow_accumulation};

const GRAVITY: f64 = 9.80665;
// the depth of steady flow oblique to the grid is up to 1.1% off at 0.35 and 5.1% at 0.5
const COURANT_NUMBER: f64 = 0.35;

#[derive(Debug, Clone, Copy)]
pub struct Storm {
    pub rainfall_metres_per_second: f64,
    pub infiltration_metres_per_second: f64,
    pub duration_seconds: f64,
    pub manning_roughness: f64,
}

impl Storm {
    pub fn check(&self) -> Result<(), Error> {
        let positive = [
            ("rainfall", self.rainfall_metres_per_second),
            ("duration", self.duration_seconds),
            ("roughness", self.manning_roughness),
        ];
        for (name, value) in positive {
            if !(value.is_finite() && value > 0.0) {
                return Err(Error::InvalidInput(format!(
                    "runoff needs a positive {name}, got {value}"
                )));
            }
        }
        let infiltration = self.infiltration_metres_per_second;
        if !(infiltration.is_finite() && infiltration >= 0.0) {
            return Err(Error::InvalidInput(format!(
                "runoff needs an infiltration of zero or more, got {infiltration}"
            )));
        }
        Ok(())
    }
}

#[derive(Debug, Clone)]
pub struct Runoff {
    pub depth: Raster,
    pub discharge: Raster,
    pub discharge_per_metre: Raster,
    pub outflow_volume: f64,
    pub infiltration_volume: f64,
}

#[derive(Debug, Clone, Copy, Default)]
struct Face {
    // flows are per metre of face, positive to the east and to the south
    flow: f64,
    crossing_flow: f64,
    depth: f64,
    depth_cube_root: f64,
    surface_slope: f64,
}

impl Face {
    fn set_water(&mut self, depth: f64, surface_slope: f64) {
        self.depth = depth;
        self.depth_cube_root = depth.cbrt();
        self.surface_slope = surface_slope;
    }

    fn total_flow(&self) -> f64 {
        (self.flow * self.flow + self.crossing_flow * self.crossing_flow).sqrt()
    }

    fn celerity_squared(&self) -> f64 {
        if self.depth == 0.0 {
            return 0.0;
        }
        // the kinematic wave of manning's formula is 5/3 times as fast as the water
        let kinematic = 5.0 / 3.0 * self.flow / self.depth;
        (kinematic * kinematic).max(GRAVITY * self.depth)
    }

    fn flow_after(&self, roughness: f64, seconds: f64) -> f64 {
        if self.depth == 0.0 {
            return 0.0;
        }
        let acceleration = self.celerity_squared() * seconds;
        let friction = acceleration * roughness * roughness
            / (self.depth * self.depth * self.depth * self.depth_cube_root);
        let momentum = self.flow + acceleration * self.surface_slope;
        // a steady crossing flow has this momentum, any other value makes the steady flow depend on the time step
        let crossing_momentum = self.crossing_flow * (1.0 + friction * self.total_flow());
        let total_momentum = (momentum * momentum + crossing_momentum * crossing_momentum).sqrt();
        // root of friction * flow^2 + flow = total_momentum, divided by total_momentum
        momentum * 2.0 / (1.0 + (1.0 + 4.0 * friction * total_momentum).sqrt())
    }
}

struct Outlet {
    face: usize,
    cell: usize,
    outward: f64,
    ground_slope: f64,
}

impl Outlet {
    fn set_water(&self, face: &mut Face, depth: f64, cell_size: f64) {
        let slope = self.ground_slope.max(depth / cell_size);
        face.set_water(depth, self.outward * slope);
    }
}

struct Outlets {
    across_columns: Vec<Outlet>,
    across_rows: Vec<Outlet>,
}

// rayon takes longer to start a task on another thread than fewer cells take to compute
const CELLS_PER_TASK: usize = 4096;

struct Grid {
    width: usize,
    height: usize,
    cell_size: f64,
    // cells without an elevation are NaN
    ground: Vec<f64>,
}

impl Grid {
    fn over(dem: &Raster) -> Result<Grid, Error> {
        if dem.data().is_empty() {
            return Err(Error::InvalidInput("runoff needs a dem with cells".into()));
        }
        // a fill value not declared as nodata is a cliff that takes ever shorter time steps
        let on_earth = |value: f64| (-12_000.0..=9_000.0).contains(&value);
        if let Some(value) = dem
            .data()
            .iter()
            .copied()
            .filter(|&value| !dem.is_nodata(value))
            .find(|&value| !on_earth(value))
        {
            return Err(Error::InvalidInput(format!(
                "runoff needs elevations in metres, got {value}"
            )));
        }
        let ground = dem
            .data()
            .iter()
            .map(|&value| {
                if dem.is_nodata(value) {
                    f64::NAN
                } else {
                    value
                }
            })
            .collect();
        Ok(Grid {
            width: dem.width(),
            height: dem.height(),
            cell_size: dem.cell_size,
            ground,
        })
    }

    fn west_face(&self, row: usize, column: usize) -> usize {
        row * (self.width + 1) + column
    }

    fn north_face(&self, row: usize, column: usize) -> usize {
        row * self.width + column
    }

    fn faces_of<'a>(
        &self,
        across_columns: &'a [Face],
        across_rows: &'a [Face],
        row: usize,
        column: usize,
    ) -> [&'a Face; 4] {
        let west = self.west_face(row, column);
        let north = self.north_face(row, column);
        [
            &across_columns[west],
            &across_columns[west + 1],
            &across_rows[north],
            &across_rows[north + self.width],
        ]
    }

    fn rows_of<'a, T: Send>(
        &self,
        values: &'a mut [T],
        width: usize,
    ) -> impl IndexedParallelIterator<Item = (usize, &'a mut [T])> {
        values
            .par_chunks_mut(width)
            .enumerate()
            .with_min_len(CELLS_PER_TASK.div_ceil(self.width))
    }

    fn ground_at(&self, row: Option<usize>, column: Option<usize>) -> f64 {
        match (row, column) {
            (Some(row), Some(column)) if row < self.height && column < self.width => {
                self.ground[row * self.width + column]
            }
            _ => f64::NAN,
        }
    }

    fn outlets(&self) -> Outlets {
        let mut across_columns = Vec::new();
        let mut across_rows = Vec::new();
        for row in 0..self.height {
            for column in 0..self.width {
                let cell = row * self.width + column;
                let ground = self.ground[cell];
                if ground.is_nan() {
                    continue;
                }
                let west = self.ground_at(Some(row), column.checked_sub(1));
                let east = self.ground_at(Some(row), Some(column + 1));
                let north = self.ground_at(row.checked_sub(1), Some(column));
                let south = self.ground_at(Some(row + 1), Some(column));
                let outlet = |outside: f64, inside: f64, face, outward| {
                    // f64::max passes over a NaN
                    let fall = (inside - ground).max(0.0);
                    outside.is_nan().then_some(Outlet {
                        face,
                        cell,
                        outward,
                        ground_slope: fall / self.cell_size,
                    })
                };
                across_columns.extend(outlet(west, east, self.west_face(row, column), -1.0));
                across_columns.extend(outlet(east, west, self.west_face(row, column + 1), 1.0));
                across_rows.extend(outlet(north, south, self.north_face(row, column), -1.0));
                across_rows.extend(outlet(south, north, self.north_face(row + 1, column), 1.0));
            }
        }
        Outlets {
            across_columns,
            across_rows,
        }
    }

    fn steepest_slope(&self) -> f64 {
        let mut steepest: f64 = 0.0;
        for row in 0..self.height {
            for column in 0..self.width {
                let ground = self.ground[row * self.width + column];
                let east = self.ground_at(Some(row), Some(column + 1));
                let south = self.ground_at(Some(row + 1), Some(column));
                // f64::max passes over a NaN
                steepest = steepest
                    .max((east - ground).abs())
                    .max((south - ground).abs());
            }
        }
        steepest / self.cell_size
    }

    fn set_water_between(
        &self,
        face: &mut Face,
        depths: &[f64],
        cells: CellsAcross,
        crossing_flow_in: impl Fn(usize) -> f64,
    ) {
        let CellsAcross {
            before,
            from,
            to,
            after,
        } = cells;
        let (from_ground, to_ground) = (self.ground[from], self.ground[to]);
        let from_surface = from_ground + depths[from];
        let to_surface = to_ground + depths[to];
        let depth = from_surface.max(to_surface) - from_ground.max(to_ground);
        let slope = (from_surface - to_surface) / self.cell_size;
        if slope.is_nan() || depth <= 0.0 {
            face.set_water(0.0, 0.0);
            return;
        }
        let (upstream, donor, receiver) = if slope > 0.0 {
            (before, from, to)
        } else {
            (after, to, from)
        };
        let along_the_flow = [upstream, Some(donor), Some(receiver)];
        let depth_gain =
            gain_to_face(along_the_flow.map(|cell| cell.map_or(0.0, |cell| depths[cell])));
        // still water is level over sloping ground, so its depth changes from cell to cell with no flow
        let half_the_fall = 0.5 * (from_surface - to_surface).abs();
        let depth_gain = depth_gain.clamp(-half_the_fall, half_the_fall);
        face.set_water(depth * (1.0 + depth_gain / depths[donor]), slope);

        let velocities = along_the_flow.map(|cell| match cell {
            Some(cell) if depths[cell] > 0.0 => crossing_flow_in(cell) / depths[cell],
            _ => 0.0,
        });
        face.crossing_flow = (velocities[1] + gain_to_face(velocities)) * face.depth;
    }
}

fn gain_to_face([upstream, donor, receiver]: [f64; 3]) -> f64 {
    // van leer's minmod limiter, flow oblique to the grid spreads sideways without it
    let (behind, ahead) = (donor - upstream, receiver - donor);
    if behind * ahead > 0.0 {
        0.5 * behind.abs().min(ahead.abs()).copysign(ahead)
    } else {
        0.0
    }
}

#[derive(Clone, Copy)]
struct CellsAcross {
    before: Option<usize>,
    from: usize,
    to: usize,
    after: Option<usize>,
}

struct Water {
    depths: Vec<f64>,
    across_columns: Vec<Face>,
    across_rows: Vec<Face>,
    // the part of each cell's outflow that its water allows
    outflow_shares: Vec<f64>,
}

impl Water {
    fn none(grid: &Grid) -> Water {
        let (width, height) = (grid.width, grid.height);
        Water {
            depths: vec![0.0; width * height],
            across_columns: vec![Face::default(); (width + 1) * height],
            across_rows: vec![Face::default(); width * (height + 1)],
            outflow_shares: vec![1.0; width * height],
        }
    }

    fn measure_faces(&mut self, grid: &Grid, outlets: &Outlets) {
        let depths = &self.depths;
        let across_rows = &self.across_rows;
        let southward_flow_in =
            |cell: usize| 0.5 * (across_rows[cell].flow + across_rows[cell + grid.width].flow);
        let measure_across_columns = |(row, faces): (usize, &mut [Face])| {
            for (column, face) in faces.iter_mut().enumerate().take(grid.width).skip(1) {
                let cell = row * grid.width + column;
                let cells = CellsAcross {
                    before: (column > 1).then(|| cell - 2),
                    from: cell - 1,
                    to: cell,
                    after: (column + 1 < grid.width).then_some(cell + 1),
                };
                grid.set_water_between(face, depths, cells, southward_flow_in);
            }
        };
        grid.rows_of(&mut self.across_columns, grid.width + 1)
            .for_each(measure_across_columns);
        for outlet in &outlets.across_columns {
            let face = &mut self.across_columns[outlet.face];
            outlet.set_water(face, depths[outlet.cell], grid.cell_size);
            face.crossing_flow = southward_flow_in(outlet.cell);
        }

        let across_columns = &self.across_columns;
        let eastward_flow_in = |cell: usize| {
            let west = grid.west_face(cell / grid.width, cell % grid.width);
            0.5 * (across_columns[west].flow + across_columns[west + 1].flow)
        };
        let measure_across_rows = |(row, faces): (usize, &mut [Face])| {
            if row == 0 || row == grid.height {
                return;
            }
            for (column, face) in faces.iter_mut().enumerate() {
                let cell = row * grid.width + column;
                let cells = CellsAcross {
                    before: (row > 1).then(|| cell - 2 * grid.width),
                    from: cell - grid.width,
                    to: cell,
                    after: (row + 1 < grid.height).then_some(cell + grid.width),
                };
                grid.set_water_between(face, depths, cells, eastward_flow_in);
            }
        };
        grid.rows_of(&mut self.across_rows, grid.width)
            .for_each(measure_across_rows);
        for outlet in &outlets.across_rows {
            let face = &mut self.across_rows[outlet.face];
            outlet.set_water(face, depths[outlet.cell], grid.cell_size);
            face.crossing_flow = eastward_flow_in(outlet.cell);
        }
    }

    fn fastest_celerity(&self) -> f64 {
        self.across_columns
            .par_iter()
            .chain(&self.across_rows)
            .with_min_len(CELLS_PER_TASK)
            .map(Face::celerity_squared)
            .reduce(|| 0.0, f64::max)
            .sqrt()
    }

    fn accelerate(&mut self, roughness: f64, seconds: f64) {
        self.across_columns
            .par_iter_mut()
            .chain(&mut self.across_rows)
            .with_min_len(CELLS_PER_TASK)
            .for_each(|face| face.flow = face.flow_after(roughness, seconds));
    }

    fn keep_outflow_within_depth(&mut self, grid: &Grid, seconds: f64) {
        let (across_columns, across_rows) = (&self.across_columns, &self.across_rows);
        let depths = &self.depths;
        let share_out = |(row, shares): (usize, &mut [f64])| {
            let mut limited = false;
            for (column, share) in shares.iter_mut().enumerate() {
                let flows = grid
                    .faces_of(across_columns, across_rows, row, column)
                    .map(|face| face.flow);
                let leaving = outflow(flows) * seconds / grid.cell_size;
                let depth = depths[row * grid.width + column];
                let runs_dry = leaving > depth;
                *share = if runs_dry { depth / leaving } else { 1.0 };
                limited |= runs_dry;
            }
            limited
        };
        let any_limited = grid
            .rows_of(&mut self.outflow_shares, grid.width)
            .map(share_out)
            .reduce(|| false, |one, other| one | other);
        if !any_limited {
            return;
        }
        let shares = &self.outflow_shares;
        let settle = |face: &mut Face, before: Option<usize>, after: Option<usize>| {
            let donor = if face.flow > 0.0 { before } else { after };
            face.flow *= donor.map_or(1.0, |cell| shares[cell]);
        };
        let settle_across_columns = |(row, faces): (usize, &mut [Face])| {
            let first = row * grid.width;
            for (column, face) in faces.iter_mut().enumerate() {
                let west = column.checked_sub(1).map(|west| first + west);
                let east = (column < grid.width).then_some(first + column);
                settle(face, west, east);
            }
        };
        let settle_across_rows = |(row, faces): (usize, &mut [Face])| {
            for (column, face) in faces.iter_mut().enumerate() {
                let north = row.checked_sub(1).map(|north| north * grid.width + column);
                let south = (row < grid.height).then_some(row * grid.width + column);
                settle(face, north, south);
            }
        };
        grid.rows_of(&mut self.across_columns, grid.width + 1)
            .for_each(settle_across_columns);
        grid.rows_of(&mut self.across_rows, grid.width)
            .for_each(settle_across_rows);
    }

    fn move_water(&mut self, grid: &Grid, storm: &Storm, seconds: f64) -> f64 {
        let rainfall = storm.rainfall_metres_per_second * seconds;
        let infiltration = storm.infiltration_metres_per_second * seconds;
        let (across_columns, across_rows) = (&self.across_columns, &self.across_rows);
        let move_row = |(row, depths): (usize, &mut [f64])| {
            let mut infiltrated = 0.0;
            for (column, depth) in depths.iter_mut().enumerate() {
                if grid.ground[row * grid.width + column].is_nan() {
                    continue;
                }
                let [west, east, north, south] = grid
                    .faces_of(across_columns, across_rows, row, column)
                    .map(|face| face.flow);
                let gained = west - east + north - south;
                let wet = *depth + rainfall + gained * seconds / grid.cell_size;
                let absorbed = wet.min(infiltration);
                *depth = wet - absorbed;
                infiltrated += absorbed;
            }
            infiltrated
        };
        // rayon adds in an order that depends on the number of threads
        let infiltrated_by_row: Vec<f64> = grid
            .rows_of(&mut self.depths, grid.width)
            .map(move_row)
            .collect();
        infiltrated_by_row.iter().sum()
    }
}

fn outflow([west, east, north, south]: [f64; 4]) -> f64 {
    (-west).max(0.0) + east.max(0.0) + (-north).max(0.0) + south.max(0.0)
}

fn longest_step(grid: &Grid, storm: &Storm) -> f64 {
    // rain on dry ground grows in this time into a film whose waves cross COURANT_NUMBER cells
    let rainfall = storm.rainfall_metres_per_second;
    let reach = COURANT_NUMBER * grid.cell_size;
    let kinematic_speed = 5.0 / 3.0 * rainfall.powf(2.0 / 3.0) * grid.steepest_slope().sqrt()
        / storm.manning_roughness;
    let kinematic = (reach / kinematic_speed).powf(3.0 / 5.0);
    let gravity = (reach * reach / (GRAVITY * rainfall)).cbrt();
    kinematic.min(gravity)
}

struct StormEnd {
    water: Water,
    outflow_volume: f64,
    infiltrated_depth: f64,
}

fn water_after(grid: &Grid, storm: &Storm) -> StormEnd {
    let outlets = grid.outlets();
    let longest_step = longest_step(grid, storm);
    let roughness = storm.manning_roughness;
    let mut water = Water::none(grid);
    let mut outflow_volume = 0.0;
    let mut infiltrated_depth = 0.0;
    let mut remaining = storm.duration_seconds;
    while remaining > 0.0 {
        water.measure_faces(grid, &outlets);
        let stable_step = COURANT_NUMBER * grid.cell_size / water.fastest_celerity();
        let seconds = stable_step.min(longest_step).min(remaining);
        water.accelerate(roughness, seconds);
        water.keep_outflow_within_depth(grid, seconds);
        infiltrated_depth += water.move_water(grid, storm, seconds);
        let leaving = |outlets: &[Outlet], faces: &[Face]| -> f64 {
            outlets
                .iter()
                .map(|outlet| faces[outlet.face].flow.abs())
                .sum()
        };
        outflow_volume += (leaving(&outlets.across_columns, &water.across_columns)
            + leaving(&outlets.across_rows, &water.across_rows))
            * grid.cell_size
            * seconds;
        remaining -= seconds;
    }
    StormEnd {
        water,
        outflow_volume,
        infiltrated_depth,
    }
}

pub fn runoff(dem: &Raster, storm: &Storm) -> Result<Runoff, Error> {
    storm.check()?;
    let grid = Grid::over(dem)?;
    // rayon wakes a sleeping thread for each loop started outside its pool
    let StormEnd {
        water,
        outflow_volume,
        infiltrated_depth,
    } = rayon::scope(|_| water_after(&grid, storm));

    let (width, height, cell_size) = (grid.width, grid.height, grid.cell_size);
    let mut discharge = Raster::new(width, height, cell_size, dem.nodata);
    let mut discharge_per_metre = Raster::new(width, height, cell_size, dem.nodata);
    let mut depth = Raster::new(width, height, cell_size, dem.nodata);
    for row in 0..height {
        for column in 0..width {
            let cell = row * width + column;
            if grid.ground[cell].is_nan() {
                continue;
            }
            depth.set(row, column, water.depths[cell]);
            let flows = grid
                .faces_of(&water.across_columns, &water.across_rows, row, column)
                .map(|face| face.flow);
            discharge.set(row, column, outflow(flows) * cell_size);
            let [west, east, north, south] = flows;
            let (eastward, southward) = (0.5 * (west + east), 0.5 * (north + south));
            discharge_per_metre.set(row, column, eastward.hypot(southward));
        }
    }
    Ok(Runoff {
        depth,
        discharge,
        discharge_per_metre,
        outflow_volume,
        infiltration_volume: infiltrated_depth * cell_size * cell_size,
    })
}

pub fn estimated_runoff_cell_steps(dem: &Raster, storm: &Storm) -> Result<f64, Error> {
    storm.check()?;
    let grid = Grid::over(dem)?;
    let runoff_rate =
        (storm.rainfall_metres_per_second - storm.infiltration_metres_per_second).max(0.0);
    let filled = fill_sinks(dem);
    let cells_with_ground = || (0..grid.ground.len()).filter(|&cell| !grid.ground[cell].is_nan());
    let fill_depth = |cell: usize| filled.data()[cell] - grid.ground[cell];
    let deepest_depression = cells_with_ground().map(fill_depth).fold(0.0, f64::max);
    let fill_volume: f64 = cells_with_ground().map(fill_depth).sum();
    let runoff_volume = runoff_rate * storm.duration_seconds * cells_with_ground().count() as f64;
    // the water in a cone is as deep as the cube root of its volume
    let pond_depth = if runoff_volume < fill_volume {
        deepest_depression * (runoff_volume / fill_volume).cbrt()
    } else {
        deepest_depression
    };
    let pond_wave = (GRAVITY * pond_depth).sqrt();

    let upstream_cells = multiple_flow_accumulation(&filled);
    let steepest_descent = |cell: usize| {
        neighbours(&filled, cell)
            .filter(|&(other, _)| !grid.ground[other].is_nan())
            .map(|(other, distance)| (filled.data()[cell] - filled.data()[other]) / distance)
            .fold(0.0, f64::max)
    };
    let flow_wave = cells_with_ground()
        .map(|cell| {
            let flow = runoff_rate * (upstream_cells.data()[cell] + 1.0) * grid.cell_size;
            // the kinematic wave of manning's formula by flow in place of depth
            5.0 / 3.0 * flow.powf(0.4) * steepest_descent(cell).powf(0.3)
                / storm.manning_roughness.powf(0.6)
        })
        .fold(0.0, f64::max);
    let steps_at_wave_speed =
        storm.duration_seconds * pond_wave.max(flow_wave) / (COURANT_NUMBER * grid.cell_size);
    let fewest_steps = storm.duration_seconds / longest_step(&grid, storm);
    Ok(grid.ground.len() as f64 * steps_at_wave_speed.max(fewest_steps))
}

#[cfg(test)]
mod tests {
    use super::*;

    const NODATA: f64 = -9999.0;

    fn dem(
        columns: usize,
        rows: usize,
        cell_size: f64,
        ground: impl Fn(usize, usize) -> f64,
    ) -> Raster {
        let values = (0..rows * columns)
            .map(|cell| ground(cell % columns, cell / columns))
            .collect();
        Raster::from_vec(columns, rows, values, cell_size, NODATA).unwrap()
    }

    fn storm(duration_seconds: f64) -> Storm {
        Storm {
            rainfall_metres_per_second: 1e-5,
            infiltration_metres_per_second: 0.0,
            duration_seconds,
            manning_roughness: 0.05,
        }
    }

    #[test]
    fn a_tilted_plane_has_the_kinematic_wave_depth_in_every_direction() {
        let (side, cell_size, slope, duration) = (120, 10.0, 0.02, 2500.0);
        for (east, south) in [(1.0_f64, 0.0), (1.0, 1.0), (2.0, 1.0)] {
            let length = east.hypot(south);
            let (east, south) = (east / length, south / length);
            let plane = dem(side, side, cell_size, |column, row| {
                500.0 - slope * cell_size * (east * column as f64 + south * row as f64)
            });
            let storm = storm(duration);
            let depth = runoff(&plane, &storm).unwrap().depth;
            let rained = storm.rainfall_metres_per_second * duration;
            for column in (5..side - 10).step_by(5) {
                // the flow line through this cell starts at the west edge
                let row = side / 2 + column / 2;
                let distance = (column as f64 + 0.5) * cell_size / east;
                let steady =
                    (storm.rainfall_metres_per_second * distance * storm.manning_roughness
                        / slope.sqrt())
                    .powf(0.6);
                let near_the_front = (steady / rained - 1.0).abs() < 0.2;
                if near_the_front {
                    continue;
                }
                let expected = steady.min(rained);
                let got = depth.get(row, column).unwrap();
                assert!(
                    (got / expected - 1.0).abs() < 0.03,
                    "direction {east} {south}, column {column}: {got} is not {expected}"
                );
            }
        }
    }

    #[test]
    fn fast_flow_on_smooth_steep_ground_forms_no_waves() {
        let (rainfall, roughness, slope) = (1e-4, 0.02, 0.1);
        let plane = dem(300, 41, 1.0, |column, _| 100.0 - slope * column as f64);
        let cloudburst = Storm {
            rainfall_metres_per_second: rainfall,
            manning_roughness: roughness,
            ..storm(900.0)
        };
        let depth = runoff(&plane, &cloudburst).unwrap().depth;
        for column in 10..290 {
            let distance = column as f64 + 0.5;
            let expected = (rainfall * distance * roughness / slope.sqrt()).powf(0.6);
            let got = depth.get(20, column).unwrap();
            assert!(
                (got / expected - 1.0).abs() < 0.02,
                "column {column}: {got} is not {expected}"
            );
        }
    }

    #[test]
    fn fast_flow_oblique_to_the_grid_forms_no_ripples() {
        let side = 80;
        for (east, south, slope, roughness, cell_size, rainfall) in [
            (1.0_f64, 1.0, 0.3, 0.1, 10.0, 1e-5),
            (10.0, 9.0, 0.1, 0.03, 1.0, 3e-5),
            (3.0, 2.0, 1.5, 0.1, 10.0, 5e-6),
        ] {
            let length = east.hypot(south);
            let (east, south) = (east / length, south / length);
            let centre = |cell: usize| (cell as f64 + 0.5) * cell_size;
            let plane = dem(side, side, cell_size, |column, row| {
                1000.0 - slope * (east * centre(column) + south * centre(row))
            });
            let steady =
                |distance: f64| (rainfall * distance * roughness / f64::sqrt(slope)).powf(0.6);
            let deepest = steady(centre(side) * 2_f64.sqrt());
            let downpour = Storm {
                rainfall_metres_per_second: rainfall,
                manning_roughness: roughness,
                ..storm(2.2 * deepest / rainfall)
            };
            let depth = runoff(&plane, &downpour).unwrap().depth;
            for row in 8..side - 8 {
                for column in 8..side - 8 {
                    let from_corner = (centre(column) * south - centre(row) * east).abs();
                    // the flow from the corner between the two upper edges has a kink
                    if from_corner < 5.0 * cell_size {
                        continue;
                    }
                    let expected = steady((centre(column) / east).min(centre(row) / south));
                    let got = depth.get(row, column).unwrap();
                    assert!(
                        (got / expected - 1.0).abs() < 0.01,
                        "slope {slope}, row {row}, column {column}: {got} is not {expected}"
                    );
                }
            }
        }
    }

    #[test]
    fn discharge_per_metre_on_a_plane_is_the_rain_on_the_flow_line_above() {
        let (side, cell_size) = (40, 10.0);
        for (east, south) in [(1.0_f64, 0.0), (2.0, 1.0), (1.0, 1.0)] {
            let length = east.hypot(south);
            let (east, south) = (east / length, south / length);
            let plane = dem(side, side, cell_size, |column, row| {
                500.0 - 0.1 * cell_size * (east * column as f64 + south * row as f64)
            });
            let rain = storm(3600.0);
            let per_metre = runoff(&plane, &rain).unwrap().discharge_per_metre;
            for column in 6..side - 6 {
                // the flow line through this cell starts at the west edge
                let row = side / 2 + column / 2;
                let distance = (column as f64 + 0.5) * cell_size / east;
                let expected = rain.rainfall_metres_per_second * distance;
                let got = per_metre.get(row, column).unwrap();
                assert!(
                    (got / expected - 1.0).abs() < 0.02,
                    "direction {east} {south}, column {column}: {got} is not {expected}"
                );
            }
        }
    }

    #[test]
    fn discharge_per_metre_added_over_a_channel_is_the_rain_upstream() {
        let (cell_size, hillside, channel, fall_along, fall_across) =
            (10.0, 100.0, 20.0, 0.02, 0.05);
        let length = 400.0;
        let side = 45;
        let rain = storm(3600.0);
        for degrees in [0.0_f64, 27.0, 45.0] {
            let (sine, cosine) = degrees.to_radians().sin_cos();
            let along_and_from_axis = |column: usize, row: usize| {
                let middle = 0.5 * side as f64;
                let east = (column as f64 + 0.5 - middle) * cell_size;
                let south = (row as f64 + 0.5 - middle) * cell_size;
                (
                    east * sine + south * cosine + 0.5 * length,
                    (east * cosine - south * sine).abs(),
                )
            };
            let valley = dem(side, side, cell_size, |column, row| {
                let (along, from_axis) = along_and_from_axis(column, row);
                if !(0.0..length).contains(&along) || from_axis > hillside + 0.5 * channel {
                    return NODATA;
                }
                let above_channel = fall_across * (from_axis - 0.5 * channel).max(0.0);
                100.0 + above_channel - fall_along * along
            });
            let per_metre = runoff(&valley, &rain).unwrap().discharge_per_metre;
            let rows = side / 2..side / 2 + 10;
            let mut added = 0.0;
            for row in rows.clone() {
                for column in 0..side {
                    let (_, from_axis) = along_and_from_axis(column, row);
                    if from_axis < 0.5 * channel + cell_size {
                        added += per_metre.get(row, column).unwrap() * cell_size * cell_size;
                    }
                }
            }
            let piece = rows.len() as f64 * cell_size / cosine;
            let got = added / piece;
            let middle_row = 0.5 * (rows.start + rows.end) as f64;
            let along = 0.5 * length + (middle_row - 0.5 * side as f64) * cell_size / cosine;
            // flow lines that start at the north border and not at the ridge end above this point
            let ridge_reached = hillside * fall_along / fall_across;
            let area = 2.0 * hillside * (along - 0.5 * ridge_reached) + along * channel;
            let expected = rain.rainfall_metres_per_second * area;
            assert!(
                (got / expected - 1.0).abs() < 0.1,
                "{degrees} degrees: {got} is not {expected}"
            );
        }
    }

    fn gullies(column: usize, row: usize) -> f64 {
        let (x, y) = (column as f64, row as f64);
        900.0 - 4.0 * y + 8.0 * (std::f64::consts::TAU * (x + 0.25 * y) / 12.0).cos()
    }

    #[test]
    fn steady_discharge_is_the_same_whenever_the_storm_ends() {
        let ground = dem(40, 40, 10.0, gullies);
        let steady = runoff(&ground, &storm(3600.0)).unwrap().discharge;
        for seconds in [0.4, 0.9, 1.7] {
            let later = runoff(&ground, &storm(3600.0 + seconds)).unwrap().discharge;
            for (cell, (before, after)) in steady.data().iter().zip(later.data()).enumerate() {
                assert!(
                    (after / before - 1.0).abs() < 1e-4,
                    "cell {cell}: {before} became {after} in {seconds} s"
                );
            }
        }
    }

    #[test]
    fn water_leaves_at_each_border_at_the_rate_of_the_rain() {
        let (side, slope) = (30, 0.02);
        let last = side - 1;
        let rain = storm(3600.0);
        type Turn = fn(usize, usize, usize) -> (usize, usize);
        let borders: [(&str, Turn); 4] = [
            ("east", |_, down, along| (down, along)),
            ("west", |last, down, along| (last - down, along)),
            ("south", |_, down, along| (along, down)),
            ("north", |last, down, along| (along, last - down)),
        ];
        for (border, turn) in borders {
            let mut ground = dem(side, side, 10.0, |_, _| 0.0);
            for down in 0..side {
                for along in 0..side {
                    let (column, row) = turn(last, down, along);
                    ground.set(row, column, 100.0 - slope * 10.0 * down as f64);
                }
            }
            let result = runoff(&ground, &rain).unwrap();
            let (column, row) = turn(last, last, side / 2);
            let length = side as f64 * 10.0;
            let flow = rain.rainfall_metres_per_second * length;
            let discharge = result.discharge.get(row, column).unwrap();
            assert!(
                (discharge / (flow * 10.0) - 1.0).abs() < 0.01,
                "{border}: {discharge} is not {}",
                flow * 10.0
            );
            let expected = (flow * rain.manning_roughness / slope.sqrt()).powf(0.6);
            let depth = result.depth.get(row, column).unwrap();
            assert!(
                (depth / expected - 1.0).abs() < 0.02,
                "{border}: {depth} is not {expected}"
            );
        }
    }

    #[test]
    fn swapping_rows_and_columns_of_the_ground_swaps_them_in_the_answer() {
        let rain = storm(600.0);
        let depth = runoff(&dem(40, 30, 10.0, gullies), &rain).unwrap().depth;
        let swapped = dem(30, 40, 10.0, |column, row| gullies(row, column));
        let swapped_depth = runoff(&swapped, &rain).unwrap().depth;
        for row in 0..30 {
            for column in 0..40 {
                let before = depth.get(row, column).unwrap();
                let after = swapped_depth.get(column, row).unwrap();
                assert!((after / before - 1.0).abs() < 1e-6, "{before} and {after}");
            }
        }
    }

    #[test]
    fn a_wave_crosses_a_basin_at_the_speed_of_gravity_waves() {
        let (length, seconds) = (100, 0.1);
        let water_level = |column: usize| {
            10.0 + 0.001 * (std::f64::consts::PI * (column as f64 - 0.5) / length as f64).cos()
        };
        let is_wall = |cell: usize| {
            let (column, row) = (cell % (length + 2), cell / (length + 2));
            column == 0 || column == length + 1 || row != 1
        };
        let cells = 3 * (length + 2);
        let grid = Grid {
            width: length + 2,
            height: 3,
            cell_size: 1.0,
            ground: (0..cells)
                .map(|cell| if is_wall(cell) { 20.0 } else { 9.0 })
                .collect(),
        };
        let mut water = Water::none(&grid);
        for cell in (0..cells).filter(|&cell| !is_wall(cell)) {
            water.depths[cell] = water_level(cell % (length + 2)) - 9.0;
        }
        let dry = Storm {
            rainfall_metres_per_second: 0.0,
            ..storm(1.0)
        };
        let outlets = grid.outlets();
        let west_end = length + 3;
        let mut steps = 0;
        while water.depths[west_end] > 1.0 {
            water.measure_faces(&grid, &outlets);
            water.accelerate(0.01, seconds);
            water.keep_outflow_within_depth(&grid, seconds);
            water.move_water(&grid, &dry, seconds);
            steps += 1;
        }
        // a quarter of the period of a standing wave half as long as the basin
        let expected = length as f64 / (2.0 * 9.80665_f64.sqrt());
        let got = f64::from(steps) * seconds;
        assert!(
            (got / expected - 1.0).abs() < 0.01,
            "{got} is not {expected}"
        );
    }

    fn on_threads<T: Send>(threads: usize, run: impl FnOnce() -> T + Send) -> T {
        let pool = rayon::ThreadPoolBuilder::new()
            .num_threads(threads)
            .build()
            .unwrap();
        pool.install(run)
    }

    #[test]
    fn the_answer_has_the_same_bits_on_any_number_of_threads() {
        let hole =
            |column: usize, row: usize| (60..70).contains(&column) && (40..50).contains(&row);
        let pits = dem(170, 130, 2.0, |column, row| {
            if hole(column, row) {
                return NODATA;
            }
            let (x, y) = (column as f64, row as f64);
            300.0 - 0.2 * x + 5.0 * (x * 12.9898 + y * 78.233).sin()
        });
        let absorbing = Storm {
            infiltration_metres_per_second: 4e-6,
            ..storm(300.0)
        };
        let bits_on = |threads: usize| {
            let result = on_threads(threads, || runoff(&pits, &absorbing)).unwrap();
            let volumes = [result.outflow_volume, result.infiltration_volume];
            let rasters = [result.depth, result.discharge, result.discharge_per_metre];
            let cells = rasters.iter().flat_map(|raster| raster.data()).copied();
            cells.chain(volumes).map(f64::to_bits).collect::<Vec<u64>>()
        };
        let one_thread = bits_on(1);
        for threads in [3, 8, 13] {
            assert!(bits_on(threads) == one_thread, "{threads} threads");
        }
    }

    #[test]
    fn the_infiltration_of_a_step_has_the_same_bits_on_any_number_of_threads() {
        let level = dem(170, 130, 2.0, |_, _| 5.0);
        let grid = Grid::over(&level).unwrap();
        let puddles = |cell: usize| 0.01 * (1.0 + (cell as f64 * 12.9898).sin());
        let absorbing = Storm {
            infiltration_metres_per_second: 1.0,
            ..storm(1.0)
        };
        let infiltrated_on = |threads: usize| {
            let mut water = Water {
                depths: (0..170 * 130).map(puddles).collect(),
                ..Water::none(&grid)
            };
            on_threads(threads, || water.move_water(&grid, &absorbing, 1.0))
        };
        let one_thread = infiltrated_on(1);
        for threads in [3, 8, 13] {
            assert_eq!(infiltrated_on(threads), one_thread, "{threads} threads");
        }
    }

    #[test]
    fn rain_equals_what_is_stored_absorbed_and_drained() {
        let hole = |column: usize, row: usize| (18..21).contains(&column) && row == 9;
        let hills = dem(40, 30, 5.0, |column, row| {
            if hole(column, row) {
                return NODATA;
            }
            let (x, y) = (column as f64, row as f64);
            20.0 + 4.0 * (0.7 * x).sin() * (0.5 * y).cos() + 0.1 * x + 3.0 * (x * y).sin()
        });
        let storm = Storm {
            infiltration_metres_per_second: 4e-6,
            ..storm(1800.0)
        };
        let result = runoff(&hills, &storm).unwrap();
        let cells = (40 * 30 - 3) as f64;
        let wet = |value: &&f64| !hills.is_nodata(**value);
        assert_eq!(result.depth.data().iter().filter(wet).count(), 40 * 30 - 3);
        let stored = result.depth.data().iter().filter(wet).sum::<f64>() * 25.0;
        let rain = storm.rainfall_metres_per_second * storm.duration_seconds * cells * 25.0;
        for volume in [stored, result.infiltration_volume, result.outflow_volume] {
            assert!(volume > 0.02 * rain, "{volume} of {rain}");
        }
        let balance = rain - stored - result.infiltration_volume - result.outflow_volume;
        assert!((balance / rain).abs() < 1e-10, "{balance} of {rain}");
        assert!(result.depth.data().iter().filter(wet).all(|&d| d >= 0.0));
    }

    #[test]
    fn level_water_in_a_bowl_stays_at_rest() {
        let bowl = dem(21, 21, 2.0, |column, row| {
            let (x, y) = (column as f64 - 10.0, row as f64 - 10.0);
            3000.0 + 0.05 * (x * x + y * y)
        });
        let grid = Grid {
            width: 21,
            height: 21,
            cell_size: 2.0,
            ground: bowl.data().to_vec(),
        };
        let depths: Vec<f64> = grid.ground.iter().map(|z| (3002.0 - z).max(0.0)).collect();
        let mut water = Water {
            depths: depths.clone(),
            ..Water::none(&grid)
        };
        let outlets = grid.outlets();
        let dry = Storm {
            rainfall_metres_per_second: 0.0,
            ..storm(1.0)
        };
        for _ in 0..1000 {
            water.measure_faces(&grid, &outlets);
            water.accelerate(0.01, 0.2);
            water.keep_outflow_within_depth(&grid, 0.2);
            water.move_water(&grid, &dry, 0.2);
        }
        for (before, after) in depths.iter().zip(&water.depths) {
            assert!((before - after).abs() < 1e-9, "{before} became {after}");
        }
    }

    #[test]
    fn water_ponds_behind_a_wall_up_to_its_crest() {
        let (wall_column, wall_height) = (40, 0.3);
        let (columns, rows) = (60, 9);
        // side walls keep the water in the channel
        let channel = dem(columns, rows, 1.0, |column, row| {
            let floor = 10.0 - 0.02 * column as f64;
            if row == 0 || row == rows - 1 {
                20.0
            } else if column == wall_column {
                floor + wall_height
            } else {
                floor
            }
        });
        let result = runoff(&channel, &storm(5.0 * 3600.0)).unwrap();
        let surface =
            |column: usize| channel.get(4, column).unwrap() + result.depth.get(4, column).unwrap();
        let crest = channel.get(4, wall_column).unwrap();
        assert!(surface(wall_column - 1) >= crest);
        assert!(surface(wall_column - 1) < crest + 0.02);
        assert!((surface(wall_column - 1) - surface(wall_column - 10)).abs() < 1e-3);
        assert!(result.depth.get(4, wall_column + 5).unwrap() < 0.02);

        // the water crossing a column at the end of the storm is the rain on the nine rows west of it
        let crossing: f64 = (1..rows - 1)
            .map(|row| result.discharge.get(row, 50).unwrap())
            .sum();
        let rain_to_the_west = 1e-5 * (51 * rows) as f64;
        assert!(
            (crossing / rain_to_the_west - 1.0).abs() < 0.03,
            "{crossing} is not {rain_to_the_west}"
        );
    }

    #[test]
    fn a_pond_flows_over_its_shore_by_mannings_formula() {
        let (crest_column, columns, rows) = (20, 30, 5);
        let pond = dem(columns, rows, 1.0, |column, row| {
            if row == 0 || row == rows - 1 {
                return 20.0;
            }
            let hillside = 12.0 + (10.0 - column as f64);
            let shore = 10.0 - 0.2 * column.abs_diff(crest_column) as f64;
            if column < 10 { hillside } else { shore }
        });
        let cloudburst = Storm {
            rainfall_metres_per_second: 1e-3,
            ..storm(1800.0)
        };
        let depth = runoff(&pond, &cloudburst).unwrap().depth;
        let surface = |column: usize| pond.get(2, column).unwrap() + depth.get(2, column).unwrap();
        let over_crest = surface(crest_column - 1) - 10.0;
        let fall = surface(crest_column - 1) - surface(crest_column);
        let flow = over_crest.powf(5.0 / 3.0) * fall.sqrt() / cloudburst.manning_roughness;
        let rain_behind = 1e-3 * (crest_column * rows) as f64 / (rows - 2) as f64;
        assert!(
            (flow / rain_behind - 1.0).abs() < 0.1,
            "{flow} is not {rain_behind}"
        );
    }

    #[test]
    fn hillsides_drain_into_a_channel_at_the_rate_of_the_rain() {
        let (cell_size, channel_column, hillside, fall_along, fall_across) =
            (20.0, 20, 400.0, 0.02, 0.05);
        let valley = dem(41, 30, cell_size, |column, row| {
            let from_channel = column.abs_diff(channel_column) as f64;
            100.0 + cell_size * (fall_across * from_channel - fall_along * row as f64)
        });
        let rain = storm(5400.0);
        let depth = runoff(&valley, &rain).unwrap().depth;
        for row in [10, 15, 20] {
            let along = (row as f64 + 0.5) * cell_size;
            // hillside flow lines that start at the north border and not at the ridge end above this point
            let ridge_reached = hillside * fall_along / fall_across;
            let hillside_area = hillside * (along - 0.5 * ridge_reached);
            let area = 2.0 * hillside_area + along * cell_size;
            let flow = rain.rainfall_metres_per_second * area / cell_size;
            let expected = (flow * rain.manning_roughness / fall_along.sqrt()).powf(0.6);
            let got = depth.get(row, channel_column).unwrap();
            assert!(
                (got / expected - 1.0).abs() < 0.04,
                "row {row}: {got} is not {expected}"
            );
        }
    }

    #[test]
    fn a_cell_gives_its_neighbours_no_more_water_than_it_has() {
        let grid = Grid {
            width: 3,
            height: 1,
            cell_size: 1.0,
            ground: vec![0.0; 3],
        };
        let mut water = Water {
            depths: vec![0.0, 0.01, 0.0],
            ..Water::none(&grid)
        };
        water.across_columns[1].flow = -0.03;
        water.across_columns[2].flow = 0.01;
        let dry = Storm {
            rainfall_metres_per_second: 0.0,
            ..storm(1.0)
        };
        water.keep_outflow_within_depth(&grid, 1.0);
        water.move_water(&grid, &dry, 1.0);
        for (got, expected) in water.depths.iter().zip([0.0075, 0.0, 0.0025]) {
            assert!((got - expected).abs() < 1e-15, "{got} is not {expected}");
        }
    }

    #[test]
    fn ground_that_absorbs_more_than_the_rain_stays_dry() {
        let plane = dem(8, 8, 1.0, |column, _| 5.0 - 0.1 * column as f64);
        let absorbing = Storm {
            infiltration_metres_per_second: 1.1e-5,
            ..storm(600.0)
        };
        let result = runoff(&plane, &absorbing).unwrap();
        assert!(result.depth.data().iter().all(|&depth| depth == 0.0));
        assert_eq!(result.outflow_volume, 0.0);
    }

    #[test]
    fn cell_steps_are_estimated_from_the_fastest_wave() {
        let rain = storm(600.0);
        let steps_at =
            |speed: f64, cells: usize| cells as f64 * 600.0 * speed / (COURANT_NUMBER * 5.0);
        let plane = dem(60, 40, 5.0, |column, _| 100.0 - 0.1 * 5.0 * column as f64);
        // manning's velocity where the rain on sixty columns leaves the plane
        let flow = 1e-5_f64 * 60.0 * 5.0;
        let velocity = flow.powf(0.4) * 0.1_f64.powf(0.3) / 0.05_f64.powf(0.6);
        let expected = steps_at(5.0 / 3.0 * velocity, 60 * 40);
        let got = estimated_runoff_cell_steps(&plane, &rain).unwrap();
        assert!(
            (got / expected - 1.0).abs() < 0.05,
            "{got} is not {expected}"
        );

        let basin = |deepest: f64| {
            dem(21, 21, 5.0, move |column, row| {
                let from_centre = column.abs_diff(10).max(row.abs_diff(10)) as f64;
                100.0 - deepest * (1.0 - from_centre / 10.0)
            })
        };
        // the rain fills the first basin, and the second one to the cube root of its share of the volume
        let rained = 1e-5 * 600.0 * 441.0;
        let fill: f64 = (1..10)
            .map(|ring| 8.0 * ring as f64 * (1.0 - ring as f64 / 10.0))
            .sum();
        for (deepest, pond) in [
            (0.01, 0.01),
            (5.0, 5.0 * (rained / (5.0 * (fill + 1.0))).cbrt()),
        ] {
            let expected = steps_at((GRAVITY * pond).sqrt(), 441);
            let got = estimated_runoff_cell_steps(&basin(deepest), &rain).unwrap();
            assert!(
                (got / expected - 1.0).abs() < 0.05,
                "{got} is not {expected}"
            );
        }
    }

    #[test]
    fn a_fill_value_not_declared_as_nodata_is_refused() {
        let filled = dem(
            3,
            3,
            1.0,
            |column, _| if column == 1 { -32767.0 } else { 5.0 },
        );
        let error = runoff(&filled, &storm(600.0)).unwrap_err();
        assert!(error.to_string().contains("-32767"), "{error}");
    }

    #[test]
    fn a_storm_with_an_impossible_value_is_refused_by_name() {
        let smooth = Storm {
            manning_roughness: 0.0,
            ..storm(600.0)
        };
        let springs = Storm {
            infiltration_metres_per_second: -1e-6,
            ..storm(600.0)
        };
        for (refused, name) in [(smooth, "roughness"), (springs, "infiltration")] {
            let error = runoff(&dem(3, 3, 1.0, |_, _| 0.0), &refused).unwrap_err();
            assert!(error.to_string().contains(name), "{error}");
        }
    }
}
