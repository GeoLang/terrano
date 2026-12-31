use rayon::prelude::*;

use crate::multigrid::{SparseMatrix, solve};
use crate::{Error, Raster};

#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum AquiferKind {
    // the water fills the layer up to its level
    Unconfined,
    // the water fills the whole layer under a cover that lets none through
    Confined,
}

#[derive(Debug, Clone, Copy)]
pub struct Aquifer<'a> {
    // heights in metres, speeds in metres a day
    pub kind: AquiferKind,
    pub top: &'a Raster,
    pub bottom: &'a Raster,
    pub conductivity: &'a Raster,
    pub recharge: &'a Raster,
    // of rivers and lakes, nodata elsewhere
    pub fixed_levels: &'a Raster,
}

#[derive(Debug, Clone, Copy, PartialEq)]
pub struct Well {
    pub row: usize,
    pub column: usize,
    // below zero where water is put into the ground
    pub pumped_cubic_metres_per_day: f64,
}

#[derive(Debug, Clone, Copy)]
pub struct PumpingTime<'a> {
    pub days: f64,
    // the volume a cubic metre of ground gives off, or in a confined layer a square metre of it, for a fall of one metre
    pub storage: &'a Raster,
}

#[derive(Debug, Clone, Copy, Default, PartialEq)]
pub struct WaterBudget {
    // all in cubic metres a day
    pub recharge: f64,
    pub from_fixed_levels: f64,
    pub to_fixed_levels: f64,
    pub springs: f64,
    pub pumped: f64,
    pub put_in_by_wells: f64,
    // below zero where the level rises
    pub from_storage: f64,
    // a difference that comes from the digits of the levels alone
    pub rounding: f64,
}

impl WaterBudget {
    pub fn inflow(&self) -> f64 {
        self.recharge + self.from_fixed_levels + self.put_in_by_wells + self.from_storage.max(0.0)
    }

    pub fn outflow(&self) -> f64 {
        self.to_fixed_levels + self.springs + self.pumped + (-self.from_storage).max(0.0)
    }

    pub fn error_share(&self) -> f64 {
        let difference = (self.inflow() - self.outflow()).abs();
        if difference <= self.rounding {
            return 0.0;
        }
        difference / (0.5 * (self.inflow() + self.outflow()))
    }
}

#[derive(Debug, Clone)]
pub struct Groundwater {
    pub level: Raster,
    // the fall of the level since the pumping started
    pub drawdown: Option<Raster>,
    pub budget: WaterBudget,
    pub cells: CellCounts,
    pub flow: GroundwaterFlow,
}

#[derive(Debug, Clone, Copy, Default, PartialEq, Eq)]
pub struct CellCounts {
    pub with_level: usize,
    pub with_spring: usize,
    pub dry: usize,
    pub confined_below_top: usize,
    // no way through the ground to a fixed level
    pub cut_off: usize,
    // of rivers and lakes
    pub fixed_above_ground: usize,
    pub fixed_below_bottom: usize,
}

#[derive(Debug, Clone)]
pub struct GroundwaterFlow {
    // between cells, in cubic metres a day
    pub(crate) width: usize,
    // metres
    pub(crate) cell_size: f64,
    // from each cell to the next one to the east and to the south
    pub(crate) east: Vec<f64>,
    pub(crate) south: Vec<f64>,
    pub(crate) springs: Vec<f64>,
    pub(crate) pumped: Vec<f64>,
    // metres of ground filled with water
    pub(crate) depths: Vec<f64>,
    // ground with a level, outside rivers and lakes
    pub(crate) is_free: Vec<bool>,
}

#[derive(Debug, Clone, Copy, PartialEq, Eq)]
enum Cell {
    Outside,
    Free,
    Fixed,
}

// metres
const DRY_DEPTH: f64 = 0.01;
const LARGEST_BALANCE_ERROR_SHARE: f64 = 1e-3;

struct Ground<'a> {
    aquifer: Aquifer<'a>,
    width: usize,
    cells: Vec<Cell>,
    square_metres: f64,
    wells: Vec<WellCell>,
    // cubic metres a day from recharge and wells
    inflow: Vec<f64>,
}

struct WellCell {
    cell: usize,
    pumped: f64,
}

#[derive(Clone, Copy, Default)]
struct FaceFlow {
    // cubic metres a day out of the cell
    out: f64,
    by_level: f64,
    by_other_level: f64,
}

impl Ground<'_> {
    fn neighbours(&self, cell: usize) -> impl Iterator<Item = usize> {
        let (row, column) = (cell / self.width, cell % self.width);
        let candidates = [
            (row > 0).then(|| cell - self.width),
            (column > 0).then(|| cell - 1),
            (column + 1 < self.width).then_some(cell + 1),
            (cell + self.width < self.cells.len()).then_some(cell + self.width),
        ];
        let inside = |other: &usize| self.cells[*other] != Cell::Outside;
        candidates.into_iter().flatten().filter(inside)
    }

    fn bottom(&self, cell: usize) -> f64 {
        self.aquifer.bottom.data()[cell]
    }

    fn top(&self, cell: usize) -> f64 {
        self.aquifer.top.data()[cell]
    }

    fn conductivity_between(&self, cell: usize, other: usize) -> f64 {
        let conductivity = self.aquifer.conductivity.data();
        harmonic_mean(conductivity[cell], conductivity[other])
    }

    fn transmissivity_between(&self, cell: usize, other: usize) -> f64 {
        let of = |cell: usize| {
            self.aquifer.conductivity.data()[cell] * (self.top(cell) - self.bottom(cell))
        };
        harmonic_mean(of(cell), of(other))
    }

    fn flow_to(&self, cell: usize, other: usize, levels: &[f64]) -> FaceFlow {
        match self.aquifer.kind {
            AquiferKind::Confined => {
                let transmissivity = self.transmissivity_between(cell, other);
                FaceFlow {
                    out: transmissivity * (levels[cell] - levels[other]),
                    by_level: transmissivity,
                    by_other_level: -transmissivity,
                }
            }
            AquiferKind::Unconfined => {
                let conductivity = self.conductivity_between(cell, other);
                let is_downhill = levels[cell] >= levels[other];
                let (from, to) = if is_downhill {
                    (cell, other)
                } else {
                    (other, cell)
                };
                let flow = unconfined_flow(
                    WaterColumn {
                        level: levels[from],
                        bottom: self.bottom(from),
                    },
                    WaterColumn {
                        level: levels[to],
                        bottom: self.bottom(to),
                    },
                );
                match is_downhill {
                    true => FaceFlow {
                        out: conductivity * flow.out,
                        by_level: conductivity * flow.by_level,
                        by_other_level: conductivity * flow.by_other_level,
                    },
                    false => FaceFlow {
                        out: -conductivity * flow.out,
                        by_level: -conductivity * flow.by_other_level,
                        by_other_level: -conductivity * flow.by_level,
                    },
                }
            }
        }
    }

    fn springs_reach(&self, cell: usize, level: f64) -> bool {
        self.aquifer.kind == AquiferKind::Unconfined && level >= self.top(cell)
    }

    fn outflow_to_free_cells(&self, cell: usize, levels: &[f64]) -> f64 {
        self.neighbours(cell)
            .filter(|other| self.cells[*other] == Cell::Free)
            .map(|other| self.flow_to(cell, other, levels).out)
            .sum()
    }

    fn outflow(&self, cell: usize, levels: &[f64]) -> f64 {
        let flows = self.neighbours(cell);
        flows
            .map(|other| self.flow_to(cell, other, levels).out)
            .sum()
    }

    fn rounding(&self) -> f64 {
        const SHARE_OF_THE_HEIGHTS: f64 = 1e-15;
        let free = || (0..self.cells.len()).filter(|cell| self.cells[*cell] == Cell::Free);
        let conductances: f64 = free().map(|cell| full_conductance(self, cell)).sum();
        let heights = free().map(|cell| self.top(cell).abs());
        SHARE_OF_THE_HEIGHTS * heights.fold(1.0, f64::max) * conductances
    }

    fn over_cells(&self, of_cell: impl Fn(usize) -> f64 + Sync) -> f64 {
        // rayon adds in an order that depends on the number of threads
        let rows: Vec<f64> = (0..self.cells.len() / self.width)
            .into_par_iter()
            .map(|row| {
                (row * self.width..(row + 1) * self.width)
                    .map(&of_cell)
                    .sum()
            })
            .collect();
        rows.iter().sum()
    }
}

fn harmonic_mean(one: f64, other: f64) -> f64 {
    2.0 * one * other / (one + other)
}

#[derive(Clone, Copy)]
struct WaterColumn {
    level: f64,
    bottom: f64,
}

fn unconfined_flow(from: WaterColumn, to: WaterColumn) -> FaceFlow {
    let fall = from.level - to.level;
    let depth = (from.level - from.bottom).max(0.0);
    let mean_bottom = 0.5 * (from.bottom + to.bottom);
    let above = |level: f64| (level - mean_bottom).max(0.0);
    let (upper, lower) = (above(from.level), above(to.level));
    // the parabola of dupuit, which is the mean depth times the fall
    let by_mean_depth = 0.5 * (upper * upper - lower * lower);
    // a dry cell gives no water, though its bottom is above that of the next one
    let by_depth_it_comes_from = depth * fall;
    if by_mean_depth < by_depth_it_comes_from {
        return FaceFlow {
            out: by_mean_depth,
            by_level: upper,
            by_other_level: -lower,
        };
    }
    FaceFlow {
        out: by_depth_it_comes_from,
        by_level: match from.level >= from.bottom {
            true => depth + fall,
            false => 0.0,
        },
        by_other_level: -depth,
    }
}

struct Release<'a> {
    earlier: &'a [f64],
    // what each cell gives off for a fall of one metre in one day, in square metres a day
    rates: &'a [f64],
}

struct Equations {
    matrix: SparseMatrix,
    right_side: Vec<f64>,
}

impl Equations {
    fn over(ground: &Ground) -> Equations {
        let cells = ground.cells.len();
        let mut row_starts = Vec::with_capacity(cells + 1);
        let mut columns = Vec::with_capacity(4 * cells);
        row_starts.push(0);
        for cell in 0..cells {
            if ground.cells[cell] == Cell::Free {
                let free = ground
                    .neighbours(cell)
                    .filter(|other| ground.cells[*other] == Cell::Free);
                columns.extend(free.map(|other| other as u32));
            }
            row_starts.push(columns.len() as u32);
        }
        Equations {
            right_side: vec![0.0; cells],
            matrix: SparseMatrix {
                diagonal: vec![1.0; cells],
                values: vec![0.0; columns.len()],
                row_starts,
                columns,
            },
        }
    }

    fn set(&mut self, ground: &Ground, levels: &[f64], release: &Release) -> f64 {
        const ROWS_PER_TASK: usize = 4096;
        let SparseMatrix {
            diagonal,
            row_starts,
            values,
            ..
        } = &mut self.matrix;
        let mut parts = Vec::new();
        let mut rest = values.as_mut_slice();
        let cells = ground.cells.len();
        for first in (0..cells).step_by(ROWS_PER_TASK) {
            let last = (first + ROWS_PER_TASK).min(cells);
            let entries = (row_starts[last] - row_starts[first]) as usize;
            let (part, after) = std::mem::take(&mut rest).split_at_mut(entries);
            parts.push(part);
            rest = after;
        }
        let parts = diagonal
            .chunks_mut(ROWS_PER_TASK)
            .zip(self.right_side.chunks_mut(ROWS_PER_TASK))
            .zip(parts);
        let parts: Vec<_> = parts.enumerate().collect();
        let set_part = |(part, ((diagonal, right_side), values))| {
            let (diagonal, right_side): (&mut [f64], &mut [f64]) = (diagonal, right_side);
            let values: &mut [f64] = values;
            let mut unaccounted = 0.0;
            let mut entry = 0;
            for offset in 0..diagonal.len() {
                let cell = part * ROWS_PER_TASK + offset;
                if ground.cells[cell] != Cell::Free {
                    continue;
                }
                let first_entry = entry;
                let rate = release.rates[cell];
                let mut leaving =
                    rate * (levels[cell] - release.earlier[cell]) - ground.inflow[cell];
                let mut by_level = rate;
                for other in ground.neighbours(cell) {
                    let flow = ground.flow_to(cell, other, levels);
                    leaving += flow.out;
                    by_level += flow.by_level;
                    if ground.cells[other] == Cell::Free {
                        values[entry] = flow.by_other_level;
                        entry += 1;
                    }
                }
                diagonal[offset] = by_level;
                let has_spring = ground.springs_reach(cell, levels[cell]) && leaving < 0.0;
                if has_spring {
                    values[first_entry..entry].fill(0.0);
                    right_side[offset] = by_level * (ground.top(cell) - levels[cell]);
                } else {
                    right_side[offset] = -leaving;
                    unaccounted += leaving.abs();
                }
            }
            unaccounted
        };
        let unaccounted: Vec<f64> = parts.into_par_iter().map(set_part).collect();
        unaccounted.iter().sum()
    }
}

struct Solver<'a> {
    ground: &'a Ground<'a>,
    equations: Equations,
    // cubic metres a day
    rounding: f64,
    // cubic metres a day
    smallest_pumping: Option<f64>,
    // a million cells take a second for one
    iterations_left: usize,
}

impl<'a> Solver<'a> {
    fn new(ground: &'a Ground<'a>, wells: &[Well]) -> Solver<'a> {
        Solver {
            equations: Equations::over(ground),
            rounding: ground.rounding(),
            iterations_left: 0,
            smallest_pumping: wells
                .iter()
                .map(|well| well.pumped_cubic_metres_per_day.abs())
                .filter(|pumped| *pumped > 0.0)
                .reduce(f64::min),
            ground,
        }
    }

    fn throughflow(&self, levels: &[f64], release: &Release) -> f64 {
        let ground = self.ground;
        let of_cell = |cell: usize| match ground.cells[cell] {
            Cell::Outside => 0.0,
            Cell::Fixed => ground.outflow_to_free_cells(cell, levels).abs(),
            Cell::Free => {
                let released = release.rates[cell] * (release.earlier[cell] - levels[cell]);
                ground.inflow[cell].abs() + released.abs()
            }
        };
        ground.over_cells(of_cell) / 2.0
    }

    fn unaccounted_allowed(&self, levels: &[f64], release: &Release, accuracy: Accuracy) -> f64 {
        const SHARE_OF_THE_SMALLEST_WELL: f64 = 1e-4;
        let throughflow = self.throughflow(levels, release);
        let allowed = match accuracy {
            Accuracy::OnTheWay { share } => share * throughflow,
            Accuracy::Final => self
                .smallest_pumping
                .map_or(f64::INFINITY, |pumped| SHARE_OF_THE_SMALLEST_WELL * pumped)
                .min(1e-7 * throughflow),
        };
        allowed.max(self.rounding)
    }

    fn scales(&self, levels: &[f64]) -> Vec<f64> {
        const LEAST_DEPTH: f64 = 0.01;
        const SWEEPS: usize = 10;
        const DAMPING: f64 = 0.7;
        let ground = self.ground;
        // on a slope the level of more rain rises by its share of the depth
        let scale_of = |cell: usize| match (ground.aquifer.kind, ground.cells[cell]) {
            (AquiferKind::Unconfined, Cell::Free) => {
                (levels[cell] - ground.bottom(cell)).max(LEAST_DEPTH)
            }
            _ => 1.0,
        };
        let mut scales: Vec<f64> = (0..levels.len()).into_par_iter().map(scale_of).collect();
        if ground.aquifer.kind == AquiferKind::Confined {
            return scales;
        }
        // in deep water it rises everywhere alike, whatever the bottom below is
        let matrix = &self.equations.matrix;
        let mut next = vec![0.0; scales.len()];
        for _ in 0..SWEEPS {
            matrix.write_product(&scales, &mut next);
            next.par_iter_mut().enumerate().for_each(|(cell, value)| {
                *value = match ground.cells[cell] {
                    Cell::Free => {
                        let missing = ground.inflow[cell].max(0.0) - *value;
                        scales[cell] + DAMPING * missing / matrix.diagonal[cell]
                    }
                    _ => scales[cell],
                };
            });
            std::mem::swap(&mut scales, &mut next);
        }
        scales
    }

    fn levels_after(
        &mut self,
        start: &[f64],
        release: &Release,
        accuracy: Accuracy,
    ) -> Option<Vec<f64>> {
        const MOST_WITHOUT_PROGRESS: usize = 10;
        let ground = self.ground;
        let is_confined = ground.aquifer.kind == AquiferKind::Confined;
        let residual_share = if is_confined { 1e-5 } else { 1e-2 };
        let mut levels = start.to_vec();
        let mut least_unaccounted = f64::INFINITY;
        let mut without_progress = 0;
        while self.iterations_left > 0 && without_progress < MOST_WITHOUT_PROGRESS {
            self.iterations_left -= 1;
            let unaccounted = self.equations.set(ground, &levels, release);
            if unaccounted <= self.unaccounted_allowed(&levels, release, accuracy) {
                return Some(levels);
            }
            // newton's method dries wet ground one row of cells at a time, so many iterations can be right
            without_progress += 1;
            if unaccounted < least_unaccounted {
                least_unaccounted = unaccounted;
                without_progress = 0;
            }
            let scales = self.scales(&levels);
            self.equations.matrix.scale_columns(&scales);
            let Equations { matrix, right_side } = &self.equations;
            let steps = solve(matrix, right_side, residual_share);
            for cell in (0..levels.len()).filter(|cell| ground.cells[*cell] == Cell::Free) {
                let mut level = levels[cell] + scales[cell] * steps[cell];
                if !level.is_finite() {
                    return None;
                }
                if !is_confined {
                    level = level.min(ground.top(cell));
                    // only a well takes water from a dry cell
                    if ground.inflow[cell] >= 0.0 {
                        level = level.max(ground.bottom(cell));
                    }
                }
                levels[cell] = level;
            }
        }
        None
    }
}

#[derive(Clone, Copy)]
enum Accuracy {
    // to a state that is only a start for the next one, a share of the water that flows
    OnTheWay { share: f64 },
    Final,
}

fn full_conductance(ground: &Ground, cell: usize) -> f64 {
    let neighbours = ground.neighbours(cell);
    neighbours
        .map(|other| ground.transmissivity_between(cell, other))
        .sum()
}

impl Solver<'_> {
    fn steady_levels(&mut self, start: Vec<f64>) -> Result<Vec<f64>, Error> {
        const MOST_ITERATIONS: usize = 400;
        const FIRST_SHARE: f64 = 1e-2;
        const LAST_SHARE: f64 = 1e-12;
        const SHARE_AFTER_A_FAILURE: f64 = 1e-4;
        const SETTLED_METRES: f64 = 1e-6;
        let ground = self.ground;
        let conductances: Vec<f64> = (0..ground.cells.len())
            .map(|cell| match ground.cells[cell] {
                Cell::Free => full_conductance(ground, cell),
                _ => 0.0,
            })
            .collect();
        let mut levels = start;
        // of the conductance to the neighbours, given off for each metre the level falls
        let mut share = match ground.aquifer.kind {
            AquiferKind::Confined => LAST_SHARE,
            AquiferKind::Unconfined => FIRST_SHARE,
        };
        let mut lengthening = 100.0;
        let mut share_unaccounted = 1e-2;
        self.iterations_left = MOST_ITERATIONS;
        while self.iterations_left > 0 {
            let rates: Vec<f64> = conductances.iter().map(|of_cell| share * of_cell).collect();
            let release = Release {
                earlier: &levels,
                rates: &rates,
            };
            let is_last = share == LAST_SHARE;
            let accuracy = match is_last {
                true => Accuracy::Final,
                false => Accuracy::OnTheWay {
                    share: share_unaccounted,
                },
            };
            let Some(next) = self.levels_after(&levels, &release, accuracy) else {
                lengthening = f64::max(lengthening / 3.0, 2.0);
                if is_last {
                    // the same steps with the same accuracy end in the same levels again
                    share_unaccounted /= 100.0;
                    share = SHARE_AFTER_A_FAILURE;
                } else {
                    share *= 10.0;
                }
                continue;
            };
            let moved = levels
                .iter()
                .zip(&next)
                .map(|(one, other)| (one - other).abs());
            let moved = moved.fold(0.0, f64::max);
            levels = next;
            if is_last {
                ground.check_wells(&levels, None)?;
                if moved < SETTLED_METRES {
                    return Ok(levels);
                }
            }
            share = f64::max(share / lengthening, LAST_SHARE);
        }
        ground.check_wells(&levels, None)?;
        Err(ground.not_converged(&levels))
    }

    fn levels_after_pumping(
        &mut self,
        start: &[f64],
        time: &PumpingTime,
    ) -> Result<LevelsInTime, Error> {
        // each step is longer than the one before, as the fall slows down
        const STEPS: i32 = 50;
        const MOST_ITERATIONS: usize = 600;
        const TIMES_THE_STEP_BEFORE: f64 = 1.15;
        let ground = self.ground;
        let all_steps = (TIMES_THE_STEP_BEFORE.powi(STEPS) - 1.0) / (TIMES_THE_STEP_BEFORE - 1.0);
        let first_step = time.days / all_steps;
        let mut reached = LevelsInTime {
            levels: start.to_vec(),
            released: Vec::new(),
        };
        let mut days = 0.0;
        self.iterations_left = MOST_ITERATIONS;
        for step in 0..STEPS {
            let length = first_step * TIMES_THE_STEP_BEFORE.powi(step);
            reached = self.advance(reached.levels, time.storage, length, 0)?;
            days += length;
            ground.check_wells(&reached.levels, Some(days))?;
        }
        Ok(reached)
    }

    fn advance(
        &mut self,
        levels: Vec<f64>,
        storage: &Raster,
        days: f64,
        halvings: u32,
    ) -> Result<LevelsInTime, Error> {
        const MOST_HALVINGS: u32 = 6;
        let ground = self.ground;
        let rates: Vec<f64> = (0..levels.len())
            .map(|cell| match ground.cells[cell] {
                Cell::Free => storage.data()[cell] * ground.square_metres / days,
                _ => 0.0,
            })
            .collect();
        let release = Release {
            earlier: &levels,
            rates: &rates,
        };
        if let Some(after) = self.levels_after(&levels, &release, Accuracy::Final) {
            let released = (0..after.len()).map(|cell| rates[cell] * (levels[cell] - after[cell]));
            let released = released.collect();
            return Ok(LevelsInTime {
                levels: after,
                released,
            });
        }
        if halvings == MOST_HALVINGS || self.iterations_left == 0 {
            return Err(ground.not_converged(&levels));
        }
        let half = self.advance(levels, storage, days / 2.0, halvings + 1)?;
        self.advance(half.levels, storage, days / 2.0, halvings + 1)
    }
}

struct LevelsInTime {
    levels: Vec<f64>,
    // by each cell in the last step, in cubic metres a day
    released: Vec<f64>,
}

fn name_of_well(index: usize, pumped: f64) -> String {
    format!("well {}, which pumps {pumped} m³ a day,", index + 1)
}

impl<'a> Ground<'a> {
    fn new(
        aquifer: &Aquifer<'a>,
        wells: &[Well],
        storage: Option<&Raster>,
    ) -> Result<Ground<'a>, Error> {
        let top = aquifer.top;
        let (width, height) = (top.width(), top.height());
        let others = [
            aquifer.bottom,
            aquifer.conductivity,
            aquifer.recharge,
            aquifer.fixed_levels,
        ];
        let mut others = others.into_iter().chain(storage);
        if others.any(|raster| (raster.width(), raster.height()) != (width, height)) {
            return Err(Error::IncompatibleRasters);
        }
        let has_value = |raster: &Raster, cell: usize| !raster.is_nodata(raster.data()[cell]);
        let mut cells = Vec::with_capacity(width * height);
        for cell in 0..width * height {
            let ground = [top, aquifer.bottom, aquifer.conductivity, aquifer.recharge];
            let is_ground = ground
                .into_iter()
                .chain(storage)
                .all(|raster| has_value(raster, cell));
            cells.push(match (is_ground, has_value(aquifer.fixed_levels, cell)) {
                (false, _) => Cell::Outside,
                (true, true) => Cell::Fixed,
                (true, false) => Cell::Free,
            });
            if is_ground {
                check_cell(aquifer, storage, cell)?;
            }
        }
        let square_metres = top.cell_size * top.cell_size;
        let inflow = (0..cells.len()).map(|cell| match cells[cell] {
            Cell::Free => aquifer.recharge.data()[cell] * square_metres,
            _ => 0.0,
        });
        let mut ground = Ground {
            aquifer: *aquifer,
            width,
            inflow: inflow.collect(),
            cells,
            square_metres,
            wells: Vec::with_capacity(wells.len()),
        };
        for well in wells {
            ground.add_well(well, height)?;
        }
        Ok(ground)
    }

    fn add_well(&mut self, well: &Well, height: usize) -> Result<(), Error> {
        let Well {
            row,
            column,
            pumped_cubic_metres_per_day: pumped,
        } = *well;
        let refused = |reason: &str| {
            Err(Error::InvalidInput(format!(
                "{} {reason}",
                name_of_well(self.wells.len(), pumped)
            )))
        };
        if row >= height || column >= self.width {
            return refused("is outside the area");
        }
        if !pumped.is_finite() {
            return refused("has no pumping rate");
        }
        let cell = row * self.width + column;
        match self.cells[cell] {
            Cell::Outside => return refused("is where the ground has no value"),
            Cell::Fixed => return refused("is in a river or lake with a fixed level"),
            Cell::Free => {}
        }
        self.inflow[cell] -= pumped;
        self.wells.push(WellCell { cell, pumped });
        Ok(())
    }

    fn leave_out_cut_off_cells(&mut self) -> Result<usize, Error> {
        let mut is_reached = vec![false; self.cells.len()];
        let fixed = (0..self.cells.len()).filter(|cell| self.cells[*cell] == Cell::Fixed);
        let mut waiting: Vec<usize> = fixed.collect();
        if waiting.is_empty() {
            return Err(Error::InvalidInput(
                "groundwater needs a river, a lake or another fixed level inside the area".into(),
            ));
        }
        for &cell in &waiting {
            is_reached[cell] = true;
        }
        while let Some(cell) = waiting.pop() {
            for other in self.neighbours(cell) {
                if !is_reached[other] {
                    is_reached[other] = true;
                    waiting.push(other);
                }
            }
        }
        let is_cut_off = |well: &WellCell| !is_reached[well.cell];
        if let Some(index) = self.wells.iter().position(is_cut_off) {
            return Err(Error::InvalidInput(format!(
                "{} is in ground that is cut off from every river and lake",
                name_of_well(index, self.wells[index].pumped)
            )));
        }
        let mut cut_off = 0;
        for (cell, is_reached) in is_reached.into_iter().enumerate() {
            if self.cells[cell] == Cell::Free && !is_reached {
                self.cells[cell] = Cell::Outside;
                self.inflow[cell] = 0.0;
                cut_off += 1;
            }
        }
        Ok(cut_off)
    }

    fn check_wells(&self, levels: &[f64], days: Option<f64>) -> Result<(), Error> {
        let runs_dry = |well: &WellCell| {
            well.pumped > 0.0 && levels[well.cell] < self.bottom(well.cell) + DRY_DEPTH
        };
        let Some(index) = self.wells.iter().position(runs_dry) else {
            return Ok(());
        };
        let when = match days {
            None => String::new(),
            Some(days) if days < 0.01 => " after less than 0.01 days".to_string(),
            Some(days) => format!(" after {days:.2} days"),
        };
        Err(Error::NoSolution(format!(
            "{} runs dry{when}, because the ground does not give that much water there",
            name_of_well(index, self.wells[index].pumped)
        )))
    }

    fn not_converged(&self, levels: &[f64]) -> Error {
        if self.wells.is_empty() {
            return Error::NoSolution("the groundwater level did not converge. A thick layer that lets water through very easily can cause this. Cells of another size or a smaller area can help".into());
        }
        let depth = |well: &WellCell| levels[well.cell] - self.bottom(well.cell);
        let pumping = self.wells.iter().enumerate();
        let pumping = pumping.filter(|(_, well)| well.pumped > 0.0);
        let driest = pumping.min_by(|(_, one), (_, other)| depth(one).total_cmp(&depth(other)));
        let of_driest = driest.map_or(String::new(), |(index, well)| {
            format!(
                ". The least water is left at {} {:.2} m",
                name_of_well(index, well.pumped),
                depth(well)
            )
        });
        Error::NoSolution(format!(
            "the groundwater level converged without the wells and did not with them{of_driest}"
        ))
    }

    fn spring(&self, cell: usize, levels: &[f64], released: &[f64]) -> f64 {
        let is_free = self.cells[cell] == Cell::Free;
        if !(is_free && self.springs_reach(cell, levels[cell])) {
            return 0.0;
        }
        (self.inflow[cell] + released[cell] - self.outflow(cell, levels)).max(0.0)
    }

    fn flow(&self, levels: &[f64], released: &[f64]) -> GroundwaterFlow {
        let cells = self.cells.len();
        let over = |of_cell: &(dyn Fn(usize) -> f64 + Sync)| {
            (0..cells)
                .into_par_iter()
                .map(of_cell)
                .collect::<Vec<f64>>()
        };
        let to = |cell: usize, other: usize| {
            let is_inside = |cell: usize| self.cells[cell] != Cell::Outside;
            let has_flow = is_inside(cell) && is_inside(other);
            match has_flow {
                true => self.flow_to(cell, other, levels).out,
                false => 0.0,
            }
        };
        let mut pumped = vec![0.0; cells];
        for well in &self.wells {
            pumped[well.cell] += well.pumped.max(0.0);
        }
        GroundwaterFlow {
            width: self.width,
            cell_size: self.square_metres.sqrt(),
            east: over(&|cell| match (cell + 1).is_multiple_of(self.width) {
                true => 0.0,
                false => to(cell, cell + 1),
            }),
            south: over(&|cell| match cell + self.width < cells {
                true => to(cell, cell + self.width),
                false => 0.0,
            }),
            springs: over(&|cell| self.spring(cell, levels, released)),
            pumped,
            depths: over(&|cell| {
                let level = match self.aquifer.kind {
                    AquiferKind::Unconfined => levels[cell],
                    AquiferKind::Confined => self.top(cell),
                };
                level - self.bottom(cell)
            }),
            is_free: self.cells.iter().map(|cell| *cell == Cell::Free).collect(),
        }
    }

    fn budget(&self, levels: &[f64], released: &[f64]) -> WaterBudget {
        let of_fixed = |cell: usize| match self.cells[cell] {
            Cell::Fixed => self.outflow_to_free_cells(cell, levels),
            _ => 0.0,
        };
        let of_wells = |put_in: f64| -> f64 {
            let wells = self.wells.iter();
            wells.map(|well| (put_in * well.pumped).max(0.0)).sum()
        };
        let (pumped, put_in_by_wells) = (of_wells(1.0), of_wells(-1.0));
        WaterBudget {
            recharge: self.over_cells(|cell| self.inflow[cell]) + pumped - put_in_by_wells,
            from_fixed_levels: self.over_cells(|cell| of_fixed(cell).max(0.0)),
            to_fixed_levels: self.over_cells(|cell| (-of_fixed(cell)).max(0.0)),
            springs: self.over_cells(|cell| self.spring(cell, levels, released)),
            pumped,
            put_in_by_wells,
            from_storage: self.over_cells(|cell| released[cell]),
            rounding: self.rounding(),
        }
    }
}

fn check_cell(aquifer: &Aquifer, storage: Option<&Raster>, cell: usize) -> Result<(), Error> {
    let [top, bottom, conductivity, recharge] = [
        aquifer.top,
        aquifer.bottom,
        aquifer.conductivity,
        aquifer.recharge,
    ]
    .map(|raster| raster.data()[cell]);
    let refused = |reason: String| {
        let (row, column) = (cell / aquifer.top.width(), cell % aquifer.top.width());
        Err(Error::InvalidInput(format!(
            "{reason} in row {row} and column {column}"
        )))
    };
    if !(top.is_finite() && bottom.is_finite() && top > bottom) {
        return refused(format!(
            "the bottom of the layer, {bottom} m, is not below its top, {top} m,"
        ));
    }
    if !(conductivity.is_finite() && conductivity > 0.0) {
        return refused(format!("the conductivity is {conductivity} m a day"));
    }
    if !(recharge.is_finite() && recharge >= 0.0) {
        return refused(format!("the recharge is {recharge} m a day"));
    }
    match storage.map(|storage| storage.data()[cell]) {
        Some(storage) if !(storage > 0.0 && storage <= 1.0) => {
            refused(format!("the storage is {storage}, not from 0 to 1,"))
        }
        _ => Ok(()),
    }
}

pub fn groundwater(
    aquifer: &Aquifer,
    wells: &[Well],
    pumping_time: Option<PumpingTime>,
) -> Result<Groundwater, Error> {
    if let Some(PumpingTime { days, .. }) = pumping_time
        && !(days.is_finite() && days > 0.0)
    {
        return Err(Error::InvalidInput(format!(
            "groundwater needs a pumping time above zero, got {days} days"
        )));
    }
    let storage = pumping_time.map(|time| time.storage);
    let mut before = Ground::new(aquifer, &[], storage)?;
    let mut ground = Ground::new(aquifer, wells, storage)?;
    let cut_off = ground.leave_out_cut_off_cells()?;
    before.cells.clone_from(&ground.cells);
    let cells = ground.cells.len();

    let fixed_levels = aquifer.fixed_levels.data();
    let fixed = (0..cells).filter(|cell| ground.cells[*cell] == Cell::Fixed);
    let highest_fixed = fixed
        .map(|cell| fixed_levels[cell])
        .fold(f64::MIN, f64::max);
    let start = (0..cells).map(|cell| match ground.cells[cell] {
        Cell::Outside => f64::NAN,
        Cell::Fixed => fixed_levels[cell],
        Cell::Free => match aquifer.kind {
            // newton's method fills level dry ground one cell at a time
            AquiferKind::Unconfined => {
                ground.bottom(cell) + 0.1 * (ground.top(cell) - ground.bottom(cell))
            }
            AquiferKind::Confined => highest_fixed,
        },
    });
    let levels_before = Solver::new(&before, wells).steady_levels(start.collect())?;
    let after = match pumping_time {
        _ if wells.is_empty() => None,
        Some(time) => {
            Some(Solver::new(&ground, wells).levels_after_pumping(&levels_before, &time)?)
        }
        None => Some(LevelsInTime {
            levels: Solver::new(&ground, wells).steady_levels(levels_before.clone())?,
            released: vec![0.0; cells],
        }),
    };
    let drawdown = after.as_ref().map(|after| {
        let falls = levels_before.iter().zip(&after.levels);
        falls.map(|(before, after)| before - after).collect()
    });
    let LevelsInTime { levels, released } = after.unwrap_or_else(|| LevelsInTime {
        levels: levels_before,
        released: vec![0.0; cells],
    });

    let budget = ground.budget(&levels, &released);
    let error_share = budget.error_share();
    if error_share.is_nan() || error_share > LARGEST_BALANCE_ERROR_SHARE {
        return Err(Error::NoSolution(format!(
            "the groundwater that flows in and out differs by {:.3} %, so its level is not reliable",
            100.0 * error_share
        )));
    }
    let count = |is_counted: &dyn Fn(usize) -> bool| {
        let with_level = (0..cells).filter(|cell| ground.cells[*cell] != Cell::Outside);
        with_level.filter(|cell| is_counted(*cell)).count()
    };
    let is_free = |cell: usize| ground.cells[cell] == Cell::Free;
    let is_confined = aquifer.kind == AquiferKind::Confined;
    let counts = CellCounts {
        with_level: count(&|_| true),
        with_spring: count(&|cell| ground.spring(cell, &levels, &released) > 0.0),
        dry: count(&|cell| {
            !is_confined && is_free(cell) && levels[cell] < ground.bottom(cell) + DRY_DEPTH
        }),
        confined_below_top: count(&|cell| is_confined && levels[cell] < ground.top(cell)),
        cut_off,
        fixed_above_ground: count(&|cell| {
            !is_confined && !is_free(cell) && levels[cell] > ground.top(cell)
        }),
        fixed_below_bottom: count(&|cell| !is_free(cell) && levels[cell] < ground.bottom(cell)),
    };
    let flow = ground.flow(&levels, &released);
    let raster = |values: Vec<f64>| {
        let top = aquifer.top;
        Raster::from_vec(top.width(), top.height(), values, top.cell_size, f64::NAN)
            .expect("there is one level for each cell")
    };
    Ok(Groundwater {
        level: raster(levels),
        drawdown: drawdown.map(raster),
        budget,
        cells: counts,
        flow,
    })
}

#[cfg(test)]
mod tests {
    use super::*;

    const CELL: f64 = 10.0;

    fn raster(width: usize, height: usize, value: impl Fn(usize, usize) -> f64) -> Raster {
        let values = (0..width * height).map(|cell| value(cell % width, cell / width));
        Raster::from_vec(width, height, values.collect(), CELL, f64::NAN).unwrap()
    }

    struct Layer {
        kind: AquiferKind,
        top: Raster,
        bottom: Raster,
        conductivity: Raster,
        recharge: Raster,
        fixed_levels: Raster,
    }

    impl Layer {
        fn aquifer(&self) -> Aquifer<'_> {
            Aquifer {
                kind: self.kind,
                top: &self.top,
                bottom: &self.bottom,
                conductivity: &self.conductivity,
                recharge: &self.recharge,
                fixed_levels: &self.fixed_levels,
            }
        }
    }

    fn between_two_rivers(width: usize, west: f64, east: f64, recharge: f64) -> Layer {
        let level = |column: usize| match column {
            0 => west,
            _ if column == width - 1 => east,
            _ => f64::NAN,
        };
        Layer {
            kind: AquiferKind::Unconfined,
            top: raster(width, 5, |_, _| 100.0),
            bottom: raster(width, 5, |_, _| 0.0),
            conductivity: raster(width, 5, |_, _| 5.0),
            recharge: raster(width, 5, |_, _| recharge),
            fixed_levels: raster(width, 5, |column, _| level(column)),
        }
    }

    #[test]
    fn water_between_two_rivers_has_the_parabola_of_dupuit() {
        let width = 101;
        for recharge in [0.0, 0.002] {
            let layer = between_two_rivers(width, 20.0, 10.0, recharge);
            let water = groundwater(&layer.aquifer(), &[], None).unwrap();
            let length = (width - 1) as f64 * CELL;
            for column in 0..width {
                let along = column as f64 * CELL;
                let squared =
                    400.0 - 300.0 * along / length + recharge / 5.0 * along * (length - along);
                let got = water.level.get(2, column).unwrap();
                assert!(
                    (got - squared.sqrt()).abs() < 1e-4,
                    "column {column}: {got} is not {}",
                    squared.sqrt()
                );
            }
            assert!(water.drawdown.is_none());
            assert!(water.budget.error_share() < 1e-6, "{:?}", water.budget);
        }
    }

    #[test]
    fn water_crosses_silt_and_then_gravel_as_fast_as_both_let_it() {
        let width = 11;
        let mut layer = between_two_rivers(width, 20.0, 10.0, 0.0);
        layer.conductivity = raster(width, 5, |column, _| if column < 5 { 0.5 } else { 50.0 });
        let water = groundwater(&layer.aquifer(), &[], None).unwrap();
        // 45 m of silt and 55 m of gravel between the middles of the rivers
        let flow = 0.5 * 300.0 / (45.0 / 0.5 + 55.0 / 50.0) * 5.0 * CELL;
        let got = water.budget.from_fixed_levels;
        assert!((got / flow - 1.0).abs() < 1e-5, "{got} is not {flow}");
    }

    #[test]
    fn a_film_of_water_runs_down_a_steep_layer_as_deep_as_darcy_says() {
        let (width, fall, recharge) = (60, 8.0, 0.001);
        let mut layer = between_two_rivers(width, 0.0, 0.0, recharge);
        layer.bottom = raster(width, 5, |column, _| 1000.0 - fall * column as f64);
        layer.top = raster(width, 5, |column, _| 1030.0 - fall * column as f64);
        layer.fixed_levels = raster(width, 5, |column, _| match column {
            59 => 1000.5 - fall * 59.0,
            _ => f64::NAN,
        });
        let water = groundwater(&layer.aquifer(), &[], None).unwrap();
        for column in 5..50 {
            let flow = recharge * (column + 1) as f64 * CELL;
            let expected = flow / (5.0 * fall / CELL);
            let got = water.level.get(2, column).unwrap() - layer.bottom.get(2, column).unwrap();
            assert!(
                (got / expected - 1.0).abs() < 0.02,
                "{got} is not {expected}"
            );
        }
        assert!(water.budget.error_share() < 1e-6, "{:?}", water.budget);
    }

    #[test]
    fn rain_that_finds_no_room_in_the_ground_comes_out_as_springs() {
        let mut layer = between_two_rivers(51, 9.0, 9.0, 0.02);
        layer.top = raster(51, 5, |_, _| 10.0);
        let water = groundwater(&layer.aquifer(), &[], None).unwrap();
        let highest = water.level.data().iter().copied().fold(0.0, f64::max);
        assert_eq!(highest, 10.0);
        assert!(water.cells.with_spring > 50, "{:?}", water.cells);
        let rained = 0.02 * 49.0 * 5.0 * CELL * CELL;
        let WaterBudget {
            springs,
            to_fixed_levels,
            recharge,
            ..
        } = water.budget;
        assert!((recharge / rained - 1.0).abs() < 1e-9, "{recharge}");
        assert!(
            springs > 0.3 * rained && springs < 0.95 * rained,
            "{springs}"
        );
        assert!(((springs + to_fixed_levels) / rained - 1.0).abs() < 1e-5);
    }

    fn well_function(u: f64) -> f64 {
        // the series of the exponential integral, abramowitz and stegun 5.1.11
        const EULER: f64 = 0.577_215_664_901_532_9;
        let mut sum = -EULER - u.ln();
        let mut term = -1.0;
        for n in 1..60 {
            term *= -u / f64::from(n);
            sum += term / f64::from(n);
        }
        sum
    }

    fn wide_confined_layer(side: usize) -> Layer {
        let on_the_edge =
            |column: usize, row: usize| [column, row].iter().any(|at| *at == 0 || *at == side - 1);
        Layer {
            kind: AquiferKind::Confined,
            top: raster(side, side, |_, _| 20.0),
            bottom: raster(side, side, |_, _| 0.0),
            conductivity: raster(side, side, |_, _| 10.0),
            recharge: raster(side, side, |_, _| 0.0),
            fixed_levels: raster(side, side, |column, row| {
                if on_the_edge(column, row) {
                    50.0
                } else {
                    f64::NAN
                }
            }),
        }
    }

    #[test]
    fn a_pumped_well_draws_the_level_down_as_theis_says() {
        let side = 201;
        let layer = wide_confined_layer(side);
        let (transmissivity, storage, pumped) = (200.0, 1e-3, 1000.0);
        let storage_everywhere = raster(side, side, |_, _| storage);
        let centre = side / 2;
        let well = Well {
            row: centre,
            column: centre,
            pumped_cubic_metres_per_day: pumped,
        };
        let time = PumpingTime {
            days: 0.1,
            storage: &storage_everywhere,
        };
        let water = groundwater(&layer.aquifer(), &[well], Some(time)).unwrap();
        let drawdown = water.drawdown.unwrap();
        for cells in [5, 10, 20, 30] {
            let distance = cells as f64 * CELL;
            let u = distance * distance * storage / (4.0 * transmissivity * 0.1);
            let expected =
                pumped / (4.0 * std::f64::consts::PI * transmissivity) * well_function(u);
            let got = drawdown.get(centre, centre + cells).unwrap();
            assert!(
                (got - expected).abs() < 0.02,
                "at {distance} m {got} is not {expected}"
            );
        }
        assert!(water.budget.error_share() < 1e-5, "{:?}", water.budget);
        assert!(
            (water.budget.from_storage / pumped - 1.0).abs() < 0.02,
            "{:?}",
            water.budget
        );
    }

    #[test]
    fn wide_level_ground_is_wet_from_where_the_parabola_reaches_its_surface() {
        let (width, river, conductivity, recharge) = (150, 23.0, 10.0, 0.0007);
        let mut layer = between_two_rivers(width, river, f64::NAN, recharge);
        layer.top = raster(width, 5, |_, _| 25.0);
        layer.conductivity = raster(width, 5, |_, _| conductivity);
        let water = groundwater(&layer.aquifer(), &[], None).unwrap();
        // the ground is full from there on, and all its rain comes out where it falls
        let full_from = ((625.0 - river * river) * conductivity / recharge).sqrt();
        for column in 0..width {
            let along = (column as f64 * CELL).min(full_from);
            let squared =
                river * river + recharge / conductivity * along * (2.0 * full_from - along);
            let got = water.level.get(2, column).unwrap();
            assert!(
                (got - squared.sqrt()).abs() < 0.001,
                "column {column}: {got} is not {}",
                squared.sqrt()
            );
        }
        let full_columns = width - (full_from / CELL) as usize - 1;
        assert!(water.cells.with_spring.abs_diff(5 * full_columns) <= 5);

        let ground = Ground::new(&layer.aquifer(), &[], None).unwrap();
        let mut solver = Solver::new(&ground, &[]);
        let start = layer.fixed_levels.data().iter();
        let start = start.map(|level| if level.is_nan() { 2.5 } else { *level });
        solver.steady_levels(start.collect()).unwrap();
        // the full ground dries by one column at a time, about 118 of them
        assert!(solver.iterations_left > 200, "{}", solver.iterations_left);
    }

    fn random_ground(seed: u64) -> Layer {
        let mut state = seed * 104_729;
        let mut from_zero_to_one = || {
            state = state
                .wrapping_mul(6_364_136_223_846_793_005)
                .wrapping_add(1_442_695_040_888_963_407);
            (state >> 33) as f64 / (1u64 << 31) as f64
        };
        for _ in 0..8 {
            from_zero_to_one();
        }
        let side = 30 + (from_zero_to_one() * 90.0) as usize;
        let steepness = 0.2 * from_zero_to_one().powi(2);
        let bumps = 10f64.powf(2.0 * from_zero_to_one() - 1.0);
        let thickness = 5.0 + 70.0 * from_zero_to_one();
        let conductivity = 10f64.powf(3.0 * from_zero_to_one() - 1.0);
        let recharge = (20.0 + 1000.0 * from_zero_to_one()) / 365_250.0;
        let rows_between_rivers = 3 + (from_zero_to_one() * side as f64) as usize;
        let heights: Vec<f64> = (0..side * side)
            .map(|cell| {
                let (column, row) = ((cell % side) as f64, (cell / side) as f64);
                let wave = 3.0 * (column / 7.0).sin();
                400.0 + 20.0 * steepness * row + bumps * (wave + from_zero_to_one() - 0.5)
            })
            .collect();
        let of_ground = |value: &dyn Fn(usize, usize) -> f64| {
            let mut raster = raster(side, side, value);
            raster.cell_size = 20.0;
            raster
        };
        let height = |column: usize, row: usize| heights[row * side + column];
        Layer {
            kind: AquiferKind::Unconfined,
            top: of_ground(&height),
            bottom: of_ground(&|column, row| height(column, row) - thickness),
            conductivity: of_ground(&|column, row| {
                let (x, y) = (column as f64, row as f64);
                let bands = (x / 5.0 + (y / 9.0).sin()).sin() * (y / 6.0 + x / 31.0).cos();
                conductivity * 100f64.powf(bands)
            }),
            recharge: of_ground(&|_, _| recharge),
            fixed_levels: of_ground(
                &|column, row| match row.is_multiple_of(rows_between_rivers) {
                    true => height(column, row) - 1.0,
                    false => f64::NAN,
                },
            ),
        }
    }

    #[test]
    fn a_level_that_failed_is_found_with_more_accurate_steps() {
        let water = groundwater(&random_ground(421).aquifer(), &[], None).unwrap();
        assert!(water.budget.error_share() < 1e-6, "{:?}", water.budget);
    }

    #[test]
    fn deep_water_over_an_uneven_bottom_rises_alike() {
        let mut layer = between_two_rivers(41, 20.0, 20.0, 0.0);
        layer.bottom = raster(41, 5, |column, row| 10.0 * ((column + row) % 2) as f64);
        let ground = Ground::new(&layer.aquifer(), &[], None).unwrap();
        let mut solver = Solver::new(&ground, &[]);
        let levels = vec![20.0; 5 * 41];
        let release = Release {
            earlier: &levels,
            rates: &vec![0.0; levels.len()],
        };
        solver.equations.set(&ground, &levels, &release);
        let scales = solver.scales(&levels);
        // the water is 20 and 10 m deep
        let (one, other) = (scales[2 * 41 + 20], scales[2 * 41 + 21]);
        assert!((one / other - 1.0).abs() < 0.02, "{one} and {other}");
    }

    #[test]
    fn water_that_stands_still_has_no_difference_between_in_and_out() {
        let mut layer = between_two_rivers(41, 20.0, f64::NAN, 0.0);
        let still = |layer: &Layer| {
            let water = groundwater(&layer.aquifer(), &[], None).unwrap();
            assert_eq!(water.budget.error_share(), 0.0, "{:?}", water.budget);
            water.level
        };
        for level in still(&layer).data() {
            assert!((level - 20.0).abs() < 1e-6, "{level}");
        }
        // the upper part of a slope is dry
        layer.bottom = raster(41, 5, |column, _| column as f64);
        let level = still(&layer);
        assert!((level.get(2, 10).unwrap() - 20.0).abs() < 1e-6);
        assert!((level.get(2, 35).unwrap() - 35.0).abs() < 1e-6);
    }

    #[test]
    fn a_large_difference_between_in_and_out_is_not_rounding() {
        let budget = WaterBudget {
            recharge: 100.0,
            springs: 99.0,
            rounding: 1e-9,
            ..WaterBudget::default()
        };
        assert!((budget.error_share() - 1.0 / 99.5).abs() < 1e-12);
        let unknown = WaterBudget {
            springs: f64::NAN,
            ..budget
        };
        assert!(unknown.error_share().is_nan());
    }

    #[test]
    fn two_wells_in_one_cell_lower_the_level_as_much_as_one_of_their_sum() {
        let layer = between_two_rivers(41, 20.0, 10.0, 0.001);
        let level = |pumped: &[f64]| {
            let wells: Vec<Well> = pumped
                .iter()
                .map(|&pumped_cubic_metres_per_day| Well {
                    row: 2,
                    column: 20,
                    pumped_cubic_metres_per_day,
                })
                .collect();
            let water = groundwater(&layer.aquifer(), &wells, None).unwrap();
            water.level.get(2, 20).unwrap()
        };
        let (both, one, sum) = (level(&[10.0, 25.0]), level(&[25.0]), level(&[35.0]));
        assert!((both - sum).abs() < 1e-6, "{both} is not {sum}");
        assert!(one - sum > 0.1, "{one} and {sum}");
    }

    #[test]
    fn a_level_that_does_not_converge_is_refused_with_what_can_help() {
        let layer = between_two_rivers(5, 20.0, 10.0, 0.0);
        let well = |pumped_cubic_metres_per_day: f64| Well {
            row: 2,
            column: 2,
            pumped_cubic_metres_per_day,
        };
        let refusal = |wells: &[Well]| {
            let ground = Ground::new(&layer.aquifer(), wells, None).unwrap();
            ground.not_converged(&[12.0; 25]).to_string()
        };
        assert!(refusal(&[]).contains("smaller area"), "{}", refusal(&[]));
        let with_wells = refusal(&[well(3.0), well(-4.0)]);
        assert!(with_wells.contains("without the wells"), "{with_wells}");
        assert!(
            with_wells.contains("well 1, which pumps 3 m³ a day, 12.00 m"),
            "{with_wells}"
        );
    }

    #[test]
    fn a_well_that_the_ground_cannot_feed_is_refused() {
        let layer = between_two_rivers(41, 2.0, 2.0, 0.0);
        let well = |pumped_cubic_metres_per_day: f64| Well {
            row: 2,
            column: 20,
            pumped_cubic_metres_per_day,
        };
        assert!(groundwater(&layer.aquifer(), &[well(1.0)], None).is_ok());
        let refused = groundwater(&layer.aquifer(), &[well(1000.0)], None).unwrap_err();
        assert!(refused.to_string().contains("runs dry"), "{refused}");
    }

    #[test]
    fn a_well_too_strong_for_uneven_ground_is_named() {
        let mut layer = between_two_rivers(41, 0.0, 0.0, 0.0002);
        let bottom = |column: usize, row: usize| {
            30.0 * (column as f64 / 6.0).sin().abs() + 7.0 * (row as f64).sin()
        };
        layer.bottom = raster(41, 5, bottom);
        layer.top = raster(41, 5, |column, row| 40.0 + bottom(column, row));
        layer.fixed_levels = raster(41, 5, |column, row| match column {
            0 | 40 => 2.0 + bottom(column, row),
            _ => f64::NAN,
        });
        let well = Well {
            row: 2,
            column: 15,
            pumped_cubic_metres_per_day: 20.0,
        };
        let refused = groundwater(&layer.aquifer(), &[well], None).unwrap_err();
        assert!(refused.to_string().contains("well 1"), "{refused}");
        assert!(refused.to_string().contains("runs dry"), "{refused}");
    }

    #[test]
    fn ground_cut_off_from_the_rivers_has_no_level() {
        let mut layer = between_two_rivers(41, 20.0, 20.0, 0.001);
        for row in 0..5 {
            layer.top.set(row, 10, f64::NAN);
            layer.top.set(row, 20, f64::NAN);
        }
        let water = groundwater(&layer.aquifer(), &[], None).unwrap();
        assert_eq!(water.cells.cut_off, 9 * 5);
        assert!(water.level.get(2, 15).unwrap().is_nan());
        assert!(water.level.get(2, 5).unwrap() > 20.0);
        let well = Well {
            row: 2,
            column: 15,
            pumped_cubic_metres_per_day: 1.0,
        };
        let refused = groundwater(&layer.aquifer(), &[well], None).unwrap_err();
        assert!(refused.to_string().contains("cut off"), "{refused}");
    }

    fn rows_of(raster: &Raster, rows: std::ops::Range<usize>) -> Vec<f64> {
        let width = raster.width();
        raster.data()[rows.start * width..rows.end * width].to_vec()
    }

    #[test]
    fn the_edge_and_a_row_without_ground_turn_water_back_like_a_mirror() {
        let (width, rows) = (41, 20);
        let rivers = |column: usize| match column {
            0 => 20.0,
            40 => 15.0,
            _ => f64::NAN,
        };
        let layer = |height: usize, has_ground: &dyn Fn(usize) -> bool| Layer {
            kind: AquiferKind::Unconfined,
            top: raster(width, height, |_, row| match has_ground(row) {
                true => 100.0,
                false => f64::NAN,
            }),
            bottom: raster(width, height, |_, _| 0.0),
            conductivity: raster(width, height, |_, _| 5.0),
            recharge: raster(width, height, |_, _| 0.001),
            fixed_levels: raster(width, height, |column, _| rivers(column)),
        };
        let well = |row: usize| Well {
            row,
            column: 25,
            pumped_cubic_metres_per_day: 100.0,
        };
        let level = |layer: &Layer, wells: &[Well]| {
            let water = groundwater(&layer.aquifer(), wells, None).unwrap();
            rows_of(&water.level, 0..rows)
        };
        let at_the_edge = level(&layer(rows, &|_| true), &[well(17)]);
        let beside_a_gap = level(&layer(2 * rows, &|row| row != rows), &[well(17)]);
        let mirrored = level(&layer(2 * rows, &|_| true), &[well(17), well(22)]);
        for (cell, expected) in mirrored.iter().enumerate() {
            for got in [at_the_edge[cell], beside_a_gap[cell]] {
                assert!(
                    (got - expected).abs() < 1e-5,
                    "cell {cell}: {got} is not {expected}"
                );
            }
        }
    }

    #[test]
    fn the_level_falls_by_the_water_that_is_pumped_out_of_storage() {
        let (side, storage, days) = (81, 0.2, 2.0);
        let mut layer = wide_confined_layer(side);
        layer.kind = AquiferKind::Unconfined;
        layer.top = raster(side, side, |_, _| 60.0);
        let mut storage_everywhere = raster(side, side, |_, _| storage);
        let well = |pumped_cubic_metres_per_day: f64| Well {
            row: 40,
            column: 40,
            pumped_cubic_metres_per_day,
        };
        for (pumped, cell) in [(400.0, CELL), (-200.0, CELL), (400.0, 25.0)] {
            for of_ground in [&mut layer.top, &mut layer.bottom, &mut storage_everywhere] {
                of_ground.cell_size = cell;
            }
            let time = PumpingTime {
                days,
                storage: &storage_everywhere,
            };
            let water = groundwater(&layer.aquifer(), &[well(pumped)], Some(time)).unwrap();
            let falls: f64 = water.drawdown.unwrap().data().iter().sum();
            let given_off = falls * cell * cell * storage;
            assert!(
                (given_off / (pumped * days) - 1.0).abs() < 1e-3,
                "{given_off} m³ of {}",
                pumped * days
            );
        }
    }

    #[test]
    fn rivers_above_the_ground_and_below_the_layer_are_counted() {
        let mut layer = between_two_rivers(21, 120.0, 10.0, 0.0);
        let counts = |layer: &Layer| groundwater(&layer.aquifer(), &[], None).unwrap().cells;
        assert_eq!(counts(&layer).fixed_above_ground, 5);
        assert_eq!(counts(&layer).fixed_below_bottom, 0);
        layer.bottom = raster(21, 5, |_, _| 12.0);
        assert_eq!(counts(&layer).fixed_below_bottom, 5);
    }
}
