use std::f64::consts::PI;
use std::ops::Range;
use std::sync::Mutex;

use crate::Raster;
use crate::terrain::{CellSpacing, gradient};

#[derive(Debug, Clone, Copy, PartialEq)]
pub struct ClearSky {
    pub linke_turbidity: f64,
    pub albedo: f64,
}

#[derive(Debug, Clone, Copy, PartialEq)]
pub struct GroundOffset {
    pub east: f64,
    pub north: f64,
}

#[derive(Debug, Clone, Copy, PartialEq)]
pub struct CellOnEarth {
    pub longitude_degrees: f64,
    pub latitude_degrees: f64,
    pub to_next_column: GroundOffset,
    pub to_next_row: GroundOffset,
}

impl CellOnEarth {
    fn determinant(&self) -> f64 {
        self.to_next_column.east * self.to_next_row.north
            - self.to_next_column.north * self.to_next_row.east
    }

    fn rise_per_metre(&self, rise_per_column: f64, rise_per_row: f64) -> (f64, f64) {
        let (column, row) = (self.to_next_column, self.to_next_row);
        (
            (rise_per_column * row.north - rise_per_row * column.north) / self.determinant(),
            (rise_per_row * column.east - rise_per_column * row.east) / self.determinant(),
        )
    }

    pub fn columns_and_rows(&self, east: f64, north: f64) -> (f64, f64) {
        let (column, row) = (self.to_next_column, self.to_next_row);
        (
            (east * row.north - north * row.east) / self.determinant(),
            (north * column.east - east * column.north) / self.determinant(),
        )
    }
}

#[derive(Debug, Clone)]
pub struct DailySun {
    pub watt_hours_per_square_metre: Raster,
    pub direct_sun_hours: Raster,
}

const SOLAR_CONSTANT: f64 = 1367.0;

pub(crate) struct SolarCoordinates {
    mean_longitude_degrees: f64,
    pub(crate) ecliptic_longitude: f64,
    pub(crate) obliquity: f64,
    astronomical_units: f64,
}

impl SolarCoordinates {
    pub(crate) fn at_noon(days_since_2000: i64, longitude_degrees: f64) -> SolarCoordinates {
        // us naval observatory, computing approximate solar coordinates, days count from noon of 1 january 2000
        let days = days_since_2000 as f64 - longitude_degrees / 360.0;
        let mean_anomaly = (357.529 + 0.98560028 * days).to_radians();
        let mean_longitude = 280.459 + 0.98564736 * days;
        SolarCoordinates {
            mean_longitude_degrees: mean_longitude,
            ecliptic_longitude: (mean_longitude
                + 1.915 * mean_anomaly.sin()
                + 0.020 * (2.0 * mean_anomaly).sin())
            .to_radians(),
            obliquity: (23.439 - 0.00000036 * days).to_radians(),
            astronomical_units: 1.00014
                - 0.01671 * mean_anomaly.cos()
                - 0.00014 * (2.0 * mean_anomaly).cos(),
        }
    }

    pub(crate) fn sin_declination(&self) -> f64 {
        self.obliquity.sin() * self.ecliptic_longitude.sin()
    }

    pub(crate) fn irradiance_above_atmosphere(&self) -> f64 {
        SOLAR_CONSTANT / self.astronomical_units.powi(2)
    }

    pub(crate) fn equation_of_time_hours(&self) -> f64 {
        let (sin_longitude, cos_longitude) = self.ecliptic_longitude.sin_cos();
        let right_ascension = (self.obliquity.cos() * sin_longitude).atan2(cos_longitude);
        // solar noon is this much before noon on a clock
        let turns = (self.mean_longitude_degrees - right_ascension.to_degrees()) / 360.0;
        24.0 * (turns - turns.round())
    }
}

pub(crate) struct SunOfDay {
    sin_declination: f64,
    cos_declination: f64,
    pub(crate) irradiance_above_atmosphere: f64,
}

impl SunOfDay {
    pub(crate) fn new(sin_declination: f64, irradiance_above_atmosphere: f64) -> SunOfDay {
        SunOfDay {
            sin_declination,
            cos_declination: (1.0 - sin_declination * sin_declination).sqrt(),
            irradiance_above_atmosphere,
        }
    }

    pub(crate) fn of(coordinates: &SolarCoordinates) -> SunOfDay {
        SunOfDay::new(
            coordinates.sin_declination(),
            coordinates.irradiance_above_atmosphere(),
        )
    }

    pub(crate) fn direction(
        &self,
        hour_angle: f64,
        sin_latitude: f64,
        cos_latitude: f64,
    ) -> [f64; 3] {
        let (sin_hour, cos_hour) = hour_angle.sin_cos();
        [
            -self.cos_declination * sin_hour,
            cos_latitude * self.sin_declination - sin_latitude * self.cos_declination * cos_hour,
            sin_latitude * self.sin_declination + cos_latitude * self.cos_declination * cos_hour,
        ]
    }

    pub(crate) fn sunset_hour_angle(&self, sin_latitude: f64, cos_latitude: f64) -> f64 {
        let cosine = -(sin_latitude * self.sin_declination) / (cos_latitude * self.cos_declination);
        cosine.clamp(-1.0, 1.0).acos()
    }
}

struct Atmosphere {
    linke_turbidity: f64,
    diffuse_transmission: f64,
    diffuse_by_altitude: [f64; 3],
}

impl Atmosphere {
    fn new(linke_turbidity: f64) -> Atmosphere {
        // rigollier, bauer and wald 2000, equations 9, 11 and 12
        let polynomial = |constant: f64, linear: f64, square: f64| {
            constant + linear * linke_turbidity + square * linke_turbidity * linke_turbidity
        };
        let diffuse_transmission = polynomial(-0.015843, 0.030543, 0.0003797);
        // hofierka and suri 2002 print this floor as 0.0022
        let lowest_at_horizon = 0.002 / diffuse_transmission;
        Atmosphere {
            linke_turbidity,
            diffuse_transmission,
            diffuse_by_altitude: [
                polynomial(0.26463, -0.061581, 0.0031408).max(lowest_at_horizon),
                polynomial(2.0402, 0.018945, -0.011161),
                polynomial(-1.3025, 0.039231, 0.0085079),
            ],
        }
    }

    fn beam_transmittance(&self, sun_altitude: f64, pressure_ratio: f64) -> f64 {
        // rigollier, bauer and wald 2000, equations 2, 3, 6 and 7
        let refraction = 0.061359
            * (0.1594 + 1.123 * sun_altitude + 0.065656 * sun_altitude.powi(2))
            / (1.0 + 28.9344 * sun_altitude + 277.3971 * sun_altitude.powi(2));
        let refracted = sun_altitude + refraction;
        let air_mass = pressure_ratio
            / (refracted.sin() + 0.50572 * (refracted.to_degrees() + 6.07995).powf(-1.6364));
        let inverse_rayleigh_thickness = if air_mass <= 20.0 {
            6.6296
                + air_mass
                    * (1.7513 + air_mass * (-0.1202 + air_mass * (0.0065 - 0.00013 * air_mass)))
        } else {
            10.4 + 0.718 * air_mass
        };
        (-0.8662 * self.linke_turbidity * air_mass / inverse_rayleigh_thickness).exp()
    }

    fn diffuse_transmittance(&self, sin_sun_altitude: f64) -> f64 {
        let [constant, linear, square] = self.diffuse_by_altitude;
        self.diffuse_transmission
            * (constant + sin_sun_altitude * (linear + sin_sun_altitude * square))
    }
}

pub(crate) struct Surface {
    normal: [f64; 3],
    slope: f64,
}

impl Surface {
    fn rising(east: f64, north: f64) -> Surface {
        let steepness = east.hypot(north);
        let up = 1.0 / steepness.hypot(1.0);
        Surface {
            normal: [-east * up, -north * up, up],
            slope: steepness.atan(),
        }
    }

    fn cosine_to(&self, direction: &[f64; 3]) -> f64 {
        self.normal
            .iter()
            .zip(direction)
            .map(|(normal, toward)| normal * toward)
            .sum()
    }

    fn diffuse_share(&self, sky_gradient: f64) -> f64 {
        // muneer 1990 as given by hofierka and suri 2002, equations 25 to 31
        let (sin_slope, cos_slope) = self.slope.sin_cos();
        (1.0 + cos_slope) / 2.0
            + (sin_slope - self.slope * cos_slope - PI * (self.slope / 2.0).sin().powi(2))
                * sky_gradient
    }

    fn diffuse_share_in_shadow(&self) -> f64 {
        self.diffuse_share(0.25227)
    }

    fn diffuse_share_in_sun(
        &self,
        [east, north, up]: [f64; 3],
        sun_altitude: f64,
        sin_incidence: f64,
        beam_transmittance: f64,
    ) -> f64 {
        // the low sun equation has no limit at slope 0, where the horizontal value applies
        if self.slope == 0.0 {
            return 1.0;
        }
        let toward_sun = if sun_altitude >= 0.1 {
            sin_incidence / up
        } else {
            let sin_slope_cos_azimuth_difference =
                (self.normal[0] * east + self.normal[1] * north) / east.hypot(north);
            sin_slope_cos_azimuth_difference / (0.1 - 0.008 * sun_altitude)
        };
        let sky_gradient =
            0.00263 - 0.712 * beam_transmittance - 0.6883 * beam_transmittance.powi(2);
        self.diffuse_share(sky_gradient) * (1.0 - beam_transmittance)
            + toward_sun * beam_transmittance
    }
}

fn surface_at<E>(
    dem: &Raster,
    row: usize,
    column: usize,
    place_of: &impl Fn(usize, usize) -> Result<CellOnEarth, E>,
) -> Result<Option<(CellOnEarth, Surface)>, E> {
    let (per_column, per_row) = gradient(dem, CellSpacing { x: 1.0, y: 1.0 }, row, column);
    if per_column.is_nan() || dem.is_nodata(dem.data()[row * dem.width() + column]) {
        return Ok(None);
    }
    let place = place_of(row, column)?;
    let (east, north) = place.rise_per_metre(per_column, per_row);
    Ok(Some((place, Surface::rising(east, north))))
}

#[derive(Debug, Clone, Copy, PartialEq)]
pub struct SunPosition {
    pub zenith_degrees: f64,
    pub azimuth_degrees: f64,
}

const BLOCK_CELLS: usize = 16;
pub(crate) const EARTH_RADIUS_METRES: f64 = 6_371_000.0;

pub(crate) struct Terrain {
    heights: Vec<f32>,
    width: usize,
    height: usize,
    highest: f64,
    block_columns: usize,
    highest_near_block: Vec<f32>,
}

impl Terrain {
    pub(crate) fn new(dem: &Raster) -> Terrain {
        let (width, height) = (dem.width(), dem.height());
        let heights: Vec<f32> = dem
            .data()
            .iter()
            .map(|&value| {
                if dem.is_nodata(value) {
                    f32::NAN
                } else {
                    value as f32
                }
            })
            .collect();
        let block_columns = width.div_ceil(BLOCK_CELLS);
        let block_rows = height.div_ceil(BLOCK_CELLS);
        let mut highest_near_block = vec![f32::NEG_INFINITY; block_columns * block_rows];
        for (row, cells) in heights.chunks_exact(width).enumerate() {
            let block_row = row / BLOCK_CELLS;
            for (block_column, cells) in cells.chunks(BLOCK_CELLS).enumerate() {
                let highest = cells.iter().copied().fold(f32::NEG_INFINITY, f32::max);
                for near_row in block_row.saturating_sub(1)..(block_row + 2).min(block_rows) {
                    for near_column in
                        block_column.saturating_sub(1)..(block_column + 2).min(block_columns)
                    {
                        let near = &mut highest_near_block[near_row * block_columns + near_column];
                        *near = near.max(highest);
                    }
                }
            }
        }
        Terrain {
            highest: f64::from(heights.iter().copied().fold(f32::NEG_INFINITY, f32::max)),
            heights,
            width,
            height,
            block_columns,
            highest_near_block,
        }
    }

    pub(crate) fn sunbeam(
        &self,
        (row, column): (usize, usize),
        place: &CellOnEarth,
        [east, north, up]: [f64; 3],
    ) -> Sunbeam<'_> {
        let (columns, rows) = place.columns_and_rows(east, north);
        let longest = columns.abs().max(rows.abs());
        Sunbeam {
            terrain: self,
            row: row as f64,
            column: column as f64,
            ground: f64::from(self.heights[row * self.width + column]),
            rows_per_step: rows / longest,
            columns_per_step: columns / longest,
            rise_per_step: up / longest,
            metres_per_step: east.hypot(north) / longest,
        }
    }

    fn height_on_grid_line(&self, row: f64, column: f64) -> f64 {
        let (top, west) = (row as usize, column as usize);
        let (past_row, past_column) = (row - top as f64, column - west as f64);
        let near = top * self.width + west;
        // one of row and column is whole, so the point lies between two cells
        let (far, past) = if past_row > 0.0 {
            (near + self.width, past_row)
        } else if past_column > 0.0 {
            (near + 1, past_column)
        } else {
            return f64::from(self.heights[near]);
        };
        let (near, far) = (f64::from(self.heights[near]), f64::from(self.heights[far]));
        near + (far - near) * past
    }
}

pub(crate) struct Sunbeam<'a> {
    terrain: &'a Terrain,
    row: f64,
    column: f64,
    ground: f64,
    rows_per_step: f64,
    columns_per_step: f64,
    rise_per_step: f64,
    metres_per_step: f64,
}

pub(crate) struct HeightsBelow {
    pub(crate) end_metres: f64,
    pub(crate) have_gaps: bool,
}

struct SunbeamPoint {
    row: f64,
    column: f64,
    height: f64,
}

impl Sunbeam<'_> {
    fn row_and_column(&self, step: usize) -> Option<(f64, f64)> {
        let along = step as f64;
        let row = self.row + along * self.rows_per_step;
        let column = self.column + along * self.columns_per_step;
        let inside = (0.0..=(self.terrain.height - 1) as f64).contains(&row)
            && (0.0..=(self.terrain.width - 1) as f64).contains(&column);
        inside.then_some((row, column))
    }

    fn point(&self, step: usize) -> Option<SunbeamPoint> {
        let along = step as f64;
        let (row, column) = self.row_and_column(step)?;
        let earth_drop = (along * self.metres_per_step).powi(2) / (2.0 * EARTH_RADIUS_METRES);
        let height = self.ground + along * self.rise_per_step + earth_drop;
        (height <= self.terrain.highest).then_some(SunbeamPoint {
            row,
            column,
            height,
        })
    }

    fn starts_below_the_ground(&self) -> bool {
        let rise_to = |rows: f64, columns: f64| {
            let beside = self
                .terrain
                .height_on_grid_line(self.row + rows, self.column + columns);
            beside - self.ground
        };
        // ground interpolated between four cells bends, and can be above the sunbeam beside the cell but not one step on
        let ground_rise_per_step = self.rows_per_step.abs()
            * rise_to(self.rows_per_step.signum(), 0.0)
            + self.columns_per_step.abs() * rise_to(0.0, self.columns_per_step.signum());
        ground_rise_per_step > self.rise_per_step
    }

    pub(crate) fn is_blocked(&self) -> bool {
        self.starts_below_the_ground() || self.is_blocked_from(1)
    }

    pub(crate) fn heights_below(&self) -> HeightsBelow {
        let mut below = HeightsBelow {
            end_metres: 0.0,
            have_gaps: false,
        };
        let mut is_in_gap = false;
        let places = (1..).map_while(|step| Some((step, self.row_and_column(step)?)));
        for (step, (row, column)) in places {
            if self.terrain.height_on_grid_line(row, column).is_nan() {
                is_in_gap = true;
                continue;
            }
            below.end_metres = step as f64 * self.metres_per_step;
            below.have_gaps |= is_in_gap;
        }
        below
    }

    fn first_step_out_of_the_hillside(&self) -> usize {
        let mut step = 1;
        while let Some(point) = self.point(step)
            && self.terrain.height_on_grid_line(point.row, point.column) > point.height
        {
            step += 1;
        }
        step
    }

    fn is_blocked_from(&self, first_step: usize) -> bool {
        let mut step = first_step;
        while let Some(point) = self.point(step) {
            let block = point.row as usize / BLOCK_CELLS * self.terrain.block_columns
                + point.column as usize / BLOCK_CELLS;
            if point.height > f64::from(self.terrain.highest_near_block[block]) {
                step += BLOCK_CELLS;
                continue;
            }
            if self.terrain.height_on_grid_line(point.row, point.column) > point.height {
                return true;
            }
            step += 1;
        }
        false
    }
}

#[derive(Debug, Clone)]
pub struct SunOnSlopes {
    pub incidence_cosine: Raster,
    pub shaded: Raster,
}

pub fn sun_on_slopes<E>(
    dem: &Raster,
    sun: SunPosition,
    (rows, columns): (Range<usize>, Range<usize>),
    place_of: impl Fn(usize, usize) -> Result<CellOnEarth, E>,
) -> Result<SunOnSlopes, E> {
    let (sin_zenith, cos_zenith) = sun.zenith_degrees.to_radians().sin_cos();
    let (sin_azimuth, cos_azimuth) = sun.azimuth_degrees.to_radians().sin_cos();
    let toward_sun = [
        sin_zenith * sin_azimuth,
        sin_zenith * cos_azimuth,
        cos_zenith,
    ];
    let terrain = Terrain::new(dem);
    let nothing = Raster::new(columns.len(), rows.len(), dem.cell_size, f64::NAN);
    let mut result = SunOnSlopes {
        incidence_cosine: nothing.clone(),
        shaded: nothing,
    };
    let has_neighbours = |row: usize, column: usize| {
        (1..dem.height().saturating_sub(1)).contains(&row)
            && (1..dem.width().saturating_sub(1)).contains(&column)
    };
    for row in rows.clone() {
        for column in columns.clone() {
            if !has_neighbours(row, column) {
                continue;
            }
            let Some((place, surface)) = surface_at(dem, row, column, &place_of)? else {
                continue;
            };
            let cosine = surface.cosine_to(&toward_sun);
            let is_blocked = || {
                let sunbeam = terrain.sunbeam((row, column), &place, toward_sun);
                sunbeam.is_blocked()
            };
            // cosines interpolated between a slope that faces away and a cast shadow can be above 0
            let is_shaded = cosine <= 0.0 || (sin_zenith > 0.0 && is_blocked());
            let (row, column) = (row - rows.start, column - columns.start);
            result.incidence_cosine.set(row, column, cosine);
            result
                .shaded
                .set(row, column, f64::from(u8::from(is_shaded)));
        }
    }
    Ok(result)
}

pub(crate) const HOURS_PER_RADIAN: f64 = 12.0 / PI;
pub(crate) const LONGEST_TIME_STEP_HOURS: f64 = 5.0 / 60.0;

pub(crate) struct LitTerrain {
    terrain: Terrain,
    atmosphere: Atmosphere,
    albedo: f64,
}

pub(crate) struct CellTotals {
    pub(crate) watt_hours: f64,
    pub(crate) sun_hours: f64,
}

impl LitTerrain {
    pub(crate) fn new(dem: &Raster, sky: ClearSky) -> LitTerrain {
        LitTerrain {
            terrain: Terrain::new(dem),
            atmosphere: Atmosphere::new(sky.linke_turbidity),
            albedo: sky.albedo,
        }
    }

    pub(crate) fn totals_of_day(
        &self,
        sun: &SunOfDay,
        cell: (usize, usize),
        place: &CellOnEarth,
        surface: &Surface,
    ) -> CellTotals {
        let elevation = f64::from(self.terrain.heights[cell.0 * self.terrain.width + cell.1]);
        let pressure_ratio = (-elevation / 8434.5).exp();
        let (sin_latitude, cos_latitude) = place.latitude_degrees.to_radians().sin_cos();
        let sunset = sun.sunset_hour_angle(sin_latitude, cos_latitude);
        let steps = (2.0 * sunset * HOURS_PER_RADIAN / LONGEST_TIME_STEP_HOURS).ceil();
        let step_angle = 2.0 * sunset / steps;
        let step_hours = step_angle * HOURS_PER_RADIAN;
        let ground_share = self.albedo * (1.0 - surface.slope.cos()) / 2.0;
        let shadow_diffuse_share = surface.diffuse_share_in_shadow();
        let mut totals = CellTotals {
            watt_hours: 0.0,
            sun_hours: 0.0,
        };
        for step in 0..steps as usize {
            let hour_angle = step_angle * (step as f64 + 0.5) - sunset;
            let toward_sun = sun.direction(hour_angle, sin_latitude, cos_latitude);
            let sin_altitude = toward_sun[2];
            let sin_incidence = surface.cosine_to(&toward_sun);
            let diffuse = self.atmosphere.diffuse_transmittance(sin_altitude);
            let faces_sun = sin_incidence > 0.0;
            let sunbeam = self.terrain.sunbeam(cell, place, toward_sun);
            let is_shaded = if faces_sun {
                sunbeam.is_blocked()
            } else {
                sunbeam.is_blocked_from(sunbeam.first_step_out_of_the_hillside())
            };
            let share_above_atmosphere = if is_shaded {
                diffuse * (shadow_diffuse_share + ground_share)
            } else {
                let altitude = sin_altitude.asin();
                let beam = self.atmosphere.beam_transmittance(altitude, pressure_ratio);
                let reflected = ground_share * (beam * sin_altitude + diffuse);
                if faces_sun {
                    totals.sun_hours += step_hours;
                    beam * sin_incidence
                        + diffuse
                            * surface.diffuse_share_in_sun(
                                toward_sun,
                                altitude,
                                sin_incidence,
                                beam,
                            )
                        + reflected
                } else {
                    diffuse * shadow_diffuse_share + reflected
                }
            };
            totals.watt_hours +=
                sun.irradiance_above_atmosphere * share_above_atmosphere * step_hours;
        }
        totals
    }
}

pub fn daily_sun<E: Send>(
    dem: &Raster,
    days_since_2000: i64,
    sky: ClearSky,
    place_of: impl Fn(usize, usize) -> Result<CellOnEarth, E> + Sync,
) -> Result<DailySun, E> {
    let lit = LitTerrain::new(dem, sky);
    let [watt_hours_per_square_metre, direct_sun_hours] =
        sun_on_cells(dem, place_of, |cell, place, surface| {
            let coordinates = SolarCoordinates::at_noon(days_since_2000, place.longitude_degrees);
            let totals = lit.totals_of_day(&SunOfDay::of(&coordinates), cell, place, surface);
            [totals.watt_hours, totals.sun_hours]
        })?;
    Ok(DailySun {
        watt_hours_per_square_metre,
        direct_sun_hours,
    })
}

pub(crate) fn sun_on_cells<E: Send, const BANDS: usize>(
    dem: &Raster,
    place_of: impl Fn(usize, usize) -> Result<CellOnEarth, E> + Sync,
    values_of: impl Fn((usize, usize), &CellOnEarth, &Surface) -> [f64; BANDS] + Sync,
) -> Result<[Raster; BANDS], E> {
    let (width, height) = (dem.width(), dem.height());
    let mut result = [(); BANDS].map(|()| Raster::new(width, height, dem.cell_size, dem.nodata));
    if width < 3 || height < 3 {
        return Ok(result);
    }
    let mut rows_of_bands = result
        .each_mut()
        .map(|band| band.data_mut().chunks_mut(width));
    let rows = (0..height)
        .map(|row| {
            let bands = rows_of_bands.each_mut();
            (
                row,
                bands.map(|rows| rows.next().expect("every band has the rows of the dem")),
            )
        })
        .skip(1)
        .take(height - 2);
    let rows = Mutex::new(rows);
    let compute_rows = || {
        loop {
            let Some((row, mut bands)) = rows.lock().unwrap().next() else {
                return Ok(());
            };
            for column in 1..width - 1 {
                let Some((place, surface)) = surface_at(dem, row, column, &place_of)? else {
                    continue;
                };
                let values = values_of((row, column), &place, &surface);
                for (band, value) in bands.iter_mut().zip(values) {
                    band[column] = value;
                }
            }
        }
    };
    let threads = std::thread::available_parallelism().map_or(1, |threads| threads.get());
    if threads == 1 {
        // wasm32-unknown-unknown panics when a thread is spawned
        compute_rows()?;
    } else {
        std::thread::scope(|scope| {
            let workers: Vec<_> = (0..threads.min(height - 2))
                .map(|_| scope.spawn(compute_rows))
                .collect();
            workers
                .into_iter()
                .try_for_each(|worker| worker.join().unwrap())
        })?;
    }
    Ok(result)
}

#[cfg(test)]
mod tests {
    use std::convert::Infallible;

    use super::*;

    // days from 1 january 2000 to 21 june, 21 december and 21 march 2026
    const JUNE_SOLSTICE: i64 = 9668;
    const DECEMBER_SOLSTICE: i64 = 9851;
    const MARCH_EQUINOX: i64 = 9576;
    const DEFAULT_SKY: ClearSky = ClearSky {
        linke_turbidity: 3.0,
        albedo: 0.2,
    };

    fn north_up(latitude_degrees: f64, cell_metres: f64) -> CellOnEarth {
        CellOnEarth {
            longitude_degrees: 0.0,
            latitude_degrees,
            to_next_column: GroundOffset {
                east: cell_metres,
                north: 0.0,
            },
            to_next_row: GroundOffset {
                east: 0.0,
                north: -cell_metres,
            },
        }
    }

    fn grid(side: usize, height: impl Fn(f64, f64) -> f64) -> Raster {
        let values = (0..side * side)
            .map(|index| height((index / side) as f64, (index % side) as f64))
            .collect();
        Raster::from_vec(side, side, values, 1.0, -9999.0).unwrap()
    }

    fn sun_everywhere_at(
        place: CellOnEarth,
        dem: &Raster,
        days_since_2000: i64,
        sky: ClearSky,
    ) -> DailySun {
        daily_sun(dem, days_since_2000, sky, |_, _| Ok::<_, Infallible>(place)).unwrap()
    }

    fn middle_of(dem: &Raster, days_since_2000: i64, place: CellOnEarth) -> (f64, f64) {
        let sun = sun_everywhere_at(place, dem, days_since_2000, DEFAULT_SKY);
        let middle = dem.width() / 2;
        (
            sun.watt_hours_per_square_metre.get(middle, middle).unwrap(),
            sun.direct_sun_hours.get(middle, middle).unwrap(),
        )
    }

    #[test]
    fn the_sun_stands_where_the_published_example_puts_it() {
        // meeus, astronomical algorithms, example 25.a, 0 hours on 13 october 1992, which is noon at 180 degrees east
        let sun = SunOfDay::of(&SolarCoordinates::at_noon(-2636, 180.0));
        let declination = sun.sin_declination.asin().to_degrees();
        assert!((declination + 7.78507).abs() < 0.01, "{declination}");
        let astronomical_units = (SOLAR_CONSTANT / sun.irradiance_above_atmosphere).sqrt();
        assert!(
            (astronomical_units - 0.99766).abs() < 1e-4,
            "{astronomical_units}"
        );
    }

    #[test]
    fn tilted_planes_get_the_energy_the_published_equations_give() {
        // energy and hours come from hofierka and suri 2002 and the sun of meeus chapter 25, summed every 10 seconds
        #[rustfmt::skip]
        let planes = [
            // latitude, slope, compass direction it faces, day, watt hours, sun hours
            (46.0, 0.0, 0.0, JUNE_SOLSTICE, 8821.30, 15.556),
            (46.0, 30.0, 180.0, JUNE_SOLSTICE, 8571.87, 12.950),
            (46.0, 30.0, 0.0, JUNE_SOLSTICE, 7236.40, 15.556),
            (46.0, 30.0, 180.0, DECEMBER_SOLSTICE, 3776.18, 8.444),
            (46.0, 30.0, 0.0, DECEMBER_SOLSTICE, 439.39, 0.0),
            (46.0, 60.0, 90.0, MARCH_EQUINOX, 4641.57, 7.492),
            (-35.0, 20.0, 0.0, JUNE_SOLSTICE, 4554.58, 9.644),
            (-35.0, 20.0, 180.0, JUNE_SOLSTICE, 1130.71, 6.900),
            (80.0, 20.0, 90.0, JUNE_SOLSTICE, 8097.18, 24.0),
            (80.0, 20.0, 90.0, DECEMBER_SOLSTICE, 0.0, 0.0),
        ];
        for (latitude_degrees, slope, faces, day, energy, hours) in planes {
            let turned = CellOnEarth {
                longitude_degrees: 0.0,
                latitude_degrees,
                to_next_column: GroundOffset {
                    east: -4.0,
                    north: -20.0,
                },
                to_next_row: GroundOffset {
                    east: -35.0,
                    north: 3.0,
                },
            };
            for place in [north_up(latitude_degrees, 10.0), turned] {
                let (sin_faces, cos_faces) = f64::to_radians(faces).sin_cos();
                let steepness = f64::to_radians(slope).tan();
                let plane = grid(41, |row, column| {
                    let (rows, columns) = (row - 20.0, column - 20.0);
                    let east = columns * place.to_next_column.east + rows * place.to_next_row.east;
                    let north =
                        columns * place.to_next_column.north + rows * place.to_next_row.north;
                    -steepness * (east * sin_faces + north * cos_faces)
                });
                let (found_energy, found_hours) = middle_of(&plane, day, place);
                let case =
                    format!("latitude {latitude_degrees} slope {slope} facing {faces} day {day}");
                assert!(
                    (found_energy - energy).abs() <= 0.002 * energy,
                    "{case}: {found_energy} is not {energy}"
                );
                assert!(
                    (found_hours - hours).abs() < 0.09,
                    "{case}: {found_hours} hours are not {hours}"
                );
            }
        }
    }

    #[test]
    fn thinner_air_lets_more_sun_through() {
        let (energy, _) = middle_of(&grid(3, |_, _| 3000.0), JUNE_SOLSTICE, north_up(46.0, 30.0));
        assert!((energy - 9637.59).abs() < 10.0, "{energy}");
    }

    #[test]
    fn a_slope_reflects_its_share_of_all_light_on_the_level_ground() {
        // a slope of 60 degrees faces (1 - cos 60) / 2 of the ground, a quarter
        let place = north_up(46.0, 10.0);
        let bright_ground = ClearSky {
            albedo: 1.0,
            ..DEFAULT_SKY
        };
        let black_ground = ClearSky {
            albedo: 0.0,
            ..DEFAULT_SKY
        };
        let wall_in_the_south = |row: f64| if row >= 60.0 { 400.0 } else { 0.0 };
        let level = grid(81, |_, _| 0.0);
        // the ridge is two cells south of the middle, and the ground past it is lower than the middle
        let north_slope = grid(81, |row, _| {
            if row > 42.0 {
                -100.0
            } else {
                (row - 40.0) * 10.0 * 3f64.sqrt()
            }
        });
        let shaded_level = grid(81, |row, _| wall_in_the_south(row));
        let shaded_north_slope = grid(81, |row, column| {
            north_slope.get(row as usize, column as usize).unwrap() + wall_in_the_south(row)
        });
        let energy = |dem: &Raster, sky: ClearSky| {
            sun_everywhere_at(place, dem, DECEMBER_SOLSTICE, sky)
                .watt_hours_per_square_metre
                .get(40, 40)
                .unwrap()
        };
        let quarter_of_the_level = [(&level, &north_slope), (&shaded_level, &shaded_north_slope)]
            .map(|(level, slope)| {
                let reflected = energy(slope, bright_ground) - energy(slope, black_ground);
                let quarter = energy(level, black_ground) / 4.0;
                assert!((reflected - quarter).abs() < 1e-6, "{reflected} {quarter}");
                quarter
            });
        // the wall takes the direct light, which is more than half of the light on level ground that day
        assert!(quarter_of_the_level[1] < 0.5 * quarter_of_the_level[0]);
    }

    fn wall_east_of_the_middle(side: usize, cells_away: usize, wall_height: f64) -> Raster {
        // as long to each side as it is far away, so it covers a quarter of the pole's horizon
        let middle = side / 2;
        grid(side, |row, column| {
            let in_wall = column == (middle + cells_away) as f64
                && (row - middle as f64).abs() <= cells_away as f64;
            if in_wall { wall_height } else { 0.0 }
        })
    }

    #[test]
    fn at_the_pole_a_wall_takes_the_hours_its_width_covers() {
        // the june sun circles the pole at 23.4 degrees, which clears 87 m at a distance of 200 m
        let pole = north_up(90.0, 10.0);
        let with_wall = |height| {
            middle_of(
                &wall_east_of_the_middle(81, 20, height),
                JUNE_SOLSTICE,
                pole,
            )
        };
        let (open_energy, open_hours) = with_wall(80.0);
        let (shaded_energy, shaded_hours) = with_wall(200.0);
        assert!((open_hours - 24.0).abs() < 1e-9, "{open_hours}");
        assert!((shaded_hours - 18.0).abs() < 0.2, "{shaded_hours}");
        assert!(
            shaded_energy < 0.85 * open_energy && shaded_energy > 0.75 * open_energy,
            "{shaded_energy} of {open_energy}"
        );
    }

    #[test]
    fn ground_that_rises_beside_the_cell_hides_the_sun_between_the_neighbours() {
        // the four neighbours are higher and the corners level, toward the corners the ground first rises by 1.41 times
        // the slope to a neighbour, and the june sun at the pole stands at a slope of 0.4335
        let hours_between = |neighbour_height: f64| {
            let dem = grid(3, |row, column| {
                let is_neighbour = (row + column) % 2.0 == 1.0;
                if is_neighbour { neighbour_height } else { 0.0 }
            });
            middle_of(&dem, JUNE_SOLSTICE, north_up(90.0, 10.0)).1
        };
        assert_eq!(hours_between(5.0), 0.0);
        assert!((hours_between(3.0) - 24.0).abs() < 1e-9);
    }

    #[test]
    fn a_wall_just_past_the_neighbouring_block_still_casts_its_shadow() {
        // from column 110 the first sample is the last column of its block, and the wall stands in column 128, two blocks on
        let dem = wall_east_of_the_middle(221, 18, 300.0);
        let (_, hours) = middle_of(&dem, JUNE_SOLSTICE, north_up(90.0, 10.0));
        assert!((hours - 18.0).abs() < 0.2, "{hours}");
    }

    #[test]
    fn a_far_wall_sinks_below_the_horizon_of_a_round_earth() {
        // on 25 march 2026 the sun circles the pole at 1.927 degrees, 3365 m high at 100 km, and the earth drops 785 m there
        let pole = north_up(90.0, 5000.0);
        let hours_behind =
            |height| middle_of(&wall_east_of_the_middle(81, 20, height), 9580, pole).1;
        let (sunk, higher) = (hours_behind(4000.0), hours_behind(4300.0));
        assert!((sunk - 24.0).abs() < 1e-9, "{sunk}");
        assert!(higher < 23.0, "{higher}");
    }

    #[test]
    fn cells_without_a_height_cast_no_shadow_and_get_no_energy() {
        let mut dem = wall_east_of_the_middle(81, 20, 9999.0);
        dem.nodata = 9999.0;
        let pole = north_up(90.0, 10.0);
        let sun = sun_everywhere_at(pole, &dem, JUNE_SOLSTICE, DEFAULT_SKY);
        assert!((sun.direct_sun_hours.get(40, 40).unwrap() - 24.0).abs() < 1e-9);
        for band in [&sun.watt_hours_per_square_metre, &sun.direct_sun_hours] {
            for (row, column) in [(0, 40), (40, 0), (40, 59), (40, 60), (40, 61)] {
                assert_eq!(band.get(row, column), Some(9999.0), "{row} {column}");
            }
        }
    }

    #[test]
    fn a_cell_that_cannot_be_placed_on_earth_is_an_error() {
        let error = daily_sun(
            &grid(5, |_, _| 0.0),
            JUNE_SOLSTICE,
            DEFAULT_SKY,
            |row, column| {
                if (row, column) == (2, 3) {
                    Err("no place")
                } else {
                    Ok(north_up(46.0, 10.0))
                }
            },
        );
        assert_eq!(error.unwrap_err(), "no place");
    }

    #[test]
    fn the_sun_incidence_cosine_follows_the_angle_between_slope_and_sun() {
        let cosine = |steepness_degrees: f64, facing_degrees: f64, turned_degrees: f64| {
            // columns of 10 m and rows of 20 m on a grid turned clockwise from north
            let (sin_turn, cos_turn) = turned_degrees.to_radians().sin_cos();
            let place = CellOnEarth {
                to_next_column: GroundOffset {
                    east: 10.0 * cos_turn,
                    north: -10.0 * sin_turn,
                },
                to_next_row: GroundOffset {
                    east: -20.0 * sin_turn,
                    north: -20.0 * cos_turn,
                },
                ..north_up(46.0, 10.0)
            };
            let fall = steepness_degrees.to_radians().tan();
            let (sin_facing, cos_facing) = facing_degrees.to_radians().sin_cos();
            let dem = grid(3, |row, column| {
                let along =
                    |offset: GroundOffset| offset.east * sin_facing + offset.north * cos_facing;
                -fall * (column * along(place.to_next_column) + row * along(place.to_next_row))
            });
            let sun = SunPosition {
                zenith_degrees: 40.0,
                azimuth_degrees: 150.0,
            };
            let cosines = sun_on_slopes(&dem, sun, (0..3, 0..3), |_, _| Ok::<_, Infallible>(place))
                .unwrap()
                .incidence_cosine;
            assert!(cosines.get(0, 1).unwrap().is_nan());
            cosines.get(1, 1).unwrap()
        };
        for (steepness, facing, degrees_to_the_sun) in
            [(0.0, 0.0, 40.0), (30.0, 150.0, 10.0), (60.0, 330.0, 100.0)]
        {
            for turned in [0.0, 25.0] {
                let found = cosine(steepness, facing, turned);
                let expected = f64::to_radians(degrees_to_the_sun).cos();
                assert!((found - expected).abs() < 1e-9, "{found} {expected}");
            }
        }
    }

    #[test]
    fn a_wall_shades_the_ground_behind_it_as_far_as_its_shadow_reaches() {
        // the sun stands in the south at 45 degrees, so a wall 95 m high in row 30 shades 9 cells of 10 m north of it
        let dem = grid(41, |row, _| if row == 30.0 { 95.0 } else { 0.0 });
        let sun = SunPosition {
            zenith_degrees: 45.0,
            azimuth_degrees: 180.0,
        };
        let place = north_up(46.0, 10.0);
        let shaded_rows = |rows: Range<usize>| -> Vec<usize> {
            let shadow = sun_on_slopes(&dem, sun, (rows.clone(), 20..21), |_, _| {
                Ok::<_, Infallible>(place)
            })
            .unwrap()
            .shaded;
            rows.clone()
                .filter(|row| shadow.get(row - rows.start, 0) == Some(1.0))
                .collect()
        };
        // row 29 lies on the wall's foot and faces away from the sun
        assert_eq!(shaded_rows(1..40), (21..30).collect::<Vec<_>>());
        assert_eq!(shaded_rows(18..24), [21, 22, 23]);
    }
}
