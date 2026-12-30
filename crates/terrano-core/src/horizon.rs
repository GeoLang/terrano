use std::f64::consts::FRAC_PI_2;
use std::ops::Range;

use crate::Raster;
use crate::solar::{
    CellOnEarth, EARTH_RADIUS_METRES, HOURS_PER_RADIAN, LONGEST_TIME_STEP_HOURS, SolarCoordinates,
    SunOfDay, Terrain,
};

#[derive(Debug, Clone, Copy, PartialEq)]
pub struct Horizon {
    pub height_degrees: f64,
    pub heights_end_metres: f64,
    pub crosses_gap: bool,
}

impl Horizon {
    pub fn hides_from_metres(&self, rise_metres: f64) -> f64 {
        // ground that rises this far above the point stays under the horizon from the result on
        let steepness = self.height_degrees.to_radians().tan();
        let sunk_by_the_earth = 2.0 * rise_metres.max(0.0) / EARTH_RADIUS_METRES;
        EARTH_RADIUS_METRES * ((steepness.powi(2) + sunk_by_the_earth).sqrt() - steepness)
    }
}

#[derive(Debug, Clone, PartialEq)]
pub struct SunPath {
    // from 0 hours utc of the date, before 0 or after 24 far from the meridian of greenwich
    pub above_terrain_utc_hours: Vec<Range<f64>>,
    pub hours_above_level_horizon: f64,
}

impl SunPath {
    pub fn hours_above_terrain(&self) -> f64 {
        let periods = self.above_terrain_utc_hours.iter();
        // rust sums an empty list of floats to -0.0
        periods.fold(0.0, |hours, period| hours + period.end - period.start)
    }
}

pub struct PointOnTerrain {
    terrain: Terrain,
    cell: (usize, usize),
    place: CellOnEarth,
}

impl PointOnTerrain {
    pub fn new(dem: &Raster, cell: (usize, usize), place: CellOnEarth) -> Option<PointOnTerrain> {
        let (row, column) = cell;
        let has_height = |row, column| {
            let height = dem.get(row, column);
            height.is_some_and(|height| !dem.is_nodata(height))
        };
        // sunbeams start on the ground between the cell and its neighbours
        let (first_row, first_column) = (row.checked_sub(1)?, column.checked_sub(1)?);
        let mut around = (first_row..=row + 1)
            .flat_map(|row| (first_column..=column + 1).map(move |column| (row, column)));
        if !around.all(|(row, column)| has_height(row, column)) {
            return None;
        }
        Some(PointOnTerrain {
            terrain: Terrain::new(dem),
            cell,
            place,
        })
    }

    fn sees(&self, toward: [f64; 3]) -> bool {
        !self
            .terrain
            .sunbeam(self.cell, &self.place, toward)
            .is_blocked()
    }

    pub fn horizon(&self, azimuth_degrees: f64) -> Horizon {
        const HALVINGS: usize = 32;
        let (east, north) = azimuth_degrees.to_radians().sin_cos();
        let sees_at = |height: f64| {
            let (up, level) = height.sin_cos();
            self.sees([level * east, level * north, up])
        };
        let mut height = 0.0;
        if !sees_at(0.0) {
            let mut clear = FRAC_PI_2;
            for _ in 0..HALVINGS {
                let middle = (height + clear) / 2.0;
                if sees_at(middle) {
                    clear = middle;
                } else {
                    height = middle;
                }
            }
        }
        let level = self
            .terrain
            .sunbeam(self.cell, &self.place, [east, north, 0.0]);
        let below = level.heights_below();
        Horizon {
            height_degrees: height.to_degrees(),
            heights_end_metres: below.end_metres,
            crosses_gap: below.have_gaps,
        }
    }

    pub fn sun_path(&self, days_since_2000: i64) -> SunPath {
        const HALVINGS: usize = 16;
        let coordinates = SolarCoordinates::at_noon(days_since_2000, self.place.longitude_degrees);
        let sun = SunOfDay::of(&coordinates);
        let (sin_latitude, cos_latitude) = self.place.latitude_degrees.to_radians().sin_cos();
        let sunset = sun.sunset_hour_angle(sin_latitude, cos_latitude);
        let is_out = |angle: f64| self.sees(sun.direction(angle, sin_latitude, cos_latitude));
        let switch_between = |mut before: f64, mut after: f64, is_out_after: bool| {
            for _ in 0..HALVINGS {
                let middle = (before + after) / 2.0;
                if is_out(middle) == is_out_after {
                    after = middle;
                } else {
                    before = middle;
                }
            }
            (before + after) / 2.0
        };
        let steps = (2.0 * sunset * HOURS_PER_RADIAN / LONGEST_TIME_STEP_HOURS).ceil();
        let step_angle = 2.0 * sunset / steps;
        let mut switches = Vec::new();
        let (mut before, mut was_out) = (-sunset, false);
        for step in 0..steps as usize {
            let angle = step_angle * (step as f64 + 0.5) - sunset;
            let is_out = is_out(angle);
            if is_out != was_out {
                switches.push(switch_between(before, angle, is_out));
            }
            (before, was_out) = (angle, is_out);
        }
        if was_out {
            switches.push(switch_between(before, sunset, false));
        }
        let utc_noon =
            12.0 - self.place.longitude_degrees / 15.0 - coordinates.equation_of_time_hours();
        let utc_hours = |angle: f64| utc_noon + angle * HOURS_PER_RADIAN;
        let (periods, _) = switches.as_chunks::<2>();
        SunPath {
            above_terrain_utc_hours: periods
                .iter()
                .map(|[start, end]| utc_hours(*start)..utc_hours(*end))
                .collect(),
            hours_above_level_horizon: 2.0 * sunset * HOURS_PER_RADIAN,
        }
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::solar::GroundOffset;

    // days from 1 january 2000 to 21 june and 11 february 2026
    const JUNE_SOLSTICE: i64 = 9668;
    const FEBRUARY: i64 = 9538;
    const MIDDLE: usize = 100;
    const CELL_METRES: f64 = 10.0;

    fn north_up(longitude_degrees: f64, latitude_degrees: f64) -> CellOnEarth {
        CellOnEarth {
            longitude_degrees,
            latitude_degrees,
            to_next_column: GroundOffset {
                east: CELL_METRES,
                north: 0.0,
            },
            to_next_row: GroundOffset {
                east: 0.0,
                north: -CELL_METRES,
            },
        }
    }

    // metres east and north of the middle
    fn ground(height: impl Fn(f64, f64) -> f64) -> Raster {
        let side = 2 * MIDDLE + 1;
        let offset = |index: usize| (index as f64 - MIDDLE as f64) * CELL_METRES;
        let heights = (0..side * side)
            .map(|index| height(offset(index % side), -offset(index / side)))
            .collect();
        Raster::from_vec(side, side, heights, CELL_METRES, -9999.0).unwrap()
    }

    fn middle_of(dem: &Raster, place: CellOnEarth) -> PointOnTerrain {
        PointOnTerrain::new(dem, (MIDDLE, MIDDLE), place).unwrap()
    }

    // a wall 500 m away in the east, 200 m high
    fn wall_in_the_east(east: f64) -> f64 {
        if (495.0..515.0).contains(&east) {
            200.0
        } else {
            0.0
        }
    }

    #[test]
    fn a_long_wall_has_the_height_its_distance_in_each_direction_gives() {
        let dem = ground(|east, _| wall_in_the_east(east));
        let point = middle_of(&dem, north_up(0.0, 46.0));
        for azimuth in [90.0, 60.0, 45.0, 120.0] {
            let distance = 500.0 / f64::to_radians(azimuth).sin();
            let expected = (200.0 / distance).atan().to_degrees();
            let found = point.horizon(azimuth).height_degrees;
            assert!((found - expected).abs() < 0.02, "{azimuth}: {found}");
        }
        let behind = point.horizon(270.0);
        assert_eq!(behind.height_degrees, 0.0);
        assert!((behind.heights_end_metres - 1000.0).abs() < 1e-6);
        assert!(!behind.crosses_gap);
    }

    #[test]
    fn a_direction_is_that_of_the_compass_on_a_turned_grid() {
        // columns run 30 degrees south of east, so the wall in the columns is square to 120 degrees
        let dem = ground(|along_columns, _| wall_in_the_east(along_columns));
        let (sin_turn, cos_turn) = 30f64.to_radians().sin_cos();
        let turned = CellOnEarth {
            to_next_column: GroundOffset {
                east: CELL_METRES * cos_turn,
                north: -CELL_METRES * sin_turn,
            },
            to_next_row: GroundOffset {
                east: -CELL_METRES * sin_turn,
                north: -CELL_METRES * cos_turn,
            },
            ..north_up(0.0, 46.0)
        };
        let point = middle_of(&dem, turned);
        let square_to_the_wall = 0.4f64.atan().to_degrees();
        assert!((point.horizon(120.0).height_degrees - square_to_the_wall).abs() < 0.02);
        assert!(point.horizon(90.0).height_degrees < square_to_the_wall - 1.0);
    }

    #[test]
    fn the_horizon_uphill_is_the_slope_and_downhill_it_is_level() {
        let slope = f64::to_radians(20.0).tan();
        let dem = ground(|_, north| north * slope);
        let point = middle_of(&dem, north_up(0.0, 46.0));
        // the plane sinks by half a second of arc over its 1000 m
        assert!((point.horizon(0.0).height_degrees - 20.0).abs() < 0.001);
        assert_eq!(point.horizon(180.0).height_degrees, 0.0);
    }

    #[test]
    fn gaps_hide_nothing_and_the_last_height_ends_the_search() {
        let dem = ground(|east, _| match east {
            495.0..515.0 | 800.0.. => -9999.0,
            _ => 0.0,
        });
        let east = middle_of(&dem, north_up(0.0, 46.0)).horizon(90.0);
        assert_eq!(east.height_degrees, 0.0);
        assert!(east.crosses_gap);
        assert!((east.heights_end_metres - 790.0).abs() < 1e-6);
    }

    #[test]
    fn a_far_summit_hides_behind_the_horizon_at_the_distance_the_earth_and_the_angle_give() {
        let horizon = |height_degrees| Horizon {
            height_degrees,
            heights_end_metres: 0.0,
            crosses_gap: false,
        };
        // over a level horizon a summit of 1000 m sinks at sqrt(2 * 6371 km * 1 km)
        let level = horizon(0.0).hides_from_metres(1000.0);
        assert!((level - 112_880.0).abs() < 10.0, "{level}");
        // at 45 degrees it is as far as it is high
        let steep = horizon(45.0).hides_from_metres(1000.0);
        assert!((steep - 1000.0).abs() < 0.1, "{steep}");
        assert_eq!(horizon(0.0).hides_from_metres(-5.0), 0.0);
    }

    #[test]
    fn the_sun_rises_and_sets_over_a_level_plain_when_the_almanac_puts_it_there() {
        // equation of time 14.2 minutes behind on 11 february, declination -14.0 degrees
        let point = middle_of(&ground(|_, _| 0.0), north_up(7.5, 46.0));
        let sun = point.sun_path(FEBRUARY);
        let [day] = sun.above_terrain_utc_hours.as_slice() else {
            panic!("{sun:?}");
        };
        let half_a_day = (f64::to_radians(46.0).tan() * f64::to_radians(14.0).tan()).acos();
        let half_a_day = half_a_day.to_degrees() / 15.0;
        let noon = 12.0 - 0.5 + 14.2 / 60.0;
        assert!((day.start - (noon - half_a_day)).abs() < 0.03, "{day:?}");
        assert!((day.end - (noon + half_a_day)).abs() < 0.03, "{day:?}");
        assert!((sun.hours_above_terrain() - sun.hours_above_level_horizon).abs() < 1e-3);
    }

    #[test]
    fn a_wall_in_the_east_delays_the_sunrise_until_the_sun_stands_above_it() {
        let dem = ground(|east, _| wall_in_the_east(east));
        let place = north_up(0.0, 46.0);
        let point = middle_of(&dem, place);
        let sun = point.sun_path(JUNE_SOLSTICE);
        let [day] = sun.above_terrain_utc_hours.as_slice() else {
            panic!("{sun:?}");
        };
        // 21 june 2026 has a declination of 23.44 degrees and an equation of time of -1.8 minutes
        let (sin_declination, cos_declination) = f64::to_radians(23.44).sin_cos();
        let (sin_latitude, cos_latitude) = f64::to_radians(46.0).sin_cos();
        let angle = f64::to_radians(15.0 * (day.start - 12.0 - 1.8 / 60.0));
        let up = sin_latitude * sin_declination + cos_latitude * cos_declination * angle.cos();
        let east = -cos_declination * angle.sin();
        // up / east is the rise toward the wall for each metre toward it
        assert!((up / east - 0.4).abs() < 0.01, "{}", up / east);
        let lost = sun.hours_above_level_horizon - sun.hours_above_terrain();
        assert!(lost > 1.5, "{lost}");
    }

    #[test]
    fn a_tower_at_the_pole_splits_the_day_of_24_hours() {
        // 100 m wide at 500 m, 11.4 degrees or 0.76 hours of the june sun at 23.4 degrees
        let dem = ground(|east, north| {
            if north.abs() <= 45.0 {
                2.0 * wall_in_the_east(east)
            } else {
                0.0
            }
        });
        let sun = middle_of(&dem, north_up(0.0, 90.0)).sun_path(JUNE_SOLSTICE);
        assert_eq!(sun.hours_above_level_horizon, 24.0);
        assert_eq!(sun.above_terrain_utc_hours.len(), 2);
        let hidden = 24.0 - sun.hours_above_terrain();
        assert!((0.6..0.9).contains(&hidden), "{hidden}");
        let polar_night = middle_of(&dem, north_up(0.0, 90.0)).sun_path(JUNE_SOLSTICE + 183);
        assert!(polar_night.above_terrain_utc_hours.is_empty());
        assert_eq!(polar_night.hours_above_level_horizon, 0.0);
        assert!(polar_night.hours_above_terrain().is_sign_positive());
    }

    #[test]
    fn a_point_beside_no_height_has_no_horizon() {
        let dem = ground(|east, _| if east == 10.0 { -9999.0 } else { 0.0 });
        let place = north_up(0.0, 46.0);
        for cell in [(0, 5), (5, 0), (2 * MIDDLE, 5), (MIDDLE, MIDDLE)] {
            assert!(PointOnTerrain::new(&dem, cell, place).is_none(), "{cell:?}");
        }
        assert!(PointOnTerrain::new(&dem, (MIDDLE, MIDDLE - 2), place).is_some());
    }
}
