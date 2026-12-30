use crate::Raster;
use crate::drainage::multiple_flow_accumulation;
use crate::terrain::{CellSpacing, gradient};
use crate::wetness_index::area_per_contour_length;

#[derive(Debug, Clone, Copy, PartialEq)]
pub struct HillsideSoil {
    pub depth_metres: f64,
    pub kilograms_per_cubic_metre: f64,
    pub friction_angle_degrees: f64,
    pub cohesion_pascals: f64,
    pub conductivity_metres_per_day: f64,
}

impl HillsideSoil {
    fn wet_share_at_failure(&self, steepness: f64) -> f64 {
        const WATER_KILOGRAMS_PER_CUBIC_METRE: f64 = 1000.0;
        const GRAVITY: f64 = 9.81;
        let friction = self.friction_angle_degrees.to_radians().tan();
        let squared_cosine = 1.0 / (1.0 + steepness * steepness);
        let water_pressure =
            WATER_KILOGRAMS_PER_CUBIC_METRE * GRAVITY * self.depth_metres * squared_cosine;
        self.kilograms_per_cubic_metre / WATER_KILOGRAMS_PER_CUBIC_METRE
            * (1.0 - steepness / friction)
            + self.cohesion_pascals / (water_pressure * friction)
    }
}

#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum SlopeState {
    SlidesDry = 1,
    SlidesInRain = 2,
    NeverSlides = 3,
}

pub struct SlopeStability {
    pub rain_mm_per_day: Raster,
    pub state: Raster,
}

pub fn landslide_rain(dem: &Raster, drained: &Raster, soil: &HillsideSoil) -> SlopeStability {
    // montgomery and dietrich 1994, with the cohesion of montgomery and others 1998
    let upstream_cells = multiple_flow_accumulation(drained);
    let spacing = CellSpacing {
        x: dem.cell_size,
        y: dem.cell_size,
    };
    let mut rain_mm_per_day = Raster::new(dem.width(), dem.height(), dem.cell_size, dem.nodata);
    let mut state = rain_mm_per_day.clone();
    for row in 1..dem.height().saturating_sub(1) {
        for column in 1..dem.width().saturating_sub(1) {
            let index = row * dem.width() + column;
            let (dx, dy) = gradient(dem, spacing, row, column);
            if dx.is_nan() || dy.is_nan() || dem.is_nodata(dem.data()[index]) {
                continue;
            }
            let steepness = dx.hypot(dy);
            let wet_share = soil.wet_share_at_failure(steepness);
            let slope_state = if wet_share <= 0.0 {
                SlopeState::SlidesDry
            } else if wet_share < 1.0 {
                SlopeState::SlidesInRain
            } else {
                SlopeState::NeverSlides
            };
            state.data_mut()[index] = f64::from(slope_state as u8);
            if slope_state == SlopeState::NeverSlides {
                continue;
            }
            // soil depth is measured straight down, and water runs along the slope
            let squared_cosine = 1.0 / (1.0 + steepness * steepness);
            let water_through_wet_soil =
                soil.conductivity_metres_per_day * soil.depth_metres * steepness * squared_cosine;
            let metres_per_day = wet_share.max(0.0) * water_through_wet_soil
                / area_per_contour_length(drained, &upstream_cells, index);
            rain_mm_per_day.data_mut()[index] = metres_per_day * 1000.0;
        }
    }
    SlopeStability {
        rain_mm_per_day,
        state,
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::fill_sinks;

    const SIDE: usize = 21;
    const MIDDLE: usize = SIDE / 2;
    const SOIL: HillsideSoil = HillsideSoil {
        depth_metres: 1.0,
        kilograms_per_cubic_metre: 1600.0,
        friction_angle_degrees: 45.0,
        cohesion_pascals: 0.0,
        conductivity_metres_per_day: 65.0,
    };

    fn rain_in_row_5(steepness: f64, soil: &HillsideSoil) -> f64 {
        let heights = (0..SIDE * SIDE)
            .map(|index| 1000.0 - 30.0 * steepness * (index / SIDE) as f64)
            .collect();
        let plane = Raster::from_vec(SIDE, SIDE, heights, 30.0, f64::NAN).unwrap();
        let stability = landslide_rain(&plane, &plane, soil);
        stability.rain_mm_per_day.get(5, MIDDLE).unwrap()
    }

    fn assert_close(actual: f64, expected: f64) {
        assert!((actual - expected).abs() < 1e-2, "{actual} not {expected}");
    }

    #[test]
    fn a_straight_slope_slides_at_the_rain_worked_out_by_hand() {
        // wet share 1.6 * (1 - 0.5), 65 * 0.5 / 1.25 square metres a day at the slope, 180 m of slope above
        assert_close(rain_in_row_5(0.5, &SOIL), 0.8 * 26.0 / 180.0 * 1000.0);
        let deep = HillsideSoil {
            depth_metres: 2.0,
            ..SOIL
        };
        assert_close(rain_in_row_5(0.5, &deep), 0.8 * 52.0 / 180.0 * 1000.0);
        let held_by_roots = HillsideSoil {
            cohesion_pascals: 1000.0,
            ..SOIL
        };
        // 1000 / (9810 * 0.8) of the depth more
        assert_close(rain_in_row_5(0.5, &held_by_roots), 133.961);
    }

    #[test]
    fn every_setting_of_the_soil_counts() {
        let soil = HillsideSoil {
            depth_metres: 2.0,
            kilograms_per_cubic_metre: 1800.0,
            friction_angle_degrees: 35.0,
            cohesion_pascals: 3000.0,
            conductivity_metres_per_day: 10.0,
        };
        // tan 35 is 0.70021: 1.8 * (1 - 0.5 / 0.70021) + 3000 / (9810 * 2 * 0.8 * 0.70021) = 0.78763 of the soil wet
        // 10 * 2 * 0.5 / 1.25 = 8 square metres a day through it when soaked, below 180 m
        assert_close(rain_in_row_5(0.5, &soil), 0.78763 * 8.0 / 180.0 * 1000.0);
    }

    #[test]
    fn slopes_past_the_friction_angle_slide_dry_and_gentle_ones_never() {
        assert_eq!(rain_in_row_5(1.2, &SOIL), 0.0);
        // a soaked soil of 1.6 times the weight of water holds up to 0.375
        assert!(rain_in_row_5(0.36, &SOIL).is_nan());
        assert!(rain_in_row_5(0.39, &SOIL) > 0.0);
        let held_by_roots = HillsideSoil {
            cohesion_pascals: 2000.0,
            ..SOIL
        };
        assert!(rain_in_row_5(0.5, &held_by_roots).is_nan());
        let weak = HillsideSoil {
            friction_angle_degrees: 25.0,
            ..SOIL
        };
        assert_eq!(rain_in_row_5(0.5, &weak), 0.0);
    }

    #[test]
    fn a_hollow_slides_at_less_rain_than_the_slope_beside_it() {
        let heights = (0..SIDE * SIDE)
            .map(|index| {
                let (row, column): (usize, usize) = (index / SIDE, index % SIDE);
                1000.0 - 18.0 * row as f64 + 2.0 * column.abs_diff(MIDDLE) as f64
            })
            .collect();
        let hollow = Raster::from_vec(SIDE, SIDE, heights, 30.0, f64::NAN).unwrap();
        let rain = landslide_rain(&hollow, &hollow, &SOIL).rain_mm_per_day;
        let (middle, side) = (rain.get(12, MIDDLE).unwrap(), rain.get(12, 5).unwrap());
        assert!(middle < 0.5 * side, "{middle} {side}");
    }

    #[test]
    fn a_gap_in_the_heights_has_no_state_and_a_stable_slope_has_one() {
        // level in the upper rows, then 50 percent and then 120 percent steep, with a gap in the level part
        let heights = (0..SIDE * SIDE)
            .map(|index| {
                let row = (index / SIDE) as f64;
                match index {
                    index if index == 3 * SIDE + 4 => f64::NAN,
                    _ => 1000.0 - 15.0 * (row - 7.0).max(0.0) - 21.0 * (row - 14.0).max(0.0),
                }
            })
            .collect();
        let dem = Raster::from_vec(SIDE, SIDE, heights, 30.0, f64::NAN).unwrap();
        let stability = landslide_rain(&dem, &fill_sinks(&dem), &SOIL);
        let at = |row, column| {
            let rain = stability.rain_mm_per_day.get(row, column).unwrap();
            (stability.state.get(row, column).unwrap(), rain)
        };
        let (never, no_rain) = at(3, 14);
        assert_eq!(never, 3.0);
        assert!(no_rain.is_nan());
        for (row, column) in [(3, 4), (3, 5), (0, 14)] {
            let (state, rain) = at(row, column);
            assert!(state.is_nan() && rain.is_nan(), "({row},{column})");
        }
        let (in_rain, rain) = at(11, MIDDLE);
        assert!(in_rain == 2.0 && rain > 0.0, "{in_rain} {rain}");
        assert_eq!(at(17, MIDDLE), (1.0, 0.0));
    }
}
