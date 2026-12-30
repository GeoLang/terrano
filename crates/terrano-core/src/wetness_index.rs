use crate::Raster;
use crate::drainage::{is_outlet, multiple_flow_accumulation, outflow_weights};
use crate::ls_factor::mean_outflow_step;

fn mean_outflow_slope(drained: &Raster, index: usize) -> Option<f64> {
    let elevations = drained.data();
    let width = drained.width();
    let (mut slopes, mut total) = (0.0, 0.0);
    for (other, weight) in outflow_weights(drained, index)? {
        let is_straight = other / width == index / width || other % width == index % width;
        let steps = if is_straight {
            1.0
        } else {
            std::f64::consts::SQRT_2
        };
        slopes += weight * (elevations[index] - elevations[other]) / (steps * drained.cell_size);
        total += weight;
    }
    Some(slopes / total)
}

pub(crate) fn area_per_contour_length(
    drained: &Raster,
    upstream_cells: &Raster,
    index: usize,
) -> f64 {
    // ridges drain half of their cell to each side, and the two steps cancel out in the mean
    const SHORTEST_MEAN_STEP: f64 = 0.5;
    let steps = mean_outflow_step(drained, index).max(SHORTEST_MEAN_STEP);
    (upstream_cells.data()[index] + 1.0) * steps * drained.cell_size
}

pub fn wetness_index(drained: &Raster) -> Raster {
    // laser scans are stored in centimetres as a rule
    const HEIGHT_STEP_METRES: f64 = 0.01;
    // wolock and mccabe 1995 give flat cells a fall of half a height step
    let flattest_slope = HEIGHT_STEP_METRES / 2.0 / drained.cell_size;

    let upstream_cells = multiple_flow_accumulation(drained);
    let mut result = Raster::new(
        drained.width(),
        drained.height(),
        drained.cell_size,
        drained.nodata,
    );
    for (index, &elevation) in drained.data().iter().enumerate() {
        // outflow_weights leaves out the water that runs off the raster or into nodata
        if drained.is_nodata(elevation) || is_outlet(drained, index) {
            continue;
        }
        let Some(slope) = mean_outflow_slope(drained, index) else {
            continue;
        };
        let area = area_per_contour_length(drained, &upstream_cells, index);
        result.data_mut()[index] = (area / slope.max(flattest_slope)).ln();
    }
    result
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::fill_sinks;

    const CELL: f64 = 30.0;
    const SIDE: usize = 21;
    const MIDDLE: usize = SIDE / 2;

    fn grid(elevation: impl Fn(usize, usize) -> f64) -> Raster {
        let values = (0..SIDE * SIDE)
            .map(|index| elevation(index / SIDE, index % SIDE))
            .collect();
        Raster::from_vec(SIDE, SIDE, values, CELL, -9999.0).unwrap()
    }

    fn assert_index(indices: &Raster, row: usize, column: usize, expected: f64) {
        let index = indices.get(row, column).unwrap();
        assert!(
            (index - expected).abs() < 1e-3,
            "({row},{column}): {index} is not {expected}"
        );
    }

    #[test]
    fn a_straight_slope_has_the_index_of_the_ground_above_a_metre_of_contour() {
        let indices = wetness_index(&grid(|row, _| 500.0 - 3.0 * row as f64));
        // 10 percent straight down and 7.07 percent to both corners with (1 / sqrt 2)^5 of its weight: 9.235 percent
        // rows 0 to 5 are 180 m of slope, ln(180 / 0.09235)
        assert_index(&indices, 5, MIDDLE, 7.5752);
        assert_index(&indices, 8, MIDDLE, 7.9807);
    }

    #[test]
    fn a_slope_that_falls_oblique_to_the_edge_has_no_wet_rim() {
        let (east, south) = (10f64.to_radians().sin(), 10f64.to_radians().cos());
        let steps = |row: usize, column: usize| east * column as f64 + south * row as f64;
        let indices = wetness_index(&grid(|row, column| 500.0 - 3.0 * steps(row, column)));
        let last = SIDE - 1;
        for index in 0..SIDE * SIDE {
            let (row, column) = (index / SIDE, index % SIDE);
            let value = indices.get(row, column).unwrap();
            if row == 0 || column == 0 || row == last || column == last {
                assert_eq!(value, -9999.0, "({row},{column})");
            } else {
                // 21 rows of 30 m at 10 percent have ln(630 / 0.09235), 8.83
                assert!(value > 4.0 && value < 9.2, "({row},{column}): {value}");
            }
        }
    }

    #[test]
    fn a_ridge_is_dry_with_half_a_cell_draining_to_each_side() {
        let ridge = grid(|_, column| 500.0 - 3.0 * column.abs_diff(MIDDLE) as f64);
        let indices = wetness_index(&ridge);
        // ln(15 / 0.09235), then half the ridge cell and the cell itself: ln(45 / 0.09235)
        assert_index(&indices, MIDDLE, MIDDLE, 5.0903);
        assert_index(&indices, MIDDLE, MIDDLE + 1, 6.1889);
    }

    #[test]
    fn flat_ground_has_the_slope_of_half_a_centimetre_over_a_cell() {
        let indices = wetness_index(&grid(|row, _| 500.0 - 1e-4 * row as f64));
        // ln(180 / (0.005 / 30))
        assert_index(&indices, 5, MIDDLE, 13.8925);

        let lake = grid(|row, column| {
            let is_lake = (5..15).contains(&row) && (5..15).contains(&column);
            500.0 - if is_lake { 100.0 } else { 3.0 * row as f64 }
        });
        let indices = wetness_index(&fill_sinks(&lake));
        // the least a flat cell can have, half of its own ground: ln(15 / (0.005 / 30))
        for index in (0..100).map(|index| (5 + index / 10, 5 + index % 10)) {
            assert!(indices.get(index.0, index.1).unwrap() > 11.4, "{index:?}");
        }
    }

    #[test]
    fn a_cell_without_a_height_has_no_index() {
        let holed = grid(|row, column| match (row, column) {
            (10, 10) => -9999.0,
            _ => 500.0 - 3.0 * row as f64,
        });
        let indices = wetness_index(&holed);
        for (row, column) in [(10, 10), (9, 10), (11, 11)] {
            assert_eq!(indices.get(row, column), Some(-9999.0));
        }
        assert!(indices.get(12, 10).unwrap() < indices.get(12, 3).unwrap());
    }
}
