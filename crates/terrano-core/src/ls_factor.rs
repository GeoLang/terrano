use crate::drainage::{multiple_flow_accumulation, outflow_weights};
use crate::terrain::gradient;
use crate::{CellSpacing, Raster};

// the table of the rusle handbook ends at 60 percent
const STEEPEST_SLOPE: f64 = 0.6;

pub fn ls_factor(dem: &Raster, drained: &Raster, longest_slope: f64) -> Raster {
    let upstream_cells = multiple_flow_accumulation(drained);
    let spacing = CellSpacing {
        x: dem.cell_size,
        y: dem.cell_size,
    };
    let mut result = Raster::new(dem.width(), dem.height(), dem.cell_size, dem.nodata);
    for row in 1..dem.height().saturating_sub(1) {
        for column in 1..dem.width().saturating_sub(1) {
            let index = row * dem.width() + column;
            let (dx, dy) = gradient(dem, spacing, row, column);
            if dx.is_nan() || dy.is_nan() || dem.is_nodata(dem.data()[index]) {
                continue;
            }
            let steepness = dx.hypot(dy);
            if steepness > STEEPEST_SLOPE {
                continue;
            }
            let length_in_cell = if steepness == 0.0 {
                dem.cell_size
            } else {
                dem.cell_size * steepness / (dx.abs() + dy.abs())
            };
            // desmet and govers 1996 use the area drained per metre of contour in place of slope length
            let length_to_centre = (upstream_cells.data()[index] + 0.5)
                * mean_outflow_step(drained, index)
                * dem.cell_size;
            let outlet = (length_to_centre + length_in_cell / 2.0).min(longest_slope);
            let inlet = (outlet - length_in_cell).max(0.0);
            result.data_mut()[index] =
                steepness_factor(steepness) * length_factor(inlet, outlet, steepness);
        }
    }
    result
}

pub(crate) fn mean_outflow_step(drained: &Raster, index: usize) -> f64 {
    let Some(weights) = outflow_weights(drained, index) else {
        return 0.0;
    };
    let width = drained.width();
    let (mut rows, mut columns, mut total) = (0.0, 0.0, 0.0);
    for (other, weight) in weights {
        rows += weight * ((other / width) as f64 - (index / width) as f64);
        columns += weight * ((other % width) as f64 - (index % width) as f64);
        total += weight;
    }
    rows.hypot(columns) / total
}

fn sine(steepness: f64) -> f64 {
    steepness / steepness.hypot(1.0)
}

fn steepness_factor(steepness: f64) -> f64 {
    // mccool 1987, in renard 1997
    if steepness < 0.09 {
        10.8 * sine(steepness) + 0.03
    } else {
        16.8 * sine(steepness) - 0.5
    }
}

fn length_factor(inlet: f64, outlet: f64, steepness: f64) -> f64 {
    const UNIT_PLOT_METRES: f64 = 22.13;
    // mccool 1989, for ground where rills and the flow between them erode alike
    let sine = sine(steepness);
    let rill_to_interrill = sine / 0.0896 / (3.0 * sine.powf(0.8) + 0.56);
    let exponent = rill_to_interrill / (1.0 + rill_to_interrill);
    // foster and wischmeier 1974, the segment of a slope between two distances from its top
    let whole_slope = |length: f64| length * (length / UNIT_PLOT_METRES).powf(exponent);
    (whole_slope(outlet) - whole_slope(inlet)) / (outlet - inlet)
}

#[cfg(test)]
mod tests {
    use super::*;

    const CELL: f64 = 30.0;
    const SIDE: usize = 81;
    const NO_LIMIT: f64 = 1e6;

    fn grid(elevation: impl Fn(f64, f64) -> f64) -> Raster {
        // x to the east and y to the north of the middle cell's centre
        let middle = (SIDE / 2) as f64;
        let values = (0..SIDE * SIDE)
            .map(|index| {
                let x = ((index % SIDE) as f64 - middle) * CELL;
                let y = (middle - (index / SIDE) as f64) * CELL;
                elevation(x, y)
            })
            .collect();
        Raster::from_vec(SIDE, SIDE, values, CELL, f64::NAN).unwrap()
    }

    fn mean_ratio(
        factors: &Raster,
        expected: impl Fn(f64, f64) -> f64,
        within: impl Fn(f64, f64) -> bool,
    ) -> f64 {
        let xs = grid(|x, _| x);
        let ys = grid(|_, y| y);
        let points = xs.data().iter().zip(ys.data());
        let ratios: Vec<f64> = factors
            .data()
            .iter()
            .zip(points)
            .filter(|&(_, (&x, &y))| within(x, y))
            .map(|(factor, (&x, &y))| factor / expected(x, y))
            .collect();
        ratios.iter().sum::<f64>() / ratios.len() as f64
    }

    fn assert_close(actual: f64, expected: f64, tolerance: f64) {
        assert!(
            (actual - expected).abs() <= tolerance,
            "{actual} is not {expected}"
        );
    }

    #[test]
    fn whole_slopes_have_the_factors_of_the_rusle_handbook() {
        // the table for moderate rill erosion, reprinted as table 3 of nrcs new mexico agronomy technical note 28
        for (percent, feet, published) in [
            (5.0, 200.0, 0.85),
            (10.0, 1000.0, 4.56),
            (20.0, 400.0, 7.97),
            (60.0, 1000.0, 52.70),
        ] {
            let steepness = percent / 100.0;
            let factor = steepness_factor(steepness) * length_factor(0.0, feet * 0.3048, steepness);
            assert_close(factor, published, 0.006);
        }
        // under 9 percent of fall per run: 10.8 * 0.084695 + 0.03
        assert_close(steepness_factor(0.085), 0.94470, 1e-5);
    }

    #[test]
    fn slopes_facing_every_way_have_the_factor_of_their_length() {
        for steepness in [0.05, 0.1, 0.2, 0.4] {
            for degrees in (0..180).step_by(15) {
                let (sine, cosine) = f64::from(degrees).to_radians().sin_cos();
                // a ridge between cell centres, with one side facing the direction and one its opposite
                let below_ridge = |x: f64, y: f64| (x + 9.0) * sine + (y + 5.0) * cosine;
                let roof = grid(|x, y| 5000.0 - steepness * below_ridge(x, y).abs());
                let factors = ls_factor(&roof, &roof, NO_LIMIT);
                let whole_slope = |length: f64| {
                    length * steepness_factor(steepness) * length_factor(0.0, length, steepness)
                };
                let (from, to) = (3.0 * CELL, 10.0 * CELL);
                let handbook = (whole_slope(to) - whole_slope(from)) / (to - from);
                for side in [1.0, -1.0] {
                    let ratio = mean_ratio(
                        &factors,
                        |_, _| handbook,
                        |x, y| {
                            let along = x * cosine - y * sine;
                            (from..to).contains(&(side * below_ridge(x, y)))
                                && along.abs() < 10.0 * CELL
                        },
                    );
                    assert_close(ratio, 1.0, 0.05);
                }
            }
        }
    }

    #[test]
    fn spreading_and_converging_flow_have_the_factor_of_their_area_per_contour() {
        let rim = 35.0 * CELL;
        let steepness = 0.1;
        let cone = grid(|x, y| 5000.0 - steepness * x.hypot(y));
        let funnel = grid(|x, y| {
            let radius = x.hypot(y);
            if radius < 2.0 * CELL {
                f64::NAN
            } else {
                1000.0 - steepness * (radius - rim).abs()
            }
        });
        type AreaPerContour = fn(f64, f64) -> f64;
        let shapes: [(Raster, AreaPerContour); 2] = [
            (cone, |radius, _| radius / 2.0),
            (funnel, |radius, rim| {
                (rim * rim - radius * radius) / (2.0 * radius)
            }),
        ];
        for (dem, area_per_contour) in shapes {
            let factors = ls_factor(&dem, &dem, NO_LIMIT);
            let ratio = mean_ratio(
                &factors,
                |x, y| {
                    let length = area_per_contour(x.hypot(y), rim);
                    steepness_factor(steepness)
                        * length_factor(length - CELL / 2.0, length + CELL / 2.0, steepness)
                },
                |x, y| (8.0 * CELL..28.0 * CELL).contains(&x.hypot(y)),
            );
            assert_close(ratio, 1.0, 0.05);
        }
    }

    #[test]
    fn the_longest_slope_ends_the_length() {
        // a 10 percent slope to the south, the middle cell is 40 cells down
        let plane = grid(|_, y| 5000.0 + 0.1 * y);
        let middle = |longest: f64| {
            let factors = ls_factor(&plane, &plane, longest);
            factors.get(SIDE / 2, SIDE / 2).unwrap()
        };
        let steep = 1.17166;
        assert_close(
            middle(300.0),
            steep * length_factor(270.0, 300.0, 0.1),
            1e-4,
        );
        // a longest slope inside one cell: (10 / 22.13)^0.51795 = 0.66270
        assert_close(middle(10.0), steep * 0.66270, 1e-4);
        assert!(middle(NO_LIMIT) > middle(300.0));
    }

    #[test]
    fn slopes_over_60_percent_have_no_factor_and_still_drain_to_the_ground_below() {
        let middle = |steepness: f64| {
            let plane = grid(|_, y| 5000.0 + steepness * y);
            let factors = ls_factor(&plane, &plane, NO_LIMIT);
            factors.get(SIDE / 2, SIDE / 2).unwrap()
        };
        assert!(middle(0.599) > 0.0);
        assert!(middle(0.601).is_nan());

        let cliff = |steepness: f64| {
            let foot = grid(|_, y| 5000.0 + 0.1 * y + (steepness - 0.1) * (y - 300.0).max(0.0));
            let factors = ls_factor(&foot, &foot, NO_LIMIT);
            factors.get(SIDE / 2, SIDE / 2).unwrap()
        };
        assert_close(cliff(0.8), cliff(0.1), 1e-9);
    }

    #[test]
    fn level_ground_has_the_lowest_factor_and_nodata_cells_have_none() {
        let level = grid(|_, _| 500.0);
        let factors = ls_factor(&level, &crate::fill_sinks(&level), 304.8);
        assert_close(factors.get(40, 40).unwrap(), 0.03, 1e-12);

        let hole = grid(|x, y| {
            if x == 0.0 && y == 0.0 {
                f64::NAN
            } else {
                5000.0 + 0.1 * y
            }
        });
        let factors = ls_factor(&hole, &hole, 304.8);
        for (row, column) in [
            (40, 40),
            (39, 40),
            (41, 41),
            (0, 5),
            (80, 5),
            (5, 0),
            (5, 80),
        ] {
            let factor = factors.get(row, column).unwrap();
            assert!(factor.is_nan(), "({row},{column}): {factor}");
        }
        assert!(factors.get(38, 40).unwrap() > 0.0);
    }
}
