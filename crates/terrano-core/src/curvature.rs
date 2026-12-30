use crate::summed_area::{STEPS_PER_UNIT, SummedAreaTable, WindowSums, check_window, within};
use crate::terrain::gradient;
use crate::{CellBlock, CellSpacing, Error, Raster, WindowReach};

struct Derivatives {
    dx: f64,
    dy: f64,
    dxx: f64,
    dxy: f64,
    dyy: f64,
}

impl Derivatives {
    fn at(dem: &Raster, spacing: CellSpacing, row: usize, col: usize) -> Option<Derivatives> {
        let (dx, dy) = gradient(dem, spacing, row, col);
        let cell = |r: usize, c: usize| dem.data()[r * dem.width() + c];
        let has_no_direction = dx == 0.0 && dy == 0.0;
        if dx.is_nan() || dy.is_nan() || dem.is_nodata(cell(row, col)) || has_no_direction {
            return None;
        }
        let bend_along_row = |r: usize| cell(r, col - 1) - 2.0 * cell(r, col) + cell(r, col + 1);
        let bend_along_col = |c: usize| cell(row - 1, c) - 2.0 * cell(row, c) + cell(row + 1, c);
        // simpson's rule averages a second difference over the three rows or columns
        let mean_of_three =
            |before: f64, middle: f64, after: f64| (before + 4.0 * middle + after) / 6.0;
        let twist = cell(row - 1, col - 1) - cell(row - 1, col + 1) - cell(row + 1, col - 1)
            + cell(row + 1, col + 1);
        Some(Derivatives {
            dx,
            dy,
            dxx: mean_of_three(
                bend_along_row(row - 1),
                bend_along_row(row),
                bend_along_row(row + 1),
            ) / (spacing.x * spacing.x),
            dyy: mean_of_three(
                bend_along_col(col - 1),
                bend_along_col(col),
                bend_along_col(col + 1),
            ) / (spacing.y * spacing.y),
            dxy: twist / (4.0 * spacing.x * spacing.y),
        })
    }

    fn fitted(moments: HeightMoments, window: WindowReach, spacing: CellSpacing) -> Derivatives {
        // wood 1996 fits a quadratic surface with the least squares
        let across = OffsetSums::of_reach(window.columns);
        let down = OffsetSums::of_reach(window.rows);
        let quotient = |sum: i128, squares: i128| sum as f64 / squares as f64 / STEPS_PER_UNIT;
        let bend = |of_squares: i128, along: OffsetSums, beside: OffsetSums| {
            2.0 * quotient(
                along.cells * of_squares - along.squares * moments.heights,
                beside.cells * (along.cells * along.fourth_powers - along.squares * along.squares),
            )
        };
        Derivatives {
            dx: quotient(moments.by_column, down.cells * across.squares) / spacing.x,
            dy: quotient(moments.by_row, across.cells * down.squares) / spacing.y,
            dxx: bend(moments.by_squared_column, across, down) / (spacing.x * spacing.x),
            dxy: quotient(moments.by_column_and_row, across.squares * down.squares)
                / (spacing.x * spacing.y),
            dyy: bend(moments.by_squared_row, down, across) / (spacing.y * spacing.y),
        }
    }

    fn profile_curvature(&self) -> f64 {
        let Derivatives { dx, dy, .. } = self;
        let squared_gradient = dx * dx + dy * dy;
        let bend = self.dxx * dx * dx + 2.0 * self.dxy * dx * dy + self.dyy * dy * dy;
        -bend / (squared_gradient * (1.0 + squared_gradient).powf(1.5))
    }

    fn tangential_curvature(&self) -> f64 {
        let Derivatives { dx, dy, .. } = self;
        let squared_gradient = dx * dx + dy * dy;
        let bend = self.dxx * dy * dy - 2.0 * self.dxy * dx * dy + self.dyy * dx * dx;
        -bend / (squared_gradient * (1.0 + squared_gradient).sqrt())
    }
}

#[derive(Clone, Copy)]
struct OffsetSums {
    cells: i128,
    squares: i128,
    fourth_powers: i128,
}

impl OffsetSums {
    fn of_reach(reach: usize) -> OffsetSums {
        let reach = reach as i128;
        let cells = 2 * reach + 1;
        let squares = reach * (reach + 1) * cells / 3;
        OffsetSums {
            cells,
            squares,
            fourth_powers: squares * (3 * reach * reach + 3 * reach - 1) / 5,
        }
    }
}

#[derive(Clone, Copy, Default)]
struct HeightMoments {
    heights: i128,
    by_column: i128,
    by_row: i128,
    by_squared_column: i128,
    by_squared_row: i128,
    by_column_and_row: i128,
    cells: usize,
}

impl HeightMoments {
    fn combined(
        self,
        other: HeightMoments,
        sum: fn(i128, i128) -> i128,
        cells: usize,
    ) -> HeightMoments {
        HeightMoments {
            heights: sum(self.heights, other.heights),
            by_column: sum(self.by_column, other.by_column),
            by_row: sum(self.by_row, other.by_row),
            by_squared_column: sum(self.by_squared_column, other.by_squared_column),
            by_squared_row: sum(self.by_squared_row, other.by_squared_row),
            by_column_and_row: sum(self.by_column_and_row, other.by_column_and_row),
            cells,
        }
    }

    fn around(self, column: usize, row: usize) -> HeightMoments {
        let (column, row) = (column as i128, row as i128);
        HeightMoments {
            by_column: self.by_column - column * self.heights,
            by_row: self.by_row - row * self.heights,
            by_squared_column: self.by_squared_column - 2 * column * self.by_column
                + column * column * self.heights,
            by_squared_row: self.by_squared_row - 2 * row * self.by_row + row * row * self.heights,
            by_column_and_row: self.by_column_and_row - column * self.by_row - row * self.by_column
                + column * row * self.heights,
            ..self
        }
    }
}

impl WindowSums for HeightMoments {
    fn of_cell(height: i64, column: usize, row: usize) -> HeightMoments {
        let (heights, column, row) = (i128::from(height), column as i128, row as i128);
        HeightMoments {
            heights,
            by_column: heights * column,
            by_row: heights * row,
            by_squared_column: heights * column * column,
            by_squared_row: heights * row * row,
            by_column_and_row: heights * column * row,
            cells: 1,
        }
    }

    fn plus(self, other: HeightMoments) -> HeightMoments {
        let cells = self.cells.wrapping_add(other.cells);
        self.combined(other, i128::wrapping_add, cells)
    }

    fn minus(self, other: HeightMoments) -> HeightMoments {
        let cells = self.cells.wrapping_sub(other.cells);
        self.combined(other, i128::wrapping_sub, cells)
    }
}

fn map_fitted_derivatives(
    dem: &Raster,
    spacing: CellSpacing,
    window: WindowReach,
    cells: &CellBlock,
    curvature: fn(&Derivatives) -> f64,
) -> Result<Raster, Error> {
    check_window(dem, window)?;
    let (width, height) = (dem.width(), dem.height());
    let table = SummedAreaTable::<HeightMoments>::new(dem)?;
    let window_cells = (2 * window.columns + 1) * (2 * window.rows + 1);
    let mut result = Raster::new(width, height, dem.cell_size, f64::NAN);
    for row in cells.rows.clone() {
        for column in cells.columns.clone() {
            let moments = table.sums(
                within(column, window.columns, width),
                within(row, window.rows, height),
            );
            if moments.cells < window_cells {
                continue;
            }
            let derivatives = Derivatives::fitted(moments.around(column, row), window, spacing);
            let has_direction = derivatives.dx != 0.0 || derivatives.dy != 0.0;
            if has_direction {
                result.set(row, column, curvature(&derivatives));
            }
        }
    }
    Ok(result)
}

pub fn fitted_profile_curvature(
    dem: &Raster,
    spacing: CellSpacing,
    window: WindowReach,
    cells: &CellBlock,
) -> Result<Raster, Error> {
    map_fitted_derivatives(dem, spacing, window, cells, Derivatives::profile_curvature)
}

pub fn fitted_tangential_curvature(
    dem: &Raster,
    spacing: CellSpacing,
    window: WindowReach,
    cells: &CellBlock,
) -> Result<Raster, Error> {
    map_fitted_derivatives(
        dem,
        spacing,
        window,
        cells,
        Derivatives::tangential_curvature,
    )
}

fn map_derivatives(
    dem: &Raster,
    spacing: CellSpacing,
    curvature: fn(&Derivatives) -> f64,
) -> Raster {
    let (width, height) = (dem.width(), dem.height());
    let mut result = Raster::new(width, height, dem.cell_size, f64::NAN);
    for row in 1..height.saturating_sub(1) {
        for col in 1..width.saturating_sub(1) {
            if let Some(derivatives) = Derivatives::at(dem, spacing, row, col) {
                result.set(row, col, curvature(&derivatives));
            }
        }
    }
    result
}

pub fn profile_curvature(dem: &Raster, spacing: CellSpacing) -> Raster {
    map_derivatives(dem, spacing, Derivatives::profile_curvature)
}

pub fn tangential_curvature(dem: &Raster, spacing: CellSpacing) -> Raster {
    map_derivatives(dem, spacing, Derivatives::tangential_curvature)
}

#[cfg(test)]
mod tests {
    use super::*;

    const SPACING: CellSpacing = CellSpacing { x: 5.0, y: 10.0 };
    const SIDE: usize = 15;

    // x and y are 0 in the middle cell and y grows southward
    fn terrain(elevation: impl Fn(f64, f64) -> f64) -> Raster {
        let cells = (0..SIDE * SIDE)
            .map(|index| {
                let (col, row) = ((index % SIDE) as f64, (index / SIDE) as f64);
                elevation((col - 7.0) * SPACING.x, (row - 7.0) * SPACING.y)
            })
            .collect();
        Raster::from_vec(SIDE, SIDE, cells, SPACING.x, -9999.0).unwrap()
    }

    // the cell 30 east and 40 south of the middle, 50 away from it
    fn curvatures(dem: &Raster) -> [f64; 2] {
        [profile_curvature, tangential_curvature]
            .map(|curvature| curvature(dem, SPACING).get(11, 13).unwrap())
    }

    fn assert_close(got: [f64; 2], expected: [f64; 2]) {
        for (got, expected) in got.iter().zip(expected) {
            assert!((got - expected).abs() < 1e-12, "{got} vs {expected}");
        }
    }

    #[test]
    fn a_dome_is_convex_and_a_bowl_concave() {
        // contours are circles, so 50 from the top their curvature is 1 / 50, and the slope there is 0.01 * 50
        let profile = 0.01 / 1.25f64.powf(1.5);
        let sine_of_slope = 0.5 / 1.25f64.sqrt();
        let tangential = 0.02 * sine_of_slope;
        let dome = terrain(|x, y| 500.0 - 0.005 * (x * x + y * y));
        assert_close(curvatures(&dome), [profile, tangential]);
        let bowl = terrain(|x, y| 0.005 * (x * x + y * y));
        assert_close(curvatures(&bowl), [-profile, -tangential]);
    }

    #[test]
    fn a_saddle_is_convex_across_and_concave_along() {
        // the contour x * y = 1200 has curvature 2 * 1200 / 50^3
        let saddle = terrain(|x, y| 0.01 * x * y);
        let profile = -(2.0 * 0.01 * 0.4 * 0.3) / (0.25 * 1.25f64.powf(1.5));
        let sine_of_slope = 0.5 / 1.25f64.sqrt();
        let tangential = 2400.0 / 125_000.0 * sine_of_slope;
        assert_close(curvatures(&saddle), [profile, tangential]);
    }

    #[test]
    fn a_plane_is_straight_and_level_ground_has_no_direction_to_measure_along() {
        assert_close(curvatures(&terrain(|x, y| 0.3 * x - 0.2 * y)), [0.0, 0.0]);
        assert!(curvatures(&terrain(|_, _| 7.0)).iter().all(|v| v.is_nan()));
    }

    fn whole(dem: &Raster) -> CellBlock {
        CellBlock {
            columns: 0..dem.width(),
            rows: 0..dem.height(),
        }
    }

    #[test]
    fn a_window_of_any_size_fits_a_quadratic_surface_exactly() {
        // the first derivatives 30 east and 40 south of the middle are 0.3 and 0.4, and the bends 0.01, 0.004 and 0.012
        let dem = terrain(|x, y| {
            0.005 * x * x + 0.006 * y * y + 0.004 * x * y - 0.16 * x - 0.2 * y + 2900.0
        });
        let squared_gradient: f64 = 0.25;
        let along = 0.01 * 0.09 + 2.0 * 0.004 * 0.12 + 0.012 * 0.16;
        let across = 0.01 * 0.16 - 2.0 * 0.004 * 0.12 + 0.012 * 0.09;
        let profile = -along / (squared_gradient * 1.25f64.powf(1.5));
        let tangential = -across / (squared_gradient * 1.25f64.sqrt());
        for (columns, rows) in [(1, 1), (1, 3), (1, 2)] {
            let window = WindowReach { columns, rows };
            let fitted = [fitted_profile_curvature, fitted_tangential_curvature].map(|curvature| {
                let result = curvature(&dem, SPACING, window, &whole(&dem)).unwrap();
                result.get(11, 13).unwrap()
            });
            // a height is rounded by up to 2^-17 m
            for (fitted, expected) in fitted.iter().zip([profile, tangential]) {
                assert!((fitted - expected).abs() < 2e-6, "{fitted} {expected}");
            }
        }
    }

    #[test]
    fn a_window_larger_than_the_noise_has_the_curvature_of_the_hill_under_it() {
        let dome = |x: f64, y: f64| 500.0 - 0.0005 * (x * x + y * y);
        let noise = |x: f64, y: f64| ((x * 0.7 + y * 1.3).sin() * 1000.0).fract() * 0.05;
        let [smooth, noisy] = [terrain(dome), terrain(|x, y| dome(x, y) + noise(x, y))];
        let error_over = |reach: usize| {
            let window = WindowReach {
                columns: reach,
                rows: reach,
            };
            let [smooth, noisy] = [&smooth, &noisy].map(|dem| {
                let fitted = fitted_profile_curvature(dem, SPACING, window, &whole(dem));
                fitted.unwrap().get(8, 8).unwrap()
            });
            (noisy - smooth).abs()
        };
        assert!(20.0 * error_over(6) < error_over(1));
    }

    #[test]
    fn a_fitted_window_needs_every_cell_and_a_direction() {
        let mut dem = terrain(|x, y| 0.005 * (x * x + y * y));
        dem.set(2, 2, f64::NAN);
        let window = WindowReach {
            columns: 2,
            rows: 2,
        };
        let fitted = fitted_profile_curvature(&dem, SPACING, window, &whole(&dem)).unwrap();
        for (row, column, present) in [
            (4, 4, false),
            (5, 5, true),
            (1, 9, false),
            (2, 9, true),
            (7, 7, false),
        ] {
            let value = fitted.get(row, column).unwrap();
            assert_eq!(!value.is_nan(), present, "row {row} column {column}");
        }
    }

    #[test]
    fn a_window_with_nodata_or_past_the_edge_is_nodata() {
        let mut dem = terrain(|x, y| 0.005 * (x * x + y * y));
        dem.set(11, 13, -9999.0);
        let tangential = tangential_curvature(&dem, SPACING);
        for (row, col, present) in [
            (11, 13, false),
            (10, 12, false),
            (9, 12, true),
            (0, 5, false),
        ] {
            let value = tangential.get(row, col).unwrap();
            assert_eq!(!value.is_nan(), present, "row {row} column {col}");
        }
    }
}
