use crate::terrain::gradient;
use crate::{CellSpacing, Raster};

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
