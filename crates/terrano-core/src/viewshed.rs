use std::ops::Range;

use crate::Raster;
use crate::solar::EARTH_RADIUS_METRES;

/// Cell value where the observer has line of sight to the ground.
pub const VIEWSHED_VISIBLE: f64 = 1.0;

/// Cell value where terrain blocks the observer's line of sight.
pub const VIEWSHED_HIDDEN: f64 = 0.0;

/// Line-of-sight viewshed from one observer cell.
///
/// Casts a ray from the observer's eye to every cell inside `radius` and hides
/// the cell when the terrain the ray crosses stands at a steeper elevation
/// angle than the target itself. Cells past the radius and cells with no
/// elevation stay nodata, as does the whole raster when the observer cell has
/// no elevation or lies outside the grid.
///
/// The ground drops with distance by the curvature of the earth, less the 1/7
/// by which air bends light back down, as in `gdal_viewshed`. Elevations and
/// the raster's cell size are in metres.
///
/// Each ray is sampled once per row or column it crosses, whichever it spans
/// more of, so the work is the cell count times the ray length.
///
/// # Arguments
/// * `dem` — elevation raster
/// * `observer_row`, `observer_col` — the cell the observer stands on
/// * `observer_height` — eye height above that cell's ground, in metres
/// * `radius` — how far the observer looks, in metres.
///   `f64::INFINITY` covers the whole raster.
/// * `rows` — the rows of `dem` to compute, which are the rows of the result
pub fn viewshed(
    dem: &Raster,
    observer_row: usize,
    observer_col: usize,
    observer_height: f64,
    radius: f64,
    rows: Range<usize>,
) -> Raster {
    let mut result = Raster::new(dem.width(), rows.len(), dem.cell_size, dem.nodata);
    let Some(ground) = dem.get(observer_row, observer_col) else {
        return result;
    };
    if dem.is_nodata(ground) {
        return result;
    }
    let eye = ground + observer_height;
    let radius_cells = radius / dem.cell_size;

    for (result_row, row) in rows.enumerate() {
        for col in 0..dem.width() {
            if row == observer_row && col == observer_col {
                result.set(result_row, col, VIEWSHED_VISIBLE);
                continue;
            }
            let target = dem.get(row, col).unwrap();
            if dem.is_nodata(target) {
                continue;
            }
            let row_span = row as f64 - observer_row as f64;
            let col_span = col as f64 - observer_col as f64;
            if row_span.hypot(col_span) > radius_cells {
                continue;
            }
            let clear = has_line_of_sight(
                dem,
                observer_row,
                observer_col,
                eye,
                row_span,
                col_span,
                target,
            );
            let value = if clear {
                VIEWSHED_VISIBLE
            } else {
                VIEWSHED_HIDDEN
            };
            result.set(result_row, col, value);
        }
    }
    result
}

/// Whether the ray from the eye to the cell `row_span, col_span` away clears
/// the terrain between them.
///
/// Angles are compared as rise over run in cell units. A sample exactly on the
/// line of sight grazes it rather than blocking it. A nodata sample obstructs
/// nothing: there is no elevation there to block with.
fn has_line_of_sight(
    dem: &Raster,
    observer_row: usize,
    observer_col: usize,
    eye: f64,
    row_span: f64,
    col_span: f64,
    target: f64,
) -> bool {
    const REFRACTION: f64 = 1.0 / 7.0;
    let drop_at_one_cell = (1.0 - REFRACTION) * dem.cell_size.powi(2) / (2.0 * EARTH_RADIUS_METRES);
    let angle_to =
        |elevation: f64, cells: f64| (elevation - drop_at_one_cell * cells * cells - eye) / cells;
    let length = row_span.hypot(col_span);
    let target_angle = angle_to(target, length);
    let steps = row_span.abs().max(col_span.abs()) as usize;
    for step in 1..steps {
        let along = step as f64 / steps as f64;
        let elevation = sample_bilinear(
            dem,
            observer_row as f64 + row_span * along,
            observer_col as f64 + col_span * along,
        );
        let Some(elevation) = elevation else {
            continue;
        };
        if angle_to(elevation, length * along) > target_angle {
            return false;
        }
    }
    true
}

/// Bilinear elevation at a fractional cell position inside the grid. `None`
/// when any of the four cells around it is nodata.
fn sample_bilinear(dem: &Raster, row: f64, col: f64) -> Option<f64> {
    let row0 = row.floor() as usize;
    let col0 = col.floor() as usize;
    // a position on the far edge floors onto the last cell, so clamp the second
    // corner rather than reading past it
    let row1 = (row0 + 1).min(dem.height().saturating_sub(1));
    let col1 = (col0 + 1).min(dem.width().saturating_sub(1));
    let down = row - row0 as f64;
    let right = col - col0 as f64;

    let mut elevation = 0.0;
    for (r, c, weight) in [
        (row0, col0, (1.0 - down) * (1.0 - right)),
        (row0, col1, (1.0 - down) * right),
        (row1, col0, down * (1.0 - right)),
        (row1, col1, down * right),
    ] {
        let value = dem.get(r, c)?;
        if dem.is_nodata(value) {
            return None;
        }
        elevation += value * weight;
    }
    Some(elevation)
}

#[cfg(test)]
mod tests {
    use super::*;

    const NODATA: f64 = -9999.0;

    fn flat(width: usize, height: usize) -> Raster {
        Raster::from_vec(width, height, vec![0.0; width * height], 1.0, NODATA).unwrap()
    }

    /// A wall across every row, so nothing beyond it can be seen around it.
    fn walled(width: usize, height: usize, wall_col: usize, wall_height: f64) -> Raster {
        let mut dem = flat(width, height);
        for row in 0..height {
            dem.set(row, wall_col, wall_height);
        }
        dem
    }

    fn whole_viewshed(dem: &Raster, row: usize, col: usize, height: f64, radius: f64) -> Raster {
        viewshed(dem, row, col, height, radius, 0..dem.height())
    }

    #[test]
    fn flat_ground_is_all_visible() {
        let dem = flat(9, 9);
        let vs = whole_viewshed(&dem, 4, 4, 2.0, f64::INFINITY);
        for row in 0..9 {
            for col in 0..9 {
                assert_eq!(vs.get(row, col).unwrap(), VIEWSHED_VISIBLE, "({row},{col})");
            }
        }
    }

    #[test]
    fn a_wall_hides_the_ground_behind_it() {
        let (width, height) = (11usize, 5usize);
        let dem = walled(width, height, 5, 50.0);
        let vs = whole_viewshed(&dem, 2, 0, 2.0, f64::INFINITY);

        for col in 1..5 {
            assert_eq!(
                vs.get(2, col).unwrap(),
                VIEWSHED_VISIBLE,
                "col {col} stands in front of the wall"
            );
        }
        assert_eq!(
            vs.get(2, 5).unwrap(),
            VIEWSHED_VISIBLE,
            "the wall top is above the eye"
        );
        for row in 0..height {
            for col in 6..width {
                assert_eq!(
                    vs.get(row, col).unwrap(),
                    VIEWSHED_HIDDEN,
                    "({row},{col}) lies behind the wall"
                );
            }
        }
    }

    /// The shadow the wall casts, which is the part a radial sweep of the
    /// terrain profile cannot express: an eye high enough sees over the wall,
    /// but only past the ground the wall top still occludes.
    #[test]
    fn an_eye_above_the_wall_sees_over_it() {
        let dem = walled(11, 5, 5, 50.0);
        let vs = whole_viewshed(&dem, 2, 0, 200.0, f64::INFINITY);
        // eye 200, wall top 50 five cells out: the shadow reaches 6.67 cells
        assert_eq!(
            vs.get(2, 6).unwrap(),
            VIEWSHED_HIDDEN,
            "the shadow just behind the wall"
        );
        for col in 7..11 {
            assert_eq!(
                vs.get(2, col).unwrap(),
                VIEWSHED_VISIBLE,
                "col {col} lies past the shadow"
            );
        }
    }

    #[test]
    fn a_peak_sees_further_than_a_pit() {
        // a cone rising to the middle column, seen from its top and from its foot
        let (width, height) = (11usize, 5usize);
        let mut dem = flat(width, height);
        for row in 0..height {
            for col in 0..width {
                dem.set(row, col, 20.0 - (col as f64 - 5.0).abs() * 4.0);
            }
        }
        let count_visible =
            |vs: &Raster| vs.data().iter().filter(|&&v| v == VIEWSHED_VISIBLE).count();
        let peak = whole_viewshed(&dem, 2, 5, 2.0, f64::INFINITY);
        let foot = whole_viewshed(&dem, 2, 0, 2.0, f64::INFINITY);
        assert!(
            count_visible(&peak) > count_visible(&foot),
            "peak {} vs foot {}",
            count_visible(&peak),
            count_visible(&foot)
        );
    }

    #[test]
    fn the_sea_ends_at_the_horizon() {
        let mut sea = Raster::from_vec(41, 1, vec![0.0; 41], 1000.0, NODATA).unwrap();
        let seen = whole_viewshed(&sea, 0, 0, 10.0, f64::INFINITY);
        // the horizon of an eye at 10 m is 12.2 km away, and 11.3 km without refraction
        for col in 1..41 {
            let expected = if col <= 12 {
                VIEWSHED_VISIBLE
            } else {
                VIEWSHED_HIDDEN
            };
            assert_eq!(seen.get(0, col).unwrap(), expected, "{col} km");
        }

        // 21.3 m is the height that reaches the line of sight at 30 km
        for (island, expected) in [(20.0, VIEWSHED_HIDDEN), (23.0, VIEWSHED_VISIBLE)] {
            sea.set(0, 30, island);
            let seen = whole_viewshed(&sea, 0, 0, 10.0, f64::INFINITY);
            assert_eq!(seen.get(0, 30).unwrap(), expected, "island of {island} m");
        }
    }

    #[test]
    fn cells_past_the_radius_have_no_verdict() {
        let dem = Raster::from_vec(9, 9, vec![0.0; 81], 10.0, NODATA).unwrap();
        let vs = whole_viewshed(&dem, 4, 4, 2.0, 25.0);
        // cells are 10 units wide, so the radius reaches 2.5 of them
        assert_eq!(vs.get(4, 6).unwrap(), VIEWSHED_VISIBLE);
        assert!(vs.is_nodata(vs.get(4, 7).unwrap()));
    }

    #[test]
    fn an_observer_with_no_ground_under_it_sees_nothing() {
        let mut dem = flat(5, 5);
        dem.set(2, 2, NODATA);
        let vs = whole_viewshed(&dem, 2, 2, 2.0, f64::INFINITY);
        assert!(vs.data().iter().all(|&v| vs.is_nodata(v)));

        let outside = whole_viewshed(&flat(5, 5), 9, 9, 2.0, f64::INFINITY);
        assert!(outside.data().iter().all(|&v| outside.is_nodata(v)));
    }

    #[test]
    fn nodata_terrain_blocks_nothing_and_gets_no_verdict() {
        let mut dem = flat(7, 3);
        dem.set(1, 3, NODATA);
        let vs = whole_viewshed(&dem, 1, 0, 2.0, f64::INFINITY);
        assert!(vs.is_nodata(vs.get(1, 3).unwrap()));
        assert_eq!(vs.get(1, 6).unwrap(), VIEWSHED_VISIBLE);
    }

    #[test]
    fn parts_of_the_rows_have_the_cells_of_the_whole_raster() {
        const SIDE: usize = 40;
        let heights = (0..SIDE * SIDE)
            .map(|cell| ((cell * 7919) % 101) as f64 / 10.0 + (cell / SIDE) as f64)
            .collect();
        let mut dem = Raster::from_vec(SIDE, SIDE, heights, 10.0, NODATA).unwrap();
        dem.set(17, 21, NODATA);
        let whole = whole_viewshed(&dem, 16, 20, 5.0, 180.0);
        for value in [VIEWSHED_VISIBLE, VIEWSHED_HIDDEN, NODATA] {
            assert!(whole.data().contains(&value), "no cell has {value}");
        }
        let parts: Vec<f64> = [0..7, 7..17, 17..SIDE]
            .into_iter()
            .flat_map(|rows| viewshed(&dem, 16, 20, 5.0, 180.0, rows).into_data())
            .collect();
        assert_eq!(parts, whole.data());
    }
}
