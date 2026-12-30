use crate::focal::{RankSet, ranked_windows};
use crate::summed_area::{SummedAreaTable, WindowSums, check_window, height_in_steps, within};
use crate::terrain::gradient;
use crate::{CellBlock, CellSpacing, Error, Raster, WindowReach};

pub struct LargestDeviation {
    pub deviation: Raster,
    pub reached_rows: Raster,
}

#[derive(Debug, Clone, Copy, PartialEq, Eq)]
#[repr(u8)]
pub enum SlopePosition {
    Ridge = 1,
    UpperSlope,
    MiddleSlope,
    Flat,
    LowerSlope,
    Valley,
}

const NO_POSITION: f64 = 0.0;

#[derive(Clone, Copy, Default)]
struct HeightSums {
    squares: i128,
    heights: i64,
    cells: u32,
}

impl WindowSums for HeightSums {
    fn of_cell(height: i64, _column: usize, _row: usize) -> HeightSums {
        HeightSums {
            squares: i128::from(height) * i128::from(height),
            heights: height,
            cells: 1,
        }
    }

    fn plus(self, other: HeightSums) -> HeightSums {
        HeightSums {
            squares: self.squares.wrapping_add(other.squares),
            heights: self.heights.wrapping_add(other.heights),
            cells: self.cells.wrapping_add(other.cells),
        }
    }

    fn minus(self, other: HeightSums) -> HeightSums {
        HeightSums {
            squares: self.squares.wrapping_sub(other.squares),
            heights: self.heights.wrapping_sub(other.heights),
            cells: self.cells.wrapping_sub(other.cells),
        }
    }
}

impl HeightSums {
    fn deviation_of(self, height: i64) -> f64 {
        let cells = i128::from(self.cells);
        let heights = i128::from(self.heights);
        let squared_deviations = cells * self.squares - heights * heights;
        if squared_deviations == 0 {
            return 0.0;
        }
        (cells * i128::from(height) - heights) as f64 / (squared_deviations as f64).sqrt()
    }
}

pub fn largest_deviation(
    dem: &Raster,
    windows: &[WindowReach],
    cells: &CellBlock,
) -> Result<LargestDeviation, Error> {
    for window in windows {
        check_window(dem, *window)?;
    }
    let (width, height) = (dem.width(), dem.height());
    let table = SummedAreaTable::<HeightSums>::new(dem)?;
    let mut deviations = Raster::new(width, height, dem.cell_size, f64::NAN);
    let mut reached_rows = deviations.clone();
    for row in cells.rows.clone() {
        for window in windows {
            let window_rows = within(row, window.rows, height);
            for column in cells.columns.clone() {
                let cell = row * width + column;
                let ground = dem.data()[cell];
                if dem.is_nodata(ground) {
                    continue;
                }
                let sums = table.sums(within(column, window.columns, width), window_rows.clone());
                let deviation = sums.deviation_of(height_in_steps(ground));
                let largest = &mut deviations.data_mut()[cell];
                if largest.is_nan() || deviation.abs() > largest.abs() {
                    *largest = deviation;
                    reached_rows.data_mut()[cell] = window.rows as f64;
                }
            }
        }
    }
    Ok(LargestDeviation {
        deviation: deviations,
        reached_rows,
    })
}

impl SlopePosition {
    pub fn check_flatness(degrees: f64) -> Result<(), Error> {
        if (0.0..90.0).contains(&degrees) {
            return Ok(());
        }
        Err(Error::InvalidInput(format!(
            "slope position flatness is {degrees} degrees, not from 0 to below 90"
        )))
    }

    fn of(deviation: f64, is_flat: Option<bool>) -> Option<SlopePosition> {
        // weiss 2001 has these breakpoints
        if deviation > 1.0 {
            Some(SlopePosition::Ridge)
        } else if deviation > 0.5 {
            Some(SlopePosition::UpperSlope)
        } else if deviation < -1.0 {
            Some(SlopePosition::Valley)
        } else if deviation < -0.5 {
            Some(SlopePosition::LowerSlope)
        } else {
            match is_flat? {
                true => Some(SlopePosition::Flat),
                false => Some(SlopePosition::MiddleSlope),
            }
        }
    }
}

pub fn slope_position(
    dem: &Raster,
    spacing: CellSpacing,
    window: WindowReach,
    flatness_degrees: f64,
    cells: &CellBlock,
) -> Result<Raster, Error> {
    SlopePosition::check_flatness(flatness_degrees)?;
    let flat_gradient = flatness_degrees.to_radians().tan();
    let (width, height) = (dem.width(), dem.height());
    let deviations = largest_deviation(dem, &[window], cells)?.deviation;
    let mut positions = Raster::new(width, height, dem.cell_size, NO_POSITION);
    for row in cells.rows.clone() {
        for column in cells.columns.clone() {
            let deviation = deviations.data()[row * width + column];
            if deviation.is_nan() {
                continue;
            }
            let has_neighbours = (1..width - 1).contains(&column) && (1..height - 1).contains(&row);
            let steepness = has_neighbours
                .then(|| gradient(dem, spacing, row, column))
                .map(|(dx, dy)| dx.hypot(dy))
                .filter(|steepness| !steepness.is_nan());
            let is_flat = steepness.map(|steepness| steepness <= flat_gradient);
            if let Some(position) = SlopePosition::of(deviation, is_flat) {
                positions.set(row, column, f64::from(position as u8));
            }
        }
    }
    Ok(positions)
}

pub fn height_percentile(dem: &Raster, window: WindowReach, cells: &CellBlock) -> Raster {
    let half_widths = vec![window.columns; 2 * window.rows + 1];
    ranked_windows(dem, &half_widths, cells, RankSet::percent_below)
}

#[cfg(test)]
mod tests {
    use super::*;

    const SQUARE: CellSpacing = CellSpacing { x: 10.0, y: 10.0 };

    fn raster(side: usize, elevation: impl Fn(usize, usize) -> f64) -> Raster {
        let cells = (0..side * side)
            .map(|index| elevation(index % side, index / side))
            .collect();
        Raster::from_vec(side, side, cells, 10.0, f64::NAN).unwrap()
    }

    fn whole(dem: &Raster) -> CellBlock {
        CellBlock {
            columns: 0..dem.width(),
            rows: 0..dem.height(),
        }
    }

    fn reaching(cells: usize) -> WindowReach {
        WindowReach {
            columns: cells,
            rows: cells,
        }
    }

    // hills with the noise of a scan, 2900 m above the sea
    fn alps(column: usize, row: usize) -> f64 {
        let (x, y) = (column as f64, row as f64);
        let noise = ((column * 7919 + row * 104_729) % 1000) as f64 / 10_000.0;
        2900.0 + 30.0 * (x / 9.0).sin() * (y / 13.0).cos() + noise
    }

    #[test]
    fn a_single_summit_is_eight_over_the_square_root_of_eight() {
        // heights 9 and eight times 0 have a mean of 1 and a variance of 8
        let dem = raster(
            9,
            |column, row| if (column, row) == (4, 4) { 9.0 } else { 0.0 },
        );
        let windows = [1, 2, 4].map(reaching);
        let found = largest_deviation(&dem, &windows, &whole(&dem)).unwrap();
        // the farther windows have 25 and 81 cells, a summit among n cells deviates by the root of n - 1
        assert!((found.deviation.get(4, 4).unwrap() - 80f64.sqrt()).abs() < 1e-12);
        assert_eq!(found.reached_rows.get(4, 4), Some(4.0));
        let near = largest_deviation(&dem, &windows[..1], &whole(&dem)).unwrap();
        assert!((near.deviation.get(4, 4).unwrap() - 8f64.sqrt()).abs() < 1e-12);
        // beside the summit the mean is 1 too, and the cell is at 0
        let beside = near.deviation.get(4, 3).unwrap();
        assert!((beside + 1.0 / 8f64.sqrt()).abs() < 1e-12, "{beside}");
    }

    #[test]
    fn the_window_with_the_largest_deviation_is_found_on_a_ridge_of_that_width() {
        // a plateau 5 columns wide, 20 m above a plain that rises to a wall 9 columns away
        let dem = raster(41, |column, _| match column.abs_diff(20) {
            0..=2 => 20.0,
            3..=9 => 0.0,
            _ => 60.0,
        });
        let windows: Vec<WindowReach> = (1..=15).map(reaching).collect();
        let found = largest_deviation(&dem, &windows, &whole(&dem)).unwrap();
        assert_eq!(found.reached_rows.get(20, 20), Some(9.0));
        // 5 of 19 columns are 20 higher
        let share: f64 = 5.0 / 19.0;
        let expected = ((1.0 - share) / share).sqrt();
        let deviation = found.deviation.get(20, 20).unwrap();
        assert!((deviation - expected).abs() < 1e-12, "{deviation}");
    }

    #[test]
    fn deviations_equal_those_of_heights_added_one_by_one() {
        let dem = raster(60, |column, row| match (column, row) {
            (20..25, 30..33) => f64::NAN,
            _ => alps(column, row),
        });
        for window in [
            reaching(1),
            reaching(7),
            reaching(80),
            WindowReach {
                columns: 9,
                rows: 2,
            },
        ] {
            let found = largest_deviation(&dem, &[window], &whole(&dem)).unwrap();
            let percentiles = height_percentile(&dem, window, &whole(&dem));
            for (column, row) in [(0, 0), (59, 31), (19, 30), (33, 41), (26, 29)] {
                let ground = dem.get(row, column).unwrap();
                let heights: Vec<f64> = within(row, window.rows, 60)
                    .flat_map(|r| within(column, window.columns, 60).map(move |c| (r, c)))
                    .map(|(r, c)| dem.get(r, c).unwrap())
                    .filter(|height| !height.is_nan())
                    .collect();
                let count = heights.len() as f64;
                let mean = heights.iter().map(|h| h - ground).sum::<f64>() / count;
                let squares = heights.iter().map(|h| (h - ground - mean).powi(2));
                let expected = -mean / (squares.sum::<f64>() / count).sqrt();
                let deviation = found.deviation.get(row, column).unwrap();
                assert!(
                    (deviation - expected).abs() < 1e-3,
                    "{deviation} {expected}"
                );
                let lower = heights.iter().filter(|height| **height < ground).count();
                let percent = percentiles.get(row, column).unwrap();
                assert!((percent - 100.0 * lower as f64 / count).abs() < 1e-9);
            }
            assert!(found.deviation.get(31, 22).unwrap().is_nan());
            assert!(percentiles.get(31, 22).unwrap().is_nan());
        }
    }

    #[test]
    fn a_block_of_a_cut_has_the_bits_of_the_whole_raster() {
        let dem = raster(90, alps);
        let cut = raster(60, |column, row| alps(column + 21, row + 17));
        let windows = [2, 5, 11].map(reaching);
        let in_cut = CellBlock {
            columns: 11..40,
            rows: 11..49,
        };
        let large = largest_deviation(&dem, &windows, &whole(&dem)).unwrap();
        let small = largest_deviation(&cut, &windows, &in_cut).unwrap();
        let large_percent = height_percentile(&dem, windows[2], &whole(&dem));
        let small_percent = height_percentile(&cut, windows[2], &in_cut);
        for (of_whole, of_cut) in [
            (&large.deviation, &small.deviation),
            (&large.reached_rows, &small.reached_rows),
            (&large_percent, &small_percent),
        ] {
            for row in in_cut.rows.clone() {
                for column in in_cut.columns.clone() {
                    let expected = of_whole.get(row + 17, column + 21);
                    assert_eq!(of_cut.get(row, column), expected, "{column} {row}");
                }
            }
            assert!(of_cut.get(5, 20).unwrap().is_nan());
        }
    }

    #[test]
    fn upside_down_terrain_has_the_opposite_deviation_in_the_same_windows() {
        let dem = raster(50, alps);
        let upside_down = raster(50, |column, row| -alps(column, row));
        let windows = [1, 3, 8, 15].map(reaching);
        let upright = largest_deviation(&dem, &windows, &whole(&dem)).unwrap();
        let turned = largest_deviation(&upside_down, &windows, &whole(&dem)).unwrap();
        assert_eq!(upright.reached_rows.data(), turned.reached_rows.data());
        for (above, below) in upright.deviation.data().iter().zip(turned.deviation.data()) {
            assert!((above + below).abs() < 1e-9, "{above} {below}");
        }
    }

    #[test]
    fn classes_change_at_the_breaks_of_weiss() {
        for (deviation, position) in [
            (1.1, SlopePosition::Ridge),
            (0.9, SlopePosition::UpperSlope),
            (0.6, SlopePosition::UpperSlope),
            (0.4, SlopePosition::MiddleSlope),
            (-0.4, SlopePosition::MiddleSlope),
            (-0.6, SlopePosition::LowerSlope),
            (-0.9, SlopePosition::LowerSlope),
            (-1.1, SlopePosition::Valley),
        ] {
            let assigned = SlopePosition::of(deviation, Some(false));
            assert_eq!(assigned, Some(position), "{deviation}");
        }
    }

    #[test]
    fn positions_run_from_the_ridge_down_to_the_valley() {
        // straight slopes of 45 degrees between a crest at column 10 and valleys at 0 and 20
        let dem = raster(41, |column, _| 10.0 * (column % 20).abs_diff(10) as f64);
        let positions = slope_position(&dem, SQUARE, reaching(10), 5.0, &whole(&dem)).unwrap();
        let of_columns: Vec<f64> = (20..=30).map(|c| positions.get(20, c).unwrap()).collect();
        assert_eq!(of_columns[0], 1.0);
        assert_eq!(of_columns[10], 6.0);
        assert!(of_columns.is_sorted(), "{of_columns:?}");
        for position in [2.0, 3.0, 5.0] {
            assert!(of_columns.contains(&position), "{of_columns:?}");
        }
    }

    #[test]
    fn level_ground_is_flat_and_a_plane_is_a_middle_slope_past_the_flatness() {
        let tilted = |degrees: f64| {
            let rise = 10.0 * degrees.to_radians().tan();
            let dem = raster(15, |column, _| 700.0 + rise * column as f64);
            slope_position(&dem, SQUARE, reaching(3), 5.0, &whole(&dem)).unwrap()
        };
        assert_eq!(tilted(0.0).get(7, 7), Some(4.0));
        assert_eq!(tilted(4.8).get(7, 7), Some(4.0));
        assert_eq!(tilted(5.2).get(7, 7), Some(3.0));
        // the slope at the raster's edge is unknown
        assert_eq!(tilted(0.0).get(0, 7), Some(0.0));
    }

    #[test]
    fn the_percentile_counts_only_lower_cells() {
        let steps = raster(5, |column, _| column as f64);
        let percentiles = height_percentile(&steps, reaching(1), &whole(&steps));
        // three of nine, and three of the six inside the raster
        assert!((percentiles.get(2, 2).unwrap() - 100.0 / 3.0).abs() < 1e-12);
        assert_eq!(percentiles.get(2, 4), Some(50.0));
        assert_eq!(percentiles.get(2, 0), Some(0.0));
        let lake = raster(5, |_, _| 372.0);
        let level = height_percentile(&lake, reaching(2), &whole(&lake));
        assert_eq!(level.get(2, 2), Some(0.0));
    }

    #[test]
    fn a_window_whose_sums_can_overflow_is_refused() {
        let dem = Raster::from_vec(2100, 2100, vec![0.0; 2100 * 2100], 10.0, f64::NAN).unwrap();
        let no_cells = CellBlock {
            columns: 0..0,
            rows: 0..0,
        };
        let refused = largest_deviation(&dem, &[reaching(1050)], &no_cells);
        let error = refused.err().unwrap().to_string();
        assert!(error.contains("2100 x 2100"), "{error}");
        assert!(largest_deviation(&dem, &[reaching(1000)], &no_cells).is_ok());
    }

    #[test]
    fn heights_that_are_unmarked_nodata_are_refused() {
        let dem = raster(5, |column, _| if column == 0 { -3.4e38 } else { 5.0 });
        let error = largest_deviation(&dem, &[reaching(1)], &whole(&dem));
        assert!(error.err().unwrap().to_string().contains("nodata"));
    }
}
