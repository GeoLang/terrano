use crate::focal::{RankSet, circle_half_widths, ranked_windows};
use crate::summed_area::{STEPS_PER_UNIT, height_in_steps};
use crate::terrain::gradient;
use crate::{CellBlock, CellSpacing, Error, Raster};

const COARSENING: usize = 3;
const SMOOTHING_RADIUS_CELLS: f64 = 3.0;
const WIDE_WINDOW_RADIUS: usize = 6;

fn share_under(value: f64, threshold: f64, sharpness: f64) -> f64 {
    1.0 / (1.0 + (value / threshold).powf(sharpness))
}

fn flatness(slope_percent: f64, steepest_flat_percent: f64) -> f64 {
    share_under(slope_percent, steepest_flat_percent, 4.0)
}

fn flatness_of_low_ground(flatness: f64, share_of_lower_cells: f64) -> f64 {
    let lowness = share_under(share_of_lower_cells, 0.4, 3.0);
    1.0 - share_under(flatness * lowness, 0.3, 4.0)
}

fn weight_of_level(level: usize, level_flatness: f64) -> f64 {
    let sharpness = ((level as f64 - 0.5) / 0.1).log10() / 1.5f64.log10();
    1.0 - share_under(level_flatness, 0.4, sharpness)
}

fn slope_percent(dem: &Raster) -> Raster {
    let (width, height) = (dem.width(), dem.height());
    let spacing = CellSpacing {
        x: dem.cell_size,
        y: dem.cell_size,
    };
    let height_at = |row: Option<usize>, column: Option<usize>| {
        dem.get(row?, column?)
            .filter(|height| !dem.is_nodata(*height))
    };
    let mut slopes = Raster::new(width, height, dem.cell_size, f64::NAN);
    for row in 0..height {
        for column in 0..width {
            let Some(ground) = height_at(Some(row), Some(column)) else {
                continue;
            };
            let beside = |down: isize, across: isize| {
                height_at(
                    row.checked_add_signed(down),
                    column.checked_add_signed(across),
                )
            };
            // the ground goes on past an edge as it rises on the other side of the cell
            let known_or_mirrored = |down: isize, across: isize| {
                beside(down, across).or_else(|| Some(2.0 * ground - beside(-down, -across)?))
            };
            let side = |down, across| known_or_mirrored(down, across).unwrap_or(ground);
            let window = (0..9)
                .map(|index| {
                    let (down, across) = (index / 3 - 1, index % 3 - 1);
                    known_or_mirrored(down, across)
                        .unwrap_or_else(|| side(down, 0) + side(0, across) - ground)
                })
                .collect();
            let window = Raster::from_vec(3, 3, window, dem.cell_size, f64::NAN)
                .expect("a window has nine cells");
            let (dx, dy) = gradient(&window, spacing, 1, 1);
            slopes.set(row, column, 100.0 * dx.hypot(dy));
        }
    }
    slopes
}

fn in_whole_steps(height: f64) -> f64 {
    // f64 means of equal heights differ in their last digit, and the lower ones count as lower ground
    height_in_steps(height) as f64 / STEPS_PER_UNIT
}

fn smoothed(dem: &Raster) -> Raster {
    const REACH: usize = 5;
    let weights: Vec<f64> = (0..=REACH)
        .map(|offset| (-(offset as f64 / SMOOTHING_RADIUS_CELLS).powi(2)).exp())
        .collect();
    let (width, height) = (dem.width(), dem.height());
    // a weighted sum of heights and the sum of its weights
    let mut along_rows = vec![(0.0, 0.0); width * height];
    for (index, sums) in along_rows.iter_mut().enumerate() {
        let (row, column) = (index / width, index % width);
        for other in column.saturating_sub(REACH)..width.min(column + REACH + 1) {
            let ground = dem.data()[row * width + other];
            if !dem.is_nodata(ground) {
                let weight = weights[other.abs_diff(column)];
                *sums = (sums.0 + weight * ground, sums.1 + weight);
            }
        }
    }
    let mut result = dem.clone();
    for (index, ground) in result.data_mut().iter_mut().enumerate() {
        if dem.is_nodata(*ground) {
            continue;
        }
        let (row, column) = (index / width, index % width);
        let (mut heights, mut weight_sum) = (0.0, 0.0);
        for other in row.saturating_sub(REACH)..height.min(row + REACH + 1) {
            let weight = weights[other.abs_diff(row)];
            let of_row = along_rows[other * width + column];
            heights += weight * of_row.0;
            weight_sum += weight * of_row.1;
        }
        *ground = heights / weight_sum;
    }
    result
}

fn coarsened(dem: &Raster) -> Raster {
    let (width, height) = (dem.width(), dem.height());
    let (columns, rows) = (width.div_ceil(COARSENING), height.div_ceil(COARSENING));
    let cell_size = dem.cell_size * COARSENING as f64;
    let mut coarse = Raster::new(columns, rows, cell_size, f64::NAN);
    for row in 0..rows {
        for column in 0..columns {
            let (first_row, first_column) = (row * COARSENING, column * COARSENING);
            let (mut sum, mut count) = (0.0, 0.0);
            for fine_row in first_row..height.min(first_row + COARSENING) {
                for fine_column in first_column..width.min(first_column + COARSENING) {
                    let ground = dem.data()[fine_row * width + fine_column];
                    if !dem.is_nodata(ground) {
                        sum += ground;
                        count += 1.0;
                    }
                }
            }
            if count > 0.0 {
                coarse.set(row, column, in_whole_steps(sum / count));
            }
        }
    }
    coarse
}

fn refined(coarse: &Raster, factor: usize, row: usize, column: usize) -> f64 {
    let place = |cell: usize, side: usize| {
        let middle = (cell as f64 + 0.5) / factor as f64 - 0.5;
        let middle = middle.clamp(0.0, (side - 1) as f64);
        let before = middle.floor();
        (before as usize, middle - before)
    };
    let (first_row, down) = place(row, coarse.height());
    let (first_column, across) = place(column, coarse.width());
    let (mut sum, mut weight_sum) = (0.0, 0.0);
    for (coarse_row, row_weight) in [(first_row, 1.0 - down), (first_row + 1, down)] {
        for (coarse_column, column_weight) in
            [(first_column, 1.0 - across), (first_column + 1, across)]
        {
            let weight = row_weight * column_weight;
            if weight == 0.0 {
                continue;
            }
            let value = coarse.data()[coarse_row * coarse.width() + coarse_column];
            if !value.is_nan() {
                sum += weight * value;
                weight_sum += weight;
            }
        }
    }
    sum / weight_sum
}

fn share_of_lower_cells(dem: &Raster, radius: usize) -> Raster {
    let whole = CellBlock {
        columns: 0..dem.width(),
        rows: 0..dem.height(),
    };
    let half_widths = circle_half_widths(radius);
    ranked_windows(
        dem,
        &half_widths,
        &whole,
        |ranks: &mut RankSet, values, value| ranks.percent_below(values, value) / 100.0,
    )
}

pub fn valley_flatness(dem: &Raster) -> Result<Raster, Error> {
    if !(dem.cell_size.is_finite() && dem.cell_size > 0.0) {
        return Err(Error::InvalidInput(format!(
            "valley flatness needs a cell size above 0, got {}",
            dem.cell_size
        )));
    }
    // gallant and dowling 2003 have 16 percent for cells of 25 m, and half of it for cells three times larger
    const CELL_METRES: f64 = 25.0;
    const STEEPEST_FLAT_PERCENT: f64 = 16.0;
    let halvings = (dem.cell_size / CELL_METRES).ln() / (COARSENING as f64).ln();
    let steepest_flat = STEEPEST_FLAT_PERCENT * 0.5f64.powf(halvings);

    let mut heights = dem.clone();
    // a level lake at half a step ends on two steps when only its means are rounded
    for ground in heights.data_mut() {
        if !dem.is_nodata(*ground) {
            *ground = in_whole_steps(*ground);
        }
    }

    let width = dem.width();
    let slopes = slope_percent(&heights);
    let near = share_of_lower_cells(&heights, 3);
    let wide = share_of_lower_cells(&heights, WIDE_WINDOW_RADIUS);
    let mut flatnesses = slopes.clone();
    let mut index = Raster::new(width, dem.height(), dem.cell_size, f64::NAN);
    for cell in 0..index.data().len() {
        let slope = slopes.data()[cell];
        if slope.is_nan() {
            continue;
        }
        let of_first = flatness(slope, steepest_flat);
        let of_second = flatness(slope, steepest_flat / 2.0);
        let first = flatness_of_low_ground(of_first, near.data()[cell]);
        let second = flatness_of_low_ground(of_second, wide.data()[cell]);
        let weight = weight_of_level(2, second);
        index.data_mut()[cell] = weight * (1.0 + second) + (1.0 - weight) * first;
        flatnesses.data_mut()[cell] = of_first * of_second;
    }
    drop((slopes, near, wide));

    let mut level = 2;
    let mut factor = 1;
    // the window of a coarser level is wider than the raster
    while heights.width().max(heights.height()) > COARSENING * (2 * WIDE_WINDOW_RADIUS + 1) {
        level += 1;
        let smooth = smoothed(&heights);
        let slopes = slope_percent(&smooth);
        heights = coarsened(&smooth);
        let lower_cells = share_of_lower_cells(&heights, WIDE_WINDOW_RADIUS);
        let steepest_flat = steepest_flat * 0.5f64.powi(level as i32 - 1);
        for cell in 0..index.data().len() {
            let so_far = index.data()[cell];
            if so_far.is_nan() {
                continue;
            }
            let (row, column) = (cell / width, cell % width);
            let slope = refined(&slopes, factor, row, column);
            let lower = refined(&lower_cells, factor * COARSENING, row, column);
            let combined = &mut flatnesses.data_mut()[cell];
            *combined *= flatness(slope, steepest_flat);
            let of_level = flatness_of_low_ground(*combined, lower);
            let weight = weight_of_level(level, of_level);
            index.data_mut()[cell] =
                weight * ((level - 1) as f64 + of_level) + (1.0 - weight) * so_far;
        }
        factor *= COARSENING;
    }
    Ok(index)
}

#[cfg(test)]
mod tests {
    use super::*;

    const SIDE: usize = 162;

    fn raster(cell_size: f64, elevation: impl Fn(f64, f64) -> f64) -> Raster {
        let cells = (0..SIDE * SIDE)
            .map(|index| elevation((index % SIDE) as f64, (index / SIDE) as f64))
            .collect();
        Raster::from_vec(SIDE, SIDE, cells, cell_size, f64::NAN).unwrap()
    }

    // a level floor from column 40 to 80 between slopes that rise 10 m in a cell of 25 m, and a round hilltop at 133
    fn valley_and_hilltop(column: f64) -> f64 {
        let past_the_floor = (40.0 - column).max(column - 80.0).max(0.0);
        match column > 105.0 {
            true => 265.0 - 0.02 * (column - 133.0).powi(2),
            false => 10.0 * past_the_floor,
        }
    }

    #[test]
    fn the_curves_are_half_at_their_thresholds() {
        assert_eq!(flatness(16.0, 16.0), 0.5);
        // a flat cell with 40 % lower cells has a product of a half, and (0.5 / 0.3)^4 is 7.716
        let half_low = flatness_of_low_ground(1.0, 0.4);
        assert!(
            (half_low - 7.716_049 / 8.716_049).abs() < 1e-6,
            "{half_low}"
        );
        // the weight is a half at 0.4 on each level
        for level in 2..8 {
            assert!((weight_of_level(level, 0.4) - 0.5).abs() < 1e-12);
        }
        // log 15 over log 1.5 is 6.68
        let ratio: f64 = 0.6 / 0.4;
        let expected = 1.0 - 1.0 / (1.0 + ratio.powf(6.68));
        assert!((weight_of_level(2, 0.6) - expected).abs() < 1e-3);
    }

    #[test]
    fn a_valley_floor_has_a_high_index_and_slopes_and_hilltops_a_low_one() {
        let index = valley_flatness(&raster(25.0, |column, _| valley_and_hilltop(column))).unwrap();
        let at = |column: usize| index.get(80, column).unwrap();
        assert!(at(60) > 2.5, "floor {}", at(60));
        assert!(at(30) < 0.5, "slope {}", at(30));
        assert!(at(60) > at(42) + 0.5, "floor {} foot {}", at(60), at(42));
        assert!(at(133) < 0.5, "hilltop {}", at(133));
    }

    #[test]
    fn the_index_of_a_rough_valley_is_that_of_an_independent_calculation() {
        const COLUMNS: usize = 130;
        let heights = (0..COLUMNS * COLUMNS)
            .map(|index| {
                let (x, y) = ((index % COLUMNS) as f64, (index / COLUMNS) as f64);
                let past_the_floor = ((x - 60.0 - 8.0 * (y / 25.0).sin()).abs() - 12.0).max(0.0);
                let waves = 0.02 * y * (x * 1.9).sin() * (y * 1.7).cos();
                400.0 - 0.15 * y + 3.0 * past_the_floor.powf(1.3) + waves
            })
            .collect();
        let dem = Raster::from_vec(COLUMNS, COLUMNS, heights, 25.0, f64::NAN).unwrap();
        let index = valley_flatness(&dem).unwrap();
        for (row, column, expected) in [
            (119, 62, 2.904_792),
            (45, 80, 0.499_499),
            (101, 44, 2.803_915),
        ] {
            let value = index.get(row, column).unwrap();
            assert!((value - expected).abs() < 1e-4, "{row} {column} {value}");
        }
    }

    #[test]
    fn level_ground_has_one_index_beside_an_edge_and_a_hole() {
        // 45 + 2^-17 lies between two steps of the rounded heights
        for height in [372.1, 1.1, 45.0 + 0.5 / STEPS_PER_UNIT] {
            let mut dem = raster(25.0, |_, _| height);
            for cell in [(70, 70), (70, 71), (71, 70)] {
                dem.set(cell.0, cell.1, f64::NAN);
            }
            let index = valley_flatness(&dem).unwrap();
            let of_corner = index.get(0, 0).unwrap();
            assert!(of_corner > 3.5, "{of_corner}");
            let present = index.data().iter().filter(|value| !value.is_nan());
            for value in present {
                assert!((value - of_corner).abs() < 1e-9, "{height}: {value}");
            }
        }
    }

    #[test]
    fn the_steepest_flat_ground_halves_for_cells_three_times_larger() {
        // a plane of 16 percent, where a window of radius 3 has 11 of 29 cells below its middle
        let plane = |cell_size: f64, percent: f64| {
            let dem = raster(cell_size, |_, row| {
                5000.0 - row * cell_size * percent / 100.0
            });
            valley_flatness(&dem).unwrap().get(80, 80).unwrap()
        };
        let of_paper = plane(25.0, 16.0);
        assert!((plane(75.0, 8.0) - of_paper).abs() < 1e-9);
        assert!((plane(75.0, 16.0) - of_paper).abs() > 1e-2);
    }

    #[test]
    fn slopes_reach_the_edge_and_a_hole() {
        let mut dem = raster(10.0, |column, row| 100.0 + 2.0 * column - 1.5 * row);
        dem.set(50, 50, f64::NAN);
        let slopes = slope_percent(&dem);
        for (row, column) in [(0, 0), (0, 40), (161, 161), (50, 51), (49, 49), (90, 90)] {
            let slope = slopes.get(row, column).unwrap();
            assert!((slope - 25.0).abs() < 1e-9, "{row} {column} {slope}");
        }
        assert!(slopes.get(50, 50).unwrap().is_nan());
        let index = valley_flatness(&dem).unwrap();
        let missing = index.data().iter().filter(|value| value.is_nan()).count();
        assert_eq!(missing, 1);
    }

    #[test]
    fn smoothing_and_coarser_cells_keep_a_plane() {
        let plane = |column: f64, row: f64| 100.0 + 2.0 * column - 1.5 * row;
        let dem = raster(10.0, plane);
        let coarse = coarsened(&coarsened(&smoothed(&dem)));
        for (row, column) in [(80, 80), (61, 97)] {
            let fine = refined(&coarse, 9, row, column);
            assert!((fine - plane(column as f64, row as f64)).abs() < 1e-9);
        }
    }
}
