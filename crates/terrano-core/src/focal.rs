//! Moving-window statistics. Every output cell summarizes its neighbourhood,
//! which is how a noisy grid gets smoothed, a classified one gets its majority
//! filter, and local relief gets measured.

use crate::{CellBlock, ClassDiversity, Raster};

/// Which summary a focal pass reports.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum FocalStat {
    Min,
    Max,
    Mean,
    Sum,
    Std,
    Median,
    Majority,
    /// max - min, the local relief
    Range,
    // the measures of ClassDiversity
    Richness,
    Shannon,
    Simpson,
    Pielou,
}

/// Window shape at a given radius.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum Neighborhood {
    Square,
    Circle,
}

pub(crate) fn circle_half_widths(radius: usize) -> Vec<usize> {
    (0..=2 * radius)
        .map(|window_row| (radius.pow(2) - window_row.abs_diff(radius).pow(2)).isqrt())
        .collect()
}

/// Summarize each cell's neighbourhood.
///
/// The window clips at the raster edge and skips nodata neighbours, so a
/// border cell reports over the part of the window that exists. A nodata cell
/// stays nodata rather than being filled from its neighbours, which would grow
/// the data area on every pass.
pub fn focal_stats(raster: &Raster, radius: usize, shape: Neighborhood, stat: FocalStat) -> Raster {
    let half_widths = match shape {
        Neighborhood::Square => vec![radius; 2 * radius + 1],
        Neighborhood::Circle => circle_half_widths(radius),
    };
    let whole = CellBlock {
        columns: 0..raster.width(),
        rows: 0..raster.height(),
    };
    match stat {
        FocalStat::Min => combined_windows(raster, &half_widths, |cells: Extremes| cells.lowest),
        FocalStat::Max => combined_windows(raster, &half_widths, |cells: Extremes| cells.highest),
        FocalStat::Range => combined_windows(raster, &half_widths, |cells: Extremes| {
            cells.highest - cells.lowest
        }),
        FocalStat::Sum => combined_windows(raster, &half_widths, |cells: Totals| cells.sum),
        FocalStat::Mean => combined_windows(raster, &half_widths, |cells: Totals| {
            cells.sum / cells.count
        }),
        FocalStat::Std => combined_windows(raster, &half_widths, |cells: Deviations| {
            (cells.squares / cells.count).sqrt()
        }),
        FocalStat::Median => ranked_windows(raster, &half_widths, &whole, RankSet::median),
        FocalStat::Majority => {
            ranked_windows(raster, &half_widths, &whole, RankCounts::most_common_value)
        }
        FocalStat::Richness => {
            class_windows(raster, &half_widths, &whole, |found| found.classes as f64)
        }
        FocalStat::Shannon => class_windows(raster, &half_widths, &whole, |found| found.shannon),
        FocalStat::Simpson => class_windows(raster, &half_widths, &whole, |found| found.simpson),
        FocalStat::Pielou => {
            class_windows(raster, &half_widths, &whole, |found| found.pielou_evenness)
        }
    }
}

trait CellSummary: Copy {
    const EMPTY: Self;
    fn of(value: f64) -> Self;
    fn with(self, other: Self) -> Self;
}

#[derive(Clone, Copy)]
struct Extremes {
    lowest: f64,
    highest: f64,
}

impl CellSummary for Extremes {
    const EMPTY: Extremes = Extremes {
        lowest: f64::INFINITY,
        highest: f64::NEG_INFINITY,
    };

    fn of(value: f64) -> Extremes {
        Extremes {
            lowest: value,
            highest: value,
        }
    }

    fn with(self, other: Extremes) -> Extremes {
        Extremes {
            lowest: self.lowest.min(other.lowest),
            highest: self.highest.max(other.highest),
        }
    }
}

#[derive(Clone, Copy)]
struct Totals {
    count: f64,
    sum: f64,
}

impl CellSummary for Totals {
    const EMPTY: Totals = Totals {
        count: 0.0,
        sum: 0.0,
    };

    fn of(value: f64) -> Totals {
        Totals {
            count: 1.0,
            sum: value,
        }
    }

    fn with(self, other: Totals) -> Totals {
        Totals {
            count: self.count + other.count,
            sum: self.sum + other.sum,
        }
    }
}

#[derive(Clone, Copy)]
struct Deviations {
    count: f64,
    mean: f64,
    squares: f64,
}

impl CellSummary for Deviations {
    const EMPTY: Deviations = Deviations {
        count: 0.0,
        mean: 0.0,
        squares: 0.0,
    };

    fn of(value: f64) -> Deviations {
        Deviations {
            count: 1.0,
            mean: value,
            // inf * 0.0 is nan, the std of a window with an infinite value
            squares: value * 0.0,
        }
    }

    fn with(self, other: Deviations) -> Deviations {
        let count = self.count + other.count;
        if count == 0.0 {
            return self;
        }
        // f64 has no digits left for a deviation of 1 cm in a sum of squared heights, so squared deviations are added
        let difference = other.mean - self.mean;
        let share = other.count / count;
        Deviations {
            count,
            mean: self.mean + difference * share,
            squares: self.squares + other.squares + difference * difference * self.count * share,
        }
    }
}

fn combine_each<S: CellSummary>(summaries: &mut [S], others: &[S]) {
    for (summary, other) in summaries.iter_mut().zip(others) {
        *summary = summary.with(*other);
    }
}

fn combined_windows<S: CellSummary>(
    raster: &Raster,
    half_widths: &[usize],
    statistic: impl Fn(S) -> f64,
) -> Raster {
    let (width, height) = (raster.width(), raster.height());
    let radius = half_widths.len() / 2;
    let mut windows = vec![S::EMPTY; width * height];
    for row in 0..height {
        let cells: Vec<S> = raster.data()[row * width..][..width]
            .iter()
            .map(|&value| match raster.is_nodata(value) {
                true => S::EMPTY,
                false => S::of(value),
            })
            .collect();
        let mut spans = cells.clone();
        for half_width in 0..=radius {
            if (1..width).contains(&half_width) {
                combine_each(&mut spans, &cells[half_width..]);
                combine_each(&mut spans[half_width..], &cells);
            }
            for window_row in row.saturating_sub(radius)..height.min(row + radius + 1) {
                if half_widths[window_row + radius - row] == half_width {
                    combine_each(&mut windows[window_row * width..][..width], &spans);
                }
            }
        }
    }
    let mut result = raster.clone();
    for (cell, window) in result.data_mut().iter_mut().zip(windows) {
        *cell = match raster.is_nodata(*cell) {
            true => raster.nodata,
            false => statistic(window),
        };
    }
    result
}

pub(crate) trait RankedWindow {
    const EQUAL_VALUES_SHARE_A_RANK: bool;
    fn with_ranks(ranks: usize) -> Self;
    fn add(&mut self, rank: usize);
    fn remove(&mut self, rank: usize);
}

pub(crate) struct RankSet {
    words: Vec<u64>,
    count: usize,
    word: usize,
    count_before_word: usize,
}

impl RankSet {
    fn nth_rank(&mut self, position: usize) -> usize {
        while self.count_before_word > position {
            self.word -= 1;
            self.count_before_word -= self.words[self.word].count_ones() as usize;
        }
        loop {
            let count_after_word =
                self.count_before_word + self.words[self.word].count_ones() as usize;
            if count_after_word > position {
                break;
            }
            self.count_before_word = count_after_word;
            self.word += 1;
        }
        let mut bits = self.words[self.word];
        for _ in self.count_before_word..position {
            bits &= bits - 1;
        }
        self.word * 64 + bits.trailing_zeros() as usize
    }

    fn median(&mut self, value_of_rank: &[f64], _value: f64) -> f64 {
        let middle = self.count / 2;
        if self.count.is_multiple_of(2) {
            let below = value_of_rank[self.nth_rank(middle - 1)];
            (below + value_of_rank[self.nth_rank(middle)]) / 2.0
        } else {
            value_of_rank[self.nth_rank(middle)]
        }
    }

    pub(crate) fn percent_below(&mut self, value_of_rank: &[f64], value: f64) -> f64 {
        let rank = value_of_rank.partition_point(|lower| *lower < value);
        while self.word > rank / 64 {
            self.word -= 1;
            self.count_before_word -= self.words[self.word].count_ones() as usize;
        }
        while self.word < rank / 64 {
            self.count_before_word += self.words[self.word].count_ones() as usize;
            self.word += 1;
        }
        let lower_bits = self.words[self.word] & ((1 << (rank % 64)) - 1);
        let below = self.count_before_word + lower_bits.count_ones() as usize;
        100.0 * below as f64 / self.count as f64
    }
}

impl RankedWindow for RankSet {
    const EQUAL_VALUES_SHARE_A_RANK: bool = false;

    fn with_ranks(ranks: usize) -> RankSet {
        RankSet {
            words: vec![0; ranks.div_ceil(64)],
            count: 0,
            word: 0,
            count_before_word: 0,
        }
    }

    fn add(&mut self, rank: usize) {
        self.words[rank / 64] |= 1 << (rank % 64);
        self.count += 1;
        self.count_before_word += usize::from(rank / 64 < self.word);
    }

    fn remove(&mut self, rank: usize) {
        self.words[rank / 64] &= !(1 << (rank % 64));
        self.count -= 1;
        self.count_before_word -= usize::from(rank / 64 < self.word);
    }
}

struct RankCounts {
    largest_count_below: Vec<u32>,
    first_leaf: usize,
}

impl RankCounts {
    fn set_count(&mut self, rank: usize, count: u32) {
        let mut node = self.first_leaf + rank;
        let mut largest = count;
        while self.largest_count_below[node] != largest {
            self.largest_count_below[node] = largest;
            if node == 1 {
                return;
            }
            largest = largest.max(self.largest_count_below[node ^ 1]);
            node /= 2;
        }
    }

    fn most_common_value(&mut self, value_of_rank: &[f64], _value: f64) -> f64 {
        let mut node = 1;
        while node < self.first_leaf {
            node *= 2;
            if self.largest_count_below[node] != self.largest_count_below[1] {
                node += 1;
            }
        }
        value_of_rank[node - self.first_leaf]
    }
}

impl RankedWindow for RankCounts {
    const EQUAL_VALUES_SHARE_A_RANK: bool = true;

    fn with_ranks(ranks: usize) -> RankCounts {
        let first_leaf = ranks.next_power_of_two();
        RankCounts {
            largest_count_below: vec![0; 2 * first_leaf],
            first_leaf,
        }
    }

    fn add(&mut self, rank: usize) {
        self.set_count(rank, self.largest_count_below[self.first_leaf + rank] + 1);
    }

    fn remove(&mut self, rank: usize) {
        self.set_count(rank, self.largest_count_below[self.first_leaf + rank] - 1);
    }
}

struct ClassCounts {
    cells_of_rank: Vec<u64>,
    // ranks with a cell in the window, in order
    present: Vec<usize>,
}

impl RankedWindow for ClassCounts {
    const EQUAL_VALUES_SHARE_A_RANK: bool = true;

    fn with_ranks(ranks: usize) -> ClassCounts {
        ClassCounts {
            cells_of_rank: vec![0; ranks],
            present: Vec::new(),
        }
    }

    fn add(&mut self, rank: usize) {
        self.cells_of_rank[rank] += 1;
        if self.cells_of_rank[rank] == 1 {
            let place = self.present.partition_point(|other| *other < rank);
            self.present.insert(place, rank);
        }
    }

    fn remove(&mut self, rank: usize) {
        self.cells_of_rank[rank] -= 1;
        if self.cells_of_rank[rank] == 0 {
            let place = self.present.partition_point(|other| *other < rank);
            self.present.remove(place);
        }
    }
}

fn class_windows(
    raster: &Raster,
    half_widths: &[usize],
    cells: &CellBlock,
    measure: impl Fn(ClassDiversity) -> f64,
) -> Raster {
    ranked_windows(
        raster,
        half_widths,
        cells,
        |window: &mut ClassCounts, _, _| {
            let cells = window
                .present
                .iter()
                .map(|rank| window.cells_of_rank[*rank]);
            measure(ClassDiversity::of(cells))
        },
    )
}

pub(crate) fn ranked_windows<W: RankedWindow>(
    raster: &Raster,
    half_widths: &[usize],
    cells: &CellBlock,
    statistic: impl Fn(&mut W, &[f64], f64) -> f64,
) -> Raster {
    // blocks of 32 and 64 cells a side took from 20 % less to 45 % more time at radius 1 to 50
    const SMALLEST_BLOCK_SIDE: usize = 128;
    let (width, height) = (raster.width(), raster.height());
    let window_columns = 2 * widest_half(half_widths) + 1;
    let block_side = half_widths
        .len()
        .max(window_columns)
        .max(SMALLEST_BLOCK_SIDE);
    let mut result = Raster::new(width, height, raster.cell_size, raster.nodata);
    for first_row in cells.rows.clone().step_by(block_side) {
        for first_column in cells.columns.clone().step_by(block_side) {
            let block = CellBlock {
                columns: first_column..cells.columns.end.min(first_column + block_side),
                rows: first_row..cells.rows.end.min(first_row + block_side),
            };
            rank_windows_of_block(raster, half_widths, block, &statistic, &mut result);
        }
    }
    result
}

fn widest_half(half_widths: &[usize]) -> usize {
    half_widths.iter().copied().max().unwrap_or(0)
}

fn rank_windows_of_block<W: RankedWindow>(
    raster: &Raster,
    half_widths: &[usize],
    block: CellBlock,
    statistic: &impl Fn(&mut W, &[f64], f64) -> f64,
    result: &mut Raster,
) {
    let CellBlock { columns, rows } = block;
    let radius = half_widths.len() / 2;
    let column_radius = widest_half(half_widths);
    let width = raster.width();
    let read_rows = rows.start.saturating_sub(radius)..raster.height().min(rows.end + radius);
    let read_columns =
        columns.start.saturating_sub(column_radius)..width.min(columns.end + column_radius);

    let mut sorted: Vec<(f64, usize)> = read_rows
        .clone()
        .flat_map(|row| &raster.data()[row * width..][read_columns.clone()])
        .enumerate()
        .filter(|(_, value)| !raster.is_nodata(**value))
        .map(|(cell, value)| (*value, cell))
        .collect();
    sorted.sort_unstable_by(|a, b| a.0.total_cmp(&b.0));
    let mut value_of_rank: Vec<f64> = Vec::with_capacity(sorted.len());
    let mut ranks: Vec<Option<u32>> = vec![None; read_rows.len() * read_columns.len()];
    for (value, cell) in sorted {
        if !(W::EQUAL_VALUES_SHARE_A_RANK && value_of_rank.last() == Some(&value)) {
            value_of_rank.push(value);
        }
        ranks[cell] = Some((value_of_rank.len() - 1) as u32);
    }

    for row in rows {
        let mut window = W::with_ranks(value_of_rank.len());
        let window_rows: Vec<(&[Option<u32>], usize)> = (row.saturating_sub(radius)
            ..raster.height().min(row + radius + 1))
            .map(|window_row| {
                let start = (window_row - read_rows.start) * read_columns.len();
                (
                    &ranks[start..][..read_columns.len()],
                    half_widths[window_row + radius - row],
                )
            })
            .collect();
        for column_and_radius in read_columns.start..columns.end + column_radius {
            let step = column_and_radius - read_columns.start;
            for (ranks, half_width) in &window_rows {
                let entering = (step + half_width).checked_sub(column_radius);
                if let Some(&Some(rank)) = entering.and_then(|column| ranks.get(column)) {
                    window.add(rank as usize);
                }
                let leaving = step.checked_sub(column_radius + half_width + 1);
                if let Some(&Some(rank)) = leaving.and_then(|column| ranks.get(column)) {
                    window.remove(rank as usize);
                }
            }
            if column_and_radius < columns.start + column_radius {
                continue;
            }
            let cell = row * width + column_and_radius - column_radius;
            let value = raster.data()[cell];
            if !raster.is_nodata(value) {
                result.data_mut()[cell] = statistic(&mut window, &value_of_rank, value);
            }
        }
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    const NODATA: f64 = -9999.0;

    fn raster(width: usize, height: usize, data: Vec<f64>) -> Raster {
        Raster::from_vec(width, height, data, 1.0, NODATA).unwrap()
    }

    #[test]
    fn mean_over_a_full_window_averages_the_neighbourhood() {
        let src = raster(3, 3, vec![1.0, 2.0, 3.0, 4.0, 5.0, 6.0, 7.0, 8.0, 9.0]);
        let out = focal_stats(&src, 1, Neighborhood::Square, FocalStat::Mean);

        // the centre sees all nine cells
        assert_eq!(out.get(1, 1).unwrap(), 5.0);
        // the top-left corner sees only the 2x2 it clips to
        assert_eq!(out.get(0, 0).unwrap(), (1.0 + 2.0 + 4.0 + 5.0) / 4.0);
    }

    #[test]
    fn min_max_and_range_read_the_window_extremes() {
        let src = raster(3, 3, vec![1.0, 2.0, 3.0, 4.0, 5.0, 6.0, 7.0, 8.0, 9.0]);

        let min = focal_stats(&src, 1, Neighborhood::Square, FocalStat::Min);
        let max = focal_stats(&src, 1, Neighborhood::Square, FocalStat::Max);
        let range = focal_stats(&src, 1, Neighborhood::Square, FocalStat::Range);

        assert_eq!(min.get(1, 1).unwrap(), 1.0);
        assert_eq!(max.get(1, 1).unwrap(), 9.0);
        assert_eq!(range.get(1, 1).unwrap(), 8.0);
    }

    #[test]
    fn median_and_majority_disagree_where_the_mode_is_not_central() {
        // eight 7s around a 1: median 7, majority 7, mean pulled down
        let src = raster(3, 3, vec![7.0, 7.0, 7.0, 7.0, 1.0, 7.0, 7.0, 7.0, 7.0]);

        let median = focal_stats(&src, 1, Neighborhood::Square, FocalStat::Median);
        let majority = focal_stats(&src, 1, Neighborhood::Square, FocalStat::Majority);
        let mean = focal_stats(&src, 1, Neighborhood::Square, FocalStat::Mean);

        assert_eq!(median.get(1, 1).unwrap(), 7.0);
        assert_eq!(majority.get(1, 1).unwrap(), 7.0);
        assert!(mean.get(1, 1).unwrap() < 7.0);
    }

    #[test]
    fn a_circle_window_drops_the_diagonal_corners() {
        let src = raster(3, 3, vec![0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 100.0]);
        let square = focal_stats(&src, 1, Neighborhood::Square, FocalStat::Max);
        let circle = focal_stats(&src, 1, Neighborhood::Circle, FocalStat::Max);

        // the 100 sits diagonally from the centre, inside the square window only
        assert_eq!(square.get(1, 1).unwrap(), 100.0);
        assert_eq!(circle.get(1, 1).unwrap(), 0.0);
    }

    #[test]
    fn nodata_is_left_alone_and_kept_out_of_its_neighbours_windows() {
        let src = raster(3, 1, vec![4.0, NODATA, 6.0]);
        let out = focal_stats(&src, 1, Neighborhood::Square, FocalStat::Mean);

        assert!(out.is_nodata(out.get(0, 1).unwrap()));
        // the left cell averages itself alone, the gap contributing nothing
        assert_eq!(out.get(0, 0).unwrap(), 4.0);
    }

    #[test]
    fn a_zero_radius_window_returns_each_cell_unchanged() {
        let src = raster(2, 2, vec![1.0, 2.0, 3.0, 4.0]);
        let out = focal_stats(&src, 0, Neighborhood::Square, FocalStat::Mean);

        assert_eq!(out.data(), src.data());
    }

    #[test]
    fn std_of_a_flat_window_is_zero() {
        let src = raster(3, 3, vec![5.0; 9]);
        let out = focal_stats(&src, 1, Neighborhood::Square, FocalStat::Std);

        assert_eq!(out.get(1, 1).unwrap(), 0.0);
    }

    fn varied_raster(width: usize, height: usize) -> Raster {
        let cells = (0..width * height)
            .map(|cell| match cell * 7919 % 101 {
                0..15 => NODATA,
                15..20 => f64::NAN,
                spread => (spread % 23) as f64 * 0.1 + (cell % width / 9) as f64,
            })
            .collect();
        raster(width, height, cells)
    }

    const EVERY_STAT: [FocalStat; 12] = [
        FocalStat::Min,
        FocalStat::Max,
        FocalStat::Mean,
        FocalStat::Sum,
        FocalStat::Std,
        FocalStat::Median,
        FocalStat::Majority,
        FocalStat::Range,
        FocalStat::Richness,
        FocalStat::Shannon,
        FocalStat::Simpson,
        FocalStat::Pielou,
    ];

    fn stat_of_sorted(cells: &[f64], stat: FocalStat) -> f64 {
        let count = cells.len();
        let sum: f64 = cells.iter().sum();
        let mean = sum / count as f64;
        let times = |value: f64| cells.iter().filter(|cell| **cell == value).count();
        // each of the cells of a class adds its part of the sum of the class
        let share = |cell: &f64| times(*cell) as f64 / count as f64;
        let richness: f64 = cells.iter().map(|cell| 1.0 / times(*cell) as f64).sum();
        let shannon = -cells.iter().map(|cell| share(cell).ln()).sum::<f64>() / count as f64;
        match stat {
            FocalStat::Richness => richness,
            FocalStat::Shannon => shannon,
            FocalStat::Simpson => 1.0 - cells.iter().map(share).sum::<f64>() / count as f64,
            FocalStat::Pielou if richness < 1.5 => 0.0,
            FocalStat::Pielou => shannon / richness.ln(),
            FocalStat::Min => cells[0],
            FocalStat::Max => cells[count - 1],
            FocalStat::Range => cells[count - 1] - cells[0],
            FocalStat::Sum => sum,
            FocalStat::Mean => mean,
            FocalStat::Std => {
                (cells.iter().map(|cell| (cell - mean).powi(2)).sum::<f64>() / count as f64).sqrt()
            }
            FocalStat::Median => (cells[(count - 1) / 2] + cells[count / 2]) / 2.0,
            FocalStat::Majority => cells
                .iter()
                .copied()
                .rev()
                .max_by_key(|value| times(*value))
                .unwrap(),
        }
    }

    #[test]
    fn every_statistic_is_that_of_the_valid_cells_in_the_window() {
        // blocks of the ranked statistics are 128 cells a side
        for (width, height, radii) in [(140, 9, 1..4), (12, 135, 5..7), (5, 4, 6..7)] {
            let src = varied_raster(width, height);
            for radius in radii {
                for shape in [Neighborhood::Square, Neighborhood::Circle] {
                    let windows: Vec<Vec<f64>> = (0..width * height)
                        .map(|cell| {
                            let in_window = |other: &usize| {
                                let rows = (other / width).abs_diff(cell / width);
                                let columns = (other % width).abs_diff(cell % width);
                                match shape {
                                    Neighborhood::Square => rows.max(columns) <= radius,
                                    Neighborhood::Circle => {
                                        rows * rows + columns * columns <= radius * radius
                                    }
                                }
                            };
                            let mut cells: Vec<f64> = (0..width * height)
                                .filter(in_window)
                                .map(|other| src.data()[other])
                                .filter(|value| !src.is_nodata(*value))
                                .collect();
                            cells.sort_by(f64::total_cmp);
                            cells
                        })
                        .collect();
                    for stat in EVERY_STAT {
                        let out = focal_stats(&src, radius, shape, stat);
                        for (cell, window) in windows.iter().enumerate() {
                            let got = out.data()[cell];
                            if src.is_nodata(src.data()[cell]) {
                                assert_eq!(got, NODATA);
                                continue;
                            }
                            let expected = stat_of_sorted(window, stat);
                            assert!(
                                (got - expected).abs() <= 1e-10,
                                "{stat:?} {shape:?} radius {radius} cell {cell}: {got}, expected {expected}"
                            );
                        }
                    }
                }
            }
        }
    }

    #[test]
    fn a_window_does_not_depend_on_where_the_raster_starts() {
        const RADIUS: usize = 3;
        let whole = varied_raster(150, 40);
        let (left, top, width, height) = (14, 5, 131, 20);
        let part = (top..top + height)
            .flat_map(|row| whole.data()[row * 150 + left..][..width].to_vec())
            .collect();
        let part = raster(width, height, part);
        for stat in EVERY_STAT {
            let of_whole = focal_stats(&whole, RADIUS, Neighborhood::Square, stat);
            let of_part = focal_stats(&part, RADIUS, Neighborhood::Square, stat);
            for row in RADIUS..height - RADIUS {
                for col in RADIUS..width - RADIUS {
                    let (got, expected) =
                        (of_part.get(row, col), of_whole.get(row + top, col + left));
                    assert_eq!(
                        got.map(f64::to_bits),
                        expected.map(f64::to_bits),
                        "{stat:?}"
                    );
                }
            }
        }
    }

    #[test]
    fn a_very_large_value_has_no_effect_past_its_windows() {
        let mut cells = vec![0.1; 40];
        cells[3] = 1e17;
        let src = raster(40, 1, cells);
        let mean = focal_stats(&src, 1, Neighborhood::Square, FocalStat::Mean);
        let std = focal_stats(&src, 1, Neighborhood::Square, FocalStat::Std);
        for col in 5..40 {
            assert!((mean.get(0, col).unwrap() - 0.1).abs() < 1e-15);
            assert_eq!(std.get(0, col), Some(0.0));
        }
    }

    #[test]
    fn std_keeps_small_deviations_of_large_heights() {
        let src = raster(4, 1, vec![1e9, 1e9 + 0.5, 1e9, 1e9 + 0.5]);
        let out = focal_stats(&src, 3, Neighborhood::Square, FocalStat::Std);
        assert!(out.data().iter().all(|std| (std - 0.25).abs() < 1e-6));
    }
}
