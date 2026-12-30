use std::collections::{HashMap, VecDeque};

use crate::Raster;

#[derive(Debug, Clone, Copy, PartialEq)]
pub struct GridPoint {
    // in cells from the upper left corner of the raster, so the middle of the first cell is at 0.5, 0.5
    pub column: f64,
    pub row: f64,
}

#[derive(Debug, Clone)]
pub struct LineToCarve {
    pub corners: Vec<GridPoint>,
    pub width_cells: f64,
}

struct CellsUnderLine {
    cells: Vec<usize>,
    place_of_cell: HashMap<usize, usize>,
}

impl CellsUnderLine {
    fn add(&mut self, cell: usize) {
        if let Some(&place) = self.place_of_cell.get(&cell) {
            for in_a_loop in self.cells.drain(place + 1..) {
                self.place_of_cell.remove(&in_a_loop);
            }
            return;
        }
        self.place_of_cell.insert(cell, self.cells.len());
        self.cells.push(cell);
    }
}

pub(crate) fn cells_under_line(dem: &Raster, corners: &[GridPoint]) -> Vec<usize> {
    let mut line = CellsUnderLine {
        cells: Vec::new(),
        place_of_cell: HashMap::new(),
    };
    for cell in cells_with_loops(dem, corners) {
        line.add(cell);
    }
    line.cells
}

pub(crate) fn cells_with_loops(dem: &Raster, corners: &[GridPoint]) -> Vec<usize> {
    // an even number puts a step of a diagonal line on the corner between four cells
    const STEPS_PER_CELL: f64 = 3.0;
    let mut cells = Vec::new();
    let is_past =
        |from: f64, to: f64, cells: usize| from.max(to) < 0.0 || from.min(to) > cells as f64;
    for ends in corners.windows(2) {
        let (from, to) = (ends[0], ends[1]);
        if is_past(from.column, to.column, dem.width()) || is_past(from.row, to.row, dem.height()) {
            continue;
        }
        let (columns, rows) = (to.column - from.column, to.row - from.row);
        let steps = (columns.abs().max(rows.abs()) * STEPS_PER_CELL)
            .round()
            .max(1.0);
        for step in 0..=steps as usize {
            let along = step as f64 / steps;
            let (column, row) = (from.column + along * columns, from.row + along * rows);
            if column < 0.0 || row < 0.0 {
                continue;
            }
            let (column, row) = (column as usize, row as usize);
            let has_height = |height: f64| !dem.is_nodata(height);
            if dem.get(row, column).is_some_and(has_height) {
                cells.push(row * dem.width() + column);
            }
        }
    }
    cells
}

pub(crate) fn offsets_within(width_cells: f64) -> Vec<(isize, isize)> {
    let radius = width_cells / 2.0;
    let reach = radius.floor() as isize;
    (-reach..=reach)
        .flat_map(|row| (-reach..=reach).map(move |column| (row, column)))
        .filter(|&(row, column)| ((row * row + column * column) as f64) <= radius * radius)
        .collect()
}

fn without_rises(heights: &[f64]) -> Vec<f64> {
    let mut falling = heights.to_vec();
    let mut place = 0;
    while place + 1 < heights.len() {
        let level = falling[place];
        let higher = heights[place + 1..]
            .iter()
            .take_while(|&&height| height > level)
            .count();
        // an even fall to the next cell that is no higher than the one before the rise
        let next = place + 1 + higher;
        let lowest = heights.get(next).copied().unwrap_or(level);
        let fall = (level - lowest) / (higher + 1) as f64;
        for step in 1..=higher {
            falling[place + step] = level - fall * step as f64;
        }
        place = next;
    }
    falling
}

fn lowest_so_far(heights: &[f64]) -> Vec<f64> {
    heights
        .iter()
        .scan(f64::INFINITY, |lowest, &height| {
            *lowest = lowest.min(height);
            Some(*lowest)
        })
        .collect()
}

struct CarvedPath {
    // from the higher to the lower end
    cells: Vec<usize>,
    upper_height: f64,
    lower_height: f64,
    width_cells: f64,
}

impl CarvedPath {
    fn new(dem: &Raster, line: &LineToCarve) -> Option<CarvedPath> {
        let mut cells = cells_under_line(dem, &line.corners);
        let height = |cell: Option<&usize>| cell.map(|&cell| dem.data()[cell]);
        let (first, last) = (height(cells.first())?, height(cells.last())?);
        if first < last {
            cells.reverse();
        }
        Some(CarvedPath {
            cells,
            upper_height: first.max(last),
            lower_height: first.min(last),
            width_cells: line.width_cells,
        })
    }

    fn heights(&self, dem: &Raster, beds: &[f64]) -> Vec<f64> {
        let height = |&cell: &usize| dem.data()[cell].min(beds[cell]);
        self.cells.iter().map(height).collect()
    }

    fn lower_beds(&self, dem: &Raster, beds: &mut [f64], falling: &[f64]) -> Vec<usize> {
        let (columns, rows) = (dem.width() as isize, dem.height() as isize);
        let around = offsets_within(self.width_cells);
        // cells beside the line get the bed of the nearest cell under it
        let mut nearest: HashMap<usize, (isize, f64)> = HashMap::new();
        for (&cell, &bed) in self.cells.iter().zip(falling) {
            let (row, column) = (cell as isize / columns, cell as isize % columns);
            for &(rows_away, columns_away) in &around {
                let (row, column) = (row + rows_away, column + columns_away);
                if !(0..rows).contains(&row) || !(0..columns).contains(&column) {
                    continue;
                }
                let square_distance = rows_away * rows_away + columns_away * columns_away;
                let found = nearest
                    .entry((row * columns + column) as usize)
                    .or_insert((square_distance, bed));
                if square_distance < found.0 {
                    *found = (square_distance, bed);
                }
            }
        }
        let mut lowered = Vec::new();
        for (cell, (_, bed)) in nearest {
            if bed < beds[cell] {
                beds[cell] = bed;
                lowered.push(cell);
            }
        }
        // HashMap gives its entries in another order on every run
        lowered.sort_unstable();
        lowered
    }
}

pub fn carve_lines(dem: &Raster, lines: &[LineToCarve], extra_depth: f64) -> Raster {
    let mut paths: Vec<CarvedPath> = lines
        .iter()
        .filter_map(|line| CarvedPath::new(dem, line))
        .collect();
    // tributaries before the river they end in, which then starts at their bed
    paths.sort_by(|a, b| {
        b.upper_height
            .total_cmp(&a.upper_height)
            .then(b.lower_height.total_cmp(&a.lower_height))
    });

    let mut beds = vec![f64::INFINITY; dem.data().len()];
    for path in &paths {
        let falling = without_rises(&path.heights(dem, &beds));
        path.lower_beds(dem, &mut beds, &falling);
    }
    // lines that cross or touch can leave a hollow in the bed of an earlier one
    let mut paths_of_cell: HashMap<usize, Vec<usize>> = HashMap::new();
    for (path, of) in paths.iter().enumerate() {
        for &cell in &of.cells {
            paths_of_cell.entry(cell).or_default().push(path);
        }
    }
    let mut to_check: VecDeque<usize> = (0..paths.len()).collect();
    let mut is_waiting = vec![true; paths.len()];
    while let Some(path) = to_check.pop_front() {
        is_waiting[path] = false;
        let heights = paths[path].heights(dem, &beds);
        let falling = lowest_so_far(&heights);
        if falling == heights {
            continue;
        }
        for cell in paths[path].lower_beds(dem, &mut beds, &falling) {
            for &touching in paths_of_cell.get(&cell).into_iter().flatten() {
                if touching != path && !is_waiting[touching] {
                    is_waiting[touching] = true;
                    to_check.push_back(touching);
                }
            }
        }
    }

    let mut carved = dem.clone();
    for (height, bed) in carved.data_mut().iter_mut().zip(beds) {
        if !dem.is_nodata(*height) {
            *height = height.min(bed - extra_depth);
        }
    }
    carved
}

#[cfg(test)]
mod tests {
    use super::*;

    const HIGH: f64 = 50.0;

    fn assert_heights(found: &[f64], expected: &[f64]) {
        assert_eq!(found.len(), expected.len());
        for (cell, (found, expected)) in found.iter().zip(expected).enumerate() {
            let is_equal = (found - expected).abs() < 1e-9 || found.is_nan() && expected.is_nan();
            assert!(is_equal, "cell {cell}: {found} {expected}");
        }
    }

    // a valley of one row with high ground on both sides
    fn valley(floor: &[f64]) -> Raster {
        let side = vec![HIGH; floor.len()];
        let heights = [&side, floor, &side].concat();
        Raster::from_vec(floor.len(), 3, heights, 1.0, f64::NAN).unwrap()
    }

    fn middle_row(raster: &Raster) -> &[f64] {
        &raster.data()[raster.width()..2 * raster.width()]
    }

    fn line(corners: &[(f64, f64)], width_cells: f64) -> LineToCarve {
        let corner = |&(column, row): &(f64, f64)| GridPoint { column, row };
        LineToCarve {
            corners: corners.iter().map(corner).collect(),
            width_cells,
        }
    }

    #[test]
    fn a_dam_is_cut_to_an_even_fall_whichever_way_the_line_is_drawn() {
        let dem = valley(&[10.0, 9.0, 14.0, 15.0, 7.5, 6.0]);
        for (from, to) in [(0.3, 5.6), (5.6, 0.3)] {
            let carved = carve_lines(&dem, &[line(&[(from, 1.4), (to, 1.6)], 1.0)], 0.0);
            assert_heights(middle_row(&carved), &[10.0, 9.0, 8.5, 8.0, 7.5, 6.0]);
            assert_heights(&carved.data()[..6], &[HIGH; 6]);
            assert_heights(&carved.data()[12..], &[HIGH; 6]);
        }
    }

    #[test]
    fn a_line_that_ends_above_its_lowest_ground_stays_level() {
        let dem = valley(&[10.0, 8.0, 12.0, 8.0, 11.0, 9.0]);
        let carved = carve_lines(&dem, &[line(&[(0.5, 1.5), (5.5, 1.5)], 1.0)], 0.0);
        assert_heights(middle_row(&carved), &[10.0, 8.0, 8.0, 8.0, 8.0, 8.0]);
    }

    #[test]
    fn level_ground_stays_level_before_and_after_a_dam() {
        let dem = valley(&[10.0, 9.0, 9.0, 12.0, 9.0, 5.0]);
        let carved = carve_lines(&dem, &[line(&[(0.5, 1.5), (5.5, 1.5)], 1.0)], 0.0);
        assert_heights(middle_row(&carved), &[10.0, 9.0, 9.0, 9.0, 9.0, 5.0]);
    }

    #[test]
    fn a_dam_falls_evenly_from_the_bed_of_the_line_above_it() {
        // the lower line is listed first, and the upper one lowers the cell where they meet to 4
        let dem = valley(&[10.0, 4.0, 8.0, 12.0, 2.0]);
        let lines = [
            line(&[(2.5, 1.5), (4.5, 1.5)], 1.0),
            line(&[(0.5, 1.5), (2.5, 1.5)], 1.0),
        ];
        let carved = carve_lines(&dem, &lines, 0.0);
        assert_heights(middle_row(&carved), &[10.0, 4.0, 4.0, 3.0, 2.0]);
    }

    #[test]
    fn a_short_line_over_three_cells_cuts_the_middle_one() {
        let dem = valley(&[10.0, 14.0, 9.0]);
        let carved = carve_lines(&dem, &[line(&[(0.9, 1.5), (2.3, 1.5)], 1.0)], 0.0);
        assert_heights(middle_row(&carved), &[10.0, 9.5, 9.0]);
    }

    #[test]
    fn the_extra_depth_is_taken_once_where_lines_meet() {
        let dem = valley(&[10.0, 9.0, 8.0, 7.0, 6.0]);
        let lines = [
            line(&[(2.5, 1.5), (4.5, 1.5)], 1.0),
            line(&[(0.5, 1.5), (2.5, 1.5)], 1.0),
        ];
        let carved = carve_lines(&dem, &lines, 0.5);
        assert_heights(middle_row(&carved), &[9.5, 8.5, 7.5, 6.5, 5.5]);
    }

    #[test]
    fn a_wide_line_cuts_the_cells_beside_it_and_leaves_lower_ground() {
        let mut dem = Raster::from_vec(4, 5, vec![HIGH; 20], 1.0, f64::NAN).unwrap();
        for (column, height) in [10.0, 9.0, 8.0, 7.0].into_iter().enumerate() {
            dem.set(2, column, height);
        }
        dem.set(3, 2, 3.0);
        let carved = carve_lines(&dem, &[line(&[(0.5, 2.5), (3.5, 2.5)], 2.4)], 0.0);
        let row = |row: usize| &carved.data()[row * 4..(row + 1) * 4];
        assert_heights(row(0), &[HIGH; 4]);
        assert_heights(row(1), &[10.0, 9.0, 8.0, 7.0]);
        assert_heights(row(3), &[10.0, 9.0, 3.0, 7.0]);
        assert_heights(row(4), &[HIGH; 4]);
    }

    #[test]
    fn a_river_does_not_rise_after_a_deeper_tributary() {
        // the river runs along the middle row, the tributary comes down column 3 with a hollow of 2
        let mut dem = Raster::from_vec(6, 4, vec![HIGH; 24], 1.0, f64::NAN).unwrap();
        for (column, height) in [20.0, 18.0, 16.0, 14.0, 12.0, 10.0].into_iter().enumerate() {
            dem.set(3, column, height);
        }
        for (row, height) in [19.0, 2.0, 30.0].into_iter().enumerate() {
            dem.set(row, 3, height);
        }
        let river = line(&[(0.5, 3.5), (5.5, 3.5)], 1.0);
        let tributary = line(&[(3.5, 0.5), (3.5, 3.5)], 1.0);
        let carved = carve_lines(&dem, &[river, tributary], 0.0);
        assert_heights(&carved.data()[18..], &[20.0, 18.0, 16.0, 2.0, 2.0, 2.0]);
        assert_eq!(carved.get(2, 3), Some(2.0));
    }

    #[test]
    fn a_long_chain_of_lines_drops_to_the_hollow_at_its_start() {
        // each line starts where the one before it ends, and they are listed from the last to the first
        const LINES: usize = 300;
        let mut floor = vec![10.0; 2 * LINES + 1];
        floor[0] = 11.0;
        floor[1] = 5.0;
        let ends = |line: usize| [2 * line, 2 * line + 2].map(|cell| (cell as f64 + 0.5, 1.5));
        let lines: Vec<LineToCarve> = (0..LINES).rev().map(|of| line(&ends(of), 1.0)).collect();
        let carved = carve_lines(&valley(&floor), &lines, 0.0);
        let mut expected = vec![5.0; floor.len()];
        expected[0] = 11.0;
        assert_heights(middle_row(&carved), &expected);
    }

    #[test]
    fn wide_lines_that_cross_give_the_same_raster_every_time() {
        #[rustfmt::skip]
        let heights = [
            19, 18, 15, 12, 11, 13, 10, 13, 10,
            12, 18, 13, 15, 12, 12, 10, 13, 14,
            18, 14, 11, 17, 14, 17, 16, 12, 14,
            18, 15, 13, 12, 15, 15, 12, 12, 8,
            14, 14, 15, 15, 17, 9, 14, 10, 15,
            15, 10, 12, 15, 11, 11, 14, 13, 13,
            15, 15, 12, 16, 14, 12, 11, 8, 7,
            15, 16, 10, 16, 14, 9, 14, 13, 13,
            17, 10, 10, 8, 14, 14, 12, 8, 8,
        ];
        let heights = heights.map(f64::from).to_vec();
        let dem = Raster::from_vec(9, 9, heights, 1.0, f64::NAN).unwrap();
        let lines = [
            line(&[(1.5, 0.5), (8.5, 2.5)], 2.6),
            line(&[(7.5, 0.5), (2.5, 4.5)], 2.9),
            line(&[(5.5, 1.5), (5.5, 7.5)], 2.6),
            line(&[(6.5, 1.5), (6.5, 5.5)], 2.1),
        ];
        let first = carve_lines(&dem, &lines, 0.0);
        for _ in 0..200 {
            assert_eq!(carve_lines(&dem, &lines, 0.0).data(), first.data());
        }
    }

    #[test]
    fn a_wide_line_has_a_round_end_and_the_bed_of_its_nearest_cell() {
        let mut dem = Raster::from_vec(9, 7, vec![HIGH; 63], 1.0, f64::NAN).unwrap();
        for column in 0..9 {
            dem.set(3, column, 20.0 - column as f64);
        }
        let carved = carve_lines(&dem, &[line(&[(3.5, 3.5), (6.5, 3.5)], 4.4)], 0.0);
        // two cells beside the line it is level with the line, and the corners of the square stay
        for (row, column, height) in [
            (1, 3, 17.0),
            (1, 5, 15.0),
            (2, 5, 15.0),
            (3, 1, 17.0),
            (3, 7, 13.0),
            (1, 1, HIGH),
            (1, 2, HIGH),
            (0, 5, HIGH),
        ] {
            assert_eq!(carved.get(row, column), Some(height), "{row} {column}");
        }
    }

    #[test]
    fn a_line_past_the_edge_leaves_the_edge_cells() {
        let dem = valley(&[10.0, 12.0, 9.0, 8.0]);
        let past = [
            line(&[(-3.0, 1.5), (-1.0, 0.5)], 1.0),
            line(&[(-0.6, -2.5), (-0.4, 5.5)], 1.0),
        ];
        assert_heights(carve_lines(&dem, &past, 1.0).data(), dem.data());
        // it enters in the second row, and is over the first one only outside
        let entering = line(&[(-2.5, 0.5), (1.5, 2.5)], 1.0);
        let carved = carve_lines(&dem, &[entering], 1.0);
        assert_eq!(carved.get(0, 0), Some(HIGH));
        assert_eq!(carved.get(1, 0), Some(9.0));
    }

    #[test]
    fn a_line_reaches_over_the_edge_and_over_cells_without_a_height() {
        let dem = valley(&[10.0, 9.0, f64::NAN, 15.0, 7.0]);
        let carved = carve_lines(&dem, &[line(&[(-20.0, 1.5), (30.0, 1.5)], 1.0)], 1.0);
        assert_heights(middle_row(&carved), &[9.0, 8.0, f64::NAN, 7.0, 6.0]);
    }

    #[test]
    fn a_spur_in_a_line_is_left_as_it_is() {
        let dem = Raster::from_vec(
            4,
            3,
            [[HIGH; 4], [10.0, 20.0, 9.0, 8.0], [HIGH; 4]].concat(),
            1.0,
            f64::NAN,
        )
        .unwrap();
        let there_and_back = [(0.5, 1.5), (1.5, 1.5), (1.5, 0.5), (1.5, 1.5), (3.5, 1.5)];
        let carved = carve_lines(&dem, &[line(&there_and_back, 1.0)], 0.0);
        assert_heights(middle_row(&carved), &[10.0, 9.5, 9.0, 8.0]);
        assert_eq!(carved.get(0, 1), Some(HIGH));
    }
}
