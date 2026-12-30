use std::ops::Range;

use crate::Raster;

#[derive(Debug, Clone, Copy, PartialEq, Eq)]
#[repr(u8)]
pub enum ForestFragment {
    Interior = 1,
    Perforated = 2,
    Edge = 3,
    Transitional = 4,
    Patch = 5,
    Undetermined = 6,
}

pub const NO_FOREST: f64 = 0.0;

struct WindowCounts {
    cells: u64,
    forest: u64,
    // of neighbours at a side, with forest in one or both
    pairs: u64,
    forest_pairs: u64,
}

impl WindowCounts {
    fn fragment(&self) -> ForestFragment {
        if self.forest == self.cells {
            return ForestFragment::Interior;
        }
        if 5 * self.forest < 2 * self.cells {
            return ForestFragment::Patch;
        }
        if 5 * self.forest < 3 * self.cells {
            return ForestFragment::Transitional;
        }
        let share_of_forest = self.forest * self.pairs;
        let share_of_pairs = self.forest_pairs * self.cells;
        // riitters and others 2000 have edge and perforated the other way round in their formula, and this way in their explanation
        match share_of_forest.cmp(&share_of_pairs) {
            std::cmp::Ordering::Greater => ForestFragment::Perforated,
            std::cmp::Ordering::Less => ForestFragment::Edge,
            std::cmp::Ordering::Equal => ForestFragment::Undetermined,
        }
    }
}

struct Counted {
    stride: usize,
    counts: Vec<u32>,
}

impl Counted {
    fn new(width: usize, height: usize, is_counted: impl Fn(usize, usize) -> bool) -> Counted {
        let stride = width + 1;
        let mut counts = vec![0; stride * (height + 1)];
        for row in 0..height {
            let mut of_row = 0;
            for column in 0..width {
                of_row += u32::from(is_counted(row, column));
                counts[(row + 1) * stride + column + 1] =
                    counts[row * stride + column + 1] + of_row;
            }
        }
        Counted { stride, counts }
    }

    fn within(&self, rows: &Range<usize>, columns: &Range<usize>) -> u64 {
        let up_to = |row: usize, column: usize| u64::from(self.counts[row * self.stride + column]);
        up_to(rows.end, columns.end) + up_to(rows.start, columns.start)
            - up_to(rows.start, columns.end)
            - up_to(rows.end, columns.start)
    }
}

pub fn forest_fragmentation(
    classes: &Raster,
    is_forest: impl Fn(f64) -> bool,
    radius: usize,
) -> Raster {
    let (width, height) = (classes.width(), classes.height());
    let forest_at: Vec<Option<bool>> = classes
        .data()
        .iter()
        .map(|&class| (!classes.is_nodata(class)).then(|| is_forest(class)))
        .collect();
    let at = |row: usize, column: usize| forest_at[row * width + column];
    let pair = |one: Option<bool>, other: Option<bool>| Some((one?, other?));
    let across = |row: usize, column: usize| {
        let has_other = column + 1 < width;
        has_other
            .then(|| pair(at(row, column), at(row, column + 1)))
            .flatten()
    };
    let down = |row: usize, column: usize| {
        let has_other = row + 1 < height;
        has_other
            .then(|| pair(at(row, column), at(row + 1, column)))
            .flatten()
    };
    let any = |pair: Option<(bool, bool)>| pair.is_some_and(|(one, other)| one || other);
    let both = |pair: Option<(bool, bool)>| pair == Some((true, true));
    let cells = Counted::new(width, height, |row, column| at(row, column).is_some());
    let forest = Counted::new(width, height, |row, column| at(row, column) == Some(true));
    let across_any = Counted::new(width, height, |row, column| any(across(row, column)));
    let across_both = Counted::new(width, height, |row, column| both(across(row, column)));
    let down_any = Counted::new(width, height, |row, column| any(down(row, column)));
    let down_both = Counted::new(width, height, |row, column| both(down(row, column)));

    let mut fragments = Raster::new(width, height, classes.cell_size, NO_FOREST);
    for row in 0..height {
        let rows = row.saturating_sub(radius)..height.min(row + radius + 1);
        let upper_rows = rows.start..rows.end - 1;
        for column in 0..width {
            if at(row, column) != Some(true) {
                continue;
            }
            let columns = column.saturating_sub(radius)..width.min(column + radius + 1);
            let left_columns = columns.start..columns.end - 1;
            let window = WindowCounts {
                cells: cells.within(&rows, &columns),
                forest: forest.within(&rows, &columns),
                pairs: across_any.within(&rows, &left_columns)
                    + down_any.within(&upper_rows, &columns),
                forest_pairs: across_both.within(&rows, &left_columns)
                    + down_both.within(&upper_rows, &columns),
            };
            fragments.set(row, column, f64::from(window.fragment() as u8));
        }
    }
    fragments
}

#[cfg(test)]
mod tests {
    use super::*;

    fn fragment_of_middle(rows: &[&str]) -> f64 {
        let cells = rows
            .iter()
            .flat_map(|row| row.bytes())
            .map(|cell| match cell {
                b'#' => 10.0,
                b' ' => f64::NAN,
                _ => 30.0,
            });
        let (width, height) = (rows[0].len(), rows.len());
        let classes = Raster::from_vec(width, height, cells.collect(), 1.0, f64::NAN).unwrap();
        let fragments = forest_fragmentation(&classes, |class| class == 10.0, width / 2);
        fragments.get(height / 2, width / 2).unwrap()
    }

    #[test]
    fn a_window_of_nine_cells_has_the_fragment_worked_out_by_hand() {
        for (rows, fragment) in [
            (["###", "###", "###"], ForestFragment::Interior),
            // 8 of 9 cells, and 10 of 12 pairs
            (["###", "###", "##."], ForestFragment::Perforated),
            // 6 of 9 cells, 7 of 10 pairs, since the pairs without forest are left out
            (["###", "###", "..."], ForestFragment::Edge),
            // 5 of 9 cells
            (["###", ".#.", ".#."], ForestFragment::Transitional),
            // 3 of 9 cells
            (["...", "###", "..."], ForestFragment::Patch),
            // 6 of 6 cells, since nodata is no cell
            (["###", "###", "   "], ForestFragment::Interior),
            // 4 of 6 cells and 4 of 6 pairs
            (["##.", "##.", "   "], ForestFragment::Undetermined),
        ] {
            assert_eq!(
                fragment_of_middle(&rows),
                f64::from(fragment as u8),
                "{rows:?}"
            );
        }
        assert_eq!(fragment_of_middle(&["###", "#.#", "###"]), NO_FOREST);
        // the undetermined window above between two columns of forest, whose pairs with it are outside
        let cells = ["###.#", "###.#", "     "].join("");
        let cells = cells.bytes().map(|cell| match cell {
            b'#' => 10.0,
            b' ' => f64::NAN,
            _ => 30.0,
        });
        let wide = Raster::from_vec(5, 3, cells.collect(), 1.0, f64::NAN).unwrap();
        let undetermined = Some(f64::from(ForestFragment::Undetermined as u8));
        let fragments = forest_fragmentation(&wide, |class| class == 10.0, 1);
        assert_eq!(fragments.get(1, 2), undetermined);
    }

    #[test]
    fn a_hole_in_a_forest_perforates_it_and_its_outer_rim_is_an_edge() {
        let hole = [
            "#######", "#######", "#######", "###.###", "#######", "#######", "#######",
        ];
        // the hole is one of the 25 cells around the cell above it
        let classes = Raster::from_vec(
            7,
            7,
            hole.iter()
                .flat_map(|row| row.bytes())
                .map(|cell| if cell == b'#' { 1.0 } else { 0.0 })
                .collect(),
            1.0,
            f64::NAN,
        );
        let around_hole = forest_fragmentation(&classes.unwrap(), |class| class == 1.0, 2);
        let perforated = f64::from(ForestFragment::Perforated as u8);
        assert_eq!(around_hole.get(2, 3), Some(perforated));

        let half = (0..11 * 11).map(|index| if index % 11 < 6 { 1.0 } else { 0.0 });
        let half = Raster::from_vec(11, 11, half.collect(), 1.0, f64::NAN).unwrap();
        let along_rim = forest_fragmentation(&half, |class| class == 1.0, 2);
        let edge = f64::from(ForestFragment::Edge as u8);
        assert_eq!(along_rim.get(5, 4), Some(edge));
        // 3 of 5 columns are forest
        assert_eq!(along_rim.get(5, 5), Some(edge));
        assert_eq!(
            along_rim.get(5, 3),
            Some(f64::from(ForestFragment::Interior as u8))
        );
        assert_eq!(along_rim.get(5, 7), Some(NO_FOREST));
    }
}
