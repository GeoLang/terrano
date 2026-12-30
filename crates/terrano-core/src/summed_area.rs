use std::ops::Range;

use crate::{Error, Raster};

#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub struct WindowReach {
    pub columns: usize,
    pub rows: usize,
}

#[derive(Debug, Clone, PartialEq, Eq)]
pub struct CellBlock {
    pub columns: Range<usize>,
    pub rows: Range<usize>,
}

// 0.015 mm for heights in metres
pub(crate) const STEPS_PER_UNIT: f64 = 65536.0;
const LARGEST_HEIGHT: f64 = 16_777_216.0;
// cells times squared heights in steps, 2^22 * 2^22 * 2^80, stay under the 2^127 of i128
const MOST_WINDOW_CELLS: usize = 1 << 22;

pub(crate) fn height_in_steps(height: f64) -> i64 {
    (height * STEPS_PER_UNIT).round() as i64
}

pub(crate) trait WindowSums: Copy + Default {
    fn of_cell(height: i64, column: usize, row: usize) -> Self;
    fn plus(self, other: Self) -> Self;
    fn minus(self, other: Self) -> Self;
}

pub(crate) struct SummedAreaTable<Sums> {
    corners: Vec<Sums>,
    corner_columns: usize,
}

impl<Sums: WindowSums> SummedAreaTable<Sums> {
    pub(crate) fn new(dem: &Raster) -> Result<SummedAreaTable<Sums>, Error> {
        // f64 sums differ in their last digits with the cell a raster starts at, and sums of whole numbers do not
        let corner_columns = dem.width() + 1;
        let mut corners = vec![Sums::default(); corner_columns * (dem.height() + 1)];
        for row in 0..dem.height() {
            let mut of_row = Sums::default();
            for column in 0..dem.width() {
                let height = dem.data()[row * dem.width() + column];
                if !dem.is_nodata(height) {
                    if height.abs() > LARGEST_HEIGHT {
                        return Err(Error::InvalidInput(format!(
                            "a height of {height} is past {LARGEST_HEIGHT}, a nodata value may not be marked"
                        )));
                    }
                    of_row = of_row.plus(Sums::of_cell(height_in_steps(height), column, row));
                }
                let above = corners[row * corner_columns + column + 1];
                corners[(row + 1) * corner_columns + column + 1] = above.plus(of_row);
            }
        }
        Ok(SummedAreaTable {
            corners,
            corner_columns,
        })
    }

    pub(crate) fn sums(&self, columns: Range<usize>, rows: Range<usize>) -> Sums {
        let corner = |row: usize, column: usize| self.corners[row * self.corner_columns + column];
        corner(rows.end, columns.end)
            .minus(corner(rows.end, columns.start))
            .minus(corner(rows.start, columns.end))
            .plus(corner(rows.start, columns.start))
    }
}

pub(crate) fn within(cell: usize, reach: usize, side: usize) -> Range<usize> {
    cell.saturating_sub(reach)..side.min(cell + reach + 1)
}

pub(crate) fn check_window(dem: &Raster, window: WindowReach) -> Result<(), Error> {
    let columns = dem.width().min(2 * window.columns + 1);
    let rows = dem.height().min(2 * window.rows + 1);
    if columns * rows > MOST_WINDOW_CELLS {
        return Err(Error::InvalidInput(format!(
            "a window of {columns} x {rows} cells is over {MOST_WINDOW_CELLS} cells"
        )));
    }
    Ok(())
}
