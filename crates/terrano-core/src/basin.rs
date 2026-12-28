use crate::drainage::{is_outlet, neighbours};
use crate::hydrology::downstream_index;
use crate::terrain::{CellSpacing, gradient};
use crate::{GridCell, Raster};

#[derive(Debug, Clone, Copy)]
pub struct StreamSearch {
    // in cells from the raster's upper left corner
    pub row: f64,
    pub column: f64,
    pub most_cells: f64,
    // without the stream cell itself, as flow_accumulation counts them
    pub fewest_upstream_cells: f64,
}

#[derive(Debug, Clone, Copy, PartialEq)]
pub struct NearestStream {
    pub cell: GridCell,
    pub cells_away: f64,
}

pub fn nearest_stream(upstream_cells: &Raster, search: &StreamSearch) -> Option<NearestStream> {
    let around = |place: f64, end: usize| {
        let first = (place - search.most_cells).floor().max(0.0) as usize;
        let end_of_search = (place + search.most_cells).floor().max(0.0) as usize + 1;
        first..end_of_search.min(end)
    };
    let own_cell = GridCell {
        row: search.row.floor() as usize,
        column: search.column.floor() as usize,
    };
    let columns = around(search.column, upstream_cells.width());
    around(search.row, upstream_cells.height())
        .flat_map(|row| columns.clone().map(move |column| GridCell { row, column }))
        .filter(|cell| {
            let count = upstream_cells.data()[cell.row * upstream_cells.width() + cell.column];
            !upstream_cells.is_nodata(count) && count >= search.fewest_upstream_cells
        })
        .map(|cell| NearestStream {
            cell,
            cells_away: (cell.row as f64 + 0.5 - search.row)
                .hypot(cell.column as f64 + 0.5 - search.column),
        })
        .filter(|stream| stream.cell == own_cell || stream.cells_away <= search.most_cells)
        .min_by(|a, b| a.cells_away.total_cmp(&b.cells_away))
}

#[derive(Debug, Clone)]
pub struct Basin {
    // 1 in the basin
    pub cells: Raster,
    pub cell_count: usize,
    pub reaches_edge: bool,
    // from the divide to the outlet
    pub longest_flow_path: Vec<GridCell>,
    // between cell centers
    pub longest_flow_path_length: f64,
}

pub fn basin_above(flow_dir: &Raster, outlet: GridCell) -> Basin {
    let width = flow_dir.width();
    let outlet = outlet.row * width + outlet.column;
    let mut cells = Raster::new(width, flow_dir.height(), flow_dir.cell_size, f64::NAN);
    cells.data_mut()[outlet] = 1.0;
    let mut cell_count = 0;
    let mut reaches_edge = false;
    let (mut farthest, mut longest) = (outlet, 0.0);
    let mut open = vec![(outlet, 0.0)];
    while let Some((cell, length)) = open.pop() {
        cell_count += 1;
        reaches_edge |= is_outlet(flow_dir, cell);
        if length > longest || (length == longest && cell < farthest) {
            (farthest, longest) = (cell, length);
        }
        for (other, distance) in neighbours(flow_dir, cell) {
            if downstream_index(flow_dir, other) == Some(cell) && cells.data()[other].is_nan() {
                cells.data_mut()[other] = 1.0;
                open.push((other, length + distance));
            }
        }
    }
    let downstream = |&cell: &usize| match cell == outlet {
        true => None,
        false => downstream_index(flow_dir, cell),
    };
    Basin {
        cells,
        cell_count,
        reaches_edge,
        longest_flow_path: std::iter::successors(Some(farthest), downstream)
            .map(|cell| GridCell {
                row: cell / width,
                column: cell % width,
            })
            .collect(),
        longest_flow_path_length: longest,
    }
}

pub const HEIGHT_CURVE_POINTS: usize = 11;

#[derive(Debug, Clone, PartialEq)]
pub struct BasinRelief {
    pub mean_height: f64,
    // the heights with 0, 10, 20 to 100 percent of the area above them
    pub height_curve: [f64; HEIGHT_CURVE_POINTS],
    // rise over run, nothing when every cell of the basin has an absent neighbour
    pub mean_slope: Option<f64>,
}

pub fn basin_relief(dem: &Raster, basin: &Basin) -> BasinRelief {
    let in_basin = |&index: &usize| !basin.cells.data()[index].is_nan();
    let mut heights: Vec<f64> = (0..dem.data().len())
        .filter(in_basin)
        .map(|index| dem.data()[index])
        .collect();
    let mean_height = heights.iter().sum::<f64>() / heights.len() as f64;
    heights.sort_unstable_by(|a, b| b.total_cmp(a));
    let last = heights.len() - 1;
    let height_curve = std::array::from_fn(|point| {
        let position = (point * last) as f64 / (HEIGHT_CURVE_POINTS - 1) as f64;
        let above = heights[position.floor() as usize];
        above + (heights[position.ceil() as usize] - above) * position.fract()
    });

    let spacing = CellSpacing {
        x: dem.cell_size,
        y: dem.cell_size,
    };
    let (mut slopes, mut cells_with_slope) = (0.0, 0);
    for row in 1..dem.height().saturating_sub(1) {
        for column in 1..dem.width().saturating_sub(1) {
            if !in_basin(&(row * dem.width() + column)) {
                continue;
            }
            let (east, south) = gradient(dem, spacing, row, column);
            if !east.is_nan() {
                slopes += east.hypot(south);
                cells_with_slope += 1;
            }
        }
    }
    BasinRelief {
        mean_height,
        height_curve,
        mean_slope: (cells_with_slope > 0).then(|| slopes / f64::from(cells_with_slope)),
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::{flow_accumulation, flow_direction};

    const CELL: f64 = 10.0;

    // falls 1 m a row to the south and 20 m a column to a channel in column 3
    fn valley(rows: usize, columns: usize) -> Raster {
        let heights = (0..rows * columns)
            .map(|index| {
                let (row, column) = (index / columns, index % columns);
                100.0 - row as f64 + 20.0 * column.abs_diff(3) as f64
            })
            .collect();
        Raster::from_vec(columns, rows, heights, CELL, -9999.0).unwrap()
    }

    fn cell(row: usize, column: usize) -> GridCell {
        GridCell { row, column }
    }

    #[test]
    fn a_basin_has_the_cells_that_drain_through_its_outlet() {
        let directions = flow_direction(&valley(9, 7));
        let basin = basin_above(&directions, cell(4, 3));
        // the steepest way down is straight to the channel, so a row drains as a whole
        assert_eq!(basin.cell_count, 5 * 7);
        for (index, value) in basin.cells.data().iter().enumerate() {
            assert_eq!(value.is_nan(), index / 7 > 4, "cell {index}");
        }
        assert!(basin.reaches_edge);
        // 3 cells down the side and 4 along the channel
        assert_eq!(basin.longest_flow_path_length, 7.0 * CELL);
        assert_eq!(basin.longest_flow_path.first(), Some(&cell(0, 0)));
        assert_eq!(basin.longest_flow_path.last(), Some(&cell(4, 3)));
        assert_eq!(basin.longest_flow_path.len(), 8);
    }

    #[test]
    fn a_basin_inside_the_raster_does_not_reach_its_edge_and_one_at_a_hole_does() {
        // a cone, its peak at the middle cell
        let heights = (0..81)
            .map(|index: usize| {
                let (row, column) = ((index / 9) as f64 - 4.0, (index % 9) as f64 - 4.0);
                100.0 - row.hypot(column)
            })
            .collect();
        let mut cone = Raster::from_vec(9, 9, heights, CELL, -9999.0).unwrap();
        let inside = basin_above(&flow_direction(&cone), cell(4, 6));
        assert!(!inside.reaches_edge && inside.cell_count > 0);
        cone.set(3, 7, -9999.0);
        assert!(basin_above(&flow_direction(&cone), cell(4, 6)).reaches_edge);
    }

    #[test]
    fn a_point_beside_a_stream_moves_to_its_nearest_cell() {
        let upstream = flow_accumulation(&flow_direction(&valley(9, 7)));
        let search = |row, column, most_cells| {
            let search = StreamSearch {
                row,
                column,
                most_cells,
                fewest_upstream_cells: 13.0,
            };
            nearest_stream(&upstream, &search)
        };
        // the channel has 13 cells above it in row 1, 6 in row 0
        let nearest = search(4.5, 5.0, 2.0).unwrap();
        assert_eq!((nearest.cell, nearest.cells_away), (cell(4, 3), 1.5));
        assert_eq!(search(4.5, 5.0, 1.4), None);
        assert_eq!(search(0.5, 3.5, 1.0).unwrap().cell, cell(1, 3));
        assert_eq!(search(4.9, 3.9, 0.0).unwrap().cell, cell(4, 3));
        assert_eq!(search(4.5, 5.0, 0.0), None);
    }

    #[test]
    fn relief_of_a_plane_has_its_slope_and_an_even_height_curve() {
        let heights = (0..11 * 11).map(|index| 50.0 + 3.0 * (index % 11) as f64);
        let plane = Raster::from_vec(11, 11, heights.collect(), CELL, -9999.0).unwrap();
        let basin = basin_above(&flow_direction(&plane), cell(5, 0));
        assert_eq!(basin.cell_count, 11);
        let relief = basin_relief(&plane, &basin);
        assert_eq!(relief.mean_height, 65.0);
        assert!((relief.mean_slope.unwrap() - 0.3).abs() < 1e-12);
        for (point, height) in relief.height_curve.iter().enumerate() {
            assert!((height - (80.0 - 3.0 * point as f64)).abs() < 1e-9);
        }
    }
}
