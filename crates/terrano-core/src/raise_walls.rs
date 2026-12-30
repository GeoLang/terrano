use crate::Raster;
use crate::carve_lines::{GridPoint, cells_with_loops, offsets_within};

#[derive(Debug, Clone)]
pub struct Wall {
    pub corners: Vec<GridPoint>,
    pub width_cells: f64,
}

#[derive(Debug, Clone, Copy, PartialEq)]
pub enum Crest {
    AboveGround(f64),
    AboveSeaLevel(f64),
}

fn mark_wall(dem: &Raster, wall: &Wall, is_wall: &mut [bool]) {
    let (rows, columns) = (dem.height() as isize, dem.width() as isize);
    let around = offsets_within(wall.width_cells);
    let mut under_line = cells_with_loops(dem, &wall.corners);
    under_line.dedup();
    for cell in under_line {
        let (row, column) = (cell as isize / columns, cell as isize % columns);
        for (rows_away, columns_away) in &around {
            let (row, column) = (row + rows_away, column + columns_away);
            if (0..rows).contains(&row) && (0..columns).contains(&column) {
                is_wall[(row * columns + column) as usize] = true;
            }
        }
    }
}

fn close_corners(dem: &Raster, is_wall: &mut [bool]) {
    let drawn = is_wall.to_vec();
    let (rows, columns) = (dem.height(), dem.width());
    let height = |cell: usize| dem.data()[cell];
    // water runs between two cells of a wall that touch only at a corner
    let corners = (1..rows).flat_map(|row| (1..columns).map(move |column| (row, column)));
    for (row, column) in corners {
        let lower_right = row * columns + column;
        let (lower_left, upper_right) = (lower_right - 1, lower_right - columns);
        let upper_left = upper_right - 1;
        for (wall, beside) in [
            ([upper_left, lower_right], [upper_right, lower_left]),
            ([upper_right, lower_left], [upper_left, lower_right]),
        ] {
            let has_no_height = |cell: usize| dem.is_nodata(height(cell));
            // water does not enter cells without a height, so a wall can end at them
            let is_tight = |cell: &usize| drawn[*cell] || has_no_height(*cell);
            let is_wall_corner = wall.iter().any(|&cell| drawn[cell]) && wall.iter().all(is_tight);
            let is_shut = |cell: usize| is_wall[cell] || has_no_height(cell);
            if !is_wall_corner || beside.into_iter().any(is_shut) {
                continue;
            }
            let [first, second] = beside;
            let is_first_higher = height(first) >= height(second);
            is_wall[if is_first_higher { first } else { second }] = true;
        }
    }
}

pub fn raise_walls(dem: &Raster, walls: &[Wall], crest: Crest) -> Raster {
    let mut is_wall = vec![false; dem.data().len()];
    for wall in walls {
        mark_wall(dem, wall, &mut is_wall);
    }
    close_corners(dem, &mut is_wall);

    let mut raised = dem.clone();
    for (height, is_wall) in raised.data_mut().iter_mut().zip(is_wall) {
        if is_wall && !dem.is_nodata(*height) {
            *height = match crest {
                Crest::AboveGround(metres) => *height + metres,
                Crest::AboveSeaLevel(level) => height.max(level),
            };
        }
    }
    raised
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::{fill_sinks, flood_depth};

    fn flat(columns: usize, rows: usize) -> Raster {
        Raster::from_vec(columns, rows, vec![10.0; columns * rows], 1.0, f64::NAN).unwrap()
    }

    fn wall(corners: &[(f64, f64)], width_cells: f64) -> Wall {
        let corner = |&(column, row): &(f64, f64)| GridPoint { column, row };
        Wall {
            corners: corners.iter().map(corner).collect(),
            width_cells,
        }
    }

    // from the bottom left corner to the top right one of a square, off the corners of the cells
    fn diagonal(side: usize) -> Wall {
        let side = side as f64;
        wall(&[(0.4, side - 0.6), (side - 0.6, 0.4)], 1.0)
    }

    fn picture(dem: &Raster, raised: &Raster) -> Vec<String> {
        let row = |row: usize| {
            let is_higher = |column| raised.get(row, column) > dem.get(row, column);
            let sign = |column| if is_higher(column) { '#' } else { '.' };
            (0..dem.width()).map(sign).collect()
        };
        (0..dem.height()).map(row).collect()
    }

    #[test]
    fn a_height_is_added_to_the_ground_once_where_walls_cross() {
        let mut dem = flat(5, 3);
        dem.set(1, 1, 12.0);
        let walls = [
            wall(&[(0.5, 1.5), (4.5, 1.5)], 1.0),
            wall(&[(2.5, 0.5), (2.5, 2.5)], 1.0),
        ];
        let raised = raise_walls(&dem, &walls, Crest::AboveGround(3.0));
        let expected = [
            [10.0, 10.0, 13.0, 10.0, 10.0],
            [13.0, 15.0, 13.0, 13.0, 13.0],
            [10.0, 10.0, 13.0, 10.0, 10.0],
        ];
        assert_eq!(raised.data(), expected.concat());
    }

    #[test]
    fn a_level_is_the_top_of_the_wall_and_leaves_higher_ground() {
        let heights = [vec![9.0, 11.5, 14.0, 16.0, f64::NAN], vec![5.0; 5]].concat();
        let dem = Raster::from_vec(5, 2, heights, 1.0, f64::NAN).unwrap();
        let line = wall(&[(-9.0, 0.5), (30.0, 0.5)], 1.0);
        let raised = raise_walls(&dem, &[line], Crest::AboveSeaLevel(14.5));
        assert_eq!(raised.data()[..4], [14.5, 14.5, 14.5, 16.0]);
        assert!(raised.data()[4].is_nan());
        assert_eq!(raised.data()[5..], [5.0; 5]);
    }

    #[test]
    fn a_closed_line_is_a_ring_and_a_wide_one_covers_the_cells_beside_it() {
        let dem = flat(7, 7);
        let ring = [(1.5, 1.5), (5.5, 1.5), (5.5, 5.5), (1.5, 5.5), (1.5, 1.5)];
        let thin = raise_walls(&dem, &[wall(&ring, 1.0)], Crest::AboveGround(1.0));
        assert_eq!(
            picture(&dem, &thin),
            [
                ".......", ".#####.", ".#...#.", ".#...#.", ".#...#.", ".#####.", "......."
            ]
        );
        let row = [(0.5, 3.5), (6.5, 3.5)];
        let wide = raise_walls(&dem, &[wall(&row, 3.0)], Crest::AboveGround(1.0));
        assert_eq!(
            picture(&dem, &wide),
            [
                ".......", ".......", "#######", "#######", "#######", ".......", "......."
            ]
        );
    }

    #[test]
    fn water_does_not_pass_a_diagonal_wall() {
        const SIDE: usize = 12;
        let dem = flat(SIDE, SIDE);
        for mirrored in [false, true] {
            let mut line = diagonal(SIDE);
            if mirrored {
                for corner in &mut line.corners {
                    corner.column = SIDE as f64 - corner.column;
                }
            }
            let raised = raise_walls(&dem, &[line], Crest::AboveGround(5.0));
            let first_column = if mirrored { SIDE - 1 } else { 0 };
            let depth = flood_depth(&raised, 12.0, &[(0, first_column)]);
            let is_wet = |row: usize, column: usize| depth.get(row, column) > Some(0.0);
            assert!(is_wet(0, first_column));
            assert!(!is_wet(SIDE - 1, SIDE - 1 - first_column));
        }
    }

    #[test]
    fn a_corner_is_closed_with_the_higher_of_the_two_cells_beside_it() {
        let mut dem = flat(3, 3);
        dem.set(1, 2, 11.0);
        let line = wall(&[(0.4, 2.4), (2.4, 0.4)], 1.0);
        let raised = raise_walls(&dem, &[line], Crest::AboveSeaLevel(15.0));
        assert_eq!(picture(&dem, &raised), ["..#", "###", "#.."]);
        assert_eq!(raised.get(1, 2), Some(15.0));
    }

    #[test]
    fn water_does_not_pass_between_a_wall_and_a_cell_without_a_height() {
        const COLUMNS: usize = 5;
        for mirrored in [false, true] {
            let column = |column: usize| {
                if mirrored {
                    COLUMNS - 1 - column
                } else {
                    column
                }
            };
            // the wall ends at the corner of the first of three cells without a height
            let mut dem = flat(COLUMNS, 4);
            for hole in 2..COLUMNS {
                dem.set(2, column(hole), f64::NAN);
            }
            let ends = [column(0), column(1)].map(|column| (column as f64 + 0.5, 1.5));
            let raised = raise_walls(&dem, &[wall(&ends, 1.0)], Crest::AboveGround(5.0));
            let depth = flood_depth(&raised, 12.0, &[(0, 0)]);
            assert_eq!(depth.get(0, column(4)), Some(2.0));
            assert_ne!(depth.get(3, column(0)), Some(2.0), "{mirrored}");
        }
    }

    #[test]
    fn a_wide_wall_is_round_at_its_end_and_leaves_cells_without_a_height() {
        const NODATA: f64 = -9999.0;
        let mut heights = vec![10.0; 9 * 7];
        heights[2 * 9 + 4] = NODATA;
        let dem = Raster::from_vec(9, 7, heights, 1.0, NODATA).unwrap();
        let line = wall(&[(3.5, 3.5), (5.5, 3.5)], 4.4);
        let raised = raise_walls(&dem, &[line], Crest::AboveGround(1.0));
        assert_eq!(raised.get(2, 4), Some(NODATA));
        assert_eq!(
            picture(&dem, &raised),
            [
                ".........",
                "...###...",
                "..##.##..",
                ".#######.",
                "..#####..",
                "...###...",
                "........."
            ]
        );
    }

    #[test]
    fn a_line_past_the_edge_raises_nothing_along_it() {
        let dem = flat(4, 4);
        let raised = |corners: &[(f64, f64)], width_cells: f64| {
            let walls = [wall(corners, width_cells)];
            picture(&dem, &raise_walls(&dem, &walls, Crest::AboveGround(1.0)))
        };
        assert_eq!(raised(&[(-0.6, -2.5), (-0.4, 5.5)], 3.0), ["...."; 4]);
        // it enters in the second row, and is over the first one only outside
        let entering = raised(&[(-2.5, 0.5), (1.5, 2.5)], 1.0);
        assert_eq!(entering, ["....", "#...", "##..", "...."]);
    }

    #[test]
    fn a_gap_of_one_cell_lets_the_water_through() {
        let dem = flat(7, 5);
        let walls = |second_start: f64| {
            [
                wall(&[(3.5, 0.5), (3.5, 1.5)], 1.0),
                wall(&[(3.5, second_start), (3.5, 4.5)], 1.0),
            ]
        };
        let depth_behind = |second_start: f64| {
            let raised = raise_walls(&dem, &walls(second_start), Crest::AboveGround(5.0));
            flood_depth(&raised, 12.0, &[(2, 0)]).get(2, 6)
        };
        assert_eq!(depth_behind(3.5), Some(2.0));
        assert_ne!(depth_behind(2.5), Some(2.0));
    }

    #[test]
    fn a_wall_holds_water_up_to_its_top() {
        // a valley that falls to the east with a wall across it, from slope to slope
        let heights = (0..5 * 9).map(|cell: usize| {
            let (row, column) = (cell / 9, cell % 9);
            20.0 - column as f64 + 10.0 * row.abs_diff(2) as f64
        });
        let dem = Raster::from_vec(9, 5, heights.collect(), 1.0, f64::NAN).unwrap();
        let line = wall(&[(5.5, 0.5), (5.5, 4.5)], 1.0);
        let raised = raise_walls(&dem, &[line], Crest::AboveSeaLevel(18.25));
        let filled = fill_sinks(&raised);
        for (column, level) in [(2, 18.25), (3, 18.25), (4, 18.25), (6, 14.0)] {
            let found = filled.get(2, column).unwrap();
            assert!((found - level).abs() < 1e-6, "{column}: {found}");
        }
    }
}
