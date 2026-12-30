use std::collections::HashMap;

use crate::hydrology::downstream_index;
use crate::{GridCell, Raster};

#[derive(Debug, Clone, PartialEq)]
pub struct StreamPiece {
    // from a spring or a junction down to the next junction, which is the first cell of the next piece
    pub cells: Vec<GridCell>,
    pub ends_at_junction: bool,
    pub downstream: Option<usize>,
    // of the last cell before the junction, without the cell itself, as flow_accumulation counts them
    pub upstream_cells: f64,
    pub strahler: u32,
    pub shreve: u32,
    pub horton: u32,
}

impl StreamPiece {
    pub fn own_cells(&self) -> &[GridCell] {
        match self.ends_at_junction {
            true => &self.cells[..self.cells.len() - 1],
            false => &self.cells,
        }
    }
}

fn cell_at(raster: &Raster, index: usize) -> GridCell {
    GridCell {
        row: index / raster.width(),
        column: index % raster.width(),
    }
}

fn index_of(raster: &Raster, cell: &GridCell) -> usize {
    cell.row * raster.width() + cell.column
}

#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub struct StreamSize {
    pub pieces: usize,
    // a junction is a point of every piece that has an end there
    pub points: usize,
}

pub struct StreamNetwork<'a> {
    flow_dir: &'a Raster,
    upstream_cells: &'a Raster,
    fewest_upstream_cells: f64,
    inflows: Vec<u8>,
}

impl<'a> StreamNetwork<'a> {
    pub fn new(
        flow_dir: &'a Raster,
        upstream_cells: &'a Raster,
        fewest_upstream_cells: f64,
    ) -> StreamNetwork<'a> {
        let mut network = StreamNetwork {
            flow_dir,
            upstream_cells,
            fewest_upstream_cells,
            inflows: Vec::new(),
        };
        let mut inflows = vec![0u8; upstream_cells.data().len()];
        for receiver in network
            .cells()
            .filter_map(|index| downstream_index(flow_dir, index))
        {
            inflows[receiver] += 1;
        }
        network.inflows = inflows;
        network
    }

    fn cells(&self) -> impl Iterator<Item = usize> {
        let counts = self.upstream_cells.data();
        (0..counts.len()).filter(|&index| {
            !self.upstream_cells.is_nodata(counts[index])
                && counts[index] >= self.fewest_upstream_cells
        })
    }

    pub fn size(&self) -> StreamSize {
        let with_a_step = |index: &usize| downstream_index(self.flow_dir, *index).is_some();
        let (mut steps, mut pieces) = (0, 0);
        for index in self.cells().filter(with_a_step) {
            steps += 1;
            pieces += usize::from(self.inflows[index] != 1);
        }
        StreamSize {
            pieces,
            points: steps + pieces,
        }
    }

    pub fn pieces(&self) -> Vec<StreamPiece> {
        let counts = self.upstream_cells.data();
        let mut pieces = Vec::new();
        let mut piece_from = HashMap::new();
        for start in self.cells().filter(|&index| self.inflows[index] != 1) {
            let mut cells = vec![cell_at(self.flow_dir, start)];
            let mut last = start;
            let mut ends_at_junction = false;
            let mut end_count = counts[start];
            while let Some(next) = downstream_index(self.flow_dir, last)
                && !ends_at_junction
            {
                cells.push(cell_at(self.flow_dir, next));
                ends_at_junction = self.inflows[next] > 1;
                if !ends_at_junction {
                    end_count = counts[next];
                }
                last = next;
            }
            if cells.len() > 1 {
                piece_from.insert(start, pieces.len());
                pieces.push(StreamPiece {
                    cells,
                    ends_at_junction,
                    downstream: None,
                    upstream_cells: end_count,
                    strahler: 1,
                    shreve: 1,
                    horton: 1,
                });
            }
        }
        for piece in &mut pieces {
            let end = piece.cells.last().expect("a piece has cells");
            piece.downstream = piece_from.get(&index_of(self.flow_dir, end)).copied();
        }
        set_orders(&mut pieces);
        pieces
    }
}

fn set_orders(pieces: &mut [StreamPiece]) {
    let mut tributaries = vec![Vec::new(); pieces.len()];
    for (index, piece) in pieces.iter().enumerate() {
        if let Some(downstream) = piece.downstream {
            tributaries[downstream].push(index);
        }
    }
    let mut from_the_springs: Vec<usize> = (0..pieces.len()).collect();
    from_the_springs.sort_unstable_by(|&a, &b| {
        pieces[a]
            .upstream_cells
            .total_cmp(&pieces[b].upstream_cells)
    });

    for &index in &from_the_springs {
        let orders = || tributaries[index].iter().map(|&other| &pieces[other]);
        let Some(highest) = orders().map(|other| other.strahler).max() else {
            continue;
        };
        let with_highest = orders().filter(|other| other.strahler == highest).count();
        let shreve = orders().map(|other| other.shreve).sum();
        pieces[index].strahler = highest + u32::from(with_highest > 1);
        pieces[index].shreve = shreve;
    }

    for &index in from_the_springs.iter().rev() {
        if pieces[index].downstream.is_none() {
            pieces[index].horton = pieces[index].strahler;
        }
        // r.stream.order -a has the same main stream, the highest order and among equals the largest accumulation
        let main_stream = tributaries[index].iter().copied().max_by(|&a, &b| {
            let (a, b) = (&pieces[a], &pieces[b]);
            a.strahler
                .cmp(&b.strahler)
                .then(a.upstream_cells.total_cmp(&b.upstream_cells))
        });
        for &other in &tributaries[index] {
            pieces[other].horton = match Some(other) == main_stream {
                true => pieces[index].horton,
                false => pieces[other].strahler,
            };
        }
    }
}

pub fn stream_basins(flow_dir: &Raster, pieces: &[StreamPiece]) -> Raster {
    const UNKNOWN: u32 = 0;
    const PAST_EVERY_PIECE: u32 = u32::MAX;
    let mut basins = vec![UNKNOWN; flow_dir.data().len()];
    for (basin, piece) in (1..).zip(pieces) {
        for cell in piece.own_cells() {
            basins[index_of(flow_dir, cell)] = basin;
        }
    }
    let mut path = Vec::new();
    for start in 0..basins.len() {
        let mut cell = Some(start);
        while let Some(index) = cell.filter(|&index| basins[index] == UNKNOWN) {
            path.push(index);
            cell = downstream_index(flow_dir, index);
        }
        let basin = cell.map_or(PAST_EVERY_PIECE, |index| basins[index]);
        for index in path.drain(..) {
            basins[index] = basin;
        }
    }
    let labels = basins.into_iter().map(|basin| match basin {
        PAST_EVERY_PIECE => f64::NAN,
        basin => f64::from(basin),
    });
    Raster::from_vec(
        flow_dir.width(),
        flow_dir.height(),
        labels.collect(),
        flow_dir.cell_size,
        f64::NAN,
    )
    .expect("a label for each cell")
}

pub fn flow_path(flow_dir: &Raster, start: GridCell) -> Vec<GridCell> {
    let start = index_of(flow_dir, &start);
    std::iter::successors(Some(start), |&index| downstream_index(flow_dir, index))
        .map(|index| cell_at(flow_dir, index))
        .collect()
}

pub fn path_length(cells: &[GridCell], cell_size: f64) -> f64 {
    let is_diagonal =
        |step: &&[GridCell]| step[0].row != step[1].row && step[0].column != step[1].column;
    let steps = cells.windows(2);
    let diagonal_steps = steps.clone().filter(is_diagonal).count();
    let straight_steps = steps.len() - diagonal_steps;
    cell_size * (straight_steps as f64 + diagonal_steps as f64 * std::f64::consts::SQRT_2)
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::flow_accumulation;

    const NODATA: f64 = -1.0;
    const WIDTH: usize = 6;

    // two short streams meet at row 2, and a longer one that starts at row 0, column 4 joins at row 6
    #[rustfmt::skip]
    const DIRECTIONS: [i32; 8 * WIDTH] = [
         4, -1,  4, 16,  1,  4,
         2, -1,  8, -1, -1,  4,
        -1,  4, -1, -1, -1,  4,
        -1,  4, -1, -1, -1,  4,
        -1,  4, -1, -1, -1,  4,
        -1,  2, -1, -1, -1,  4,
        -1, -1,  4, 16, 16, 16,
        -1, -1,  4, -1, -1, -1,
    ];

    fn directions(rows: usize) -> Raster {
        let codes = DIRECTIONS[..rows * WIDTH].iter().copied().map(f64::from);
        Raster::from_vec(WIDTH, rows, codes.collect(), 10.0, NODATA).unwrap()
    }

    fn pieces(flow_dir: &Raster, fewest_upstream_cells: f64) -> Vec<StreamPiece> {
        let upstream_cells = flow_accumulation(flow_dir);
        let network = StreamNetwork::new(flow_dir, &upstream_cells, fewest_upstream_cells);
        let pieces = network.pieces();
        let size = StreamSize {
            pieces: pieces.len(),
            points: pieces.iter().map(|piece| piece.cells.len()).sum(),
        };
        assert_eq!(network.size(), size);
        pieces
    }

    fn cell(row: usize, column: usize) -> GridCell {
        GridCell { row, column }
    }

    #[test]
    fn pieces_join_at_junctions_and_have_the_orders_of_their_tributaries() {
        let pieces = pieces(&directions(8), 0.0);
        let numbers = |of: fn(&StreamPiece) -> u32| pieces.iter().map(of).collect::<Vec<_>>();
        // from the left: the two short streams, the long one, the piece between the junctions and the last one
        assert_eq!(numbers(|piece| piece.strahler), [1, 1, 1, 2, 2]);
        assert_eq!(numbers(|piece| piece.shreve), [1, 1, 1, 2, 3]);
        // the second stream is longer than the first, and the long one has the largest area but a lower order
        assert_eq!(numbers(|piece| piece.horton), [1, 2, 1, 2, 2]);
        let downstream: Vec<_> = pieces.iter().map(|piece| piece.downstream).collect();
        assert_eq!(downstream, [Some(3), Some(3), Some(4), Some(4), None]);
        let upstream: Vec<_> = pieces.iter().map(|piece| piece.upstream_cells).collect();
        assert_eq!(upstream, [1.0, 2.0, 9.0, 8.0, 20.0]);
        for piece in &pieces {
            if let Some(downstream) = piece.downstream {
                assert_eq!(piece.cells.last(), pieces[downstream].cells.first());
            }
        }
        let first = [cell(0, 0), cell(1, 0), cell(2, 1)];
        assert_eq!(pieces[0].cells, first);
        assert_eq!(pieces[4].cells, [cell(6, 2), cell(7, 2)]);
        let one_of_each = 10.0 + 200f64.sqrt();
        assert!((path_length(&first, 10.0) - one_of_each).abs() < 1e-12);
    }

    #[test]
    fn three_equal_streams_make_one_order_more_and_the_largest_leads_to_the_mouth() {
        // three springs meet in row 2, column 2, two in row 2, column 6, and both streams in row 4, column 3
        #[rustfmt::skip]
        let codes = [
             2, -1, -1, -1,  2, -1, -1,
            -1,  2,  4,  8, -1,  2,  4,
            -1, -1,  4, -1, -1, -1,  8,
            -1, -1,  4, -1, -1,  8, -1,
            -1, -1,  1,  4, 16, -1, -1,
            -1, -1, -1,  4, -1, -1, -1,
        ];
        let codes = codes.map(f64::from).to_vec();
        let pieces = pieces(&Raster::from_vec(7, 6, codes, 10.0, NODATA).unwrap(), 0.0);
        let numbers = |of: fn(&StreamPiece) -> u32| pieces.iter().map(of).collect::<Vec<_>>();
        assert_eq!(numbers(|piece| piece.strahler), [1, 1, 1, 1, 1, 2, 2, 3]);
        assert_eq!(numbers(|piece| piece.shreve), [1, 1, 1, 1, 1, 3, 2, 5]);
        // the first spring of each group has two cells, the others one
        assert_eq!(numbers(|piece| piece.horton), [3, 2, 1, 1, 1, 3, 2, 3]);
    }

    #[test]
    fn a_junction_in_the_last_cell_is_no_piece() {
        let flow_dir = directions(7);
        let pieces = pieces(&flow_dir, 0.0);
        assert_eq!(pieces.len(), 4);
        for piece in &pieces[2..] {
            assert_eq!(piece.cells.last(), Some(&cell(6, 2)));
            assert_eq!((piece.downstream, piece.ends_at_junction), (None, true));
        }
        assert!(
            stream_basins(&flow_dir, &pieces)
                .get(6, 2)
                .unwrap()
                .is_nan()
        );
    }

    #[test]
    fn each_cell_is_in_the_basin_of_the_piece_its_water_reaches_first() {
        let mut flow_dir = directions(8);
        // beside the piece between the junctions, and a cell that drains out without a stream
        flow_dir.set(3, 2, 16.0);
        flow_dir.set(7, 5, 4.0);
        let pieces = pieces(&flow_dir, 1.0);
        let basins = stream_basins(&flow_dir, &pieces);
        let basin = |row, column| pieces[basins.get(row, column).unwrap() as usize - 1].cells[0];
        assert_eq!(basin(0, 0), cell(1, 0));
        assert_eq!(basin(0, 3), cell(0, 2));
        assert_eq!(basin(0, 4), cell(0, 5));
        for of_the_middle_piece in [(2, 1), (3, 2), (5, 1)] {
            let (row, column) = of_the_middle_piece;
            assert_eq!(basin(row, column), cell(2, 1));
        }
        assert_eq!(basin(6, 2), cell(6, 2));
        assert!(basins.get(7, 5).unwrap().is_nan());
        assert!(basins.get(1, 1).unwrap().is_nan());
    }

    #[test]
    fn a_path_follows_the_flow_to_the_last_cell() {
        let path = flow_path(&directions(8), cell(0, 4));
        assert_eq!(path.last(), Some(&cell(7, 2)));
        assert_eq!(path[1], cell(0, 5));
        assert_eq!(path_length(&path, 10.0), 110.0);
    }
}
