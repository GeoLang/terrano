use std::cmp::Ordering;
use std::collections::BinaryHeap;

use crate::{Error, Raster};

#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub struct GridCell {
    pub row: usize,
    pub column: usize,
}

#[derive(Debug, Clone)]
pub struct LeastCosts {
    costs: Raster,
    // the cell each path comes from, a start comes from itself
    came_from: Vec<u32>,
}

impl LeastCosts {
    pub fn costs(&self) -> &Raster {
        &self.costs
    }

    pub fn into_costs(self) -> Raster {
        self.costs
    }

    pub fn path_to(&self, destination: GridCell) -> Option<Vec<GridCell>> {
        let cost = self.costs.get(destination.row, destination.column)?;
        if self.costs.is_nodata(cost) {
            return None;
        }
        let width = self.costs.width();
        let mut path = vec![destination];
        let mut index = destination.row * width + destination.column;
        while self.came_from[index] as usize != index {
            index = self.came_from[index] as usize;
            path.push(GridCell {
                row: index / width,
                column: index % width,
            });
        }
        path.reverse();
        Some(path)
    }
}

pub(crate) type Offset = (isize, isize);

struct CrossedCell {
    index: isize,
    share: f64,
}

// a straight line between two cell centres, with cells as steps in the data of a raster
pub(crate) struct Move {
    to: Offset,
    to_index: isize,
    crossed: Vec<CrossedCell>,
    beside_corners: Vec<[isize; 2]>,
    pub(crate) length_in_cells: f64,
}

impl Move {
    pub(crate) fn new(to: Offset, raster_width: usize) -> Move {
        let index_of = |(rows, columns): Offset| rows * raster_width as isize + columns;
        let (rows, columns) = (to.0.abs(), to.1.abs());
        let (mut row, mut column) = (0, 0);
        let mut entered = 0.0;
        let mut crossed = Vec::new();
        let mut beside_corners = Vec::new();
        while (row, column) != (rows, columns) {
            let here = (row * to.0.signum(), column * to.1.signum());
            let below = (here.0 + to.0.signum(), here.1);
            let beside = (here.0, here.1 + to.1.signum());
            // the next side is crossed at (2 row + 1) / 2 rows or at (2 column + 1) / 2 columns of the line
            let next_side = ((2 * row + 1) * columns).cmp(&((2 * column + 1) * rows));
            let left = match next_side {
                Ordering::Less => (2 * row + 1) as f64 / (2 * rows) as f64,
                _ => (2 * column + 1) as f64 / (2 * columns) as f64,
            };
            crossed.push(CrossedCell {
                index: index_of(here),
                share: left - entered,
            });
            entered = left;
            if next_side.is_eq() {
                beside_corners.push([index_of(below), index_of(beside)]);
            }
            row += isize::from(next_side.is_le());
            column += isize::from(next_side.is_ge());
        }
        crossed.push(CrossedCell {
            index: index_of(to),
            share: 1.0 - entered,
        });
        Move {
            to,
            to_index: index_of(to),
            crossed,
            beside_corners,
            length_in_cells: (to.0 as f64).hypot(to.1 as f64),
        }
    }

    pub(crate) fn direction(&self) -> (f64, f64) {
        (
            self.to.0 as f64 / self.length_in_cells,
            self.to.1 as f64 / self.length_in_cells,
        )
    }

    fn end_from(&self, from: usize) -> usize {
        from.wrapping_add_signed(self.to_index)
    }

    pub(crate) fn crossed_from(&self, from: usize) -> impl Iterator<Item = (usize, f64)> {
        self.crossed
            .iter()
            .map(move |cell| (from.wrapping_add_signed(cell.index), cell.share))
    }

    fn is_open(&self, from: usize, has_value: impl Fn(usize) -> bool) -> bool {
        self.crossed_from(from).all(|(cell, _)| has_value(cell))
            && self.beside_corners.iter().all(|beside| {
                beside
                    .iter()
                    .any(|cell| has_value(from.wrapping_add_signed(*cell)))
            })
    }
}

// the longest detour over a uniform raster is 2.8% with these sixteen moves and 8.2% with the first eight
const MOVES: [Offset; 16] = [
    (0, 1),
    (1, 0),
    (0, -1),
    (-1, 0),
    (1, 1),
    (1, -1),
    (-1, -1),
    (-1, 1),
    (1, 2),
    (2, 1),
    (2, -1),
    (1, -2),
    (-1, -2),
    (-2, -1),
    (-2, 1),
    (-1, 2),
];

#[derive(PartialEq)]
struct QueuedCell {
    cost: f64,
    index: usize,
}

impl Eq for QueuedCell {}

impl PartialOrd for QueuedCell {
    fn partial_cmp(&self, other: &Self) -> Option<Ordering> {
        Some(self.cmp(other))
    }
}

impl Ord for QueuedCell {
    fn cmp(&self, other: &Self) -> Ordering {
        // BinaryHeap pops the largest item first
        other
            .cost
            .total_cmp(&self.cost)
            .then(other.index.cmp(&self.index))
    }
}

pub(crate) struct CostSearch<'a> {
    // cells without a value are barriers
    pub(crate) surface: &'a Raster,
    pub(crate) starts: &'a [GridCell],
    pub(crate) highest_cost: f64,
}

impl CostSearch<'_> {
    pub(crate) fn run<'m, Moves: Iterator<Item = &'m Move>>(
        &self,
        moves_from: impl Fn(usize) -> Moves,
        move_cost: impl Fn(usize, &Move) -> f64,
    ) -> Result<LeastCosts, Error> {
        let surface = self.surface;
        let (width, height) = (surface.width(), surface.height());
        // costs start at 0, which is the nodata value of some land cover rasters
        let mut costs = Raster::new(width, height, surface.cell_size, f64::NAN);
        let mut came_from = vec![0; width * height];
        let mut queue = BinaryHeap::new();
        if self.starts.is_empty() {
            return Err(Error::InvalidInput(
                "a least cost search needs a start".into(),
            ));
        }
        for &GridCell { row, column } in self.starts {
            let value = surface.get(row, column).ok_or_else(|| {
                Error::InvalidInput(format!(
                    "the start at row {row}, column {column} is outside the {height} by {width} raster"
                ))
            })?;
            if surface.is_nodata(value) {
                return Err(Error::InvalidInput(format!(
                    "the start at row {row}, column {column} is on a nodata cell"
                )));
            }
            let index = row * width + column;
            costs.set(row, column, 0.0);
            came_from[index] = index as u32;
            queue.push(QueuedCell { cost: 0.0, index });
        }
        let has_value = |cell: usize| !surface.is_nodata(surface.data()[cell]);
        while let Some(QueuedCell { cost, index }) = queue.pop() {
            if cost > costs.data()[index] {
                continue;
            }
            let (row, column) = (index / width, index % width);
            for step in moves_from(index) {
                let is_inside = row
                    .checked_add_signed(step.to.0)
                    .is_some_and(|row| row < height)
                    && column
                        .checked_add_signed(step.to.1)
                        .is_some_and(|column| column < width);
                if !is_inside {
                    continue;
                }
                let to_index = step.end_from(index);
                let known_cost = costs.data()[to_index];
                if known_cost <= cost || !step.is_open(index, has_value) {
                    continue;
                }
                let added_cost = move_cost(index, step);
                // round trips over a negative cost get cheaper without end
                if added_cost < 0.0 {
                    return Err(Error::InvalidInput(format!(
                        "a move from row {row}, column {column} costs {added_cost}, and a cost has to be at least 0"
                    )));
                }
                let arrival_cost = cost + added_cost;
                if arrival_cost <= self.highest_cost
                    && (known_cost.is_nan() || arrival_cost < known_cost)
                {
                    costs.data_mut()[to_index] = arrival_cost;
                    came_from[to_index] = index as u32;
                    queue.push(QueuedCell {
                        cost: arrival_cost,
                        index: to_index,
                    });
                }
            }
        }
        Ok(LeastCosts { costs, came_from })
    }
}

fn least_costs(
    surface: &Raster,
    starts: &[GridCell],
    move_cost: impl Fn(usize, &Move) -> f64,
) -> Result<LeastCosts, Error> {
    let moves = MOVES.map(|to| Move::new(to, surface.width()));
    let search = CostSearch {
        surface,
        starts,
        highest_cost: f64::INFINITY,
    };
    search.run(|_| moves.iter(), move_cost)
}

fn refuse_cell(raster: &Raster, refused: impl Fn(f64) -> bool, rule: &str) -> Result<(), Error> {
    let found = raster
        .data()
        .iter()
        .position(|&value| !raster.is_nodata(value) && refused(value));
    match found {
        Some(index) => Err(Error::InvalidInput(format!(
            "the cell at row {}, column {} is {}, {rule}",
            index / raster.width(),
            index % raster.width(),
            raster.data()[index]
        ))),
        None => Ok(()),
    }
}

pub fn cumulative_cost(
    cost_per_distance: &Raster,
    starts: &[GridCell],
) -> Result<LeastCosts, Error> {
    refuse_cell(
        cost_per_distance,
        |cost| cost < 0.0 || cost.is_infinite(),
        "and a cost has to be finite and at least 0",
    )?;
    let (values, cell_size) = (cost_per_distance.data(), cost_per_distance.cell_size);
    least_costs(cost_per_distance, starts, |from, step| {
        let mean: f64 = step
            .crossed_from(from)
            .map(|(cell, share)| values[cell] * share)
            .sum();
        mean * step.length_in_cells * cell_size
    })
}

// naismith: 5 km an hour, and 30 minutes for every 300 m climbed
const SECONDS_PER_METRE: f64 = 3600.0 / 5000.0;
const SECONDS_PER_METRE_CLIMBED: f64 = 1800.0 / 300.0;
// langmuir: 10 minutes less for every 300 m descended, or 10 minutes more on slopes steeper than 12 degrees
const SECONDS_PER_METRE_DESCENDED: f64 = 600.0 / 300.0;
const STEEP_DESCENT_DEGREES: f64 = 12.0;

pub fn walking_time(elevation: &Raster, starts: &[GridCell]) -> Result<LeastCosts, Error> {
    refuse_cell(
        elevation,
        f64::is_infinite,
        "and an elevation has to be finite",
    )?;
    let steep_descent = STEEP_DESCENT_DEGREES.to_radians().tan();
    least_costs(elevation, starts, |from, step| {
        let distance = step.length_in_cells * elevation.cell_size;
        let climb = elevation.data()[step.end_from(from)] - elevation.data()[from];
        let climb_seconds = if climb >= 0.0 {
            climb * SECONDS_PER_METRE_CLIMBED
        } else if -climb > steep_descent * distance {
            -climb * SECONDS_PER_METRE_DESCENDED
        } else {
            climb * SECONDS_PER_METRE_DESCENDED
        };
        distance * SECONDS_PER_METRE + climb_seconds
    })
}

#[cfg(test)]
mod tests {
    use super::*;
    use std::f64::consts::SQRT_2;

    const NODATA: f64 = -9999.0;
    const CELL: f64 = 10.0;

    fn cell(row: usize, column: usize) -> GridCell {
        GridCell { row, column }
    }

    fn raster(width: usize, values: Vec<f64>) -> Raster {
        Raster::from_vec(width, values.len() / width, values, CELL, NODATA).unwrap()
    }

    fn assert_close(found: f64, expected: f64) {
        assert!((found - expected).abs() < 1e-9, "{found} is not {expected}");
    }

    #[test]
    fn cost_over_a_uniform_raster_is_the_distance_along_the_moves() {
        let costs = cumulative_cost(&raster(9, vec![2.0; 81]), &[cell(4, 4)]).unwrap();
        let at = |row, column| costs.costs().get(row, column).unwrap() / (2.0 * CELL);
        assert_close(at(4, 4), 0.0);
        assert_close(at(4, 8), 4.0);
        assert_close(at(0, 0), 4.0 * SQRT_2);
        assert_close(at(2, 0), 2.0 * 5f64.sqrt());
        assert_close(at(3, 8), 5f64.sqrt() + 2.0);
    }

    #[test]
    fn each_cell_belongs_to_the_nearest_of_two_starts() {
        let costs = cumulative_cost(&raster(7, vec![1.0; 7]), &[cell(0, 0), cell(0, 6)]).unwrap();
        let distances = [0.0, 1.0, 2.0, 3.0, 2.0, 1.0, 0.0].map(|cells| cells * CELL);
        assert_eq!(costs.costs().data(), distances);
        assert_eq!(
            costs.path_to(cell(0, 5)),
            Some(vec![cell(0, 6), cell(0, 5)])
        );
    }

    #[test]
    fn a_long_move_pays_for_the_cells_it_crosses() {
        #[rustfmt::skip]
        let costs = raster(3, vec![
            1.0,    3.0,    NODATA,
            NODATA, 5.0,    7.0,
        ]);
        let found = cumulative_cost(&costs, &[cell(0, 0)]).unwrap();
        // 8.9 cells of cost along the long move, 9.1 by a corner after the 3 and 10.2 by one before the 5
        let expected = 4.0 * 5f64.sqrt() * CELL;
        assert_close(found.costs().get(1, 2).unwrap(), expected);
        assert_eq!(
            found.path_to(cell(1, 2)),
            Some(vec![cell(0, 0), cell(1, 2)])
        );
    }

    #[test]
    fn a_long_move_has_its_share_in_each_cell_and_every_corner_on_its_way() {
        const WIDTH: usize = 100;
        let from = 50 * WIDTH + 50;
        let shares =
            |to: Offset| -> Vec<(usize, f64)> { Move::new(to, WIDTH).crossed_from(from).collect() };
        let expected = [(0, 1.0), (1, 2.0), (99, 2.0), (100, 1.0)];
        // a line of three columns west and one row down crosses the first side after a sixth of it
        let expected = expected.map(|(step, sixths)| match step {
            0 => (from, sixths / 6.0),
            1 => (from - 1, sixths / 6.0),
            99 => (from + WIDTH - 2, sixths / 6.0),
            _ => (from + WIDTH - 3, sixths / 6.0),
        });
        for (found, expected) in shares((1, -3)).iter().zip(expected) {
            assert_eq!(found.0, expected.0);
            assert_close(found.1, expected.1);
        }
        let corners = Move::new((1, -3), WIDTH).beside_corners;
        assert_eq!(corners, [[WIDTH as isize - 1, -2]]);
        for to in [(7, 3), (-12, 5), (0, 1), (-1, 1), (4, -9)] {
            let shares = shares(to);
            assert_close(shares.iter().map(|(_, share)| share).sum(), 1.0);
            assert!(shares.iter().all(|(_, share)| *share > 0.0), "{to:?}");
        }
    }

    #[test]
    fn a_path_goes_round_dear_cells_and_through_the_gap() {
        let (width, wall, gap) = (7, 3, 6);
        let values = (0..width * width)
            .map(|index| match (index / width, index % width) {
                (row, column) if column == wall && row != gap => 1000.0,
                _ => 1.0,
            })
            .collect();
        let costs = cumulative_cost(&raster(width, values), &[cell(0, 0)]).unwrap();
        let path = costs.path_to(cell(0, 6)).unwrap();
        assert_eq!((path[0], *path.last().unwrap()), (cell(0, 0), cell(0, 6)));
        assert!(path.contains(&cell(gap, wall)), "{path:?}");
        assert!(path.iter().all(|at| at.column != wall || at.row == gap));
    }

    #[test]
    fn a_diagonal_line_of_nodata_is_a_barrier() {
        let side = 6;
        let values = (0..side * side)
            .map(|index| match index / side == index % side {
                true => NODATA,
                false => 1.0,
            })
            .collect();
        let costs = cumulative_cost(&raster(side, values), &[cell(0, 5)]).unwrap();
        for row in 0..side {
            for column in 0..side {
                let reached = !costs.costs().get(row, column).unwrap().is_nan();
                assert_eq!(reached, column > row, "row {row}, column {column}");
            }
        }
        assert_eq!(costs.path_to(cell(5, 0)), None);
    }

    #[test]
    fn a_zero_cost_is_free_and_a_negative_one_is_refused() {
        let free = cumulative_cost(&raster(4, vec![0.0; 16]), &[cell(0, 0)]).unwrap();
        assert!(free.costs().data().iter().all(|&cost| cost == 0.0));
        assert_eq!(free.path_to(cell(3, 3)).unwrap()[0], cell(0, 0));

        let zero_is_nodata = Raster::from_vec(3, 1, vec![2.0, 2.0, 0.0], CELL, 0.0).unwrap();
        let costs = cumulative_cost(&zero_is_nodata, &[cell(0, 0)])
            .unwrap()
            .into_costs();
        assert_eq!(costs.data()[..2], [0.0, 2.0 * CELL]);
        assert!(costs.data()[2].is_nan());
        assert!(!costs.is_nodata(costs.data()[0]));

        for refused in [-1.0, f64::INFINITY] {
            let error = cumulative_cost(&raster(3, vec![1.0, refused, 1.0]), &[cell(0, 0)])
                .unwrap_err()
                .to_string();
            assert!(error.contains("row 0, column 1"), "{error}");
        }
    }

    #[test]
    fn a_search_ends_whatever_a_move_costs() {
        let surface = raster(4, vec![1.0; 16]);
        let ended = |added_cost: f64| least_costs(&surface, &[cell(0, 0)], |_, _| added_cost);
        let error = ended(-1.0).unwrap_err().to_string();
        assert!(error.contains("costs -1"), "{error}");
        let reached = |added_cost: f64| {
            let costs = ended(added_cost).unwrap().into_costs();
            costs.data().iter().filter(|cost| !cost.is_nan()).count()
        };
        assert_eq!(reached(0.0), 16);
        assert_eq!(reached(f64::NAN), 1);
        assert_eq!(reached(f64::INFINITY), 16);
    }

    #[test]
    fn a_start_off_the_raster_or_on_nodata_is_refused() {
        let costs = raster(2, vec![1.0, NODATA]);
        for (start, reason) in [(cell(0, 1), "nodata"), (cell(1, 0), "outside")] {
            let error = cumulative_cost(&costs, &[start]).unwrap_err().to_string();
            assert!(error.contains(reason), "{error}");
        }
    }

    #[test]
    fn walking_up_down_and_steeply_down_a_plane_take_different_times() {
        // rows along a slope of `rise` metres in 10 m, walked for three cells
        let seconds = |rise: f64| {
            let heights = (0..4).map(|column| 100.0 + rise * column as f64).collect();
            let times = walking_time(&raster(4, heights), &[cell(0, 0)]).unwrap();
            times.costs().get(0, 3).unwrap()
        };
        assert_close(seconds(0.0), 30.0 * 0.72);
        assert_close(seconds(1.0), 30.0 * 0.72 + 3.0 * 6.0);
        assert_close(seconds(-1.0), 30.0 * 0.72 - 3.0 * 2.0);
        // 12 degrees is a fall of 2.1256 m in 10 m
        assert_close(seconds(-2.1), 30.0 * 0.72 - 6.3 * 2.0);
        assert_close(seconds(-3.0), 30.0 * 0.72 + 9.0 * 2.0);
    }
}
