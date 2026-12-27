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
    arrival_moves: Vec<Option<u8>>,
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
        let mut path = vec![destination];
        let mut cell = destination;
        while let Some(arrival) = self.arrival_moves[cell.row * self.costs.width() + cell.column] {
            let (rows, columns) = MOVES[usize::from(arrival)].to;
            cell = GridCell {
                row: cell.row.wrapping_add_signed(-rows),
                column: cell.column.wrapping_add_signed(-columns),
            };
            path.push(cell);
        }
        path.reverse();
        Some(path)
    }
}

type Offset = (isize, isize);

#[derive(Clone, Copy)]
enum Between {
    Nothing,
    CornerOf([Offset; 2]),
    Crossed([Offset; 2]),
}

#[derive(Clone, Copy)]
struct Move {
    to: Offset,
    between: Between,
}

impl Move {
    const fn new(rows: isize, columns: isize) -> Move {
        let between = match (rows.abs(), columns.abs()) {
            (1, 1) => Between::CornerOf([(rows, 0), (0, columns)]),
            (2, _) => Between::Crossed([(rows / 2, 0), (rows / 2, columns)]),
            (_, 2) => Between::Crossed([(0, columns / 2), (rows, columns / 2)]),
            _ => Between::Nothing,
        };
        Move {
            to: (rows, columns),
            between,
        }
    }

    fn length_in_cells(&self) -> f64 {
        (self.to.0 as f64).hypot(self.to.1 as f64)
    }
}

// the longest detour over a uniform raster is 2.8% with these sixteen moves and 8.2% with the first eight
const MOVES: [Move; 16] = [
    Move::new(0, 1),
    Move::new(1, 0),
    Move::new(0, -1),
    Move::new(-1, 0),
    Move::new(1, 1),
    Move::new(1, -1),
    Move::new(-1, -1),
    Move::new(-1, 1),
    Move::new(1, 2),
    Move::new(2, 1),
    Move::new(2, -1),
    Move::new(1, -2),
    Move::new(-1, -2),
    Move::new(-2, -1),
    Move::new(-2, 1),
    Move::new(-1, 2),
];

struct MoveValues {
    from: f64,
    to: f64,
    crossed: Option<[f64; 2]>,
    distance: f64,
}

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

fn least_costs(
    surface: &Raster,
    starts: &[GridCell],
    move_cost: impl Fn(MoveValues) -> f64,
) -> Result<LeastCosts, Error> {
    let (width, height) = (surface.width(), surface.height());
    // costs start at 0, which is the nodata value of some land cover rasters
    let mut costs = Raster::new(width, height, surface.cell_size, f64::NAN);
    let mut arrival_moves = vec![None; width * height];
    let mut queue = BinaryHeap::new();
    if starts.is_empty() {
        return Err(Error::InvalidInput(
            "a least cost search needs a start".into(),
        ));
    }
    for &GridCell { row, column } in starts {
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
        costs.set(row, column, 0.0);
        queue.push(QueuedCell {
            cost: 0.0,
            index: row * width + column,
        });
    }
    let distances = MOVES.map(|step| step.length_in_cells() * surface.cell_size);
    while let Some(QueuedCell { cost, index }) = queue.pop() {
        if cost > costs.data()[index] {
            continue;
        }
        let (row, column) = (index / width, index % width);
        let valid_value = |(rows, columns): Offset| {
            surface
                .get(
                    row.checked_add_signed(rows)?,
                    column.checked_add_signed(columns)?,
                )
                .filter(|value| !surface.is_nodata(*value))
        };
        let from = surface.data()[index];
        for (step, (Move { to, between }, distance)) in MOVES.iter().zip(distances).enumerate() {
            let Some(to_value) = valid_value(*to) else {
                continue;
            };
            let crossed = match between {
                Between::Nothing => None,
                Between::CornerOf(beside) => {
                    if beside.iter().all(|cell| valid_value(*cell).is_none()) {
                        continue;
                    }
                    None
                }
                Between::Crossed(crossed) => {
                    let [Some(first), Some(second)] = crossed.map(valid_value) else {
                        continue;
                    };
                    Some([first, second])
                }
            };
            let arrival_cost = cost
                + move_cost(MoveValues {
                    from,
                    to: to_value,
                    crossed,
                    distance,
                });
            let to_index = index.wrapping_add_signed(to.0 * width as isize + to.1);
            let known_cost = costs.data()[to_index];
            if known_cost.is_nan() || arrival_cost < known_cost {
                costs.data_mut()[to_index] = arrival_cost;
                arrival_moves[to_index] = Some(step as u8);
                queue.push(QueuedCell {
                    cost: arrival_cost,
                    index: to_index,
                });
            }
        }
    }
    Ok(LeastCosts {
        costs,
        arrival_moves,
    })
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
    least_costs(cost_per_distance, starts, |step| {
        let mean = match step.crossed {
            // a straight line between the centres is as long in each of the four cells
            Some([first, second]) => (step.from + first + second + step.to) / 4.0,
            None => (step.from + step.to) / 2.0,
        };
        mean * step.distance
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
    least_costs(elevation, starts, |step| {
        let climb = step.to - step.from;
        let climb_seconds = if climb >= 0.0 {
            climb * SECONDS_PER_METRE_CLIMBED
        } else if -climb > steep_descent * step.distance {
            -climb * SECONDS_PER_METRE_DESCENDED
        } else {
            climb * SECONDS_PER_METRE_DESCENDED
        };
        step.distance * SECONDS_PER_METRE + climb_seconds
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
