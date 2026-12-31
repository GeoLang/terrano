use rayon::prelude::*;

pub(crate) struct SparseMatrix {
    // one row per unknown, with its diagonal apart from the other values
    pub(crate) diagonal: Vec<f64>,
    // one more than there are rows
    pub(crate) row_starts: Vec<u32>,
    pub(crate) columns: Vec<u32>,
    pub(crate) values: Vec<f64>,
}

// the solution has the same digits on any number of threads because this is fixed
const ROWS_PER_TASK: usize = 16384;

impl SparseMatrix {
    fn rows(&self) -> usize {
        self.diagonal.len()
    }

    pub(crate) fn scale_columns(&mut self, factors: &[f64]) {
        for (value, factor) in self.diagonal.iter_mut().zip(factors) {
            *value *= factor;
        }
        for (value, &column) in self.values.iter_mut().zip(&self.columns) {
            *value *= factors[column as usize];
        }
    }

    fn row(&self, row: usize) -> impl Iterator<Item = (usize, f64)> {
        let entries = self.row_starts[row] as usize..self.row_starts[row + 1] as usize;
        let columns = self.columns[entries.clone()].iter();
        columns
            .zip(&self.values[entries])
            .map(|(&column, &value)| (column as usize, value))
    }

    fn product_of_row(&self, row: usize, vector: &[f64]) -> f64 {
        let others = self.row(row).map(|(column, value)| value * vector[column]);
        self.diagonal[row] * vector[row] + others.sum::<f64>()
    }

    pub(crate) fn write_product(&self, vector: &[f64], product: &mut [f64]) {
        by_tasks(product).for_each(|(first, part)| {
            for (offset, value) in part.iter_mut().enumerate() {
                *value = self.product_of_row(first + offset, vector);
            }
        });
    }

    fn write_residual(&self, right_side: &[f64], vector: &[f64], residual: &mut [f64]) {
        by_tasks(residual).for_each(|(first, part)| {
            for (offset, value) in part.iter_mut().enumerate() {
                let row = first + offset;
                *value = right_side[row] - self.product_of_row(row, vector);
            }
        });
    }

    fn smooth_from_zero(&self, right_side: &[f64], vector: &mut [f64]) {
        by_tasks(vector).for_each(|(first, part)| {
            for offset in 0..part.len() {
                let row = first + offset;
                let before = self
                    .row(row)
                    .filter(|(column, _)| (first..row).contains(column));
                let known: f64 = before
                    .map(|(column, value)| value * part[column - first])
                    .sum();
                part[offset] = (right_side[row] - known) / self.diagonal[row];
            }
        });
    }

    fn smooth(&self, right_side: &[f64], earlier: &[f64], vector: &mut [f64]) {
        by_tasks(vector).for_each(|(first, part)| {
            let rows = first..first + part.len();
            part.copy_from_slice(&earlier[rows.clone()]);
            for row in rows.clone().rev() {
                let known: f64 = self
                    .row(row)
                    .map(|(column, value)| match rows.contains(&column) {
                        true => value * part[column - first],
                        false => value * earlier[column],
                    })
                    .sum();
                part[row - first] = (right_side[row] - known) / self.diagonal[row];
            }
        });
    }

    fn strengths(&self, row: usize) -> impl Iterator<Item = (usize, f64)> {
        self.row(row).map(move |(column, value)| {
            let back = self.row(column).find(|(other, _)| *other == row);
            (
                column,
                -0.5 * (value + back.map_or(0.0, |(_, value)| value)),
            )
        })
    }

    fn rows_solved_by_smoothing(&self) -> Vec<bool> {
        const TIMES_THE_OTHERS: f64 = 5.0;
        let mut others: Vec<f64> = (0..self.rows())
            .map(|row| self.row(row).map(|(_, value)| value.abs()).sum())
            .collect();
        let is_dominated =
            |row: usize, others: f64| self.diagonal[row] >= TIMES_THE_OTHERS * others;
        let mut is_solved: Vec<bool> = (0..self.rows())
            .map(|row| is_dominated(row, others[row]))
            .collect();
        let mut waiting: Vec<usize> = (0..self.rows()).filter(|row| is_solved[*row]).collect();
        while let Some(solved) = waiting.pop() {
            for (row, _) in self.row(solved).filter(|(row, _)| *row != solved) {
                if is_solved[row] {
                    continue;
                }
                let left = self.row(row).filter(|(column, _)| !is_solved[*column]);
                others[row] = left.map(|(_, value)| value.abs()).sum();
                if is_dominated(row, others[row]) {
                    is_solved[row] = true;
                    waiting.push(row);
                }
            }
        }
        is_solved
    }

    fn pairs(&self) -> Groups {
        const WEAKEST_SHARE_OF_THE_STRONGEST: f64 = 0.25;
        const NOT_YET: u32 = u32::MAX - 1;
        let is_solved = self.rows_solved_by_smoothing();
        let mut group_of: Vec<u32> = is_solved
            .into_iter()
            .map(|is_solved| if is_solved { NO_GROUP } else { NOT_YET })
            .collect();
        let mut count = 0;
        for row in 0..self.rows() {
            if group_of[row] != NOT_YET {
                continue;
            }
            let strengths = || {
                let all = self.strengths(row);
                all.filter(|(column, _)| group_of[*column] != NO_GROUP)
            };
            let strongest_of = |is_candidate: &dyn Fn(usize) -> bool| {
                let candidates = strengths().filter(|&(column, strength)| {
                    column != row && strength > 0.0 && is_candidate(column)
                });
                candidates.reduce(|one, other| if other.1 > one.1 { other } else { one })
            };
            let strongest = strongest_of(&|_| true);
            let least = strongest.map_or(0.0, |(_, strength)| {
                WEAKEST_SHARE_OF_THE_STRONGEST * strength
            });
            let partner = strongest_of(&|column| group_of[column] == NOT_YET);
            match (partner, strongest) {
                (Some((partner, strength)), _) if strength >= least => {
                    group_of[row] = count;
                    group_of[partner] = count;
                }
                // rows around one large group would each wait for a level of the multigrid to join it
                (_, Some((neighbour, _))) => {
                    group_of[row] = group_of[neighbour];
                    continue;
                }
                _ => group_of[row] = count,
            }
            count += 1;
        }
        Groups {
            group_of,
            count: count as usize,
        }
    }

    fn between(&self, groups: &Groups) -> SparseMatrix {
        let members = groups.members();
        let mut between = SparseMatrix {
            diagonal: vec![0.0; groups.count],
            row_starts: Vec::with_capacity(groups.count + 1),
            columns: Vec::new(),
            values: Vec::new(),
        };
        between.row_starts.push(0);
        const NOWHERE: u32 = u32::MAX;
        let mut entry_of = vec![NOWHERE; groups.count];
        for group in 0..groups.count {
            let first_entry = between.columns.len();
            for &row in members.of_group(group) {
                between.diagonal[group] += self.diagonal[row as usize];
                for (column, value) in self.row(row as usize) {
                    let other = groups.group_of[column];
                    if other == NO_GROUP {
                        continue;
                    }
                    if other as usize == group {
                        between.diagonal[group] += value;
                        continue;
                    }
                    let entry = &mut entry_of[other as usize];
                    if *entry == NOWHERE {
                        *entry = between.columns.len() as u32;
                        between.columns.push(other);
                        between.values.push(value);
                    } else {
                        between.values[*entry as usize] += value;
                    }
                }
            }
            for &column in &between.columns[first_entry..] {
                entry_of[column as usize] = NOWHERE;
            }
            between.row_starts.push(between.columns.len() as u32);
        }
        between
    }
}

fn by_tasks(vector: &mut [f64]) -> impl IndexedParallelIterator<Item = (usize, &mut [f64])> {
    vector
        .par_chunks_mut(ROWS_PER_TASK)
        .enumerate()
        .map(|(task, part)| (task * ROWS_PER_TASK, part))
}

fn dot(one: &[f64], other: &[f64]) -> f64 {
    let sums: Vec<f64> = one
        .par_chunks(ROWS_PER_TASK)
        .zip(other.par_chunks(ROWS_PER_TASK))
        .map(|(one, other)| one.iter().zip(other).map(|(a, b)| a * b).sum())
        .collect();
    sums.iter().sum()
}

fn add(vector: &mut [f64], factor: f64, other: &[f64]) {
    by_tasks(vector).for_each(|(first, part)| {
        let count = part.len();
        for (value, added) in part.iter_mut().zip(&other[first..first + count]) {
            *value += factor * added;
        }
    });
}

const NO_GROUP: u32 = u32::MAX;

struct Groups {
    group_of: Vec<u32>,
    count: usize,
}

struct Members {
    // the rows of each group one after the other
    starts: Vec<u32>,
    rows: Vec<u32>,
}

impl Members {
    fn of_group(&self, group: usize) -> &[u32] {
        &self.rows[self.starts[group] as usize..self.starts[group + 1] as usize]
    }
}

impl Groups {
    fn members(&self) -> Members {
        let mut starts = vec![0u32; self.count + 1];
        let grouped = |group: &&u32| **group != NO_GROUP;
        for &group in self.group_of.iter().filter(grouped) {
            starts[group as usize + 1] += 1;
        }
        for group in 0..self.count {
            starts[group + 1] += starts[group];
        }
        let mut next = starts.clone();
        let mut rows = vec![0u32; starts[self.count] as usize];
        for (row, &group) in self.group_of.iter().enumerate() {
            if group != NO_GROUP {
                rows[next[group as usize] as usize] = row as u32;
                next[group as usize] += 1;
            }
        }
        Members { starts, rows }
    }

    fn then(mut self, coarser: &Groups) -> Groups {
        for group in self.group_of.iter_mut().filter(|group| **group != NO_GROUP) {
            *group = coarser.group_of[*group as usize];
        }
        Groups {
            count: coarser.count,
            ..self
        }
    }
}

#[derive(Default)]
struct Vectors {
    residual: Vec<f64>,
    before_smoothing: Vec<f64>,
    // of the search for the correction on this level
    right_side: Vec<f64>,
    solution: Vec<f64>,
    second: Vec<f64>,
    product: Vec<f64>,
    second_product: Vec<f64>,
}

impl Vectors {
    fn new(rows: usize) -> Vectors {
        let zeros = || vec![0.0; rows];
        Vectors {
            residual: zeros(),
            before_smoothing: zeros(),
            right_side: zeros(),
            solution: zeros(),
            second: zeros(),
            product: zeros(),
            second_product: zeros(),
        }
    }
}

struct CoarseLevel {
    // the work doubles with every level that is hardly smaller than the one before
    takes_two_steps: bool,
    groups: Groups,
    members: Members,
    matrix: SparseMatrix,
    vectors: Vectors,
}

struct Factors {
    // lower and upper factors in one square, for the smallest level
    rows: usize,
    values: Vec<f64>,
}

impl Factors {
    fn of(matrix: &SparseMatrix) -> Factors {
        let rows = matrix.rows();
        let mut values = vec![0.0; rows * rows];
        for row in 0..rows {
            values[row * rows + row] = matrix.diagonal[row];
            for (column, value) in matrix.row(row) {
                values[row * rows + column] += value;
            }
        }
        for pivot in 0..rows {
            let (above, below) = values.split_at_mut((pivot + 1) * rows);
            let pivot_row = &above[pivot * rows..];
            for row in below.chunks_exact_mut(rows) {
                let factor = row[pivot] / pivot_row[pivot];
                row[pivot] = factor;
                if factor != 0.0 {
                    for column in pivot + 1..rows {
                        row[column] -= factor * pivot_row[column];
                    }
                }
            }
        }
        Factors { rows, values }
    }

    fn solve(&self, right_side: &[f64], solution: &mut [f64]) {
        let rows = self.rows;
        solution.copy_from_slice(right_side);
        for row in 0..rows {
            let factors = &self.values[row * rows..(row + 1) * rows];
            let known: f64 = (0..row)
                .map(|column| factors[column] * solution[column])
                .sum();
            solution[row] -= known;
        }
        for row in (0..rows).rev() {
            let factors = &self.values[row * rows..(row + 1) * rows];
            let after = row + 1..rows;
            let known: f64 = after.map(|column| factors[column] * solution[column]).sum();
            solution[row] = (solution[row] - known) / factors[row];
        }
    }
}

struct Multigrid {
    coarser: Vec<CoarseLevel>,
    smallest: Factors,
}

impl Multigrid {
    fn of(matrix: &SparseMatrix) -> Multigrid {
        // notay 2010, an aggregation-based algebraic multigrid method, etna 37
        const ROWS_SOLVED_DIRECTLY: usize = 300;
        let mut coarser: Vec<CoarseLevel> = Vec::new();
        loop {
            let finer = coarser.last().map_or(matrix, |level| &level.matrix);
            let is_small = finer.rows() <= ROWS_SOLVED_DIRECTLY;
            if is_small && !coarser.is_empty() {
                break;
            }
            let finer_rows = finer.rows();
            let pairs = finer.pairs();
            let between_pairs = finer.between(&pairs);
            let pairs_of_pairs = between_pairs.pairs();
            let matrix = between_pairs.between(&pairs_of_pairs);
            let groups = pairs.then(&pairs_of_pairs);
            coarser.push(CoarseLevel {
                takes_two_steps: 2 * matrix.rows() <= finer_rows,
                members: groups.members(),
                groups,
                vectors: Vectors::new(matrix.rows()),
                matrix,
            });
        }
        let smallest = &coarser.last().expect("one level is always made").matrix;
        Multigrid {
            smallest: Factors::of(smallest),
            coarser,
        }
    }
}

fn cycle(
    matrix: &SparseMatrix,
    coarser: &mut [CoarseLevel],
    smallest: &Factors,
    right_side: &[f64],
    solution: &mut [f64],
    residual: &mut [f64],
    before_smoothing: &mut [f64],
) {
    let Some((coarse, coarsest)) = coarser.split_first_mut() else {
        smallest.solve(right_side, solution);
        return;
    };
    matrix.smooth_from_zero(right_side, before_smoothing);
    matrix.write_residual(right_side, before_smoothing, residual);
    let CoarseLevel {
        members, vectors, ..
    } = &mut *coarse;
    by_tasks(&mut vectors.right_side).for_each(|(first, part)| {
        for (offset, sum) in part.iter_mut().enumerate() {
            let rows = members.of_group(first + offset).iter();
            *sum = rows.map(|&row| residual[row as usize]).sum();
        }
    });
    correct(coarse, coarsest, smallest);
    let correction = &coarse.vectors.solution;
    let group_of = &coarse.groups.group_of;
    by_tasks(before_smoothing).for_each(|(first, part)| {
        for (value, &group) in part.iter_mut().zip(&group_of[first..]) {
            if group != NO_GROUP {
                *value += correction[group as usize];
            }
        }
    });
    matrix.smooth(right_side, before_smoothing, solution);
}

fn correct(level: &mut CoarseLevel, coarser: &mut [CoarseLevel], smallest: &Factors) {
    const SHARE_LEFT_BY_A_GOOD_STEP: f64 = 0.25;
    let CoarseLevel {
        takes_two_steps,
        matrix,
        vectors,
        ..
    } = level;
    let Vectors {
        residual,
        before_smoothing,
        right_side,
        solution,
        second,
        product,
        second_product,
    } = vectors;
    if coarser.is_empty() {
        smallest.solve(right_side, solution);
        return;
    }
    cycle(
        matrix,
        coarser,
        smallest,
        right_side,
        solution,
        residual,
        before_smoothing,
    );
    matrix.write_product(solution, product);
    let product_squared = dot(product, product);
    if product_squared == 0.0 {
        return;
    }
    let first_step = dot(product, right_side) / product_squared;
    let at_first = dot(right_side, right_side);
    add(right_side, -first_step, product);
    let left = dot(right_side, right_side);
    let is_good = left <= SHARE_LEFT_BY_A_GOOD_STEP.powi(2) * at_first;
    if is_good || !*takes_two_steps {
        solution
            .par_iter_mut()
            .for_each(|value| *value *= first_step);
        return;
    }
    cycle(
        matrix,
        coarser,
        smallest,
        right_side,
        second,
        residual,
        before_smoothing,
    );
    matrix.write_product(second, second_product);
    let shared = dot(second_product, product) / product_squared;
    let apart = dot(second_product, second_product) - shared * shared * product_squared;
    let second_step = match apart > 0.0 {
        true => dot(second_product, right_side) / apart,
        false => 0.0,
    };
    let first_step = first_step - shared * second_step;
    solution
        .par_iter_mut()
        .for_each(|value| *value *= first_step);
    add(solution, second_step, second);
}

pub(crate) fn solve(matrix: &SparseMatrix, right_side: &[f64], residual_share: f64) -> Vec<f64> {
    const MOST_CYCLES: usize = 25;
    // eight directions of a million cells take 128 MB
    const DIRECTIONS_KEPT: usize = 8;
    // of the square of the residual
    const LEAST_PROGRESS: f64 = 0.2;
    let rows = matrix.rows();
    let mut multigrid = Multigrid::of(matrix);
    let mut solution = vec![0.0; rows];
    let mut residual = right_side.to_vec();
    let (mut work, mut before_smoothing) = (vec![0.0; rows], vec![0.0; rows]);
    let mut directions: Vec<(Vec<f64>, Vec<f64>)> = Vec::new();
    let mut is_stuck = false;
    let small_enough = residual_share * dot(right_side, right_side).sqrt();
    for _ in 0..MOST_CYCLES {
        if dot(&residual, &residual).sqrt() <= small_enough {
            break;
        }
        let (mut direction, mut product) = match directions.len() == DIRECTIONS_KEPT {
            true => directions.remove(0),
            false => (vec![0.0; rows], vec![0.0; rows]),
        };
        // conjugate residuals repeat a direction whose product is at right angles to the residual
        let start = match directions.last() {
            Some((_, last_product)) if is_stuck => last_product,
            _ => &residual,
        };
        cycle(
            matrix,
            &mut multigrid.coarser,
            &multigrid.smallest,
            start,
            &mut direction,
            &mut work,
            &mut before_smoothing,
        );
        matrix.write_product(&direction, &mut product);
        for (earlier, earlier_product) in &directions {
            let shared = dot(&product, earlier_product);
            add(&mut product, -shared, earlier_product);
            add(&mut direction, -shared, earlier);
        }
        let length = dot(&product, &product).sqrt();
        if length == 0.0 {
            break;
        }
        direction.par_iter_mut().for_each(|value| *value /= length);
        product.par_iter_mut().for_each(|value| *value /= length);
        let step = dot(&residual, &product);
        is_stuck = step * step < LEAST_PROGRESS * dot(&residual, &residual);
        add(&mut solution, step, &direction);
        add(&mut residual, -step, &product);
        directions.push((direction, product));
    }
    solution
}

#[cfg(test)]
mod tests {
    use super::*;

    fn matrix_of_random_ground(side: usize) -> SparseMatrix {
        // the conductance between two cells is drawn from 1 to 1000
        let conductance = |one: usize, other: usize| {
            let (low, high) = (one.min(other) as u64, one.max(other) as u64);
            let mixed = (low * 1_000_003 + high).wrapping_mul(0x9E37_79B9_7F4A_7C15) >> 40;
            10f64.powf(3.0 * mixed as f64 / (1u64 << 24) as f64)
        };
        let mut matrix = SparseMatrix {
            diagonal: Vec::new(),
            row_starts: vec![0],
            columns: Vec::new(),
            values: Vec::new(),
        };
        for cell in 0..side * side {
            let (row, column) = (cell / side, cell % side);
            // the west side has a fixed level
            let mut diagonal = if column == 0 { 1.0 } else { 0.0 };
            let neighbours = [
                (row > 0).then(|| cell - side),
                (column > 0).then(|| cell - 1),
                (column + 1 < side).then_some(cell + 1),
                (row + 1 < side).then_some(cell + side),
            ];
            for other in neighbours.into_iter().flatten() {
                let conductance = conductance(cell, other);
                matrix.columns.push(other as u32);
                matrix.values.push(-conductance);
                diagonal += conductance;
            }
            matrix.diagonal.push(diagonal);
            matrix.row_starts.push(matrix.columns.len() as u32);
        }
        matrix
    }

    #[test]
    fn a_known_solution_comes_back_where_conductances_differ_a_thousandfold() {
        let side = 150;
        let matrix = matrix_of_random_ground(side);
        let known: Vec<f64> = (0..side * side)
            .map(|cell| (cell % side) as f64 + (cell as f64 * 0.7).sin())
            .collect();
        let mut right_side = vec![0.0; known.len()];
        matrix.write_product(&known, &mut right_side);
        let solution = solve(&matrix, &right_side, 1e-9);
        let mut residual = vec![0.0; known.len()];
        matrix.write_residual(&right_side, &solution, &mut residual);
        let share = (dot(&residual, &residual) / dot(&right_side, &right_side)).sqrt();
        assert!(share < 1e-5, "{share}");
        for (got, expected) in solution.iter().zip(&known) {
            assert!((got - expected).abs() < 0.01, "{got} is not {expected}");
        }
    }

    #[test]
    fn a_direction_that_does_not_help_is_not_searched_again() {
        let side = 23;
        let mut matrix = matrix_of_random_ground(side);
        let scales: Vec<f64> = (0..side * side)
            .map(|cell| 0.1f64.powf((cell as f64 * 0.7).sin().abs()))
            .collect();
        matrix.scale_columns(&scales);
        let known = vec![1.0; side * side];
        let mut right_side = vec![0.0; known.len()];
        matrix.write_product(&known, &mut right_side);
        let solution = solve(&matrix, &right_side, 1e-6);
        let mut residual = vec![0.0; known.len()];
        matrix.write_residual(&right_side, &solution, &mut residual);
        let share = (dot(&residual, &residual) / dot(&right_side, &right_side)).sqrt();
        // it was 2e-3 with the same direction over and over
        assert!(share < 3e-4, "{share}");
    }

    #[test]
    fn rows_around_one_large_group_join_it_on_one_level() {
        let leaves = 3000;
        let hub = SparseMatrix {
            diagonal: [vec![leaves as f64 + 1.0], vec![1.01; leaves]].concat(),
            row_starts: (0..=leaves as u32 + 1)
                .map(|row| match row {
                    0 => 0,
                    row => leaves as u32 + row - 1,
                })
                .collect(),
            columns: [(1..=leaves as u32).collect(), vec![0; leaves]].concat(),
            values: vec![-1.0; 2 * leaves],
        };
        let multigrid = Multigrid::of(&hub);
        assert_eq!(multigrid.coarser.len(), 1);
    }

    #[test]
    fn a_long_chain_of_one_way_flow_is_solved() {
        let cells = 2000;
        let mut matrix = SparseMatrix {
            diagonal: vec![1.0; cells],
            row_starts: vec![0],
            columns: Vec::new(),
            values: Vec::new(),
        };
        for cell in 0..cells {
            if cell > 0 {
                matrix.columns.push(cell as u32 - 1);
                matrix.values.push(-0.9);
            }
            if cell + 1 < cells {
                matrix.columns.push(cell as u32 + 1);
                matrix.values.push(if cell == 0 { -0.5 } else { 0.0 });
            }
            matrix.row_starts.push(matrix.columns.len() as u32);
        }
        let solution = solve(&matrix, &vec![1.0; cells], 1e-9);
        let mut residual = vec![0.0; cells];
        matrix.write_residual(&vec![1.0; cells], &solution, &mut residual);
        let highest = residual.iter().copied().map(f64::abs).fold(0.0, f64::max);
        assert!(highest < 1e-6, "{highest}");
    }
}
