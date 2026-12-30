use crate::Error;

// saaty 1980, the mean consistency index of random comparisons of 1 to 10 things
const RANDOM_INDEX: [f64; 10] = [0.0, 0.0, 0.58, 0.90, 1.12, 1.24, 1.32, 1.41, 1.45, 1.49];

pub const MOST_COMPARED: usize = RANDOM_INDEX.len();

#[derive(Debug, Clone, PartialEq)]
pub struct PairwiseWeights {
    pub weights: Vec<f64>,
    pub consistency_ratio: f64,
    pub row_and_column_of_least_consistent: Option<(usize, usize)>,
}

fn check_comparisons(importance: &[Vec<f64>]) -> Result<(), Error> {
    let count = importance.len();
    if !(2..=MOST_COMPARED).contains(&count) {
        return Err(Error::InvalidInput(format!(
            "pairwise weights compare 2 to {MOST_COMPARED} things, not {count}"
        )));
    }
    if importance.iter().any(|row| row.len() != count) {
        return Err(Error::InvalidInput(
            "pairwise weights need a square table of comparisons".into(),
        ));
    }
    for row in 0..count {
        for column in 0..count {
            let (value, reverse) = (importance[row][column], importance[column][row]);
            let is_reciprocal = value.is_finite() && (value * reverse - 1.0).abs() < 1e-9;
            if !(value > 0.0 && is_reciprocal) {
                return Err(Error::InvalidInput(format!(
                    "{value} in row {row}, column {column} is not 1 over {reverse} in row {column}, column {row}"
                )));
            }
        }
    }
    Ok(())
}

pub fn pairwise_weights(importance: &[Vec<f64>]) -> Result<PairwiseWeights, Error> {
    const MOST_STEPS: usize = 10_000;
    const SMALLEST_CHANGE: f64 = 1e-15;
    check_comparisons(importance)?;
    let count = importance.len();
    let mut weights = vec![1.0 / count as f64; count];
    let mut largest_eigenvalue = count as f64;
    for _ in 0..MOST_STEPS {
        let products: Vec<f64> = importance
            .iter()
            .map(|row| {
                row.iter()
                    .zip(&weights)
                    .map(|(value, weight)| value * weight)
                    .sum()
            })
            .collect();
        largest_eigenvalue = products.iter().sum();
        let next: Vec<f64> = products
            .iter()
            .map(|product| product / largest_eigenvalue)
            .collect();
        let changes = next
            .iter()
            .zip(&weights)
            .map(|(new, old)| (new - old).abs());
        let change = changes.fold(0.0, f64::max);
        weights = next;
        if change <= SMALLEST_CHANGE {
            break;
        }
    }
    let consistency_index = (largest_eigenvalue - count as f64) / (count - 1) as f64;
    let consistency_ratio = match count {
        2 => 0.0,
        _ => (consistency_index / RANDOM_INDEX[count - 1]).max(0.0),
    };
    let misfit = |&(row, column): &(usize, usize)| {
        (importance[row][column] * weights[column] / weights[row])
            .ln()
            .abs()
    };
    // three comparisons are all as far from the eigenvector, whatever their values
    const FEWEST_WITH_A_WORST: usize = 4;
    let row_and_column_of_least_consistent = (0..count)
        .flat_map(|row| (row + 1..count).map(move |column| (row, column)))
        .filter(|_| count >= FEWEST_WITH_A_WORST)
        .max_by(|one, other| misfit(one).total_cmp(&misfit(other)));
    Ok(PairwiseWeights {
        weights,
        consistency_ratio,
        row_and_column_of_least_consistent,
    })
}

#[cfg(test)]
mod tests {
    use super::*;

    fn table(above_the_diagonal: &[&[f64]]) -> Vec<Vec<f64>> {
        let count = above_the_diagonal.len() + 1;
        let mut importance = vec![vec![1.0; count]; count];
        for (row, values) in above_the_diagonal.iter().enumerate() {
            for (step, value) in values.iter().enumerate() {
                let column = row + 1 + step;
                importance[row][column] = *value;
                importance[column][row] = 1.0 / value;
            }
        }
        importance
    }

    fn assert_close(found: &[f64], expected: &[f64], tolerance: f64) {
        assert_eq!(found.len(), expected.len());
        for (found, expected) in found.iter().zip(expected) {
            assert!((found - expected).abs() < tolerance, "{found} {expected}");
        }
    }

    #[test]
    fn comparisons_that_agree_give_back_their_weights() {
        let found = pairwise_weights(&table(&[&[2.0, 6.0], &[3.0]])).unwrap();
        assert_close(&found.weights, &[0.6, 0.3, 0.1], 1e-12);
        assert!(found.consistency_ratio < 1e-9);
    }

    #[test]
    fn a_contradiction_among_three_has_the_ratio_of_its_cubic() {
        // a over b 3 times, b over c 3 times, c over a 3 times: the weights are equal and the eigenvalue is 1 + 3 + 1/3
        let circle = pairwise_weights(&table(&[&[3.0, 1.0 / 3.0], &[3.0]])).unwrap();
        assert_close(&circle.weights, &[1.0 / 3.0; 3], 1e-12);
        assert_close(
            &[circle.consistency_ratio],
            &[(4.0 / 3.0) / 2.0 / 0.58],
            1e-9,
        );
        assert_eq!(circle.row_and_column_of_least_consistent, None);
    }

    #[test]
    fn the_drinks_of_saaty_have_his_weights() {
        // saaty 2008, decision making with the analytic hierarchy process, the drinks of the united states
        let drinks = table(&[
            &[9.0, 5.0, 2.0, 1.0, 1.0, 1.0 / 2.0],
            &[1.0 / 3.0, 1.0 / 9.0, 1.0 / 9.0, 1.0 / 9.0, 1.0 / 9.0],
            &[1.0 / 3.0, 1.0 / 4.0, 1.0 / 3.0, 1.0 / 9.0],
            &[1.0 / 2.0, 1.0, 1.0 / 3.0],
            &[2.0, 1.0 / 2.0],
            &[1.0 / 3.0],
        ]);
        let found = pairwise_weights(&drinks).unwrap();
        let printed = [0.177, 0.019, 0.042, 0.116, 0.190, 0.129, 0.327];
        assert_close(&found.weights, &printed, 0.0006);
        assert_close(&[found.consistency_ratio], &[0.022], 0.0006);
    }

    #[test]
    fn the_comparison_that_was_mistyped_is_found() {
        // weights 0.5, 0.25, 0.15, 0.1 with the first over the last typed as 1/5 and not 5
        let mistyped = table(&[&[2.0, 10.0 / 3.0, 0.2], &[5.0 / 3.0, 2.5], &[1.5]]);
        let found = pairwise_weights(&mistyped).unwrap();
        assert_eq!(found.row_and_column_of_least_consistent, Some((0, 3)));
        assert!(found.consistency_ratio > 0.3);
    }

    #[test]
    fn a_table_that_is_not_reciprocal_is_refused() {
        assert!(pairwise_weights(&[vec![1.0, 2.0], vec![2.0, 1.0]]).is_err());
        assert!(pairwise_weights(&[vec![1.0, 0.0], vec![f64::INFINITY, 1.0]]).is_err());
        assert!(pairwise_weights(&vec![vec![1.0; 11]; 11]).is_err());
    }
}
