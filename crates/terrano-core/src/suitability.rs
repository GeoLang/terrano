use crate::{Error, Raster};
use std::collections::HashSet;

#[derive(Debug, Clone, PartialEq)]
pub enum Scoring {
    StraightLine {
        worst: f64,
        best: f64,
    },
    GoodRange {
        zero_below: f64,
        best_from: f64,
        best_to: f64,
        zero_above: f64,
    },
    Classes(Vec<(f64, f64)>),
}

impl Scoring {
    fn check(&self) -> Result<(), String> {
        match self {
            Scoring::StraightLine { worst, best } => {
                if !(worst.is_finite() && best.is_finite()) {
                    return Err(format!("{worst} and {best} are not two numbers"));
                }
                if worst == best {
                    return Err(format!("{worst} has both the score 0 and the score 1"));
                }
            }
            Scoring::GoodRange {
                zero_below,
                best_from,
                best_to,
                zero_above,
            } => {
                let limits = [*zero_below, *best_from, *best_to, *zero_above];
                let finite = limits.iter().all(|limit| limit.is_finite());
                if !(finite && limits.is_sorted()) {
                    return Err(format!(
                        "the four values of a good range go up, and {limits:?} do not"
                    ));
                }
            }
            Scoring::Classes(scores) => {
                let mut classes = HashSet::new();
                for (class, score) in scores {
                    if !(0.0..=1.0).contains(score) {
                        return Err(format!(
                            "class {class} has the score {score}, and scores go from 0 to 1"
                        ));
                    }
                    if !classes.insert(class.to_bits()) {
                        return Err(format!("class {class} has two scores"));
                    }
                }
            }
        }
        Ok(())
    }

    fn score(&self, value: f64) -> Option<f64> {
        match self {
            Scoring::StraightLine { worst, best } => {
                Some(((value - worst) / (best - worst)).clamp(0.0, 1.0))
            }
            Scoring::GoodRange {
                zero_below,
                best_from,
                best_to,
                zero_above,
            } => Some(if value < *best_from {
                ((value - zero_below) / (best_from - zero_below)).max(0.0)
            } else if value > *best_to {
                ((zero_above - value) / (zero_above - best_to)).max(0.0)
            } else {
                1.0
            }),
            Scoring::Classes(scores) => {
                let (_, score) = scores.iter().find(|(class, _)| *class == value)?;
                Some(*score)
            }
        }
    }
}

#[derive(Debug, Clone, PartialEq)]
pub struct Criterion {
    pub band: usize,
    pub scoring: Scoring,
    pub weight: f64,
}

#[derive(Debug, Clone, Copy, PartialEq)]
pub struct RuledOutValues {
    pub band: usize,
    pub from: f64,
    pub to: f64,
}

pub fn check_criteria(criteria: &[Criterion], ruled_out: &[RuledOutValues]) -> Result<(), Error> {
    if criteria.is_empty() {
        return Err(Error::InvalidInput("no band has a score".into()));
    }
    let mut bands = HashSet::new();
    for Criterion {
        band,
        scoring,
        weight,
    } in criteria
    {
        let refused = |reason: String| Error::InvalidInput(format!("b{band}: {reason}"));
        scoring.check().map_err(refused)?;
        if !(weight.is_finite() && *weight > 0.0) {
            return Err(refused(format!(
                "the weight is {weight}, and it has to be above 0"
            )));
        }
        if !bands.insert(band) {
            return Err(refused("the band has two scores".into()));
        }
    }
    for RuledOutValues { band, from, to } in ruled_out {
        if !(from.is_finite() && to.is_finite() && from <= to) {
            return Err(Error::InvalidInput(format!(
                "b{band}: no value to rule out is between {from} and {to}"
            )));
        }
    }
    Ok(())
}

pub fn suitability(
    bands: &[&Raster],
    criteria: &[Criterion],
    ruled_out: &[RuledOutValues],
) -> Result<Raster, Error> {
    check_criteria(criteria, ruled_out)?;
    let named = criteria.iter().map(|criterion| criterion.band);
    let named = named.chain(ruled_out.iter().map(|values| values.band));
    if let Some(missing) = named.into_iter().find(|band| *band >= bands.len()) {
        return Err(Error::InvalidInput(format!(
            "b{missing} is not one of the {} bands",
            bands.len()
        )));
    }
    let first = bands[0];
    let (width, height) = (first.width(), first.height());
    if bands
        .iter()
        .any(|band| (band.width(), band.height()) != (width, height))
    {
        return Err(Error::IncompatibleRasters);
    }
    let value_at = |band: usize, cell: usize| {
        let value = bands[band].data()[cell];
        (!bands[band].is_nodata(value)).then_some(value)
    };
    let weights: f64 = criteria.iter().map(|criterion| criterion.weight).sum();
    let score_at = |cell: usize| {
        let is_ruled_out_or_unknown = ruled_out.iter().any(|RuledOutValues { band, from, to }| {
            value_at(*band, cell).is_none_or(|value| (*from..=*to).contains(&value))
        });
        if is_ruled_out_or_unknown {
            return None;
        }
        let mut weighted = 0.0;
        for criterion in criteria {
            let score = criterion.scoring.score(value_at(criterion.band, cell)?)?;
            weighted += criterion.weight * score;
        }
        Some(weighted / weights)
    };
    let scores = (0..width * height)
        .map(|cell| score_at(cell).unwrap_or(f64::NAN))
        .collect();
    Raster::from_vec(width, height, scores, first.cell_size, f64::NAN)
}

#[cfg(test)]
mod tests {
    use super::*;

    const NONE: f64 = f64::NAN;

    fn row(values: &[f64]) -> Raster {
        Raster::from_vec(values.len(), 1, values.to_vec(), 10.0, NONE).unwrap()
    }

    fn criterion(band: usize, scoring: Scoring, weight: f64) -> Criterion {
        Criterion {
            band,
            scoring,
            weight,
        }
    }

    fn line(worst: f64, best: f64) -> Scoring {
        Scoring::StraightLine { worst, best }
    }

    fn assert_scores(found: &Raster, expected: &[f64]) {
        for (index, (found, expected)) in found.data().iter().zip(expected).enumerate() {
            let same = found.is_nan() && expected.is_nan() || (found - expected).abs() < 1e-12;
            assert!(same, "cell {index}: {found} {expected}");
        }
    }

    #[test]
    fn each_kind_of_score_goes_from_0_to_1() {
        let values = row(&[-5.0, 0.0, 5.0, 10.0, 20.0, 25.0, 35.0, 50.0]);
        let scored = |scoring| suitability(&[&values], &[criterion(0, scoring, 7.0)], &[]).unwrap();
        assert_scores(
            &scored(line(0.0, 20.0)),
            &[0.0, 0.0, 0.25, 0.5, 1.0, 1.0, 1.0, 1.0],
        );
        assert_scores(
            &scored(line(20.0, 0.0)),
            &[1.0, 1.0, 0.75, 0.5, 0.0, 0.0, 0.0, 0.0],
        );
        let slopes = Scoring::GoodRange {
            zero_below: 0.0,
            best_from: 10.0,
            best_to: 20.0,
            zero_above: 40.0,
        };
        assert_scores(&scored(slopes), &[0.0, 0.0, 0.5, 1.0, 1.0, 0.75, 0.25, 0.0]);
        let edges = Scoring::GoodRange {
            zero_below: 5.0,
            best_from: 5.0,
            best_to: 20.0,
            zero_above: 20.0,
        };
        assert_scores(&scored(edges), &[0.0, 0.0, 1.0, 1.0, 1.0, 0.0, 0.0, 0.0]);
        let classes = Scoring::Classes(vec![(5.0, 0.2), (50.0, 1.0)]);
        let expected = [NONE, NONE, 0.2, NONE, NONE, NONE, NONE, 1.0];
        assert_scores(&scored(classes), &expected);
    }

    #[test]
    fn scores_are_weighted_and_ruled_out_ground_has_none() {
        let slope = row(&[0.0, 10.0, 30.0, 5.0, NONE, 0.0]);
        let distance = row(&[100.0, 0.0, 100.0, 50.0, 100.0, 100.0]);
        let water = row(&[NONE, 0.0, 0.0, 0.0, 0.0, 80.0]);
        let criteria = [
            criterion(0, line(20.0, 0.0), 3.0),
            criterion(1, line(0.0, 100.0), 1.0),
        ];
        let ruled_out = [
            RuledOutValues {
                band: 2,
                from: 80.0,
                to: 80.0,
            },
            RuledOutValues {
                band: 0,
                from: 25.0,
                to: 90.0,
            },
        ];
        let found = suitability(&[&slope, &distance, &water], &criteria, &ruled_out).unwrap();
        assert_scores(&found, &[NONE, 0.375, NONE, 0.6875, NONE, NONE]);
    }

    #[test]
    fn tables_without_a_meaning_are_refused() {
        let band = row(&[1.0]);
        let refused = |criteria: &[Criterion]| {
            let refusal = suitability(&[&band], criteria, &[]).unwrap_err();
            refusal.to_string()
        };
        assert!(refused(&[]).contains("no band has a score"));
        assert!(refused(&[criterion(0, line(3.0, 3.0), 1.0)]).contains("both the score 0"));
        assert!(refused(&[criterion(0, line(3.0, 4.0), 0.0)]).contains("above 0"));
        assert!(refused(&[criterion(4, line(3.0, 4.0), 1.0)]).contains("b4 is not one"));
        let twice = criterion(0, line(3.0, 4.0), 1.0);
        assert!(refused(&[twice.clone(), twice]).contains("two scores"));
        let high = Scoring::Classes(vec![(1.0, 1.5)]);
        assert!(refused(&[criterion(0, high, 1.0)]).contains("from 0 to 1"));
        let falling = Scoring::GoodRange {
            zero_below: 5.0,
            best_from: 4.0,
            best_to: 6.0,
            zero_above: 7.0,
        };
        assert!(refused(&[criterion(0, falling, 1.0)]).contains("go up"));
    }
}
