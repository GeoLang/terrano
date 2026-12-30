//! Gap filling: cells without a value on one date, from the dates around it.

use std::borrow::Borrow;

use crate::{Error, Raster};

#[derive(Debug, Clone)]
struct NearestClear {
    days: Vec<f64>,
    bands: Vec<Vec<f64>>,
}

impl NearestClear {
    fn new(cells: usize, band_count: usize) -> Self {
        NearestClear {
            days: vec![f64::INFINITY; cells],
            bands: vec![vec![f64::NAN; cells]; band_count],
        }
    }
}

#[derive(Debug, Clone)]
pub struct GapFill {
    width: usize,
    height: usize,
    cell_size: f64,
    longest_gap_days: f64,
    before: NearestClear,
    after: NearestClear,
}

#[derive(Debug, Clone)]
pub struct GapFilled {
    pub bands: Vec<Raster>,
    pub days_to_nearest_clear: Raster,
}

impl GapFill {
    pub fn new(
        width: usize,
        height: usize,
        cell_size: f64,
        band_count: usize,
        longest_gap_days: f64,
    ) -> Self {
        GapFill {
            width,
            height,
            cell_size,
            longest_gap_days,
            before: NearestClear::new(width * height, band_count),
            after: NearestClear::new(width * height, band_count),
        }
    }

    pub fn add_date<R: Borrow<Raster>>(
        &mut self,
        bands: &[R],
        days_after_filled_date: f64,
    ) -> Result<(), Error> {
        if bands.len() != self.before.bands.len() {
            return Err(Error::DimensionMismatch {
                expected: self.before.bands.len(),
                got: bands.len(),
            });
        }
        let bands: Vec<&Raster> = bands.iter().map(Borrow::borrow).collect();
        for band in &bands {
            if (band.width(), band.height()) != (self.width, self.height) {
                return Err(Error::InvalidInput(format!(
                    "a date of {}x{} cells cannot fill gaps of a {}x{} raster",
                    band.width(),
                    band.height(),
                    self.width,
                    self.height
                )));
            }
        }
        let days = days_after_filled_date.abs();
        let mut sides = Vec::with_capacity(2);
        if days_after_filled_date <= 0.0 {
            sides.push(&mut self.before);
        }
        if days_after_filled_date >= 0.0 {
            sides.push(&mut self.after);
        }
        for cell in 0..self.width * self.height {
            let clear = bands.iter().all(|band| {
                let value = band.data()[cell];
                value.is_finite() && value != band.nodata
            });
            if !clear {
                continue;
            }
            for side in &mut sides {
                if days < side.days[cell] {
                    side.days[cell] = days;
                    for (nearest, band) in side.bands.iter_mut().zip(&bands) {
                        nearest[cell] = band.data()[cell];
                    }
                }
            }
        }
        Ok(())
    }

    pub fn is_settled_from(&self, days: f64) -> bool {
        self.before
            .days
            .iter()
            .zip(&self.after.days)
            .all(|(before, after)| {
                before.max(*after) <= days
                    || before.min(days) + after.min(days) > self.longest_gap_days
            })
    }

    pub fn finish(self) -> GapFilled {
        let raster = |data| {
            Raster::from_vec(self.width, self.height, data, self.cell_size, f64::NAN)
                .expect("one value per cell")
        };
        let gaps: Vec<(f64, f64)> = self
            .before
            .days
            .iter()
            .copied()
            .zip(self.after.days.iter().copied())
            .collect();
        let bands = self
            .before
            .bands
            .iter()
            .zip(&self.after.bands)
            .map(|(before, after)| {
                let cells = before.iter().zip(after).zip(&gaps);
                raster(
                    cells
                        .map(|((before, after), (days_before, days_after))| {
                            let gap = days_before + days_after;
                            if gap > self.longest_gap_days {
                                f64::NAN
                            } else if gap == 0.0 {
                                *before
                            } else {
                                before + (after - before) * (days_before / gap)
                            }
                        })
                        .collect(),
                )
            })
            .collect();
        let days_to_nearest_clear = raster(
            gaps.iter()
                .map(|(days_before, days_after)| {
                    if days_before + days_after > self.longest_gap_days {
                        f64::NAN
                    } else {
                        days_before.min(*days_after)
                    }
                })
                .collect(),
        );
        GapFilled {
            bands,
            days_to_nearest_clear,
        }
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    fn make_raster(data: Vec<f64>) -> Raster {
        let n = data.len();
        Raster::from_vec(n, 1, data, 1.0, -9999.0).unwrap()
    }

    fn filled_from(dates: &[(f64, Vec<Raster>)], longest_gap_days: f64) -> GapFilled {
        let first = &dates[0].1;
        let mut fill = GapFill::new(first[0].width(), 1, 1.0, first.len(), longest_gap_days);
        for (days, bands) in dates {
            fill.add_date(bands, *days).unwrap();
        }
        fill.finish()
    }

    fn assert_cells(got: &Raster, want: &[Option<f64>]) {
        assert_eq!(got.data().len(), want.len());
        for (cell, (got, want)) in got.data().iter().zip(want).enumerate() {
            match want {
                Some(want) => assert!((got - want).abs() < 1e-12, "cell {cell}: {got}, {want}"),
                None => assert!(got.is_nan(), "cell {cell}: {got}, want nodata"),
            }
        }
    }

    const CLOUD: f64 = -9999.0;

    #[test]
    fn a_gap_is_weighted_by_the_days_to_the_nearest_clear_dates() {
        // cells: clear on the date, cloudy on it, cloudy three days before too, no clear date before, none after
        let dates = [
            (-3.0, vec![make_raster(vec![1.0, 100.0, CLOUD, CLOUD, 7.0])]),
            (4.0, vec![make_raster(vec![2.0, 900.0, 900.0, 8.0, CLOUD])]),
            (-8.0, vec![make_raster(vec![3.0, 0.0, 20.0, CLOUD, 7.0])]),
            (
                0.0,
                vec![make_raster(vec![50.0, CLOUD, CLOUD, CLOUD, CLOUD])],
            ),
            (1.0, vec![make_raster(vec![4.0, 200.0, 200.0, 9.0, CLOUD])]),
        ];
        let filled = filled_from(&dates, 30.0);
        assert_cells(
            &filled.bands[0],
            &[Some(50.0), Some(175.0), Some(180.0), None, None],
        );
        assert_cells(
            &filled.days_to_nearest_clear,
            &[Some(0.0), Some(1.0), Some(1.0), None, None],
        );
    }

    #[test]
    fn a_gap_longer_than_the_longest_stays_nodata() {
        let dates = [
            (-4.0, vec![make_raster(vec![10.0, CLOUD])]),
            (-5.0, vec![make_raster(vec![CLOUD, 10.0])]),
            (6.0, vec![make_raster(vec![20.0, 20.0])]),
        ];
        let filled = filled_from(&dates, 10.0);
        assert_cells(&filled.bands[0], &[Some(14.0), None]);
        assert_cells(&filled.days_to_nearest_clear, &[Some(4.0), None]);
    }

    #[test]
    fn the_first_of_two_layers_of_one_day_is_kept() {
        let dates = [
            (-2.0, vec![make_raster(vec![100.0, CLOUD])]),
            (-2.0, vec![make_raster(vec![900.0, 300.0])]),
            (2.0, vec![make_raster(vec![200.0, 200.0])]),
            (2.0, vec![make_raster(vec![800.0, 800.0])]),
        ];
        let filled = filled_from(&dates, 10.0);
        assert_cells(&filled.bands[0], &[Some(150.0), Some(250.0)]);
    }

    #[test]
    fn every_band_of_a_filled_cell_comes_from_the_same_dates() {
        let dates = [
            (
                -1.0,
                vec![make_raster(vec![10.0]), make_raster(vec![CLOUD])],
            ),
            (-3.0, vec![make_raster(vec![40.0]), make_raster(vec![4.0])]),
            (1.0, vec![make_raster(vec![80.0]), make_raster(vec![8.0])]),
        ];
        let filled = filled_from(&dates, 30.0);
        assert_cells(&filled.bands[0], &[Some(70.0)]);
        assert_cells(&filled.bands[1], &[Some(7.0)]);
    }

    #[test]
    fn dates_further_off_are_needed_until_every_gap_is_closed_or_too_long() {
        let mut fill = GapFill::new(2, 1, 1.0, 1, 10.0);
        assert!(!fill.is_settled_from(5.0));
        assert!(fill.is_settled_from(6.0));
        fill.add_date(&[make_raster(vec![1.0, 1.0])], -3.0).unwrap();
        fill.add_date(&[make_raster(vec![1.0, CLOUD])], 4.0)
            .unwrap();
        assert!(!fill.is_settled_from(7.0));
        assert!(fill.is_settled_from(8.0));
        fill.add_date(&[make_raster(vec![CLOUD, 1.0])], 5.0)
            .unwrap();
        assert!(fill.is_settled_from(5.0));
    }

    #[test]
    fn a_date_of_another_size_or_band_count_cannot_fill_gaps() {
        let mut fill = GapFill::new(2, 1, 1.0, 1, 10.0);
        assert!(fill.add_date(&[make_raster(vec![1.0])], 1.0).is_err());
        let two_bands = [make_raster(vec![1.0, 1.0]), make_raster(vec![1.0, 1.0])];
        assert!(fill.add_date(&two_bands, 1.0).is_err());
    }
}
