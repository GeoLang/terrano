use std::f64::consts::SQRT_2;

pub const FEWEST_VALUES_OF_A_TREND: usize = 5;

#[derive(Debug, Clone, Copy, PartialEq)]
pub struct SeriesTrend {
    // the median slope between all pairs of values, Sen 1968
    pub change_per_time: f64,
    // how often values in random order give a trend as strong, up or down: Mann 1945, Kendall 1975
    pub chance: f64,
}

#[derive(Debug, Clone)]
pub struct TrendTest {
    // by the number of values, then by the number of pairs in the rarer order
    chances: Vec<Vec<f64>>,
}

fn chances_without_ties(most_values: usize) -> Vec<Vec<f64>> {
    let mut of_pairs = vec![1.0];
    let mut chances = vec![vec![1.0], vec![1.0]];
    for values in 2..=most_values {
        let pairs = values * (values - 1) / 2;
        // the newest value has 0 to values - 1 of the others above it, each as likely
        of_pairs = (0..=pairs)
            .map(|above| {
                let first = above.saturating_sub(values - 1);
                let last = above.min(of_pairs.len() - 1);
                of_pairs[first..=last].iter().sum::<f64>() / values as f64
            })
            .collect();
        let mut so_far = 0.0;
        chances.push(
            of_pairs[..=pairs / 2]
                .iter()
                .map(|share| {
                    so_far += share;
                    (2.0 * so_far).min(1.0)
                })
                .collect(),
        );
    }
    chances
}

// Abramowitz and Stegun 1964, 7.1.26, with an error under 1.5e-7
fn normal_chance_beyond(deviations: f64) -> f64 {
    let x = deviations / SQRT_2;
    let t = 1.0 / (1.0 + 0.3275911 * x);
    let factors = [
        1.061405429,
        -1.453152027,
        1.421413741,
        -0.284496736,
        0.254829592,
    ];
    let polynomial = factors.iter().fold(0.0, |sum, factor| (sum + factor) * t);
    polynomial * (-x * x).exp()
}

fn median(values: &mut [f64]) -> f64 {
    let middle = values.len() / 2;
    let is_even = values.len().is_multiple_of(2);
    let (below, &mut upper, _) = values.select_nth_unstable_by(middle, f64::total_cmp);
    match is_even {
        true => (below.iter().copied().fold(f64::NEG_INFINITY, f64::max) + upper) / 2.0,
        false => upper,
    }
}

impl TrendTest {
    pub fn new(most_values: usize) -> TrendTest {
        // above this the normal approximation differs by less than 0.001
        const MOST_COUNTED: usize = 60;
        TrendTest {
            chances: chances_without_ties(most_values.min(MOST_COUNTED)),
        }
    }

    // times rise from one value to the next
    pub fn trend_of(&self, times: &[f64], values: &[f64]) -> Option<SeriesTrend> {
        let count = values.len();
        if count < FEWEST_VALUES_OF_A_TREND {
            return None;
        }
        let mut slopes = Vec::with_capacity(count * (count - 1) / 2);
        let (mut rises, mut falls) = (0usize, 0usize);
        for later in 1..count {
            for earlier in 0..later {
                let change = values[later] - values[earlier];
                rises += usize::from(change > 0.0);
                falls += usize::from(change < 0.0);
                slopes.push(change / (times[later] - times[earlier]));
            }
        }
        let has_ties = rises + falls < slopes.len();
        let chance = match self.chances.get(count) {
            Some(chances) if !has_ties => chances[rises.min(falls)],
            _ => normal_chance(values, rises.abs_diff(falls)),
        };
        Some(SeriesTrend {
            change_per_time: median(&mut slopes),
            chance,
        })
    }
}

fn normal_chance(values: &[f64], more_in_one_order: usize) -> f64 {
    if more_in_one_order == 0 {
        return 1.0;
    }
    let spread = |count: f64| count * (count - 1.0) * (2.0 * count + 5.0);
    let mut sorted = values.to_vec();
    sorted.sort_by(f64::total_cmp);
    let of_ties: f64 = sorted
        .chunk_by(|a, b| a == b)
        .map(|equal| spread(equal.len() as f64))
        .sum();
    let variance = (spread(values.len() as f64) - of_ties) / 18.0;
    normal_chance_beyond((more_in_one_order as f64 - 1.0) / variance.sqrt())
}

pub const FEWEST_VALUES_BEFORE: usize = 5;

#[derive(Debug, Clone, Copy, PartialEq)]
pub struct Departure {
    pub from_the_mean: f64,
    // Peters et al. 2002, Photogrammetric Engineering and Remote Sensing 68, 71-75
    pub in_standard_deviations: f64,
}

pub fn departure_of(value: f64, before: &[f64]) -> Option<Departure> {
    if before.len() < FEWEST_VALUES_BEFORE || before.iter().all(|other| *other == before[0]) {
        return None;
    }
    let count = before.len() as f64;
    let mean = before.iter().sum::<f64>() / count;
    let squares: f64 = before.iter().map(|other| (other - mean).powi(2)).sum();
    let deviation = (squares / (count - 1.0)).sqrt();
    let from_the_mean = value - mean;
    Some(Departure {
        from_the_mean,
        in_standard_deviations: from_the_mean / deviation,
    })
}

#[derive(Debug, Clone, Copy)]
pub struct SeasonLimits {
    pub least_rise: f64,
    pub longest_gap: f64,
}

#[derive(Debug, Clone, Copy, PartialEq)]
pub struct Season {
    pub start: Option<f64>,
    pub peak: f64,
    pub end: Option<f64>,
}

fn without_single_outliers(values: &[f64]) -> Vec<f64> {
    let mut smooth = values.to_vec();
    for (index, three) in values.windows(3).enumerate() {
        let [a, b, c] = [three[0], three[1], three[2]];
        smooth[index + 1] = a.max(b).min(a.min(b).max(c));
    }
    smooth
}

// from the peak outwards, the time at which half of the difference to the lowest value is left
fn half_way(
    mut outwards: impl Iterator<Item = (f64, f64)> + Clone,
    limits: SeasonLimits,
) -> Option<f64> {
    let lowest = outwards
        .clone()
        .map(|(_, value)| value)
        .fold(f64::INFINITY, f64::min);
    let mut inner = outwards.next()?;
    let highest = inner.1;
    if highest - lowest < limits.least_rise {
        return None;
    }
    let half = (highest + lowest) / 2.0;
    for outer in outwards {
        if outer.1 < half {
            let gap = outer.0 - inner.0;
            let share = (inner.1 - half) / (inner.1 - outer.1);
            return (gap.abs() <= limits.longest_gap).then_some(inner.0 + gap * share);
        }
        inner = outer;
    }
    None
}

// the start and end are at half of the rise and of the fall: White et al. 1997, Global Biogeochemical Cycles 11, 217-234
pub fn season_of(times: &[f64], values: &[f64], limits: SeasonLimits) -> Option<Season> {
    let smooth = without_single_outliers(values);
    let peak = (0..values.len()).max_by(|&a, &b| {
        smooth[a]
            .total_cmp(&smooth[b])
            .then(values[a].total_cmp(&values[b]))
    })?;
    if peak == 0 || peak == values.len() - 1 {
        return None;
    }
    let is_near = |a: usize, b: usize| times[b] - times[a] <= limits.longest_gap;
    if !is_near(peak - 1, peak) || !is_near(peak, peak + 1) {
        return None;
    }
    let point = |index: usize| (times[index], smooth[index]);
    let lowest = smooth.iter().copied().fold(f64::INFINITY, f64::min);
    // a series that begins in a green field has a small rise and a large fall, and its season began before it
    let least_rise = limits.least_rise.max((smooth[peak] - lowest) / 2.0);
    let limits = SeasonLimits {
        least_rise,
        ..limits
    };
    let start = half_way((0..=peak).rev().map(point), limits);
    let end = half_way((peak..values.len()).map(point), limits);
    (start.is_some() || end.is_some()).then_some(Season {
        start,
        peak: times[peak],
        end,
    })
}

#[cfg(test)]
mod tests {
    use super::*;

    fn trend(times: &[f64], values: &[f64]) -> SeriesTrend {
        TrendTest::new(values.len())
            .trend_of(times, values)
            .unwrap()
    }

    #[test]
    fn a_rise_in_every_year_is_as_rare_as_one_order_of_all() {
        let years = [2020.0, 2021.0, 2022.0, 2023.0, 2024.0];
        let rise = trend(&years, &[0.1, 0.2, 0.3, 0.4, 0.5]);
        assert!((rise.change_per_time - 0.1).abs() < 1e-12);
        // 2 of the 120 orders of five values rise or fall throughout
        assert!((rise.chance - 2.0 / 120.0).abs() < 1e-12);
        let fall = trend(&years, &[0.5, 0.4, 0.3, 0.2, 0.1]);
        assert!((fall.change_per_time + 0.1).abs() < 1e-12);
        assert_eq!(fall.chance, rise.chance);
        // one pair in the other order: 1 + 4 of 120 orders on each side
        let one_step_back = trend(&years, &[0.1, 0.3, 0.2, 0.4, 0.5]);
        assert!((one_step_back.chance - 10.0 / 120.0).abs() < 1e-12);
    }

    #[test]
    fn a_trend_uses_the_years_between_two_values_and_not_one_wild_year() {
        // 0.02 a year with years missing, and one year far off
        let years = [2000.0, 2001.0, 2004.0, 2005.0, 2010.0, 2012.0, 2020.0];
        let mut values = years.map(|year| 0.02 * (year - 2000.0));
        assert!((trend(&years, &values).change_per_time - 0.02).abs() < 1e-12);
        values[3] = 5.0;
        let with_one_wild_year = trend(&years, &values).change_per_time;
        assert!(
            (with_one_wild_year - 0.02).abs() < 1e-12,
            "{with_one_wild_year}"
        );
    }

    #[test]
    fn equal_values_are_no_trend_and_ties_widen_the_chance() {
        let years = [1.0, 2.0, 3.0, 4.0, 5.0, 6.0];
        let level = trend(&years, &[0.3; 6]);
        assert_eq!((level.change_per_time, level.chance), (0.0, 1.0));
        // S is 13 and its variance (6 * 5 * 17 - 2 * 2 * 1 * 9) / 18, so z is 12 / 5.1316
        let ties = trend(&years, &[1.0, 1.0, 2.0, 3.0, 3.0, 4.0]);
        assert!((ties.chance - 0.019365).abs() < 1e-5, "{}", ties.chance);
    }

    #[test]
    fn four_values_have_no_trend() {
        let test = TrendTest::new(8);
        assert_eq!(
            test.trend_of(&[1.0, 2.0, 3.0, 4.0], &[1.0, 2.0, 3.0, 4.0]),
            None
        );
    }

    #[test]
    fn a_departure_is_measured_with_the_spread_of_a_sample() {
        // mean 3, and a sum of squares of 10 over 4 is 2.5
        let before = [1.0, 2.0, 3.0, 4.0, 5.0];
        let departure = departure_of(6.0, &before).unwrap();
        assert!((departure.from_the_mean - 3.0).abs() < 1e-12);
        assert!((departure.in_standard_deviations - 3.0 / 2.5f64.sqrt()).abs() < 1e-12);
        assert_eq!(departure_of(6.0, &before[..4]), None);
        // years without any spread give no measure of what is unusual
        assert_eq!(departure_of(6.0, &[2.0; 5]), None);
    }

    const LIMITS: SeasonLimits = SeasonLimits {
        least_rise: 0.1,
        longest_gap: 45.0,
    };

    #[test]
    fn a_season_starts_and_ends_half_way_between_the_images() {
        // the rise from 0.2 to 0.8 is half done at 0.5, and the fall from 0.8 to 0.4 at 0.6
        let days = [10.0, 40.0, 70.0, 80.0, 100.0, 130.0, 160.0];
        let values = [0.2, 0.2, 0.8, 0.8, 0.8, 0.5, 0.4];
        let season = season_of(&days, &values, LIMITS).unwrap();
        assert!((season.start.unwrap() - 55.0).abs() < 1e-9);
        assert!((season.end.unwrap() - 120.0).abs() < 1e-9);
        assert!([70.0, 80.0, 100.0].contains(&season.peak));
    }

    #[test]
    fn one_bright_image_far_from_the_peak_changes_no_dates() {
        let days: Vec<f64> = (0..11).map(|step| f64::from(step) * 10.0).collect();
        let clean = [0.2, 0.2, 0.3, 0.5, 0.7, 0.8, 0.7, 0.5, 0.3, 0.2, 0.2];
        let expected = season_of(&days, &clean, LIMITS).unwrap();
        // the median of three lowers the peak from 0.8 to 0.7, so half is at 0.45
        assert!((expected.start.unwrap() - 27.5).abs() < 1e-9);
        assert_eq!(expected.peak, 50.0);
        assert!((expected.end.unwrap() - 72.5).abs() < 1e-9);
        let mut spoiled = clean;
        spoiled[9] = 0.95;
        let season = season_of(&days, &spoiled, LIMITS).unwrap();
        assert_eq!((season.start, season.peak), (expected.start, expected.peak));
    }

    #[test]
    fn a_season_that_is_cut_off_or_hidden_has_no_date_there() {
        let days = [0.0, 10.0, 20.0, 30.0, 40.0, 50.0];
        // green from the first image on
        let season = season_of(&days, &[0.7, 0.8, 0.8, 0.6, 0.3, 0.2], LIMITS).unwrap();
        assert_eq!(season.start, None);
        assert!(season.end.is_some());
        // still rising at the last image
        assert_eq!(
            season_of(&days, &[0.1, 0.2, 0.3, 0.5, 0.7, 0.8], LIMITS),
            None
        );
        // evergreen
        assert_eq!(
            season_of(&days, &[0.8, 0.82, 0.84, 0.85, 0.83, 0.8], LIMITS),
            None
        );
        // the rise falls into 60 days without an image
        let late = [0.0, 60.0, 70.0, 80.0, 90.0, 100.0];
        let season = season_of(&late, &[0.2, 0.7, 0.8, 0.8, 0.3, 0.2], LIMITS).unwrap();
        assert_eq!(season.start, None);
        assert!(season.end.is_some());
        assert_eq!(season_of(&[], &[], LIMITS), None);
    }
}
