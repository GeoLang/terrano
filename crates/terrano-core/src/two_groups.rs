use crate::Error;

const BINS: usize = 256;
// with fewer, noise alone makes dips to half a peak
pub const FEWEST_CELLS_OF_A_PEAK: u64 = 64;

#[derive(Debug, Clone, Copy, PartialEq)]
pub struct GroupOfValues {
    pub count: u64,
    pub mean: f64,
}

#[derive(Debug, Clone, Copy, PartialEq)]
pub struct TwoGroups {
    // the lowest value of the high group
    pub threshold: f64,
    // the share of the variance that is between the groups, 0 to 1
    pub separability: f64,
    pub low: GroupOfValues,
    pub high: GroupOfValues,
}

#[derive(Debug, Clone, Copy, PartialEq)]
pub struct WaterAndLand {
    pub groups: TwoGroups,
    // splits the wet cells once more, where they have two groups themselves
    pub second_threshold: Option<f64>,
}

#[derive(Debug, Clone, Copy, PartialEq)]
pub enum NoWaterFound {
    OneGroup,
    WetterGroupIsDry { threshold: f64 },
}

#[derive(Debug, Clone)]
pub struct Histogram {
    lowest: f64,
    bin_width: f64,
    counts: Vec<u64>,
}

struct Split {
    first_high_bin: usize,
    groups: TwoGroups,
    has_two_peaks: bool,
}

impl Histogram {
    pub fn new(lowest: f64, highest: f64) -> Result<Histogram, Error> {
        let bin_width = (highest - lowest) / BINS as f64;
        if !(bin_width.is_finite() && bin_width > 0.0) {
            return Err(Error::InvalidInput(format!(
                "a histogram from {lowest} to {highest} has no range of values"
            )));
        }
        Ok(Histogram {
            lowest,
            bin_width,
            counts: vec![0; BINS],
        })
    }

    pub fn add(&mut self, value: f64) {
        let bin = ((value - self.lowest) / self.bin_width) as usize;
        self.counts[bin.min(BINS - 1)] += 1;
    }

    fn total(&self) -> u64 {
        self.counts.iter().sum()
    }

    fn bins_between_steps(&self) -> usize {
        // values in steps, such as whole numbers, leave empty bins that are no gap between two groups
        let occupied: Vec<usize> = (0..BINS).filter(|bin| self.counts[*bin] > 0).collect();
        let mut distances: Vec<usize> = occupied.windows(2).map(|bins| bins[1] - bins[0]).collect();
        distances.sort_unstable();
        // gaps between two groups are the largest distance
        distances.pop();
        distances.get(distances.len() / 2).copied().unwrap_or(1)
    }

    fn split_from(&self, first_bin: usize) -> Option<Split> {
        // Otsu 1979, A threshold selection method from gray-level histograms, IEEE Transactions on Systems, Man, and Cybernetics 9, 62-66
        let counts = &self.counts[first_bin..];
        let middle =
            |index: usize| self.lowest + ((first_bin + index) as f64 + 0.5) * self.bin_width;
        let count: u64 = counts.iter().sum();
        let sum: f64 = (counts.iter().enumerate())
            .map(|(index, &cells)| cells as f64 * middle(index))
            .sum();
        let mean = sum / count as f64;
        let variance = (counts.iter().enumerate())
            .map(|(index, &cells)| cells as f64 * (middle(index) - mean).powi(2))
            .sum::<f64>()
            / count as f64;

        let (mut low_count, mut low_deviations) = (0, 0.0);
        let mut largest_between = 0.0;
        // Otsu's variance between the groups is the same for all thresholds in an empty gap
        let mut best = None;
        for (index, &cells) in counts.iter().enumerate() {
            if cells == 0 {
                if let Some((_, last)) = &mut best
                    && *last + 1 == index
                {
                    *last = index;
                }
                continue;
            }
            low_count += cells;
            low_deviations += cells as f64 * (middle(index) - mean);
            if low_count == count {
                break;
            }
            let share = low_count as f64 / count as f64;
            let between = (low_deviations / count as f64).powi(2) / (share * (1.0 - share));
            if between > largest_between {
                largest_between = between;
                best = Some((index, index));
            }
        }
        let (first, last) = best?;
        let low = &counts[..=first];
        let high = &counts[last + 1..];
        let group = |counts: &[u64], offset: usize| {
            let cells: u64 = counts.iter().sum();
            let sum: f64 = (counts.iter().enumerate())
                .map(|(index, &cells)| cells as f64 * middle(offset + index))
                .sum();
            GroupOfValues {
                count: cells,
                mean: sum / cells as f64,
            }
        };
        let first_high_bin = first_bin + (first + last) / 2 + 1;
        Some(Split {
            first_high_bin,
            groups: TwoGroups {
                threshold: self.lowest + first_high_bin as f64 * self.bin_width,
                separability: largest_between / variance,
                low: group(low, 0),
                high: group(high, last + 1),
            },
            has_two_peaks: has_two_peaks(counts, first, self.bins_between_steps()),
        })
    }

    pub fn two_groups(&self) -> Option<TwoGroups> {
        let split = self.split_from(0)?;
        let fewest = self.fewest_of_a_group();
        let TwoGroups { low, high, .. } = &split.groups;
        (split.has_two_peaks && low.count.min(high.count) >= fewest).then_some(split.groups)
    }

    fn fewest_of_a_group(&self) -> u64 {
        // 350 cells of snow in 900000 without water formed a peak in a water index
        self.total().div_ceil(1000)
    }

    pub fn water_and_land(&self) -> Result<WaterAndLand, NoWaterFound> {
        // for a normalized difference of green and infrared, which is above 0 on open water (McFeeters 1996)
        let fewest = self.fewest_of_a_group();
        let mut found: Option<TwoGroups> = None;
        let mut second_threshold = None;
        let mut first_bin = 0;
        // Otsu's threshold is inside the land where little of an image is water, and the values above it have a larger share of water
        while let Some(split) = self.split_from(first_bin) {
            let has_two_groups = split.has_two_peaks && split.groups.high.count >= fewest;
            if split.groups.low.mean >= 0.0 {
                let is_found = found.is_some();
                second_threshold = (has_two_groups && is_found).then_some(split.groups.threshold);
                break;
            }
            if has_two_groups {
                found = Some(split.groups);
            }
            first_bin = split.first_high_bin;
        }
        let groups = found.ok_or(NoWaterFound::OneGroup)?;
        if groups.high.mean <= 0.0 {
            return Err(NoWaterFound::WetterGroupIsDry {
                threshold: groups.threshold,
            });
        }
        Ok(WaterAndLand {
            groups,
            second_threshold,
        })
    }
}

fn smoothed(counts: &[u64], bins_beside: usize) -> Vec<u64> {
    (0..counts.len())
        .map(|bin| {
            let last = (bin + bins_beside).min(counts.len() - 1);
            counts[bin.saturating_sub(bins_beside)..=last].iter().sum()
        })
        .collect()
}

fn has_two_peaks(counts: &[u64], last_low_bin: usize, bins_between_steps: usize) -> bool {
    let bins_beside = 2 * bins_between_steps;
    // smoothing across the threshold makes a high bin beside it a peak on both sides
    let peak_of = |counts: &[u64]| {
        let peak = smoothed(counts, bins_beside).into_iter().enumerate();
        peak.max_by_key(|(_, cells)| *cells)
            .expect("both groups have a bin")
    };
    let (low, high) = counts.split_at(last_low_bin + 1);
    let (low_bin, low_peak) = peak_of(low);
    let (high_bin, high_peak) = peak_of(high);
    let lower_peak = low_peak.min(high_peak);
    let between = &smoothed(counts, bins_beside)[low_bin..=low.len() + high_bin];
    let valley = between.iter().min().expect("it has the bins of both peaks");
    lower_peak >= FEWEST_CELLS_OF_A_PEAK && 2 * valley <= lower_peak
}

#[cfg(test)]
mod tests {
    use super::*;

    struct Hill {
        middle: f64,
        half_width: f64,
        side: usize,
    }

    fn index_of(hills: &[Hill]) -> Histogram {
        // a triangular distribution of side * side values
        let mut histogram = Histogram::new(-1.0, 1.0).unwrap();
        for hill in hills {
            for index in 0..hill.side * hill.side {
                let steps = (index / hill.side + index % hill.side) as f64;
                let offset = steps / (hill.side - 1) as f64 - 1.0;
                histogram.add(hill.middle + hill.half_width * offset);
            }
        }
        histogram
    }

    const PLANTS: Hill = Hill {
        middle: -0.7,
        half_width: 0.15,
        side: 300,
    };
    const BARE_GROUND: Hill = Hill {
        middle: -0.25,
        half_width: 0.15,
        side: 200,
    };
    const WATER: Hill = Hill {
        middle: 0.6,
        half_width: 0.2,
        side: 100,
    };

    #[test]
    fn the_threshold_has_the_largest_variance_between_the_groups() {
        let mut histogram = Histogram::new(0.0, 256.0).unwrap();
        for (value, count) in [(1.5, 600), (2.5, 200), (9.5, 200)] {
            (0..count).for_each(|_| histogram.add(value));
        }
        let groups = histogram.two_groups().unwrap();
        // the middle of the empty bins from 3 to 9
        assert_eq!(groups.threshold, 6.0);
        assert_eq!((groups.low.count, groups.high.count), (800, 200));
        assert!((groups.low.mean - 1.75).abs() < 1e-12);
        assert!((groups.high.mean - 9.5).abs() < 1e-12);
        // 0.8 * 0.2 * 7.75^2 of 0.6 * 1.8^2 + 0.2 * 0.8^2 + 0.2 * 6.2^2
        assert!((groups.separability - 9.61 / 9.76).abs() < 1e-12);
    }

    #[test]
    fn one_hill_and_even_values_have_no_two_groups() {
        assert_eq!(index_of(&[PLANTS]).two_groups(), None);
        let mut even = Histogram::new(0.0, 1.0).unwrap();
        (0..256_000).for_each(|index| even.add(f64::from(index) / 256_000.0));
        assert_eq!(even.two_groups(), None);
        let mut in_steps = Histogram::new(0.0, 10.0).unwrap();
        (0..11_000).for_each(|index| in_steps.add(f64::from(index % 11)));
        assert_eq!(in_steps.two_groups(), None);
        let mut one_value = Histogram::new(0.0, 1.0).unwrap();
        (0..1000).for_each(|_| one_value.add(0.5));
        assert_eq!(one_value.two_groups(), None);
    }

    #[test]
    fn water_is_split_from_bare_ground_and_not_with_it_from_plants() {
        let water = Hill { side: 60, ..WATER };
        let index = index_of(&[PLANTS, BARE_GROUND, water]);
        assert!(index.two_groups().unwrap().threshold < -0.3);
        let found = index.water_and_land().unwrap();
        assert!((-0.1..0.4).contains(&found.groups.threshold));
        assert_eq!(found.groups.high.count, 3600);
        assert_eq!(found.second_threshold, None);
    }

    #[test]
    fn a_small_lake_is_found_beside_much_land() {
        let lake = Hill { side: 25, ..WATER };
        let index = index_of(&[PLANTS, lake]);
        assert_eq!(index.water_and_land().unwrap().groups.high.count, 625);
    }

    #[test]
    fn an_index_without_water_is_refused() {
        let without = |hills: &[Hill]| index_of(hills).water_and_land().unwrap_err();
        assert_eq!(without(&[PLANTS]), NoWaterFound::OneGroup);
        assert_eq!(without(&[WATER]), NoWaterFound::OneGroup);
        let NoWaterFound::WetterGroupIsDry { threshold } = without(&[PLANTS, BARE_GROUND]) else {
            panic!("two groups were found");
        };
        assert!((-0.6..-0.35).contains(&threshold), "{threshold}");
    }

    #[test]
    fn water_on_too_few_cells_is_refused() {
        let pond_of = |side| Hill {
            half_width: 0.005,
            side,
            ..WATER
        };
        // 81 of 90081 cells are under one in a thousand
        let much_land = index_of(&[PLANTS, pond_of(9)]).water_and_land();
        assert_eq!(much_land, Err(NoWaterFound::OneGroup));
        let little_land = Hill {
            side: 100,
            ..PLANTS
        };
        let few_cells = index_of(&[little_land, pond_of(7)]).water_and_land();
        assert_eq!(few_cells, Err(NoWaterFound::OneGroup));
        let little_land = Hill {
            side: 100,
            ..PLANTS
        };
        let found = index_of(&[little_land, pond_of(9)]).water_and_land();
        assert_eq!(found.unwrap().groups.high.count, 81);
    }

    #[test]
    fn snow_beside_water_gives_a_second_threshold() {
        let snow = Hill {
            middle: 0.1,
            half_width: 0.08,
            side: 100,
        };
        let found = index_of(&[PLANTS, snow, WATER]).water_and_land().unwrap();
        assert!((-0.5..0.0).contains(&found.groups.threshold));
        assert!((0.18..0.4).contains(&found.second_threshold.unwrap()));
    }
}
