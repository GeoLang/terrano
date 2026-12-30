use std::ops::RangeInclusive;

use crate::Raster;
use crate::solar::{CellOnEarth, ClearSky, LitTerrain, SolarCoordinates, SunOfDay, sun_on_cells};

// 13 suns are within 0.3 % of all days of a year on 95 % of the cells in the alps, and within 0.6 % for a winter
pub const MOST_SUNS_OF_A_PERIOD: usize = 13;

fn suns_of_period(days: RangeInclusive<i64>, longitude_degrees: f64) -> Vec<SunOfDay> {
    let of_days: Vec<SolarCoordinates> = days
        .map(|day| SolarCoordinates::at_noon(day, longitude_degrees))
        .collect();
    if of_days.len() <= MOST_SUNS_OF_A_PERIOD {
        return of_days.iter().map(SunOfDay::of).collect();
    }
    // days with one declination in spring and in autumn have one angle, and a step has as many days in june as in march
    let angle_from_equinox = |sun: &SolarCoordinates| sun.ecliptic_longitude.sin().asin();
    let angles = of_days.iter().map(angle_from_equinox);
    let lowest = angles.clone().fold(f64::INFINITY, f64::min);
    let highest = angles.clone().fold(f64::NEG_INFINITY, f64::max);
    let last_step = MOST_SUNS_OF_A_PERIOD - 1;
    let step = (highest - lowest) / last_step as f64;
    let mut irradiances = [0.0; MOST_SUNS_OF_A_PERIOD];
    for (sun, angle) in of_days.iter().zip(angles) {
        let along = (angle - lowest) / step;
        let before = (along as usize).min(last_step - 1);
        let share_after = along - before as f64;
        let irradiance = sun.irradiance_above_atmosphere();
        irradiances[before] += irradiance * (1.0 - share_after);
        irradiances[before + 1] += irradiance * share_after;
    }
    let sin_obliquity = of_days[0].obliquity.sin();
    let suns = irradiances.into_iter().enumerate();
    suns.map(|(index, irradiance)| {
        let angle = lowest + index as f64 * step;
        SunOfDay::new(sin_obliquity * angle.sin(), irradiance)
    })
    .collect()
}

pub fn solar_energy_of_period<E: Send>(
    dem: &Raster,
    days_since_2000: RangeInclusive<i64>,
    sky: ClearSky,
    place_of: impl Fn(usize, usize) -> Result<CellOnEarth, E> + Sync,
) -> Result<Raster, E> {
    let middle = place_of(dem.height() / 2, dem.width() / 2)?;
    let suns = suns_of_period(days_since_2000, middle.longitude_degrees);
    let lit = LitTerrain::new(dem, sky);
    let [watt_hours] = sun_on_cells(dem, place_of, |cell, place, surface| {
        let of_suns = suns
            .iter()
            .map(|sun| lit.totals_of_day(sun, cell, place, surface).watt_hours);
        [of_suns.sum()]
    })?;
    Ok(watt_hours)
}

#[cfg(test)]
mod tests {
    use std::convert::Infallible;

    use super::*;
    use crate::daily_sun;
    use crate::solar::GroundOffset;

    // days from 1 january 2000 to 1 january and 1 april 2026
    const NEW_YEAR: i64 = 9497;
    const APRIL: i64 = 9587;
    const SKY: ClearSky = ClearSky {
        linke_turbidity: 3.0,
        albedo: 0.2,
    };

    fn place(latitude_degrees: f64) -> CellOnEarth {
        CellOnEarth {
            longitude_degrees: 7.5,
            latitude_degrees,
            to_next_column: GroundOffset {
                east: 10.0,
                north: 0.0,
            },
            to_next_row: GroundOffset {
                east: 0.0,
                north: -10.0,
            },
        }
    }

    // a slope that rises to the west, with a wall in the south of its middle
    fn slope_behind_a_wall() -> Raster {
        const SIDE: usize = 13;
        let heights = (0..SIDE * SIDE)
            .map(|index| match (index / SIDE, index % SIDE) {
                (10 | 11, _) => 36.0,
                (_, column) => (SIDE - column) as f64 * 3.0 - 21.0,
            })
            .collect();
        Raster::from_vec(SIDE, SIDE, heights, 10.0, f64::NAN).unwrap()
    }

    fn energy_of_period(days: RangeInclusive<i64>, latitude: f64) -> f64 {
        let place_of = |_, _| Ok::<_, Infallible>(place(latitude));
        let energy = solar_energy_of_period(&slope_behind_a_wall(), days, SKY, place_of);
        energy.unwrap().get(6, 6).unwrap()
    }

    fn sum_of_days(days: RangeInclusive<i64>, latitude: f64) -> f64 {
        let place_of = |_, _| Ok::<_, Infallible>(place(latitude));
        let dem = slope_behind_a_wall();
        let of_day = |day| daily_sun(&dem, day, SKY, place_of).unwrap();
        let energies = days.map(|day| of_day(day).watt_hours_per_square_metre.get(6, 6));
        energies.map(Option::unwrap).sum()
    }

    #[test]
    fn a_period_has_the_energy_of_all_its_days() {
        for (days, latitude) in [
            (NEW_YEAR..=NEW_YEAR + 364, 46.0),
            (NEW_YEAR..=NEW_YEAR + 364, 70.0),
            (APRIL..=APRIL + 60, -35.0),
            (NEW_YEAR - 40..=NEW_YEAR + 9, 46.0),
        ] {
            let found = energy_of_period(days.clone(), latitude);
            let expected = sum_of_days(days.clone(), latitude);
            // a wall square to noon hides the noon sun from one day to the next, the hardest case for a few suns
            let apart = 100.0 * (found / expected - 1.0);
            assert!(apart.abs() < 2.0, "{days:?} at {latitude}: {apart} %");
        }
    }

    #[test]
    fn a_day_counts_most_for_the_sun_nearest_to_its_declination() {
        // the noon sun rises from 1 to 2.6 degrees in these 14 days, and the last has 2.5 times the energy of the first
        let days = NEW_YEAR..=NEW_YEAR + 13;
        let level = Raster::from_vec(3, 3, vec![0.0; 9], 10.0, f64::NAN).unwrap();
        let place_of = |_, _| Ok::<_, Infallible>(place(66.0));
        let period = solar_energy_of_period(&level, days.clone(), SKY, place_of).unwrap();
        let of_days = days.map(|day| {
            let sun = daily_sun(&level, day, SKY, place_of).unwrap();
            sun.watt_hours_per_square_metre.get(1, 1).unwrap()
        });
        let apart = 100.0 * (period.get(1, 1).unwrap() / of_days.sum::<f64>() - 1.0);
        assert!(apart.abs() < 0.2, "{apart} %");
    }

    #[test]
    fn a_short_period_is_summed_day_by_day() {
        for days in [APRIL..=APRIL, APRIL..=APRIL + 9] {
            let found = energy_of_period(days.clone(), 46.0);
            let expected = sum_of_days(days, 46.0);
            assert!((found / expected - 1.0).abs() < 1e-9);
        }
    }

    #[test]
    fn a_long_period_takes_no_more_suns_than_the_most_and_has_all_days_in_them() {
        let suns = suns_of_period(NEW_YEAR..=NEW_YEAR + 729, 7.5);
        assert_eq!(suns.len(), MOST_SUNS_OF_A_PERIOD);
        // the mean of the squared distance over a year is 1.00014, and the light above the air 1367 W/m2
        let irradiances = suns.iter().map(|sun| sun.irradiance_above_atmosphere);
        let mean = irradiances.sum::<f64>() / 730.0;
        assert!((mean - 1367.2).abs() < 0.5, "{mean}");
    }
}
