use std::f64::consts::{PI, TAU};

#[derive(Debug, Clone, Copy, PartialEq)]
pub struct DayAndLatitude {
    // 1 for 1 january
    pub day_of_year: u16,
    pub latitude_degrees: f64,
}

#[derive(Debug, Clone, Copy, PartialEq)]
pub struct DayOfWeather {
    pub highest_celsius: f64,
    pub lowest_celsius: f64,
    pub vapour_pressure_kilopascals: f64,
    // 2 m above the ground
    pub wind_metres_per_second: f64,
    pub solar_megajoules_per_square_metre: f64,
}

// 1 over the latent heat of vaporization at 20 degrees, 2.45 MJ/kg
const MILLIMETRES_PER_MEGAJOULE: f64 = 0.408;

impl DayAndLatitude {
    pub fn extraterrestrial_radiation(self) -> f64 {
        // FAO 56 equations 21 to 25, of the sun above the air in MJ/m2
        const SOLAR_CONSTANT_PER_MINUTE: f64 = 0.0820;
        const MINUTES_OF_A_DAY: f64 = 1440.0;
        let angle_of_year = TAU * f64::from(self.day_of_year) / 365.0;
        let latitude = self.latitude_degrees.to_radians();
        let relative_distance = 1.0 + 0.033 * angle_of_year.cos();
        let declination = 0.409 * (angle_of_year - 1.39).sin();
        // the sun does not set or does not rise past the polar circles
        let sunset = (-latitude.tan() * declination.tan())
            .clamp(-1.0, 1.0)
            .acos();
        let height = sunset * latitude.sin() * declination.sin()
            + latitude.cos() * declination.cos() * sunset.sin();
        // rounding leaves a hair below 0 in the polar night
        (MINUTES_OF_A_DAY / PI * SOLAR_CONSTANT_PER_MINUTE * relative_distance * height).max(0.0)
    }
}

fn saturation_vapour_pressure(celsius: f64) -> f64 {
    // FAO 56 equation 11, in kPa
    0.6108 * (17.27 * celsius / (celsius + 237.3)).exp()
}

pub fn vapour_pressure_of_mean_humidity(
    highest_celsius: f64,
    lowest_celsius: f64,
    relative_humidity_percent: f64,
) -> f64 {
    // FAO 56 equation 19
    relative_humidity_percent / 100.0 * mean_saturation(highest_celsius, lowest_celsius)
}

fn mean_saturation(highest_celsius: f64, lowest_celsius: f64) -> f64 {
    (saturation_vapour_pressure(highest_celsius) + saturation_vapour_pressure(lowest_celsius)) / 2.0
}

impl DayOfWeather {
    fn net_longwave(&self, clear_sky_megajoules: f64) -> f64 {
        const STEFAN_BOLTZMANN: f64 = 4.903e-9;
        let emitted = |celsius: f64| STEFAN_BOLTZMANN * (celsius + 273.16).powi(4);
        // FAO 56 equation 39 takes a ratio of 1 at most, and below 0.3 its cloud factor nears 0
        let share_of_clear_sky =
            (self.solar_megajoules_per_square_metre / clear_sky_megajoules).clamp(0.3, 1.0);
        (emitted(self.highest_celsius) + emitted(self.lowest_celsius)) / 2.0
            * (0.34 - 0.14 * self.vapour_pressure_kilopascals.sqrt())
            * (1.35 * share_of_clear_sky - 0.35)
    }

    pub fn reference_evapotranspiration(
        &self,
        place: DayAndLatitude,
        elevation_metres: f64,
    ) -> f64 {
        // FAO 56 (Allen, Pereira, Raes and Smith 1998, Crop evapotranspiration) equation 6, of a day in mm with no heat stored in the ground
        const ALBEDO_OF_GRASS: f64 = 0.23;
        let mean_celsius = (self.highest_celsius + self.lowest_celsius) / 2.0;
        let clear_sky = (0.75 + 2e-5 * elevation_metres) * place.extraterrestrial_radiation();
        let net_radiation = (1.0 - ALBEDO_OF_GRASS) * self.solar_megajoules_per_square_metre
            - self.net_longwave(clear_sky);
        let kilopascals = 101.3 * ((293.0 - 0.0065 * elevation_metres) / 293.0).powf(5.26);
        let psychrometric = 0.665e-3 * kilopascals;
        let slope =
            4098.0 * saturation_vapour_pressure(mean_celsius) / (mean_celsius + 237.3).powi(2);
        let deficit = mean_saturation(self.highest_celsius, self.lowest_celsius)
            - self.vapour_pressure_kilopascals;
        let wind = self.wind_metres_per_second;
        (MILLIMETRES_PER_MEGAJOULE * slope * net_radiation
            + psychrometric * 900.0 / (mean_celsius + 273.0) * wind * deficit)
            / (slope + psychrometric * (1.0 + 0.34 * wind))
    }
}

pub fn hargreaves_evapotranspiration(
    highest_celsius: f64,
    lowest_celsius: f64,
    place: DayAndLatitude,
) -> f64 {
    // FAO 56 equation 52, of a day in mm from temperatures alone
    let mean_celsius = (highest_celsius + lowest_celsius) / 2.0;
    0.0023
        * (mean_celsius + 17.8)
        * (highest_celsius - lowest_celsius).sqrt()
        * MILLIMETRES_PER_MEGAJOULE
        * place.extraterrestrial_radiation()
}

#[cfg(test)]
mod tests {
    use super::*;

    fn assert_near(value: f64, printed: f64, within: f64) {
        assert!(
            (value - printed).abs() < within,
            "{value}, FAO 56 has {printed}"
        );
    }

    #[test]
    fn radiation_above_the_air_is_that_of_the_worked_examples() {
        // examples 8, 10, 17, 18 and 20
        for (day_of_year, latitude_degrees, printed) in [
            (246, -20.0, 32.2),
            (135, -22.9, 25.1),
            (105, 13.73, 38.06),
            (187, 50.8, 41.09),
            (196, 45.72, 40.55),
        ] {
            let place = DayAndLatitude {
                day_of_year,
                latitude_degrees,
            };
            assert_near(place.extraterrestrial_radiation(), printed, 0.1);
        }
    }

    #[test]
    fn a_polar_night_has_no_radiation_and_a_polar_day_has_much() {
        let radiation = |day_of_year| {
            let place = DayAndLatitude {
                day_of_year,
                latitude_degrees: 80.0,
            };
            place.extraterrestrial_radiation()
        };
        assert_eq!(radiation(355), 0.0);
        assert!(radiation(172) > 40.0);
    }

    #[test]
    fn a_day_in_uccle_has_the_3_88_mm_of_example_18() {
        let place = DayAndLatitude {
            day_of_year: 187,
            latitude_degrees: 50.8,
        };
        let day = DayOfWeather {
            highest_celsius: 21.5,
            lowest_celsius: 12.3,
            vapour_pressure_kilopascals: 1.409,
            wind_metres_per_second: 2.078,
            solar_megajoules_per_square_metre: 22.07,
        };
        assert_near(day.reference_evapotranspiration(place, 100.0), 3.88, 0.02);
    }

    #[test]
    fn height_and_clouds_change_the_water_of_a_day() {
        // FAO 56's equations worked out in python, with the share of clear sky at 0.3 of 0.10 and at 1 of 1.13
        const UCCLE: DayOfWeather = DayOfWeather {
            highest_celsius: 21.5,
            lowest_celsius: 12.3,
            vapour_pressure_kilopascals: 1.409,
            wind_metres_per_second: 2.078,
            solar_megajoules_per_square_metre: 3.0,
        };
        let place = |latitude_degrees| DayAndLatitude {
            day_of_year: 187,
            latitude_degrees,
        };
        let overcast = UCCLE.reference_evapotranspiration(place(50.8), 100.0);
        assert_near(overcast, 1.4903, 1e-3);
        let brighter_than_a_clear_sky = DayOfWeather {
            solar_megajoules_per_square_metre: 35.0,
            ..UCCLE
        };
        let bright = brighter_than_a_clear_sky.reference_evapotranspiration(place(50.8), 100.0);
        assert_near(bright, 5.4912, 1e-3);
        let high_in_the_alps = DayOfWeather {
            highest_celsius: 12.0,
            lowest_celsius: 2.0,
            vapour_pressure_kilopascals: 0.6,
            wind_metres_per_second: 3.0,
            solar_megajoules_per_square_metre: 20.0,
        };
        // with the air pressure of sea level it is 3.111, and with its clear sky 3.272
        let high = high_in_the_alps.reference_evapotranspiration(place(46.5), 3000.0);
        assert_near(high, 3.3497, 1e-3);
    }

    #[test]
    fn a_month_in_lyon_has_the_values_of_example_20() {
        let place = DayAndLatitude {
            day_of_year: 196,
            latitude_degrees: 45.72,
        };
        for (wind_metres_per_second, printed, within) in
            [(2.0, 4.56, 0.03), (1.0, 4.2, 0.07), (3.0, 4.8, 0.07)]
        {
            let day = DayOfWeather {
                highest_celsius: 26.6,
                lowest_celsius: 14.8,
                vapour_pressure_kilopascals: 1.68,
                wind_metres_per_second,
                solar_megajoules_per_square_metre: 22.29,
            };
            assert_near(
                day.reference_evapotranspiration(place, 200.0),
                printed,
                within,
            );
        }
        assert_near(hargreaves_evapotranspiration(26.6, 14.8, place), 5.0, 0.05);
    }
}
