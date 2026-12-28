const MILLIMETRES_PER_INCH: f64 = 25.4;
const METRES_PER_FOOT: f64 = 0.3048;

fn retention_inches(curve_number: f64) -> f64 {
    1000.0 / curve_number - 10.0
}

pub fn curve_number_runoff_mm(rain_mm: f64, curve_number: f64) -> f64 {
    // nrcs national engineering handbook 630, chapter 10, equations 10-11 and 10-12
    let retention = retention_inches(curve_number) * MILLIMETRES_PER_INCH;
    let after_first_losses = rain_mm - 0.2 * retention;
    if after_first_losses <= 0.0 {
        return 0.0;
    }
    after_first_losses.powi(2) / (rain_mm + 0.8 * retention)
}

pub fn kirpich_minutes(flow_path_metres: f64, flow_path_slope: f64) -> f64 {
    // kirpich 1940 in si units, txdot hydraulic design manual equation 4-15
    0.0195 * flow_path_metres.powf(0.77) * flow_path_slope.powf(-0.385)
}

pub fn watershed_lag_minutes(flow_path_metres: f64, land_slope: f64, curve_number: f64) -> f64 {
    // nrcs national engineering handbook 630, chapter 15, equation 15-4b, in feet, inches, percent and hours
    let hours = (flow_path_metres / METRES_PER_FOOT).powf(0.8)
        * (retention_inches(curve_number) + 1.0).powf(0.7)
        / (1140.0 * (100.0 * land_slope).sqrt());
    60.0 * hours
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn runoff_starts_when_the_first_losses_are_filled() {
        // 4 inches on curve number 80: s is 2.5, (4 - 0.5)^2 / (4 + 2) = 2.0417 inches
        let runoff = curve_number_runoff_mm(4.0 * 25.4, 80.0);
        assert!((runoff - 12.25 / 6.0 * 25.4).abs() < 1e-9, "{runoff}");
        assert_eq!(curve_number_runoff_mm(0.5 * 25.4, 80.0), 0.0);
        // water on ground that takes nothing in
        assert_eq!(curve_number_runoff_mm(30.0, 100.0), 30.0);
    }

    #[test]
    fn a_time_of_concentration_follows_its_formula() {
        // 1000 m that fall 10 m: 1000^0.77 is 204.17 and 0.01^-0.385 is 5.8884
        let kirpich = kirpich_minutes(1000.0, 0.01);
        assert!((kirpich - 23.44).abs() < 0.01, "{kirpich}");
        // 1000 ft on 4 percent with a retention of 1 inch: 251.189 x 1.6245 / 2280 hours
        let lag = watershed_lag_minutes(304.8, 0.04, 1000.0 / 11.0);
        assert!((lag - 10.738).abs() < 0.001, "{lag}");
    }
}
