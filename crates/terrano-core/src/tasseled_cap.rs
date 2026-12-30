// blue, green, red, near infrared and shortwave infrared at 1.6 and at 2.2 µm
pub const TASSELED_CAP_BANDS: usize = 6;

#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum TasseledCapSensor {
    // Zhai et al. 2022, Remote Sensing of Environment 274, 112992, the set of five bands without blue, as in ee_extra
    LandsatSurface,
    // Baig et al. 2014, Remote Sensing Letters 5, 423-431
    LandsatAtSatellite,
    // Shi and Xu 2019, IEEE Journal of Selected Topics in Applied Earth Observations and Remote Sensing 12, 4038-4048
    Sentinel2AtSatellite,
}

struct Weights {
    brightness: [f64; TASSELED_CAP_BANDS],
    greenness: [f64; TASSELED_CAP_BANDS],
    wetness: [f64; TASSELED_CAP_BANDS],
}

impl TasseledCapSensor {
    fn weights(self) -> Weights {
        match self {
            TasseledCapSensor::LandsatSurface => Weights {
                brightness: [0.0, 0.4596, 0.5046, 0.5458, 0.4114, 0.2589],
                greenness: [0.0, -0.3374, -0.4901, 0.7909, 0.0177, -0.1416],
                wetness: [0.0, 0.2254, 0.3681, 0.2250, -0.6053, -0.6298],
            },
            TasseledCapSensor::LandsatAtSatellite => Weights {
                brightness: [0.3029, 0.2786, 0.4733, 0.5599, 0.5080, 0.1872],
                greenness: [-0.2941, -0.2430, -0.5424, 0.7276, 0.0713, -0.1608],
                wetness: [0.1511, 0.1973, 0.3283, 0.3407, -0.7117, -0.4559],
            },
            TasseledCapSensor::Sentinel2AtSatellite => Weights {
                brightness: [0.3510, 0.3813, 0.3437, 0.7196, 0.2396, 0.1949],
                greenness: [-0.3599, -0.3533, -0.4734, 0.6633, 0.0087, -0.2856],
                wetness: [0.2578, 0.2305, 0.0883, 0.1071, -0.7611, -0.5308],
            },
        }
    }
}

#[derive(Debug, Clone, Copy, PartialEq)]
pub struct TasseledCap {
    pub brightness: f64,
    pub greenness: f64,
    pub wetness: f64,
}

pub fn tasseled_cap(
    reflectance: [f64; TASSELED_CAP_BANDS],
    sensor: TasseledCapSensor,
) -> TasseledCap {
    // of reflectance from 0 to 1
    let sum = |weights: [f64; TASSELED_CAP_BANDS]| -> f64 {
        let weighted = weights.iter().zip(reflectance);
        weighted.map(|(weight, band)| weight * band).sum()
    };
    let weights = sensor.weights();
    TasseledCap {
        brightness: sum(weights.brightness),
        greenness: sum(weights.greenness),
        wetness: sum(weights.wetness),
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    const EVERY_SENSOR: [TasseledCapSensor; 3] = [
        TasseledCapSensor::LandsatSurface,
        TasseledCapSensor::LandsatAtSatellite,
        TasseledCapSensor::Sentinel2AtSatellite,
    ];

    #[test]
    fn the_axes_are_at_right_angles_and_of_length_one() {
        // a wrong digit or sign in a table turns or stretches an axis
        for sensor in EVERY_SENSOR {
            let Weights {
                brightness,
                greenness,
                wetness,
            } = sensor.weights();
            let product =
                |a: [f64; 6], b: [f64; 6]| -> f64 { a.iter().zip(b).map(|(a, b)| a * b).sum() };
            for axis in [brightness, greenness, wetness] {
                assert!((product(axis, axis) - 1.0).abs() < 5e-4, "{sensor:?}");
            }
            for (a, b) in [
                (brightness, greenness),
                (brightness, wetness),
                (greenness, wetness),
            ] {
                assert!(product(a, b).abs() < 5e-4, "{sensor:?}");
            }
        }
    }

    #[test]
    fn plants_are_green_and_water_is_wet() {
        for sensor in EVERY_SENSOR {
            let plants = tasseled_cap([0.03, 0.06, 0.04, 0.45, 0.20, 0.10], sensor);
            let soil = tasseled_cap([0.10, 0.14, 0.20, 0.28, 0.35, 0.30], sensor);
            let water = tasseled_cap([0.06, 0.05, 0.03, 0.01, 0.005, 0.005], sensor);
            assert!(plants.greenness > 0.2 && soil.greenness < 0.1 && water.greenness < 0.0);
            assert!(soil.brightness > plants.brightness && plants.brightness > water.brightness);
            assert!(water.wetness > 0.0 && soil.wetness < plants.wetness && plants.wetness < 0.0);
        }
    }

    #[test]
    fn a_cell_has_the_sum_worked_out_by_hand() {
        let of_one_band = tasseled_cap(
            [0.0, 0.0, 0.0, 0.5, 0.1, 0.0],
            TasseledCapSensor::LandsatSurface,
        );
        assert!((of_one_band.brightness - 0.31404).abs() < 1e-12);
        assert!((of_one_band.greenness - 0.39722).abs() < 1e-12);
        assert!((of_one_band.wetness - 0.05197).abs() < 1e-12);
    }
}
