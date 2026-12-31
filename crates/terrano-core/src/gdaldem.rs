use crate::{CellSpacing, Raster};

#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum SlopeUnit {
    Degrees,
    Percent,
}

// gdaldem without -compute_edges writes nodata on the border and next to every nodata cell
pub const NO_SHADE: u8 = 0;

#[cfg(target_arch = "x86_64")]
fn divide_by_approximate_square_root(numerator: f32, value: f32) -> f32 {
    use std::arch::x86_64::{_mm_cvtss_f32, _mm_rsqrt_ss, _mm_set_ss};
    // gdaldem's GDALHillshadeAlg_same_res_multisample refines _mm_rsqrt_ps by one newton step, and an exact sqrt moves some cells by one grey level
    // sse is part of every x86_64 target, so these intrinsics are always available
    let estimate = unsafe { _mm_cvtss_f32(_mm_rsqrt_ss(_mm_set_ss(value))) };
    numerator * (estimate * (1.5 - value * 0.5 * (estimate * estimate)))
}

#[cfg(not(target_arch = "x86_64"))]
fn divide_by_approximate_square_root(numerator: f32, value: f32) -> f32 {
    numerator / value.sqrt()
}

fn gdaldem_window(dem: &Raster, row: usize, col: usize) -> Option<[f32; 9]> {
    let width = dem.width();
    let at = |r: usize, c: usize| dem.data()[r * width + c];
    let window = [
        at(row - 1, col - 1),
        at(row - 1, col),
        at(row - 1, col + 1),
        at(row, col - 1),
        at(row, col),
        at(row, col + 1),
        at(row + 1, col - 1),
        at(row + 1, col),
        at(row + 1, col + 1),
    ];
    if window.iter().any(|v| v.is_nan() || *v == dem.nodata) {
        return None;
    }
    // gdal reads every non-integer dem into a float buffer
    Some(window.map(|v| v as f32))
}

pub fn gdaldem_hillshade(
    dem: &Raster,
    spacing: CellSpacing,
    azimuth: f64,
    altitude: f64,
) -> Vec<u8> {
    // gdaldem's GDALCreateHillshadeData and hillshade kernels in float, with a z factor of 1
    let inverse_x_metres = (1.0 / spacing.x) as f32;
    let inverse_y_metres = (1.0 / -spacing.y) as f32;
    let degrees_to_radians = (std::f64::consts::PI / 180.0) as f32;
    let altitude = altitude as f32 * degrees_to_radians;
    let azimuth = azimuth as f32 * degrees_to_radians;
    let z_factor = 1.0f32 / 8.0;
    let cos_altitude_z = altitude.cos() * z_factor;
    let sin_altitude_254 = 254.0 * altitude.sin();
    let cos_azimuth_254 = 254.0 * (azimuth.cos() * cos_altitude_z);
    let sin_azimuth_254 = 254.0 * (azimuth.sin() * cos_altitude_z);
    let square_z = z_factor * z_factor;
    // gdaldem runs GDALHillshadeAlg_same_res_multisample when pixels are square and both scales agree
    let same_scale = spacing.x == spacing.y;
    let sin_azimuth_254_inverse = sin_azimuth_254 * inverse_x_metres;
    let cos_azimuth_254_inverse = cos_azimuth_254 * -inverse_x_metres;
    let square_z_inverse = square_z * inverse_x_metres * inverse_x_metres;
    let shade = |w: [f32; 9]| {
        let cang = if same_scale {
            let three_minus_five = w[3] - w[5];
            let one_minus_seven = w[1] - w[7];
            let six_minus_two = w[6] - w[2];
            let x = w[0] - w[8] + three_minus_five + three_minus_five + six_minus_two;
            let y = w[0] - w[8] + one_minus_seven + one_minus_seven - six_minus_two;
            let numerator =
                sin_altitude_254 + sin_azimuth_254_inverse * x + cos_azimuth_254_inverse * y;
            let denominator = 1.0 + square_z_inverse * (x * x + y * y);
            (divide_by_approximate_square_root(numerator, denominator) + 1.0).max(1.0)
        } else {
            let x = ((w[0] + w[3] + w[3] + w[6]) - (w[2] + w[5] + w[5] + w[8])) * inverse_x_metres;
            let y = ((w[6] + w[7] + w[7] + w[8]) - (w[0] + w[1] + w[1] + w[2])) * inverse_y_metres;
            let cang_254 = (sin_altitude_254 - (y * cos_azimuth_254 - x * sin_azimuth_254))
                / (1.0 + square_z * (x * x + y * y)).sqrt();
            if cang_254 <= 0.0 { 1.0 } else { 1.0 + cang_254 }
        };
        // gdal's GDALCopyWord from float to byte adds a half and clamps before truncating
        (cang + 0.5).clamp(0.0, 255.0) as u8
    };
    let mut shades = vec![NO_SHADE; dem.width() * dem.height()];
    for row in 1..dem.height().saturating_sub(1) {
        for col in 1..dem.width().saturating_sub(1) {
            if let Some(window) = gdaldem_window(dem, row, col) {
                shades[row * dem.width() + col] = shade(window);
            }
        }
    }
    shades
}

const RADIANS_TO_DEGREES: f32 = (180.0 / std::f64::consts::PI) as f32;

pub fn gdaldem_slope(dem: &Raster, spacing: CellSpacing, unit: SlopeUnit) -> Raster {
    // gdaldem's GDALCreateSlopeData and GDALSlopeHornAlg in float
    let inverse_x_metres = 1.0f32 / spacing.x as f32;
    let inverse_y_metres = 1.0f32 / -spacing.y as f32;
    let mut slope = Raster::new(dem.width(), dem.height(), dem.cell_size, dem.nodata);
    for row in 1..dem.height().saturating_sub(1) {
        for col in 1..dem.width().saturating_sub(1) {
            let Some(w) = gdaldem_window(dem, row, col) else {
                continue;
            };
            let x = ((w[0] + w[3] + w[3] + w[6]) - (w[2] + w[5] + w[5] + w[8])) * inverse_x_metres;
            let y = ((w[6] + w[7] + w[7] + w[8]) - (w[0] + w[1] + w[1] + w[2])) * inverse_y_metres;
            let rise_over_run = (x * x + y * y).sqrt() * (1.0 / 8.0);
            let steepness = match unit {
                SlopeUnit::Degrees => rise_over_run.atan() * RADIANS_TO_DEGREES,
                SlopeUnit::Percent => 100.0 * rise_over_run,
            };
            slope.set(row, col, f64::from(steepness));
        }
    }
    slope
}

pub fn gdaldem_aspect(dem: &Raster) -> Raster {
    // gdaldem's GDALAspectAlg in float, as an azimuth with flat cells as nodata
    let mut aspect = Raster::new(dem.width(), dem.height(), dem.cell_size, dem.nodata);
    for row in 1..dem.height().saturating_sub(1) {
        for col in 1..dem.width().saturating_sub(1) {
            let Some(w) = gdaldem_window(dem, row, col) else {
                continue;
            };
            let x = (w[2] + w[5] + w[5] + w[8]) - (w[0] + w[3] + w[3] + w[6]);
            let y = (w[6] + w[7] + w[7] + w[8]) - (w[0] + w[1] + w[1] + w[2]);
            if x == 0.0 && y == 0.0 {
                continue;
            }
            let angle = y.atan2(-x) * RADIANS_TO_DEGREES;
            let azimuth = if angle > 90.0 {
                450.0 - angle
            } else {
                90.0 - angle
            };
            let azimuth = if azimuth == 360.0 { 0.0 } else { azimuth };
            aspect.set(row, col, f64::from(azimuth));
        }
    }
    aspect
}

#[cfg(test)]
mod tests {
    use super::*;

    const NODATA: f64 = -9999.0;
    const SQUARE: CellSpacing = CellSpacing { x: 10.0, y: 10.0 };

    // rises 1 m a column and 2 m a row
    fn hillside() -> Raster {
        let heights = (0..25).map(|cell| (cell % 5 + 2 * (cell / 5)) as f64);
        Raster::from_vec(5, 5, heights.collect(), 10.0, NODATA).unwrap()
    }

    #[test]
    fn a_plane_has_one_slope_aspect_and_shade() {
        // gdaldem 3.13 wrote these for the same plane
        let degrees = gdaldem_slope(&hillside(), SQUARE, SlopeUnit::Degrees);
        assert!((degrees.get(2, 2).unwrap() - 12.604382).abs() < 1e-5);
        let percent = gdaldem_slope(&hillside(), SQUARE, SlopeUnit::Percent);
        assert!((percent.get(2, 2).unwrap() - 22.360680).abs() < 1e-5);
        let aspect = gdaldem_aspect(&hillside());
        assert!((aspect.get(2, 2).unwrap() - 333.43494).abs() < 1e-4);
        let shades = gdaldem_hillshade(&hillside(), SQUARE, 315.0, 45.0);
        assert_eq!(shades[12], 213);
        assert_eq!(shades[0], NO_SHADE);
    }

    #[test]
    fn cells_beside_an_empty_one_are_empty() {
        let mut dem = hillside();
        dem.set(0, 0, NODATA);
        let slope = gdaldem_slope(&dem, SQUARE, SlopeUnit::Degrees);
        assert_eq!(slope.get(1, 1), Some(NODATA));
        assert_ne!(slope.get(2, 2), Some(NODATA));
        assert_eq!(gdaldem_hillshade(&dem, SQUARE, 315.0, 45.0)[6], NO_SHADE);
    }
}
