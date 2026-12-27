use crate::Raster;

#[derive(Debug, Clone, Copy, PartialEq)]
pub struct CellSpacing {
    pub x: f64,
    pub y: f64,
}

impl CellSpacing {
    fn square(dem: &Raster) -> Self {
        Self {
            x: dem.cell_size,
            y: dem.cell_size,
        }
    }
}

/// Compute hillshade from a DEM raster.
///
/// # Parameters
/// - `dem`: Input elevation raster
/// - `azimuth`: Sun azimuth in degrees (0=N, 90=E, 180=S, 270=W)
/// - `altitude`: Sun altitude angle in degrees above horizon
pub fn hillshade(dem: &Raster, azimuth: f64, altitude: f64) -> Raster {
    hillshade_with_spacing(dem, CellSpacing::square(dem), azimuth, altitude)
}

pub fn hillshade_with_spacing(
    dem: &Raster,
    spacing: CellSpacing,
    azimuth: f64,
    altitude: f64,
) -> Raster {
    let az = azimuth.to_radians();
    let alt = altitude.to_radians();
    let mut result = Raster::new(dem.width(), dem.height(), dem.cell_size, dem.nodata);

    for row in 1..dem.height() - 1 {
        for col in 1..dem.width() - 1 {
            let (dzdx, dzdy) = gradient(dem, spacing, row, col);
            if dzdx.is_nan() || dzdy.is_nan() {
                continue;
            }

            let slope_rad = (dzdx * dzdx + dzdy * dzdy).sqrt().atan();
            let downhill_azimuth = (-dzdx).atan2(dzdy);

            let hs = 255.0
                * (alt.sin() * slope_rad.cos()
                    + alt.cos() * slope_rad.sin() * (az - downhill_azimuth).cos());
            result.set(row, col, hs.clamp(0.0, 255.0));
        }
    }
    result
}

/// Compute slope in degrees from a DEM raster.
pub fn slope(dem: &Raster) -> Raster {
    slope_with_spacing(dem, CellSpacing::square(dem))
}

pub fn slope_with_spacing(dem: &Raster, spacing: CellSpacing) -> Raster {
    let mut result = Raster::new(dem.width(), dem.height(), dem.cell_size, dem.nodata);

    for row in 1..dem.height() - 1 {
        for col in 1..dem.width() - 1 {
            let (dzdx, dzdy) = gradient(dem, spacing, row, col);
            if dzdx.is_nan() || dzdy.is_nan() {
                continue;
            }
            let s = (dzdx * dzdx + dzdy * dzdy).sqrt().atan().to_degrees();
            result.set(row, col, s);
        }
    }
    result
}

/// Compute aspect in degrees from a DEM raster (0=N, clockwise).
pub fn aspect(dem: &Raster) -> Raster {
    aspect_with_spacing(dem, CellSpacing::square(dem))
}

pub fn aspect_with_spacing(dem: &Raster, spacing: CellSpacing) -> Raster {
    let mut result = Raster::new(dem.width(), dem.height(), dem.cell_size, dem.nodata);

    for row in 1..dem.height() - 1 {
        for col in 1..dem.width() - 1 {
            let (dzdx, dzdy) = gradient(dem, spacing, row, col);
            if dzdx.is_nan() || dzdy.is_nan() {
                continue;
            }
            if dzdx == 0.0 && dzdy == 0.0 {
                // aspect is undefined on flat cells, leave nodata
                continue;
            }
            // atan2 measures counterclockwise from east, compass aspect
            // measures clockwise from north
            let a = (90.0 - dzdy.atan2(-dzdx).to_degrees()).rem_euclid(360.0);
            result.set(row, col, a);
        }
    }
    result
}

/// Compute gradient (dz/dx, dz/dy) using Horn's method (3x3 neighbourhood).
pub(crate) fn gradient(dem: &Raster, spacing: CellSpacing, row: usize, col: usize) -> (f64, f64) {
    let get = |r: usize, c: usize| -> f64 { dem.get(r, c).unwrap_or(dem.nodata) };

    let a = get(row - 1, col - 1);
    let b = get(row - 1, col);
    let c = get(row - 1, col + 1);
    let d = get(row, col - 1);
    let f = get(row, col + 1);
    let g = get(row + 1, col - 1);
    let h = get(row + 1, col);
    let i = get(row + 1, col + 1);

    // Check for nodata
    for v in [a, b, c, d, f, g, h, i] {
        if dem.is_nodata(v) {
            return (f64::NAN, f64::NAN);
        }
    }

    let dzdx = ((c + 2.0 * f + i) - (a + 2.0 * d + g)) / (8.0 * spacing.x);
    let dzdy = ((g + 2.0 * h + i) - (a + 2.0 * b + c)) / (8.0 * spacing.y);
    (dzdx, dzdy)
}

#[cfg(test)]
mod tests {
    use super::*;

    fn flat_dem() -> Raster {
        // 5x5 flat DEM at elevation 100
        Raster::from_vec(5, 5, vec![100.0; 25], 10.0, -9999.0).unwrap()
    }

    fn sloped_dem() -> Raster {
        // 5x5 DEM with linear slope in x-direction
        let mut data = vec![0.0; 25];
        for row in 0..5 {
            for col in 0..5 {
                data[row * 5 + col] = col as f64 * 10.0;
            }
        }
        Raster::from_vec(5, 5, data, 1.0, -9999.0).unwrap()
    }

    #[test]
    fn test_slope_flat() {
        let result = slope(&flat_dem());
        // Interior cells should have zero slope
        assert!((result.get(2, 2).unwrap()).abs() < 1e-10);
    }

    #[test]
    fn test_slope_linear() {
        let result = slope(&sloped_dem());
        let s = result.get(2, 2).unwrap();
        // dz/dx = 10/1 = 10 per cell, slope = atan(10) ≈ 84.3°
        assert!((s - 84.289).abs() < 0.1);
    }

    // rises 0.5 m per metre eastward and 0.25 m per metre southward
    fn plane_sampled_every(spacing: CellSpacing) -> Raster {
        let mut data = Vec::with_capacity(25);
        for row in 0..5 {
            for col in 0..5 {
                data.push(0.5 * col as f64 * spacing.x + 0.25 * row as f64 * spacing.y);
            }
        }
        Raster::from_vec(5, 5, data, spacing.x, -9999.0).unwrap()
    }

    #[test]
    fn test_slope_and_aspect_with_unequal_spacing() {
        let spacing = CellSpacing { x: 5.0, y: 10.0 };
        let dem = plane_sampled_every(spacing);
        let s = slope_with_spacing(&dem, spacing).get(2, 2).unwrap();
        let a = aspect_with_spacing(&dem, spacing).get(2, 2).unwrap();
        // atan(sqrt(0.5^2 + 0.25^2)), facing 0.5 west for every 0.25 north
        assert!((s - 29.205932).abs() < 1e-6, "slope {s}");
        assert!((a - 296.565051).abs() < 1e-6, "aspect {a}");
    }

    #[test]
    fn test_hillshade_is_the_same_for_one_plane_at_any_spacing() {
        let shade = |spacing| {
            hillshade_with_spacing(&plane_sampled_every(spacing), spacing, 315.0, 45.0)
                .get(2, 2)
                .unwrap()
        };
        let unequal = shade(CellSpacing { x: 5.0, y: 10.0 });
        let square = shade(CellSpacing { x: 10.0, y: 10.0 });
        assert!((unequal - square).abs() < 1e-9, "{unequal} vs {square}");
    }

    #[test]
    fn test_hillshade_is_the_cosine_of_the_angle_to_the_sun() {
        let shade = |east_slope: f64, south_slope: f64, altitude: f64| {
            let data = (0..25)
                .map(|i| east_slope * (i % 5) as f64 + south_slope * (i / 5) as f64)
                .collect();
            let dem = Raster::from_vec(5, 5, data, 1.0, -9999.0).unwrap();
            hillshade(&dem, 315.0, altitude).get(2, 2).unwrap()
        };
        // half of tan(30 degrees) squared on each axis, so the plane slopes 30 degrees along the diagonal
        let rise = 30f64.to_radians().tan() / 2f64.sqrt();
        for (shaded, degrees_to_the_sun) in [
            (shade(rise, rise, 45.0), 15.0),
            (shade(-rise, -rise, 45.0), 75.0),
            (shade(0.0, 0.0, 20.0), 70.0),
        ] {
            let expected = 255.0 * f64::to_radians(degrees_to_the_sun).cos();
            assert!((shaded - expected).abs() < 1e-6, "{shaded} vs {expected}");
        }
    }

    #[test]
    fn test_hillshade_flat() {
        let result = hillshade(&flat_dem(), 315.0, 45.0);
        // Flat surface at 45° sun altitude → hillshade ≈ 255 * cos(0) * ... ≈ 180
        let hs = result.get(2, 2).unwrap();
        assert!(hs > 170.0 && hs < 190.0);
    }
}
