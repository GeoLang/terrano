// Comprehensive integration tests for terrano-core.

use terrano_core::{
    BandedRaster, BinaryOp, CogParams, CogReader, GeoKey, GeoKeyDirectory, GeoKeyValue,
    GeoTiffMetadata, Raster, SampleFormat, TypedBand, UnaryOp, aspect, contours, fill_sinks,
    flow_accumulation, flow_direction, hillshade, read_geotiff_bands, reclassify, slope,
    stream_order, write_cog, write_geotiff, write_geotiff_bands,
};

// ═══════════════════════════════════════════════════════════════════════════
// Raster basics
// ═══════════════════════════════════════════════════════════════════════════

#[test]
fn test_raster_new_filled_with_nodata() {
    let r = Raster::new(4, 3, 10.0, -9999.0);
    assert_eq!(r.width(), 4);
    assert_eq!(r.height(), 3);
    for row in 0..3 {
        for col in 0..4 {
            assert_eq!(r.get(row, col), Some(-9999.0));
        }
    }
}

#[test]
fn test_raster_from_vec() {
    let data = vec![1.0, 2.0, 3.0, 4.0, 5.0, 6.0];
    let r = Raster::from_vec(3, 2, data, 1.0, -9999.0).unwrap();
    assert_eq!(r.get(0, 0), Some(1.0));
    assert_eq!(r.get(0, 2), Some(3.0));
    assert_eq!(r.get(1, 0), Some(4.0));
    assert_eq!(r.get(1, 2), Some(6.0));
}

#[test]
fn test_raster_from_vec_dimension_mismatch() {
    let data = vec![1.0, 2.0, 3.0];
    let result = Raster::from_vec(5, 5, data, 1.0, -9999.0);
    assert!(result.is_err());
}

#[test]
fn test_raster_get_out_of_bounds() {
    let r = Raster::new(3, 3, 1.0, -9999.0);
    assert_eq!(r.get(10, 10), None);
}

#[test]
fn test_raster_set_and_get() {
    let mut r = Raster::new(3, 3, 1.0, -9999.0);
    r.set(1, 1, 42.0);
    assert_eq!(r.get(1, 1), Some(42.0));
}

#[test]
fn test_raster_is_nodata() {
    let r = Raster::new(3, 3, 1.0, -9999.0);
    assert!(r.is_nodata(-9999.0));
    assert!(r.is_nodata(f64::NAN));
    assert!(!r.is_nodata(0.0));
}

// ═══════════════════════════════════════════════════════════════════════════
// Map algebra
// ═══════════════════════════════════════════════════════════════════════════

#[test]
fn test_unary_add() {
    let r = Raster::from_vec(2, 2, vec![1.0, 2.0, 3.0, 4.0], 1.0, -9999.0).unwrap();
    let result = r.apply_unary(&UnaryOp::Add(10.0));
    assert_eq!(result.get(0, 0), Some(11.0));
    assert_eq!(result.get(1, 1), Some(14.0));
}

#[test]
fn test_unary_multiply() {
    let r = Raster::from_vec(2, 2, vec![2.0, 4.0, 6.0, 8.0], 1.0, -9999.0).unwrap();
    let result = r.apply_unary(&UnaryOp::Multiply(0.5));
    assert_eq!(result.get(0, 0), Some(1.0));
    assert_eq!(result.get(1, 1), Some(4.0));
}

#[test]
fn test_unary_sqrt() {
    let r = Raster::from_vec(2, 2, vec![4.0, 9.0, 16.0, 25.0], 1.0, -9999.0).unwrap();
    let result = r.apply_unary(&UnaryOp::Sqrt);
    assert_eq!(result.get(0, 0), Some(2.0));
    assert_eq!(result.get(0, 1), Some(3.0));
}

#[test]
fn test_unary_abs() {
    let r = Raster::from_vec(2, 2, vec![-1.0, -2.0, 3.0, -4.0], 1.0, -9999.0).unwrap();
    let result = r.apply_unary(&UnaryOp::Abs);
    assert_eq!(result.get(0, 0), Some(1.0));
    assert_eq!(result.get(1, 1), Some(4.0));
}

#[test]
fn test_unary_preserves_nodata() {
    let r = Raster::from_vec(2, 2, vec![1.0, -9999.0, 3.0, 4.0], 1.0, -9999.0).unwrap();
    let result = r.apply_unary(&UnaryOp::Add(10.0));
    assert_eq!(result.get(0, 1), Some(-9999.0)); // nodata preserved
    assert_eq!(result.get(0, 0), Some(11.0));
}

#[test]
fn test_binary_add() {
    let a = Raster::from_vec(2, 2, vec![1.0, 2.0, 3.0, 4.0], 1.0, -9999.0).unwrap();
    let b = Raster::from_vec(2, 2, vec![10.0, 20.0, 30.0, 40.0], 1.0, -9999.0).unwrap();
    let result = a.apply_binary(&b, &BinaryOp::Add).unwrap();
    assert_eq!(result.get(0, 0), Some(11.0));
    assert_eq!(result.get(1, 1), Some(44.0));
}

#[test]
fn test_binary_subtract() {
    let a = Raster::from_vec(2, 2, vec![10.0, 20.0, 30.0, 40.0], 1.0, -9999.0).unwrap();
    let b = Raster::from_vec(2, 2, vec![1.0, 2.0, 3.0, 4.0], 1.0, -9999.0).unwrap();
    let result = a.apply_binary(&b, &BinaryOp::Subtract).unwrap();
    assert_eq!(result.get(0, 0), Some(9.0));
}

#[test]
fn test_binary_divide_by_zero() {
    let a = Raster::from_vec(2, 2, vec![10.0, 20.0, 30.0, 40.0], 1.0, -9999.0).unwrap();
    let b = Raster::from_vec(2, 2, vec![0.0, 2.0, 0.0, 4.0], 1.0, -9999.0).unwrap();
    let result = a.apply_binary(&b, &BinaryOp::Divide).unwrap();
    // Division by zero produces nodata
    assert_eq!(result.get(0, 0), Some(-9999.0));
    assert_eq!(result.get(0, 1), Some(10.0));
}

#[test]
fn test_binary_incompatible_rasters() {
    let a = Raster::new(3, 3, 1.0, -9999.0);
    let b = Raster::new(4, 4, 1.0, -9999.0);
    let result = a.apply_binary(&b, &BinaryOp::Add);
    assert!(result.is_err());
}

#[test]
fn test_binary_min_max() {
    let a = Raster::from_vec(2, 2, vec![5.0, 1.0, 8.0, 3.0], 1.0, -9999.0).unwrap();
    let b = Raster::from_vec(2, 2, vec![3.0, 7.0, 2.0, 9.0], 1.0, -9999.0).unwrap();

    let min = a.apply_binary(&b, &BinaryOp::Min).unwrap();
    assert_eq!(min.get(0, 0), Some(3.0));
    assert_eq!(min.get(0, 1), Some(1.0));

    let max = a.apply_binary(&b, &BinaryOp::Max).unwrap();
    assert_eq!(max.get(0, 0), Some(5.0));
    assert_eq!(max.get(0, 1), Some(7.0));
}

// ═══════════════════════════════════════════════════════════════════════════
// Reclassify
// ═══════════════════════════════════════════════════════════════════════════

#[test]
fn test_reclassify_basic() {
    let r = Raster::from_vec(
        3,
        3,
        vec![5.0, 15.0, 25.0, 35.0, 45.0, 55.0, 65.0, 75.0, 85.0],
        1.0,
        -9999.0,
    )
    .unwrap();
    let classes = vec![
        (0.0, 30.0, 1.0),   // low
        (30.0, 60.0, 2.0),  // medium
        (60.0, 100.0, 3.0), // high
    ];
    let result = reclassify(&r, &classes);
    assert_eq!(result.get(0, 0), Some(1.0)); // 5 → low
    assert_eq!(result.get(1, 0), Some(2.0)); // 35 → medium
    assert_eq!(result.get(2, 0), Some(3.0)); // 65 → high
}

// ═══════════════════════════════════════════════════════════════════════════
// Terrain analysis
// ═══════════════════════════════════════════════════════════════════════════

fn flat_dem() -> Raster {
    Raster::from_vec(5, 5, vec![100.0; 25], 10.0, -9999.0).unwrap()
}

fn sloped_dem() -> Raster {
    let mut data = vec![0.0; 25];
    for row in 0..5 {
        for col in 0..5 {
            data[row * 5 + col] = col as f64 * 10.0;
        }
    }
    Raster::from_vec(5, 5, data, 1.0, -9999.0).unwrap()
}

#[test]
fn test_slope_flat_terrain() {
    let result = slope(&flat_dem());
    // Interior cells should have zero slope
    assert!((result.get(2, 2).unwrap()).abs() < 1e-10);
}

#[test]
fn test_slope_inclined_terrain() {
    let result = slope(&sloped_dem());
    // Interior cells should have non-zero slope
    let s = result.get(2, 2).unwrap();
    assert!(s > 0.0);
}

#[test]
fn test_hillshade_flat_is_uniform() {
    let result = hillshade(&flat_dem(), 315.0, 45.0);
    let a = result.get(2, 2).unwrap();
    let b = result.get(2, 3).unwrap();
    // Flat terrain → uniform illumination at interior cells
    assert!((a - b).abs() < 1e-10);
}

#[test]
fn test_hillshade_range() {
    let result = hillshade(&sloped_dem(), 315.0, 45.0);
    // All values should be in [0, 255]
    for row in 0..5 {
        for col in 0..5 {
            let v = result.get(row, col).unwrap();
            if !result.is_nodata(v) {
                assert!((0.0..=255.0).contains(&v), "hillshade out of range: {v}");
            }
        }
    }
}

#[test]
fn test_aspect_flat_terrain() {
    let result = aspect(&flat_dem());
    // Flat terrain has 0 gradient → aspect is undefined, cells keep nodata
    let v = result.get(2, 2).unwrap();
    assert!(result.is_nodata(v));
}

#[test]
fn test_aspect_eastward_slope() {
    // Slope increases going east (col increases), so the downslope
    // direction of steepest descent faces west: compass 270
    let result = aspect(&sloped_dem());
    let a = result.get(2, 2).unwrap();
    assert!((a - 270.0).abs() < 1e-9, "aspect should be 270, got {a}");
}

// ═══════════════════════════════════════════════════════════════════════════
// Contours
// ═══════════════════════════════════════════════════════════════════════════

#[test]
fn test_contours_flat_no_lines() {
    let flat = flat_dem();
    let result = contours(&flat, 10.0, 0.0);
    // A perfectly flat DEM may produce one contour at 100.0 level
    // All vertices should be at that level
    for line in &result {
        assert_eq!(line.level, 100.0);
    }
}

#[test]
fn test_contours_sloped_produces_lines() {
    let dem = sloped_dem();
    let result = contours(&dem, 10.0, 0.0);
    // Should produce contour lines at 10, 20, 30 intervals
    assert!(!result.is_empty());
    // All levels should be multiples of 10
    for line in &result {
        assert!((line.level % 10.0).abs() < 1e-10);
    }
}

#[test]
fn test_contours_invalid_interval() {
    let dem = flat_dem();
    let result = contours(&dem, 0.0, 0.0);
    assert!(result.is_empty());
    let result2 = contours(&dem, -5.0, 0.0);
    assert!(result2.is_empty());
}

// ═══════════════════════════════════════════════════════════════════════════
// Hydrology
// ═══════════════════════════════════════════════════════════════════════════

#[test]
fn test_flow_direction_downhill() {
    // Simple 3x3 bowl: center is lowest
    let data = vec![10.0, 10.0, 10.0, 10.0, 1.0, 10.0, 10.0, 10.0, 10.0];
    let dem = Raster::from_vec(3, 3, data, 1.0, -9999.0).unwrap();
    let fdir = flow_direction(&dem);
    // Surrounding cells should flow toward center
    // Check that corner and edge cells have non-zero flow directions
    assert!(fdir.get(0, 0).unwrap() > 0.0); // should flow inward
}

#[test]
fn test_flow_direction_flat_no_flow() {
    let flat = flat_dem();
    let fdir = flow_direction(&flat);
    // Flat terrain → no steepest descent → direction stays 0
    assert_eq!(fdir.get(2, 2).unwrap(), 0.0);
}

#[test]
fn test_flow_accumulation_basic() {
    // Linear slope flowing east
    let fdir = flow_direction(&sloped_dem());
    let accum = flow_accumulation(&fdir);
    // Higher accumulation values downstream (lower cols for eastward-sloping
    // ... actually the slope goes W→E so flow goes E→W (downhill is toward col 0)
    // In any case, we just check it doesn't panic and produces non-negative values
    for row in 0..5 {
        for col in 0..5 {
            let v = accum.get(row, col).unwrap();
            if !accum.is_nodata(v) {
                assert!(v >= 0.0);
            }
        }
    }
}

#[test]
fn test_filled_depression_drains_to_its_outlet() {
    // a rim at 10 with an outlet at 2 on the bottom edge, a ring at 3 inside it and a pit at 1 in the middle
    let size = 7;
    let mut data = vec![10.0; size * size];
    for row in 1..6 {
        for col in 1..6 {
            data[row * size + col] = 3.0;
        }
    }
    for row in 2..5 {
        for col in 2..5 {
            data[row * size + col] = 1.0;
        }
    }
    let outlet = (6, 3);
    data[outlet.0 * size + outlet.1] = 2.0;
    let dem = Raster::from_vec(size, size, data, 30.0, -9999.0).unwrap();

    let filled = fill_sinks(&dem);
    for row in 2..5 {
        for col in 2..5 {
            let level = filled.get(row, col).unwrap();
            assert!(
                level > 3.0 && level < 3.0 + 1e-9,
                "({row},{col}) at {level}"
            );
        }
    }

    let directions = flow_direction(&filled);
    for row in 0..size {
        for col in 0..size {
            if (row, col) != outlet {
                assert_ne!(directions.get(row, col).unwrap(), 0.0, "({row},{col})");
            }
        }
    }
    assert_eq!(directions.get(outlet.0, outlet.1).unwrap(), 0.0);

    let accumulation = flow_accumulation(&directions);
    assert_eq!(
        accumulation.get(outlet.0, outlet.1).unwrap(),
        (size * size - 1) as f64
    );
}

#[test]
fn test_sea_level_flat_drains_to_its_outlet() {
    // a flat at 0.0 inside a rim at 10, meeting the bottom edge at one cell
    let size = 7;
    let mut data = vec![10.0; size * size];
    for row in 1..6 {
        for col in 1..6 {
            data[row * size + col] = 0.0;
        }
    }
    let outlet = (6, 3);
    data[outlet.0 * size + outlet.1] = 0.0;
    let dem = Raster::from_vec(size, size, data, 30.0, -9999.0).unwrap();

    let filled = fill_sinks(&dem);
    for row in 1..6 {
        for col in 1..6 {
            let level = filled.get(row, col).unwrap();
            assert!(
                level > 0.0 && level < f64::MIN_POSITIVE,
                "({row},{col}) at {level}"
            );
        }
    }

    let directions = flow_direction(&filled);
    for row in 0..size {
        for col in 0..size {
            if (row, col) != outlet {
                assert_ne!(directions.get(row, col).unwrap(), 0.0, "({row},{col})");
            }
        }
    }
    assert_eq!(directions.get(outlet.0, outlet.1).unwrap(), 0.0);

    let accumulation = flow_accumulation(&directions);
    assert_eq!(
        accumulation.get(outlet.0, outlet.1).unwrap(),
        (size * size - 1) as f64
    );
}

#[test]
fn test_flow_accumulation_counts_a_valley() {
    // walls fall 10 per cell toward the middle column, the floor falls 1 per row toward the bottom edge
    let half = 400;
    let width = 2 * half + 1;
    let height = 600;
    let mut data = Vec::with_capacity(width * height);
    for row in 0..height {
        for col in 0..width {
            data.push(10.0 * col.abs_diff(half) as f64 + (height - 1 - row) as f64);
        }
    }
    let dem = Raster::from_vec(width, height, data, 1.0, -9999.0).unwrap();
    let accumulation = flow_accumulation(&flow_direction(&dem));
    for row in 0..height {
        for col in 0..width {
            let expected = if col == half {
                (row + 1) * (width - 1) + row
            } else {
                half - col.abs_diff(half)
            };
            assert_eq!(
                accumulation.get(row, col).unwrap(),
                expected as f64,
                "({row},{col})"
            );
        }
    }
}

fn strahler_orders(width: usize, height: usize, directions: &[(usize, usize, f64)]) -> Raster {
    let mut flow_dir = Raster::new(width, height, 1.0, -9999.0);
    for &(row, col, code) in directions {
        flow_dir.set(row, col, code);
    }
    stream_order(&flow_accumulation(&flow_dir), &flow_dir, 0.0)
}

#[test]
fn test_stream_order_rises_only_where_the_highest_orders_meet() {
    // two headwaters make an order 2 at (1, 1), which meets two more headwaters at (1, 2)
    let one_one_two = strahler_orders(
        4,
        3,
        &[
            (0, 0, 2.0),
            (2, 0, 128.0),
            (1, 1, 1.0),
            (0, 1, 2.0),
            (0, 3, 8.0),
            (1, 2, 0.0),
        ],
    );
    assert_eq!(one_one_two.get(1, 1).unwrap(), 2.0);
    assert_eq!(one_one_two.get(1, 2).unwrap(), 2.0);

    // two order 2 streams, each from two headwaters, meet at (2, 2)
    let two_two = strahler_orders(
        5,
        3,
        &[
            (0, 0, 2.0),
            (0, 1, 4.0),
            (1, 1, 2.0),
            (0, 3, 4.0),
            (0, 4, 8.0),
            (1, 3, 8.0),
            (2, 2, 0.0),
        ],
    );
    assert_eq!(two_two.get(1, 1).unwrap(), 2.0);
    assert_eq!(two_two.get(1, 3).unwrap(), 2.0);
    assert_eq!(two_two.get(2, 2).unwrap(), 3.0);
}

// ═══════════════════════════════════════════════════════════════════════════
// Multi-band rasters
// ═══════════════════════════════════════════════════════════════════════════

/// Bytes produced by `write_geotiff` before multi-band support landed. Fenestra
/// reads and writes these, so the single-band output must not shift.
const GOLDEN_SINGLE_BAND: &[u8] = include_bytes!("fixtures/single_band_f64.tif");

#[test]
fn test_write_geotiff_single_band_bytes_unchanged() {
    let raster = Raster::from_vec(
        3,
        2,
        vec![1.5, -2.25, 3.0, 4.125, -9999.0, 6.5],
        10.0,
        -9999.0,
    )
    .unwrap();
    let meta = GeoTiffMetadata {
        origin_x: 500000.0,
        origin_y: 4500000.0,
        pixel_width: 10.0,
        pixel_height: 10.0,
        geo_keys: GeoKeyDirectory::projected(32632),
    };

    let mut buf = Vec::new();
    write_geotiff(&raster, &meta, &mut buf).unwrap();
    assert_eq!(buf, GOLDEN_SINGLE_BAND);
}

#[test]
fn test_banded_band_feeds_hillshade_identically() {
    let dem = sloped_dem();
    let banded = BandedRaster::new(vec![Raster::new(5, 5, 10.0, -9999.0), dem.clone()]).unwrap();

    let direct = hillshade(&dem, 315.0, 45.0);
    let per_band = hillshade(banded.band(1).unwrap(), 315.0, 45.0);
    assert_eq!(per_band.data(), direct.data());
}

#[test]
fn test_banded_rgb_geotiff_roundtrip() {
    let bands: Vec<Vec<f64>> = vec![
        (0..25).map(|i| (i * 10 % 256) as f64).collect(),
        (0..25).map(|i| (255 - i * 3) as f64).collect(),
        (0..25).map(|i| (i % 2 * 255) as f64).collect(),
    ];
    let raster = BandedRaster::with_names(
        bands
            .iter()
            .map(|v| Raster::from_vec(5, 5, v.clone(), 0.5, -9999.0).unwrap())
            .collect(),
        vec!["red".into(), "green".into(), "blue".into()],
    )
    .unwrap();
    let meta = GeoTiffMetadata {
        origin_x: -122.5,
        origin_y: 37.8,
        pixel_width: 0.5,
        pixel_height: 0.5,
        geo_keys: GeoKeyDirectory::geographic(4326),
    };

    let mut buf = Vec::new();
    write_geotiff_bands(&raster, &meta, SampleFormat::U8, &mut buf).unwrap();
    let (read, read_meta) = read_geotiff_bands(&buf).unwrap();

    assert_eq!(read.band_count(), 3);
    assert_eq!((read.width(), read.height()), (5, 5));
    assert_eq!(read.cell_size(), 0.5);
    assert_eq!(read_meta.geo_keys.epsg(), Some(4326));
    assert_eq!(read_meta.origin_x, -122.5);
    for (b, values) in bands.iter().enumerate() {
        assert_eq!(read.band(b).unwrap().data(), values.as_slice());
    }
}

#[test]
fn test_banded_mismatched_band_sizes_rejected() {
    let result = BandedRaster::new(vec![
        Raster::new(4, 4, 1.0, -9999.0),
        Raster::new(4, 3, 1.0, -9999.0),
    ]);
    assert!(result.is_err());
}

// gdal 3.13 `gdal_translate -of COG -co COMPRESS=LZW` wrote these, 48 by 40 crops in 16 pixel tiles
const GDAL_LZW_BYTE_MASKED: &[u8] = include_bytes!("fixtures/worldcover_byte_lzw_mask.tif");
const GDAL_LZW_INT16_PREDICTOR_2: &[u8] =
    include_bytes!("fixtures/copdem_int16_lzw_predictor2.tif");
const GDAL_LZW_FLOAT32_PREDICTOR_3: &[u8] =
    include_bytes!("fixtures/copdem_float32_lzw_predictor3.tif");

struct GdalLevel<'a> {
    width: usize,
    height: usize,
    masked: usize,
    sum: f64,
    pixels: &'a [(usize, usize, f64)],
}

fn assert_reads_as_gdal_does(cog: &[u8], levels: &[GdalLevel<'_>]) {
    let reader = CogReader::open(cog).unwrap();
    assert_eq!(reader.levels().len(), levels.len());
    for (index, want) in levels.iter().enumerate() {
        let level = &reader.levels()[index];
        assert_eq!((level.width, level.height), (want.width, want.height));
        let window = reader
            .read_window(index, 0, 0, want.width, want.height)
            .unwrap();
        let values = window.data();
        let masked = values.iter().filter(|value| value.is_nan()).count();
        assert_eq!(masked, want.masked, "level {index} masked pixels");
        let sum: f64 = values.iter().filter(|value| !value.is_nan()).sum();
        assert_eq!(sum, want.sum, "level {index} sum in row-major order");
        for &(column, row, value) in want.pixels {
            let got = values[row * want.width + column];
            assert!(
                got == value || (got.is_nan() && value.is_nan()),
                "level {index} pixel {column},{row} is {got}, gdal reads {value}"
            );
        }
    }
}

#[test]
fn test_cog_reader_reads_gdal_lzw_byte_with_a_mask() {
    assert_reads_as_gdal_does(
        GDAL_LZW_BYTE_MASKED,
        &[
            GdalLevel {
                width: 48,
                height: 40,
                masked: 210,
                sum: 94590.0,
                pixels: &[
                    (0, 0, f64::NAN),
                    (17, 5, 60.0),
                    (30, 35, 30.0),
                    (47, 39, 30.0),
                ],
            },
            GdalLevel {
                width: 24,
                height: 20,
                masked: 55,
                sum: 23970.0,
                pixels: &[(0, 0, f64::NAN), (5, 12, 30.0), (23, 19, 30.0)],
            },
            GdalLevel {
                width: 12,
                height: 10,
                masked: 15,
                sum: 6060.0,
                pixels: &[],
            },
        ],
    );
}

#[test]
fn test_cog_reader_reads_gdal_lzw_int16_with_horizontal_predictor() {
    assert_reads_as_gdal_does(
        GDAL_LZW_INT16_PREDICTOR_2,
        &[
            GdalLevel {
                width: 48,
                height: 40,
                masked: 0,
                sum: 3998175.0,
                pixels: &[
                    (0, 0, 2360.0),
                    (17, 5, 2234.0),
                    (30, 35, 1817.0),
                    (47, 39, 1702.0),
                ],
            },
            GdalLevel {
                width: 24,
                height: 20,
                masked: 0,
                sum: 999539.0,
                pixels: &[(0, 0, 2365.0), (5, 12, 2094.0), (23, 19, 1729.0)],
            },
            GdalLevel {
                width: 12,
                height: 10,
                masked: 0,
                sum: 249884.0,
                pixels: &[],
            },
        ],
    );
}

#[test]
fn test_cog_reader_reads_gdal_lzw_float32_with_floating_point_predictor() {
    assert_reads_as_gdal_does(
        GDAL_LZW_FLOAT32_PREDICTOR_3,
        &[
            GdalLevel {
                width: 48,
                height: 40,
                masked: 0,
                sum: 3998142.3671875,
                pixels: &[
                    (0, 0, 2360.1318_f32 as f64),
                    (17, 5, 2233.5674_f32 as f64),
                    (30, 35, 1816.7831_f32 as f64),
                    (47, 39, 1701.5011_f32 as f64),
                ],
            },
            GdalLevel {
                width: 24,
                height: 20,
                masked: 0,
                sum: 999529.2390136719,
                pixels: &[
                    (0, 0, 2364.5476_f32 as f64),
                    (5, 12, 2094.324_f32 as f64),
                    (23, 19, 1729.1656_f32 as f64),
                ],
            },
            GdalLevel {
                width: 12,
                height: 10,
                masked: 0,
                sum: 249878.75170898438,
                pixels: &[],
            },
        ],
    );
}

#[test]
fn test_cog_levels_report_the_sample_layout_gdal_wrote() {
    for (cog, format, predictor) in [
        (GDAL_LZW_INT16_PREDICTOR_2, SampleFormat::I16, 2),
        (GDAL_LZW_FLOAT32_PREDICTOR_3, SampleFormat::F32, 3),
        (GDAL_LZW_BYTE_MASKED, SampleFormat::U8, 1),
    ] {
        let reader = CogReader::open(cog).unwrap();
        for level in reader.levels() {
            assert_eq!(level.sample_format(), format);
            // tiff compression 5 is lzw
            assert_eq!(level.compression(), 5);
            assert_eq!(level.predictor(), predictor);
            assert_eq!(level.nodata(), None);
        }
    }
}

#[test]
fn test_cog_reader_reads_every_geokey_gdal_wrote_and_a_copy_keeps_them() {
    let short = |id, value| GeoKey {
        id,
        value: GeoKeyValue::Short(value),
    };
    let doubles = |id, value| GeoKey {
        id,
        value: GeoKeyValue::Doubles(vec![value]),
    };
    let gdal_wgs84 = GeoKeyDirectory {
        keys: vec![
            short(1024, 2),
            // the int16 file says PixelIsPoint, read back as PixelIsArea since the origin moves to the corner
            short(1025, 1),
            short(2048, 4326),
            GeoKey {
                id: 2049,
                value: GeoKeyValue::Ascii("WGS 84".into()),
            },
            short(2054, 9102),
            doubles(2057, 6378137.0),
            doubles(2059, 298.257223563),
        ],
    };
    for cog in [GDAL_LZW_BYTE_MASKED, GDAL_LZW_INT16_PREDICTOR_2] {
        let reader = CogReader::open(cog).unwrap();
        let meta = reader.meta();
        assert_eq!(meta.geo_keys, gdal_wgs84);
        assert_eq!(meta.geo_keys.epsg(), Some(4326));

        let window = reader.read_window(0, 0, 0, 48, 40).unwrap();
        let params = CogParams {
            tile_width: 16,
            tile_height: 16,
            overview_levels: 0,
            geo_keys: meta.geo_keys.clone(),
            origin_x: meta.origin_x,
            origin_y: meta.origin_y,
            pixel_width: meta.pixel_width,
            pixel_height: meta.pixel_height,
            ..CogParams::default()
        };
        let mut copy = Vec::new();
        write_cog(&window, &params, &mut copy).unwrap();
        let copied = CogReader::open(copy.as_slice()).unwrap();
        assert_eq!(copied.meta().geo_keys, gdal_wgs84);
        assert_eq!(copied.meta().origin_x, meta.origin_x);
        assert_eq!(copied.meta().origin_y, meta.origin_y);
    }
}

#[test]
fn test_cog_levels_report_the_nodata_and_compression_terrano_wrote() {
    let raster = Raster::from_vec(4, 4, (0..16).map(f64::from).collect(), 1.0, -9999.0).unwrap();
    let params = CogParams {
        tile_width: 16,
        tile_height: 16,
        overview_levels: 1,
        deflate: true,
        format: SampleFormat::U16,
        nodata: Some(65535.0),
        ..CogParams::default()
    };
    let mut bytes = Vec::new();
    write_cog(&raster, &params, &mut bytes).unwrap();
    let reader = CogReader::open(bytes.as_slice()).unwrap();
    let base = &reader.levels()[0];
    assert_eq!(base.sample_format(), SampleFormat::U16);
    // tiff compression 8 is deflate, predictor 1 is none
    assert_eq!(base.compression(), 8);
    assert_eq!(base.predictor(), 1);
    assert_eq!(base.nodata(), Some(65535.0));
}

#[test]
fn test_typed_reads_of_gdal_predictor_files_keep_the_file_type_and_its_values() {
    for (cog, format) in [
        (GDAL_LZW_INT16_PREDICTOR_2, SampleFormat::I16),
        (GDAL_LZW_FLOAT32_PREDICTOR_3, SampleFormat::F32),
    ] {
        let reader = CogReader::open(cog).unwrap();
        for (index, level) in reader.levels().iter().enumerate() {
            let typed = reader
                .read_window_typed(index, 0, 0, level.width, level.height)
                .unwrap();
            assert_eq!(typed.len(), 1);
            assert_eq!(typed[0].format(), format);
            let wide = reader
                .read_window(index, 0, 0, level.width, level.height)
                .unwrap();
            assert_eq!(typed[0].to_raster().data(), wide.data(), "level {index}");
        }
    }

    let reader = CogReader::open(GDAL_LZW_INT16_PREDICTOR_2).unwrap();
    let typed = reader.read_window_typed(0, 0, 0, 48, 40).unwrap();
    let TypedBand::I16 { samples, nodata } = &typed[0] else {
        panic!("an int16 file reads as an I16 band");
    };
    assert_eq!(*nodata, None);
    assert_eq!(samples.values()[0], 2360);
    assert_eq!(samples.values()[5 * 48 + 17], 2234);
}

#[test]
fn test_typed_read_of_a_gdal_byte_file_with_a_mask_and_no_nodata_is_an_error() {
    let reader = CogReader::open(GDAL_LZW_BYTE_MASKED).unwrap();
    let err = reader
        .read_window_typed(0, 0, 0, 48, 40)
        .unwrap_err()
        .to_string();
    assert!(err.contains("mask"), "{err}");
    assert!(err.contains("GDAL_NODATA"), "{err}");
}

#[test]
fn test_cog_levels_read_the_palette_gdal_wrote() {
    // gdal writes each 8 bit colour table component times 257, on overviews too
    let reader = CogReader::open(GDAL_LZW_BYTE_MASKED).unwrap();
    assert_eq!(reader.levels().len(), 3);
    for level in reader.levels() {
        let palette = level.palette().expect("worldcover carries a colour table");
        assert_eq!(palette.len(), 256);
        assert_eq!(palette[0], [0, 0, 0]);
        assert_eq!(palette[10], [0, 100 * 257, 0]);
        assert_eq!(palette[20], [255 * 257, 187 * 257, 34 * 257]);
        assert_eq!(palette[100], [250 * 257, 230 * 257, 160 * 257]);
        assert_eq!(palette[255], [0, 0, 0]);
    }
}
