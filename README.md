# Terrano

[![CI](https://github.com/GeoLang/terrano/actions/workflows/ci.yml/badge.svg)](https://github.com/GeoLang/terrano/actions)
[![License: AGPL-3.0](https://img.shields.io/badge/License-AGPL--3.0-blue.svg)](LICENSE)

Raster algebra and terrain analysis engine for the GeoLang GIS stack.

[Documentation](https://geolang.github.io/terrano/) · [GitHub](https://github.com/GeoLang/terrano)

## Features

- **Terrain analysis**: hillshade (0 to 255), slope in degrees and aspect in degrees clockwise from north, all from Horn's 3x3 gradient. `slope_with_spacing` and its siblings take separate x and y cell sizes
- **gdaldem**: `gdaldem_slope`, `gdaldem_aspect` and `gdaldem_hillshade` give the values of GDAL's `gdaldem`, in 32 bit arithmetic as it does
- **Band math**: `BandMath` computes one band from a formula over the bands, such as `(b1 - b0) / (b1 + b0)`
- **Curvature**: `profile_curvature` down the slope and `tangential_curvature` across it, per map unit, convex positive, from 3x3 cells or fitted to a window of any size (Wood 1996)
- **Landforms**: `geomorphon` classifies a DEM into the ten landforms of Jasiewicz and Stepinski (2013), from the ground in eight directions out to a search distance
- **Terrain position**: `largest_deviation` gives how far a cell is from the mean height around it, in standard deviations, and the window size where that is largest (Lindsay and others 2015). `slope_position` has the six classes of Weiss (2001), `height_percentile` the share of lower cells. Summed area tables of whole numbers give the same result in every cut of a raster
- **Valley floors**: `valley_flatness` is the index MRVBF of Gallant and Dowling (2003)
- **Contours**: lines at a given interval and base, segments joined into connected lines. Each vertex is a cell plus the fraction of the way to its neighbour's center, so windows of one raster sharing an edge put a crossing on it at the same place
- **Heights from contours**: `heights_from_contours` makes a DEM from contour lines and spot heights, the least bent surface through them that stays between neighbouring contours, with round hilltops
- **Viewshed**: line-of-sight visibility from an observer cell with the curvature of the earth and refraction, ray cast to every cell inside a radius
- **Least cost paths**: `cumulative_cost` accumulates a cost raster outwards from start cells and `walking_time` the seconds a walker takes over a DEM in metres, by Naismith's rule with Langmuir's correction for descents. `LeastCosts::path_to` gives the cells of the cheapest path. Dijkstra's search over 16 moves, with nodata as a barrier
- **Wildfire**: `fire_spread` gives the rate, heading and eccentricity of a surface fire in each cell from a DEM, the 53 standard fuel models, wind and fuel moisture, after Rothermel (1972) and Albini (1976). `fire_arrival_minutes` gives the minutes it needs to each cell from start cells, the shortest travel time over the ellipses of the cells, and `LeastCosts::path_to` its way
- **Solar energy**: `daily_sun` sums the clear sky energy in Wh/m2 and the hours of direct sun each cell of a DEM gets on one day, with terrain shadows
- **Solar energy of a period**: `solar_energy_of_period` sums the clear sky energy from one date to another, of a year too, from at most 13 days
- **Horizon**: `PointOnTerrain` gives the height of the horizon in any direction from one cell of a DEM, how far the heights reach there, and when the sun is above the terrain on a date
- **Runoff**: water depth and discharge at the end of a storm of steady rain, from a shallow water solver over the DEM with Manning friction and a constant infiltration rate
- **Sun on slopes**: `sun_on_slopes` gives the cosine of the angle between the sun and each slope of a DEM, and the cells without direct light
- **Watershed delineation**: every cell of a D8 flow direction raster labelled by the pit, flat or edge cell it drains to. Pour points are found by tracing, not supplied
- **Flow direction**: D8 flow direction from a DEM
- **Flow accumulation**: count of upstream cells draining into each cell
- **Stream ordering**: Strahler order for cells above a flow accumulation threshold
- **Sink filling**: `fill_sinks` raises depressions and flats one `f64` step per cell above the cell they spill into, so `flow_direction` gives every cell a downhill neighbour toward the raster edge or a nodata cell
- **Depression breaching**: `breach_depressions` cuts the path out of each depression that removes the least ground, so flow goes through a road embankment near where the valley meets it. Run `fill_sinks` on its result to give the cuts and flats a gradient
- **Culverts and streams**: `carve_lines` cuts lines into a DEM from their higher to their lower end, so that the ground along them never rises. `blocked_crossings` gives the height of the dam where a road crosses a stream that the DEM blocks
- **Dikes and walls**: `raise_walls` puts walls along lines into a DEM, by a height above the ground or up to a level, without gaps at the corners of cells
- **Multiple flow accumulation**: `multiple_flow_accumulation` takes the DEM from `fill_sinks` and splits each cell's flow over all its lower neighbours by slope to the fifth power
- **LS factor**: `ls_factor` gives the slope length and steepness factor of the soil loss equation RUSLE by the method of Desmet and Govers (1996), corrected for flow to diagonal neighbours, from a DEM in metres and the same DEM drained by `fill_sinks`. Cells steeper than 60 percent are nodata
- **Wetness index**: `wetness_index` gives ln(area drained per metre of contour / slope) from a DEM in metres drained by `fill_sinks`, with flow split over the lower neighbours. Flat cells get the slope of 0.005 m over a cell
- **Landslide rain**: `landslide_rain` gives the steady rain in mm a day at which a `HillsideSoil` slides, by the method of Montgomery and Dietrich (1994), from a DEM in metres and the same DEM drained. It is 0 where the soil slides dry and nodata where it never slides, and a second raster has the `SlopeState` of each cell: 1 slides dry, 2 slides in rain, 3 never slides, nodata without a slope
- **Height above drainage**: `height_above_drainage` gives each cell's height above the stream cell its flow reaches
- **Basin above a point**: `nearest_stream` finds the stream cell nearest to a point, `basin_above` the cells that drain through it with their longest flow path, and whether the basin reaches the edge, and `basin_relief` its mean slope, mean height and height curve
- **Stream lines**: `StreamNetwork::pieces` cuts the streams at their junctions, with the Strahler, Shreve and Horton order of each piece and the piece it flows into, `stream_basins` labels the ground of each piece with its place in the list, counted from 1, and `flow_path` follows the water down from a cell
- **Hollows that hold water**: `water_hollows` gives the area, volume, greatest depth, water level and spill cell of each depression of a DEM, full to the point where it spills over, and `height_gaps` the areas without heights that empty one
- **Groundwater**: `groundwater` gives the level and the water balance of one confined or unconfined layer with rain, rivers and wells, lasting or some days after the pumping started. `solute_transport` moves a dissolved pollutant with that flow
- **Storm runoff**: `curve_number_runoff_mm` is the NRCS curve number method, `kirpich_minutes` and `watershed_lag_minutes` give a time of concentration
- **Suitability**: `suitability` brings bands to scores from 0 to 1, by a straight line, a good range or a table of classes, and gives their weighted mean, with no value where a band is ruled out or has no value. `pairwise_weights` gives weights from pairwise comparisons after Saaty (1980), with their consistency ratio and the comparison that fits the others least
- **Best areas**: `best_areas` gives the connected cells over a score, or over the highest score that gives a wanted number of cells, without the patches that are too small, ranked by their mean score
- **Flood depth**: `flood_depth` gives the water depth of the cells below a level that are connected to given cells
- **Map algebra**: unary (add, multiply, sqrt, abs, log) and binary (add, subtract, multiply, divide, min, max) operations
- **Reclassification**: value ranges mapped to class values
- **Polygonize**: connected runs of equal cells traced as polygon rings with holes, for a classified raster
- **Rasterize**: polygons burnt onto a grid by cell centre, holes cut out, the inverse of polygonize
- **Focal statistics**: moving-window min/max/mean/sum/std/median/majority/range over a square or circular neighbourhood
- **Despeckling**: Lee, Kuan, Frost and Gamma MAP filters for radar backscatter in linear power, over a square window
- **Zonal statistics**: per-zone summary of one raster grouped by the labels of another
- **GeoTIFF I/O**: read and write GeoTIFF rasters with origin, pixel size and every GeoKey. `GeoTiffMetadata::geo_keys` holds the GeoKeyDirectory with its double and ascii params as typed keys, written back unchanged, so a CRS with no EPSG code (ProjectedCSTypeGeoKey 32767, user-defined) survives a read and a write. `GeoKeyDirectory::epsg` gives the code when the file names one, and `GeoKeyDirectory::geographic` and `GeoKeyDirectory::projected` build the keys for a code of that kind. terrano carries the keys and does not interpret projection parameters. The reading is done by [geotiff-reader](https://github.com/GeoLang/geotiff-reader), and `GeoTiffMetadata`, `GeoKeyDirectory`, `GeoKey`, `GeoKeyValue`, `SampleFormat` and `CogLevel` are its types, re-exported
- **Multi-band rasters**: `BandedRaster` holds RGB/RGBA or any band set on one grid, written and read as a multi-band GeoTIFF in any `SampleFormat`
- **Cloud Optimized GeoTIFF (COG)**: tiled writing with overview pyramids (raw, deflate, LZW or ZSTD, with the horizontal or floating-point predictor), validated in CI against GDAL's `validate_cloud_optimized_geotiff.py` (full check, overviews asserted), and windowed reads through the `RangeRead` trait (`CogReader` fetches only the tiles a window touches, so an implementation backed by HTTP `Range` requests reads a remote file). Writes any `SampleFormat` (u8, i8, u16, i16, u32, i32, f32, f64) with the geo tags, GDAL_NODATA, and the IFD and tile ordering the COG spec calls for. `CogReader` decodes through geotiff-reader's `CogReader` and returns terrano rasters. It reads real-world COGs and the striped GeoTIFFs `gdal_translate` writes by default, classic or BigTIFF: uncompressed, deflate, LZW, ZSTD, JPEG or WebP tiles or strips, horizontal and floating-point predictors, integer and float sample types, pixel- or band-interleaved. JPEG covers 8 bit greyscale, RGB and YCbCr, and YCbCr reads as RGB the way GDAL returns it. By default JPEG decodes through the pure Rust zune-jpeg, whose YCbCr upsampling and colour conversion differ from GDAL's by a few levels. Native builds with the `turbojpeg` feature, which turns on geotiff-reader's, decode JPEG through libjpeg-turbo with fancy upsampling and the accurate integer DCT, as GDAL does. The feature builds libjpeg-turbo from source, so it needs cmake and a C compiler, plus nasm on x86_64 for the SIMD code. WebP covers lossy and lossless 3 or 4 band files. `read_window_bands` widens to f64 with GDAL nodata as NaN, and `read_window_typed` keeps the file's sample type. Reads and writes the TIFF ColorMap of a paletted u8 or u16 COG. `write_cog_bands` writes multi-band COGs pixel-interleaved, and `CogReader::read_window_bands` reads them back. `write_cog_tiles` writes the same file one tile at a time from a callback that returns each tile's raw samples, coarsest level first, so an image larger than memory needs only one tile in memory at a time. The caller builds the overviews, and the output must be seekable because the IFDs are written last into space reserved at the start. The writer runs in the browser too, via `writeCog` and `writeCogBands` in terrano-wasm
- **GRIB2**: `grib::scan_grib` lists every field of a GRIB2 file, numbered the way ecCodes numbers the fields of multi-field messages, with the regular lat/lon grid (template 3.0) parsed. `grib::decode_grib_field` decodes a simple-packed field to its values in file order, NaN at bitmap holes, and other packings return an error naming the template. GRIB edition 1 is refused.
- **Gap filling**: `GapFill` fills the cells of a date without a value from the nearest clear dates before and after it, weighted by the days to each
- **Series of one cell**: `TrendTest` (Theil-Sen slope with the Mann-Kendall test), `departure_of` (standard deviations from the years before), `season_of` (start, peak and end of a growing season)
- **Browser build**: `terrano-wasm` is a wasm-bindgen surface over terrano-core taking flat f64 buffers with NaN for cells without a value: `slope`, `aspect`, `hillshade`, `reclassify`, `bandMath`, `contours`, `polygonize`, `rasterize`, `focalStats`, `zonalStats`, `viewshed`, `floodDepth`, `removeDepressions`, `flowDirection`, `contributingArea`, `drainageBasins` and `writeGeotiff`. `wasm-pack build crates/terrano-wasm --target web --release` makes the package. terrano-core without the `turbojpeg` feature depends only on thiserror, flate2, weezl, ruzstd and geotiff-reader, which also depends on zune-jpeg and image-webp, so it builds for `wasm32-unknown-unknown` with no C toolchain

## Usage

```rust
use terrano_core::{
    Raster, slope, hillshade, aspect, contours, polygonize, reclassify, fill_sinks,
    flow_direction, flow_accumulation, watershed, viewshed, read_geotiff, write_geotiff,
};

// Read a DEM from bytes
let bytes = std::fs::read("elevation.tif").unwrap();
let (dem, meta) = read_geotiff(&bytes).unwrap();

// Terrain derivatives
let slopes = slope(&dem);
let hs = hillshade(&dem, 315.0, 45.0);
let asp = aspect(&dem);

// Contour lines every 10m, starting at 0
let lines = contours(&dem, 10.0, 0.0);

// Classified raster to polygons
let regions = polygonize(&reclassify(&dem, &[(0.0, 500.0, 1.0), (500.0, 2000.0, 2.0)]));

// Hydrology
let flow_dir = flow_direction(&fill_sinks(&dem));
let accumulation = flow_accumulation(&flow_dir);
let basins = watershed(&flow_dir);

// Cells visible from 2 elevation units above cell (100, 100), out to 5000 map units
let seen = viewshed(&dem, 100, 100, 2.0, 5000.0);

// Write output
let mut out = std::fs::File::create("slopes.tif").unwrap();
write_geotiff(&slopes, &meta, &mut out).unwrap();
```

## COG sample formats

`CogParams::format` picks the sample type, `SampleFormat::F64` by default. An
8-bit image written as `U8` is an eighth the size of the same image as `F64`.
In terrano-wasm, `writeCog` takes the format as a string, `"u8"` through `"f64"`.

```rust
use terrano_core::{CogParams, SampleFormat, write_cog};

let params = CogParams {
    format: SampleFormat::U8,
    nodata: Some(255.0.into()),
    ..CogParams::default()
};
```

`I64`, `U64`, `CI16`, `CI32`, `CF32` and `CF64` samples do not fit an f64. They are
written from a `TypedBand` through `typed_tile_bytes` and `write_cog_tiles`, and
`write_cog` refuses them.

A `Raster` holds f64, so `write_cog` and `write_cog_bands` convert to a
narrower format on the way out. Values round to the nearest whole number and clamp to
the format's range, so an out-of-range sample is pinned to the nearest end
rather than wrapping. Overviews are averaged in f64 and only rounded when a
tile is encoded, which is why a u32 pyramid does not overflow.

Nodata means different things per format:

- On `F32` and `F64`, `nodata` is substituted for NaN samples and declared in
  GDAL_NODATA. `None` writes no tag and leaves NaN in the file. An `F32` nodata
  has to survive the narrowing, so `0.1` is rejected and `-9999.0` is fine.
- On the integer formats there is no NaN, so nodata is an ordinary sample value
  set aside to mean absent. It has to be whole and inside the format's range,
  and every NaN in the source is written as it. `None` declares no absent value
  at all: a NaN sample is then an error rather than a silent zero, and only the
  padding past the image edge is filled with zero.

On integer formats a block average can round onto the
nodata value, which turns a cell of real data into an absent one in that
overview level. Pick a nodata at the edge of the range, not in the middle of
the data.

A `TypedBand` holds one band in its own sample format: an integer format with an
optional sentinel, f32 with NaN as absent, an f64 `Raster`, or a complex format
whose optional nodata is compared with the real part. `to_raster` widens a band to
f64 and fails for 64 bit integers and complex samples.
`CogReader::read_window_typed` returns one per band without widening.
Integer pixels outside the image, in tiles with no bytes and under a
transparency mask hold the sentinel, or 0 when the file declares no nodata,
as GDAL reads them. An integer file with a mask and no nodata is an error,
because no value is left to mark the masked pixels. `typed_tile_bytes` turns
typed bands into the tile bytes `write_cog_tiles` takes, padding with the
sentinel, 0 or NaN.

`CogParams::palette` takes 2^bits red, green and blue entries from 0 to 65535
for a one-band u8 or u16 COG and writes them as a TIFF ColorMap with
PhotometricInterpretation 3. GDAL scales an 8-bit colour table by 257 when it
writes one. `CogLevel::palette` reads the ColorMap back.

## Plain GeoTIFF

For reads, `CogReader::with_overview_file` and `with_mask_file` accept GDAL
`.ovr` and `.msk` sidecars supplied by the caller. An external overview or
mask applies when the TIFF lacks the corresponding internal data.

`write_cog_tiles` with `overview_levels: 0` writes a GeoTIFF without
overviews, the file `gdal_translate -co` writes. `CogParams::compression` is
`None`, `Deflate`, `Lzw` or `Zstd`, and `CogParams::predictor` is `Horizontal`
(PREDICTOR=2) or `FloatingPoint` (PREDICTOR=3, f32 and f64 only) on a
compressed file. With `striped: true`, `tile_width` is the image width and
`tile_height` the rows per strip, and the last strip holds only the rows
left. ZSTD runs through ruzstd's fastest level, close to zstd level 1, so the
file is larger than GDAL's at its default level 9.

## CLI

The `terrano` binary runs on a DEM it generates itself and reads or writes no
raster files. Use `terrano-core` for real work. `stats` prints elevation, slope
and aspect at the centre cell, `hillshade` prints the hillshade value there.

```sh
terrano stats --width 10 --height 10
terrano hillshade --azimuth 315 --altitude 45
```

## License

AGPL-3.0-or-later, see [LICENSE](LICENSE).

Copyright (C) 2026 Grok Image Compression Inc.
