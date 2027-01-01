# Changelog

All notable changes to this project will be documented in this file.

## [Unreleased]

### Fixed

- 2026-12-28: `viewshed` lowers the ground with distance by the curvature of the earth, less 1/7 for the refraction of light, as `gdal_viewshed` does: 0.6 m at 3 km and 168 m at 50 km. Ground past the horizon was visible. The cell size, the elevations and the radius have to be in metres.
- 2026-12-22: `CogReader` takes a later IFD as an overview only when it is marked as one, and refuses a JPEG or WebP block whose header size is not its tile's. geolang-geotiff-reader is at 0.3.1.
- 2026-12-17: `hillshade` is brightest on slopes that face the light. The sun altitude's sine and cosine were swapped and the light came from the wrong side, so relief looked inverted and flat ground got brighter as the sun went down.
- 2026-12-17: terrano-wasm's `hillshade`, `slope` and `aspect` take `cell_size_x` and `cell_size_y` where they took one `cell_size`. A raster in degrees has narrower cells east to west than north to south, so its north to south gradients came out twice too steep at 60 degrees latitude.

### Added

- 2027-01-01: `viewshed` takes the rows to compute, so that several threads or workers can share a raster. `0..dem.height()` computes all of it.
- 2026-12-31: `BandMath` computes a band from a formula, and `gdaldem_slope`, `gdaldem_aspect` and `gdaldem_hillshade` give the values of GDAL's `gdaldem`. The browser build has these, viewsheds, flood depth, drainage and `writeGeotiff`, and takes NaN for cells without a value. CI builds it.
- 2026-12-30: `groundwater` gives the level and the water balance of one confined or unconfined layer with rain, rivers and wells, lasting or some days after the pumping started. `solute_transport` moves a dissolved pollutant with that flow. `Error::NoSolution` is new.
- 2026-12-30: `heights_from_contours` makes a DEM from contour lines and spot heights. The surface stays within the two contours around it, also beside walls and at the edge of the plan.
- 2026-12-30: `valley_flatness` is the index of flat valley floors MRVBF of Gallant and Dowling (2003).
- 2026-12-30: `raise_walls` puts walls along lines into a DEM, by a height above the ground or up to a level, without gaps at the corners of cells.
- 2026-12-30: `carve_lines` cuts lines into a DEM so that the ground along them never rises, and `blocked_crossings` gives the height of the dam where a road crosses a stream.
- 2026-12-30: `label_patches`, `measure_patches`, `PatchStatistics` and `ClassDiversity` give the patches of a raster of classes with their size, perimeter, shape and distance to the nearest patch of their class, and the diversity of the classes. `FocalStat` has `Richness`, `Shannon`, `Simpson` and `Pielou`.
- 2026-12-30: `forest_fragmentation` classifies forest cells as interior, perforated, edge, transitional, patch or undetermined after Riitters and others.
- 2026-12-30: `fire_spread` gives the rate, heading and eccentricity of a surface fire from a DEM, the 53 standard fuel models, wind and fuel moisture. `fire_arrival_minutes` gives the minutes it needs to each cell, and `LeastCosts::path_to` its way.
- 2026-12-30: `PointOnTerrain` gives the horizon and the sun of one cell of a DEM: the height of the horizon in a direction, how far the heights reach there, and when the sun is above the terrain on a date. `solar_energy_of_period` sums the clear sky energy of all days between two dates from at most 13 declinations of the sun.
- 2026-12-30: `water_hollows` gives the area, volume, greatest depth, water level and spill cell of each depression of a DEM, full to the point where it spills over, and `height_gaps` the areas without heights and the volume of the hollow each one empties.
- 2026-12-30: `Histogram` splits values into two groups after Otsu and finds the limit between water and land in a water index, or reports that there is none. `tasseled_cap` has the weights for Landsat 8 and 9 and Sentinel-2. `DayOfWeather::reference_evapotranspiration` and `hargreaves_evapotranspiration` are the equations of FAO 56.
- 2026-12-30: `largest_deviation`, `slope_position` and `height_percentile` say where a cell lies in the ground around it, over windows of any size. `fitted_profile_curvature` and `fitted_tangential_curvature` fit a quadratic surface to a window, after Wood.
- 2026-12-30: `smooth_terrain` takes the noise out of a DEM and keeps its ditches, banks and ridges, after `FeaturePreservingSmoothing` of WhiteboxTools.
- 2026-12-30: `suitability` gives scores from 0 to 1 for several bands and their weighted mean, with no score where a band is ruled out or has no value. `pairwise_weights` gives weights from pairwise comparisons after Saaty with their consistency ratio, and `best_areas` the connected cells over a score or for a wanted total, ranked by mean score.
- 2026-12-30: `wetness_index` gives the logarithm of the area drained per metre of contour over the slope. `landslide_rain` gives the steady rain at which the soil of a `HillsideSoil` slides, after Montgomery and Dietrich.
- 2026-12-30: `StreamNetwork` cuts streams at their junctions and gives each piece its Strahler, Shreve and Horton order and the piece it flows into. `stream_basins` labels the ground of each piece, and `flow_path` follows the water from a cell.
- 2026-12-28: `TrendTest`, `departure_of` and `season_of` compute the trend with its significance, the unusual year and the growing season of one cell.
- 2026-12-28: `nearest_stream`, `basin_above` and `basin_relief` give the basin above a point with its longest flow path, slope and height curve. `curve_number_runoff_mm`, `kirpich_minutes` and `watershed_lag_minutes` are the NRCS curve number method and two times of concentration.
- 2026-12-27: `sun_on_slopes` gives the cosine of the angle between the sun and each slope of a DEM, and the cells without direct light, for one position of the sun.
- 2026-12-27: `flood_depth` gives the water depth of the cells below a level that are connected to given cells, and `height_above_drainage` each cell's height above the stream cell its flow reaches.
- 2026-12-27: `runoff` gives the water depth, the discharge leaving each cell and the discharge per metre of width at the end of a storm over a DEM, the same on any number of threads, and `estimated_runoff_cell_steps` how long a run takes.
- 2026-12-27: `GapFill` fills the cells of one date from the nearest clear dates before and after, weighted by days, up to a longest gap, and gives the days to the nearest clear date.
- 2026-12-27: `ls_factor` gives the slope length and steepness factor of the soil loss equation RUSLE by the method of Desmet and Govers (1996), corrected for flow to diagonal neighbours. Cells steeper than 60 percent are nodata.
- 2026-12-27: `cumulative_cost` and `walking_time` give the least accumulated cost over a cost raster and the walking time over a DEM from start cells, and `LeastCosts::path_to` the cheapest path to a cell.
- 2026-12-27: `breach_depressions` cuts the path out of each depression that removes the least ground, for use before `fill_sinks`. `multiple_flow_accumulation` splits each cell's flow over all its lower neighbours by slope to the fifth power.
- 2026-12-27: `geomorphon` classifies a DEM into the ten landforms of Jasiewicz and Stepinski (2013), with `Landform` for the codes 1 to 10 and 0 as nodata.
- 2026-12-27: `profile_curvature` and `tangential_curvature` give the curvature down the slope and across it, per map unit, convex positive.
- 2026-12-27: `daily_sun` gives the clear sky solar energy in Wh/m2 and the hours of direct sun of one day for each cell of a DEM, with terrain shadows.
- 2026-12-22: `despeckle(raster, radius, filter)` filters radar speckle in linear power with `DespeckleFilter::Lee`, `Kuan`, `Frost` or `GammaMap`. Nodata cells stay nodata and have no part in their neighbours' windows. `GammaMap` gives nodata for some negative cells, where its equation has no real solution.
- 2026-12-17: `slope_with_spacing`, `aspect_with_spacing` and `hillshade_with_spacing` take a `CellSpacing { x, y }`. `slope`, `aspect` and `hillshade` use the raster's cell size for both.
- 2026-12-17: `TypedBand` has `I64`, `U64`, `CI16`, `CI32`, `CF32` and `CF64`, which `CogReader::read_window_typed` and `read_window_masked` return and `typed_tile_bytes` writes, sample for sample. `write_cog`, which takes f64 cells, refuses these formats. geolang-geotiff-reader is at 0.3.0.
- 2026-12-13: `CogReader::rpc_coefficients` returns geolang-geotiff-reader's `RpcCoefficients` from the GeoTIFF RPCCoefficientTag, and `RpcCoefficients` is re-exported. geolang-geotiff-reader is at 0.2.4.
- 2026-12-11: `CogReader::with_overview_file` and `CogReader::with_mask_file` pass a GDAL `.ovr` or `.msk` to geolang-geotiff-reader's. geolang-geotiff-reader is at 0.2.3.
- 2026-12-11: `CogReader::with_geotransform` passes a geotransform to geolang-geotiff-reader's. geolang-geotiff-reader is at 0.2.2, which also reads LERC and CCITT blocks.
- 2026-12-11: `CogParams::mask` writes an internal transparency mask after each level's image IFD, as `gdal_translate`
  writes one from `-mask`: 1 bit, deflate, NewSubfileType 4, plus 1 on overviews. `encoded_mask_tile` encodes a mask
  tile, and `CogReader::read_window_masked` returns `MaskedBands { bands, valid }`. geolang-geotiff-reader is at 0.2.1.

### Changed

- 2026-12-27: `contours` joins the segments of a level in a time that grows with their number and not with its square, so 512 x 512 cells of noise take 0.2 s where they took 53. The lines, their points, order and direction are the same. The cells are gone over once and not once for each level, so one cell of -32768 in level ground no longer takes minutes at 1 m between lines.
- 2026-12-27: `focal_stats` takes time by the window's side and not its area. On one ARM core a cell of a median of radius 50 takes 0.3 microseconds where it took 127, and one of a mean 0.04 where it took 16. `Min`, `Max`, `Range`, `Median` and `Majority` give the same values as before, `Mean`, `Sum` and `Std` differ by rounding only. A window's value is the same bit for bit in any raster that includes the whole window.
- 2026-12-17: `TypedBand::to_raster` returns a `Result` and fails for 64 bit integer and complex bands, which do not fit f64 cells. `TypedBand::integer_nodata` is `declared_nodata`. It and `CogParams::nodata` are a `Nodata`, which is exact for 64 bit integers, and `From<f64>` makes one.
- 2026-12-17: the horizontal predictor on cf64 samples is refused, as libtiff refuses it.
- 2026-12-17: the COG writer adds no GTRasterTypeGeoKey to empty `geo_keys`. GDAL read such a file as one with an unnamed LOCAL_CS.
- 2026-12-11: rust-version is 1.92, which geolang-geotiff-reader needs for its CCITT decoder.
- 2026-12-11: `write_cog_encoded_tiles` takes `EncodedTile { image, mask }` items, where it took encoded bytes.
- 2026-12-10: `CogReader::meta()` returns a `Result`, failing for a GeoTIFF without a pixel grid, and `georeferencing()` and `geo_keys()` give what such a file has. `Georeferencing`, `GT_RASTER_TYPE_KEY` and `RASTER_PIXEL_IS_AREA` are re-exported from geolang-geotiff-reader. geolang-geotiff-reader is at 0.2.0.

### Removed

- 2026-12-30: `RasterStack` with its composites, change detection and normalized difference, and the wasm exports `fillSinks`, `applyUnary` and `applyBinary`, which nothing called.
- 2026-12-28: `RasterStack::linear_trend`, `anomaly_zscore` and `phenology`, which gave no significance and wrong season dates.
- 2026-12-09: the `netcdf` module. geoplumb reads NetCDF through netcdf-reader, and nothing else called it.

### Added

- 2026-12-09: the writer compresses with LZW (TIFF code 5) through weezl and ZSTD (code 50000) through ruzstd at
  its fastest level, beside deflate, and applies the horizontal (2) or floating-point (3) predictor first.
  `CogParams::striped` writes strips as wide as the image with `tile_height` rows each and a short last strip, the
  layout `gdal_translate` writes by default. `CogParams::overview_levels` at 0 with tiles or strips writes a plain
  GeoTIFF, so the COG writer also covers `gdal_translate -co COMPRESS=LZW|ZSTD|DEFLATE -co PREDICTOR=2|3
  [-co TILED=YES]`. Strips with overviews or a width other than the image's, a predictor without compression, and
  the floating-point predictor on integer samples are refused. weezl 0.1 and ruzstd 0.9 are the versions
  geotiff-reader already decodes with.
- 2026-12-09: `write_cog_encoded_tiles` writes a COG from tiles encoded elsewhere, in the
  order `cog_tile_order` gives, and `encoded_tile` deflates a tile when the params ask for
  it, so a caller can encode tiles on several threads. `write_cog_tiles` runs on the three.
  flate2 is built with its zlib-rs backend, which every crate in the build then shares,
  geotiff-reader's inflate included.
- 2026-12-09: geotiff-reader is `geolang-geotiff-reader` 0.1.0 from crates.io, the version
  projicio-core 0.2.1 takes, where it was the git rev 5ae9d44. The crate code is the same.
- 2026-12-04: geotiff-reader moves from 34b82a5 to 5ae9d44, the rev projicio aa80cd9 pins,
  which reads big-endian TIFF and BigTIFF.
- 2026-11-30: geotiff-reader moves from 743a653 to 34b82a5, the rev projicio pins, so
  terrano's re-exported `GeoKeyDirectory` is the type projicio's `Crs::from_geokeys` and
  `to_geokeys` take. `Error::Unsupported` carries geotiff-reader's error of that name, raised
  for codecs outside its list and GDAL_METADATA it cannot parse, where these were
  `Error::Format`.
- 2026-11-27: `CogReader` reads JPEG tiles and strips (TIFF compression 7,
  GDAL's `COMPRESS=JPEG`) of 8 bit greyscale, RGB or YCbCr samples, joining
  the shared JPEGTables to each block and returning YCbCr as RGB the way GDAL
  does, and WebP tiles and strips (TIFF compression 50001, GDAL's
  `COMPRESS=WEBP`), lossy or lossless with 3 or 4 bands, through the pure Rust
  `zune-jpeg` and `image-webp` decoders. 12 bit JPEG and a predictor with
  either compression are errors at open.
- 2026-11-27: terrano-core's `turbojpeg` feature, off by default, decodes
  JPEG tiles and strips through libjpeg-turbo with fancy upsampling and the
  accurate integer DCT, so native builds read JPEG COGs as GDAL does. Without
  it zune-jpeg decodes them, and YCbCr pixels can differ from GDAL's by a few
  levels. The feature builds libjpeg-turbo from source and needs cmake and a
  C compiler, plus nasm on x86_64 for the SIMD code.
- 2026-11-27: `CogReader` opens BigTIFF (TIFF version 43), which GDAL writes
  for outputs past 4 GB or with `BIGTIFF=YES`: 8 byte entry counts, value
  fields and offsets, and LONG8 tile and strip offsets.
- 2026-11-27: `CogReader` reads ZSTD tiles and strips (TIFF compression
  50000, GDAL's `COMPRESS=ZSTD`), with either predictor, through the pure
  Rust `ruzstd` decoder. The minimum Rust version is 1.87, which `ruzstd`
  0.9 needs.
- 2026-11-27: `CogReader` reads band-interleaved files
  (PlanarConfiguration 2), which `gdal_translate` writes when its source is
  band-interleaved, as every single-band COG is. A window fetches each touched
  block once per band.
- 2026-11-27: `CogReader` opens striped GeoTIFFs, the layout
  `gdal_translate` writes by default. Each strip reads as a block one image
  wide and RowsPerStrip tall, through the same compressions and predictors
  as tiles, and a window fetches only the strips it touches.
- 2026-11-26: `TypedBand` holds one band in its file's sample format: a
  `SampleGrid<T>` plus an optional sentinel for each integer format, a
  `SampleGrid<f32>` with NaN as absent, or a `Raster` for f64.
  `TypedBand::is_absent` marks absent cells and `TypedBand::to_raster` widens
  to f64 with absent cells as NaN, borrowing the `Raster` of an f64 band.
  `CogReader::read_window_typed` reads a window without widening: integer
  pixels outside the image, in tiles with no bytes and under a transparency
  mask hold the GDAL_NODATA value, or 0 with none, and a declared float
  nodata becomes NaN. An integer level with a mask and no GDAL_NODATA is an
  error. `typed_tile_bytes` builds a `write_cog_tiles` tile from typed bands.
- 2026-11-26: `CogLevel::palette` returns the TIFF ColorMap of a paletted
  file, and `CogParams::palette` writes one with PhotometricInterpretation 3
  on every level of a one-band u8 or u16 COG.
- 2026-11-26: `CogLevel::sample_format`, `compression`, `predictor` and
  `nodata` return what a level's IFD declares, so a caller can print what
  `gdalinfo` prints.
- 2026-11-26: `CogReader` reads LZW tiles (TIFF compression 5), the default of
  `gdal_translate -of COG`, with and without predictor 2 or 3, through the
  `weezl` crate.
- 2026-11-05: `write_cog_tiles` writes a COG one tile at a time from a
  callback, coarsest level first, into a seekable writer, and produces the same
  bytes as `write_cog_bands` for the same tiles. `SampleFormat::encode` and
  `SampleFormat::decode` are public so a caller can build those tiles.

### Changed

- 2026-12-09: `CogParams::deflate` is `CogParams::compression`, a `Compression` of `None`, `Deflate`, `Lzw` or
  `Zstd`, and `CogParams` gains `predictor` and `striped`. `encoded_tile` takes the band count, which the
  predictor needs.

- 2026-11-28: TIFF and GeoTIFF reading lives in the MPL-2.0 crate
  [geotiff-reader](https://github.com/GeoLang/geotiff-reader), which
  terrano-core depends on. `CogReader`, `RangeRead`, `read_geotiff` and
  `read_geotiff_bands` keep their signatures and convert its output to
  terrano rasters. `CogLevel`, `GeoKey`, `GeoKeyDirectory`, `GeoKeyValue`,
  `GeoTiffMetadata` and `SampleFormat` are geotiff-reader's types, re-exported.
  terrano-core's `turbojpeg` feature turns on geotiff-reader's.
  `GeoTiffDirectories`, which reads every IFD of a GeoTIFF such as PROJ's datum
  shift grids, is in geotiff-reader only. The writers stay in terrano-core.
- 2026-11-27: `GeoTiffMetadata::epsg` and `CogParams::epsg` are replaced by
  `geo_keys: GeoKeyDirectory`, every key of the GeoKeyDirectory with its
  GeoDoubleParams and GeoAsciiParams values as `GeoKey { id, value }`, where
  `GeoKeyValue` is a `Short`, `Doubles` or `Ascii`. The readers keep every key
  and the writers write them back, so a CRS with no EPSG code survives a copy.
  `GeoKeyDirectory::epsg()` returns the ProjectedCSTypeGeoKey code, or the
  GeographicTypeGeoKey code when the model is not projected, and `None` for 0,
  32767 (user-defined), the private range or no key.
  `GeoKeyDirectory::geographic(code)` and `GeoKeyDirectory::projected(code)`
  build the keys for a code, the caller stating the kind. terrano used to guess
  it from the code, geographic from 4000 to 4999 in `write_cog` and below 5000
  in `write_geotiff`, which is wrong both ways in EPSG (7844 is geographic, 4087
  projected). A PixelIsPoint file reads back with GTRasterTypeGeoKey
  PixelIsArea, since the origin moves to the pixel corner. `write_cog` adds
  GTRasterTypeGeoKey PixelIsArea when the keys have none, so its output is
  unchanged for a code given the kind the old range gave it, and so is
  `write_geotiff` output. terrano-wasm's `writeCog` and `writeCogBands` still
  take an EPSG number and keep the 4000 to 4999 rule.
- 2026-11-26: `CogParams` has a `palette` field, so a struct literal without
  `..CogParams::default()` has to set it.
- 2026-11-26: a `ContourLine` carries its `level_index` and its vertices as
  `ContourVertex` values: the cell the crossing starts from (`row`, `col`) and
  the fraction of the way to the next cell's center (`row_fraction` or
  `col_fraction`). `ContourVertex::cell_position` gives the fractional column
  and row, measured down from the first row, where vertices used to be x and y
  in cell-size units up from the last row. `ContourSegment` is no longer
  public.
- 2026-11-26: `grib::scan_grib` returns a `GribField` per field instead of a
  `GribMessage` per message, so a message holding several fields lists each,
  numbered as ecCodes numbers them, and `decode_grib_message` is
  `decode_grib_field`, returning the values in file order as a `Vec<f64>`.
  `GridDefinition` holds the template, the point count and a `LatLonGrid` for a
  regular template 3.0 grid. `ProductDefinition::forecast_time` is signed and
  `level_value` is `None` where the file marks it missing. A GRIB edition 1
  message is an error instead of being skipped.
- 2026-11-26: `netcdf::read_netcdf_variable` is replaced by
  `netcdf::read_netcdf_values`, which reads a whole variable or, given indices
  for its leading dimensions, one slice of it, as a `Vec<f64>` with CF packing
  applied. `NetCdfMetadata` carries the record count, `Variable::is_record`
  marks variables on the unlimited dimension, and `AttributeValue::Byte` holds
  `i8`.
- 2026-11-04: CI and the release workflow call the reusable workflows in
  `GeoLang/.github`. The `terrano-<target>.tar.gz` archives are unchanged.

### Fixed

- 2026-11-28: `CogReader` refuses an IFD chain that loops back, where it
  used to loop forever, and refuses more than 1048576 IFDs, IFDs of more than
  4096 entries, images over 2147483647 pixels a side and block counts or sizes
  that overflow. It stops inflating a deflate tile one byte past the tile's
  size, and a `&[u8]` source refuses an offset past its end on wasm32 instead
  of truncating it.
- 2026-11-27: `CogReader` undoes the floating-point predictor on
  pixel-interleaved multi-band files as libtiff does, adding each byte to the
  byte one pixel back. Every pixel of such a file used to read wrong.
- 2026-11-26: `fill_sinks` raises a filled or flat cell to `f64::next_up` of
  the cell it spills into (Barnes, Lehman and Mulla's epsilon priority flood)
  instead of to the same level, so `flow_direction` gives it a direction and
  accumulation runs through lakes to their outlet. Cells next to nodata are
  outlets like the raster edge. `flow_accumulation` passes each cell's count
  to its receiver in topological order, linear in cells where it used to walk
  every cell's whole path to the outlet. `stream_order` raises the order by one
  only where two or more tributaries share the highest incoming order, so
  tributaries of order 1, 1 and 2 give 2 whatever order they arrive in. When
  every downhill slope from a cell rounds to 0, as on a filled flat at 0.0,
  `flow_direction` picks the neighbour with the steepest fall by comparing
  falls times distances, so sea-level flats drain too. The minimum Rust version
  is 1.86, for `f64::next_up`.

- 2026-11-26: `contours` computes each level as `base + index * interval`
  instead of adding the interval up from the window's lowest level, so two
  windows of one raster get the same level, and a crossing on a cell edge two
  windows share is the same fraction in both. A saddle square pairs its top
  edge with its right and its bottom edge with its left whatever its corner
  values, which is what gdal_contour draws, and keeps the higher ground on the
  left of every segment like the other cases. It used to pick the pairing from
  the mean of the corners, joining the two low corners when that mean was high.
- 2026-11-26: the GRIB2 reader reads real files. The grid definition section
  was read three octets off and refused any 72-byte template 3.0 section, signed
  values (scales, first and last latitude and longitude, forecast time, level
  scale) are read as sign and magnitude instead of two's complement, and a
  bitmap marks points with no value as NaN, indicator 254 reusing the previous
  field's bitmap.
- 2026-11-26: the NetCDF reader places record variables by the record count
  and the padded record size instead of reading the unlimited dimension as
  length zero and underflowing, reads `missing_value` as well as `_FillValue`,
  compares them exactly, reads NC_BYTE as signed and returns an error for an
  unknown type or dimension id instead of guessing. A cell size guessed from
  the coordinate units, 1.0 when none matched, is no longer returned.

- 2026-11-05: `CogReader` sizes an overview with no ModelPixelScale tag from the
  ratio of its dimensions to the full image, so `select_level` picks GDAL
  overviews. A full-resolution IFD with no ModelPixelScale or ModelTiepoint is
  an error at open. `CogReader` and `read_geotiff_bands` move the origin of a
  PixelIsPoint file by half a pixel to the corner of the first pixel.
- 2026-11-05: `CogReader` applies GDAL internal transparency masks of 1 or 8
  bits, so masked pixels read back NaN at every level, and reads TileByteCounts
  stored as SHORT. `CogReader::open` returns an error for a file whose masks do
  not cover every level. `CogReader` reads an image tile with no bytes as NaN
  if the file declares nodata and as zero otherwise, and requests no
  zero-length range for it. `CogReader` and `read_geotiff_bands` honour nonzero
  tiepoint raster coordinates I and J.

## [0.3.0] - 2026-10-28

### Changed

- 2026-10-28: `RangeRead::read_range` and `read_ranges` take `&self`, and so
  do `CogReader::read_window` and `read_window_bands`, so one reader serves
  concurrent window reads without a lock. The `File` impl reads at an offset
  instead of seeking. This breaks every `RangeRead` impl, which drops its
  `&mut`.

- 2026-09-16: Public docs match the code. `watershed` takes a flow direction
  raster and finds its own pour points, so neither file says pour points go in.
  The docs page drops "clone-on-write semantics", which `Raster` does not have,
  names the two CLI subcommands that exist instead of implying a synthetic DEM
  command, and carries the CI badge rather than a hardcoded green one.

## [0.2.0] - 2026-09-02

### Added

- `viewshed` (2026-08-24): line-of-sight visibility from an observer cell. A ray
  runs from the eye to every cell inside the radius, sampling the terrain
  bilinearly once per row or column it crosses, and the cell is hidden when a
  sample stands at a steeper elevation angle than the target. Cells are
  `VIEWSHED_VISIBLE` or `VIEWSHED_HIDDEN`, and nodata past the radius, on cells
  the DEM has no elevation for, and everywhere when the observer cell has none.
  A sample exactly on the line of sight grazes it, so a flat surface stays
  visible from an eye at ground level, and a nodata sample blocks nothing.

- COG validation in CI (2026-08-14): a `cog-validate` job writes a single-band
  f32 and a multi-band u8 COG through the `validation_cog` example, runs GDAL's
  `validate_cloud_optimized_geotiff.py --full-check` on both, and asserts the
  overviews via gdalinfo, since the validator only warns when a tiled file has
  none. The README's validation claim was one manual run until now.

- `writeCogBands` in `terrano-wasm` (2026-08-13): multi-band COG encoding from
  the browser, over one flat f64 buffer holding the bands end to end plus a
  band count, so band `b` starts at `b * width * height`. It fronts
  terrano-core's `write_cog_bands`, writing pixel-interleaved tiles with
  SamplesPerPixel set and overviews block-averaged per band. `writeCog` is now
  this function at one band, so both take the same georeferencing, sample
  format and nodata.

- COG sample formats (2026-08-13): `CogParams::format` writes u8, i8, u16,
  i16, u32, i32, f32 or f64 tiles, matching what the reader already decoded.
  It defaults to f64, so existing callers are unchanged, and an 8-bit image
  written as u8 is an eighth the size it was. `SampleFormat` grew from two
  variants to those eight and now also drives `write_geotiff_bands` and
  `read_geotiff_bands`, which read and write every one of them. `writeCog` in
  `terrano-wasm` takes the format by name, e.g. `"u16"`.

  Samples round to the nearest whole number and clamp to the format's range
  rather than wrapping, and overviews are averaged in f64 and rounded only
  when a tile is encoded. Nodata on an integer format is an ordinary sample
  value set aside to mean absent: it has to be whole and inside the range,
  and NaN samples are written as it. With no nodata declared, an integer file
  rejects NaN samples rather than storing a silent zero. An f32 nodata has to
  survive the narrowing, so a value like 0.1 is rejected. Output for every
  format passes `validate_cloud_optimized_geotiff.py --full-check=yes`, and
  gdalinfo reports the declared type, the nodata value and all three overview
  levels.

- `writeCog` in `terrano-wasm` (2026-08-13): COG encoding from the browser,
  taking a flat f64 buffer plus georeferencing and returning the file bytes.
  terrano-core builds for wasm32-unknown-unknown with no C dependencies,
  flate2 resolving to pure-Rust miniz_oxide, so deflate works there too.

### Fixed

- `write_geotiff` (2026-08-13): built and discarded its output buffer twice
  before the pass that counted, so every call did the work three times.

- `focal_stats`, `zonal_stats` and `rasterize` (2026-08-04): the neighbourhood
  and grouped summaries, plus the polygon burn that feeds them.
  `focal_stats(raster, radius, shape, stat)` reports min/max/mean/sum/std/
  median/majority/range over a square or circular window, clipping at the
  raster edge and skipping nodata neighbours, leaving nodata cells alone
  rather than growing the data area. `zonal_stats(values, zones)` returns one
  `ZoneStats` row per distinct zone label, counting a cell only where both
  grids carry data. `rasterize(polygons, ...)` burns `RegionPolygon`s onto a
  grid by cell centre with holes cut out, the inverse of `polygonize`, which
  is what turns a set of boundaries into a zone raster. Note the y axis
  differs: `polygonize` counts rows downward, `rasterize` reads north-up.
  All three are in `terrano-wasm`; `focalStats` takes no cell size because
  its window is measured in cells, and `zonalStats` returns flat rows of
  [zone, count, min, max, mean, sum, std, median].

- `polygonize` (2026-08-04): raster to vector, the classification counterpart
  to `contours`. Connected runs of exactly equal cells (4-connected, nodata
  bounding them) become `RegionPolygon`s whose rings follow cell corners,
  exterior first then its holes, with collinear runs collapsed so a rectangle
  is five vertices rather than one per cell edge. A region that pinches at a
  corner comes back as one polygon per lobe rather than a self-crossing ring.
  Exposed in `terrano-wasm` flat-encoded as [value, ring_count, (vertex_count,
  x, y, ...) per ring].

- `terrano-wasm` (2026-08-04): wasm-bindgen surface over terrano-core for the
  browser, free functions over flat f64 buffers (hillshade, slope, aspect,
  fill_sinks, reclassify, unary/binary algebra, normalized difference,
  contours flat-encoded as [level, count, x, y, ...]). Built with wasm-pack
  --target web, vendored into viewtopia (src/raster/wasm). `Raster::into_data`
  added so results move out without a copy.

- `RangeRead::read_ranges` reads several byte ranges in one call, results in request order, with a sequential default so existing transports keep working. `CogReader::read_window_bands` now collects every tile a window touches into one `read_ranges` call, so a multiplexing transport fetches them concurrently.
- Multi-band COGs: `write_cog_bands` writes a `BandedRaster` pixel-interleaved (SamplesPerPixel per band, PlanarConfiguration chunky, overviews block-averaged per band), `CogReader::read_window_bands` reads a window back as one `Raster` per band. `CogReader::open` accepts any sample count as long as every band shares one bit depth and sample format. `write_cog` and `read_window` are unchanged, single-band output is byte for byte the same, and `read_window` on a multi-band file errors and names `read_window_bands`.
- `CogReader` decodes real-world single-band COGs: deflate tiles, horizontal and floating-point predictors, uint/int/float sample types widened to f64, GDAL nodata mapped to NaN. `write_cog` optionally compresses tiles with deflate (`CogParams.deflate`).
- `CogReader`: windowed COG reading over a `RangeRead` byte-range seam with overview selection (`select_level`), fetching only the tiles a window touches. `RangeRead` ships for `std::fs::File` and `&[u8]`, remote streaming plugs in via HTTP `Range` requests.

### Fixed

- `write_cog` output is now a real cloud optimized GeoTIFF (2026-08-13), not
  just a tiled one. Overview IFDs carry NewSubfileType, without which GDAL
  read the pyramid as four unrelated pages and reported no overviews at all,
  and tile data is now laid out smallest overview first with full resolution
  last, the order the COG spec requires so a zoomed-out reader can stop early.
  Files pass `validate_cloud_optimized_geotiff.py --full-check` against GDAL
  3.11, single and multi-band, raw and deflate.
- `write_cog` writes GDAL_NODATA, set through the new `CogParams.nodata`, and
  substitutes it for NaN samples so the value the file declares absent is the
  one actually stored. Defaults to `nan`, which is what the writer already
  padded partial edge tiles with. The reader has always mapped the declared
  nodata back to NaN.
- `write_cog` GeoKeyDirectory gained GTModelTypeGeoKey and GTRasterTypeGeoKey
  alongside the CRS key, and multi-band output declares ExtraSamples, which
  silences a libtiff warning on every read of a multi-band terrano COG.
- `write_cog` and `write_cog_bands` no longer require `Seek`, so a browser can
  write straight into a `Vec<u8>`. Oversized images now error instead of
  silently truncating their 32-bit offsets.
- `aspect` (2026-08-06) now delivers its documented compass convention:
  degrees clockwise from north, where it previously returned the raw
  counterclockwise-from-east atan2 angle. Flat cells (zero gradient) keep
  nodata instead of reading as south-facing, the same treatment the
  nodata-gradient ring already got.
- `write_cog` produced files whose tile offsets pointed into IFD bytes (the per-IFD size bookkeeping undercounted the geo arrays), and `pack_geokeys` silently dropped the EPSG code. COGs now carry a valid GeoKeyDirectory and correct tile offsets, verified by read-back tests.

## [0.1.0] - 2026-05-30

### Added

- Initial release.
