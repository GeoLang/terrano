//! Cloud Optimized GeoTIFF (COG) support.
//!
//! Writes COGs with internal tiling, overview pyramids, and all IFDs at
//! the start of the file, and reads them back windowed: [`CogReader`] over
//! a [`RangeRead`] source fetches only the tiles a window touches, so a
//! `Range`-request http transport streams remote files without downloading
//! them. The read side covers real-world cogs and the striped GeoTIFFs
//! `gdal_translate` writes by default, classic or BigTIFF: uncompressed, lzw, deflate or zstd
//! tiles or strips, 8 bit jpeg (greyscale, RGB or YCbCr decoded to RGB) and webp tiles or
//! strips, horizontal and floating-point predictors, integer and float
//! sample types (decoded to f64, nodata mapped to NaN). The writer covers
//! the same sample types through [`CogParams::format`], raw or deflate, and
//! its output passes GDAL's `validate_cloud_optimized_geotiff.py`, which CI
//! runs on every push via the `validation_cog` example.
//!
//! [`write_cog_bands`] writes multi-band files pixel-interleaved
//! (PlanarConfiguration 1), and [`CogReader::read_window_bands`] reads them
//! pixel- or band-interleaved (PlanarConfiguration 2). The
//! single-band [`write_cog`] and [`CogReader::read_window`] are the
//! one-band case of the same pipeline.
//!
//! COG files follow the standard described at <https://www.cogeo.org/>.

use crate::Error;
use crate::banded::BandedRaster;
use crate::geotiff::{
    GeoKeyDirectory, GeoKeyTags, GeoTiffMetadata, Sample, SampleFormat, SampleGrid, TypedBand,
    geo_metadata,
};
use crate::raster::Raster;
use std::io::{self, Seek, SeekFrom, Write};

#[derive(Debug, Clone)]
pub struct CogParams {
    /// Internal tile width (typically 256 or 512).
    pub tile_width: u32,
    /// Internal tile height (typically 256 or 512).
    pub tile_height: u32,
    /// Number of overview levels to generate (0 = none).
    pub overview_levels: u32,
    // write_cog adds GTRasterTypeGeoKey as PixelIsArea when these keys have none
    pub geo_keys: GeoKeyDirectory,
    /// X coordinate of the top-left corner.
    pub origin_x: f64,
    /// Y coordinate of the top-left corner.
    pub origin_y: f64,
    /// Pixel width in map units.
    pub pixel_width: f64,
    /// Pixel height in map units.
    pub pixel_height: f64,
    /// Compress tiles with zlib deflate.
    pub deflate: bool,
    /// Value declared as GDAL_NODATA and substituted for NaN samples.
    ///
    /// On a float format, `None` writes no nodata tag and leaves NaN in the
    /// file, which only readers that treat NaN as absent will understand.
    ///
    /// An integer format has no NaN, so nodata is an ordinary sample value
    /// set aside to mean absent: it has to be whole and inside the format's
    /// range, and every NaN in the source is written as it. With `None` an
    /// integer file declares no absent value at all, so a NaN sample is an
    /// error rather than a silent zero, and only the padding past the image
    /// edge is filled with zero.
    pub nodata: Option<f64>,
    /// Sample type of the tiles, [`SampleFormat::F64`] by default.
    ///
    /// The integer formats round to the nearest whole number and clamp to
    /// their range, both for the source samples and for the block averages
    /// that build the overviews.
    pub format: SampleFormat,
    // tiff ColorMap entries as red, green and blue from 0 to 65535, one per sample value
    pub palette: Option<Vec<[u16; 3]>>,
}

impl Default for CogParams {
    fn default() -> Self {
        Self {
            tile_width: 256,
            tile_height: 256,
            overview_levels: 4,
            geo_keys: GeoKeyDirectory::geographic(4326),
            origin_x: 0.0,
            origin_y: 0.0,
            pixel_width: 1.0,
            pixel_height: 1.0,
            deflate: false,
            nodata: Some(f64::NAN),
            format: SampleFormat::F64,
            palette: None,
        }
    }
}

/// An overview level (reduced-resolution image).
#[derive(Debug, Clone)]
pub struct Overview {
    pub width: usize,
    pub height: usize,
    pub data: Vec<f64>,
    pub factor: u32,
}

/// Generate overview pyramids by averaging 2×2 pixel blocks.
pub fn generate_overviews(raster: &Raster, levels: u32) -> Vec<Overview> {
    let mut overviews = Vec::new();
    let mut src_width = raster.width();
    let mut src_height = raster.height();
    let mut src_data = raster.data().to_vec();

    for level in 0..levels {
        let factor = 2u32.pow(level + 1);
        let dst_width = src_width.div_ceil(2);
        let dst_height = src_height.div_ceil(2);

        if dst_width == 0 || dst_height == 0 {
            break;
        }

        let mut dst_data = vec![f64::NAN; dst_width * dst_height];

        for dy in 0..dst_height {
            for dx in 0..dst_width {
                let sx = dx * 2;
                let sy = dy * 2;

                let mut sum = 0.0;
                let mut count = 0;

                for oy in 0..2 {
                    for ox in 0..2 {
                        let px = sx + ox;
                        let py = sy + oy;
                        if px < src_width && py < src_height {
                            let val = src_data[py * src_width + px];
                            if !val.is_nan() {
                                sum += val;
                                count += 1;
                            }
                        }
                    }
                }

                dst_data[dy * dst_width + dx] = if count > 0 {
                    sum / count as f64
                } else {
                    f64::NAN
                };
            }
        }

        overviews.push(Overview {
            width: dst_width,
            height: dst_height,
            data: dst_data.clone(),
            factor,
        });

        src_width = dst_width;
        src_height = dst_height;
        src_data = dst_data;
    }

    overviews
}

/// Write a raster as a Cloud Optimized GeoTIFF.
///
/// The file layout follows the COG specification:
/// 1. TIFF header (8 bytes)
/// 2. Full-resolution IFD, then overview IFDs by decreasing resolution,
///    each followed by its geo arrays, GeoKey directory, and tile
///    offset/count arrays
/// 3. Tile data, smallest overview first and full resolution last
///
/// All IFD metadata sits at the start of the file, so a reader learns the
/// full layout from one small prefix read, and a viewer that only wants a
/// zoomed-out view stops reading after the overviews.
///
/// Overview IFDs carry NewSubfileType, which is what marks them a pyramid
/// rather than extra pages.
pub fn write_cog<W: Write>(
    raster: &Raster,
    params: &CogParams,
    writer: &mut W,
) -> Result<(), Error> {
    write_bands(&[raster], params, writer)
}

/// Write a [`BandedRaster`] as a pixel-interleaved multi-band COG.
///
/// Same layout as [`write_cog`], with SamplesPerPixel set to the band count
/// and PlanarConfiguration chunky. Overviews are block-averaged per band.
pub fn write_cog_bands<W: Write>(
    bands: &BandedRaster,
    params: &CogParams,
    writer: &mut W,
) -> Result<(), Error> {
    let refs: Vec<&Raster> = bands.bands().iter().collect();
    write_bands(&refs, params, writer)
}

fn write_bands<W: Write>(
    bands: &[&Raster],
    params: &CogParams,
    writer: &mut W,
) -> Result<(), Error> {
    let samples = bands.len();
    let first = bands
        .first()
        .ok_or_else(|| Error::InvalidInput("a cog needs at least one band".into()))?;
    let (width, height) = (first.width(), first.height());
    let per_band: Vec<Vec<Overview>> = bands
        .iter()
        .map(|b| generate_overviews(b, params.overview_levels))
        .collect();
    let overviews = &per_band[0];

    check_nodata(params.format, params.nodata)?;
    check_palette(params, samples)?;
    let geo_tags = params.geo_keys.declaring_pixel_is_area().tags()?;
    let sizes: Vec<(usize, usize)> = std::iter::once((width, height))
        .chain(overviews.iter().map(|ov| (ov.width, ov.height)))
        .collect();
    let mut all_tile_data: Vec<Vec<Vec<u8>>> = Vec::new();
    let planes: Vec<&[f64]> = bands.iter().map(|b| b.data()).collect();
    all_tile_data.push(bands_to_tiles(
        &planes,
        width,
        height,
        params.tile_width as usize,
        params.tile_height as usize,
        params.format,
        params.nodata,
    )?);
    for (i, ov) in overviews.iter().enumerate() {
        let planes: Vec<&[f64]> = per_band.iter().map(|b| b[i].data.as_slice()).collect();
        all_tile_data.push(bands_to_tiles(
            &planes,
            ov.width,
            ov.height,
            params.tile_width as usize,
            params.tile_height as usize,
            params.format,
            params.nodata,
        )?);
    }
    if params.deflate {
        for tiles in &mut all_tile_data {
            for tile in tiles.iter_mut() {
                *tile = deflated(tile)?;
            }
        }
    }

    let tile_byte_counts: Vec<Vec<u32>> = all_tile_data
        .iter()
        .map(|tiles| tiles.iter().map(|tile| tile.len() as u32).collect())
        .collect();
    writer.write_all(&cog_header(
        &sizes,
        samples,
        params,
        &geo_tags,
        &tile_byte_counts,
    )?)?;
    for tiles in all_tile_data.iter().rev() {
        for tile in tiles {
            writer.write_all(tile)?;
        }
    }

    Ok(())
}

pub fn write_cog_tiles<W: Write + Seek>(
    width: usize,
    height: usize,
    samples: usize,
    params: &CogParams,
    mut tile_samples: impl FnMut(usize, usize, usize) -> Result<Vec<u8>, Error>,
    writer: &mut W,
) -> Result<(), Error> {
    if samples == 0 || width == 0 || height == 0 {
        return Err(Error::InvalidInput(
            "a cog needs at least one band and one pixel".into(),
        ));
    }
    check_nodata(params.format, params.nodata)?;
    check_palette(params, samples)?;
    let geo_tags = params.geo_keys.declaring_pixel_is_area().tags()?;
    let sizes: Vec<(usize, usize)> = (0..=params.overview_levels)
        .map(|level| (width.div_ceil(1 << level), height.div_ceil(1 << level)))
        .collect();
    let (tile_width, tile_height) = (params.tile_width as usize, params.tile_height as usize);
    let tile_bytes = tile_width * tile_height * samples * params.format.bytes() as usize;
    let header_bytes = 8 + ifd_layouts(&sizes, samples, params, &geo_tags)
        .iter()
        .map(IfdLayout::total)
        .sum::<usize>();
    writer.seek(SeekFrom::Start(header_bytes as u64))?;
    let mut tile_byte_counts: Vec<Vec<u32>> = vec![Vec::new(); sizes.len()];
    for (level, &(level_width, level_height)) in sizes.iter().enumerate().rev() {
        for tile_row in 0..level_height.div_ceil(tile_height) {
            for tile_col in 0..level_width.div_ceil(tile_width) {
                let raw = tile_samples(level, tile_col, tile_row)?;
                if raw.len() != tile_bytes {
                    return Err(Error::InvalidInput(format!(
                        "tile {tile_col},{tile_row} of level {level} has {} bytes, expected {tile_bytes}",
                        raw.len()
                    )));
                }
                let tile = if params.deflate { deflated(&raw)? } else { raw };
                writer.write_all(&tile)?;
                tile_byte_counts[level].push(tile.len() as u32);
            }
        }
    }
    writer.seek(SeekFrom::Start(0))?;
    writer.write_all(&cog_header(
        &sizes,
        samples,
        params,
        &geo_tags,
        &tile_byte_counts,
    )?)?;
    Ok(())
}

fn deflated(tile: &[u8]) -> Result<Vec<u8>, io::Error> {
    let mut encoder = flate2::write::ZlibEncoder::new(Vec::new(), flate2::Compression::default());
    encoder.write_all(tile)?;
    encoder.finish()
}

fn ifd_layouts(
    sizes: &[(usize, usize)],
    samples: usize,
    params: &CogParams,
    geo_tags: &GeoKeyTags,
) -> Vec<IfdLayout> {
    let nodata = params.nodata.map(nodata_text);
    sizes
        .iter()
        .enumerate()
        .map(|(level, &(width, height))| IfdLayout {
            samples,
            n_tiles: width.div_ceil(params.tile_width as usize)
                * height.div_ceil(params.tile_height as usize),
            overview: level > 0,
            geo_param_tags: usize::from(geo_tags.param_tag_count()),
            geo_tag_bytes: geo_tags.bytes() as usize,
            nodata: nodata.clone(),
            color_map_shorts: params
                .palette
                .as_ref()
                .map_or(0, |palette| palette.len() * 3),
        })
        .collect()
}

fn cog_header(
    sizes: &[(usize, usize)],
    samples: usize,
    params: &CogParams,
    geo_tags: &GeoKeyTags,
    tile_byte_counts: &[Vec<u32>],
) -> Result<Vec<u8>, Error> {
    // per-ifd byte footprint decides every offset up front
    let layouts = ifd_layouts(sizes, samples, params, geo_tags);
    let mut ifd_starts = Vec::with_capacity(layouts.len());
    let mut at = 8usize;
    for layout in &layouts {
        ifd_starts.push(at);
        at += layout.total();
    }

    // a viewer reading coarse-to-fine wants the small levels first, and the
    // cog spec requires that order
    let mut tile_offsets: Vec<Vec<u32>> = vec![Vec::new(); sizes.len()];
    for level in (0..sizes.len()).rev() {
        for &count in &tile_byte_counts[level] {
            tile_offsets[level].push(at as u32);
            at += count as usize;
        }
    }
    if at > u32::MAX as usize {
        return Err(Error::InvalidInput(
            "image too large for a classic tiff, offsets are 32-bit".into(),
        ));
    }

    let mut header = Vec::new();
    header.extend_from_slice(b"II");
    push_u16(&mut header, 42);
    push_u32(&mut header, 8);
    for (level, &(width, height)) in sizes.iter().enumerate() {
        let factor = f64::from(1u32 << level);
        let ifd = build_ifd(&IfdArgs {
            base: ifd_starts[level] as u32,
            width: width as u32,
            height: height as u32,
            layout: &layouts[level],
            pixel_width: params.pixel_width * factor,
            pixel_height: params.pixel_height * factor,
            params,
            geo_tags,
            tile_offsets: &tile_offsets[level],
            tile_byte_counts: &tile_byte_counts[level],
            next_ifd_offset: ifd_starts.get(level + 1).map_or(0, |&start| start as u32),
        });
        debug_assert_eq!(ifd.len(), layouts[level].total());
        header.extend_from_slice(&ifd);
    }
    Ok(header)
}

/// Serve a specific tile from a COG-structured raster.
///
/// Given a tile coordinate (col, row) at a specific overview level,
/// extracts the tile data without reading the entire file.
pub fn extract_tile(
    raster: &Raster,
    tile_col: usize,
    tile_row: usize,
    tile_width: usize,
    tile_height: usize,
) -> Vec<f64> {
    let x_start = tile_col * tile_width;
    let y_start = tile_row * tile_height;
    let mut tile = vec![f64::NAN; tile_width * tile_height];

    for ty in 0..tile_height {
        let src_y = y_start + ty;
        if src_y >= raster.height() {
            break;
        }
        for tx in 0..tile_width {
            let src_x = x_start + tx;
            if src_x >= raster.width() {
                break;
            }
            tile[ty * tile_width + tx] = raster.data()[src_y * raster.width() + src_x];
        }
    }

    tile
}

/// Split raster data into tiles, returning raw sample bytes per tile.
#[cfg(test)]
fn raster_to_tiles(
    data: &[f64],
    width: usize,
    height: usize,
    tile_w: usize,
    tile_h: usize,
) -> Vec<Vec<u8>> {
    bands_to_tiles(
        &[data],
        width,
        height,
        tile_w,
        tile_h,
        SampleFormat::F64,
        None,
    )
    .expect("a float format takes any sample")
}

/// Reject a nodata value the chosen format cannot store exactly.
///
/// Declaring one value in GDAL_NODATA and storing another would leave the
/// absent cells looking like data.
fn check_nodata(format: SampleFormat, nodata: Option<f64>) -> Result<(), Error> {
    let Some(value) = nodata else {
        return Ok(());
    };
    let representable = match format.integer_range() {
        Some((low, high)) => {
            value.is_finite() && value.fract() == 0.0 && value >= low && value <= high
        }
        None if format == SampleFormat::F32 => value.is_nan() || f64::from(value as f32) == value,
        None => true,
    };
    if representable {
        return Ok(());
    }
    Err(Error::InvalidInput(format!(
        "nodata {value} is not exactly representable as {}",
        format.name()
    )))
}

fn check_palette(params: &CogParams, samples: usize) -> Result<(), Error> {
    let Some(palette) = &params.palette else {
        return Ok(());
    };
    // tiff 6.0 palette images have one sample per pixel indexing 2^BitsPerSample colours
    if samples != 1 {
        return Err(Error::InvalidInput(format!(
            "a palette cog has one band, this one has {samples}"
        )));
    }
    if !matches!(params.format, SampleFormat::U8 | SampleFormat::U16) {
        return Err(Error::InvalidInput(format!(
            "a palette indexes u8 or u16 samples, not {}",
            params.format.name()
        )));
    }
    let entries = 1usize << params.format.bits();
    if palette.len() != entries {
        return Err(Error::InvalidInput(format!(
            "a {} palette has {entries} entries, this one has {}",
            params.format.name(),
            palette.len()
        )));
    }
    Ok(())
}

fn absent_value(format: SampleFormat, nodata: Option<f64>) -> f64 {
    let integer = format.integer_range().is_some();
    nodata.unwrap_or(if integer { 0.0 } else { f64::NAN })
}

pub fn typed_tile_bytes(
    bands: &[TypedBand],
    tile_col: usize,
    tile_row: usize,
    params: &CogParams,
) -> Result<Vec<u8>, Error> {
    let first = bands
        .first()
        .ok_or_else(|| Error::InvalidInput("a tile needs at least one band".into()))?;
    let (width, height) = (first.width(), first.height());
    let integer = params.format.integer_range().is_some();
    for band in bands {
        if band.format() != params.format {
            return Err(Error::InvalidInput(format!(
                "a {} band cannot fill a {} tile",
                band.format().name(),
                params.format.name()
            )));
        }
        if (band.width(), band.height()) != (width, height) {
            return Err(Error::InvalidInput(format!(
                "band is {}x{}, first band is {width}x{height}",
                band.width(),
                band.height()
            )));
        }
        if integer && band.integer_nodata() != params.nodata {
            return Err(Error::InvalidInput(format!(
                "band nodata {:?} differs from CogParams::nodata {:?}",
                band.integer_nodata(),
                params.nodata
            )));
        }
    }
    let mut absent = Vec::new();
    params
        .format
        .encode(absent_value(params.format, params.nodata), &mut absent);
    let (tile_width, tile_height) = (params.tile_width as usize, params.tile_height as usize);
    let mut tile = Vec::with_capacity(tile_width * tile_height * bands.len() * absent.len());
    for y in 0..tile_height {
        let row = tile_row * tile_height + y;
        for x in 0..tile_width {
            let col = tile_col * tile_width + x;
            let inside = col < width && row < height;
            for band in bands {
                if inside && !band.is_absent(row * width + col) {
                    band.push_le_bytes(row * width + col, &mut tile);
                } else {
                    tile.extend_from_slice(&absent);
                }
            }
        }
    }
    Ok(tile)
}

fn bands_to_tiles(
    planes: &[&[f64]],
    width: usize,
    height: usize,
    tile_w: usize,
    tile_h: usize,
    format: SampleFormat,
    nodata: Option<f64>,
) -> Result<Vec<Vec<u8>>, Error> {
    let integer = format.integer_range().is_some();
    let padding = absent_value(format, nodata);
    let tiles_across = width.div_ceil(tile_w);
    let tiles_down = height.div_ceil(tile_h);
    let mut tiles = Vec::with_capacity(tiles_across * tiles_down);
    let sample_bytes = format.bytes() as usize;

    for tr in 0..tiles_down {
        for tc in 0..tiles_across {
            let mut tile_data = Vec::with_capacity(tile_w * tile_h * planes.len() * sample_bytes);
            for ty in 0..tile_h {
                let src_y = tr * tile_h + ty;
                for tx in 0..tile_w {
                    let src_x = tc * tile_w + tx;
                    let inside = src_x < width && src_y < height;
                    for plane in planes {
                        let mut val = if inside {
                            plane[src_y * width + src_x]
                        } else {
                            padding
                        };
                        if val.is_nan() {
                            match nodata {
                                Some(declared) => val = declared,
                                None if integer => {
                                    return Err(Error::InvalidInput(
                                        "an integer cog has no NaN, set CogParams::nodata to the \
                                         value that means absent"
                                            .into(),
                                    ));
                                }
                                None => {}
                            }
                        }
                        format.encode(val, &mut tile_data);
                    }
                }
            }
            tiles.push(tile_data);
        }
    }

    Ok(tiles)
}

/// entries every level carries: 256, 257, 258, 259, 262, 277, 322, 323,
/// 324, 325, 339, 33550, 33922, 34735
const BASE_IFD_ENTRIES: usize = 14;
// pixel scale (24) + tiepoint (48)
const GEO_ARRAY_BYTES: usize = 24 + 48;
/// an ascii value of four bytes or fewer sits in the entry value field
const INLINE_BYTES: usize = 4;

/// BitsPerSample and SampleFormat carry one short per sample, and three or
/// more no longer fit in the entry value field
fn sample_array_bytes(samples: usize) -> usize {
    if samples > 2 { samples * 4 } else { 0 }
}

/// GDAL_NODATA is ascii, and GDAL spells a non-finite value in lowercase
fn nodata_text(value: f64) -> String {
    if value.is_nan() {
        "nan".into()
    } else if value.is_infinite() {
        if value > 0.0 {
            "inf".into()
        } else {
            "-inf".into()
        }
    } else {
        format!("{value}")
    }
}

struct IfdLayout {
    samples: usize,
    n_tiles: usize,
    overview: bool,
    geo_param_tags: usize,
    geo_tag_bytes: usize,
    nodata: Option<String>,
    color_map_shorts: usize,
}

impl IfdLayout {
    /// bands past the first are unspecified data, and libtiff wants them
    /// declared: colour channels plus extra samples has to reach
    /// SamplesPerPixel
    fn extra_samples(&self) -> usize {
        self.samples - 1
    }

    fn extra_sample_bytes(&self) -> usize {
        if self.extra_samples() > 2 {
            self.extra_samples() * 2
        } else {
            0
        }
    }

    fn entries(&self) -> usize {
        BASE_IFD_ENTRIES
            + usize::from(self.overview)
            + self.geo_param_tags
            + 2 * usize::from(self.samples > 1)
            + usize::from(self.nodata.is_some())
            + usize::from(self.color_map_shorts > 0)
    }

    fn directory_bytes(&self) -> usize {
        2 + self.entries() * 12 + 4
    }

    /// ascii bytes including the terminating nul, zero when it fits inline
    fn nodata_bytes(&self) -> usize {
        match &self.nodata {
            Some(text) if text.len() + 1 > INLINE_BYTES => text.len() + 1,
            _ => 0,
        }
    }

    fn geo_bytes(&self) -> usize {
        GEO_ARRAY_BYTES + self.geo_tag_bytes
    }

    fn tile_array_bytes(&self) -> usize {
        if self.n_tiles > 1 {
            self.n_tiles * 8
        } else {
            0
        }
    }

    fn total(&self) -> usize {
        self.directory_bytes()
            + self.geo_bytes()
            + sample_array_bytes(self.samples)
            + self.extra_sample_bytes()
            + self.nodata_bytes()
            + self.color_map_shorts * 2
            + self.tile_array_bytes()
    }
}

struct IfdArgs<'a> {
    base: u32,
    width: u32,
    height: u32,
    layout: &'a IfdLayout,
    pixel_width: f64,
    pixel_height: f64,
    params: &'a CogParams,
    geo_tags: &'a GeoKeyTags,
    tile_offsets: &'a [u32],
    tile_byte_counts: &'a [u32],
    next_ifd_offset: u32,
}

fn build_ifd(args: &IfdArgs<'_>) -> Vec<u8> {
    let layout = args.layout;
    let n_tiles = args.tile_offsets.len();
    let samples = layout.samples;
    let aux = args.base + layout.directory_bytes() as u32;
    let scale_off = aux;
    let tiepoint_off = aux + 24;
    let geokeys_off = aux + 72;
    let bits_off = aux + layout.geo_bytes() as u32;
    let formats_off = bits_off + if samples > 2 { samples as u32 * 2 } else { 0 };
    let extra_off = bits_off + sample_array_bytes(samples) as u32;
    let nodata_off = extra_off + layout.extra_sample_bytes() as u32;
    let color_map_off = nodata_off + layout.nodata_bytes() as u32;
    let arrays_off = color_map_off + layout.color_map_shorts as u32 * 2;

    // one short per sample: inline while two fit in the value field
    let packed = |value: u32| -> u32 {
        if samples == 1 {
            value
        } else {
            value | (value << 16)
        }
    };

    let mut buf = Vec::with_capacity(layout.total());
    push_u16(&mut buf, layout.entries() as u16);
    // NewSubfileType: reduced-resolution, the bit that makes readers treat
    // these ifds as a pyramid instead of separate pages
    if layout.overview {
        push_entry(&mut buf, 254, 4, 1, 1);
    }
    push_entry(&mut buf, 256, 3, 1, args.width);
    push_entry(&mut buf, 257, 3, 1, args.height);
    let format = args.params.format;
    let bits_value = if samples > 2 {
        bits_off
    } else {
        packed(u32::from(format.bits()))
    };
    push_entry(&mut buf, 258, 3, samples as u32, bits_value);
    push_entry(&mut buf, 259, 3, 1, if args.params.deflate { 8 } else { 1 });
    // tiff PhotometricInterpretation 3 is palette colour, 1 is min-is-black
    let photometric = if layout.color_map_shorts > 0 { 3 } else { 1 };
    push_entry(&mut buf, 262, 3, 1, photometric);
    push_entry(&mut buf, 277, 3, 1, samples as u32);
    if samples > 1 {
        push_entry(&mut buf, 284, 3, 1, 1);
    }
    if layout.color_map_shorts > 0 {
        push_entry(
            &mut buf,
            320,
            3,
            layout.color_map_shorts as u32,
            color_map_off,
        );
    }
    push_entry(&mut buf, 322, 3, 1, args.params.tile_width);
    push_entry(&mut buf, 323, 3, 1, args.params.tile_height);
    if n_tiles == 1 {
        push_entry(&mut buf, 324, 4, 1, args.tile_offsets[0]);
        push_entry(&mut buf, 325, 4, 1, args.tile_byte_counts[0]);
    } else {
        push_entry(&mut buf, 324, 4, n_tiles as u32, arrays_off);
        push_entry(
            &mut buf,
            325,
            4,
            n_tiles as u32,
            arrays_off + n_tiles as u32 * 4,
        );
    }
    if samples > 1 {
        let value = if layout.extra_sample_bytes() > 0 {
            extra_off
        } else {
            0
        };
        push_entry(&mut buf, 338, 3, layout.extra_samples() as u32, value);
    }
    let format_value = if samples > 2 {
        formats_off
    } else {
        packed(u32::from(format.tag_value()))
    };
    push_entry(&mut buf, 339, 3, samples as u32, format_value);
    push_entry(&mut buf, 33550, 12, 3, scale_off);
    push_entry(&mut buf, 33922, 12, 6, tiepoint_off);
    args.geo_tags.push_ifd_entries(&mut buf, geokeys_off);
    if let Some(text) = &layout.nodata {
        let count = text.len() as u32 + 1;
        let value = if layout.nodata_bytes() == 0 {
            let mut inline = [0u8; INLINE_BYTES];
            inline[..text.len()].copy_from_slice(text.as_bytes());
            u32::from_le_bytes(inline)
        } else {
            nodata_off
        };
        push_entry(&mut buf, 42113, 2, count, value);
    }
    push_u32(&mut buf, args.next_ifd_offset);

    buf.extend_from_slice(&args.pixel_width.to_le_bytes());
    buf.extend_from_slice(&args.pixel_height.to_le_bytes());
    buf.extend_from_slice(&0.0f64.to_le_bytes());

    for v in [
        0.0,
        0.0,
        0.0,
        args.params.origin_x,
        args.params.origin_y,
        0.0,
    ] {
        buf.extend_from_slice(&v.to_le_bytes());
    }

    args.geo_tags.push_blocks(&mut buf);

    if samples > 2 {
        for _ in 0..samples {
            push_u16(&mut buf, format.bits());
        }
        for _ in 0..samples {
            push_u16(&mut buf, format.tag_value());
        }
    }

    if layout.extra_sample_bytes() > 0 {
        for _ in 0..layout.extra_samples() {
            push_u16(&mut buf, 0);
        }
    }

    if layout.nodata_bytes() > 0 {
        let text = layout.nodata.as_ref().expect("nodata bytes imply a value");
        buf.extend_from_slice(text.as_bytes());
        buf.push(0);
    }

    if let Some(palette) = &args.params.palette {
        // tiff ColorMap lists every red, then every green, then every blue
        for channel in 0..3 {
            for entry in palette {
                push_u16(&mut buf, entry[channel]);
            }
        }
    }

    if n_tiles > 1 {
        for &offset in args.tile_offsets {
            push_u32(&mut buf, offset);
        }
        for &count in args.tile_byte_counts {
            push_u32(&mut buf, count);
        }
    }

    buf
}

fn push_u16(buf: &mut Vec<u8>, v: u16) {
    buf.extend_from_slice(&v.to_le_bytes());
}

fn push_u32(buf: &mut Vec<u8>, v: u32) {
    buf.extend_from_slice(&v.to_le_bytes());
}

fn push_entry(buf: &mut Vec<u8>, tag: u16, data_type: u16, count: u32, value: u32) {
    push_u16(buf, tag);
    push_u16(buf, data_type);
    push_u32(buf, count);
    push_u32(buf, value);
}

/// byte-range access to a COG, the seam between the reader and its
/// transport. implement it over an http client with `Range` requests to
/// stream remote files, the reader never asks for more than it needs
pub trait RangeRead {
    fn read_range(&self, offset: u64, len: u64) -> Result<Vec<u8>, Error>;

    /// several ranges in one call, results in request order. transports
    /// that can multiplex override this, the default reads sequentially
    fn read_ranges(&self, ranges: &[(u64, u64)]) -> Result<Vec<Vec<u8>>, Error> {
        ranges
            .iter()
            .map(|&(offset, len)| self.read_range(offset, len))
            .collect()
    }
}

#[cfg(any(unix, windows))]
impl RangeRead for std::fs::File {
    #[cfg(unix)]
    fn read_range(&self, offset: u64, len: u64) -> Result<Vec<u8>, Error> {
        use std::os::unix::fs::FileExt;
        let mut buf = vec![0u8; len as usize];
        self.read_exact_at(&mut buf, offset)?;
        Ok(buf)
    }

    #[cfg(windows)]
    fn read_range(&self, offset: u64, len: u64) -> Result<Vec<u8>, Error> {
        use std::os::windows::fs::FileExt;
        let mut buf = vec![0u8; len as usize];
        let mut filled = 0;
        while filled < buf.len() {
            let read = self.seek_read(&mut buf[filled..], offset + filled as u64)?;
            if read == 0 {
                return Err(io::Error::from(io::ErrorKind::UnexpectedEof).into());
            }
            filled += read;
        }
        Ok(buf)
    }
}

impl RangeRead for &[u8] {
    fn read_range(&self, offset: u64, len: u64) -> Result<Vec<u8>, Error> {
        let start = offset as usize;
        let end = start + len as usize;
        if end > self.len() {
            return Err(Error::Format(format!(
                "range {start}..{end} beyond end of data ({} bytes)",
                self.len()
            )));
        }
        Ok(self[start..end].to_vec())
    }
}

#[derive(Debug, Clone)]
pub struct CogLevel {
    pub width: usize,
    pub height: usize,
    pub tile_width: usize,
    pub tile_height: usize,
    pub pixel_width: f64,
    pub pixel_height: f64,
    /// samples per pixel, one per band
    pub samples: usize,
    tile_offsets: Vec<u64>,
    tile_byte_counts: Vec<u64>,
    compression: u16,
    predictor: u16,
    bits: u32,
    format: u32,
    nodata: Option<f64>,
    palette: Option<Vec<[u16; 3]>>,
    mask: Option<TransparencyMask>,
    striped: bool,
    band_interleaved: bool,
    jpeg: Option<JpegBlocks>,
}

#[derive(Debug, Clone)]
struct JpegBlocks {
    // tiff JPEGTables without its EOI marker, the jpeg tables missing from every gdal block
    tables: Vec<u8>,
    encoded_colour: JpegColour,
}

#[derive(Debug, Clone, Copy, PartialEq, Eq)]
enum JpegColour {
    Grey,
    Rgb,
    YCbCr,
}

impl CogLevel {
    fn tiles_across(&self) -> usize {
        self.width.div_ceil(self.tile_width)
    }

    fn block_planes(&self) -> usize {
        if self.band_interleaved {
            self.samples
        } else {
            1
        }
    }

    fn block_samples(&self) -> usize {
        self.samples / self.block_planes()
    }

    fn stored_rows(&self, tile_row: usize) -> usize {
        if !self.striped {
            return self.tile_height;
        }
        // libtiff writes the last strip with only the rows left in the image
        self.tile_height
            .min(self.height - tile_row * self.tile_height)
    }

    pub fn sample_format(&self) -> SampleFormat {
        SampleFormat::from_tiff(self.bits as u16, self.format as u16)
            .expect("parse_ifd accepts only bit depth and format pairs SampleFormat names")
    }

    pub fn compression(&self) -> u16 {
        self.compression
    }

    pub fn predictor(&self) -> u16 {
        self.predictor
    }

    pub fn nodata(&self) -> Option<f64> {
        self.nodata
    }

    pub fn palette(&self) -> Option<&[[u16; 3]]> {
        self.palette.as_deref()
    }
}

#[derive(Debug, Clone)]
struct TransparencyMask {
    width: usize,
    height: usize,
    tile_width: usize,
    tile_height: usize,
    tile_offsets: Vec<u64>,
    tile_byte_counts: Vec<u64>,
    compression: u16,
    bits: u32,
}

/// windowed cog reader over a [`RangeRead`] source.
///
/// `open` learns the layout from small header reads, `read_window` fetches
/// only the tiles a window touches. multi-band files read through
/// [`CogReader::read_window_bands`]
pub struct CogReader<R: RangeRead> {
    source: R,
    levels: Vec<CogLevel>,
    meta: GeoTiffMetadata,
}

fn little_endian(bytes: &[u8]) -> u64 {
    let mut widened = [0u8; 8];
    widened[..bytes.len()].copy_from_slice(bytes);
    u64::from_le_bytes(widened)
}

struct IfdEntry {
    tag: u16,
    kind: u16,
    count: u64,
    // tiff keeps a value that fits in the entry's last 4 bytes, 8 in bigtiff, there in place of an offset
    field: [u8; 8],
}

impl IfdEntry {
    fn integer_width(&self) -> Result<usize, Error> {
        // libtiff writes TileByteCounts as SHORT for deflate tiles under 6553 uncompressed bytes
        match self.kind {
            3 => Ok(2),
            4 => Ok(4),
            16 => Ok(8),
            other => Err(Error::Format(format!(
                "tag {} has tiff type {other}, expected SHORT, LONG or LONG8",
                self.tag
            ))),
        }
    }
}

struct Ifd {
    entries: Vec<IfdEntry>,
    bigtiff: bool,
}

impl Ifd {
    fn read<R: RangeRead>(source: &R, at: u64, bigtiff: bool) -> Result<(Self, u64), Error> {
        // bigtiff counts entries in 8 bytes, takes 20 per entry and 8 for the next ifd offset
        let (count_bytes, entry_bytes, next_bytes) = if bigtiff {
            (8u64, 20u64, 8u64)
        } else {
            (2, 12, 4)
        };
        let count = little_endian(&source.read_range(at, count_bytes)?);
        let block = source.read_range(at + count_bytes, count * entry_bytes + next_bytes)?;
        let (listed, next) = block.split_at((count * entry_bytes) as usize);
        let entries = listed
            .chunks_exact(entry_bytes as usize)
            .map(|entry| {
                let (count, value) = if bigtiff {
                    (&entry[4..12], &entry[12..20])
                } else {
                    (&entry[4..8], &entry[8..12])
                };
                let mut field = [0u8; 8];
                field[..value.len()].copy_from_slice(value);
                IfdEntry {
                    tag: u16::from_le_bytes([entry[0], entry[1]]),
                    kind: u16::from_le_bytes([entry[2], entry[3]]),
                    count: little_endian(count),
                    field,
                }
            })
            .collect();
        Ok((Ifd { entries, bigtiff }, little_endian(next)))
    }

    fn entry(&self, tag: u16) -> Option<&IfdEntry> {
        self.entries.iter().find(|entry| entry.tag == tag)
    }

    fn bytes<R: RangeRead>(&self, source: &R, entry: &IfdEntry) -> Result<Vec<u8>, Error> {
        // tiff type codes: BYTE 1, ASCII 2, SHORT 3, LONG 4, RATIONAL 5, DOUBLE 12, LONG8 16
        let width: u64 = match entry.kind {
            1 | 2 | 6 | 7 => 1,
            3 | 8 => 2,
            4 | 9 | 11 | 13 => 4,
            5 | 10 | 12 | 16 | 17 | 18 => 8,
            other => {
                return Err(Error::Format(format!(
                    "tag {} has unknown tiff type {other}",
                    entry.tag
                )));
            }
        };
        let length = width * entry.count;
        let field_bytes = if self.bigtiff { 8 } else { 4 };
        if length <= field_bytes {
            return Ok(entry.field[..length as usize].to_vec());
        }
        source.read_range(u64::from_le_bytes(entry.field), length)
    }

    fn integers<R: RangeRead>(&self, source: &R, tag: u16) -> Result<Vec<u64>, Error> {
        let Some(entry) = self.entry(tag) else {
            return Ok(Vec::new());
        };
        let width = entry.integer_width()?;
        Ok(self
            .bytes(source, entry)?
            .chunks_exact(width)
            .map(little_endian)
            .collect())
    }

    fn integer(&self, tag: u16, default: u64) -> Result<u64, Error> {
        let Some(entry) = self.entry(tag) else {
            return Ok(default);
        };
        if entry.count != 1 {
            return Err(Error::Format(format!(
                "tag {tag} holds {} values, and CogReader reads one",
                entry.count
            )));
        }
        Ok(little_endian(&entry.field[..entry.integer_width()?]))
    }
}

fn parse_mask_ifd<R: RangeRead>(source: &R, ifd: &Ifd) -> Result<TransparencyMask, Error> {
    let samples = ifd.integer(277, 1)?;
    let bits = ifd.integer(258, 1)?;
    let compression = ifd.integer(259, 1)?;
    let predictor = ifd.integer(317, 1)?;
    let fill_order = ifd.integer(266, 1)?;
    // gdal CreateMaskBand only writes one sample with no predictor and the default fill order
    let supported = samples == 1
        && matches!(bits, 1 | 8)
        && matches!(compression, 1 | 8)
        && predictor == 1
        && fill_order == 1;
    if !supported {
        return Err(Error::Format(format!(
            "transparency mask ifd has {samples} samples of {bits} bits, compression \
             {compression}, predictor {predictor} and fill order {fill_order}, and CogReader \
             reads one 1 or 8 bit sample, uncompressed or deflate, with no predictor and fill \
             order 1"
        )));
    }
    Ok(TransparencyMask {
        width: ifd.integer(256, 0)? as usize,
        height: ifd.integer(257, 0)? as usize,
        tile_width: ifd.integer(322, 0)? as usize,
        tile_height: ifd.integer(323, 0)? as usize,
        tile_offsets: ifd.integers(source, 324)?,
        tile_byte_counts: ifd.integers(source, 325)?,
        compression: compression as u16,
        bits: bits as u32,
    })
}

fn attach_masks(levels: &mut [CogLevel], masks: Vec<TransparencyMask>) -> Result<(), Error> {
    if !masks.is_empty() && masks.len() != levels.len() {
        return Err(Error::Format(format!(
            "tiff has {} transparency mask ifds for {} levels, and CogReader applies masks only \
             when every level has one",
            masks.len(),
            levels.len()
        )));
    }
    // gdal cog files list overview mask ifds after every overview image ifd
    for mask in masks {
        let level = levels
            .iter_mut()
            .find(|level| {
                level.mask.is_none() && level.width == mask.width && level.height == mask.height
            })
            .ok_or_else(|| {
                Error::Format(format!(
                    "transparency mask ifd of {}x{} pixels matches no image level",
                    mask.width, mask.height
                ))
            })?;
        let tiles = level.tiles_across() * level.height.div_ceil(level.tile_height);
        let same_tiles = mask.tile_width == level.tile_width
            && mask.tile_height == level.tile_height
            && mask.tile_offsets.len() == tiles
            && mask.tile_byte_counts.len() == tiles;
        if !same_tiles {
            return Err(Error::Format(format!(
                "transparency mask ifd of {}x{} pixels does not share the tile grid of its level",
                mask.width, mask.height
            )));
        }
        level.mask = Some(mask);
    }
    Ok(())
}

fn decompressed_tile(compression: u16, bytes: Vec<u8>, expected: usize) -> Result<Vec<u8>, Error> {
    let raw = match compression {
        1 => bytes,
        5 => weezl::decode::Decoder::with_tiff_size_switch(weezl::BitOrder::Msb, 8)
            .decode(&bytes)
            .map_err(|error| Error::Format(format!("lzw tile: {error}")))?,
        8 => {
            use std::io::Read;
            let mut out = Vec::with_capacity(expected);
            flate2::read::ZlibDecoder::new(bytes.as_slice()).read_to_end(&mut out)?;
            out
        }
        // libtiff COMPRESSION_ZSTD
        50000 => {
            let mut out = Vec::with_capacity(expected);
            ruzstd::decoding::FrameDecoder::new()
                .decode_all_to_vec(&bytes, &mut out)
                .map_err(|error| Error::Format(format!("zstd tile: {error}")))?;
            out
        }
        other => return Err(Error::Format(format!("compression {other} unsupported"))),
    };
    checked_length(raw, expected)
}

fn checked_length(raw: Vec<u8>, expected: usize) -> Result<Vec<u8>, Error> {
    if raw.len() != expected {
        return Err(Error::Format(format!(
            "tile decoded to {} bytes, expected {expected}",
            raw.len()
        )));
    }
    Ok(raw)
}

fn jpeg_pixels(jpeg: &JpegBlocks, block: Vec<u8>) -> Result<Vec<u8>, Error> {
    if jpeg.tables.is_empty() {
        return decoded_jpeg(block, jpeg.encoded_colour);
    }
    let Some(scan) = block.strip_prefix(&[0xFF, 0xD8]) else {
        return Err(Error::Format(
            "jpeg block does not start with an SOI marker".into(),
        ));
    };
    // zune-jpeg and the turbojpeg crate take no separate tables stream, so the tables run on into the block as in image-tiff
    decoded_jpeg([jpeg.tables.as_slice(), scan].concat(), jpeg.encoded_colour)
}

fn jpeg_colour_mismatch(found: impl std::fmt::Debug, encoded_colour: JpegColour) -> Error {
    Error::Format(format!(
        "jpeg block is encoded as {found:?}, and its PhotometricInterpretation declares \
         {encoded_colour:?}"
    ))
}

#[cfg(not(feature = "turbojpeg"))]
fn decoded_jpeg(stream: Vec<u8>, encoded_colour: JpegColour) -> Result<Vec<u8>, Error> {
    use zune_jpeg::JpegDecoder;
    use zune_jpeg::errors::DecodeErrors;
    use zune_jpeg::zune_core::bytestream::ZCursor;
    use zune_jpeg::zune_core::colorspace::ColorSpace;
    use zune_jpeg::zune_core::options::DecoderOptions;

    let output_colour = if encoded_colour == JpegColour::Grey {
        ColorSpace::Luma
    } else {
        ColorSpace::RGB
    };
    let options = DecoderOptions::default()
        .jpeg_set_out_colorspace(output_colour)
        // zune-jpeg's default size limit is 16384 pixels, and libtiff writes jpeg up to 65500
        .set_max_width(usize::from(u16::MAX))
        .set_max_height(usize::from(u16::MAX));
    let failed = |error: DecodeErrors| Error::Format(format!("jpeg block: {error}"));
    let mut decoder = JpegDecoder::new_with_options(ZCursor::new(stream), options);
    decoder.decode_headers().map_err(failed)?;
    let found = decoder
        .input_colorspace()
        .expect("decode_headers succeeded");
    let declared = matches!(
        (found, encoded_colour),
        (ColorSpace::Luma, JpegColour::Grey)
            | (ColorSpace::RGB, JpegColour::Rgb)
            | (ColorSpace::YCbCr, JpegColour::YCbCr)
    );
    if !declared {
        return Err(jpeg_colour_mismatch(found, encoded_colour));
    }
    decoder.decode().map_err(failed)
}

#[cfg(feature = "turbojpeg")]
fn decoded_jpeg(stream: Vec<u8>, encoded_colour: JpegColour) -> Result<Vec<u8>, Error> {
    use turbojpeg::{Colorspace, Decompressor, Image, PixelFormat};

    let failed = |error: turbojpeg::Error| Error::Format(format!("jpeg block: {error}"));
    let mut decompressor = Decompressor::new().map_err(failed)?;
    let header = decompressor.read_header(&stream).map_err(failed)?;
    let declared = matches!(
        (header.colorspace, encoded_colour),
        (Colorspace::Gray, JpegColour::Grey)
            | (Colorspace::RGB, JpegColour::Rgb)
            | (Colorspace::YCbCr, JpegColour::YCbCr)
    );
    if !declared {
        return Err(jpeg_colour_mismatch(header.colorspace, encoded_colour));
    }
    let format = if encoded_colour == JpegColour::Grey {
        PixelFormat::GRAY
    } else {
        PixelFormat::RGB
    };
    let pitch = header.width * format.size();
    let mut pixels = vec![0; pitch * header.height];
    // tj3Init zeroes TJPARAM_FASTUPSAMPLE and TJPARAM_FASTDCT, giving the fancy upsampling and accurate DCT libtiff decodes with
    let output = Image {
        pixels: pixels.as_mut_slice(),
        width: header.width,
        pitch,
        height: header.height,
        format,
    };
    decompressor.decompress(&stream, output).map_err(failed)?;
    Ok(pixels)
}

fn webp_pixels(block: Vec<u8>, samples: usize) -> Result<Vec<u8>, Error> {
    let failed = |error: image_webp::DecodingError| Error::Format(format!("webp block: {error}"));
    let mut decoder = image_webp::WebPDecoder::new(io::Cursor::new(block)).map_err(failed)?;
    let bands = if decoder.has_alpha() { 4 } else { 3 };
    // libtiff reads a 3 band webp into a 4 band tiff, and libwebp writes one when alpha is fully opaque
    if bands != samples && (bands, samples) != (3, 4) {
        return Err(Error::Format(format!(
            "webp block has {bands} bands, and the tiff has {samples} samples per pixel"
        )));
    }
    let size = decoder
        .output_buffer_size()
        .ok_or_else(|| Error::Format("webp block is too large to decode".into()))?;
    let mut pixels = vec![0; size];
    decoder.read_image(&mut pixels).map_err(failed)?;
    if bands == samples {
        return Ok(pixels);
    }
    Ok(pixels
        .chunks_exact(3)
        .flat_map(|rgb| [rgb[0], rgb[1], rgb[2], u8::MAX])
        .collect())
}

fn blank_masked_pixels<T: Copy>(
    l: &CogLevel,
    mask: &TransparencyMask,
    stored: Vec<u8>,
    values: &mut [T],
    absent: T,
) -> Result<(), Error> {
    let row_bytes = (l.tile_width * mask.bits as usize).div_ceil(8);
    let opacity = decompressed_tile(mask.compression, stored, row_bytes * l.tile_height)?;
    for (pixel, pixel_samples) in values.chunks_exact_mut(l.samples).enumerate() {
        let (row, col) = (pixel / l.tile_width, pixel % l.tile_width);
        let row_start = row * row_bytes;
        // tiff fill order 1 packs the leftmost pixel into the high bit of each byte
        let opaque = if mask.bits == 1 {
            opacity[row_start + col / 8] & (0x80u8 >> (col % 8)) != 0
        } else {
            opacity[row_start + col] != 0
        };
        if !opaque {
            pixel_samples.fill(absent);
        }
    }
    Ok(())
}

fn pixel_interleaved<T: Copy>(mut planes: Vec<Vec<T>>) -> Vec<T> {
    if planes.len() == 1 {
        return planes.pop().expect("one plane");
    }
    let pixels = planes[0].len();
    let mut values = Vec::with_capacity(pixels * planes.len());
    for pixel in 0..pixels {
        values.extend(planes.iter().map(|plane| plane[pixel]));
    }
    values
}

impl<R: RangeRead> CogReader<R> {
    pub fn open(source: R) -> Result<Self, Error> {
        let header = source.read_range(0, 8)?;
        if &header[0..2] != b"II" {
            return Err(Error::Format("not a little-endian tiff".into()));
        }
        let (bigtiff, mut next) = match u16::from_le_bytes([header[2], header[3]]) {
            42 => (false, little_endian(&header[4..8])),
            // bigtiff follows version 43 with offset size 8, a zero pad and an 8 byte first ifd offset
            43 if header[4..8] == [8, 0, 0, 0] => (true, little_endian(&source.read_range(8, 8)?)),
            version => {
                return Err(Error::Format(format!(
                    "tiff version {version} with offset size {}, and CogReader reads classic \
                     tiff (42) and BigTIFF (43) with 8 byte offsets",
                    u16::from_le_bytes([header[4], header[5]])
                )));
            }
        };
        let mut levels = Vec::new();
        let mut masks = Vec::new();
        let mut meta: Option<GeoTiffMetadata> = None;
        while next != 0 {
            let (ifd, following) = Ifd::read(&source, next, bigtiff)?;
            next = following;
            // tiff NewSubfileType bit 2 marks transparency masks
            if ifd.integer(254, 0)? & 4 != 0 {
                masks.push(parse_mask_ifd(&source, &ifd)?);
                continue;
            }
            let (level, level_meta) = parse_ifd(&source, &ifd, levels.first())?;
            levels.push(level);
            meta = meta.or(level_meta);
        }
        if levels.is_empty() {
            return Err(Error::Format("tiff has no ifd".into()));
        }
        attach_masks(&mut levels, masks)?;
        Ok(CogReader {
            source,
            levels,
            meta: meta.expect("meta set with first level"),
        })
    }

    pub fn levels(&self) -> &[CogLevel] {
        &self.levels
    }

    pub fn meta(&self) -> &GeoTiffMetadata {
        &self.meta
    }

    /// coarsest level still at least as fine as the target pixel size,
    /// level 0 when the target outresolves the file
    pub fn select_level(&self, target_pixel_width: f64) -> usize {
        let mut best = 0;
        for (i, level) in self.levels.iter().enumerate() {
            if level.pixel_width <= target_pixel_width * (1.0 + 1e-9)
                && level.pixel_width > self.levels[best].pixel_width
            {
                best = i;
            }
        }
        best
    }

    /// read a pixel window from one level, fetching only intersecting
    /// tiles. pixels outside the image come back NaN
    pub fn read_window(
        &self,
        level: usize,
        col0: usize,
        row0: usize,
        cols: usize,
        rows: usize,
    ) -> Result<Raster, Error> {
        let samples = self.level_at(level)?.samples;
        if samples != 1 {
            return Err(Error::Format(format!(
                "{samples} samples per pixel, read multi-band cogs with read_window_bands"
            )));
        }
        let bands = self.read_window_bands(level, col0, row0, cols, rows)?;
        Ok(bands.into_bands().remove(0))
    }

    pub fn read_window_bands(
        &self,
        level: usize,
        col0: usize,
        row0: usize,
        cols: usize,
        rows: usize,
    ) -> Result<BandedRaster, Error> {
        let l = self.level_at(level)?;
        let window = PixelWindow {
            col0,
            row0,
            cols,
            rows,
        };
        let fill = PlaneFill {
            absent: f64::NAN,
            // gdal NullBlock fills image tiles with no bytes with nodata, or zero without one
            empty_tile: if l.nodata.is_some() { f64::NAN } else { 0.0 },
        };
        let planes =
            self.read_planes(l, window, fill, |bytes, rows| decode_tile(l, bytes, rows))?;
        let bands = planes
            .into_iter()
            .map(|plane| Raster::from_vec(cols, rows, plane, l.pixel_width, f64::NAN))
            .collect::<Result<Vec<_>, _>>()?;
        BandedRaster::new(bands)
    }

    pub fn read_window_typed(
        &self,
        level: usize,
        col0: usize,
        row0: usize,
        cols: usize,
        rows: usize,
    ) -> Result<Vec<TypedBand>, Error> {
        let l = self.level_at(level)?;
        let window = PixelWindow {
            col0,
            row0,
            cols,
            rows,
        };
        match l.sample_format() {
            SampleFormat::U8 => self.read_integer_bands(l, window, |samples, nodata| {
                TypedBand::U8 { samples, nodata }
            }),
            SampleFormat::I8 => self.read_integer_bands(l, window, |samples, nodata| {
                TypedBand::I8 { samples, nodata }
            }),
            SampleFormat::U16 => self.read_integer_bands(l, window, |samples, nodata| {
                TypedBand::U16 { samples, nodata }
            }),
            SampleFormat::I16 => self.read_integer_bands(l, window, |samples, nodata| {
                TypedBand::I16 { samples, nodata }
            }),
            SampleFormat::U32 => self.read_integer_bands(l, window, |samples, nodata| {
                TypedBand::U32 { samples, nodata }
            }),
            SampleFormat::I32 => self.read_integer_bands(l, window, |samples, nodata| {
                TypedBand::I32 { samples, nodata }
            }),
            SampleFormat::F32 => {
                let fill = PlaneFill {
                    absent: f32::NAN,
                    empty_tile: if l.nodata.is_some() { f32::NAN } else { 0.0 },
                };
                let planes = self.read_planes(l, window, fill, |bytes, rows| {
                    let mut values = native_samples::<f32>(&unpacked_tile(l, bytes, rows)?);
                    blank_declared_nodata(&mut values, l.nodata, f32::NAN);
                    Ok(values)
                })?;
                planes
                    .into_iter()
                    .map(|plane| {
                        SampleGrid::new(cols, rows, l.pixel_width, plane).map(TypedBand::F32)
                    })
                    .collect()
            }
            SampleFormat::F64 => Ok(self
                .read_window_bands(level, col0, row0, cols, rows)?
                .into_bands()
                .into_iter()
                .map(TypedBand::F64)
                .collect()),
        }
    }

    fn read_integer_bands<T: Sample>(
        &self,
        l: &CogLevel,
        window: PixelWindow,
        band: impl Fn(SampleGrid<T>, Option<T>) -> TypedBand,
    ) -> Result<Vec<TypedBand>, Error> {
        check_nodata(T::FORMAT, l.nodata)?;
        let nodata = l.nodata.map(T::from_f64);
        if l.mask.is_some() && nodata.is_none() {
            return Err(Error::Format(format!(
                "this {} level has a transparency mask and no GDAL_NODATA, so an integer read \
                 has no value to give masked pixels",
                T::FORMAT.name()
            )));
        }
        // gdal NullBlock fills integer tiles with no bytes with nodata, or zero without one
        let absent = nodata.unwrap_or(T::from_f64(0.0));
        let fill = PlaneFill {
            absent,
            empty_tile: absent,
        };
        let planes = self.read_planes(l, window, fill, |bytes, rows| {
            Ok(native_samples::<T>(&unpacked_tile(l, bytes, rows)?))
        })?;
        planes
            .into_iter()
            .map(|plane| {
                SampleGrid::new(window.cols, window.rows, l.pixel_width, plane)
                    .map(|samples| band(samples, nodata))
            })
            .collect()
    }

    fn read_planes<T: Copy>(
        &self,
        l: &CogLevel,
        window: PixelWindow,
        fill: PlaneFill<T>,
        decode: impl Fn(Vec<u8>, usize) -> Result<Vec<T>, Error>,
    ) -> Result<Vec<Vec<T>>, Error> {
        let PixelWindow {
            col0,
            row0,
            cols,
            rows,
        } = window;
        let mut out = vec![vec![fill.absent; cols * rows]; l.samples];
        if col0 < l.width && row0 < l.height && cols > 0 && rows > 0 {
            let last_col = (col0 + cols - 1).min(l.width - 1);
            let last_row = (row0 + rows - 1).min(l.height - 1);
            let blocks_per_plane = l.tiles_across() * l.height.div_ceil(l.tile_height);
            let mut tiles = Vec::new();
            let mut ranges = Vec::new();
            let mut mask_ranges = Vec::new();
            for tr in row0 / l.tile_height..=last_row / l.tile_height {
                for tc in col0 / l.tile_width..=last_col / l.tile_width {
                    let idx = tr * l.tiles_across() + tc;
                    if let Some(mask) = &l.mask {
                        // gdal reads mask tiles with no bytes as all zero
                        if mask.tile_byte_counts[idx] == 0 {
                            continue;
                        }
                        mask_ranges.push((mask.tile_offsets[idx], mask.tile_byte_counts[idx]));
                    }
                    tiles.push((tc, tr));
                    for plane in 0..l.block_planes() {
                        let block = plane * blocks_per_plane + idx;
                        if l.tile_byte_counts[block] != 0 {
                            ranges.push((l.tile_offsets[block], l.tile_byte_counts[block]));
                        }
                    }
                }
            }
            let stored_image_count = ranges.len();
            ranges.extend(mask_ranges);
            // one call for every touched tile, so a multiplexing
            // transport fetches them concurrently
            let mut fetched = self.source.read_ranges(&ranges)?;
            let mut stored_masks = fetched.split_off(stored_image_count).into_iter();
            let mut stored_images = fetched.into_iter();
            for (tc, tr) in tiles {
                let idx = tr * l.tiles_across() + tc;
                let stored_rows = l.stored_rows(tr);
                let mut planes = Vec::with_capacity(l.block_planes());
                for plane in 0..l.block_planes() {
                    let values = if l.tile_byte_counts[plane * blocks_per_plane + idx] == 0 {
                        vec![fill.empty_tile; l.tile_width * stored_rows * l.block_samples()]
                    } else {
                        let bytes = stored_images
                            .next()
                            .expect("read_ranges returns one result per range");
                        decode(bytes, stored_rows)?
                    };
                    planes.push(values);
                }
                let mut values = pixel_interleaved(planes);
                if let (Some(mask), Some(stored)) = (&l.mask, stored_masks.next()) {
                    blank_masked_pixels(l, mask, stored, &mut values, fill.absent)?;
                }
                for (band, plane) in out.iter_mut().enumerate() {
                    copy_tile(&values, l, band, (tc, tr), window, plane);
                }
            }
        }
        Ok(out)
    }

    fn level_at(&self, level: usize) -> Result<&CogLevel, Error> {
        self.levels
            .get(level)
            .ok_or_else(|| Error::Format(format!("no overview level {level}")))
    }
}

fn unpacked_tile(l: &CogLevel, bytes: Vec<u8>, rows: usize) -> Result<Vec<u8>, Error> {
    let sample = (l.bits / 8) as usize;
    let samples = l.block_samples();
    let expected = l.tile_width * rows * samples * sample;
    let mut raw = match (&l.jpeg, l.compression) {
        (Some(jpeg), _) => checked_length(jpeg_pixels(jpeg, bytes)?, expected)?,
        // libtiff COMPRESSION_WEBP
        (None, 50001) => checked_length(webp_pixels(bytes, samples)?, expected)?,
        (None, compression) => decompressed_tile(compression, bytes, expected)?,
    };
    match l.predictor {
        1 => {}
        2 => undo_horizontal(&mut raw, l.tile_width * samples, samples, l.bits),
        3 => raw = undo_fp(&raw, l.tile_width * samples, samples, sample),
        other => return Err(Error::Format(format!("predictor {other} unsupported"))),
    }
    Ok(raw)
}

fn decode_tile(l: &CogLevel, bytes: Vec<u8>, rows: usize) -> Result<Vec<f64>, Error> {
    let mut values = widen(&unpacked_tile(l, bytes, rows)?, l.sample_format());
    blank_declared_nodata(&mut values, l.nodata, f64::NAN);
    Ok(values)
}

fn blank_declared_nodata<T: Sample>(values: &mut [T], nodata: Option<f64>, nan: T) {
    let Some(nodata) = nodata else {
        return;
    };
    for value in values {
        let wide = value.to_f64();
        if wide == nodata || (nodata.is_nan() && wide.is_nan()) {
            *value = nan;
        }
    }
}

/// undo per-row horizontal differencing of integer samples (predictor 2).
/// `count` is samples per row across all bands, each difference taken
/// against the same band of the previous pixel
fn undo_horizontal(raw: &mut [u8], count: usize, spp: usize, bits: u32) {
    let sample = (bits / 8) as usize;
    for row in raw.chunks_exact_mut(count * sample) {
        match bits {
            8 => {
                for i in spp..count {
                    row[i] = row[i].wrapping_add(row[i - spp]);
                }
            }
            16 => {
                for i in spp..count {
                    let p = (i - spp) * 2;
                    let prev = u16::from_le_bytes(row[p..p + 2].try_into().unwrap());
                    let cur = u16::from_le_bytes(row[i * 2..i * 2 + 2].try_into().unwrap());
                    row[i * 2..i * 2 + 2].copy_from_slice(&prev.wrapping_add(cur).to_le_bytes());
                }
            }
            _ => {
                for i in spp..count {
                    let p = (i - spp) * 4;
                    let prev = u32::from_le_bytes(row[p..p + 4].try_into().unwrap());
                    let cur = u32::from_le_bytes(row[i * 4..i * 4 + 4].try_into().unwrap());
                    row[i * 4..i * 4 + 4].copy_from_slice(&prev.wrapping_add(cur).to_le_bytes());
                }
            }
        }
    }
}

/// undo the floating-point predictor (3): per row, cumulative byte sum,
/// then reassemble from byte planes stored most significant first
fn undo_fp(raw: &[u8], count: usize, spp: usize, sample: usize) -> Vec<u8> {
    let mut out = vec![0u8; raw.len()];
    let stride = count * sample;
    for (r, row) in raw.chunks_exact(stride).enumerate() {
        let mut planes = row.to_vec();
        // libtiff fpAcc adds each byte to the byte one pixel back, spp bytes earlier
        for i in spp..stride {
            planes[i] = planes[i].wrapping_add(planes[i - spp]);
        }
        for i in 0..count {
            for k in 0..sample {
                // byte k of the big-endian value sits in plane k
                out[r * stride + i * sample + (sample - 1 - k)] = planes[k * count + i];
            }
        }
    }
    out
}

fn native_samples<T: Sample>(raw: &[u8]) -> Vec<T> {
    raw.chunks_exact(size_of::<T>())
        .map(T::from_le_slice)
        .collect()
}

fn widened_samples<T: Sample>(raw: &[u8]) -> Vec<f64> {
    raw.chunks_exact(size_of::<T>())
        .map(|bytes| T::from_le_slice(bytes).to_f64())
        .collect()
}

fn widen(raw: &[u8], format: SampleFormat) -> Vec<f64> {
    match format {
        SampleFormat::U8 => widened_samples::<u8>(raw),
        SampleFormat::I8 => widened_samples::<i8>(raw),
        SampleFormat::U16 => widened_samples::<u16>(raw),
        SampleFormat::I16 => widened_samples::<i16>(raw),
        SampleFormat::U32 => widened_samples::<u32>(raw),
        SampleFormat::I32 => widened_samples::<i32>(raw),
        SampleFormat::F32 => widened_samples::<f32>(raw),
        SampleFormat::F64 => widened_samples::<f64>(raw),
    }
}

#[derive(Clone, Copy)]
struct PixelWindow {
    col0: usize,
    row0: usize,
    cols: usize,
    rows: usize,
}

struct PlaneFill<T> {
    absent: T,
    empty_tile: T,
}

fn copy_tile<T: Copy>(
    values: &[T],
    l: &CogLevel,
    band: usize,
    (tc, tr): (usize, usize),
    window: PixelWindow,
    out: &mut [T],
) {
    let PixelWindow {
        col0,
        row0,
        cols,
        rows,
    } = window;
    let tile_x = tc * l.tile_width;
    let tile_y = tr * l.tile_height;
    for ty in 0..l.tile_height {
        let img_y = tile_y + ty;
        if img_y < row0 || img_y > row0 + rows - 1 || img_y >= l.height {
            continue;
        }
        for tx in 0..l.tile_width {
            let img_x = tile_x + tx;
            if img_x < col0 || img_x > col0 + cols - 1 || img_x >= l.width {
                continue;
            }
            out[(img_y - row0) * cols + (img_x - col0)] =
                values[(ty * l.tile_width + tx) * l.samples + band];
        }
    }
}

fn color_map_entries(values: &[u64], bits: u32) -> Result<Vec<[u16; 3]>, Error> {
    // tiff 6.0 ColorMap holds 3 * 2^BitsPerSample shorts
    if bits > 16 || values.len() as u64 != 3u64 << bits {
        return Err(Error::Format(format!(
            "ColorMap has {} values, and a {bits} bit palette needs three per sample value",
            values.len()
        )));
    }
    let shorts: Vec<u16> = values.iter().map(|&value| value as u16).collect();
    let entries = shorts.len() / 3;
    // tiff ColorMap lists every red, then every green, then every blue
    Ok((0..entries)
        .map(|index| {
            [
                shorts[index],
                shorts[entries + index],
                shorts[2 * entries + index],
            ]
        })
        .collect())
}

fn jpeg_blocks<R: RangeRead>(
    source: &R,
    ifd: &Ifd,
    samples: u64,
    band_interleaved: bool,
) -> Result<JpegBlocks, Error> {
    if ifd.entry(262).is_none() {
        return Err(Error::Format(
            "jpeg ifd has no PhotometricInterpretation".into(),
        ));
    }
    let photometric = ifd.integer(262, 0)?;
    let encoded_colour = match (samples, photometric, band_interleaved) {
        // libtiff encodes each band of a band-interleaved file as a one-component jpeg
        (1, 0 | 1, _) | (_, 0..=2, true) => JpegColour::Grey,
        // zune-jpeg and libjpeg-turbo set the colour space from component ids, and libtiff writes 1, 2, 3 for YCbCr and R, G, B for RGB
        (3, 6, false) => JpegColour::YCbCr,
        (3, 2, false) => JpegColour::Rgb,
        _ => {
            return Err(Error::Format(format!(
                "jpeg compression with {samples} samples per pixel, PhotometricInterpretation \
                 {photometric} and band interleaving {band_interleaved}, and CogReader reads \
                 jpeg greyscale, RGB or YCbCr with 3 pixel-interleaved samples, or \
                 band-interleaved planes that are not YCbCr"
            )));
        }
    };
    let Some(entry) = ifd.entry(347) else {
        return Ok(JpegBlocks {
            tables: Vec::new(),
            encoded_colour,
        });
    };
    let mut tables = ifd.bytes(source, entry)?;
    // jpeg SOI and EOI markers
    if !tables.starts_with(&[0xFF, 0xD8]) || !tables.ends_with(&[0xFF, 0xD9]) {
        return Err(Error::Format(
            "JPEGTables does not run from an SOI to an EOI marker".into(),
        ));
    }
    tables.truncate(tables.len() - 2);
    Ok(JpegBlocks {
        tables,
        encoded_colour,
    })
}

fn parse_ifd<R: RangeRead>(
    source: &R,
    ifd: &Ifd,
    full_resolution: Option<&CogLevel>,
) -> Result<(CogLevel, Option<GeoTiffMetadata>), Error> {
    let width = ifd.integer(256, 0)? as usize;
    let height = ifd.integer(257, 0)? as usize;
    let compression = ifd.integer(259, 1)?;
    let samples = ifd.integer(277, 1)?;
    // tiff RowsPerStrip defaults to 2^32 - 1, one strip for the whole image
    let rows_per_strip = ifd.integer(278, u64::from(u32::MAX))?;
    let planar = ifd.integer(284, 1)?;
    let predictor = ifd.integer(317, 1)?;
    let mut tile_w = ifd.integer(322, 0)? as usize;
    let mut tile_h = ifd.integer(323, 0)? as usize;

    let bits_list = ifd.integers(source, 258)?;
    let format_list = ifd.integers(source, 339)?;
    let mut bits = 64u32;
    let mut format = 3u32;
    if let Some(&first) = bits_list.first() {
        if bits_list.iter().any(|&b| b != first) {
            return Err(Error::Format(
                "BitsPerSample differs across samples, every band must share one bit depth".into(),
            ));
        }
        bits = first as u32;
    }
    if let Some(&first) = format_list.first() {
        if format_list.iter().any(|&f| f != first) {
            return Err(Error::Format(
                "SampleFormat differs across samples, every band must share one sample format"
                    .into(),
            ));
        }
        format = first as u32;
    }

    if width == 0 || height == 0 {
        return Err(Error::Format("ifd missing width/height".into()));
    }
    let striped = tile_w == 0 && tile_h == 0;
    if striped {
        tile_w = width;
        tile_h = (rows_per_strip as usize).min(height);
    }
    if tile_w == 0 || tile_h == 0 {
        return Err(Error::Format(format!(
            "ifd has TileWidth {tile_w}, TileLength {tile_h} and RowsPerStrip {rows_per_strip}, \
             and CogReader needs a tile or strip size above zero"
        )));
    }
    if !matches!(compression, 1 | 5 | 7 | 8 | 50000 | 50001) {
        return Err(Error::Format(format!(
            "compression {compression} not supported, only uncompressed (1), lzw (5), jpeg (7), \
             deflate (8), zstd (50000) and webp (50001)"
        )));
    }
    if samples == 0 {
        return Err(Error::Format("SamplesPerPixel is 0".into()));
    }
    if !matches!(planar, 1 | 2) {
        return Err(Error::Format(format!(
            "PlanarConfiguration {planar}, and tiff defines only 1 and 2"
        )));
    }
    let band_interleaved = planar == 2 && samples > 1;
    let image_codec = match compression {
        7 => Some("jpeg"),
        50001 => Some("webp"),
        _ => None,
    };
    if let Some(codec) = image_codec {
        if (format, bits) != (1, 8) {
            return Err(Error::Format(format!(
                "{codec} compression with {bits} bit samples of format {format}, and CogReader \
                 reads jpeg and webp of 8 bit unsigned samples only"
            )));
        }
        if predictor != 1 {
            return Err(Error::Format(format!(
                "predictor {predictor} with {codec} compression, and libtiff applies no \
                 predictor to jpeg or webp"
            )));
        }
    }
    if compression == 50001 && (band_interleaved || !matches!(samples, 3 | 4)) {
        return Err(Error::Format(format!(
            "webp compression with {samples} samples per pixel and PlanarConfiguration {planar}, \
             and libtiff writes webp with 3 or 4 pixel-interleaved samples"
        )));
    }
    let jpeg = if compression == 7 {
        Some(jpeg_blocks(source, ifd, samples, band_interleaved)?)
    } else {
        None
    };
    let known = matches!(
        (format, bits),
        (1, 8) | (1, 16) | (1, 32) | (2, 8) | (2, 16) | (2, 32) | (3, 32) | (3, 64)
    );
    if !known {
        return Err(Error::Format(format!(
            "unsupported sample layout: {bits} bits format {format}"
        )));
    }
    let predictor_ok = match predictor {
        1 => true,
        2 => format != 3,
        3 => format == 3,
        _ => false,
    };
    if !predictor_ok {
        return Err(Error::Format(format!(
            "predictor {predictor} not supported for sample format {format}"
        )));
    }

    // GDAL_NODATA, an ascii number
    let nodata = if let Some(entry) = ifd.entry(42113) {
        let bytes = ifd.bytes(source, entry)?;
        let text: String = bytes
            .iter()
            .take_while(|&&b| b != 0)
            .map(|&b| b as char)
            .collect();
        text.trim().parse::<f64>().ok()
    } else {
        None
    };

    let color_map = ifd.integers(source, 320)?;
    let palette = if color_map.is_empty() {
        None
    } else {
        Some(color_map_entries(&color_map, bits)?)
    };

    // tiff StripOffsets and StripByteCounts, or TileOffsets and TileByteCounts
    let (offsets_tag, byte_counts_tag) = if striped { (273, 279) } else { (324, 325) };
    let tile_offsets = ifd.integers(source, offsets_tag)?;
    let tile_byte_counts = ifd.integers(source, byte_counts_tag)?;
    // tiff PlanarConfiguration 2 lists every block of the first band, then every block of the next
    let planes = if band_interleaved {
        samples as usize
    } else {
        1
    };
    let expected_tiles = width.div_ceil(tile_w) * height.div_ceil(tile_h) * planes;
    if tile_offsets.len() != expected_tiles || tile_byte_counts.len() != expected_tiles {
        return Err(Error::Format(format!(
            "{} block offsets and {} block byte counts do not match image geometry \
             ({expected_tiles} blocks)",
            tile_offsets.len(),
            tile_byte_counts.len()
        )));
    }

    let scale = ifd.entry(33550);
    let tiepoint = ifd.entry(33922);
    let (pixel_width, pixel_height, meta) = match (full_resolution, scale, tiepoint) {
        (None, Some(scale), Some(tiepoint)) => {
            let tag_bytes = |tag: u16| match ifd.entry(tag) {
                Some(entry) => ifd.bytes(source, entry),
                None => Ok(Vec::new()),
            };
            let geo_keys =
                GeoKeyDirectory::read(&tag_bytes(34735)?, &tag_bytes(34736)?, &tag_bytes(34737)?)?;
            let meta = geo_metadata(
                &ifd.bytes(source, scale)?,
                &ifd.bytes(source, tiepoint)?,
                geo_keys,
            );
            (meta.pixel_width, meta.pixel_height, Some(meta))
        }
        (None, _, _) => {
            return Err(Error::Format(
                "full resolution ifd has no ModelPixelScale and ModelTiepoint tags".into(),
            ));
        }
        (Some(_), Some(scale), _) => {
            let scale = ifd.bytes(source, scale)?;
            let scale_along =
                |off: usize| f64::from_le_bytes(scale[off..off + 8].try_into().unwrap());
            (scale_along(0), scale_along(8), None)
        }
        // gdal writes no ModelPixelScale on overview ifds
        (Some(full), None, _) => (
            full.pixel_width * full.width as f64 / width as f64,
            full.pixel_height * full.height as f64 / height as f64,
            None,
        ),
    };
    Ok((
        CogLevel {
            width,
            height,
            tile_width: tile_w,
            tile_height: tile_h,
            pixel_width,
            pixel_height,
            samples: samples as usize,
            tile_offsets,
            tile_byte_counts,
            compression: compression as u16,
            predictor: predictor as u16,
            bits,
            format,
            nodata,
            palette,
            mask: None,
            striped,
            band_interleaved,
            jpeg,
        },
        meta,
    ))
}

#[cfg(test)]
mod tests {
    use super::*;
    use std::cell::Cell;

    // 4-short header plus GTModelType, GTRasterType and the crs key
    const GEO_KEY_SHORTS: usize = 4 + 3 * 4;
    const GEO_BYTES: usize = GEO_ARRAY_BYTES + GEO_KEY_SHORTS * 2;

    fn test_raster(width: usize, height: usize) -> Raster {
        let mut data = vec![0.0; width * height];
        for (i, val) in data.iter_mut().enumerate() {
            *val = i as f64;
        }
        Raster::from_vec(width, height, data, 1.0, -9999.0).unwrap()
    }

    #[test]
    fn generate_overviews_produces_correct_sizes() {
        let raster = test_raster(100, 100);
        let overviews = generate_overviews(&raster, 3);

        assert_eq!(overviews.len(), 3);
        assert_eq!(overviews[0].width, 50);
        assert_eq!(overviews[0].height, 50);
        assert_eq!(overviews[0].factor, 2);
        assert_eq!(overviews[1].width, 25);
        assert_eq!(overviews[1].height, 25);
        assert_eq!(overviews[1].factor, 4);
        assert_eq!(overviews[2].width, 13); // (25+1)/2
        assert_eq!(overviews[2].height, 13);
        assert_eq!(overviews[2].factor, 8);
    }

    #[test]
    fn overview_averages_correctly() {
        let raster = Raster::from_vec(
            4,
            4,
            vec![
                1.0, 3.0, 5.0, 7.0, 2.0, 4.0, 6.0, 8.0, 9.0, 11.0, 13.0, 15.0, 10.0, 12.0, 14.0,
                16.0,
            ],
            1.0,
            -9999.0,
        )
        .unwrap();
        let overviews = generate_overviews(&raster, 1);
        assert_eq!(overviews.len(), 1);
        assert_eq!(overviews[0].width, 2);
        assert_eq!(overviews[0].height, 2);
        // Top-left 2×2 block: (1+3+2+4)/4 = 2.5
        assert!((overviews[0].data[0] - 2.5).abs() < 1e-10);
        // Top-right 2×2 block: (5+7+6+8)/4 = 6.5
        assert!((overviews[0].data[1] - 6.5).abs() < 1e-10);
    }

    #[test]
    fn overview_handles_nan() {
        let raster = Raster::from_vec(
            4,
            2,
            vec![1.0, f64::NAN, 3.0, 5.0, 2.0, 4.0, f64::NAN, 7.0],
            1.0,
            -9999.0,
        )
        .unwrap();
        let overviews = generate_overviews(&raster, 1);
        // Top-left: (1 + 2 + 4) / 3 = 2.333...
        assert!((overviews[0].data[0] - 7.0 / 3.0).abs() < 1e-10);
    }

    #[test]
    fn extract_tile_basic() {
        let raster = test_raster(8, 8);
        let tile = extract_tile(&raster, 0, 0, 4, 4);
        assert_eq!(tile.len(), 16);
        assert!((tile[0] - 0.0).abs() < 1e-10);
        assert!((tile[1] - 1.0).abs() < 1e-10);
    }

    #[test]
    fn extract_tile_boundary() {
        let raster = test_raster(6, 6);
        let tile = extract_tile(&raster, 1, 1, 4, 4);
        assert_eq!(tile.len(), 16);
        // Pixels beyond raster extent should be NaN
        assert!(tile[15].is_nan()); // (4+3, 4+3) = (7,7) is out of 6×6
    }

    #[test]
    fn raster_to_tiles_count() {
        let data: Vec<f64> = (0..100).map(|i| i as f64).collect();
        let tiles = raster_to_tiles(&data, 10, 10, 4, 4);
        // 10/4 = 3 tiles across, 3 down = 9 tiles
        assert_eq!(tiles.len(), 9);
        // Each tile: 4*4*8 = 128 bytes
        assert_eq!(tiles[0].len(), 128);
    }

    #[test]
    fn write_cog_produces_valid_tiff() {
        let raster = test_raster(16, 16);
        let params = CogParams {
            tile_width: 8,
            tile_height: 8,
            overview_levels: 1,
            geo_keys: GeoKeyDirectory::geographic(4326),
            origin_x: -180.0,
            origin_y: 90.0,
            pixel_width: 0.1,
            pixel_height: 0.1,
            deflate: false,
            ..CogParams::default()
        };

        let mut buf = io::Cursor::new(Vec::new());
        write_cog(&raster, &params, &mut buf).unwrap();
        let bytes = buf.into_inner();

        // TIFF header
        assert_eq!(&bytes[0..2], b"II"); // Little-endian
        assert_eq!(bytes[2], 42); // TIFF magic
        assert_eq!(bytes[3], 0);
        // File should be non-trivially sized (header + IFDs + tiles)
        assert!(bytes.len() > 200);
    }

    #[test]
    fn write_cog_single_tile() {
        let raster = test_raster(4, 4);
        let params = CogParams {
            tile_width: 8,
            tile_height: 8,
            overview_levels: 0,
            geo_keys: GeoKeyDirectory::projected(32632),
            origin_x: 500000.0,
            origin_y: 5000000.0,
            pixel_width: 10.0,
            pixel_height: 10.0,
            deflate: false,
            ..CogParams::default()
        };

        let mut buf = io::Cursor::new(Vec::new());
        write_cog(&raster, &params, &mut buf).unwrap();
        let bytes = buf.into_inner();
        assert_eq!(&bytes[0..2], b"II");
    }

    #[test]
    fn writing_tile_by_tile_matches_the_in_memory_writer() {
        let (width, height) = (37, 21);
        let second: Vec<f64> = (0..width * height).map(|i| (i % 251) as f64).collect();
        let bands = BandedRaster::new(vec![
            test_raster(width, height),
            Raster::from_vec(width, height, second, 1.0, f64::NAN).unwrap(),
        ])
        .unwrap();
        let params = CogParams {
            tile_width: 16,
            tile_height: 16,
            overview_levels: 2,
            deflate: true,
            nodata: Some(0.0),
            format: SampleFormat::U16,
            geo_keys: crate::geotiff::user_defined_lcc_keys(),
            ..CogParams::default()
        };
        let mut in_memory = io::Cursor::new(Vec::new());
        write_cog_bands(&bands, &params, &mut in_memory).unwrap();

        let per_band: Vec<Vec<Overview>> = bands
            .bands()
            .iter()
            .map(|band| generate_overviews(band, params.overview_levels))
            .collect();
        let mut requested = Vec::new();
        let mut streamed = io::Cursor::new(Vec::new());
        write_cog_tiles(
            width,
            height,
            2,
            &params,
            |level, tile_col, tile_row| {
                requested.push(level);
                let (planes, level_width, level_height): (Vec<&[f64]>, usize, usize) = if level == 0
                {
                    (
                        bands.bands().iter().map(|b| b.data()).collect(),
                        width,
                        height,
                    )
                } else {
                    let overview = &per_band[0][level - 1];
                    (
                        per_band
                            .iter()
                            .map(|b| b[level - 1].data.as_slice())
                            .collect(),
                        overview.width,
                        overview.height,
                    )
                };
                let tiles = bands_to_tiles(
                    &planes,
                    level_width,
                    level_height,
                    16,
                    16,
                    params.format,
                    params.nodata,
                )?;
                Ok(tiles[tile_row * level_width.div_ceil(16) + tile_col].clone())
            },
            &mut streamed,
        )
        .unwrap();

        assert_eq!(streamed.into_inner(), in_memory.into_inner());
        assert_eq!(requested, vec![2, 1, 1, 0, 0, 0, 0, 0, 0]);
    }

    struct RecordingReader<'a> {
        data: &'a [u8],
        fetched: Cell<usize>,
    }

    impl RangeRead for RecordingReader<'_> {
        fn read_range(&self, offset: u64, len: u64) -> Result<Vec<u8>, Error> {
            self.fetched.set(self.fetched.get() + len as usize);
            self.data.read_range(offset, len)
        }
    }

    fn write_test_cog(
        width: usize,
        height: usize,
        levels: u32,
        geo_keys: GeoKeyDirectory,
    ) -> (Raster, Vec<u8>) {
        let raster = test_raster(width, height);
        let params = CogParams {
            tile_width: 16,
            tile_height: 16,
            overview_levels: levels,
            geo_keys,
            origin_x: 10.0,
            origin_y: 50.0,
            pixel_width: 0.5,
            pixel_height: 0.5,
            deflate: false,
            ..CogParams::default()
        };
        let mut buf = io::Cursor::new(Vec::new());
        write_cog(&raster, &params, &mut buf).unwrap();
        (raster, buf.into_inner())
    }

    #[test]
    fn read_window_roundtrips_full_resolution() {
        let (raster, bytes) = write_test_cog(100, 80, 2, GeoKeyDirectory::geographic(4326));
        let reader = CogReader::open(bytes.as_slice()).unwrap();
        let window = reader.read_window(0, 7, 5, 40, 30).unwrap();
        for row in 0..30 {
            for col in 0..40 {
                let expected = raster.data()[(row + 5) * 100 + (col + 7)];
                let got = window.data()[row * 40 + col];
                assert!(
                    (got - expected).abs() < 1e-12,
                    "mismatch at ({col},{row}): {got} vs {expected}"
                );
            }
        }
    }

    #[test]
    fn read_window_overview_matches_generated() {
        let (raster, bytes) = write_test_cog(64, 64, 1, GeoKeyDirectory::geographic(4326));
        let overviews = generate_overviews(&raster, 1);
        let reader = CogReader::open(bytes.as_slice()).unwrap();
        assert_eq!(reader.levels().len(), 2);
        let window = reader.read_window(1, 0, 0, 32, 32).unwrap();
        assert_eq!(window.data().len(), 32 * 32);
        assert_eq!(overviews[0].data.len(), 32 * 32);
        for (read, generated) in window.data().iter().zip(&overviews[0].data) {
            assert!((read - generated).abs() < 1e-12);
        }
    }

    #[test]
    fn read_window_pads_outside_with_nan() {
        let (_, bytes) = write_test_cog(20, 20, 0, GeoKeyDirectory::geographic(4326));
        let reader = CogReader::open(bytes.as_slice()).unwrap();
        let window = reader.read_window(0, 10, 10, 20, 20).unwrap();
        assert!(!window.data()[0].is_nan());
        assert!(window.data()[20 * 10 + 15].is_nan());
    }

    #[test]
    fn epsg_roundtrips_through_geokeys() {
        let (_, bytes) = write_test_cog(20, 20, 0, GeoKeyDirectory::projected(32632));
        let reader = CogReader::open(bytes.as_slice()).unwrap();
        assert_eq!(reader.meta().geo_keys.epsg(), Some(32632));
        assert!((reader.meta().origin_x - 10.0).abs() < 1e-12);
        assert!((reader.meta().pixel_width - 0.5).abs() < 1e-12);

        let (_, bytes) = write_test_cog(20, 20, 0, GeoKeyDirectory::geographic(4326));
        let reader = CogReader::open(bytes.as_slice()).unwrap();
        assert_eq!(reader.meta().geo_keys.epsg(), Some(4326));
    }

    #[test]
    fn user_defined_geokeys_land_on_every_level_and_survive_a_copy() {
        let raster = test_raster(40, 40);
        let params = CogParams {
            tile_width: 16,
            tile_height: 16,
            overview_levels: 2,
            geo_keys: crate::geotiff::user_defined_lcc_keys(),
            ..CogParams::default()
        };
        let mut first = io::Cursor::new(Vec::new());
        write_cog(&raster, &params, &mut first).unwrap();
        let first = first.into_inner();

        let chain = ifd_chain(&first);
        assert_eq!(chain.len(), 3);
        for ifd in &chain {
            assert_eq!(
                ifd.entry(34736).map(|(kind, count, _)| (kind, count)),
                Some((12, 6))
            );
            let (kind, count, at) = ifd.entry(34737).expect("GeoAsciiParams");
            assert_eq!((kind, count), (2, 19));
            let at = at as usize;
            assert_eq!(&first[at..at + 19], b"Daymet LCC|WGS 84|\0");
        }

        let reader = CogReader::open(first.as_slice()).unwrap();
        assert_eq!(
            reader.meta().geo_keys,
            crate::geotiff::user_defined_lcc_keys()
        );
        assert_eq!(reader.meta().geo_keys.epsg(), None);
        let window = reader.read_window(2, 0, 0, 10, 10).unwrap();
        assert_eq!(window.width(), 10);

        let copied = CogParams {
            geo_keys: reader.meta().geo_keys.clone(),
            ..params
        };
        let mut copy = io::Cursor::new(Vec::new());
        write_cog(&raster, &copied, &mut copy).unwrap();
        assert_eq!(copy.into_inner(), first, "a copy carries the same keys");
    }

    #[test]
    fn write_cog_declares_pixel_is_area_when_the_keys_leave_it_out() {
        let mut geo_keys = crate::geotiff::user_defined_lcc_keys();
        geo_keys.keys.retain(|key| key.id != 1025);
        let params = CogParams {
            tile_width: 16,
            tile_height: 16,
            overview_levels: 0,
            geo_keys,
            ..CogParams::default()
        };
        let mut bytes = io::Cursor::new(Vec::new());
        write_cog(&test_raster(20, 20), &params, &mut bytes).unwrap();
        let reader = CogReader::open(bytes.get_ref().as_slice()).unwrap();
        assert_eq!(
            reader.meta().geo_keys,
            crate::geotiff::user_defined_lcc_keys(),
            "GTRasterTypeGeoKey comes back as PixelIsArea"
        );
    }

    #[test]
    fn select_level_picks_coarsest_sufficient() {
        let (_, bytes) = write_test_cog(128, 128, 3, GeoKeyDirectory::geographic(4326));
        let reader = CogReader::open(bytes.as_slice()).unwrap();
        // levels at 0.5, 1.0, 2.0, 4.0
        assert_eq!(reader.select_level(0.5), 0);
        assert_eq!(reader.select_level(0.1), 0);
        assert_eq!(reader.select_level(1.4), 1);
        assert_eq!(reader.select_level(2.0), 2);
        assert_eq!(reader.select_level(100.0), 3);
    }

    #[test]
    fn window_read_fetches_a_fraction_of_the_file() {
        let (_, bytes) = write_test_cog(512, 512, 0, GeoKeyDirectory::geographic(4326));
        let total = bytes.len();
        let reader = CogReader::open(RecordingReader {
            data: &bytes,
            fetched: Cell::new(0),
        })
        .unwrap();
        let window = reader.read_window(0, 100, 100, 16, 16).unwrap();
        assert!(!window.data()[0].is_nan());
        let fetched = reader.source.fetched.get();
        assert!(
            fetched * 10 < total,
            "fetched {fetched} of {total} bytes for one small window"
        );
    }

    #[test]
    fn overview_ifd_declares_scaled_pixel_size() {
        let (_, bytes) = write_test_cog(64, 64, 2, GeoKeyDirectory::geographic(4326));
        let reader = CogReader::open(bytes.as_slice()).unwrap();
        let widths: Vec<f64> = reader.levels().iter().map(|l| l.pixel_width).collect();
        assert_eq!(widths, vec![0.5, 1.0, 2.0]);
    }

    #[test]
    fn deflate_roundtrips_and_shrinks_the_file() {
        let raster = test_raster(100, 80);
        let mut params = CogParams {
            tile_width: 16,
            tile_height: 16,
            overview_levels: 2,
            ..CogParams::default()
        };
        let mut plain = io::Cursor::new(Vec::new());
        write_cog(&raster, &params, &mut plain).unwrap();
        params.deflate = true;
        let mut packed = io::Cursor::new(Vec::new());
        write_cog(&raster, &params, &mut packed).unwrap();
        let (plain, packed) = (plain.into_inner(), packed.into_inner());
        assert!(
            packed.len() < plain.len(),
            "deflate did not shrink the file"
        );

        let reader = CogReader::open(packed.as_slice()).unwrap();
        let window = reader.read_window(0, 0, 0, 100, 80).unwrap();
        for (a, b) in window.data().iter().zip(raster.data()) {
            assert!((a - b).abs() < 1e-12);
        }
    }

    /// minimal single-tile tiff with an arbitrary sample layout, for
    /// exercising decode paths the writer does not produce
    #[allow(clippy::too_many_arguments)]
    fn build_test_tiff(
        width: u32,
        height: u32,
        bits: u32,
        format: u32,
        compression: u16,
        predictor: u16,
        nodata: Option<&str>,
        tile: &[u8],
    ) -> Vec<u8> {
        let nod: Option<Vec<u8>> = nodata.map(|s| {
            let mut v = s.as_bytes().to_vec();
            v.push(0);
            v
        });
        let n: u32 = if nod.is_some() { 16 } else { 15 };
        let aux = 8 + 2 + n * 12 + 4;
        let (scale_off, tp_off, gk_off, nod_off) = (aux, aux + 24, aux + 72, aux + 88);
        let nod_stored = nod.as_ref().filter(|v| v.len() > 4);
        let tile_off = nod_off + nod_stored.map_or(0, |v| v.len() as u32);

        let mut buf = Vec::new();
        buf.extend_from_slice(b"II");
        push_u16(&mut buf, 42);
        push_u32(&mut buf, 8);
        push_u16(&mut buf, n as u16);
        push_entry(&mut buf, 256, 3, 1, width);
        push_entry(&mut buf, 257, 3, 1, height);
        push_entry(&mut buf, 258, 3, 1, bits);
        push_entry(&mut buf, 259, 3, 1, u32::from(compression));
        push_entry(&mut buf, 262, 3, 1, 1);
        push_entry(&mut buf, 277, 3, 1, 1);
        push_entry(&mut buf, 317, 3, 1, u32::from(predictor));
        push_entry(&mut buf, 322, 3, 1, width);
        push_entry(&mut buf, 323, 3, 1, height);
        push_entry(&mut buf, 324, 4, 1, tile_off);
        push_entry(&mut buf, 325, 4, 1, tile.len() as u32);
        push_entry(&mut buf, 339, 3, 1, format);
        push_entry(&mut buf, 33550, 12, 3, scale_off);
        push_entry(&mut buf, 33922, 12, 6, tp_off);
        push_entry(&mut buf, 34735, 3, 8, gk_off);
        if let Some(v) = &nod {
            let value = if v.len() <= 4 {
                let mut b = [0u8; 4];
                b[..v.len()].copy_from_slice(v);
                u32::from_le_bytes(b)
            } else {
                nod_off
            };
            push_entry(&mut buf, 42113, 2, v.len() as u32, value);
        }
        push_u32(&mut buf, 0);

        for v in [1.0f64, 1.0, 0.0] {
            buf.extend_from_slice(&v.to_le_bytes());
        }
        for v in [0.0f64, 0.0, 0.0, 5.0, 55.0, 0.0] {
            buf.extend_from_slice(&v.to_le_bytes());
        }
        for v in [1u16, 1, 0, 1, 2048, 0, 1, 4326] {
            push_u16(&mut buf, v);
        }
        if let Some(v) = nod_stored {
            buf.extend_from_slice(v);
        }
        buf.extend_from_slice(tile);
        buf
    }

    fn zlib(bytes: &[u8]) -> Vec<u8> {
        let mut enc = flate2::write::ZlibEncoder::new(Vec::new(), flate2::Compression::default());
        enc.write_all(bytes).unwrap();
        enc.finish().unwrap()
    }

    fn read_all(bytes: &[u8], w: usize, h: usize) -> Vec<f64> {
        let reader = CogReader::open(bytes).unwrap();
        reader.read_window(0, 0, 0, w, h).unwrap().data().to_vec()
    }

    #[test]
    fn uint16_and_int16_tiles_decode() {
        let vals: Vec<u16> = (0..256u16).map(|i| i * 17 % 991).collect();
        let raw: Vec<u8> = vals.iter().flat_map(|v| v.to_le_bytes()).collect();
        let tiff = build_test_tiff(16, 16, 16, 1, 1, 1, None, &raw);
        let got = read_all(&tiff, 16, 16);
        for (g, v) in got.iter().zip(&vals) {
            assert_eq!(*g, f64::from(*v));
        }

        let vals: Vec<i16> = (0..256i32).map(|i| (i * 89 % 1000 - 500) as i16).collect();
        let raw: Vec<u8> = vals.iter().flat_map(|v| v.to_le_bytes()).collect();
        let tiff = build_test_tiff(16, 16, 16, 2, 1, 1, None, &raw);
        let got = read_all(&tiff, 16, 16);
        for (g, v) in got.iter().zip(&vals) {
            assert_eq!(*g, f64::from(*v));
        }
    }

    #[test]
    fn float32_tile_decodes() {
        let vals: Vec<f32> = (0..256).map(|i| i as f32 * 1.25 - 100.5).collect();
        let raw: Vec<u8> = vals.iter().flat_map(|v| v.to_le_bytes()).collect();
        let tiff = build_test_tiff(16, 16, 32, 3, 1, 1, None, &raw);
        let got = read_all(&tiff, 16, 16);
        for (g, v) in got.iter().zip(&vals) {
            assert_eq!(*g, f64::from(*v));
        }
    }

    #[test]
    fn horizontal_predictor_deflate_uint16_decodes() {
        let vals: Vec<u16> = (0..256u16).map(|i| 1000 + (i % 16) * 3 + i / 16).collect();
        let mut diffed = Vec::with_capacity(256);
        for row in vals.chunks(16) {
            diffed.push(row[0]);
            for i in 1..16 {
                diffed.push(row[i].wrapping_sub(row[i - 1]));
            }
        }
        let raw: Vec<u8> = diffed.iter().flat_map(|v| v.to_le_bytes()).collect();
        let tiff = build_test_tiff(16, 16, 16, 1, 8, 2, None, &zlib(&raw));
        let got = read_all(&tiff, 16, 16);
        for (g, v) in got.iter().zip(&vals) {
            assert_eq!(*g, f64::from(*v));
        }
    }

    #[test]
    fn floating_point_predictor_decodes() {
        let vals: Vec<f32> = (0..256).map(|i| (i as f32).sin() * 500.0).collect();
        let width = 16usize;
        let mut encoded = Vec::new();
        for row in vals.chunks(width) {
            // byte planes, most significant first, then forward differencing
            let mut planes = vec![0u8; width * 4];
            for (i, v) in row.iter().enumerate() {
                for (k, b) in v.to_be_bytes().iter().enumerate() {
                    planes[k * width + i] = *b;
                }
            }
            for i in (1..planes.len()).rev() {
                planes[i] = planes[i].wrapping_sub(planes[i - 1]);
            }
            encoded.extend_from_slice(&planes);
        }
        let tiff = build_test_tiff(16, 16, 32, 3, 8, 3, None, &zlib(&encoded));
        let got = read_all(&tiff, 16, 16);
        for (g, v) in got.iter().zip(&vals) {
            assert_eq!(*g, f64::from(*v));
        }
    }

    #[test]
    fn nodata_maps_to_nan_inline_and_stored() {
        // short ascii fits in the value field
        let vals: Vec<u16> = (0..256u16)
            .map(|i| if i.is_multiple_of(7) { 0 } else { i })
            .collect();
        let raw: Vec<u8> = vals.iter().flat_map(|v| v.to_le_bytes()).collect();
        let tiff = build_test_tiff(16, 16, 16, 1, 1, 1, Some("0"), &raw);
        let got = read_all(&tiff, 16, 16);
        for (g, v) in got.iter().zip(&vals) {
            if *v == 0 {
                assert!(g.is_nan(), "nodata value survived: {g}");
            } else {
                assert_eq!(*g, f64::from(*v));
            }
        }

        // long ascii goes through the offset path
        let vals: Vec<f32> = (0..256)
            .map(|i| if i % 5 == 0 { -9999.25 } else { i as f32 })
            .collect();
        let raw: Vec<u8> = vals.iter().flat_map(|v| v.to_le_bytes()).collect();
        let tiff = build_test_tiff(16, 16, 32, 3, 1, 1, Some("-9999.25"), &raw);
        let got = read_all(&tiff, 16, 16);
        for (i, (g, v)) in got.iter().zip(&vals).enumerate() {
            if i.is_multiple_of(5) {
                assert!(g.is_nan());
            } else {
                assert_eq!(*g, f64::from(*v));
            }
        }
    }

    fn test_bands(width: usize, height: usize, count: usize) -> BandedRaster {
        let bands = (0..count)
            .map(|b| {
                let data = (0..width * height)
                    .map(|i| i as f64 * 0.25 + b as f64 * 1000.0)
                    .collect();
                Raster::from_vec(width, height, data, 1.0, -9999.0).unwrap()
            })
            .collect();
        BandedRaster::new(bands).unwrap()
    }

    fn banded_params(deflate: bool) -> CogParams {
        CogParams {
            tile_width: 16,
            tile_height: 16,
            overview_levels: 1,
            geo_keys: GeoKeyDirectory::geographic(4326),
            origin_x: 10.0,
            origin_y: 50.0,
            pixel_width: 0.5,
            pixel_height: 0.5,
            deflate,
            ..CogParams::default()
        }
    }

    fn write_test_cog_bands(bands: &BandedRaster, deflate: bool) -> Vec<u8> {
        let mut buf = io::Cursor::new(Vec::new());
        write_cog_bands(bands, &banded_params(deflate), &mut buf).unwrap();
        buf.into_inner()
    }

    fn assert_close(got: &[f64], want: &[f64], what: &str) {
        assert_eq!(got.len(), want.len(), "{what}: length");
        for (i, (g, w)) in got.iter().zip(want).enumerate() {
            assert!((g - w).abs() < 1e-12, "{what}: {g} vs {w} at {i}");
        }
    }

    #[test]
    fn banded_roundtrips_at_base_and_overview() {
        for count in [2, 3, 4] {
            for deflate in [false, true] {
                let bands = test_bands(40, 30, count);
                let bytes = write_test_cog_bands(&bands, deflate);
                let reader = CogReader::open(bytes.as_slice()).unwrap();
                assert_eq!(reader.levels().len(), 2);
                assert_eq!(reader.levels()[0].samples, count);

                let base = reader.read_window_bands(0, 0, 0, 40, 30).unwrap();
                assert_eq!(base.band_count(), count);
                for b in 0..count {
                    assert_close(
                        base.band(b).unwrap().data(),
                        bands.band(b).unwrap().data(),
                        &format!("band {b} of {count}, deflate {deflate}"),
                    );
                }

                let ov = reader.read_window_bands(1, 0, 0, 20, 15).unwrap();
                for b in 0..count {
                    let expected = generate_overviews(bands.band(b).unwrap(), 1);
                    assert_close(
                        ov.band(b).unwrap().data(),
                        &expected[0].data,
                        &format!("overview band {b} of {count}"),
                    );
                }
            }
        }
    }

    #[test]
    fn banded_window_offset_from_the_origin() {
        let bands = test_bands(40, 30, 3);
        let bytes = write_test_cog_bands(&bands, true);
        let reader = CogReader::open(bytes.as_slice()).unwrap();
        let window = reader.read_window_bands(0, 7, 5, 20, 18).unwrap();
        for b in 0..3 {
            let src = bands.band(b).unwrap().data();
            let got = window.band(b).unwrap().data();
            for row in 0..18 {
                for col in 0..20 {
                    let want = src[(row + 5) * 40 + (col + 7)];
                    assert!((got[row * 20 + col] - want).abs() < 1e-12);
                }
            }
        }
    }

    #[test]
    fn read_window_on_a_multi_band_cog_points_at_read_window_bands() {
        let bytes = write_test_cog_bands(&test_bands(20, 20, 3), false);
        let reader = CogReader::open(bytes.as_slice()).unwrap();
        let err = reader.read_window(0, 0, 0, 4, 4).unwrap_err().to_string();
        assert!(err.contains("read_window_bands"), "unhelpful error: {err}");
        assert!(err.contains('3'), "error omits the sample count: {err}");
    }

    #[test]
    fn single_band_agrees_through_both_paths() {
        let (raster, bytes) = write_test_cog(64, 48, 1, GeoKeyDirectory::geographic(4326));
        let reader = CogReader::open(bytes.as_slice()).unwrap();
        let plain = reader.read_window(0, 3, 4, 20, 20).unwrap();
        let banded = reader.read_window_bands(0, 3, 4, 20, 20).unwrap();
        assert_eq!(banded.band_count(), 1);
        assert_eq!(plain.data(), banded.band(0).unwrap().data());
        for row in 0..20 {
            for col in 0..20 {
                let want = raster.data()[(row + 4) * 64 + (col + 3)];
                assert!((plain.data()[row * 20 + col] - want).abs() < 1e-12);
            }
        }

        // one band through write_cog_bands matches write_cog
        let one = BandedRaster::new(vec![raster.clone()]).unwrap();
        let mut via_bands = io::Cursor::new(Vec::new());
        write_cog_bands(&one, &banded_params(false), &mut via_bands).unwrap();
        let mut via_plain = io::Cursor::new(Vec::new());
        write_cog(&raster, &banded_params(false), &mut via_plain).unwrap();
        assert_eq!(via_bands.into_inner(), via_plain.into_inner());
    }

    /// single-tile multi-band tiff with explicit per-sample bits and
    /// formats, for layouts the writer does not produce
    fn build_banded_tiff(
        width: u32,
        height: u32,
        bits: &[u16],
        formats: &[u16],
        planar: u16,
        predictor: u16,
        blocks: &[Vec<u8>],
    ) -> Vec<u8> {
        let samples = bits.len() as u32;
        let block_count = blocks.len() as u32;
        let n: u32 = 16;
        let aux = 8 + 2 + n * 12 + 4;
        let (scale_off, tp_off, gk_off) = (aux, aux + 24, aux + 72);
        let arrays_off = aux + 88;
        let block_arrays_off = arrays_off + if samples > 2 { samples * 4 } else { 0 };
        let mut data_off = block_arrays_off + if block_count > 1 { block_count * 8 } else { 0 };
        let mut offsets = Vec::new();
        for block in blocks {
            offsets.push(data_off);
            data_off += block.len() as u32;
        }
        let byte_counts: Vec<u32> = blocks.iter().map(|block| block.len() as u32).collect();
        let (offsets_value, counts_value) = if block_count == 1 {
            (offsets[0], byte_counts[0])
        } else {
            (block_arrays_off, block_arrays_off + block_count * 4)
        };
        let pack = |v: &[u16]| -> u32 {
            let hi = v.get(1).copied().unwrap_or(0);
            u32::from(v[0]) | (u32::from(hi) << 16)
        };

        let mut buf = Vec::new();
        buf.extend_from_slice(b"II");
        push_u16(&mut buf, 42);
        push_u32(&mut buf, 8);
        push_u16(&mut buf, n as u16);
        push_entry(&mut buf, 256, 3, 1, width);
        push_entry(&mut buf, 257, 3, 1, height);
        let bits_value = if samples > 2 { arrays_off } else { pack(bits) };
        push_entry(&mut buf, 258, 3, samples, bits_value);
        push_entry(&mut buf, 259, 3, 1, 1);
        push_entry(&mut buf, 262, 3, 1, 1);
        push_entry(&mut buf, 277, 3, 1, samples);
        push_entry(&mut buf, 284, 3, 1, u32::from(planar));
        push_entry(&mut buf, 317, 3, 1, u32::from(predictor));
        push_entry(&mut buf, 322, 3, 1, width);
        push_entry(&mut buf, 323, 3, 1, height);
        push_entry(&mut buf, 324, 4, block_count, offsets_value);
        push_entry(&mut buf, 325, 4, block_count, counts_value);
        let formats_value = if samples > 2 {
            arrays_off + samples * 2
        } else {
            pack(formats)
        };
        push_entry(&mut buf, 339, 3, samples, formats_value);
        push_entry(&mut buf, 33550, 12, 3, scale_off);
        push_entry(&mut buf, 33922, 12, 6, tp_off);
        push_entry(&mut buf, 34735, 3, 8, gk_off);
        push_u32(&mut buf, 0);

        for v in [1.0f64, 1.0, 0.0] {
            buf.extend_from_slice(&v.to_le_bytes());
        }
        for v in [0.0f64, 0.0, 0.0, 5.0, 55.0, 0.0] {
            buf.extend_from_slice(&v.to_le_bytes());
        }
        for v in [1u16, 1, 0, 1, 2048, 0, 1, 4326] {
            push_u16(&mut buf, v);
        }
        if samples > 2 {
            for v in bits.iter().chain(formats) {
                push_u16(&mut buf, *v);
            }
        }
        if block_count > 1 {
            for value in offsets.iter().chain(&byte_counts) {
                push_u32(&mut buf, *value);
            }
        }
        for block in blocks {
            buf.extend_from_slice(block);
        }
        buf
    }

    #[test]
    fn foreign_multi_band_tile_deinterleaves() {
        // three uint16 bands, pixel-interleaved, not written by write_cog
        let pixels = 16 * 16;
        let bands: Vec<Vec<u16>> = (0..3)
            .map(|b| (0..pixels).map(|i| (i * 7 + b * 3000) as u16).collect())
            .collect();
        let mut raw = Vec::new();
        for p in 0..pixels {
            for band in &bands {
                raw.extend_from_slice(&band[p].to_le_bytes());
            }
        }
        let tiff = build_banded_tiff(16, 16, &[16; 3], &[1; 3], 1, 1, &[raw]);
        let reader = CogReader::open(tiff.as_slice()).unwrap();
        let got = reader.read_window_bands(0, 0, 0, 16, 16).unwrap();
        assert_eq!(got.band_count(), 3);
        for (b, band) in bands.iter().enumerate() {
            let want: Vec<f64> = band.iter().map(|&v| f64::from(v)).collect();
            assert_close(got.band(b).unwrap().data(), &want, &format!("band {b}"));
        }
    }

    fn open_err(bytes: &[u8]) -> String {
        match CogReader::open(bytes) {
            Err(e) => e.to_string(),
            Ok(_) => panic!("expected open to reject this file"),
        }
    }

    #[test]
    fn mismatched_sample_layouts_error_at_open() {
        let raw = vec![0u8; 16 * 16 * 2 * 8];
        // two samples, one 64-bit and one 32-bit, packed in the value field
        let tiff = build_banded_tiff(16, 16, &[64, 32], &[3, 3], 1, 1, &[raw]);
        let err = open_err(&tiff);
        assert!(err.contains("BitsPerSample"), "{err}");

        // three samples, formats read from the offset array
        let raw = vec![0u8; 16 * 16 * 3 * 8];
        let tiff = build_banded_tiff(16, 16, &[64; 3], &[3, 3, 1], 1, 1, &[raw]);
        let err = open_err(&tiff);
        assert!(err.contains("SampleFormat"), "{err}");
    }

    #[test]
    fn band_interleaved_tiles_read_each_band_from_its_own_block() {
        let pixels = 16 * 16;
        let bands: Vec<Vec<u16>> = (0..3)
            .map(|b| (0..pixels).map(|i| (i * 7 + b * 3000) as u16).collect())
            .collect();
        let blocks: Vec<Vec<u8>> = bands
            .iter()
            .map(|band| band.iter().flat_map(|v| v.to_le_bytes()).collect())
            .collect();
        let tiff = build_banded_tiff(16, 16, &[16; 3], &[1; 3], 2, 1, &blocks);
        let reader = CogReader::open(tiff.as_slice()).unwrap();
        let got = reader.read_window_typed(0, 3, 5, 10, 9).unwrap();
        assert_eq!(got.len(), 3);
        for (b, band) in bands.iter().enumerate() {
            let TypedBand::U16 { samples, .. } = &got[b] else {
                panic!("a 16 bit unsigned tiff reads as U16");
            };
            for row in 0..9 {
                for col in 0..10 {
                    assert_eq!(
                        samples.values()[row * 10 + col],
                        band[(row + 5) * 16 + col + 3],
                        "band {b} row {row} col {col}"
                    );
                }
            }
        }
    }

    #[test]
    fn a_floating_point_predictor_over_pixel_interleaved_bands_reads_each_band() {
        let (side, bands) = (16usize, 3usize);
        let values: Vec<f32> = (0..side * side * bands)
            .map(|i| (i as f32 * 0.37).sin() * 900.0 + (i % bands) as f32 * 2000.0)
            .collect();
        let raw: Vec<u8> = values.iter().flat_map(|v| v.to_le_bytes()).collect();
        let tile = with_predictor(&raw, 3, side, bands, 4);
        let tiff = build_banded_tiff(16, 16, &[32; 3], &[3; 3], 1, 3, &[tile]);
        let reader = CogReader::open(tiff.as_slice()).unwrap();
        let got = reader.read_window_bands(0, 0, 0, side, side).unwrap();
        for band in 0..bands {
            let want: Vec<f64> = values
                .iter()
                .skip(band)
                .step_by(bands)
                .map(|&v| f64::from(v))
                .collect();
            assert_eq!(
                got.band(band).unwrap().data(),
                want.as_slice(),
                "band {band}"
            );
        }
    }

    fn build_bigtiff_u16(width: u32, height: u32, tile_side: u32, tiles: &[Vec<u8>]) -> Vec<u8> {
        let tile_count = tiles.len() as u64;
        let entry_count = 15u64;
        let aux = 16 + 8 + entry_count * 20 + 8;
        let (scale_at, tiepoint_at, geokeys_at) = (aux, aux + 24, aux + 72);
        let (offsets_at, counts_at) = (aux + 88, aux + 88 + tile_count * 8);
        let mut tile_at = counts_at + tile_count * 8;
        let mut offsets = Vec::new();
        for tile in tiles {
            offsets.push(tile_at);
            tile_at += tile.len() as u64;
        }
        let mut nodata = [0u8; 8];
        nodata[..5].copy_from_slice(b"9999\0");

        let mut buf = Vec::new();
        buf.extend_from_slice(b"II");
        push_u16(&mut buf, 43);
        push_u16(&mut buf, 8);
        push_u16(&mut buf, 0);
        buf.extend_from_slice(&16u64.to_le_bytes());
        buf.extend_from_slice(&entry_count.to_le_bytes());
        let mut entry = |tag: u16, kind: u16, count: u64, value: [u8; 8]| {
            push_u16(&mut buf, tag);
            push_u16(&mut buf, kind);
            buf.extend_from_slice(&count.to_le_bytes());
            buf.extend_from_slice(&value);
        };
        let short = |value: u32| u64::from(value).to_le_bytes();
        entry(256, 3, 1, short(width));
        entry(257, 3, 1, short(height));
        entry(258, 3, 1, short(16));
        entry(259, 3, 1, short(1));
        entry(262, 3, 1, short(1));
        entry(277, 3, 1, short(1));
        entry(322, 3, 1, short(tile_side));
        entry(323, 3, 1, short(tile_side));
        entry(324, 16, tile_count, offsets_at.to_le_bytes());
        entry(325, 16, tile_count, counts_at.to_le_bytes());
        entry(339, 3, 1, short(1));
        entry(33550, 12, 3, scale_at.to_le_bytes());
        entry(33922, 12, 6, tiepoint_at.to_le_bytes());
        entry(34735, 3, 8, geokeys_at.to_le_bytes());
        entry(42113, 2, 5, nodata);
        buf.extend_from_slice(&0u64.to_le_bytes());

        for v in [1.0f64, 1.0, 0.0] {
            buf.extend_from_slice(&v.to_le_bytes());
        }
        for v in [0.0f64, 0.0, 0.0, 5.0, 55.0, 0.0] {
            buf.extend_from_slice(&v.to_le_bytes());
        }
        for v in [1u16, 1, 0, 1, 2048, 0, 1, 4326] {
            push_u16(&mut buf, v);
        }
        for value in &offsets {
            buf.extend_from_slice(&value.to_le_bytes());
        }
        for tile in tiles {
            buf.extend_from_slice(&(tile.len() as u64).to_le_bytes());
        }
        for tile in tiles {
            buf.extend_from_slice(tile);
        }
        buf
    }

    #[test]
    fn a_bigtiff_reads_its_long8_tile_offsets_inline_nodata_and_crs() {
        let (width, height, side) = (16usize, 8usize, 8usize);
        let values: Vec<u16> = (0..width * height)
            .map(|i| if i % 9 == 4 { 9999 } else { i as u16 * 3 })
            .collect();
        let tiles: Vec<Vec<u8>> = (0..2)
            .map(|tile_column| {
                (0..side)
                    .flat_map(|row| {
                        let start = row * width + tile_column * side;
                        values[start..start + side].to_vec()
                    })
                    .flat_map(|value| value.to_le_bytes())
                    .collect()
            })
            .collect();
        let tiff = build_bigtiff_u16(width as u32, height as u32, side as u32, &tiles);
        let reader = CogReader::open(tiff.as_slice()).unwrap();
        assert_eq!(reader.meta().geo_keys.epsg(), Some(4326));
        assert_eq!(reader.levels()[0].nodata(), Some(9999.0));
        let got = reader.read_window(0, 0, 0, width, height).unwrap();
        for (index, (&read, &stored)) in got.data().iter().zip(&values).enumerate() {
            if stored == 9999 {
                assert!(read.is_nan(), "pixel {index} holds nodata and reads {read}");
            } else {
                assert_eq!(read, f64::from(stored), "pixel {index}");
            }
        }
    }

    // --- cloud optimized layout ---
    //
    // these assert the structure that separates a cog from a merely tiled
    // tiff, the parts a reader relies on to fetch one zoom level without
    // pulling the whole file

    /// one ifd: its own offset and its entries as (tag, type, count, value)
    struct Ifd {
        offset: u32,
        entries: Vec<(u16, u16, u32, u32)>,
    }

    impl Ifd {
        fn entry(&self, tag: u16) -> Option<(u16, u32, u32)> {
            self.entries
                .iter()
                .find(|e| e.0 == tag)
                .map(|&(_, ty, count, value)| (ty, count, value))
        }

        fn value(&self, tag: u16) -> Option<u32> {
            self.entry(tag).map(|(_, _, value)| value)
        }

        /// tile offsets, inline for a single tile and out of line otherwise
        fn tile_offsets(&self, data: &[u8]) -> Vec<u32> {
            let (_, count, value) = self.entry(324).expect("TileOffsets");
            if count == 1 {
                return vec![value];
            }
            (0..count as usize)
                .map(|i| u32_at(data, value as usize + i * 4))
                .collect()
        }
    }

    fn u16_at(data: &[u8], at: usize) -> u16 {
        u16::from_le_bytes(data[at..at + 2].try_into().unwrap())
    }

    fn u32_at(data: &[u8], at: usize) -> u32 {
        u32::from_le_bytes(data[at..at + 4].try_into().unwrap())
    }

    fn f64_at(data: &[u8], at: usize) -> f64 {
        f64::from_le_bytes(data[at..at + 8].try_into().unwrap())
    }

    /// walk the next-ifd chain from the header
    fn ifd_chain(data: &[u8]) -> Vec<Ifd> {
        let mut chain = Vec::new();
        let mut next = u32_at(data, 4);
        while next != 0 {
            let at = next as usize;
            let count = u16_at(data, at) as usize;
            let entries = (0..count)
                .map(|i| {
                    let e = at + 2 + i * 12;
                    (
                        u16_at(data, e),
                        u16_at(data, e + 2),
                        u32_at(data, e + 4),
                        u32_at(data, e + 8),
                    )
                })
                .collect();
            chain.push(Ifd {
                offset: next,
                entries,
            });
            next = u32_at(data, at + 2 + count * 12);
        }
        chain
    }

    /// the ascii text of a GDAL_NODATA entry, inline or out of line
    fn nodata_text_of(data: &[u8], ifd: &Ifd) -> Option<String> {
        let (ty, count, value) = ifd.entry(42113)?;
        assert_eq!(ty, 2, "GDAL_NODATA is ascii");
        let bytes = if count as usize <= INLINE_BYTES {
            value.to_le_bytes()[..count as usize].to_vec()
        } else {
            data[value as usize..value as usize + count as usize].to_vec()
        };
        assert_eq!(bytes.last(), Some(&0), "ascii values are nul terminated");
        Some(String::from_utf8(bytes[..bytes.len() - 1].to_vec()).unwrap())
    }

    #[test]
    fn only_overview_ifds_are_marked_reduced_resolution() {
        let (_, bytes) = write_test_cog(100, 80, 3, GeoKeyDirectory::geographic(4326));
        let chain = ifd_chain(&bytes);
        assert_eq!(chain.len(), 4, "full resolution plus three overviews");

        assert_eq!(
            chain[0].entry(254),
            None,
            "the full resolution ifd is not a reduced-resolution image"
        );
        for (i, ifd) in chain[1..].iter().enumerate() {
            let (ty, count, value) = ifd
                .entry(254)
                .unwrap_or_else(|| panic!("overview {i} needs NewSubfileType"));
            assert_eq!((ty, count, value), (4, 1, 1), "overview {i}");
        }
    }

    #[test]
    fn ifds_precede_all_tile_data_and_ascend() {
        let (_, bytes) = write_test_cog(100, 80, 3, GeoKeyDirectory::geographic(4326));
        let chain = ifd_chain(&bytes);

        assert_eq!(chain[0].offset, 8, "the main ifd follows the header");
        for pair in chain.windows(2) {
            assert!(
                pair[1].offset > pair[0].offset,
                "ifds ascend: {} then {}",
                pair[0].offset,
                pair[1].offset
            );
        }

        let last_ifd = chain.last().unwrap().offset;
        let first_tile = chain
            .iter()
            .flat_map(|ifd| ifd.tile_offsets(&bytes))
            .min()
            .unwrap();
        assert!(
            first_tile > last_ifd,
            "tile data at {first_tile} must follow the last ifd at {last_ifd}"
        );
    }

    #[test]
    fn tile_data_runs_smallest_overview_first() {
        let (_, bytes) = write_test_cog(100, 80, 3, GeoKeyDirectory::geographic(4326));
        let chain = ifd_chain(&bytes);
        let starts: Vec<u32> = chain
            .iter()
            .map(|ifd| *ifd.tile_offsets(&bytes).iter().min().unwrap())
            .collect();

        // level 0 is full resolution and the last level is the smallest
        // overview, so the offsets descend as resolution rises
        for level in 0..starts.len() - 1 {
            assert!(
                starts[level] > starts[level + 1],
                "level {level} data at {} should follow level {} at {}",
                starts[level],
                level + 1,
                starts[level + 1]
            );
        }
    }

    #[test]
    fn tiles_are_row_major_and_cover_each_level() {
        let (_, bytes) = write_test_cog(100, 80, 2, GeoKeyDirectory::geographic(4326));
        let chain = ifd_chain(&bytes);
        let sizes = [(100u32, 80u32), (50, 40), (25, 20)];

        for (ifd, (width, height)) in chain.iter().zip(sizes) {
            assert_eq!(ifd.value(256), Some(width));
            assert_eq!(ifd.value(257), Some(height));
            assert_eq!(ifd.value(322), Some(16), "TileWidth");
            assert_eq!(ifd.value(323), Some(16), "TileLength");

            let expected = width.div_ceil(16) * height.div_ceil(16);
            let offsets = ifd.tile_offsets(&bytes);
            assert_eq!(
                offsets.len() as u32,
                expected,
                "tile count for {width}x{height}"
            );
            for pair in offsets.windows(2) {
                assert!(pair[1] > pair[0], "tiles ascend in row-major order");
            }
        }
    }

    #[test]
    fn geo_tags_land_on_every_level() {
        let (_, bytes) = write_test_cog(100, 80, 2, GeoKeyDirectory::projected(32632));
        let chain = ifd_chain(&bytes);

        for (level, ifd) in chain.iter().enumerate() {
            let scale = ifd.value(33550).expect("ModelPixelScale") as usize;
            let tiepoint = ifd.value(33922).expect("ModelTiepoint") as usize;
            let keys = ifd.value(34735).expect("GeoKeyDirectory") as usize;

            // each overview halves resolution, so its pixels are wider
            let factor = 2f64.powi(level as i32);
            assert_eq!(f64_at(&bytes, scale), 0.5 * factor, "level {level} x scale");
            assert_eq!(
                f64_at(&bytes, scale + 8),
                0.5 * factor,
                "level {level} y scale"
            );

            // the tiepoint ties raster (0,0) to the map origin
            assert_eq!(f64_at(&bytes, tiepoint + 24), 10.0);
            assert_eq!(f64_at(&bytes, tiepoint + 32), 50.0);

            assert_eq!(u16_at(&bytes, keys + 6), 3, "three geo keys");
            // projected model type, pixel-is-area, then the crs
            assert_eq!(u16_at(&bytes, keys + 8), 1024);
            assert_eq!(u16_at(&bytes, keys + 14), 1);
            assert_eq!(u16_at(&bytes, keys + 16), 1025);
            assert_eq!(u16_at(&bytes, keys + 22), 1);
            assert_eq!(u16_at(&bytes, keys + 24), 3072);
            assert_eq!(u16_at(&bytes, keys + 30), 32632);
        }
    }

    #[test]
    fn geographic_crs_uses_the_geographic_geo_keys() {
        let (_, bytes) = write_test_cog(20, 20, 0, GeoKeyDirectory::geographic(4326));
        let keys = ifd_chain(&bytes)[0].value(34735).unwrap() as usize;
        assert_eq!(u16_at(&bytes, keys + 14), 2, "geographic model type");
        assert_eq!(u16_at(&bytes, keys + 24), 2048, "GeographicTypeGeoKey");
        assert_eq!(u16_at(&bytes, keys + 30), 4326);
    }

    fn write_cog_with(raster: &Raster, nodata: Option<f64>) -> Vec<u8> {
        let params = CogParams {
            tile_width: 16,
            tile_height: 16,
            overview_levels: 1,
            geo_keys: GeoKeyDirectory::geographic(4326),
            nodata,
            ..CogParams::default()
        };
        let mut buf = io::Cursor::new(Vec::new());
        write_cog(raster, &params, &mut buf).unwrap();
        buf.into_inner()
    }

    #[test]
    fn nodata_is_declared_on_every_level() {
        let raster = test_raster(40, 40);
        let bytes = write_cog_with(&raster, Some(-9999.0));
        for (level, ifd) in ifd_chain(&bytes).iter().enumerate() {
            assert_eq!(
                nodata_text_of(&bytes, ifd).as_deref(),
                Some("-9999"),
                "level {level}"
            );
        }
    }

    #[test]
    fn nan_nodata_is_spelled_the_way_gdal_spells_it() {
        let raster = test_raster(20, 20);
        let bytes = write_cog_with(&raster, Some(f64::NAN));
        let chain = ifd_chain(&bytes);
        assert_eq!(nodata_text_of(&bytes, &chain[0]).as_deref(), Some("nan"));
    }

    #[test]
    fn no_nodata_tag_when_none_is_asked_for() {
        let raster = test_raster(20, 20);
        let bytes = write_cog_with(&raster, None);
        assert_eq!(ifd_chain(&bytes)[0].entry(42113), None);
    }

    #[test]
    fn nan_samples_become_the_declared_nodata_and_read_back_as_nan() {
        let mut raster = test_raster(40, 40);
        raster.set(3, 5, f64::NAN);
        raster.set(20, 21, f64::NAN);
        let bytes = write_cog_with(&raster, Some(-9999.0));

        // the file stores the declared value, not NaN
        let ifd = &ifd_chain(&bytes)[0];
        let tile = ifd.tile_offsets(&bytes)[0] as usize;
        assert_eq!(f64_at(&bytes, tile + (3 * 16 + 5) * 8), -9999.0);

        // and terrano's reader maps it back to NaN
        let reader = CogReader::open(bytes.as_slice()).unwrap();
        let window = reader.read_window(0, 0, 0, 40, 40).unwrap();
        assert!(window.get(3, 5).unwrap().is_nan());
        assert!(window.get(20, 21).unwrap().is_nan());
        assert_eq!(window.get(0, 1).unwrap(), 1.0);
    }

    #[test]
    fn multi_band_declares_its_extra_samples() {
        let bands = BandedRaster::new(vec![
            test_raster(40, 40),
            test_raster(40, 40),
            test_raster(40, 40),
        ])
        .unwrap();
        let bytes = write_test_cog_bands(&bands, false);
        let ifd = &ifd_chain(&bytes)[0];

        assert_eq!(ifd.value(277), Some(3), "SamplesPerPixel");
        // libtiff wants colour channels plus extra samples to reach
        // SamplesPerPixel, and min-is-black contributes one
        let (ty, count, value) = ifd.entry(338).expect("ExtraSamples");
        assert_eq!((ty, count), (3, 2));
        assert_eq!(value, 0, "both extra bands are unspecified data");
    }

    fn write_cog_as(raster: &Raster, format: SampleFormat, nodata: Option<f64>) -> Vec<u8> {
        let params = CogParams {
            tile_width: 16,
            tile_height: 16,
            overview_levels: 2,
            geo_keys: GeoKeyDirectory::geographic(4326),
            nodata,
            format,
            ..CogParams::default()
        };
        let mut buf = io::Cursor::new(Vec::new());
        write_cog(raster, &params, &mut buf).unwrap();
        buf.into_inner()
    }

    /// integer values a whole tile wide, so nothing is lost to rounding
    fn integer_raster(width: usize, height: usize, low: f64, high: f64) -> Raster {
        let span = high - low + 1.0;
        let data = (0..width * height)
            .map(|i| low + (i as f64 * 7.0) % span)
            .collect();
        Raster::from_vec(width, height, data, 1.0, -9999.0).unwrap()
    }

    /// the top of an integer format's range, NaN for a float one: outside
    /// the values [`integer_raster`] produces, so nothing collides with it
    fn spare_nodata(format: SampleFormat) -> f64 {
        format.integer_range().map_or(f64::NAN, |(_, high)| high)
    }

    #[test]
    fn every_format_declares_its_bits_and_sample_format() {
        let raster = integer_raster(40, 40, 0.0, 100.0);
        for format in SampleFormat::ALL {
            let bytes = write_cog_as(&raster, format, Some(spare_nodata(format)));
            for (level, ifd) in ifd_chain(&bytes).iter().enumerate() {
                assert_eq!(
                    ifd.value(258),
                    Some(u32::from(format.bits())),
                    "{} bits at level {level}",
                    format.name()
                );
                assert_eq!(
                    ifd.value(339),
                    Some(u32::from(format.tag_value())),
                    "{} sample format at level {level}",
                    format.name()
                );
            }
        }
    }

    #[test]
    fn narrow_formats_shrink_the_file_and_roundtrip_exactly() {
        let raster = integer_raster(64, 64, 0.0, 100.0);
        let wide = write_cog_as(&raster, SampleFormat::F64, Some(f64::NAN));

        for format in SampleFormat::ALL {
            if format == SampleFormat::F64 {
                continue;
            }
            let bytes = write_cog_as(&raster, format, Some(spare_nodata(format)));
            assert!(
                bytes.len() < wide.len(),
                "{} should be smaller than f64: {} vs {}",
                format.name(),
                bytes.len(),
                wide.len()
            );

            let reader = CogReader::open(bytes.as_slice()).unwrap();
            let window = reader.read_window(0, 0, 0, 64, 64).unwrap();
            for (i, (got, want)) in window.data().iter().zip(raster.data()).enumerate() {
                assert_eq!(got, want, "{} at {i}", format.name());
            }
        }
    }

    #[test]
    fn signed_formats_carry_negatives_through_base_and_overview() {
        let raster = integer_raster(32, 32, -2000.0, 2000.0);
        let bytes = write_cog_as(&raster, SampleFormat::I16, Some(-32768.0));

        let reader = CogReader::open(bytes.as_slice()).unwrap();
        let base = reader.read_window(0, 0, 0, 32, 32).unwrap();
        assert_eq!(base.data(), raster.data());
        assert!(
            base.data().iter().any(|v| *v < 0.0),
            "test data has no negatives"
        );

        // the overview averages in f64 and only rounds on the way out
        let expected = generate_overviews(&raster, 1);
        let overview = reader.read_window(1, 0, 0, 16, 16).unwrap();
        for (got, want) in overview.data().iter().zip(&expected[0].data) {
            assert_eq!(*got, want.round(), "overview sample");
        }
    }

    #[test]
    fn integer_overviews_round_rather_than_wrap() {
        // averages land just under the top of the range, where a truncating
        // cast would wrap to 0
        let raster =
            Raster::from_vec(2, 2, vec![255.0, 255.0, 254.0, 255.0], 1.0, -9999.0).unwrap();
        let bytes = write_cog_as(&raster, SampleFormat::U8, None);
        let reader = CogReader::open(bytes.as_slice()).unwrap();
        let overview = reader.read_window(1, 0, 0, 1, 1).unwrap();
        assert_eq!(overview.data()[0], 255.0, "254.75 should round to 255");

        let raster =
            Raster::from_vec(2, 2, vec![-128.0, -128.0, -127.0, -128.0], 1.0, -9999.0).unwrap();
        let bytes = write_cog_as(&raster, SampleFormat::I8, None);
        let reader = CogReader::open(bytes.as_slice()).unwrap();
        let overview = reader.read_window(1, 0, 0, 1, 1).unwrap();
        assert_eq!(overview.data()[0], -128.0, "-127.75 should round to -128");
    }

    #[test]
    fn integer_samples_out_of_range_clamp_instead_of_wrapping() {
        let raster = Raster::from_vec(2, 2, vec![-5.0, 300.0, 12.6, 255.0], 1.0, -9999.0).unwrap();
        let bytes = write_cog_as(&raster, SampleFormat::U8, None);
        let reader = CogReader::open(bytes.as_slice()).unwrap();
        let window = reader.read_window(0, 0, 0, 2, 2).unwrap();
        assert_eq!(window.data(), &[0.0, 255.0, 13.0, 255.0]);
    }

    #[test]
    fn integer_nodata_is_stored_as_itself_and_read_back_as_nan() {
        let mut raster = integer_raster(40, 40, 0.0, 100.0);
        raster.set(3, 5, f64::NAN);
        let bytes = write_cog_as(&raster, SampleFormat::U16, Some(65535.0));

        let ifd = &ifd_chain(&bytes)[0];
        assert_eq!(nodata_text_of(&bytes, ifd).as_deref(), Some("65535"));
        let tile = ifd.tile_offsets(&bytes)[0] as usize;
        assert_eq!(u16_at(&bytes, tile + (3 * 16 + 5) * 2), 65535);

        let reader = CogReader::open(bytes.as_slice()).unwrap();
        let window = reader.read_window(0, 0, 0, 40, 40).unwrap();
        assert!(window.get(3, 5).unwrap().is_nan());
        assert_eq!(window.get(0, 1).unwrap(), raster.get(0, 1).unwrap());
    }

    #[test]
    fn an_integer_format_rejects_a_nodata_it_cannot_store() {
        let raster = integer_raster(20, 20, 0.0, 100.0);
        for bad in [f64::NAN, -1.0, 300.0, 12.5] {
            let params = CogParams {
                format: SampleFormat::U8,
                nodata: Some(bad),
                ..CogParams::default()
            };
            let mut buf = io::Cursor::new(Vec::new());
            let err = write_cog(&raster, &params, &mut buf)
                .unwrap_err()
                .to_string();
            assert!(err.contains("u8"), "nodata {bad}: {err}");
        }

        // f32 rounds 0.1, so declaring it would leave the file disagreeing
        // with its own tag
        let params = CogParams {
            format: SampleFormat::F32,
            nodata: Some(0.1),
            ..CogParams::default()
        };
        let mut buf = io::Cursor::new(Vec::new());
        assert!(write_cog(&raster, &params, &mut buf).is_err());
    }

    #[test]
    fn an_integer_format_refuses_nan_samples_with_no_nodata_declared() {
        let mut raster = integer_raster(20, 20, 0.0, 100.0);
        raster.set(1, 1, f64::NAN);
        let params = CogParams {
            format: SampleFormat::U8,
            nodata: None,
            ..CogParams::default()
        };
        let mut buf = io::Cursor::new(Vec::new());
        let err = write_cog(&raster, &params, &mut buf)
            .unwrap_err()
            .to_string();
        assert!(err.contains("nodata"), "{err}");
    }

    #[test]
    fn multi_band_integer_cogs_write_per_sample_arrays() {
        let bands = BandedRaster::new(vec![
            integer_raster(40, 40, 0.0, 255.0),
            integer_raster(40, 40, 0.0, 200.0),
            integer_raster(40, 40, 0.0, 100.0),
        ])
        .unwrap();
        let params = CogParams {
            tile_width: 16,
            tile_height: 16,
            overview_levels: 1,
            format: SampleFormat::U8,
            nodata: None,
            ..CogParams::default()
        };
        let mut buf = io::Cursor::new(Vec::new());
        write_cog_bands(&bands, &params, &mut buf).unwrap();
        let bytes = buf.into_inner();

        // three samples no longer fit in the entry value field
        let ifd = &ifd_chain(&bytes)[0];
        let (_, count, at) = ifd.entry(258).unwrap();
        assert_eq!(count, 3);
        for i in 0..3 {
            assert_eq!(u16_at(&bytes, at as usize + i * 2), 8, "band {i} bits");
        }
        let (_, count, at) = ifd.entry(339).unwrap();
        assert_eq!(count, 3);
        for i in 0..3 {
            assert_eq!(u16_at(&bytes, at as usize + i * 2), 1, "band {i} format");
        }

        let reader = CogReader::open(bytes.as_slice()).unwrap();
        let read = reader.read_window_bands(0, 0, 0, 40, 40).unwrap();
        for b in 0..3 {
            assert_close(
                read.band(b).unwrap().data(),
                bands.band(b).unwrap().data(),
                &format!("band {b}"),
            );
        }
    }

    const GDAL_SHAPED_TILE_SIDE: u32 = 64;
    const GDAL_SHAPED_ORIGIN: (f64, f64) = (7.0, 47.0);
    const GDAL_SHAPED_SCALE: (f64, f64) = (0.5, 0.25);
    const PIXEL_IS_AREA: u16 = 1;
    const PIXEL_IS_POINT: u16 = 2;

    struct GdalShapedIfd {
        width: u32,
        height: u32,
        new_subfile_type: u32,
        bits: u32,
        sample: u8,
    }

    fn gdal_image(width: u32, height: u32, new_subfile_type: u32, sample: u8) -> GdalShapedIfd {
        GdalShapedIfd {
            width,
            height,
            new_subfile_type,
            bits: 8,
            sample,
        }
    }

    fn gdal_mask(width: u32, height: u32, new_subfile_type: u32, bits: u32) -> GdalShapedIfd {
        GdalShapedIfd {
            width,
            height,
            new_subfile_type,
            bits,
            sample: 255,
        }
    }

    fn build_gdal_shaped_tiff(ifds: &[GdalShapedIfd], raster_type: u16) -> Vec<u8> {
        let side = GDAL_SHAPED_TILE_SIDE;
        let entries_of = |index: usize, ifd: &GdalShapedIfd| -> u32 {
            let geo_entries = if index == 0 { 3 } else { 0 };
            11 + u32::from(ifd.new_subfile_type != 0) + geo_entries
        };
        let ifd_bytes: Vec<u32> = ifds
            .iter()
            .enumerate()
            .map(|(index, ifd)| {
                let geo_bytes = if index == 0 { GEO_BYTES as u32 } else { 0 };
                2 + entries_of(index, ifd) * 12 + 4 + geo_bytes
            })
            .collect();
        let tile_bytes = |ifd: &GdalShapedIfd| side * side * ifd.bits / 8;

        let mut buf = Vec::new();
        buf.extend_from_slice(b"II");
        push_u16(&mut buf, 42);
        push_u32(&mut buf, 8);
        let mut tile_at = 8 + ifd_bytes.iter().sum::<u32>();
        for (index, ifd) in ifds.iter().enumerate() {
            let start = buf.len() as u32;
            let entries = entries_of(index, ifd);
            let is_mask = ifd.new_subfile_type & 4 != 0;
            push_u16(&mut buf, entries as u16);
            if ifd.new_subfile_type != 0 {
                push_entry(&mut buf, 254, 4, 1, ifd.new_subfile_type);
            }
            push_entry(&mut buf, 256, 3, 1, ifd.width);
            push_entry(&mut buf, 257, 3, 1, ifd.height);
            push_entry(&mut buf, 258, 3, 1, ifd.bits);
            push_entry(&mut buf, 259, 3, 1, 1);
            push_entry(&mut buf, 262, 3, 1, if is_mask { 4 } else { 1 });
            push_entry(&mut buf, 277, 3, 1, 1);
            push_entry(&mut buf, 322, 3, 1, side);
            push_entry(&mut buf, 323, 3, 1, side);
            push_entry(&mut buf, 324, 4, 1, tile_at);
            push_entry(&mut buf, 325, 4, 1, tile_bytes(ifd));
            push_entry(&mut buf, 339, 3, 1, 1);
            tile_at += tile_bytes(ifd);
            let aux = start + 2 + entries * 12 + 4;
            // gdal GTIFFWriteDirectory writes no geo tags on overview and mask ifds
            if index == 0 {
                push_entry(&mut buf, 33550, 12, 3, aux);
                push_entry(&mut buf, 33922, 12, 6, aux + 24);
                push_entry(&mut buf, 34735, 3, GEO_KEY_SHORTS as u32, aux + 72);
            }
            let is_last = index + 1 == ifds.len();
            push_u32(&mut buf, if is_last { 0 } else { start + ifd_bytes[index] });
            if index == 0 {
                for v in [GDAL_SHAPED_SCALE.0, GDAL_SHAPED_SCALE.1, 0.0] {
                    buf.extend_from_slice(&v.to_le_bytes());
                }
                let (x, y) = GDAL_SHAPED_ORIGIN;
                for v in [0.0, 0.0, 0.0, x, y, 0.0] {
                    buf.extend_from_slice(&v.to_le_bytes());
                }
                for v in [
                    1,
                    1,
                    0,
                    3,
                    1024,
                    0,
                    1,
                    2,
                    1025,
                    0,
                    1,
                    raster_type,
                    2048,
                    0,
                    1,
                    4326,
                ] {
                    push_u16(&mut buf, v);
                }
            }
        }
        for ifd in ifds {
            buf.resize(buf.len() + tile_bytes(ifd) as usize, ifd.sample);
        }
        buf
    }

    #[test]
    fn overviews_without_a_scale_tag_are_sized_from_the_full_image_and_selected() {
        let tiff = build_gdal_shaped_tiff(
            &[
                gdal_image(64, 64, 0, 10),
                gdal_image(32, 32, 1, 20),
                gdal_image(16, 16, 1, 30),
            ],
            PIXEL_IS_AREA,
        );
        let reader = CogReader::open(tiff.as_slice()).unwrap();
        let widths: Vec<f64> = reader.levels().iter().map(|l| l.pixel_width).collect();
        let heights: Vec<f64> = reader.levels().iter().map(|l| l.pixel_height).collect();
        assert_eq!(widths, vec![0.5, 1.0, 2.0]);
        assert_eq!(heights, vec![0.25, 0.5, 1.0]);

        assert_eq!(reader.select_level(0.5), 0);
        assert_eq!(reader.select_level(1.4), 1);
        assert_eq!(reader.select_level(100.0), 2);
        let window = reader
            .read_window(reader.select_level(1.4), 0, 0, 4, 4)
            .unwrap();
        assert_eq!(window.data(), &[20.0; 16]);
    }

    #[test]
    fn untagged_overview_pixel_size_is_the_ratio_of_the_dimensions_on_each_axis() {
        let tiff = build_gdal_shaped_tiff(
            &[gdal_image(33, 21, 0, 10), gdal_image(17, 11, 1, 20)],
            PIXEL_IS_AREA,
        );
        let reader = CogReader::open(tiff.as_slice()).unwrap();
        let overview = &reader.levels()[1];
        assert_close(
            &[overview.pixel_width, overview.pixel_height],
            &[0.5 * 33.0 / 17.0, 0.25 * 21.0 / 11.0],
            "overview pixel size",
        );
    }

    #[test]
    fn uncompressed_masks_of_either_bit_depth_apply_to_their_own_level() {
        for mask_bits in [1, 8] {
            let tiff = build_gdal_shaped_tiff(
                &[
                    gdal_image(64, 64, 0, 10),
                    GdalShapedIfd {
                        sample: 0,
                        ..gdal_mask(64, 64, 4, mask_bits)
                    },
                    gdal_image(32, 32, 1, 20),
                    gdal_mask(32, 32, 5, mask_bits),
                ],
                PIXEL_IS_AREA,
            );
            let reader = CogReader::open(tiff.as_slice()).unwrap();
            assert_eq!(reader.levels().len(), 2, "{mask_bits} bit");
            let full = reader.read_window(0, 0, 0, 4, 4).unwrap();
            assert!(
                full.data().iter().all(|value| value.is_nan()),
                "{mask_bits} bit"
            );
            let overview = reader.read_window(1, 0, 0, 4, 4).unwrap();
            assert_eq!(overview.data(), &[20.0; 16], "{mask_bits} bit");
        }
    }

    #[test]
    fn open_refuses_masks_it_cannot_apply_to_every_level() {
        let full_image = || gdal_image(64, 64, 0, 10);
        let overview_image = || gdal_image(32, 32, 1, 20);
        let refused = [
            (
                "overview mask only",
                vec![full_image(), overview_image(), gdal_mask(32, 32, 5, 1)],
            ),
            (
                "full resolution mask only",
                vec![full_image(), gdal_mask(64, 64, 4, 1), overview_image()],
            ),
            (
                "mask matching no level",
                vec![full_image(), gdal_mask(40, 40, 4, 1)],
            ),
            (
                "mask of four bits",
                vec![full_image(), gdal_mask(64, 64, 4, 4)],
            ),
        ];
        for (case, ifds) in refused {
            let err = open_err(&build_gdal_shaped_tiff(&ifds, PIXEL_IS_AREA));
            assert!(err.contains("mask"), "{case}: {err}");
        }
    }

    const MASKED_COG_GHOST_AREA: &[u8] = b"GDAL_STRUCTURAL_METADATA_SIZE=000174 bytes\n\
        LAYOUT=IFDS_BEFORE_DATA\nBLOCK_ORDER=ROW_MAJOR\nBLOCK_LEADER=SIZE_AS_UINT4\n\
        BLOCK_TRAILER=LAST_4_BYTES_REPEATED\nKNOWN_INCOMPATIBLE_EDITION=NO\n\
        MASK_INTERLEAVED_WITH_IMAGERY=YES\n";

    struct MaskedCogLevel {
        width: u32,
        height: u32,
        side: u32,
        samples: u32,
        format: SampleFormat,
        nodata: Option<&'static str>,
        mask_bits: u32,
        image_tiles: Vec<Vec<u8>>,
        mask_tiles: Vec<Vec<u8>>,
    }

    struct MaskedCogIfd<'a> {
        width: u32,
        height: u32,
        side: u32,
        new_subfile_type: u32,
        samples: u32,
        bits: u32,
        sample_format: u32,
        nodata: Option<&'a str>,
        tiles: &'a [Vec<u8>],
    }

    impl MaskedCogLevel {
        fn image_ifd(&self, overview: bool) -> MaskedCogIfd<'_> {
            MaskedCogIfd {
                width: self.width,
                height: self.height,
                side: self.side,
                new_subfile_type: u32::from(overview),
                samples: self.samples,
                bits: u32::from(self.format.bits()),
                sample_format: u32::from(self.format.tag_value()),
                nodata: self.nodata,
                tiles: &self.image_tiles,
            }
        }

        fn mask_ifd(&self, overview: bool) -> MaskedCogIfd<'_> {
            MaskedCogIfd {
                width: self.width,
                height: self.height,
                side: self.side,
                new_subfile_type: 4 | u32::from(overview),
                samples: 1,
                bits: self.mask_bits,
                sample_format: 1,
                nodata: None,
                tiles: &self.mask_tiles,
            }
        }
    }

    impl MaskedCogIfd<'_> {
        fn entries(&self, first: bool) -> u32 {
            13 + u32::from(self.new_subfile_type != 0)
                + if first { 3 } else { 0 }
                + u32::from(self.nodata.is_some())
        }

        fn byte_count_bytes(&self) -> u32 {
            let tile_bytes = (self.side * self.bits * self.samples).div_ceil(8) * self.side;
            // libtiff _WriteAsType allows SHORT counts for deflate tiles under this size
            if self.tiles.len() > 1 && tile_bytes < 0xFFFF / 10 {
                2
            } else {
                4
            }
        }

        fn offset_array_bytes(&self) -> u32 {
            if self.tiles.len() > 1 {
                self.tiles.len() as u32 * 4
            } else {
                0
            }
        }

        fn count_array_bytes(&self) -> u32 {
            let bytes = self.tiles.len() as u32 * self.byte_count_bytes();
            if bytes > 4 { bytes } else { 0 }
        }
    }

    fn build_masked_cog(levels: &[MaskedCogLevel]) -> Vec<u8> {
        let (full, overviews) = levels.split_first().unwrap();
        let mut ifds = vec![full.image_ifd(false), full.mask_ifd(false)];
        ifds.extend(overviews.iter().map(|level| level.image_ifd(true)));
        ifds.extend(overviews.iter().map(|level| level.mask_ifd(true)));
        let image_at = |level: usize| if level == 0 { 0 } else { level + 1 };
        let mask_at = |level: usize| if level == 0 { 1 } else { level + levels.len() };

        let stored: Vec<Vec<Vec<u8>>> = ifds
            .iter()
            .map(|ifd| {
                ifd.tiles
                    .iter()
                    .map(|tile| {
                        if tile.is_empty() {
                            Vec::new()
                        } else {
                            zlib(tile)
                        }
                    })
                    .collect()
            })
            .collect();

        let first_directory = 8 + MASKED_COG_GHOST_AREA.len() as u32;
        let mut at = first_directory;
        let mut directory_starts = Vec::new();
        for (index, ifd) in ifds.iter().enumerate() {
            directory_starts.push(at);
            let geo_bytes = if index == 0 { GEO_BYTES as u32 } else { 0 };
            at += 2 + ifd.entries(index == 0) * 12 + 4 + geo_bytes;
        }
        let mut array_starts = Vec::new();
        for ifd in &ifds {
            array_starts.push(at);
            at += ifd.offset_array_bytes() + ifd.count_array_bytes();
        }

        let mut tile_offsets: Vec<Vec<u32>> = vec![Vec::new(); ifds.len()];
        let mut tile_data = Vec::new();
        for level in (0..levels.len()).rev() {
            let (image_tiles, mask_tiles) = (&stored[image_at(level)], &stored[mask_at(level)]);
            assert_eq!(image_tiles.len(), mask_tiles.len());
            for (image_tile, mask_tile) in image_tiles.iter().zip(mask_tiles) {
                for (ifd_index, payload) in
                    [(image_at(level), image_tile), (mask_at(level), mask_tile)]
                {
                    if payload.is_empty() {
                        tile_offsets[ifd_index].push(0);
                        continue;
                    }
                    push_u32(&mut tile_data, payload.len() as u32);
                    tile_offsets[ifd_index].push(at + tile_data.len() as u32);
                    tile_data.extend_from_slice(payload);
                    tile_data.extend_from_slice(&payload[payload.len() - 4..]);
                }
            }
        }

        let mut buf = Vec::new();
        buf.extend_from_slice(b"II");
        push_u16(&mut buf, 42);
        push_u32(&mut buf, first_directory);
        buf.extend_from_slice(MASKED_COG_GHOST_AREA);
        for (index, ifd) in ifds.iter().enumerate() {
            let first = index == 0;
            let entries = ifd.entries(first);
            let tile_count = ifd.tiles.len() as u32;
            let per_sample = |value: u32| {
                if ifd.samples == 2 {
                    value | (value << 16)
                } else {
                    value
                }
            };
            let offsets_value = if tile_count == 1 {
                tile_offsets[index][0]
            } else {
                array_starts[index]
            };
            let counts_value = if ifd.count_array_bytes() > 0 {
                array_starts[index] + ifd.offset_array_bytes()
            } else {
                stored[index]
                    .iter()
                    .rev()
                    .fold(0u32, |value, tile| (value << 16) | tile.len() as u32)
            };
            let count_type = if ifd.byte_count_bytes() == 2 { 3 } else { 4 };
            let is_mask = ifd.new_subfile_type & 4 != 0;

            push_u16(&mut buf, entries as u16);
            if ifd.new_subfile_type != 0 {
                push_entry(&mut buf, 254, 4, 1, ifd.new_subfile_type);
            }
            push_entry(&mut buf, 256, 3, 1, ifd.width);
            push_entry(&mut buf, 257, 3, 1, ifd.height);
            push_entry(&mut buf, 258, 3, ifd.samples, per_sample(ifd.bits));
            push_entry(&mut buf, 259, 3, 1, 8);
            push_entry(&mut buf, 262, 3, 1, if is_mask { 4 } else { 1 });
            push_entry(&mut buf, 277, 3, 1, ifd.samples);
            push_entry(&mut buf, 284, 3, 1, 1);
            push_entry(&mut buf, 317, 3, 1, 1);
            push_entry(&mut buf, 322, 3, 1, ifd.side);
            push_entry(&mut buf, 323, 3, 1, ifd.side);
            push_entry(&mut buf, 324, 4, tile_count, offsets_value);
            push_entry(&mut buf, 325, count_type, tile_count, counts_value);
            push_entry(&mut buf, 339, 3, ifd.samples, per_sample(ifd.sample_format));
            let aux = directory_starts[index] + 2 + entries * 12 + 4;
            if first {
                push_entry(&mut buf, 33550, 12, 3, aux);
                push_entry(&mut buf, 33922, 12, 6, aux + 24);
                push_entry(&mut buf, 34735, 3, GEO_KEY_SHORTS as u32, aux + 72);
            }
            if let Some(text) = ifd.nodata {
                assert!(
                    text.len() < INLINE_BYTES,
                    "only inline nodata text is built"
                );
                let mut inline = [0u8; INLINE_BYTES];
                inline[..text.len()].copy_from_slice(text.as_bytes());
                push_entry(
                    &mut buf,
                    42113,
                    2,
                    text.len() as u32 + 1,
                    u32::from_le_bytes(inline),
                );
            }
            push_u32(
                &mut buf,
                directory_starts.get(index + 1).copied().unwrap_or(0),
            );
            if first {
                for v in [GDAL_SHAPED_SCALE.0, GDAL_SHAPED_SCALE.1, 0.0] {
                    buf.extend_from_slice(&v.to_le_bytes());
                }
                let (x, y) = GDAL_SHAPED_ORIGIN;
                for v in [0.0, 0.0, 0.0, x, y, 0.0] {
                    buf.extend_from_slice(&v.to_le_bytes());
                }
                for v in [
                    1,
                    1,
                    0,
                    3,
                    1024,
                    0,
                    1,
                    2,
                    1025,
                    0,
                    1,
                    PIXEL_IS_AREA,
                    2048,
                    0,
                    1,
                    4326,
                ] {
                    push_u16(&mut buf, v);
                }
            }
        }
        for (index, ifd) in ifds.iter().enumerate() {
            if ifd.offset_array_bytes() > 0 {
                for &offset in &tile_offsets[index] {
                    push_u32(&mut buf, offset);
                }
            }
            if ifd.count_array_bytes() > 0 {
                for tile in &stored[index] {
                    if ifd.byte_count_bytes() == 2 {
                        push_u16(&mut buf, tile.len() as u16);
                    } else {
                        push_u32(&mut buf, tile.len() as u32);
                    }
                }
            }
        }
        buf.extend_from_slice(&tile_data);
        buf
    }

    fn masked_cog_value(col: u32, row: u32, sample: u32) -> u8 {
        ((col + 3 * row + 50 * sample) % 100 + 1) as u8
    }

    fn masked_cog_level(
        (width, height): (u32, u32),
        samples: u32,
        mask_bits: u32,
        format: SampleFormat,
        opaque: impl Fn(u32, u32) -> bool,
    ) -> MaskedCogLevel {
        let side = 32;
        let row_bytes = (side * mask_bits).div_ceil(8) as usize;
        let mut image_tiles = Vec::new();
        let mut mask_tiles = Vec::new();
        for tile_row in 0..height.div_ceil(side) {
            for tile_col in 0..width.div_ceil(side) {
                let mut image_tile = Vec::new();
                let mut mask_tile = vec![0u8; row_bytes * side as usize];
                for y in 0..side {
                    for x in 0..side {
                        let (col, row) = (tile_col * side + x, tile_row * side + y);
                        for sample in 0..samples {
                            let value = f64::from(masked_cog_value(col, row, sample));
                            format.encode(value, &mut image_tile);
                        }
                        if !opaque(col, row) {
                            continue;
                        }
                        let row_start = y as usize * row_bytes;
                        if mask_bits == 1 {
                            mask_tile[row_start + x as usize / 8] |= 0x80u8 >> (x % 8);
                        } else {
                            mask_tile[row_start + x as usize] = 255;
                        }
                    }
                }
                image_tiles.push(image_tile);
                mask_tiles.push(mask_tile);
            }
        }
        MaskedCogLevel {
            width,
            height,
            side,
            samples,
            format,
            nodata: None,
            mask_bits,
            image_tiles,
            mask_tiles,
        }
    }

    fn assert_masked_window<R: RangeRead>(
        reader: &CogReader<R>,
        level: usize,
        (col0, row0, cols, rows): (usize, usize, usize, usize),
        opaque: impl Fn(u32, u32) -> bool,
    ) {
        let window = reader
            .read_window_bands(level, col0, row0, cols, rows)
            .unwrap();
        for band in 0..window.band_count() {
            let data = window.band(band).unwrap().data();
            for row in 0..rows {
                for col in 0..cols {
                    let (x, y) = ((col0 + col) as u32, (row0 + row) as u32);
                    let got = data[row * cols + col];
                    if opaque(x, y) {
                        let want = f64::from(masked_cog_value(x, y, band as u32));
                        assert_eq!(got, want, "level {level} band {band} at {x},{y}");
                    } else {
                        assert!(got.is_nan(), "level {level} band {band} at {x},{y}: {got}");
                    }
                }
            }
        }
    }

    #[test]
    fn gdal_cog_layout_masks_every_band_of_every_level() {
        let full_opaque = |col: u32, row: u32| !(col + row).is_multiple_of(3);
        let first_overview_opaque = |col: u32, _row: u32| col.is_multiple_of(2);
        let second_overview_opaque = |_col: u32, row: u32| !row.is_multiple_of(5);
        for mask_bits in [1, 8] {
            let tiff = build_masked_cog(&[
                masked_cog_level((96, 64), 2, mask_bits, SampleFormat::U8, full_opaque),
                masked_cog_level(
                    (48, 32),
                    2,
                    mask_bits,
                    SampleFormat::U8,
                    first_overview_opaque,
                ),
                masked_cog_level(
                    (24, 16),
                    2,
                    mask_bits,
                    SampleFormat::U8,
                    second_overview_opaque,
                ),
            ]);
            let chain = ifd_chain(&tiff);
            let subfile_types: Vec<Option<u32>> = chain.iter().map(|ifd| ifd.value(254)).collect();
            assert_eq!(
                subfile_types,
                vec![None, Some(4), Some(1), Some(1), Some(5), Some(5)]
            );

            let reader = CogReader::open(tiff.as_slice()).unwrap();
            let widths: Vec<f64> = reader.levels().iter().map(|l| l.pixel_width).collect();
            assert_eq!(widths, vec![0.5, 1.0, 2.0]);
            assert_masked_window(&reader, 0, (0, 0, 96, 64), full_opaque);
            assert_masked_window(&reader, 0, (28, 28, 8, 8), full_opaque);
            assert_masked_window(&reader, 1, (0, 0, 48, 32), first_overview_opaque);
            assert_masked_window(&reader, 2, (0, 0, 24, 16), second_overview_opaque);
        }
    }

    #[test]
    fn small_tile_byte_counts_stored_as_short_address_the_right_tiles() {
        let tiff = build_masked_cog(&[
            masked_cog_level((96, 64), 1, 1, SampleFormat::U8, |col, _row| col < 40),
            masked_cog_level((48, 32), 1, 1, SampleFormat::U8, |_col, row| row < 10),
        ]);
        let chain = ifd_chain(&tiff);
        let count_types: Vec<u16> = chain.iter().map(|ifd| ifd.entry(325).unwrap().0).collect();
        assert_eq!(count_types, vec![3, 3, 3, 3]);

        let reader = CogReader::open(tiff.as_slice()).unwrap();
        assert_masked_window(&reader, 0, (0, 0, 96, 64), |col, _row| col < 40);
        assert_masked_window(&reader, 1, (0, 0, 48, 32), |_col, row| row < 10);
    }

    #[test]
    fn a_masked_window_fetches_only_the_image_and_mask_tiles_it_touches() {
        let tiff = build_masked_cog(&[masked_cog_level(
            (96, 64),
            1,
            1,
            SampleFormat::U8,
            |col, _row| col < 40,
        )]);
        let reader = CogReader::open(RecordingReader {
            data: tiff.as_slice(),
            fetched: Cell::new(0),
        })
        .unwrap();
        let level = &reader.levels()[0];
        let mask = level.mask.as_ref().unwrap();
        let tile_bytes = (level.tile_byte_counts[4] + mask.tile_byte_counts[4]) as usize;

        let before = reader.source.fetched.get();
        assert_masked_window(&reader, 0, (33, 33, 4, 4), |col, _row| col < 40);
        assert_eq!(reader.source.fetched.get() - before, tile_bytes);
    }

    struct NoEmptyRanges<'a>(&'a [u8]);

    impl RangeRead for NoEmptyRanges<'_> {
        fn read_range(&self, offset: u64, len: u64) -> Result<Vec<u8>, Error> {
            assert_ne!(len, 0, "empty range at {offset}");
            self.0.read_range(offset, len)
        }
    }

    #[test]
    fn a_sparse_mask_tile_masks_its_pixels_without_a_fetch() {
        let mut level = masked_cog_level((96, 64), 1, 1, SampleFormat::U8, |_col, _row| true);
        level.image_tiles[1] = Vec::new();
        level.mask_tiles[1] = Vec::new();
        let tiff = build_masked_cog(&[level]);
        let reader = CogReader::open(NoEmptyRanges(tiff.as_slice())).unwrap();

        let outside_sparse_tile = |col: u32, row: u32| !((32..64).contains(&col) && row < 32);
        assert_masked_window(&reader, 0, (0, 0, 96, 64), outside_sparse_tile);
        assert_masked_window(&reader, 0, (32, 0, 32, 32), outside_sparse_tile);
    }

    #[test]
    fn a_sparse_image_tile_under_a_stored_mask_reads_as_zero_where_opaque() {
        let opaque = |col: u32, _row: u32| col.is_multiple_of(2);
        let mut level = masked_cog_level((96, 64), 1, 1, SampleFormat::U8, opaque);
        level.image_tiles[1] = Vec::new();
        let tiff = build_masked_cog(&[level]);
        let reader = CogReader::open(NoEmptyRanges(tiff.as_slice())).unwrap();
        let window = reader.read_window(0, 0, 0, 96, 64).unwrap();
        for (index, &got) in window.data().iter().enumerate() {
            let (row, col) = ((index / 96) as u32, (index % 96) as u32);
            if !opaque(col, row) {
                assert!(got.is_nan(), "{col},{row}: {got}");
            } else if (32..64).contains(&col) && row < 32 {
                assert_eq!(got, 0.0, "{col},{row}");
            } else {
                assert_eq!(got, f64::from(masked_cog_value(col, row, 0)), "{col},{row}");
            }
        }
    }

    #[test]
    fn an_unmasked_sparse_tile_reads_as_nodata_or_zero_without_a_fetch() {
        let window_of = |bits: u32, format: u32, nodata: Option<&str>| -> Vec<f64> {
            let tiff = build_test_tiff(16, 16, bits, format, 8, 1, nodata, &[]);
            let reader = CogReader::open(NoEmptyRanges(tiff.as_slice())).unwrap();
            reader.read_window(0, 0, 0, 16, 16).unwrap().data().to_vec()
        };
        assert_eq!(window_of(8, 1, None), vec![0.0; 256]);
        assert_eq!(window_of(32, 3, None), vec![0.0; 256]);
        for (bits, format, nodata) in [(8, 1, "255"), (32, 3, "-9999"), (32, 3, "nan")] {
            let window = window_of(bits, format, Some(nodata));
            assert!(window.iter().all(|value| value.is_nan()), "{nodata}");
        }
    }

    fn blank_image_tile(tiff: &mut [u8], tile: usize) {
        let chain = ifd_chain(tiff);
        for tag in [324, 325] {
            let (_, _, array_at) = chain[0].entry(tag).unwrap();
            let at = array_at as usize + tile * 4;
            tiff[at..at + 4].copy_from_slice(&0u32.to_le_bytes());
        }
    }

    #[test]
    fn sparse_tiles_leave_the_stored_tiles_around_them_in_place() {
        for nodata in [None, Some(-1.0)] {
            let mut tiff = write_cog_with(&test_raster(32, 32), nodata);
            blank_image_tile(&mut tiff, 1);
            let reader = CogReader::open(NoEmptyRanges(tiff.as_slice())).unwrap();
            let window = reader.read_window(0, 0, 0, 32, 32).unwrap();
            for (index, &got) in window.data().iter().enumerate() {
                let (row, col) = (index / 32, index % 32);
                match (row < 16 && col >= 16, nodata) {
                    (false, _) => assert_eq!(got, index as f64, "{col},{row}"),
                    (true, None) => assert_eq!(got, 0.0, "{col},{row}"),
                    (true, Some(_)) => assert!(got.is_nan(), "{col},{row}: {got}"),
                }
            }
        }
    }

    fn set_tiepoint_raster_position(tiff: &mut [u8], raster_i: f64, raster_j: f64) {
        let tiepoint_at = ifd_chain(tiff)[0].value(33922).unwrap() as usize;
        tiff[tiepoint_at..tiepoint_at + 8].copy_from_slice(&raster_i.to_le_bytes());
        tiff[tiepoint_at + 8..tiepoint_at + 16].copy_from_slice(&raster_j.to_le_bytes());
    }

    #[test]
    fn tiepoint_raster_position_moves_the_cog_origin_to_the_first_pixel() {
        let images = [gdal_image(64, 64, 0, 10)];

        let mut area = build_gdal_shaped_tiff(&images, PIXEL_IS_AREA);
        set_tiepoint_raster_position(&mut area, 10.0, 4.0);
        let reader = CogReader::open(area.as_slice()).unwrap();
        assert_eq!(reader.meta().origin_x, 2.0);
        assert_eq!(reader.meta().origin_y, 48.0);

        let mut point = build_gdal_shaped_tiff(&images, PIXEL_IS_POINT);
        set_tiepoint_raster_position(&mut point, 10.0, 4.0);
        let reader = CogReader::open(point.as_slice()).unwrap();
        assert_eq!(reader.meta().origin_x, 1.75);
        assert_eq!(reader.meta().origin_y, 48.125);
    }

    #[test]
    fn pixel_is_point_moves_the_cog_origin_and_pixel_is_area_does_not() {
        let images = [gdal_image(64, 64, 0, 10), gdal_image(32, 32, 1, 20)];

        let point = build_gdal_shaped_tiff(&images, PIXEL_IS_POINT);
        let reader = CogReader::open(point.as_slice()).unwrap();
        assert_eq!(reader.meta().origin_x, 6.75);
        assert_eq!(reader.meta().origin_y, 47.125);
        assert_eq!(reader.meta().pixel_width, 0.5);
        assert_eq!(reader.meta().pixel_height, 0.25);
        assert_eq!(reader.meta().geo_keys.epsg(), Some(4326));

        let area = build_gdal_shaped_tiff(&images, PIXEL_IS_AREA);
        let reader = CogReader::open(area.as_slice()).unwrap();
        assert_eq!(reader.meta().origin_x, 7.0);
        assert_eq!(reader.meta().origin_y, 47.0);
    }

    #[test]
    fn a_full_resolution_ifd_without_geo_tags_is_an_error() {
        let mut tiff = build_gdal_shaped_tiff(&[gdal_image(64, 64, 0, 10)], PIXEL_IS_AREA);
        let chain = ifd_chain(&tiff);
        let entry = chain[0].offset as usize + 2;
        let scale_entry = (0..chain[0].entries.len())
            .map(|i| entry + i * 12)
            .find(|&at| u16_at(&tiff, at) == 33550)
            .unwrap();
        tiff[scale_entry..scale_entry + 2].copy_from_slice(&33551u16.to_le_bytes());
        let err = open_err(&tiff);
        assert!(err.contains("ModelPixelScale"), "{err}");
    }

    #[test]
    fn deflate_tiles_are_smaller_and_still_read_back() {
        let raster = test_raster(64, 64);
        let plain = write_cog_with(&raster, Some(-9999.0));
        let params = CogParams {
            tile_width: 16,
            tile_height: 16,
            overview_levels: 1,
            geo_keys: GeoKeyDirectory::geographic(4326),
            deflate: true,
            nodata: Some(-9999.0),
            ..CogParams::default()
        };
        let mut buf = io::Cursor::new(Vec::new());
        write_cog(&raster, &params, &mut buf).unwrap();
        let squeezed = buf.into_inner();

        assert_eq!(ifd_chain(&plain)[0].value(259), Some(1), "no compression");
        assert_eq!(ifd_chain(&squeezed)[0].value(259), Some(8), "deflate");
        assert!(
            squeezed.len() < plain.len(),
            "deflate should shrink a smooth ramp: {} vs {}",
            squeezed.len(),
            plain.len()
        );

        let reader = CogReader::open(squeezed.as_slice()).unwrap();
        let window = reader.read_window(0, 0, 0, 64, 64).unwrap();
        for i in 0..64 * 64 {
            assert_eq!(window.data()[i], raster.data()[i]);
        }
    }

    fn splitmix(seed: u64, index: usize) -> [u8; 8] {
        let mut z = ((seed << 32) ^ index as u64).wrapping_add(0x9E37_79B9_7F4A_7C15);
        z = (z ^ (z >> 30)).wrapping_mul(0xBF58_476D_1CE4_E5B9);
        z = (z ^ (z >> 27)).wrapping_mul(0x94D0_49BB_1331_11EB);
        (z ^ (z >> 31)).to_le_bytes()
    }

    fn integer_band<T: Sample>(
        (width, height): (usize, usize),
        seed: u64,
        nodata: Option<f64>,
        band: impl Fn(SampleGrid<T>, Option<T>) -> TypedBand,
    ) -> TypedBand {
        let nodata = nodata.map(T::from_f64);
        let values = (0..width * height)
            .map(|index| match nodata {
                Some(sentinel) if index % 7 == 3 => sentinel,
                _ => T::from_le_slice(&splitmix(seed, index)),
            })
            .collect();
        band(SampleGrid::new(width, height, 1.0, values).unwrap(), nodata)
    }

    fn float_values<T: Sample>(count: usize, seed: u64, nan: T) -> Vec<T> {
        (0..count)
            .map(|index| {
                let value = T::from_le_slice(&splitmix(seed, index));
                if index % 7 == 3 {
                    nan
                } else if value.to_f64().is_finite() {
                    value
                } else {
                    T::from_f64(0.5)
                }
            })
            .collect()
    }

    fn pattern_band(
        format: SampleFormat,
        (width, height): (usize, usize),
        seed: u64,
        nodata: Option<f64>,
    ) -> TypedBand {
        let size = (width, height);
        match format {
            SampleFormat::U8 => integer_band(size, seed, nodata, |samples, nodata| TypedBand::U8 {
                samples,
                nodata,
            }),
            SampleFormat::I8 => integer_band(size, seed, nodata, |samples, nodata| TypedBand::I8 {
                samples,
                nodata,
            }),
            SampleFormat::U16 => integer_band(size, seed, nodata, |samples, nodata| {
                TypedBand::U16 { samples, nodata }
            }),
            SampleFormat::I16 => integer_band(size, seed, nodata, |samples, nodata| {
                TypedBand::I16 { samples, nodata }
            }),
            SampleFormat::U32 => integer_band(size, seed, nodata, |samples, nodata| {
                TypedBand::U32 { samples, nodata }
            }),
            SampleFormat::I32 => integer_band(size, seed, nodata, |samples, nodata| {
                TypedBand::I32 { samples, nodata }
            }),
            SampleFormat::F32 => TypedBand::F32(
                SampleGrid::new(
                    width,
                    height,
                    1.0,
                    float_values(width * height, seed, f32::NAN),
                )
                .unwrap(),
            ),
            SampleFormat::F64 => TypedBand::F64(
                Raster::from_vec(
                    width,
                    height,
                    float_values(width * height, seed, f64::NAN),
                    1.0,
                    f64::NAN,
                )
                .unwrap(),
            ),
        }
    }

    fn declared_nodata(format: SampleFormat, declared: bool) -> Option<f64> {
        declared.then(|| format.integer_range().map_or(-9999.0, |(_, high)| high))
    }

    fn assert_same_samples(got: &TypedBand, want: &TypedBand, what: &str) {
        assert_eq!(got.format(), want.format(), "{what}: format");
        assert_eq!(
            (got.width(), got.height()),
            (want.width(), want.height()),
            "{what}: size"
        );
        assert_eq!(
            got.integer_nodata(),
            want.integer_nodata(),
            "{what}: nodata"
        );
        let float = want.format().integer_range().is_none();
        for index in 0..want.width() * want.height() {
            if float && want.is_absent(index) {
                assert!(
                    got.is_absent(index),
                    "{what}: sample {index} should be absent"
                );
                continue;
            }
            let (mut got_bytes, mut want_bytes) = (Vec::new(), Vec::new());
            got.push_le_bytes(index, &mut got_bytes);
            want.push_le_bytes(index, &mut want_bytes);
            assert_eq!(got_bytes, want_bytes, "{what}: sample {index}");
        }
    }

    #[test]
    fn every_format_round_trips_through_write_cog_tiles_and_read_window_typed() {
        let (width, height) = (37usize, 21usize);
        for format in SampleFormat::ALL {
            for declared in [false, true] {
                for deflate in [false, true] {
                    let what = format!("{} nodata {declared} deflate {deflate}", format.name());
                    let params = CogParams {
                        tile_width: 16,
                        tile_height: 16,
                        overview_levels: 1,
                        deflate,
                        nodata: declared_nodata(format, declared),
                        format,
                        ..CogParams::default()
                    };
                    let levels: Vec<Vec<TypedBand>> = (0..2usize)
                        .map(|level| {
                            let size = (width.div_ceil(1 << level), height.div_ceil(1 << level));
                            (0..2)
                                .map(|band| {
                                    pattern_band(
                                        format,
                                        size,
                                        (level * 2 + band) as u64,
                                        params.nodata,
                                    )
                                })
                                .collect()
                        })
                        .collect();
                    let mut file = io::Cursor::new(Vec::new());
                    write_cog_tiles(
                        width,
                        height,
                        2,
                        &params,
                        |level, tile_col, tile_row| {
                            typed_tile_bytes(&levels[level], tile_col, tile_row, &params)
                        },
                        &mut file,
                    )
                    .unwrap();
                    let bytes = file.into_inner();

                    let reader = CogReader::open(bytes.as_slice()).unwrap();
                    for (level, bands) in levels.iter().enumerate() {
                        let read = reader
                            .read_window_typed(level, 0, 0, bands[0].width(), bands[0].height())
                            .unwrap();
                        assert_eq!(read.len(), 2, "{what}");
                        for (band, (got, want)) in read.iter().zip(bands).enumerate() {
                            assert_same_samples(
                                got,
                                want,
                                &format!("{what} level {level} band {band}"),
                            );
                        }
                    }
                }
            }
        }
    }

    fn zstd(bytes: &[u8]) -> Vec<u8> {
        ruzstd::encoding::compress_to_vec(bytes, ruzstd::encoding::CompressionLevel::Fastest)
    }

    fn lzw(bytes: &[u8]) -> Vec<u8> {
        weezl::encode::Encoder::with_tiff_size_switch(weezl::BitOrder::Msb, 8)
            .encode(bytes)
            .unwrap()
    }

    fn with_predictor(
        raw: &[u8],
        predictor: u16,
        width: usize,
        samples_per_pixel: usize,
        sample_bytes: usize,
    ) -> Vec<u8> {
        let values_per_row = width * samples_per_pixel;
        let row_bytes = values_per_row * sample_bytes;
        let mut out = Vec::with_capacity(raw.len());
        for row in raw.chunks_exact(row_bytes) {
            if predictor == 2 {
                let samples: Vec<u32> = row
                    .chunks_exact(sample_bytes)
                    .map(|bytes| {
                        let mut wide = [0u8; 4];
                        wide[..sample_bytes].copy_from_slice(bytes);
                        u32::from_le_bytes(wide)
                    })
                    .collect();
                for (index, &sample) in samples.iter().enumerate() {
                    let difference = if index < samples_per_pixel {
                        sample
                    } else {
                        sample.wrapping_sub(samples[index - samples_per_pixel])
                    };
                    out.extend_from_slice(&difference.to_le_bytes()[..sample_bytes]);
                }
            } else {
                // byte planes, most significant first, then forward differencing one pixel back
                let mut planes = vec![0u8; row_bytes];
                for (index, sample) in row.chunks_exact(sample_bytes).enumerate() {
                    for plane in 0..sample_bytes {
                        planes[plane * values_per_row + index] = sample[sample_bytes - 1 - plane];
                    }
                }
                for index in (samples_per_pixel..row_bytes).rev() {
                    planes[index] = planes[index].wrapping_sub(planes[index - samples_per_pixel]);
                }
                out.extend_from_slice(&planes);
            }
        }
        out
    }

    #[test]
    fn every_format_reads_typed_through_lzw_deflate_and_zstd_with_its_predictor() {
        let side = 16usize;
        for format in SampleFormat::ALL {
            // tiff predictor 2 differences whole integers, predictor 3 differences float bytes
            let predictor: u16 = if format.integer_range().is_some() {
                2
            } else {
                3
            };
            for declared in [false, true] {
                let params = CogParams {
                    tile_width: side as u32,
                    tile_height: side as u32,
                    nodata: declared_nodata(format, declared),
                    format,
                    ..CogParams::default()
                };
                let band = pattern_band(format, (side, side), 11, params.nodata);
                let raw = typed_tile_bytes(std::slice::from_ref(&band), 0, 0, &params).unwrap();
                let predicted = with_predictor(&raw, predictor, side, 1, format.bytes() as usize);
                let nodata = params.nodata.map(nodata_text);
                for (compression, stored) in [
                    (5u16, lzw(&predicted)),
                    (8u16, zlib(&predicted)),
                    (50000u16, zstd(&predicted)),
                ] {
                    let tiff = build_test_tiff(
                        side as u32,
                        side as u32,
                        u32::from(format.bits()),
                        u32::from(format.tag_value()),
                        compression,
                        predictor,
                        nodata.as_deref(),
                        &stored,
                    );
                    let reader = CogReader::open(tiff.as_slice()).unwrap();
                    let read = reader.read_window_typed(0, 0, 0, side, side).unwrap();
                    assert_same_samples(
                        &read[0],
                        &band,
                        &format!(
                            "{} compression {compression} nodata {declared}",
                            format.name()
                        ),
                    );
                }
            }
        }
    }

    fn build_striped_u16_tiff(
        width: u32,
        height: u32,
        rows_per_strip: Option<u32>,
        compression: u16,
        predictor: u16,
        strips: &[Vec<u8>],
    ) -> Vec<u8> {
        let n: u32 = if rows_per_strip.is_some() { 14 } else { 13 };
        let aux = 8 + 2 + n * 12 + 4;
        let (scale_off, tp_off, gk_off, arrays_off) = (aux, aux + 24, aux + 72, aux + 88);
        let strip_count = strips.len() as u32;
        let mut data_off = if strip_count == 1 {
            arrays_off
        } else {
            arrays_off + strip_count * 8
        };
        let mut offsets = Vec::new();
        for strip in strips {
            offsets.push(data_off);
            data_off += strip.len() as u32;
        }
        let byte_counts: Vec<u32> = strips.iter().map(|strip| strip.len() as u32).collect();
        let (offsets_value, counts_value) = if strip_count == 1 {
            (offsets[0], byte_counts[0])
        } else {
            (arrays_off, arrays_off + strip_count * 4)
        };

        let mut buf = Vec::new();
        buf.extend_from_slice(b"II");
        push_u16(&mut buf, 42);
        push_u32(&mut buf, 8);
        push_u16(&mut buf, n as u16);
        push_entry(&mut buf, 256, 3, 1, width);
        push_entry(&mut buf, 257, 3, 1, height);
        push_entry(&mut buf, 258, 3, 1, 16);
        push_entry(&mut buf, 259, 3, 1, u32::from(compression));
        push_entry(&mut buf, 262, 3, 1, 1);
        push_entry(&mut buf, 273, 4, strip_count, offsets_value);
        push_entry(&mut buf, 277, 3, 1, 1);
        if let Some(rows) = rows_per_strip {
            push_entry(&mut buf, 278, 4, 1, rows);
        }
        push_entry(&mut buf, 279, 4, strip_count, counts_value);
        push_entry(&mut buf, 317, 3, 1, u32::from(predictor));
        push_entry(&mut buf, 339, 3, 1, 1);
        push_entry(&mut buf, 33550, 12, 3, scale_off);
        push_entry(&mut buf, 33922, 12, 6, tp_off);
        push_entry(&mut buf, 34735, 3, 8, gk_off);
        push_u32(&mut buf, 0);

        for v in [1.0f64, 1.0, 0.0] {
            buf.extend_from_slice(&v.to_le_bytes());
        }
        for v in [0.0f64, 0.0, 0.0, 5.0, 55.0, 0.0] {
            buf.extend_from_slice(&v.to_le_bytes());
        }
        for v in [1u16, 1, 0, 1, 2048, 0, 1, 4326] {
            push_u16(&mut buf, v);
        }
        if strip_count > 1 {
            for value in offsets.iter().chain(&byte_counts) {
                push_u32(&mut buf, *value);
            }
        }
        for strip in strips {
            buf.extend_from_slice(strip);
        }
        buf
    }

    fn u16_image(width: usize, height: usize) -> Vec<u16> {
        (0..width * height)
            .map(|i| 1000 + (i * 37 % 211) as u16)
            .collect()
    }

    fn stored_strip(values: &[u16], width: usize, compression: u16, predictor: u16) -> Vec<u8> {
        let raw: Vec<u8> = values.iter().flat_map(|v| v.to_le_bytes()).collect();
        let predicted = if predictor == 2 {
            with_predictor(&raw, 2, width, 1, 2)
        } else {
            raw
        };
        match compression {
            1 => predicted,
            5 => lzw(&predicted),
            8 => zlib(&predicted),
            _ => zstd(&predicted),
        }
    }

    #[test]
    fn striped_tiffs_read_every_strip_including_a_short_last_one() {
        let (width, height, rows_per_strip) = (5usize, 7usize, 3usize);
        let values = u16_image(width, height);
        for (compression, predictor) in [(1u16, 1u16), (5, 2), (8, 2), (50000, 2)] {
            // the last strip holds the one row left after two strips of three
            let strips: Vec<Vec<u8>> = values
                .chunks(rows_per_strip * width)
                .map(|strip| stored_strip(strip, width, compression, predictor))
                .collect();
            assert_eq!(strips.len(), 3);
            let tiff = build_striped_u16_tiff(
                width as u32,
                height as u32,
                Some(rows_per_strip as u32),
                compression,
                predictor,
                &strips,
            );
            let reader = CogReader::open(tiff.as_slice()).unwrap();
            let level = &reader.levels()[0];
            assert_eq!(
                (level.tile_width, level.tile_height),
                (width, rows_per_strip)
            );

            let whole = reader.read_window(0, 0, 0, width, height).unwrap();
            let want: Vec<f64> = values.iter().map(|&v| f64::from(v)).collect();
            assert_eq!(whole.data(), want.as_slice(), "compression {compression}");

            // rows 2 to 6 cross all three strips
            let window = reader.read_window_typed(0, 1, 2, 3, 5).unwrap();
            let TypedBand::U16 { samples, .. } = &window[0] else {
                panic!("a 16 bit unsigned tiff reads as U16");
            };
            for row in 0..5 {
                for col in 0..3 {
                    assert_eq!(
                        samples.values()[row * 3 + col],
                        values[(row + 2) * width + col + 1],
                        "compression {compression} row {row} col {col}"
                    );
                }
            }
        }
    }

    #[test]
    fn a_striped_tiff_without_rows_per_strip_is_one_strip() {
        let (width, height) = (6usize, 4usize);
        let values = u16_image(width, height);
        let strip = stored_strip(&values, width, 8, 2);
        let tiff = build_striped_u16_tiff(width as u32, height as u32, None, 8, 2, &[strip]);
        let reader = CogReader::open(tiff.as_slice()).unwrap();
        assert_eq!(reader.levels()[0].tile_height, height);
        let got = read_all(&tiff, width, height);
        let want: Vec<f64> = values.iter().map(|&v| f64::from(v)).collect();
        assert_eq!(got, want);
    }

    fn same_value(got: f64, want: f64) -> bool {
        got == want || (got.is_nan() && want.is_nan())
    }

    #[test]
    fn typed_reads_fill_outside_the_image_and_empty_tiles_as_gdal_does() {
        for format in [SampleFormat::U16, SampleFormat::F32] {
            for declared in [false, true] {
                let what = format!("{} nodata {declared}", format.name());
                let params = CogParams {
                    tile_width: 16,
                    tile_height: 16,
                    overview_levels: 0,
                    nodata: declared_nodata(format, declared),
                    format,
                    ..CogParams::default()
                };
                let band = pattern_band(format, (32, 32), 5, params.nodata);
                let mut file = io::Cursor::new(Vec::new());
                write_cog_tiles(
                    32,
                    32,
                    1,
                    &params,
                    |_, tile_col, tile_row| {
                        typed_tile_bytes(std::slice::from_ref(&band), tile_col, tile_row, &params)
                    },
                    &mut file,
                )
                .unwrap();
                let mut tiff = file.into_inner();
                blank_image_tile(&mut tiff, 1);

                let reader = CogReader::open(NoEmptyRanges(tiff.as_slice())).unwrap();
                let read = reader.read_window_typed(0, 0, 0, 40, 40).unwrap();
                assert_eq!(read[0].format(), format, "{what}");
                let integer = format.integer_range().is_some();
                if integer {
                    assert_eq!(read[0].integer_nodata(), params.nodata, "{what}");
                }
                let got = read[0].to_raster();
                let want = band.to_raster();
                // integer sentinels widen to NaN, so NaN here means the sentinel was read
                let outside = if integer && !declared { 0.0 } else { f64::NAN };
                let empty_tile = if declared { f64::NAN } else { 0.0 };
                for row in 0..40 {
                    for col in 0..40 {
                        let value = got.data()[row * 40 + col];
                        let expected = if row >= 32 || col >= 32 {
                            outside
                        } else if row < 16 && col >= 16 {
                            empty_tile
                        } else {
                            want.data()[row * 32 + col]
                        };
                        assert!(
                            same_value(value, expected),
                            "{what} at {col},{row}: {value} vs {expected}"
                        );
                    }
                }
            }
        }
    }

    #[test]
    fn typed_reads_give_masked_pixels_the_sentinel_and_refuse_an_integer_mask_without_one() {
        let opaque = |col: u32, row: u32| !(col + row).is_multiple_of(3);
        for format in SampleFormat::ALL {
            for nodata in [Some("0"), None] {
                let what = format!("{} nodata {nodata:?}", format.name());
                let mut level = masked_cog_level((96, 64), 2, 1, format, opaque);
                level.nodata = nodata;
                let tiff = build_masked_cog(&[level]);
                let reader = CogReader::open(tiff.as_slice()).unwrap();
                let read = reader.read_window_typed(0, 0, 0, 96, 64);
                let integer = format.integer_range().is_some();
                if integer && nodata.is_none() {
                    let err = read.unwrap_err().to_string();
                    assert!(err.contains("mask"), "{what}: {err}");
                    continue;
                }
                let bands = read.unwrap();
                assert_eq!(bands.len(), 2, "{what}");
                for (band, got) in bands.iter().enumerate() {
                    assert_eq!(got.format(), format, "{what}");
                    let sentinel = if integer { Some(0.0) } else { None };
                    assert_eq!(got.integer_nodata(), sentinel, "{what}");
                    let values = got.to_raster();
                    for row in 0..64u32 {
                        for col in 0..96u32 {
                            let index = (row * 96 + col) as usize;
                            if opaque(col, row) {
                                assert!(!got.is_absent(index), "{what} band {band} {col},{row}");
                                let want = f64::from(masked_cog_value(col, row, band as u32));
                                assert_eq!(values.data()[index], want, "{what} band {band}");
                            } else {
                                assert!(got.is_absent(index), "{what} band {band} {col},{row}");
                            }
                        }
                    }
                }
            }
        }
    }

    #[test]
    fn typed_tile_bytes_refuses_bands_that_disagree_with_the_params() {
        let band = pattern_band(SampleFormat::U8, (8, 8), 1, Some(255.0));
        let params = CogParams {
            tile_width: 8,
            tile_height: 8,
            format: SampleFormat::U8,
            nodata: Some(0.0),
            ..CogParams::default()
        };
        let err = typed_tile_bytes(std::slice::from_ref(&band), 0, 0, &params)
            .unwrap_err()
            .to_string();
        assert!(err.contains("nodata"), "{err}");

        let params = CogParams {
            format: SampleFormat::U16,
            nodata: Some(255.0),
            ..params
        };
        let err = typed_tile_bytes(std::slice::from_ref(&band), 0, 0, &params)
            .unwrap_err()
            .to_string();
        assert!(err.contains("u8"), "{err}");
    }

    fn test_palette() -> Vec<[u16; 3]> {
        (0..256u32)
            .map(|index| {
                [
                    (index * 257) as u16,
                    (65535 - index * 257) as u16,
                    (index * 100) as u16,
                ]
            })
            .collect()
    }

    #[test]
    fn a_palette_round_trips_on_every_level_as_tiff_palette_colour() {
        let palette = test_palette();
        let raster = integer_raster(40, 40, 0.0, 255.0);
        let params = CogParams {
            tile_width: 16,
            tile_height: 16,
            overview_levels: 2,
            format: SampleFormat::U8,
            nodata: None,
            palette: Some(palette.clone()),
            ..CogParams::default()
        };
        let mut file = io::Cursor::new(Vec::new());
        write_cog(&raster, &params, &mut file).unwrap();
        let bytes = file.into_inner();

        for (level, ifd) in ifd_chain(&bytes).iter().enumerate() {
            assert_eq!(ifd.value(262), Some(3), "level {level} photometric");
            let (ty, count, at) = ifd.entry(320).expect("ColorMap");
            assert_eq!((ty, count), (3, 768), "level {level}");
            let at = at as usize;
            assert_eq!(u16_at(&bytes, at + 2 * 5), palette[5][0], "red");
            assert_eq!(u16_at(&bytes, at + 2 * (256 + 5)), palette[5][1], "green");
            assert_eq!(u16_at(&bytes, at + 2 * (512 + 5)), palette[5][2], "blue");
        }
        let reader = CogReader::open(bytes.as_slice()).unwrap();
        assert_eq!(reader.levels().len(), 3);
        for level in reader.levels() {
            assert_eq!(level.palette(), Some(palette.as_slice()));
        }
        assert_eq!(
            reader.read_window(0, 0, 0, 40, 40).unwrap().data(),
            raster.data()
        );

        let tiled_params = CogParams {
            overview_levels: 0,
            ..params
        };
        let band = pattern_band(SampleFormat::U8, (40, 40), 3, None);
        let mut file = io::Cursor::new(Vec::new());
        write_cog_tiles(
            40,
            40,
            1,
            &tiled_params,
            |_, tile_col, tile_row| {
                typed_tile_bytes(
                    std::slice::from_ref(&band),
                    tile_col,
                    tile_row,
                    &tiled_params,
                )
            },
            &mut file,
        )
        .unwrap();
        let bytes = file.into_inner();
        let reader = CogReader::open(bytes.as_slice()).unwrap();
        assert_eq!(reader.levels()[0].palette(), Some(palette.as_slice()));
        let read = reader.read_window_typed(0, 0, 0, 40, 40).unwrap();
        assert_same_samples(&read[0], &band, "paletted u8");

        let plain = write_cog_as(&raster, SampleFormat::U8, None);
        let ifd = &ifd_chain(&plain)[0];
        assert_eq!(ifd.value(262), Some(1), "min-is-black without a palette");
        assert_eq!(ifd.entry(320), None);
        let reader = CogReader::open(plain.as_slice()).unwrap();
        assert_eq!(reader.levels()[0].palette(), None);
    }

    #[test]
    fn a_palette_needs_one_u8_or_u16_band_and_an_entry_per_value() {
        let raster = integer_raster(20, 20, 0.0, 100.0);
        let with_palette = |format: SampleFormat| CogParams {
            tile_width: 16,
            tile_height: 16,
            format,
            nodata: None,
            palette: Some(test_palette()),
            ..CogParams::default()
        };
        for (format, needle) in [(SampleFormat::F32, "f32"), (SampleFormat::U16, "65536")] {
            let err = write_cog(&raster, &with_palette(format), &mut Vec::<u8>::new())
                .unwrap_err()
                .to_string();
            assert!(err.contains(needle), "{err}");
        }
        let two = BandedRaster::new(vec![raster.clone(), raster]).unwrap();
        let err = write_cog_bands(&two, &with_palette(SampleFormat::U8), &mut Vec::<u8>::new())
            .unwrap_err()
            .to_string();
        assert!(err.contains("one band"), "{err}");
    }

    // tag, tiff type and little-endian value bytes
    type TiffEntry = (u16, u16, Vec<u8>);

    fn shorts(tag: u16, values: &[u16]) -> TiffEntry {
        (
            tag,
            3,
            values
                .iter()
                .flat_map(|value| value.to_le_bytes())
                .collect(),
        )
    }

    fn longs(tag: u16, values: &[u32]) -> TiffEntry {
        (
            tag,
            4,
            values
                .iter()
                .flat_map(|value| value.to_le_bytes())
                .collect(),
        )
    }

    fn doubles(tag: u16, values: &[f64]) -> TiffEntry {
        (
            tag,
            12,
            values
                .iter()
                .flat_map(|value| value.to_le_bytes())
                .collect(),
        )
    }

    struct TestIfd {
        entries: Vec<TiffEntry>,
        blocks: Vec<Vec<u8>>,
        striped: bool,
    }

    fn directory_bytes(ifd: &TestIfd) -> usize {
        // tiff values over 4 bytes sit outside the entry, here right after the ifd
        let outside: usize = ifd
            .entries
            .iter()
            .map(|entry| entry.2.len())
            .filter(|&length| length > 4)
            .sum();
        let block_arrays = if ifd.blocks.len() > 1 {
            ifd.blocks.len() * 8
        } else {
            0
        };
        2 + (ifd.entries.len() + 2) * 12 + 4 + outside + block_arrays
    }

    fn assemble_tiff(ifds: &[TestIfd]) -> Vec<u8> {
        let mut buf = b"II".to_vec();
        push_u16(&mut buf, 42);
        push_u32(&mut buf, 8);
        let mut block_at = 8 + ifds.iter().map(directory_bytes).sum::<usize>();
        for (index, ifd) in ifds.iter().enumerate() {
            let start = buf.len();
            let mut offsets = Vec::new();
            for block in &ifd.blocks {
                offsets.push(block_at as u32);
                block_at += block.len();
            }
            let counts: Vec<u32> = ifd.blocks.iter().map(|block| block.len() as u32).collect();
            let (offsets_tag, counts_tag) = if ifd.striped { (273, 279) } else { (324, 325) };
            let mut entries = ifd.entries.clone();
            entries.push(longs(offsets_tag, &offsets));
            entries.push(longs(counts_tag, &counts));
            entries.sort_by_key(|entry| entry.0);
            let outside_start = start + 2 + entries.len() * 12 + 4;
            let mut outside = Vec::new();
            push_u16(&mut buf, entries.len() as u16);
            for (tag, kind, value) in &entries {
                let width = match *kind {
                    3 => 2,
                    4 => 4,
                    12 => 8,
                    _ => 1,
                };
                let field = if value.len() <= 4 {
                    let mut inline = [0u8; 4];
                    inline[..value.len()].copy_from_slice(value);
                    u32::from_le_bytes(inline)
                } else {
                    let at = outside_start + outside.len();
                    outside.extend_from_slice(value);
                    at as u32
                };
                push_entry(&mut buf, *tag, *kind, (value.len() / width) as u32, field);
            }
            let next = if index + 1 == ifds.len() {
                0
            } else {
                start + directory_bytes(ifd)
            };
            push_u32(&mut buf, next as u32);
            buf.extend_from_slice(&outside);
        }
        for block in ifds.iter().flat_map(|ifd| &ifd.blocks) {
            buf.extend_from_slice(block);
        }
        buf
    }

    fn byte_image_entries(
        (width, height): (usize, usize),
        tile_side: usize,
        samples: usize,
        compression: u16,
        photometric: u16,
    ) -> Vec<TiffEntry> {
        vec![
            shorts(256, &[width as u16]),
            shorts(257, &[height as u16]),
            shorts(258, &vec![8; samples]),
            shorts(259, &[compression]),
            shorts(262, &[photometric]),
            shorts(277, &[samples as u16]),
            shorts(284, &[1]),
            shorts(317, &[1]),
            shorts(322, &[tile_side as u16]),
            shorts(323, &[tile_side as u16]),
            shorts(339, &vec![1; samples]),
            doubles(33550, &[1.0, 1.0, 0.0]),
            doubles(33922, &[0.0, 0.0, 0.0, 5.0, 55.0, 0.0]),
            shorts(34735, &[1, 1, 0, 1, 2048, 0, 1, 4326]),
        ]
    }

    fn replace_entry(entries: &mut Vec<TiffEntry>, entry: TiffEntry) {
        entries.retain(|existing| existing.0 != entry.0);
        entries.push(entry);
    }

    const CODED_SIZE: (usize, usize) = (30, 20);
    const CODED_SIDE: usize = 16;
    // jpeg at quality 95 with 2x2 chroma subsampling moves the smooth_sample gradients by a few levels
    const JPEG_TOLERANCE: i32 = 10;

    fn smooth_sample(col: usize, row: usize, band: usize) -> u8 {
        let value = match band {
            0 => 40 + 3 * col,
            1 => 200 - 2 * row,
            2 => 100 + col + row,
            _ => 30 + 2 * (col + row),
        };
        value as u8
    }

    fn smooth_samples(col: usize, row: usize, bands: &[usize]) -> Vec<u8> {
        bands
            .iter()
            .map(|&band| smooth_sample(col, row, band))
            .collect()
    }

    fn coded_tiles(pixel_samples: impl Fn(usize, usize) -> Vec<u8>) -> Vec<Vec<u8>> {
        let (width, height) = CODED_SIZE;
        let mut tiles = Vec::new();
        for tile_row in 0..height.div_ceil(CODED_SIDE) {
            for tile_col in 0..width.div_ceil(CODED_SIDE) {
                let mut tile = Vec::new();
                for y in 0..CODED_SIDE {
                    for x in 0..CODED_SIDE {
                        tile.extend(pixel_samples(
                            tile_col * CODED_SIDE + x,
                            tile_row * CODED_SIDE + y,
                        ));
                    }
                }
                tiles.push(tile);
            }
        }
        tiles
    }

    fn assert_bands_near(bands: &[TypedBand], (width, height): (usize, usize), tolerance: i32) {
        for (band, typed) in bands.iter().enumerate() {
            let TypedBand::U8 { samples, .. } = typed else {
                panic!("an 8 bit unsigned tiff reads as U8");
            };
            for row in 0..height {
                for col in 0..width {
                    let got = i32::from(samples.values()[row * width + col]);
                    let want = i32::from(smooth_sample(col, row, band));
                    assert!(
                        (got - want).abs() <= tolerance,
                        "band {band} at {col},{row}: {got} vs {want}"
                    );
                }
            }
        }
    }

    #[derive(Clone, Copy)]
    struct JpegEncoding {
        color: jpeg_encoder::ColorType,
        sampling: jpeg_encoder::SamplingFactor,
        component_ids: Option<[u8; 3]>,
    }

    fn libtiff_jpeg(
        pixels: &[u8],
        (width, height): (usize, usize),
        encoding: JpegEncoding,
    ) -> (Vec<u8>, Vec<u8>) {
        let mut stream = Vec::new();
        let mut encoder = jpeg_encoder::Encoder::new(&mut stream, 95);
        encoder.set_sampling_factor(encoding.sampling);
        encoder
            .encode(pixels, width as u16, height as u16, encoding.color)
            .unwrap();
        let mut tables = vec![0xFF, 0xD8];
        let mut block = vec![0xFF, 0xD8];
        let mut at = 2;
        loop {
            let marker = stream[at + 1];
            let end = at + 2 + usize::from(u16::from_be_bytes([stream[at + 2], stream[at + 3]]));
            let mut segment = stream[at..end].to_vec();
            // jpeg SOF0 lists component ids from byte 10 in steps of 3, SOS from byte 5 in steps of 2
            let id_positions = match marker {
                0xC0 => Some((10, 3)),
                0xDA => Some((5, 2)),
                _ => None,
            };
            if let (Some(ids), Some((first, step))) = (encoding.component_ids, id_positions) {
                for (index, id) in ids.into_iter().enumerate() {
                    segment[first + index * step] = id;
                }
            }
            match marker {
                // libtiff writes DQT and DHT to JPEGTables and no JFIF APP0 to the blocks
                0xDB | 0xC4 => tables.extend_from_slice(&segment),
                0xE0 => {}
                0xDA => {
                    block.extend_from_slice(&segment);
                    block.extend_from_slice(&stream[end..]);
                    break;
                }
                _ => block.extend_from_slice(&segment),
            }
            at = end;
        }
        tables.extend_from_slice(&[0xFF, 0xD9]);
        (tables, block)
    }

    fn with_shared_tables(encoded: Vec<(Vec<u8>, Vec<u8>)>) -> (Vec<u8>, Vec<Vec<u8>>) {
        let (tables, blocks): (Vec<Vec<u8>>, Vec<Vec<u8>>) = encoded.into_iter().unzip();
        assert!(
            tables.windows(2).all(|pair| pair[0] == pair[1]),
            "jpeg-encoder wrote different tables for different blocks"
        );
        (tables[0].clone(), blocks)
    }

    fn three_band_jpeg_ifd(photometric: u16, encoding: JpegEncoding) -> TestIfd {
        let (tables, blocks) = with_shared_tables(
            coded_tiles(|col, row| smooth_samples(col, row, &[0, 1, 2]))
                .iter()
                .map(|tile| libtiff_jpeg(tile, (CODED_SIDE, CODED_SIDE), encoding))
                .collect(),
        );
        let mut entries = byte_image_entries(CODED_SIZE, CODED_SIDE, 3, 7, photometric);
        entries.push((347, 7, tables));
        TestIfd {
            entries,
            blocks,
            striped: false,
        }
    }

    // jpeg-encoder converts rgb input to YCbCr, as libtiff does for PhotometricInterpretation 6
    const YCBCR_JPEG: JpegEncoding = JpegEncoding {
        color: jpeg_encoder::ColorType::Rgb,
        sampling: jpeg_encoder::SamplingFactor::F_2_2,
        component_ids: None,
    };

    const GREYSCALE_JPEG: JpegEncoding = JpegEncoding {
        color: jpeg_encoder::ColorType::Luma,
        sampling: jpeg_encoder::SamplingFactor::F_1_1,
        component_ids: None,
    };

    #[test]
    fn ycbcr_jpeg_tiles_with_shared_tables_read_as_rgb() {
        let tiff = assemble_tiff(&[three_band_jpeg_ifd(6, YCBCR_JPEG)]);
        let reader = CogReader::open(tiff.as_slice()).unwrap();
        assert_eq!(reader.levels()[0].compression(), 7);
        let (width, height) = CODED_SIZE;
        let bands = reader.read_window_typed(0, 0, 0, width, height).unwrap();
        assert_eq!(bands.len(), 3);
        assert_bands_near(&bands, CODED_SIZE, JPEG_TOLERANCE);
    }

    #[test]
    fn rgb_jpeg_tiles_read_without_colour_conversion() {
        // jpeg-encoder writes ycbcr input unconverted, so the components are R, G and B
        let rgb = |component_ids| JpegEncoding {
            color: jpeg_encoder::ColorType::Ycbcr,
            sampling: jpeg_encoder::SamplingFactor::F_1_1,
            component_ids,
        };
        let (width, height) = CODED_SIZE;
        let tiff = assemble_tiff(&[three_band_jpeg_ifd(2, rgb(Some(*b"RGB")))]);
        let reader = CogReader::open(tiff.as_slice()).unwrap();
        let bands = reader.read_window_typed(0, 0, 0, width, height).unwrap();
        assert_bands_near(&bands, CODED_SIZE, JPEG_TOLERANCE);

        // jpeg-encoder component ids are 0, 1, 2, and zune-jpeg and libjpeg-turbo decode those as YCbCr
        let mislabelled = assemble_tiff(&[three_band_jpeg_ifd(2, rgb(None))]);
        let reader = CogReader::open(mislabelled.as_slice()).unwrap();
        let err = reader
            .read_window_typed(0, 0, 0, width, height)
            .unwrap_err()
            .to_string();
        assert!(err.contains("PhotometricInterpretation"), "{err}");
    }

    #[test]
    fn greyscale_jpeg_strips_read_through_a_short_last_strip() {
        let (width, height, rows_per_strip) = (20usize, 21usize, 8usize);
        let (tables, blocks) = with_shared_tables(
            (0..height.div_ceil(rows_per_strip))
                .map(|strip| {
                    let row0 = strip * rows_per_strip;
                    let rows = rows_per_strip.min(height - row0);
                    let pixels: Vec<u8> = (row0..row0 + rows)
                        .flat_map(|row| (0..width).map(move |col| smooth_sample(col, row, 0)))
                        .collect();
                    libtiff_jpeg(&pixels, (width, rows), GREYSCALE_JPEG)
                })
                .collect(),
        );
        let mut entries = byte_image_entries((width, height), rows_per_strip, 1, 7, 1);
        entries.retain(|entry| !matches!(entry.0, 322 | 323));
        entries.push(shorts(278, &[rows_per_strip as u16]));
        entries.push((347, 7, tables));
        let tiff = assemble_tiff(&[TestIfd {
            entries,
            blocks,
            striped: true,
        }]);
        let reader = CogReader::open(tiff.as_slice()).unwrap();
        let bands = reader.read_window_typed(0, 0, 0, width, height).unwrap();
        assert_bands_near(&bands, (width, height), JPEG_TOLERANCE);
    }

    #[test]
    fn band_interleaved_jpeg_reads_each_band_from_its_own_greyscale_block() {
        let (tables, blocks) = with_shared_tables(
            (0..3)
                .flat_map(|band| coded_tiles(|col, row| smooth_samples(col, row, &[band])))
                .map(|tile| libtiff_jpeg(&tile, (CODED_SIDE, CODED_SIDE), GREYSCALE_JPEG))
                .collect(),
        );
        let mut entries = byte_image_entries(CODED_SIZE, CODED_SIDE, 3, 7, 2);
        replace_entry(&mut entries, shorts(284, &[2]));
        entries.push((347, 7, tables));
        let tiff = assemble_tiff(&[TestIfd {
            entries,
            blocks,
            striped: false,
        }]);
        let reader = CogReader::open(tiff.as_slice()).unwrap();
        let (width, height) = CODED_SIZE;
        let bands = reader.read_window_typed(0, 0, 0, width, height).unwrap();
        assert_eq!(bands.len(), 3);
        assert_bands_near(&bands, CODED_SIZE, JPEG_TOLERANCE);
    }

    #[test]
    fn a_jpeg_cog_with_a_mask_ifd_blanks_the_masked_pixels() {
        let opaque = |col: usize, row: usize| !(col + row).is_multiple_of(4);
        let (width, height) = CODED_SIZE;
        let mask = TestIfd {
            entries: vec![
                longs(254, &[4]),
                shorts(256, &[width as u16]),
                shorts(257, &[height as u16]),
                shorts(258, &[8]),
                shorts(259, &[1]),
                shorts(262, &[4]),
                shorts(277, &[1]),
                shorts(322, &[CODED_SIDE as u16]),
                shorts(323, &[CODED_SIDE as u16]),
                shorts(339, &[1]),
            ],
            blocks: coded_tiles(|col, row| vec![if opaque(col, row) { 255 } else { 0 }]),
            striped: false,
        };
        let tiff = assemble_tiff(&[three_band_jpeg_ifd(6, YCBCR_JPEG), mask]);
        let reader = CogReader::open(tiff.as_slice()).unwrap();
        let window = reader.read_window_bands(0, 0, 0, width, height).unwrap();
        for band in 0..3 {
            let data = window.band(band).unwrap().data();
            for row in 0..height {
                for col in 0..width {
                    let got = data[row * width + col];
                    if !opaque(col, row) {
                        assert!(got.is_nan(), "band {band} at {col},{row}: {got}");
                        continue;
                    }
                    let want = f64::from(smooth_sample(col, row, band));
                    assert!(
                        (got - want).abs() <= f64::from(JPEG_TOLERANCE),
                        "band {band} at {col},{row}: {got} vs {want}"
                    );
                }
            }
        }
    }

    #[test]
    fn jpeg_and_webp_layouts_libtiff_does_not_write_are_refused_at_open() {
        let refusal =
            |compression: u16, samples: usize, photometric: u16, changes: Vec<TiffEntry>| {
                let mut entries =
                    byte_image_entries(CODED_SIZE, CODED_SIDE, samples, compression, photometric);
                for entry in changes {
                    replace_entry(&mut entries, entry);
                }
                open_err(&assemble_tiff(&[TestIfd {
                    entries,
                    blocks: vec![vec![0xFF, 0xD8, 0xFF, 0xD9]; 4],
                    striped: false,
                }]))
            };
        let cases = [
            (
                refusal(7, 1, 1, vec![shorts(258, &[12])]),
                "jpeg compression with 12 bit",
            ),
            (
                refusal(7, 1, 1, vec![shorts(317, &[2])]),
                "predictor 2 with jpeg",
            ),
            (
                refusal(50001, 3, 2, vec![shorts(317, &[2])]),
                "predictor 2 with webp",
            ),
            (
                refusal(50001, 3, 2, vec![shorts(284, &[2])]),
                "webp compression with 3 samples per pixel and PlanarConfiguration 2",
            ),
            (
                refusal(7, 3, 6, vec![shorts(284, &[2])]),
                "PhotometricInterpretation 6",
            ),
            (refusal(7, 4, 2, Vec::new()), "4 samples per pixel"),
            (
                refusal(7, 1, 1, vec![(347, 7, vec![0xFF, 0xD8, 0xFF, 0xDB])]),
                "JPEGTables",
            ),
        ];
        for (err, needle) in cases {
            assert!(err.contains(needle), "{needle}: {err}");
        }
    }

    fn webp_tiff(samples: usize, encoded_bands: &[usize], color: image_webp::ColorType) -> Vec<u8> {
        let side = CODED_SIDE as u32;
        let blocks = coded_tiles(|col, row| smooth_samples(col, row, encoded_bands))
            .iter()
            .map(|tile| {
                let mut stream = Vec::new();
                image_webp::WebPEncoder::new(&mut stream)
                    .encode(tile, side, side, color)
                    .unwrap();
                stream
            })
            .collect();
        assemble_tiff(&[TestIfd {
            entries: byte_image_entries(CODED_SIZE, CODED_SIDE, samples, 50001, 2),
            blocks,
            striped: false,
        }])
    }

    #[test]
    fn lossless_webp_tiles_read_back_exactly() {
        let (width, height) = CODED_SIZE;
        for (samples, color) in [
            (3, image_webp::ColorType::Rgb8),
            (4, image_webp::ColorType::Rgba8),
        ] {
            let bands: Vec<usize> = (0..samples).collect();
            let tiff = webp_tiff(samples, &bands, color);
            let reader = CogReader::open(tiff.as_slice()).unwrap();
            assert_eq!(reader.levels()[0].compression(), 50001);
            let read = reader.read_window_typed(0, 0, 0, width, height).unwrap();
            assert_eq!(read.len(), samples);
            assert_bands_near(&read, CODED_SIZE, 0);
        }
    }

    #[test]
    fn an_rgb_webp_block_in_a_four_band_tiff_reads_opaque_alpha() {
        let (width, height) = CODED_SIZE;
        let tiff = webp_tiff(4, &[0, 1, 2], image_webp::ColorType::Rgb8);
        let read = CogReader::open(tiff.as_slice())
            .unwrap()
            .read_window_typed(0, 0, 0, width, height)
            .unwrap();
        assert_bands_near(&read[..3], CODED_SIZE, 0);
        let TypedBand::U8 { samples, .. } = &read[3] else {
            panic!("an 8 bit unsigned tiff reads as U8");
        };
        assert!(samples.values().iter().all(|&alpha| alpha == u8::MAX));

        let tiff = webp_tiff(3, &[0, 1, 2, 3], image_webp::ColorType::Rgba8);
        let err = CogReader::open(tiff.as_slice())
            .unwrap()
            .read_window_typed(0, 0, 0, width, height)
            .unwrap_err()
            .to_string();
        assert!(err.contains("4 bands"), "{err}");
    }
}
