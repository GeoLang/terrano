//! Cloud Optimized GeoTIFF (COG) support.
//!
//! Writes COGs with internal tiling, overview pyramids, and all IFDs at
//! the start of the file, and reads them back windowed: [`CogReader`] over
//! a [`RangeRead`] source fetches only the tiles a window touches, so a
//! `Range`-request http transport streams remote files without downloading
//! them. geotiff-reader decodes the file. The writer covers
//! every sample type through [`CogParams::format`], raw, deflate, LZW or
//! ZSTD with the horizontal or floating-point predictor, and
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
use crate::geotiff::{GeoKeyTags, SampleGrid, TypedBand, declaring_pixel_is_area, geo_key_tags};
use crate::raster::Raster;
use geotiff_reader::{
    CogLevel, Complex, F64Sample, GeoKeyDirectory, GeoTiffMetadata, Georeferencing, Nodata,
    RpcCoefficients, Sample, SampleFormat, TypedSamples, check_nodata, sample_nodata,
};
use std::io::{Seek, SeekFrom, Write};

#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum Compression {
    None,
    Deflate,
    Lzw,
    Zstd,
}

impl Compression {
    fn tag_value(self) -> u32 {
        // 50000 is the zstd code libtiff and GDAL write
        match self {
            Compression::None => 1,
            Compression::Lzw => 5,
            Compression::Deflate => 8,
            Compression::Zstd => 50000,
        }
    }
}

#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum Predictor {
    None,
    Horizontal,
    FloatingPoint,
}

impl Predictor {
    fn tag_value(self) -> u32 {
        match self {
            Predictor::None => 1,
            Predictor::Horizontal => 2,
            Predictor::FloatingPoint => 3,
        }
    }
}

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
    pub compression: Compression,
    pub predictor: Predictor,
    pub striped: bool,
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
    pub nodata: Option<Nodata>,
    /// Sample type of the tiles, [`SampleFormat::F64`] by default.
    ///
    /// The integer formats round to the nearest whole number and clamp to
    /// their range, both for the source samples and for the block averages
    /// that build the overviews.
    pub format: SampleFormat,
    // tiff ColorMap entries as red, green and blue from 0 to 65535, one per sample value
    pub palette: Option<Vec<[u16; 3]>>,
    pub mask: bool,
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
            compression: Compression::None,
            predictor: Predictor::None,
            striped: false,
            nodata: Some(Nodata::F64(f64::NAN)),
            format: SampleFormat::F64,
            palette: None,
            mask: false,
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
    if params.mask {
        return Err(Error::InvalidInput(
            "write_cog_encoded_tiles writes a mask, write_cog does not".into(),
        ));
    }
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
    check_blocks(width, params)?;
    let geo_tags = geo_key_tags(&declaring_pixel_is_area(&params.geo_keys))?;
    let sizes: Vec<(usize, usize)> = std::iter::once((width, height))
        .chain(overviews.iter().map(|ov| (ov.width, ov.height)))
        .collect();
    let mut all_tile_data: Vec<Vec<Vec<u8>>> = Vec::new();
    let planes: Vec<&[f64]> = bands.iter().map(|b| b.data()).collect();
    all_tile_data.push(bands_to_tiles(&planes, width, height, params)?);
    for (i, ov) in overviews.iter().enumerate() {
        let planes: Vec<&[f64]> = per_band.iter().map(|b| b[i].data.as_slice()).collect();
        all_tile_data.push(bands_to_tiles(&planes, ov.width, ov.height, params)?);
    }
    for tiles in &mut all_tile_data {
        for tile in tiles.iter_mut() {
            *tile = encoded_tile(std::mem::take(tile), samples, params)?;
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
        &BlockByteCounts {
            image: tile_byte_counts,
            mask: None,
        },
    )?)?;
    for tiles in all_tile_data.iter().rev() {
        for tile in tiles {
            writer.write_all(tile)?;
        }
    }

    Ok(())
}

fn level_sizes(width: usize, height: usize, params: &CogParams) -> Vec<(usize, usize)> {
    (0..=params.overview_levels)
        .map(|level| (width.div_ceil(1 << level), height.div_ceil(1 << level)))
        .collect()
}

#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub struct CogTile {
    pub level: usize,
    pub col: usize,
    pub row: usize,
}

pub fn cog_tile_order(width: usize, height: usize, params: &CogParams) -> Vec<CogTile> {
    let (tile_width, tile_height) = (params.tile_width as usize, params.tile_height as usize);
    level_sizes(width, height, params)
        .iter()
        .enumerate()
        .rev()
        .flat_map(|(level, &(level_width, level_height))| {
            (0..level_height.div_ceil(tile_height)).flat_map(move |row| {
                (0..level_width.div_ceil(tile_width)).map(move |col| CogTile { level, col, row })
            })
        })
        .collect()
}

pub fn encoded_tile(raw: Vec<u8>, samples: usize, params: &CogParams) -> Result<Vec<u8>, Error> {
    let sample_bytes = params.format.bytes() as usize;
    let row_bytes = params.tile_width as usize * samples * sample_bytes;
    let predicted = match params.predictor {
        Predictor::None => raw,
        Predictor::Horizontal => differenced_horizontally(raw, row_bytes, samples, sample_bytes),
        Predictor::FloatingPoint => {
            differenced_floating_point(&raw, row_bytes, samples, sample_bytes)
        }
    };
    Ok(match params.compression {
        Compression::None => predicted,
        Compression::Deflate => {
            let mut encoder =
                flate2::write::ZlibEncoder::new(Vec::new(), flate2::Compression::default());
            encoder.write_all(&predicted)?;
            encoder.finish()?
        }
        Compression::Lzw => weezl::encode::Encoder::with_tiff_size_switch(weezl::BitOrder::Msb, 8)
            .encode(&predicted)
            .expect("weezl fails only on a byte above its 8 bit symbol size"),
        Compression::Zstd => ruzstd::encoding::compress_to_vec(
            predicted.as_slice(),
            ruzstd::encoding::CompressionLevel::Fastest,
        ),
    })
}

fn differenced_horizontally(
    mut raw: Vec<u8>,
    row_bytes: usize,
    samples: usize,
    sample_bytes: usize,
) -> Vec<u8> {
    let stride = samples * sample_bytes;
    let sample_at = |row: &[u8], at: usize| {
        let mut bytes = [0u8; 8];
        bytes[..sample_bytes].copy_from_slice(&row[at..at + sample_bytes]);
        u64::from_le_bytes(bytes)
    };
    for row in raw.chunks_exact_mut(row_bytes) {
        for at in (stride..row_bytes).step_by(sample_bytes).rev() {
            let difference = sample_at(row, at).wrapping_sub(sample_at(row, at - stride));
            row[at..at + sample_bytes].copy_from_slice(&difference.to_le_bytes()[..sample_bytes]);
        }
    }
    raw
}

fn differenced_floating_point(
    raw: &[u8],
    row_bytes: usize,
    samples: usize,
    sample_bytes: usize,
) -> Vec<u8> {
    let mut predicted: Vec<u8> = Vec::with_capacity(raw.len());
    for row in raw.chunks_exact(row_bytes) {
        let start = predicted.len();
        // tiff predictor 3 splits a row into byte planes, the most significant byte first
        for byte in (0..sample_bytes).rev() {
            predicted.extend(row.iter().skip(byte).step_by(sample_bytes));
        }
        let planes = &mut predicted[start..];
        for at in (samples..row_bytes).rev() {
            planes[at] = planes[at].wrapping_sub(planes[at - samples]);
        }
    }
    predicted
}

fn block_rows(params: &CogParams, height: usize, block_row: usize) -> usize {
    let tile_height = params.tile_height as usize;
    if params.striped {
        return tile_height.min(height - block_row * tile_height);
    }
    tile_height
}

pub fn write_cog_tiles<W: Write + Seek>(
    width: usize,
    height: usize,
    samples: usize,
    params: &CogParams,
    mut tile_samples: impl FnMut(usize, usize, usize) -> Result<Vec<u8>, Error>,
    writer: &mut W,
) -> Result<(), Error> {
    if params.mask {
        return Err(Error::InvalidInput(
            "write_cog_encoded_tiles writes a mask, write_cog_tiles does not".into(),
        ));
    }
    let sizes = level_sizes(width, height, params);
    let tiles = cog_tile_order(width, height, params)
        .into_iter()
        .map(|tile| {
            let raw = tile_samples(tile.level, tile.col, tile.row)?;
            let rows = block_rows(params, sizes[tile.level].1, tile.row);
            let tile_bytes =
                params.tile_width as usize * rows * samples * params.format.bytes() as usize;
            if raw.len() != tile_bytes {
                return Err(Error::InvalidInput(format!(
                    "tile {},{} of level {} has {} bytes, expected {tile_bytes}",
                    tile.col,
                    tile.row,
                    tile.level,
                    raw.len()
                )));
            }
            Ok(EncodedTile {
                image: encoded_tile(raw, samples, params)?,
                mask: None,
            })
        });
    write_cog_encoded_tiles(width, height, samples, params, tiles, writer)
}

pub struct EncodedTile {
    pub image: Vec<u8>,
    pub mask: Option<Vec<u8>>,
}

pub fn encoded_mask_tile(
    valid: &[bool],
    width: usize,
    tile_col: usize,
    tile_row: usize,
    params: &CogParams,
) -> Result<Vec<u8>, Error> {
    if width == 0 || !valid.len().is_multiple_of(width) {
        return Err(Error::InvalidInput(format!(
            "{} mask cells do not fill rows of {width}",
            valid.len()
        )));
    }
    let height = valid.len() / width;
    let (tile_width, tile_height) = (params.tile_width as usize, params.tile_height as usize);
    let rows = block_rows(params, height, tile_row);
    let row_bytes = tile_width.div_ceil(8);
    let mut packed = vec![0u8; row_bytes * rows];
    for row in 0..rows {
        let y = tile_row * tile_height + row;
        for col in 0..tile_width {
            let x = tile_col * tile_width + col;
            if x < width && y < height && valid[y * width + x] {
                // tiff fill order 1 packs the leftmost pixel into the high bit of each byte
                packed[row * row_bytes + col / 8] |= 0x80 >> (col % 8);
            }
        }
    }
    let mut encoder = flate2::write::ZlibEncoder::new(Vec::new(), flate2::Compression::default());
    encoder.write_all(&packed)?;
    Ok(encoder.finish()?)
}

pub fn write_cog_encoded_tiles<W: Write + Seek>(
    width: usize,
    height: usize,
    samples: usize,
    params: &CogParams,
    tiles: impl IntoIterator<Item = Result<EncodedTile, Error>>,
    writer: &mut W,
) -> Result<(), Error> {
    if samples == 0 || width == 0 || height == 0 {
        return Err(Error::InvalidInput(
            "a cog needs at least one band and one pixel".into(),
        ));
    }
    check_nodata(params.format, params.nodata)?;
    check_palette(params, samples)?;
    check_blocks(width, params)?;
    let geo_tags = geo_key_tags(&declaring_pixel_is_area(&params.geo_keys))?;
    let sizes = level_sizes(width, height, params);
    let header_bytes = 8 + ifd_sizes(&sizes, samples, params, &geo_tags)
        .iter()
        .sum::<usize>();
    writer.seek(SeekFrom::Start(header_bytes as u64))?;
    let order = cog_tile_order(width, height, params);
    let mut tile_byte_counts: Vec<Vec<u32>> = vec![Vec::new(); sizes.len()];
    let mut mask_byte_counts: Vec<Vec<u32>> = vec![Vec::new(); sizes.len()];
    let mut tiles = tiles.into_iter();
    for (written, place) in order.iter().enumerate() {
        let Some(tile) = tiles.next() else {
            return Err(Error::InvalidInput(format!(
                "the cog got {written} of its {} tiles",
                order.len()
            )));
        };
        let tile = tile?;
        writer.write_all(&tile.image)?;
        tile_byte_counts[place.level].push(tile.image.len() as u32);
        match (params.mask, tile.mask) {
            (true, Some(mask)) => {
                writer.write_all(&mask)?;
                mask_byte_counts[place.level].push(mask.len() as u32);
            }
            (false, None) => {}
            (true, None) => {
                return Err(Error::InvalidInput(format!(
                    "tile {},{} of level {} has no mask, and CogParams::mask asks for one",
                    place.col, place.row, place.level
                )));
            }
            (false, Some(_)) => {
                return Err(Error::InvalidInput(format!(
                    "tile {},{} of level {} has a mask, and CogParams::mask is false",
                    place.col, place.row, place.level
                )));
            }
        }
    }
    writer.seek(SeekFrom::Start(0))?;
    writer.write_all(&cog_header(
        &sizes,
        samples,
        params,
        &geo_tags,
        &BlockByteCounts {
            image: tile_byte_counts,
            mask: params.mask.then_some(mask_byte_counts),
        },
    )?)?;
    Ok(())
}

struct BlockByteCounts {
    image: Vec<Vec<u32>>,
    mask: Option<Vec<Vec<u32>>>,
}

// image ifd of each level, then its mask ifd when CogParams::mask is set
fn ifd_sizes(
    sizes: &[(usize, usize)],
    samples: usize,
    params: &CogParams,
    geo_tags: &GeoKeyTags,
) -> Vec<usize> {
    ifd_layouts(sizes, samples, params, geo_tags)
        .iter()
        .flat_map(|layout| {
            let mask = params
                .mask
                .then(|| mask_ifd_bytes(layout.n_tiles, layout.striped));
            std::iter::once(layout.total()).chain(mask)
        })
        .collect()
}

fn ifd_layouts(
    sizes: &[(usize, usize)],
    samples: usize,
    params: &CogParams,
    geo_tags: &GeoKeyTags,
) -> Vec<IfdLayout> {
    let nodata = params.nodata.map(|nodata| nodata.to_string());
    sizes
        .iter()
        .enumerate()
        .map(|(level, &(width, height))| IfdLayout {
            samples,
            n_tiles: width.div_ceil(params.tile_width as usize)
                * height.div_ceil(params.tile_height as usize),
            striped: params.striped,
            predicted: params.predictor != Predictor::None,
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
    byte_counts: &BlockByteCounts,
) -> Result<Vec<u8>, Error> {
    // per-ifd byte footprint decides every offset up front
    let layouts = ifd_layouts(sizes, samples, params, geo_tags);
    let ifd_bytes = ifd_sizes(sizes, samples, params, geo_tags);
    let mut ifd_starts = Vec::with_capacity(ifd_bytes.len());
    let mut at = 8usize;
    for bytes in &ifd_bytes {
        ifd_starts.push(at);
        at += bytes;
    }

    // a viewer reading coarse-to-fine wants the small levels first, and the
    // cog spec requires that order
    let mut tile_offsets: Vec<Vec<u32>> = vec![Vec::new(); sizes.len()];
    let mut mask_offsets: Vec<Vec<u32>> = vec![Vec::new(); sizes.len()];
    for level in (0..sizes.len()).rev() {
        for (index, &count) in byte_counts.image[level].iter().enumerate() {
            tile_offsets[level].push(at as u32);
            at += count as usize;
            if let Some(mask) = &byte_counts.mask {
                mask_offsets[level].push(at as u32);
                at += mask[level][index] as usize;
            }
        }
    }
    if at > u32::MAX as usize {
        return Err(Error::InvalidInput(
            "image too large for a classic tiff, offsets are 32-bit".into(),
        ));
    }

    let ifds_per_level = if byte_counts.mask.is_some() { 2 } else { 1 };
    let next_ifd_offset = |ifd: usize| ifd_starts.get(ifd + 1).map_or(0, |&start| start as u32);
    let mut header = Vec::new();
    header.extend_from_slice(b"II");
    push_u16(&mut header, 42);
    push_u32(&mut header, 8);
    for (level, &(width, height)) in sizes.iter().enumerate() {
        let factor = f64::from(1u32 << level);
        let image_ifd = level * ifds_per_level;
        let ifd = build_ifd(&IfdArgs {
            base: ifd_starts[image_ifd] as u32,
            width: width as u32,
            height: height as u32,
            layout: &layouts[level],
            pixel_width: params.pixel_width * factor,
            pixel_height: params.pixel_height * factor,
            params,
            geo_tags,
            tile_offsets: &tile_offsets[level],
            tile_byte_counts: &byte_counts.image[level],
            next_ifd_offset: next_ifd_offset(image_ifd),
        });
        debug_assert_eq!(ifd.len(), ifd_bytes[image_ifd]);
        header.extend_from_slice(&ifd);
        if let Some(mask) = &byte_counts.mask {
            let mask_ifd = build_mask_ifd(&MaskIfdArgs {
                base: ifd_starts[image_ifd + 1] as u32,
                width: width as u32,
                height: height as u32,
                overview: level > 0,
                params,
                tile_offsets: &mask_offsets[level],
                tile_byte_counts: &mask[level],
                next_ifd_offset: next_ifd_offset(image_ifd + 1),
            });
            debug_assert_eq!(mask_ifd.len(), ifd_bytes[image_ifd + 1]);
            header.extend_from_slice(&mask_ifd);
        }
    }
    Ok(header)
}

fn mask_ifd_entries(striped: bool) -> usize {
    if striped { 12 } else { 13 }
}

fn mask_ifd_bytes(n_tiles: usize, striped: bool) -> usize {
    let arrays = if n_tiles > 1 { n_tiles * 8 } else { 0 };
    2 + mask_ifd_entries(striped) * 12 + 4 + arrays
}

struct MaskIfdArgs<'a> {
    base: u32,
    width: u32,
    height: u32,
    overview: bool,
    params: &'a CogParams,
    tile_offsets: &'a [u32],
    tile_byte_counts: &'a [u32],
    next_ifd_offset: u32,
}

fn build_mask_ifd(args: &MaskIfdArgs<'_>) -> Vec<u8> {
    let striped = args.params.striped;
    let n_tiles = args.tile_offsets.len();
    let arrays_off = args.base + (2 + mask_ifd_entries(striped) * 12 + 4) as u32;
    let (offsets_value, byte_counts_value) = if n_tiles == 1 {
        (args.tile_offsets[0], args.tile_byte_counts[0])
    } else {
        (arrays_off, arrays_off + n_tiles as u32 * 4)
    };
    let mut buf = Vec::with_capacity(mask_ifd_bytes(n_tiles, striped));
    push_u16(&mut buf, mask_ifd_entries(striped) as u16);
    // tiff NewSubfileType 4 marks a transparency mask, and 1 adds reduced resolution
    push_entry(&mut buf, 254, 4, 1, if args.overview { 5 } else { 4 });
    push_entry(&mut buf, 256, 3, 1, args.width);
    push_entry(&mut buf, 257, 3, 1, args.height);
    push_entry(&mut buf, 258, 3, 1, 1);
    // tiff compression 8 is zlib deflate, which gdal CreateMaskBand writes
    push_entry(&mut buf, 259, 3, 1, 8);
    // tiff PhotometricInterpretation 4 is a transparency mask
    push_entry(&mut buf, 262, 3, 1, 4);
    if striped {
        push_entry(&mut buf, 273, 4, n_tiles as u32, offsets_value);
    }
    push_entry(&mut buf, 277, 3, 1, 1);
    if striped {
        push_entry(&mut buf, 278, 4, 1, args.params.tile_height);
        push_entry(&mut buf, 279, 4, n_tiles as u32, byte_counts_value);
    }
    push_entry(&mut buf, 284, 3, 1, 1);
    if !striped {
        push_entry(&mut buf, 322, 3, 1, args.params.tile_width);
        push_entry(&mut buf, 323, 3, 1, args.params.tile_height);
        push_entry(&mut buf, 324, 4, n_tiles as u32, offsets_value);
        push_entry(&mut buf, 325, 4, n_tiles as u32, byte_counts_value);
    }
    push_entry(&mut buf, 339, 3, 1, 1);
    push_u32(&mut buf, args.next_ifd_offset);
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

    let columns = raster.width().saturating_sub(x_start).min(tile_width);
    for ty in 0..tile_height.min(raster.height().saturating_sub(y_start)) {
        let src = (y_start + ty) * raster.width() + x_start;
        tile[ty * tile_width..ty * tile_width + columns]
            .copy_from_slice(&raster.data()[src..src + columns]);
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
    let params = CogParams {
        tile_width: tile_w as u32,
        tile_height: tile_h as u32,
        nodata: None,
        ..CogParams::default()
    };
    bands_to_tiles(&[data], width, height, &params).expect("a float format takes any sample")
}

fn check_blocks(width: usize, params: &CogParams) -> Result<(), Error> {
    if params.striped && (params.tile_width as usize != width || params.overview_levels > 0) {
        return Err(Error::InvalidInput(format!(
            "strips are as wide as the image, {width} pixels, and carry no overviews, \
             these params ask for {} pixels and {} overview levels",
            params.tile_width, params.overview_levels
        )));
    }
    if params.predictor != Predictor::None && params.compression == Compression::None {
        return Err(Error::InvalidInput(
            "a predictor only applies to compressed blocks".into(),
        ));
    }
    // libtiff PredictorSetup takes horizontal differencing on samples of up to 64 bits
    if params.predictor == Predictor::Horizontal && params.format.bits() > 64 {
        return Err(Error::InvalidInput(format!(
            "the horizontal predictor takes samples of 8 to 64 bits, not {}",
            params.format.name()
        )));
    }
    if params.predictor == Predictor::FloatingPoint && !params.format.is_float() {
        return Err(Error::InvalidInput(format!(
            "the floating point predictor takes f32 or f64 samples, not {}",
            params.format.name()
        )));
    }
    Ok(())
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

fn absent_bytes<T: Sample>(nodata: Option<Nodata>) -> Result<Vec<u8>, Error> {
    let absent = sample_nodata::<T>(nodata)?.map_or(T::ABSENT_WITHOUT_NODATA, T::of_nodata);
    let mut bytes = Vec::new();
    absent.push_le(&mut bytes);
    Ok(bytes)
}

fn absent_sample(format: SampleFormat, nodata: Option<Nodata>) -> Result<Vec<u8>, Error> {
    match format {
        SampleFormat::U8 => absent_bytes::<u8>(nodata),
        SampleFormat::I8 => absent_bytes::<i8>(nodata),
        SampleFormat::U16 => absent_bytes::<u16>(nodata),
        SampleFormat::I16 => absent_bytes::<i16>(nodata),
        SampleFormat::U32 => absent_bytes::<u32>(nodata),
        SampleFormat::I32 => absent_bytes::<i32>(nodata),
        SampleFormat::F32 => absent_bytes::<f32>(nodata),
        SampleFormat::F64 => absent_bytes::<f64>(nodata),
        SampleFormat::I64 => absent_bytes::<i64>(nodata),
        SampleFormat::U64 => absent_bytes::<u64>(nodata),
        SampleFormat::CI16 => absent_bytes::<Complex<i16>>(nodata),
        SampleFormat::CI32 => absent_bytes::<Complex<i32>>(nodata),
        SampleFormat::CF32 => absent_bytes::<Complex<f32>>(nodata),
        SampleFormat::CF64 => absent_bytes::<Complex<f64>>(nodata),
    }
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
        if !params.format.is_float() && band.declared_nodata() != params.nodata {
            return Err(Error::InvalidInput(format!(
                "band nodata {:?} differs from CogParams::nodata {:?}",
                band.declared_nodata(),
                params.nodata
            )));
        }
    }
    let absent = absent_sample(params.format, params.nodata)?;
    let (tile_width, tile_height) = (params.tile_width as usize, params.tile_height as usize);
    let rows = block_rows(params, height, tile_row);
    let pixel_bytes = absent.len() * bands.len();
    let mut tile = absent.repeat(tile_width * rows * bands.len());
    let first_col = tile_col * tile_width;
    let columns = width.saturating_sub(first_col).min(tile_width);
    let inside_rows = rows.min(height.saturating_sub(tile_row * tile_height));
    for (band_index, band) in bands.iter().enumerate() {
        let offset = band_index * absent.len();
        for y in 0..inside_rows {
            let start = (tile_row * tile_height + y) * width + first_col;
            let samples = start..start + columns;
            let out = &mut tile[y * tile_width * pixel_bytes..][..columns * pixel_bytes];
            match band {
                TypedBand::U8 { samples: grid, .. } => {
                    interleave(&grid.values()[samples], out, pixel_bytes, offset)
                }
                TypedBand::I8 { samples: grid, .. } => {
                    interleave(&grid.values()[samples], out, pixel_bytes, offset)
                }
                TypedBand::U16 { samples: grid, .. } => {
                    interleave(&grid.values()[samples], out, pixel_bytes, offset)
                }
                TypedBand::I16 { samples: grid, .. } => {
                    interleave(&grid.values()[samples], out, pixel_bytes, offset)
                }
                TypedBand::U32 { samples: grid, .. } => {
                    interleave(&grid.values()[samples], out, pixel_bytes, offset)
                }
                TypedBand::I32 { samples: grid, .. } => {
                    interleave(&grid.values()[samples], out, pixel_bytes, offset)
                }
                TypedBand::I64 { samples: grid, .. } => {
                    interleave(&grid.values()[samples], out, pixel_bytes, offset)
                }
                TypedBand::U64 { samples: grid, .. } => {
                    interleave(&grid.values()[samples], out, pixel_bytes, offset)
                }
                TypedBand::CI16 { samples: grid, .. } => {
                    interleave(&grid.values()[samples], out, pixel_bytes, offset)
                }
                TypedBand::CI32 { samples: grid, .. } => {
                    interleave(&grid.values()[samples], out, pixel_bytes, offset)
                }
                TypedBand::CF32 { samples: grid, .. } => {
                    interleave(&grid.values()[samples], out, pixel_bytes, offset)
                }
                TypedBand::CF64 { samples: grid, .. } => {
                    interleave(&grid.values()[samples], out, pixel_bytes, offset)
                }
                TypedBand::F32(grid) => {
                    let values = &grid.values()[samples];
                    interleave(values, out, pixel_bytes, offset);
                    blank_absent(values, out, pixel_bytes, offset, &absent, |value| {
                        value.is_nan()
                    });
                }
                TypedBand::F64(raster) => {
                    let values = &raster.data()[samples];
                    interleave(values, out, pixel_bytes, offset);
                    blank_absent(values, out, pixel_bytes, offset, &absent, |value| {
                        raster.is_nodata(value)
                    });
                }
            }
        }
    }
    Ok(tile)
}

trait LittleEndian: Copy {
    const BYTES: usize;

    fn write_le(self, out: &mut [u8]);
}

macro_rules! impl_little_endian {
    ($($sample:ty),*) => {$(
        impl LittleEndian for $sample {
            const BYTES: usize = size_of::<$sample>();

            fn write_le(self, out: &mut [u8]) {
                out.copy_from_slice(&self.to_le_bytes());
            }
        }
    )*};
}

impl_little_endian!(u8, i8, u16, i16, u32, i32, f32, f64, i64, u64);

impl<T: LittleEndian> LittleEndian for Complex<T> {
    const BYTES: usize = 2 * T::BYTES;

    fn write_le(self, out: &mut [u8]) {
        let (real, imaginary) = out.split_at_mut(T::BYTES);
        self.real.write_le(real);
        self.imaginary.write_le(imaginary);
    }
}

fn interleave<T: LittleEndian>(values: &[T], out: &mut [u8], pixel_bytes: usize, offset: usize) {
    for (pixel, &value) in out.chunks_exact_mut(pixel_bytes).zip(values) {
        value.write_le(&mut pixel[offset..offset + T::BYTES]);
    }
}

fn blank_absent<T: LittleEndian>(
    values: &[T],
    out: &mut [u8],
    pixel_bytes: usize,
    offset: usize,
    absent: &[u8],
    is_absent: impl Fn(T) -> bool,
) {
    for (pixel, &value) in out.chunks_exact_mut(pixel_bytes).zip(values) {
        if is_absent(value) {
            pixel[offset..offset + absent.len()].copy_from_slice(absent);
        }
    }
}

fn bands_to_tiles(
    planes: &[&[f64]],
    width: usize,
    height: usize,
    params: &CogParams,
) -> Result<Vec<Vec<u8>>, Error> {
    let (tile_w, tile_h) = (params.tile_width as usize, params.tile_height as usize);
    let (format, nodata) = (params.format, params.nodata);
    let integer = format.integer_range().is_some();
    let padding = absent_sample(format, nodata)?;
    let declared = nodata.and_then(Nodata::f64);
    let tiles_across = width.div_ceil(tile_w);
    let tiles_down = height.div_ceil(tile_h);
    let mut tiles = Vec::with_capacity(tiles_across * tiles_down);
    let sample_bytes = format.bytes() as usize;

    for tr in 0..tiles_down {
        for tc in 0..tiles_across {
            let rows = block_rows(params, height, tr);
            let mut tile_data = Vec::with_capacity(tile_w * rows * planes.len() * sample_bytes);
            for ty in 0..rows {
                let src_y = tr * tile_h + ty;
                for tx in 0..tile_w {
                    let src_x = tc * tile_w + tx;
                    let inside = src_x < width && src_y < height;
                    for plane in planes {
                        if !inside {
                            tile_data.extend_from_slice(&padding);
                            continue;
                        }
                        let mut val = plane[src_y * width + src_x];
                        if val.is_nan() {
                            match declared {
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
                        format.encode(val, &mut tile_data)?;
                    }
                }
            }
            tiles.push(tile_data);
        }
    }

    Ok(tiles)
}

/// entries every tiled level carries: 256, 257, 258, 259, 262, 277, 322,
/// 323, 324, 325, 339, 33550, 33922, 34735. strips swap the four tile tags
/// for 273, 278 and 279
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

struct IfdLayout {
    samples: usize,
    n_tiles: usize,
    striped: bool,
    predicted: bool,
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
        BASE_IFD_ENTRIES - usize::from(self.striped)
            + usize::from(self.predicted)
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
    push_entry(&mut buf, 259, 3, 1, args.params.compression.tag_value());
    // tiff PhotometricInterpretation 3 is palette colour, 1 is min-is-black
    let photometric = if layout.color_map_shorts > 0 { 3 } else { 1 };
    push_entry(&mut buf, 262, 3, 1, photometric);
    let (offsets_value, byte_counts_value) = if n_tiles == 1 {
        (args.tile_offsets[0], args.tile_byte_counts[0])
    } else {
        (arrays_off, arrays_off + n_tiles as u32 * 4)
    };
    if layout.striped {
        push_entry(&mut buf, 273, 4, n_tiles as u32, offsets_value);
    }
    push_entry(&mut buf, 277, 3, 1, samples as u32);
    if layout.striped {
        push_entry(&mut buf, 278, 4, 1, args.params.tile_height);
        push_entry(&mut buf, 279, 4, n_tiles as u32, byte_counts_value);
    }
    if samples > 1 {
        push_entry(&mut buf, 284, 3, 1, 1);
    }
    if layout.predicted {
        push_entry(&mut buf, 317, 3, 1, args.params.predictor.tag_value());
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
    if !layout.striped {
        push_entry(&mut buf, 322, 3, 1, args.params.tile_width);
        push_entry(&mut buf, 323, 3, 1, args.params.tile_height);
        push_entry(&mut buf, 324, 4, n_tiles as u32, offsets_value);
        push_entry(&mut buf, 325, 4, n_tiles as u32, byte_counts_value);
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
    fn read_range(&self, offset: u64, len: u64) -> Result<Vec<u8>, Error> {
        Ok(geotiff_reader::RangeRead::read_range(self, offset, len)?)
    }
}

impl RangeRead for &[u8] {
    fn read_range(&self, offset: u64, len: u64) -> Result<Vec<u8>, Error> {
        Ok(geotiff_reader::RangeRead::read_range(self, offset, len)?)
    }
}

struct Transport<R>(R);

fn transport_error(error: Error) -> geotiff_reader::Error {
    match error {
        Error::Format(message) => geotiff_reader::Error::Format(message),
        Error::InvalidInput(message) => geotiff_reader::Error::InvalidInput(message),
        Error::Io(error) => geotiff_reader::Error::Io(error),
        other => geotiff_reader::Error::Format(other.to_string()),
    }
}

impl<R: RangeRead> geotiff_reader::RangeRead for Transport<R> {
    fn read_range(&self, offset: u64, len: u64) -> Result<Vec<u8>, geotiff_reader::Error> {
        self.0.read_range(offset, len).map_err(transport_error)
    }

    fn read_ranges(&self, ranges: &[(u64, u64)]) -> Result<Vec<Vec<u8>>, geotiff_reader::Error> {
        self.0.read_ranges(ranges).map_err(transport_error)
    }
}

pub struct CogReader<R: RangeRead> {
    reader: geotiff_reader::CogReader<Transport<R>>,
}

fn blank_declared_nodata<T: F64Sample>(values: &mut [T], nodata: Option<Nodata>, nan: T) {
    let Some(nodata) = nodata.and_then(Nodata::f64) else {
        return;
    };
    for value in values {
        let wide = value.to_f64();
        if wide == nodata || (nodata.is_nan() && wide.is_nan()) {
            *value = nan;
        }
    }
}

fn typed_band(
    samples: TypedSamples,
    width: usize,
    height: usize,
    cell_size: f64,
    nodata: Option<Nodata>,
) -> Result<TypedBand, Error> {
    Ok(match samples {
        TypedSamples::U8 { values, nodata } => TypedBand::U8 {
            samples: SampleGrid::new(width, height, cell_size, values)?,
            nodata,
        },
        TypedSamples::I8 { values, nodata } => TypedBand::I8 {
            samples: SampleGrid::new(width, height, cell_size, values)?,
            nodata,
        },
        TypedSamples::U16 { values, nodata } => TypedBand::U16 {
            samples: SampleGrid::new(width, height, cell_size, values)?,
            nodata,
        },
        TypedSamples::I16 { values, nodata } => TypedBand::I16 {
            samples: SampleGrid::new(width, height, cell_size, values)?,
            nodata,
        },
        TypedSamples::U32 { values, nodata } => TypedBand::U32 {
            samples: SampleGrid::new(width, height, cell_size, values)?,
            nodata,
        },
        TypedSamples::I32 { values, nodata } => TypedBand::I32 {
            samples: SampleGrid::new(width, height, cell_size, values)?,
            nodata,
        },
        TypedSamples::I64 { values, nodata } => TypedBand::I64 {
            samples: SampleGrid::new(width, height, cell_size, values)?,
            nodata,
        },
        TypedSamples::U64 { values, nodata } => TypedBand::U64 {
            samples: SampleGrid::new(width, height, cell_size, values)?,
            nodata,
        },
        TypedSamples::CI16 { values, nodata } => TypedBand::CI16 {
            samples: SampleGrid::new(width, height, cell_size, values)?,
            nodata,
        },
        TypedSamples::CI32 { values, nodata } => TypedBand::CI32 {
            samples: SampleGrid::new(width, height, cell_size, values)?,
            nodata,
        },
        TypedSamples::CF32 { values, nodata } => TypedBand::CF32 {
            samples: SampleGrid::new(width, height, cell_size, values)?,
            nodata,
        },
        TypedSamples::CF64 { values, nodata } => TypedBand::CF64 {
            samples: SampleGrid::new(width, height, cell_size, values)?,
            nodata,
        },
        TypedSamples::F32(mut values) => {
            blank_declared_nodata(&mut values, nodata, f32::NAN);
            TypedBand::F32(SampleGrid::new(width, height, cell_size, values)?)
        }
        TypedSamples::F64(mut values) => {
            blank_declared_nodata(&mut values, nodata, f64::NAN);
            TypedBand::F64(Raster::from_vec(
                width,
                height,
                values,
                cell_size,
                f64::NAN,
            )?)
        }
    })
}

impl<R: RangeRead> CogReader<R> {
    pub fn open(source: R) -> Result<Self, Error> {
        Ok(CogReader {
            reader: geotiff_reader::CogReader::open(Transport(source))?,
        })
    }

    pub fn levels(&self) -> &[CogLevel] {
        self.reader.levels()
    }

    pub fn meta(&self) -> Result<&GeoTiffMetadata, Error> {
        Ok(self.reader.meta()?)
    }

    pub fn with_geotransform(self, geotransform: [f64; 6]) -> Self {
        CogReader {
            reader: self.reader.with_geotransform(geotransform),
        }
    }

    pub fn with_overview_file(self, overviews: R) -> Result<Self, Error> {
        Ok(CogReader {
            reader: self.reader.with_overview_file(Transport(overviews))?,
        })
    }

    pub fn with_mask_file(self, masks: R) -> Result<Self, Error> {
        Ok(CogReader {
            reader: self.reader.with_mask_file(Transport(masks))?,
        })
    }

    pub fn georeferencing(&self) -> &Georeferencing {
        self.reader.georeferencing()
    }

    pub fn geo_keys(&self) -> &GeoKeyDirectory {
        self.reader.geo_keys()
    }

    pub fn rpc_coefficients(&self) -> Result<Option<RpcCoefficients>, Error> {
        Ok(self.reader.rpc_coefficients()?)
    }

    pub fn select_level(&self, target_pixel_width: f64) -> usize {
        self.reader.select_level(target_pixel_width)
    }

    pub fn read_window(
        &self,
        level: usize,
        col0: usize,
        row0: usize,
        cols: usize,
        rows: usize,
    ) -> Result<Raster, Error> {
        let values = self.reader.read_window(level, col0, row0, cols, rows)?;
        let cell_size = self.reader.levels()[level].pixel_width;
        Raster::from_vec(cols, rows, values, cell_size, f64::NAN)
    }

    pub fn read_window_bands(
        &self,
        level: usize,
        col0: usize,
        row0: usize,
        cols: usize,
        rows: usize,
    ) -> Result<BandedRaster, Error> {
        let planes = self
            .reader
            .read_window_bands(level, col0, row0, cols, rows)?;
        let cell_size = self.reader.levels()[level].pixel_width;
        let bands = planes
            .into_iter()
            .map(|plane| Raster::from_vec(cols, rows, plane, cell_size, f64::NAN))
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
        let bands = self
            .reader
            .read_window_typed(level, col0, row0, cols, rows)?;
        let layout = &self.reader.levels()[level];
        bands
            .into_iter()
            .map(|samples| typed_band(samples, cols, rows, layout.pixel_width, layout.nodata()))
            .collect()
    }

    pub fn read_window_masked(
        &self,
        level: usize,
        col0: usize,
        row0: usize,
        cols: usize,
        rows: usize,
    ) -> Result<MaskedBands, Error> {
        let read = self
            .reader
            .read_window_masked(level, col0, row0, cols, rows)?;
        let layout = &self.reader.levels()[level];
        let bands = read
            .bands
            .into_iter()
            .map(|samples| typed_band(samples, cols, rows, layout.pixel_width, layout.nodata()))
            .collect::<Result<_, _>>()?;
        Ok(MaskedBands {
            bands,
            valid: read.valid,
        })
    }
}

pub struct MaskedBands {
    pub bands: Vec<TypedBand>,
    pub valid: Vec<bool>,
}

#[cfg(test)]
mod tests {
    use super::*;
    use geotiff_reader::Sample;
    use std::cell::Cell;
    use std::io;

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
            compression: Compression::None,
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
            compression: Compression::None,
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
            compression: Compression::Deflate,
            nodata: Some(Nodata::F64(0.0)),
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
                let tiles = bands_to_tiles(&planes, level_width, level_height, &params)?;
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
        fetched: &'a Cell<usize>,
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
            compression: Compression::None,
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
        assert_eq!(reader.meta().unwrap().geo_keys.epsg(), Some(32632));
        assert!((reader.meta().unwrap().origin_x - 10.0).abs() < 1e-12);
        assert!((reader.meta().unwrap().pixel_width - 0.5).abs() < 1e-12);

        let (_, bytes) = write_test_cog(20, 20, 0, GeoKeyDirectory::geographic(4326));
        let reader = CogReader::open(bytes.as_slice()).unwrap();
        assert_eq!(reader.meta().unwrap().geo_keys.epsg(), Some(4326));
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
            reader.meta().unwrap().geo_keys,
            crate::geotiff::user_defined_lcc_keys()
        );
        assert_eq!(reader.meta().unwrap().geo_keys.epsg(), None);
        let window = reader.read_window(2, 0, 0, 10, 10).unwrap();
        assert_eq!(window.width(), 10);

        let copied = CogParams {
            geo_keys: reader.meta().unwrap().geo_keys.clone(),
            ..params
        };
        let mut copy = io::Cursor::new(Vec::new());
        write_cog(&raster, &copied, &mut copy).unwrap();
        assert_eq!(copy.into_inner(), first, "a copy carries the same keys");
    }

    #[test]
    fn a_cog_without_a_crs_gets_no_geo_keys() {
        let params = CogParams {
            geo_keys: GeoKeyDirectory::default(),
            ..CogParams::default()
        };
        let mut bytes = io::Cursor::new(Vec::new());
        write_cog(&test_raster(16, 16), &params, &mut bytes).unwrap();
        let reader = CogReader::open(bytes.get_ref().as_slice()).unwrap();
        assert!(reader.geo_keys().keys.is_empty());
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
            reader.meta().unwrap().geo_keys,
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
        let fetched = Cell::new(0);
        let reader = CogReader::open(RecordingReader {
            data: &bytes,
            fetched: &fetched,
        })
        .unwrap();
        let window = reader.read_window(0, 100, 100, 16, 16).unwrap();
        assert!(!window.data()[0].is_nan());
        let fetched = fetched.get();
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
        params.compression = Compression::Deflate;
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

    fn banded_params(compression: Compression) -> CogParams {
        CogParams {
            tile_width: 16,
            tile_height: 16,
            overview_levels: 1,
            geo_keys: GeoKeyDirectory::geographic(4326),
            origin_x: 10.0,
            origin_y: 50.0,
            pixel_width: 0.5,
            pixel_height: 0.5,
            compression,
            ..CogParams::default()
        }
    }

    fn write_test_cog_bands(bands: &BandedRaster, compression: Compression) -> Vec<u8> {
        let mut buf = io::Cursor::new(Vec::new());
        write_cog_bands(bands, &banded_params(compression), &mut buf).unwrap();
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
            for compression in [Compression::None, Compression::Deflate] {
                let bands = test_bands(40, 30, count);
                let bytes = write_test_cog_bands(&bands, compression);
                let reader = CogReader::open(bytes.as_slice()).unwrap();
                assert_eq!(reader.levels().len(), 2);
                assert_eq!(reader.levels()[0].samples, count);

                let base = reader.read_window_bands(0, 0, 0, 40, 30).unwrap();
                assert_eq!(base.band_count(), count);
                for b in 0..count {
                    assert_close(
                        base.band(b).unwrap().data(),
                        bands.band(b).unwrap().data(),
                        &format!("band {b} of {count}, {compression:?}"),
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
        let bytes = write_test_cog_bands(&bands, Compression::Deflate);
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
        let bytes = write_test_cog_bands(&test_bands(20, 20, 3), Compression::None);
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
        write_cog_bands(&one, &banded_params(Compression::None), &mut via_bands).unwrap();
        let mut via_plain = io::Cursor::new(Vec::new());
        write_cog(&raster, &banded_params(Compression::None), &mut via_plain).unwrap();
        assert_eq!(via_bands.into_inner(), via_plain.into_inner());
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
            nodata: nodata.map(Nodata::F64),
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
        let bytes = write_test_cog_bands(&bands, Compression::None);
        let ifd = &ifd_chain(&bytes)[0];

        assert_eq!(ifd.value(277), Some(3), "SamplesPerPixel");
        // libtiff wants colour channels plus extra samples to reach
        // SamplesPerPixel, and min-is-black contributes one
        let (ty, count, value) = ifd.entry(338).expect("ExtraSamples");
        assert_eq!((ty, count), (3, 2));
        assert_eq!(value, 0, "both extra bands are unspecified data");
    }

    fn write_cog_as(raster: &Raster, format: SampleFormat, nodata: Option<f64>) -> Vec<u8> {
        let nodata = nodata.map(Nodata::F64);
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
        format
            .integer_range()
            .map_or(f64::NAN, |range| *range.end() as f64)
    }

    #[test]
    fn every_format_declares_its_bits_and_sample_format() {
        let raster = integer_raster(40, 40, 0.0, 100.0);
        for format in SampleFormat::ALL
            .into_iter()
            .filter(|format| format.fits_f64())
        {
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

        for format in SampleFormat::ALL
            .into_iter()
            .filter(|format| format.fits_f64())
        {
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
                nodata: Some(Nodata::F64(bad)),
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
            nodata: Some(Nodata::F64(0.1)),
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

    struct NoEmptyRanges<'a>(&'a [u8]);

    impl RangeRead for NoEmptyRanges<'_> {
        fn read_range(&self, offset: u64, len: u64) -> Result<Vec<u8>, Error> {
            assert_ne!(len, 0, "empty range at {offset}");
            self.0.read_range(offset, len)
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

    #[test]
    fn deflate_tiles_are_smaller_and_still_read_back() {
        let raster = test_raster(64, 64);
        let plain = write_cog_with(&raster, Some(-9999.0));
        let params = CogParams {
            tile_width: 16,
            tile_height: 16,
            overview_levels: 1,
            geo_keys: GeoKeyDirectory::geographic(4326),
            compression: Compression::Deflate,
            nodata: Some(Nodata::F64(-9999.0)),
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
        nodata: Option<Nodata>,
        band: impl Fn(SampleGrid<T>, Option<T::Nodata>) -> TypedBand,
    ) -> TypedBand {
        let nodata = nodata.and_then(T::nodata);
        let values = (0..width * height)
            .map(|index| match nodata {
                Some(sentinel) if index % 7 == 3 => T::of_nodata(sentinel),
                _ => {
                    let halves = [splitmix(seed, index), splitmix(seed + 1000, index)];
                    T::from_le_slice(&halves.concat())
                }
            })
            .collect();
        band(SampleGrid::new(width, height, 1.0, values).unwrap(), nodata)
    }

    fn float_values<T: F64Sample>(count: usize, seed: u64, nan: T) -> Vec<T> {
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
        nodata: Option<Nodata>,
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
            SampleFormat::I64 => integer_band(size, seed, nodata, |samples, nodata| {
                TypedBand::I64 { samples, nodata }
            }),
            SampleFormat::U64 => integer_band(size, seed, nodata, |samples, nodata| {
                TypedBand::U64 { samples, nodata }
            }),
            SampleFormat::CI16 => integer_band(size, seed, nodata, |samples, nodata| {
                TypedBand::CI16 { samples, nodata }
            }),
            SampleFormat::CI32 => integer_band(size, seed, nodata, |samples, nodata| {
                TypedBand::CI32 { samples, nodata }
            }),
            SampleFormat::CF32 => integer_band(size, seed, nodata, |samples, nodata| {
                TypedBand::CF32 { samples, nodata }
            }),
            SampleFormat::CF64 => integer_band(size, seed, nodata, |samples, nodata| {
                TypedBand::CF64 { samples, nodata }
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

    fn declared_nodata(format: SampleFormat, declared: bool) -> Option<Nodata> {
        declared.then(|| match format.integer_range() {
            Some(range) => Nodata::parse(format, &range.end().to_string()).unwrap(),
            None => Nodata::F64(-9999.0),
        })
    }

    fn assert_same_samples(got: &TypedBand, want: &TypedBand, what: &str) {
        assert_eq!(got.format(), want.format(), "{what}: format");
        assert_eq!(
            (got.width(), got.height()),
            (want.width(), want.height()),
            "{what}: size"
        );
        assert_eq!(
            got.declared_nodata(),
            want.declared_nodata(),
            "{what}: nodata"
        );
        let float = want.format().is_float();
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

    fn encodings(format: SampleFormat) -> Vec<(Compression, Predictor)> {
        let mut encodings = vec![
            (Compression::None, Predictor::None),
            (Compression::Deflate, Predictor::None),
            (Compression::Lzw, Predictor::None),
            (Compression::Zstd, Predictor::None),
        ];
        if format.bits() <= 64 {
            encodings.push((Compression::Deflate, Predictor::Horizontal));
            encodings.push((Compression::Lzw, Predictor::Horizontal));
            encodings.push((Compression::Zstd, Predictor::Horizontal));
        }
        if format.is_float() {
            encodings.push((Compression::Lzw, Predictor::FloatingPoint));
            encodings.push((Compression::Zstd, Predictor::FloatingPoint));
        }
        encodings
    }

    fn written_tiles(
        width: usize,
        height: usize,
        params: &CogParams,
        levels: &[Vec<TypedBand>],
    ) -> Vec<u8> {
        let mut file = io::Cursor::new(Vec::new());
        write_cog_tiles(
            width,
            height,
            levels[0].len(),
            params,
            |level, tile_col, tile_row| {
                typed_tile_bytes(&levels[level], tile_col, tile_row, params)
            },
            &mut file,
        )
        .unwrap();
        file.into_inner()
    }

    fn assert_reads_back(bytes: &[u8], levels: &[Vec<TypedBand>], what: &str) {
        let reader = CogReader::open(bytes).unwrap();
        assert_eq!(reader.levels().len(), levels.len(), "{what}");
        for (level, bands) in levels.iter().enumerate() {
            let read = reader
                .read_window_typed(level, 0, 0, bands[0].width(), bands[0].height())
                .unwrap();
            assert_eq!(read.len(), bands.len(), "{what}");
            for (band, (got, want)) in read.iter().zip(bands).enumerate() {
                assert_same_samples(got, want, &format!("{what} level {level} band {band}"));
            }
        }
    }

    #[test]
    fn every_format_round_trips_through_write_cog_tiles_and_read_window_typed() {
        let (width, height) = (37usize, 21usize);
        for format in SampleFormat::ALL {
            for declared in [false, true] {
                for (compression, predictor) in encodings(format) {
                    let what = format!(
                        "{} nodata {declared} {compression:?} {predictor:?}",
                        format.name()
                    );
                    let params = CogParams {
                        tile_width: 16,
                        tile_height: 16,
                        overview_levels: 1,
                        compression,
                        predictor,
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
                    let bytes = written_tiles(width, height, &params, &levels);
                    let base = &ifd_chain(&bytes)[0];
                    assert_eq!(base.value(259), Some(compression.tag_value()), "{what}");
                    assert_eq!(
                        base.value(317).unwrap_or(1),
                        predictor.tag_value(),
                        "{what}"
                    );
                    assert_reads_back(&bytes, &levels, &what);
                }
            }
        }
    }

    #[test]
    fn strips_round_trip_with_a_short_last_strip() {
        let (width, height) = (37usize, 21usize);
        for format in SampleFormat::ALL {
            for (compression, predictor) in encodings(format) {
                for samples in [1, 3] {
                    let what = format!(
                        "{} {samples} bands {compression:?} {predictor:?}",
                        format.name()
                    );
                    let params = CogParams {
                        tile_width: width as u32,
                        tile_height: 5,
                        overview_levels: 0,
                        striped: true,
                        compression,
                        predictor,
                        nodata: declared_nodata(format, true),
                        format,
                        ..CogParams::default()
                    };
                    let bands: Vec<TypedBand> = (0..samples)
                        .map(|band| {
                            pattern_band(format, (width, height), band as u64, params.nodata)
                        })
                        .collect();
                    let levels = [bands];
                    let bytes = written_tiles(width, height, &params, &levels);
                    let ifd = &ifd_chain(&bytes)[0];
                    assert_eq!(ifd.entry(273).map(|(_, count, _)| count), Some(5), "{what}");
                    assert_eq!(ifd.value(278), Some(5), "{what}");
                    assert_eq!(ifd.entry(322), None, "{what}");
                    assert_reads_back(&bytes, &levels, &what);
                    if compression == Compression::None {
                        let (_, _, counts_at) = ifd.entry(279).unwrap();
                        let last_strip_bytes = u32_at(&bytes, counts_at as usize + 4 * 4);
                        let row_bytes = width * samples * format.bytes() as usize;
                        assert_eq!(last_strip_bytes as usize, row_bytes, "{what}");
                    }
                }
            }
        }
    }

    #[test]
    fn masked_tiles_and_strips_read_back_with_their_mask() {
        let (width, height) = (37usize, 21usize);
        let opaque = |col: usize, row: usize| !(col * 3 + row).is_multiple_of(4);
        for striped in [false, true] {
            let what = format!("striped {striped}");
            let params = CogParams {
                tile_width: if striped { width as u32 } else { 16 },
                tile_height: if striped { 5 } else { 16 },
                overview_levels: if striped { 0 } else { 1 },
                striped,
                compression: Compression::Deflate,
                nodata: None,
                format: SampleFormat::U8,
                mask: true,
                ..CogParams::default()
            };
            let sizes = level_sizes(width, height, &params);
            let levels: Vec<(Vec<TypedBand>, Vec<bool>)> = sizes
                .iter()
                .enumerate()
                .map(|(level, &size)| {
                    let bands = (0..3)
                        .map(|band| {
                            pattern_band(SampleFormat::U8, size, (level * 3 + band) as u64, None)
                        })
                        .collect();
                    let valid = (0..size.0 * size.1)
                        .map(|index| opaque(index % size.0, index / size.0 + level))
                        .collect();
                    (bands, valid)
                })
                .collect();
            let tiles = cog_tile_order(width, height, &params)
                .into_iter()
                .map(|tile| {
                    let (bands, valid) = &levels[tile.level];
                    Ok(EncodedTile {
                        image: encoded_tile(
                            typed_tile_bytes(bands, tile.col, tile.row, &params)?,
                            3,
                            &params,
                        )?,
                        mask: Some(encoded_mask_tile(
                            valid,
                            bands[0].width(),
                            tile.col,
                            tile.row,
                            &params,
                        )?),
                    })
                });
            let mut file = io::Cursor::new(Vec::new());
            write_cog_encoded_tiles(width, height, 3, &params, tiles, &mut file).unwrap();
            let bytes = file.into_inner();
            let chain = ifd_chain(&bytes);
            assert_eq!(chain.len(), 2 * sizes.len(), "{what}");
            assert_eq!(chain[1].value(254), Some(4), "{what}");
            assert_eq!(chain[1].value(262), Some(4), "{what}");
            let reader = CogReader::open(bytes.as_slice()).unwrap();
            for (level, (bands, valid)) in levels.iter().enumerate() {
                let (cols, rows) = (bands[0].width(), bands[0].height());
                assert!(reader.levels()[level].masked(), "{what} level {level}");
                let read = reader.read_window_masked(level, 0, 0, cols, rows).unwrap();
                assert_eq!(&read.valid, valid, "{what} level {level}");
                for (band, (got, want)) in read.bands.iter().zip(bands).enumerate() {
                    let (got, want) = (got.to_raster().unwrap(), want.to_raster().unwrap());
                    for index in (0..cols * rows).filter(|&index| valid[index]) {
                        assert_eq!(
                            got.data()[index],
                            want.data()[index],
                            "{what} level {level} band {band} cell {index}"
                        );
                    }
                }
            }
        }
    }

    #[test]
    fn params_that_tiff_cannot_store_are_refused() {
        let band = vec![pattern_band(SampleFormat::U16, (20, 10), 0, None)];
        let refused = [
            CogParams {
                tile_width: 20,
                overview_levels: 1,
                striped: true,
                ..CogParams::default()
            },
            CogParams {
                tile_width: 16,
                overview_levels: 0,
                striped: true,
                ..CogParams::default()
            },
            CogParams {
                predictor: Predictor::Horizontal,
                ..CogParams::default()
            },
            CogParams {
                compression: Compression::Lzw,
                predictor: Predictor::FloatingPoint,
                ..CogParams::default()
            },
        ];
        for params in refused {
            let params = CogParams {
                format: SampleFormat::U16,
                nodata: None,
                ..params
            };
            let mut file = io::Cursor::new(Vec::new());
            let written = write_cog_tiles(
                20,
                10,
                1,
                &params,
                |_, tile_col, tile_row| typed_tile_bytes(&band, tile_col, tile_row, &params),
                &mut file,
            );
            assert!(
                matches!(written, Err(Error::InvalidInput(_))),
                "{params:?} was written"
            );
        }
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
                    assert_eq!(read[0].declared_nodata(), params.nodata, "{what}");
                }
                let got = read[0].to_raster().unwrap();
                let want = band.to_raster().unwrap();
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
    fn typed_tile_bytes_refuses_bands_that_disagree_with_the_params() {
        let band = pattern_band(SampleFormat::U8, (8, 8), 1, Some(Nodata::F64(255.0)));
        let params = CogParams {
            tile_width: 8,
            tile_height: 8,
            format: SampleFormat::U8,
            nodata: Some(Nodata::F64(0.0)),
            ..CogParams::default()
        };
        let err = typed_tile_bytes(std::slice::from_ref(&band), 0, 0, &params)
            .unwrap_err()
            .to_string();
        assert!(err.contains("nodata"), "{err}");

        let params = CogParams {
            format: SampleFormat::U16,
            nodata: Some(Nodata::F64(255.0)),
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
}
