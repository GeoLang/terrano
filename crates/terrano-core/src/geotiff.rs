use crate::{BandedRaster, Error, Raster};
use std::borrow::Cow;
use std::io::{self, Write};

/// GeoTIFF metadata for georeferencing.
#[derive(Debug, Clone)]
pub struct GeoTiffMetadata {
    /// X coordinate of the top-left corner
    pub origin_x: f64,
    /// Y coordinate of the top-left corner
    pub origin_y: f64,
    /// Pixel width in map units
    pub pixel_width: f64,
    /// Pixel height in map units (positive value; image grows downward)
    pub pixel_height: f64,
    pub geo_keys: GeoKeyDirectory,
}

const GT_MODEL_TYPE_KEY: u16 = 1024;
const GT_RASTER_TYPE_KEY: u16 = 1025;
const GEODETIC_CRS_KEY: u16 = 2048;
const PROJECTED_CRS_KEY: u16 = 3072;
const MODEL_TYPE_PROJECTED: u16 = 1;
const MODEL_TYPE_GEOGRAPHIC: u16 = 2;
const RASTER_PIXEL_IS_AREA: u16 = 1;
const RASTER_PIXEL_IS_POINT: u16 = 2;
const KEY_VALUE_USER_DEFINED: u16 = 32767;
const GEO_DOUBLE_PARAMS_TAG: u16 = 34736;
const GEO_ASCII_PARAMS_TAG: u16 = 34737;

#[derive(Debug, Clone, PartialEq)]
pub enum GeoKeyValue {
    Short(u16),
    Doubles(Vec<f64>),
    Ascii(String),
}

#[derive(Debug, Clone, PartialEq)]
pub struct GeoKey {
    pub id: u16,
    pub value: GeoKeyValue,
}

#[derive(Debug, Clone, PartialEq, Default)]
pub struct GeoKeyDirectory {
    pub keys: Vec<GeoKey>,
}

pub(crate) struct GeoKeyTags {
    directory: Vec<u16>,
    doubles: Vec<f64>,
    // geotiff ends each value with a pipe, and tiff ends the whole tag with a nul
    ascii: Vec<u8>,
}

impl GeoKeyDirectory {
    pub fn geographic(code: u16) -> Self {
        Self::model_and_crs(MODEL_TYPE_GEOGRAPHIC, GEODETIC_CRS_KEY, code)
    }

    pub fn projected(code: u16) -> Self {
        Self::model_and_crs(MODEL_TYPE_PROJECTED, PROJECTED_CRS_KEY, code)
    }

    fn model_and_crs(model_type: u16, crs_key: u16, code: u16) -> Self {
        let short = |id, value| GeoKey {
            id,
            value: GeoKeyValue::Short(value),
        };
        Self {
            keys: vec![short(GT_MODEL_TYPE_KEY, model_type), short(crs_key, code)],
        }
    }

    pub fn epsg(&self) -> Option<u16> {
        let projected = self.short(GT_MODEL_TYPE_KEY) == Some(MODEL_TYPE_PROJECTED)
            || self.short(PROJECTED_CRS_KEY).is_some();
        let crs_key = if projected {
            PROJECTED_CRS_KEY
        } else {
            GEODETIC_CRS_KEY
        };
        // geotiff 0 is undefined, 32767 user-defined and 32768 up private, none an epsg code
        self.short(crs_key)
            .filter(|&code| (1..KEY_VALUE_USER_DEFINED).contains(&code))
    }

    pub(crate) fn declaring_pixel_is_area(&self) -> Self {
        let mut declared = self.clone();
        if !self.keys.iter().any(|key| key.id == GT_RASTER_TYPE_KEY) {
            declared.keys.push(GeoKey {
                id: GT_RASTER_TYPE_KEY,
                value: GeoKeyValue::Short(RASTER_PIXEL_IS_AREA),
            });
        }
        declared
    }

    fn short(&self, id: u16) -> Option<u16> {
        self.keys
            .iter()
            .find(|key| key.id == id)
            .and_then(|key| match key.value {
                GeoKeyValue::Short(value) => Some(value),
                _ => None,
            })
    }

    pub(crate) fn read(directory: &[u8], doubles: &[u8], ascii: &[u8]) -> Result<Self, Error> {
        if directory.is_empty() {
            return Ok(Self::default());
        }
        let shorts: Vec<u16> = directory
            .chunks_exact(2)
            .map(|pair| u16::from_le_bytes([pair[0], pair[1]]))
            .collect();
        let key_count = *shorts.get(3).ok_or_else(|| {
            Error::Format("GeoKeyDirectory is shorter than its four-short header".into())
        })? as usize;
        let entries = shorts.get(4..4 + key_count * 4).ok_or_else(|| {
            Error::Format(format!(
                "GeoKeyDirectory lists {key_count} keys in {} shorts",
                shorts.len()
            ))
        })?;
        let keys = entries
            .chunks_exact(4)
            .map(|entry| {
                let (id, location, count, offset) = (entry[0], entry[1], entry[2], entry[3]);
                let outside = |tag: &str| {
                    Error::Format(format!(
                        "geokey {id} points at {count} values from {offset} past the end of {tag}"
                    ))
                };
                let value = match location {
                    0 => GeoKeyValue::Short(offset),
                    GEO_DOUBLE_PARAMS_TAG => {
                        let start = usize::from(offset) * 8;
                        let bytes = doubles
                            .get(start..start + usize::from(count) * 8)
                            .ok_or_else(|| outside("GeoDoubleParams"))?;
                        GeoKeyValue::Doubles(
                            bytes
                                .chunks_exact(8)
                                .map(|b| f64::from_le_bytes(b.try_into().unwrap()))
                                .collect(),
                        )
                    }
                    GEO_ASCII_PARAMS_TAG => {
                        let start = usize::from(offset);
                        let bytes = ascii
                            .get(start..start + usize::from(count))
                            .ok_or_else(|| outside("GeoAsciiParams"))?;
                        // libgeotiff accepts a last value that ends at the tag's nul instead of a pipe
                        let text = bytes
                            .strip_suffix(b"|")
                            .or_else(|| bytes.strip_suffix(b"\0"))
                            .unwrap_or(bytes);
                        GeoKeyValue::Ascii(text.iter().map(|&b| char::from(b)).collect())
                    }
                    other => {
                        return Err(Error::Format(format!(
                            "geokey {id} is stored in tiff tag {other}, and terrano reads geokeys \
                             stored in the directory, GeoDoubleParams and GeoAsciiParams"
                        )));
                    }
                };
                Ok(GeoKey { id, value })
            })
            .collect::<Result<Vec<GeoKey>, Error>>()?;
        Ok(Self { keys })
    }

    pub(crate) fn tags(&self) -> Result<GeoKeyTags, Error> {
        let mut keys: Vec<&GeoKey> = self.keys.iter().collect();
        // geotiff requires keys sorted by id
        keys.sort_by_key(|key| key.id);
        if let Some(pair) = keys.windows(2).find(|pair| pair[0].id == pair[1].id) {
            return Err(Error::InvalidInput(format!(
                "geokey {} appears twice",
                pair[0].id
            )));
        }
        let too_long = |id: u16| {
            Error::InvalidInput(format!(
                "geokey {id} does not fit the 16-bit counts and offsets of a GeoKeyDirectory"
            ))
        };
        let key_count = u16::try_from(keys.len()).map_err(|_| {
            Error::InvalidInput(format!(
                "{} geokeys, and a GeoKeyDirectory counts them in 16 bits",
                keys.len()
            ))
        })?;
        let mut directory = vec![1, 1, 0, key_count];
        let mut doubles: Vec<f64> = Vec::new();
        let mut ascii: Vec<u8> = Vec::new();
        for key in keys {
            let (location, count, offset) = match &key.value {
                GeoKeyValue::Short(value) => (0, 1, *value),
                GeoKeyValue::Doubles(values) => {
                    if values.is_empty() {
                        return Err(Error::InvalidInput(format!(
                            "geokey {} has an empty list of doubles",
                            key.id
                        )));
                    }
                    let offset = u16::try_from(doubles.len()).map_err(|_| too_long(key.id))?;
                    let count = u16::try_from(values.len()).map_err(|_| too_long(key.id))?;
                    doubles.extend_from_slice(values);
                    (GEO_DOUBLE_PARAMS_TAG, count, offset)
                }
                GeoKeyValue::Ascii(text) => {
                    let offset = u16::try_from(ascii.len()).map_err(|_| too_long(key.id))?;
                    for c in text.chars() {
                        // libgeotiff reads each ascii value by its count and keeps the pipes inside it
                        let byte = u8::try_from(c).ok().filter(|&b| b != 0);
                        let Some(byte) = byte else {
                            return Err(Error::InvalidInput(format!(
                                "geokey {} text {text:?} has {c:?}, and GeoAsciiParams holds \
                                 single-byte characters other than nul",
                                key.id
                            )));
                        };
                        ascii.push(byte);
                    }
                    ascii.push(b'|');
                    let count = u16::try_from(ascii.len() - usize::from(offset))
                        .map_err(|_| too_long(key.id))?;
                    (GEO_ASCII_PARAMS_TAG, count, offset)
                }
            };
            directory.extend_from_slice(&[key.id, location, count, offset]);
        }
        if !ascii.is_empty() {
            ascii.push(0);
        }
        Ok(GeoKeyTags {
            directory,
            doubles,
            ascii,
        })
    }
}

impl GeoKeyTags {
    pub(crate) fn param_tag_count(&self) -> u16 {
        u16::from(!self.doubles.is_empty()) + u16::from(!self.ascii.is_empty())
    }

    fn ascii_block_bytes(&self) -> usize {
        // tiff stores a value of four bytes or fewer in the entry itself
        if self.ascii.len() <= 4 {
            return 0;
        }
        // tiff starts every value on an even offset
        self.ascii.len().next_multiple_of(2)
    }

    pub(crate) fn bytes(&self) -> u32 {
        (self.directory.len() * 2 + self.doubles.len() * 8 + self.ascii_block_bytes()) as u32
    }

    pub(crate) fn push_ifd_entries(&self, buf: &mut Vec<u8>, block_offset: u32) {
        let mut push_entry = |tag: u16, typ: u16, count: usize, value: u32| {
            buf.extend_from_slice(&tag.to_le_bytes());
            buf.extend_from_slice(&typ.to_le_bytes());
            buf.extend_from_slice(&(count as u32).to_le_bytes());
            buf.extend_from_slice(&value.to_le_bytes());
        };
        push_entry(34735, 3, self.directory.len(), block_offset);
        let doubles_offset = block_offset + self.directory.len() as u32 * 2;
        if !self.doubles.is_empty() {
            push_entry(
                GEO_DOUBLE_PARAMS_TAG,
                12,
                self.doubles.len(),
                doubles_offset,
            );
        }
        if !self.ascii.is_empty() {
            let value = if self.ascii_block_bytes() == 0 {
                let mut inline = [0u8; 4];
                inline[..self.ascii.len()].copy_from_slice(&self.ascii);
                u32::from_le_bytes(inline)
            } else {
                doubles_offset + self.doubles.len() as u32 * 8
            };
            push_entry(GEO_ASCII_PARAMS_TAG, 2, self.ascii.len(), value);
        }
    }

    pub(crate) fn push_blocks(&self, buf: &mut Vec<u8>) {
        for value in &self.directory {
            buf.extend_from_slice(&value.to_le_bytes());
        }
        for value in &self.doubles {
            buf.extend_from_slice(&value.to_le_bytes());
        }
        if self.ascii_block_bytes() > 0 {
            buf.extend_from_slice(&self.ascii);
            buf.resize(buf.len() + self.ascii_block_bytes() - self.ascii.len(), 0);
        }
    }
}

/// Sample layout used when writing raster values.
///
/// Integer formats round to the nearest whole number and clamp to their own
/// range, so an out-of-range value is pinned to the nearest end rather than
/// wrapping, and NaN lands on zero.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum SampleFormat {
    U8,
    I8,
    U16,
    I16,
    U32,
    I32,
    F32,
    /// 64-bit IEEE floats, as written by [`write_geotiff`].
    F64,
}

impl SampleFormat {
    /// Every format, in the order used to resolve a name or a TIFF tag pair.
    pub const ALL: [SampleFormat; 8] = [
        SampleFormat::U8,
        SampleFormat::I8,
        SampleFormat::U16,
        SampleFormat::I16,
        SampleFormat::U32,
        SampleFormat::I32,
        SampleFormat::F32,
        SampleFormat::F64,
    ];

    /// TIFF BitsPerSample.
    pub fn bits(self) -> u16 {
        match self {
            SampleFormat::U8 | SampleFormat::I8 => 8,
            SampleFormat::U16 | SampleFormat::I16 => 16,
            SampleFormat::U32 | SampleFormat::I32 | SampleFormat::F32 => 32,
            SampleFormat::F64 => 64,
        }
    }

    pub fn bytes(self) -> u32 {
        u32::from(self.bits()) / 8
    }

    /// TIFF SampleFormat tag value: 1 = unsigned, 2 = signed, 3 = IEEE float.
    pub fn tag_value(self) -> u16 {
        match self {
            SampleFormat::U8 | SampleFormat::U16 | SampleFormat::U32 => 1,
            SampleFormat::I8 | SampleFormat::I16 | SampleFormat::I32 => 2,
            SampleFormat::F32 | SampleFormat::F64 => 3,
        }
    }

    /// Short name accepted by the wasm binding, e.g. `"u8"`.
    pub fn name(self) -> &'static str {
        match self {
            SampleFormat::U8 => "u8",
            SampleFormat::I8 => "i8",
            SampleFormat::U16 => "u16",
            SampleFormat::I16 => "i16",
            SampleFormat::U32 => "u32",
            SampleFormat::I32 => "i32",
            SampleFormat::F32 => "f32",
            SampleFormat::F64 => "f64",
        }
    }

    pub fn from_name(name: &str) -> Option<Self> {
        Self::ALL.into_iter().find(|f| f.name() == name)
    }

    /// The format a TIFF declares through BitsPerSample and SampleFormat.
    pub fn from_tiff(bits: u16, tag_value: u16) -> Option<Self> {
        Self::ALL
            .into_iter()
            .find(|f| f.bits() == bits && f.tag_value() == tag_value)
    }

    /// Lowest and highest representable value, `None` for the float formats.
    pub fn integer_range(self) -> Option<(f64, f64)> {
        match self {
            SampleFormat::U8 => Some((0.0, 255.0)),
            SampleFormat::I8 => Some((-128.0, 127.0)),
            SampleFormat::U16 => Some((0.0, 65535.0)),
            SampleFormat::I16 => Some((-32768.0, 32767.0)),
            SampleFormat::U32 => Some((0.0, 4294967295.0)),
            SampleFormat::I32 => Some((-2147483648.0, 2147483647.0)),
            SampleFormat::F32 | SampleFormat::F64 => None,
        }
    }

    pub fn encode(self, value: f64, out: &mut Vec<u8>) {
        let value = match self.integer_range() {
            Some((low, high)) => value.round().clamp(low, high),
            None => value,
        };
        match self {
            SampleFormat::U8 => u8::from_f64(value).push_le(out),
            SampleFormat::I8 => i8::from_f64(value).push_le(out),
            SampleFormat::U16 => u16::from_f64(value).push_le(out),
            SampleFormat::I16 => i16::from_f64(value).push_le(out),
            SampleFormat::U32 => u32::from_f64(value).push_le(out),
            SampleFormat::I32 => i32::from_f64(value).push_le(out),
            SampleFormat::F32 => f32::from_f64(value).push_le(out),
            SampleFormat::F64 => value.push_le(out),
        }
    }

    pub fn decode(self, bytes: &[u8]) -> f64 {
        match self {
            SampleFormat::U8 => u8::from_le_slice(bytes).to_f64(),
            SampleFormat::I8 => i8::from_le_slice(bytes).to_f64(),
            SampleFormat::U16 => u16::from_le_slice(bytes).to_f64(),
            SampleFormat::I16 => i16::from_le_slice(bytes).to_f64(),
            SampleFormat::U32 => u32::from_le_slice(bytes).to_f64(),
            SampleFormat::I32 => i32::from_le_slice(bytes).to_f64(),
            SampleFormat::F32 => f32::from_le_slice(bytes).to_f64(),
            SampleFormat::F64 => f64::from_le_slice(bytes),
        }
    }
}

pub(crate) trait Sample: Copy + PartialEq {
    const FORMAT: SampleFormat;
    fn from_le_slice(bytes: &[u8]) -> Self;
    fn push_le(self, out: &mut Vec<u8>);
    fn from_f64(value: f64) -> Self;
    fn to_f64(self) -> f64;
}

macro_rules! impl_sample {
    ($($sample:ty => $format:ident),*) => {$(
        impl Sample for $sample {
            const FORMAT: SampleFormat = SampleFormat::$format;

            fn from_le_slice(bytes: &[u8]) -> Self {
                Self::from_le_bytes(bytes[..size_of::<Self>()].try_into().unwrap())
            }

            fn push_le(self, out: &mut Vec<u8>) {
                out.extend_from_slice(&self.to_le_bytes());
            }

            fn from_f64(value: f64) -> Self {
                // rust float to integer casts saturate at the type's range and send NaN to 0
                value as Self
            }

            fn to_f64(self) -> f64 {
                f64::from(self)
            }
        }
    )*};
}

impl_sample!(u8 => U8, i8 => I8, u16 => U16, i16 => I16, u32 => U32, i32 => I32, f32 => F32);

impl Sample for f64 {
    const FORMAT: SampleFormat = SampleFormat::F64;

    fn from_le_slice(bytes: &[u8]) -> Self {
        Self::from_le_bytes(bytes[..8].try_into().unwrap())
    }

    fn push_le(self, out: &mut Vec<u8>) {
        out.extend_from_slice(&self.to_le_bytes());
    }

    fn from_f64(value: f64) -> Self {
        value
    }

    fn to_f64(self) -> f64 {
        self
    }
}

#[derive(Debug, Clone)]
pub struct SampleGrid<T> {
    width: usize,
    height: usize,
    cell_size: f64,
    values: Vec<T>,
}

impl<T> SampleGrid<T> {
    pub fn new(width: usize, height: usize, cell_size: f64, values: Vec<T>) -> Result<Self, Error> {
        if values.len() != width * height {
            return Err(Error::DimensionMismatch {
                expected: width * height,
                got: values.len(),
            });
        }
        Ok(Self {
            width,
            height,
            cell_size,
            values,
        })
    }

    pub fn width(&self) -> usize {
        self.width
    }

    pub fn height(&self) -> usize {
        self.height
    }

    pub fn cell_size(&self) -> f64 {
        self.cell_size
    }

    pub fn values(&self) -> &[T] {
        &self.values
    }

    pub fn into_values(self) -> Vec<T> {
        self.values
    }
}

fn widened<T: Sample>(samples: &SampleGrid<T>, nodata: Option<T>) -> Raster {
    let data = samples
        .values
        .iter()
        .map(|&value| {
            if Some(value) == nodata {
                f64::NAN
            } else {
                value.to_f64()
            }
        })
        .collect();
    Raster::from_vec(
        samples.width,
        samples.height,
        data,
        samples.cell_size,
        f64::NAN,
    )
    .expect("SampleGrid::new checks the value count")
}

#[derive(Debug, Clone)]
pub enum TypedBand {
    U8 {
        samples: SampleGrid<u8>,
        nodata: Option<u8>,
    },
    I8 {
        samples: SampleGrid<i8>,
        nodata: Option<i8>,
    },
    U16 {
        samples: SampleGrid<u16>,
        nodata: Option<u16>,
    },
    I16 {
        samples: SampleGrid<i16>,
        nodata: Option<i16>,
    },
    U32 {
        samples: SampleGrid<u32>,
        nodata: Option<u32>,
    },
    I32 {
        samples: SampleGrid<i32>,
        nodata: Option<i32>,
    },
    F32(SampleGrid<f32>),
    F64(Raster),
}

macro_rules! match_band {
    ($band:expr, $samples:pat, $nodata:pat => $integer:expr, $floats:pat => $float32:expr, $raster:pat => $float64:expr) => {
        match $band {
            TypedBand::U8 {
                samples: $samples,
                nodata: $nodata,
            } => $integer,
            TypedBand::I8 {
                samples: $samples,
                nodata: $nodata,
            } => $integer,
            TypedBand::U16 {
                samples: $samples,
                nodata: $nodata,
            } => $integer,
            TypedBand::I16 {
                samples: $samples,
                nodata: $nodata,
            } => $integer,
            TypedBand::U32 {
                samples: $samples,
                nodata: $nodata,
            } => $integer,
            TypedBand::I32 {
                samples: $samples,
                nodata: $nodata,
            } => $integer,
            TypedBand::F32($floats) => $float32,
            TypedBand::F64($raster) => $float64,
        }
    };
}

impl TypedBand {
    pub fn format(&self) -> SampleFormat {
        match self {
            TypedBand::U8 { .. } => SampleFormat::U8,
            TypedBand::I8 { .. } => SampleFormat::I8,
            TypedBand::U16 { .. } => SampleFormat::U16,
            TypedBand::I16 { .. } => SampleFormat::I16,
            TypedBand::U32 { .. } => SampleFormat::U32,
            TypedBand::I32 { .. } => SampleFormat::I32,
            TypedBand::F32(_) => SampleFormat::F32,
            TypedBand::F64(_) => SampleFormat::F64,
        }
    }

    pub fn width(&self) -> usize {
        match_band!(self, samples, _ => samples.width, floats => floats.width, raster => raster.width())
    }

    pub fn height(&self) -> usize {
        match_band!(self, samples, _ => samples.height, floats => floats.height, raster => raster.height())
    }

    pub fn cell_size(&self) -> f64 {
        match_band!(self, samples, _ => samples.cell_size, floats => floats.cell_size, raster => raster.cell_size)
    }

    pub fn integer_nodata(&self) -> Option<f64> {
        match_band!(self, _, nodata => nodata.map(Sample::to_f64), _ => None, _ => None)
    }

    pub fn is_absent(&self, index: usize) -> bool {
        match_band!(
            self,
            samples,
            nodata => *nodata == Some(samples.values[index]),
            floats => floats.values[index].is_nan(),
            raster => raster.is_nodata(raster.data()[index])
        )
    }

    pub fn to_raster(&self) -> Cow<'_, Raster> {
        match_band!(
            self,
            samples,
            nodata => Cow::Owned(widened(samples, *nodata)),
            floats => Cow::Owned(widened(floats, None)),
            raster => Cow::Borrowed(raster)
        )
    }

    pub(crate) fn push_le_bytes(&self, index: usize, out: &mut Vec<u8>) {
        match_band!(
            self,
            samples,
            _ => samples.values[index].push_le(out),
            floats => floats.values[index].push_le(out),
            raster => raster.data()[index].push_le(out)
        )
    }
}

/// Write a raster as a minimal GeoTIFF file.
///
/// Produces a valid TIFF with:
/// - 64-bit float samples
/// - GeoKey directory (ModelTiepointTag, ModelPixelScaleTag, GeoKeyDirectoryTag)
/// - Single strip
///
/// # Arguments
/// * `raster` — the raster data to write
/// * `meta` — georeferencing metadata
/// * `writer` — output destination
pub fn write_geotiff<W: Write>(
    raster: &Raster,
    meta: &GeoTiffMetadata,
    writer: &mut W,
) -> Result<(), Error> {
    let width = raster.width() as u32;
    let height = raster.height() as u32;
    let sample_size: u32 = 8; // f64
    let strip_byte_count = width * height * sample_size;

    let tiepoint: [f64; 6] = [0.0, 0.0, 0.0, meta.origin_x, meta.origin_y, 0.0];
    let pixel_scale: [f64; 3] = [meta.pixel_width, meta.pixel_height, 0.0];
    let geo_tags = meta.geo_keys.tags()?;

    let num_tags: u16 = 13 + geo_tags.param_tag_count();
    let ifd_start: u32 = 8;
    let ifd_size: u32 = 2 + (num_tags as u32) * 12 + 4; // count + entries + next_ifd

    // layout after the ifd, in the order these blocks are written below
    let tiepoint_offset = ifd_start + ifd_size;
    let pixel_scale_offset = tiepoint_offset + 48;
    let geo_keys_offset = pixel_scale_offset + 24;
    let strip_offset = geo_keys_offset + geo_tags.bytes();

    let mut buf: Vec<u8> = Vec::with_capacity((strip_offset + strip_byte_count) as usize);

    // TIFF header
    buf.write_all(b"II")?;
    write_u16(&mut buf, 42)?;
    write_u32(&mut buf, ifd_start)?;

    // IFD
    write_u16(&mut buf, num_tags)?;

    // Sorted by tag number
    write_ifd_entry(&mut buf, 256, 3, 1, width)?; // ImageWidth
    write_ifd_entry(&mut buf, 257, 3, 1, height)?; // ImageLength
    write_ifd_entry(&mut buf, 258, 3, 1, 64)?; // BitsPerSample
    write_ifd_entry(&mut buf, 259, 3, 1, 1)?; // Compression=None
    write_ifd_entry(&mut buf, 262, 3, 1, 1)?; // PhotometricInterpretation=MinIsBlack
    write_ifd_entry(&mut buf, 273, 4, 1, strip_offset)?; // StripOffsets
    write_ifd_entry(&mut buf, 277, 3, 1, 1)?; // SamplesPerPixel
    write_ifd_entry(&mut buf, 278, 3, 1, height)?; // RowsPerStrip
    write_ifd_entry(&mut buf, 279, 4, 1, strip_byte_count)?; // StripByteCounts
    write_ifd_entry(&mut buf, 339, 3, 1, 3)?; // SampleFormat=Float
    write_ifd_entry(&mut buf, 33550, 12, 3, pixel_scale_offset)?; // ModelPixelScaleTag
    write_ifd_entry(&mut buf, 33922, 12, 6, tiepoint_offset)?; // ModelTiepointTag
    geo_tags.push_ifd_entries(&mut buf, geo_keys_offset);

    // Next IFD offset (0 = no more IFDs)
    write_u32(&mut buf, 0)?;

    // Extra data: tiepoint
    for &val in &tiepoint {
        write_f64(&mut buf, val)?;
    }

    // pixel scale
    for &val in &pixel_scale {
        write_f64(&mut buf, val)?;
    }

    geo_tags.push_blocks(&mut buf);

    // Strip data (raster values as f64, row-major)
    for row in 0..raster.height() {
        for col in 0..raster.width() {
            let val = raster.get(row, col).unwrap_or(raster.nodata);
            write_f64(&mut buf, val)?;
        }
    }

    writer.write_all(&buf)?;
    Ok(())
}

/// Write a multi-band raster as a GeoTIFF, e.g. an RGB or RGBA image.
///
/// Samples are pixel-interleaved (PlanarConfiguration 1): every reader supports
/// chunky layout, and RGB(A) imagery arrives that way anyway.
///
/// PhotometricInterpretation is RGB for three or more bands, min-is-black
/// otherwise; a 4th band of an RGB image is tagged as unassociated alpha.
/// Band names are not stored in the file.
///
/// # Arguments
/// * `raster` — the bands to write
/// * `meta` — georeferencing metadata
/// * `format` — sample layout, e.g. [`SampleFormat::U8`] for image bands
/// * `writer` — output destination
pub fn write_geotiff_bands<W: Write>(
    raster: &BandedRaster,
    meta: &GeoTiffMetadata,
    format: SampleFormat,
    writer: &mut W,
) -> Result<(), Error> {
    let width = raster.width() as u32;
    let height = raster.height() as u32;
    let samples = raster.band_count() as u32;

    let strip_bytes =
        u64::from(width) * u64::from(height) * u64::from(samples) * u64::from(format.bytes());
    // classic TIFF offsets are 32-bit, so the whole file has to fit in 4 GiB
    if strip_bytes + u64::from(u16::MAX) > u64::from(u32::MAX) {
        return Err(Error::InvalidInput(
            "image too large for a classic TIFF".into(),
        ));
    }
    let strip_byte_count = strip_bytes as u32;

    let (photometric, named_samples): (u16, u32) = if samples >= 3 { (2, 3) } else { (1, 1) };
    // 2 = unassociated alpha for the band after RGB, 0 = unspecified for anything beyond
    let extra_samples: Vec<u16> = (0..samples - named_samples)
        .map(|i| if photometric == 2 && i == 0 { 2 } else { 0 })
        .collect();

    let bits_per_sample = vec![format.bits(); samples as usize];
    let sample_formats = vec![format.tag_value(); samples as usize];
    let geo_tags = meta.geo_keys.tags()?;
    let tiepoint: [f64; 6] = [0.0, 0.0, 0.0, meta.origin_x, meta.origin_y, 0.0];
    let pixel_scale: [f64; 3] = [meta.pixel_width, meta.pixel_height, 0.0];

    let num_tags: u16 = 14 + u16::from(!extra_samples.is_empty()) + geo_tags.param_tag_count();
    let ifd_start: u32 = 8;
    let mut next = ifd_start + 2 + u32::from(num_tags) * 12 + 4;

    // order of these allocations must match the order the blocks are written below
    let bits_value = alloc_shorts(&mut next, &bits_per_sample);
    let sample_format_value = alloc_shorts(&mut next, &sample_formats);
    let extra_samples_value = alloc_shorts(&mut next, &extra_samples);
    let pixel_scale_offset = next;
    next += 24;
    let tiepoint_offset = next;
    next += 48;
    let geo_keys_offset = next;
    next += geo_tags.bytes();
    let strip_offset = next;

    let mut buf: Vec<u8> = Vec::with_capacity((strip_offset + strip_byte_count) as usize);

    // TIFF header
    buf.write_all(b"II")?;
    write_u16(&mut buf, 42)?;
    write_u32(&mut buf, ifd_start)?;

    // IFD, sorted by tag number
    write_u16(&mut buf, num_tags)?;
    write_ifd_entry(&mut buf, 256, 4, 1, width)?; // ImageWidth
    write_ifd_entry(&mut buf, 257, 4, 1, height)?; // ImageLength
    write_ifd_entry(&mut buf, 258, 3, samples, bits_value)?; // BitsPerSample
    write_ifd_entry(&mut buf, 259, 3, 1, 1)?; // Compression=None
    write_ifd_entry(&mut buf, 262, 3, 1, u32::from(photometric))?; // PhotometricInterpretation
    write_ifd_entry(&mut buf, 273, 4, 1, strip_offset)?; // StripOffsets
    write_ifd_entry(&mut buf, 277, 3, 1, samples)?; // SamplesPerPixel
    write_ifd_entry(&mut buf, 278, 4, 1, height)?; // RowsPerStrip
    write_ifd_entry(&mut buf, 279, 4, 1, strip_byte_count)?; // StripByteCounts
    write_ifd_entry(&mut buf, 284, 3, 1, 1)?; // PlanarConfiguration=chunky
    if !extra_samples.is_empty() {
        write_ifd_entry(
            &mut buf,
            338,
            3,
            extra_samples.len() as u32,
            extra_samples_value,
        )?; // ExtraSamples
    }
    write_ifd_entry(&mut buf, 339, 3, samples, sample_format_value)?; // SampleFormat
    write_ifd_entry(&mut buf, 33550, 12, 3, pixel_scale_offset)?; // ModelPixelScaleTag
    write_ifd_entry(&mut buf, 33922, 12, 6, tiepoint_offset)?; // ModelTiepointTag
    geo_tags.push_ifd_entries(&mut buf, geo_keys_offset);
    write_u32(&mut buf, 0)?; // no further IFDs

    write_shorts_block(&mut buf, &bits_per_sample)?;
    write_shorts_block(&mut buf, &sample_formats)?;
    write_shorts_block(&mut buf, &extra_samples)?;
    for &val in &pixel_scale {
        write_f64(&mut buf, val)?;
    }
    for &val in &tiepoint {
        write_f64(&mut buf, val)?;
    }
    geo_tags.push_blocks(&mut buf);

    // strip data, pixel-interleaved
    for row in 0..raster.height() {
        for col in 0..raster.width() {
            for band in raster.bands() {
                let val = band.get(row, col).unwrap_or(band.nodata);
                format.encode(val, &mut buf);
            }
        }
    }

    writer.write_all(&buf)?;
    Ok(())
}

/// Read a multi-band GeoTIFF written by [`write_geotiff_bands`].
///
/// Supports uncompressed, pixel-interleaved files in any [`SampleFormat`].
/// Strips are concatenated using RowsPerStrip and StripOffsets. A single-band
/// file reads back as a one-band raster; band names are not carried by the
/// file, so bands come back unnamed.
pub fn read_geotiff_bands(data: &[u8]) -> Result<(BandedRaster, GeoTiffMetadata), Error> {
    let ifd_offset = first_ifd_offset(data)?;
    let num_entries = read_u16_at(data, ifd_offset) as usize;
    if ifd_offset + 2 + num_entries * 12 > data.len() {
        return Err(Error::Format("truncated IFD".into()));
    }

    let mut width = 0u32;
    let mut height = 0u32;
    let mut samples = 1u32;
    let mut planar = 1u16;
    let mut compression = 0u16;
    let mut rows_per_strip = 0u32;
    let mut strip_offsets: Vec<u32> = Vec::new();
    let mut bits_per_sample: Vec<u16> = Vec::new();
    let mut sample_formats: Vec<u16> = Vec::new();
    let mut tiepoint_offset = 0u32;
    let mut pixel_scale_offset = 0u32;
    let mut geo_keys_offset = 0u32;
    let mut geo_keys_count = 0u32;
    let mut geo_doubles_offset = 0u32;
    let mut geo_doubles_count = 0u32;
    let mut geo_ascii_offset = 0u32;
    let mut geo_ascii_count = 0u32;

    for i in 0..num_entries {
        let entry_off = ifd_offset + 2 + i * 12;
        let tag = read_u16_at(data, entry_off);
        let count = read_u32_at(data, entry_off + 4);
        let value = read_u32_at(data, entry_off + 8);

        match tag {
            256 => width = value,
            257 => height = value,
            258 => bits_per_sample = read_shorts(data, entry_off)?,
            259 => compression = (value & 0xffff) as u16,
            273 => strip_offsets = read_offset_array(data, entry_off)?,
            277 => samples = value,
            278 => rows_per_strip = value,
            284 => planar = value as u16,
            339 => sample_formats = read_shorts(data, entry_off)?,
            33550 => pixel_scale_offset = value,
            33922 => tiepoint_offset = value,
            34735 => {
                geo_keys_count = count;
                geo_keys_offset = value;
            }
            GEO_DOUBLE_PARAMS_TAG => {
                geo_doubles_count = count;
                geo_doubles_offset = value;
            }
            GEO_ASCII_PARAMS_TAG => {
                geo_ascii_count = count;
                // tiff stores an ascii value of four bytes or fewer in the entry itself
                geo_ascii_offset = if count <= 4 {
                    (entry_off + 8) as u32
                } else {
                    value
                };
            }
            _ => {}
        }
    }

    if width == 0 || height == 0 {
        return Err(Error::Format("missing width/height".into()));
    }
    if samples == 0 {
        return Err(Error::Format("SamplesPerPixel is 0".into()));
    }
    if compression != 1 {
        return Err(Error::Format(
            "only uncompressed (Compression=1) GeoTIFF is supported".into(),
        ));
    }
    if planar != 1 {
        return Err(Error::Format(
            "only pixel-interleaved (PlanarConfiguration 1) files supported".into(),
        ));
    }
    if pixel_scale_offset == 0 || tiepoint_offset == 0 {
        return Err(Error::Format("missing georeferencing tags".into()));
    }
    if strip_offsets.is_empty() {
        return Err(Error::Format("missing StripOffsets".into()));
    }

    // BitsPerSample and SampleFormat may be absent (defaults 1 and unsigned int)
    let bits = *bits_per_sample.first().unwrap_or(&1);
    let sample_format = *sample_formats.first().unwrap_or(&1);
    if bits_per_sample.iter().any(|&b| b != bits)
        || sample_formats.iter().any(|&f| f != sample_format)
    {
        return Err(Error::Format("mixed sample types not supported".into()));
    }
    let Some(format) = SampleFormat::from_tiff(bits, sample_format) else {
        return Err(Error::Format(format!(
            "unsupported sample layout: {bits} bits, format {sample_format}"
        )));
    };

    let rows_per_strip = if rows_per_strip == 0 || rows_per_strip == u32::MAX {
        height
    } else {
        rows_per_strip
    };
    let n_strips = (height as usize).div_ceil(rows_per_strip as usize);
    if strip_offsets.len() != n_strips {
        return Err(Error::Format(format!(
            "expected {n_strips} strips, found {}",
            strip_offsets.len()
        )));
    }

    let sample_bytes = format.bytes() as usize;
    let pixels = width as usize * height as usize;
    let mut band_values: Vec<Vec<f64>> = (0..samples as usize).map(|_| vec![0.0; pixels]).collect();

    for (strip_i, &strip_off) in strip_offsets.iter().enumerate() {
        let row0 = strip_i * rows_per_strip as usize;
        let rows = (rows_per_strip as usize).min(height as usize - row0);
        let strip_pixels = rows * width as usize;
        let strip_bytes = strip_pixels * samples as usize * sample_bytes;
        let base = strip_off as usize;
        if base + strip_bytes > data.len() {
            return Err(Error::Format("truncated strip data".into()));
        }
        for pixel in 0..strip_pixels {
            let dest = row0 * width as usize + pixel;
            for (band, values) in band_values.iter_mut().enumerate() {
                let off = base + (pixel * samples as usize + band) * sample_bytes;
                values[dest] = format.decode(&data[off..]);
            }
        }
    }

    let tag_bytes = |offset: u32, len: usize| {
        data.get(offset as usize..offset as usize + len)
            .ok_or_else(|| Error::Format("georeferencing tag outside file".into()))
    };
    let geo_keys = GeoKeyDirectory::read(
        tag_bytes(geo_keys_offset, geo_keys_count as usize * 2)?,
        tag_bytes(geo_doubles_offset, geo_doubles_count as usize * 8)?,
        tag_bytes(geo_ascii_offset, geo_ascii_count as usize)?,
    )?;
    let meta = geo_metadata(
        tag_bytes(pixel_scale_offset, 24)?,
        tag_bytes(tiepoint_offset, 48)?,
        geo_keys,
    );

    let nodata = -9999.0;
    let mut bands = Vec::with_capacity(samples as usize);
    for values in band_values {
        bands.push(Raster::from_vec(
            width as usize,
            height as usize,
            values,
            meta.pixel_width,
            nodata,
        )?);
    }

    Ok((BandedRaster::new(bands)?, meta))
}

/// Read an uncompressed GeoTIFF as a single-band raster (band 0).
///
/// Honours BitsPerSample, SampleFormat, Compression and RowsPerStrip for the
/// same uncompressed, pixel-interleaved files as [`read_geotiff_bands`].
pub fn read_geotiff(data: &[u8]) -> Result<(Raster, GeoTiffMetadata), Error> {
    let (banded, meta) = read_geotiff_bands(data)?;
    let raster = banded
        .into_bands()
        .into_iter()
        .next()
        .ok_or_else(|| Error::Format("GeoTIFF has no bands".into()))?;
    Ok((raster, meta))
}

// --- Helper functions ---

fn first_ifd_offset(data: &[u8]) -> Result<usize, Error> {
    if data.len() < 8 {
        return Err(io::Error::new(io::ErrorKind::InvalidData, "file too small").into());
    }

    let le = data[0] == b'I' && data[1] == b'I';
    if !le {
        return Err(io::Error::new(
            io::ErrorKind::InvalidData,
            "only little-endian TIFF supported",
        )
        .into());
    }

    let magic = read_u16_at(data, 2);
    if magic != 42 {
        return Err(io::Error::new(io::ErrorKind::InvalidData, "not a TIFF file").into());
    }

    let ifd_offset = read_u32_at(data, 4) as usize;
    if ifd_offset + 2 > data.len() {
        return Err(io::Error::new(io::ErrorKind::InvalidData, "invalid IFD offset").into());
    }
    Ok(ifd_offset)
}

pub(crate) fn geo_metadata(
    pixel_scale: &[u8],
    tiepoint: &[u8],
    mut geo_keys: GeoKeyDirectory,
) -> GeoTiffMetadata {
    let pixel_width = read_f64_at(pixel_scale, 0);
    let pixel_height = read_f64_at(pixel_scale, 8);
    // geotiff ModelTiepoint is raster I, J, K followed by model X, Y, Z
    let mut origin_x = read_f64_at(tiepoint, 24) - read_f64_at(tiepoint, 0) * pixel_width;
    let mut origin_y = read_f64_at(tiepoint, 32) + read_f64_at(tiepoint, 8) * pixel_height;

    if geo_keys.short(GT_RASTER_TYPE_KEY) == Some(RASTER_PIXEL_IS_POINT) {
        // geotiff RasterPixelIsPoint puts the tiepoint on the center of its pixel
        origin_x -= pixel_width / 2.0;
        origin_y += pixel_height / 2.0;
        // writers put the tiepoint on the pixel corner, so a kept PixelIsPoint shifts the copy half a pixel
        for key in &mut geo_keys.keys {
            if key.id == GT_RASTER_TYPE_KEY {
                key.value = GeoKeyValue::Short(RASTER_PIXEL_IS_AREA);
            }
        }
    }

    GeoTiffMetadata {
        origin_x,
        origin_y,
        pixel_width,
        pixel_height,
        geo_keys,
    }
}

/// Reserve space for a SHORT array and return the IFD entry's value field.
///
/// One or two shorts fit in the entry itself, so per the TIFF spec they must be
/// packed there rather than pointed at.
fn alloc_shorts(next: &mut u32, values: &[u16]) -> u32 {
    if values.len() <= 2 {
        let low = u32::from(values.first().copied().unwrap_or(0));
        let high = u32::from(values.get(1).copied().unwrap_or(0));
        return low | (high << 16);
    }
    let offset = *next;
    *next += values.len() as u32 * 2;
    offset
}

/// Write the block reserved by [`alloc_shorts`], if it needed one.
fn write_shorts_block(buf: &mut Vec<u8>, values: &[u16]) -> Result<(), Error> {
    if values.len() > 2 {
        for &val in values {
            write_u16(buf, val)?;
        }
    }
    Ok(())
}

/// Read a SHORT array from an IFD entry, inline or out-of-line.
fn read_shorts(data: &[u8], entry_off: usize) -> Result<Vec<u16>, Error> {
    let count = read_u32_at(data, entry_off + 4) as usize;
    let value = read_u32_at(data, entry_off + 8);
    if count <= 2 {
        return Ok((0..count).map(|i| (value >> (16 * i)) as u16).collect());
    }
    let offset = value as usize;
    if offset + count * 2 > data.len() {
        return Err(Error::Format("SHORT array outside file".into()));
    }
    Ok((0..count)
        .map(|i| read_u16_at(data, offset + i * 2))
        .collect())
}

/// Read StripOffsets / StripByteCounts (SHORT or LONG) from an IFD entry.
fn read_offset_array(data: &[u8], entry_off: usize) -> Result<Vec<u32>, Error> {
    let typ = read_u16_at(data, entry_off + 2);
    let count = read_u32_at(data, entry_off + 4) as usize;
    if count == 0 {
        return Ok(Vec::new());
    }
    let elem_size: usize = match typ {
        3 => 2,
        4 => 4,
        _ => {
            return Err(Error::Format(format!(
                "unsupported offset array type {typ}"
            )));
        }
    };
    let inline_n = 4 / elem_size;
    if count <= inline_n {
        let mut out = Vec::with_capacity(count);
        for i in 0..count {
            let at = entry_off + 8 + i * elem_size;
            let v = if elem_size == 2 {
                u32::from(read_u16_at(data, at))
            } else {
                read_u32_at(data, at)
            };
            out.push(v);
        }
        return Ok(out);
    }
    let offset = read_u32_at(data, entry_off + 8) as usize;
    if offset + count * elem_size > data.len() {
        return Err(Error::Format("offset array outside file".into()));
    }
    let mut out = Vec::with_capacity(count);
    for i in 0..count {
        let at = offset + i * elem_size;
        let v = if elem_size == 2 {
            u32::from(read_u16_at(data, at))
        } else {
            read_u32_at(data, at)
        };
        out.push(v);
    }
    Ok(out)
}

fn write_u16(buf: &mut Vec<u8>, val: u16) -> Result<(), Error> {
    buf.write_all(&val.to_le_bytes())?;
    Ok(())
}

fn write_u32(buf: &mut Vec<u8>, val: u32) -> Result<(), Error> {
    buf.write_all(&val.to_le_bytes())?;
    Ok(())
}

fn write_f64(buf: &mut Vec<u8>, val: f64) -> Result<(), Error> {
    buf.write_all(&val.to_le_bytes())?;
    Ok(())
}

fn write_ifd_entry(
    buf: &mut Vec<u8>,
    tag: u16,
    typ: u16,
    count: u32,
    value: u32,
) -> Result<(), Error> {
    write_u16(buf, tag)?;
    write_u16(buf, typ)?;
    write_u32(buf, count)?;
    write_u32(buf, value)?;
    Ok(())
}

fn read_u16_at(data: &[u8], offset: usize) -> u16 {
    u16::from_le_bytes([data[offset], data[offset + 1]])
}

fn read_u32_at(data: &[u8], offset: usize) -> u32 {
    u32::from_le_bytes([
        data[offset],
        data[offset + 1],
        data[offset + 2],
        data[offset + 3],
    ])
}

fn read_f64_at(data: &[u8], offset: usize) -> f64 {
    let bytes: [u8; 8] = data[offset..offset + 8].try_into().unwrap();
    f64::from_le_bytes(bytes)
}

#[cfg(test)]
pub(crate) fn user_defined_lcc_keys() -> GeoKeyDirectory {
    // libgeotiff key ids for a two-parallel Lambert conformal conic on WGS 84 with no EPSG code
    let short = |id, value| GeoKey {
        id,
        value: GeoKeyValue::Short(value),
    };
    let double = |id, value| GeoKey {
        id,
        value: GeoKeyValue::Doubles(vec![value]),
    };
    let ascii = |id, text: &str| GeoKey {
        id,
        value: GeoKeyValue::Ascii(text.into()),
    };
    GeoKeyDirectory {
        keys: vec![
            short(1024, 1),
            short(1025, 1),
            ascii(1026, "Daymet LCC"),
            short(2048, 4326),
            ascii(2049, "WGS 84"),
            short(2054, 9102),
            short(3072, 32767),
            short(3074, 32767),
            short(3075, 8),
            short(3076, 9001),
            double(3078, 25.0),
            double(3079, 60.0),
            double(3084, -100.0),
            double(3085, 42.5),
            double(3086, 0.0),
            double(3087, 0.0),
        ],
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn test_geotiff_roundtrip() {
        let data = vec![1.0, 2.0, 3.0, 4.0, 5.0, 6.0];
        let raster = Raster::from_vec(3, 2, data.clone(), 10.0, -9999.0).unwrap();

        let meta = GeoTiffMetadata {
            origin_x: 500000.0,
            origin_y: 4500000.0,
            pixel_width: 10.0,
            pixel_height: 10.0,
            geo_keys: GeoKeyDirectory::projected(32632),
        };

        let mut buf = Vec::new();
        write_geotiff(&raster, &meta, &mut buf).unwrap();

        let (read_raster, read_meta) = read_geotiff(&buf).unwrap();
        assert_eq!(read_raster.width(), 3);
        assert_eq!(read_raster.height(), 2);
        assert!((read_meta.origin_x - 500000.0).abs() < 1e-6);
        assert!((read_meta.origin_y - 4500000.0).abs() < 1e-6);
        assert!((read_meta.pixel_width - 10.0).abs() < 1e-6);
        assert_eq!(read_meta.geo_keys.epsg(), Some(32632));

        for row in 0..2 {
            for col in 0..3 {
                let expected = data[row * 3 + col];
                let actual = read_raster.get(row, col).unwrap();
                assert!(
                    (actual - expected).abs() < 1e-10,
                    "mismatch at ({},{}): expected {}, got {}",
                    row,
                    col,
                    expected,
                    actual
                );
            }
        }
    }

    #[test]
    fn test_geotiff_geographic_crs() {
        let raster = Raster::from_vec(2, 2, vec![0.0; 4], 1.0, -9999.0).unwrap();
        let meta = GeoTiffMetadata {
            origin_x: -180.0,
            origin_y: 90.0,
            pixel_width: 1.0,
            pixel_height: 1.0,
            geo_keys: GeoKeyDirectory::geographic(4326),
        };

        let mut buf = Vec::new();
        write_geotiff(&raster, &meta, &mut buf).unwrap();
        let (_, read_meta) = read_geotiff(&buf).unwrap();
        assert_eq!(read_meta.geo_keys.epsg(), Some(4326));
    }

    fn utm_meta() -> GeoTiffMetadata {
        GeoTiffMetadata {
            origin_x: 500000.0,
            origin_y: 4500000.0,
            pixel_width: 10.0,
            pixel_height: 10.0,
            geo_keys: GeoKeyDirectory::projected(32632),
        }
    }

    /// Find an IFD entry and return its (count, value field).
    fn ifd_tag(data: &[u8], tag: u16) -> Option<(u32, u32)> {
        let ifd = read_u32_at(data, 4) as usize;
        let entries = read_u16_at(data, ifd) as usize;
        (0..entries)
            .map(|i| ifd + 2 + i * 12)
            .find(|&off| read_u16_at(data, off) == tag)
            .map(|off| (read_u32_at(data, off + 4), read_u32_at(data, off + 8)))
    }

    fn band_of(values: Vec<f64>) -> Raster {
        Raster::from_vec(3, 2, values, 10.0, -9999.0).unwrap()
    }

    fn assert_bands_eq(expected: &[Vec<f64>], actual: &BandedRaster) {
        assert_eq!(actual.band_count(), expected.len());
        for (b, values) in expected.iter().enumerate() {
            let band = actual.band(b).unwrap();
            for row in 0..actual.height() {
                for col in 0..actual.width() {
                    let want = values[row * actual.width() + col];
                    let got = band.get(row, col).unwrap();
                    assert_eq!(got, want, "band {b} at ({row},{col})");
                }
            }
        }
    }

    #[test]
    fn test_geotiff_bands_rgb_u8_roundtrip() {
        let bands = vec![
            vec![0.0, 255.0, 12.0, 30.0, 200.0, 7.0],
            vec![1.0, 2.0, 3.0, 4.0, 5.0, 6.0],
            vec![250.0, 240.0, 230.0, 220.0, 210.0, 200.0],
        ];
        let raster = BandedRaster::with_names(
            bands.iter().cloned().map(band_of).collect(),
            vec!["red".into(), "green".into(), "blue".into()],
        )
        .unwrap();

        let mut buf = Vec::new();
        write_geotiff_bands(&raster, &utm_meta(), SampleFormat::U8, &mut buf).unwrap();

        assert_eq!(
            ifd_tag(&buf, 262).unwrap().1,
            2,
            "photometric should be RGB"
        );
        assert_eq!(ifd_tag(&buf, 284).unwrap().1, 1, "chunky planar config");
        assert_eq!(ifd_tag(&buf, 258).unwrap().0, 3, "3 BitsPerSample values");
        assert!(ifd_tag(&buf, 338).is_none(), "no extra samples for RGB");

        let (read, meta) = read_geotiff_bands(&buf).unwrap();
        assert_eq!(read.width(), 3);
        assert_eq!(read.height(), 2);
        assert_bands_eq(&bands, &read);
        assert_eq!(meta.origin_x, 500000.0);
        assert_eq!(meta.origin_y, 4500000.0);
        assert_eq!(meta.pixel_width, 10.0);
        assert_eq!(meta.pixel_height, 10.0);
        assert_eq!(meta.geo_keys.epsg(), Some(32632));
        // names live in memory only
        assert_eq!(read.band_name(0), None);
    }

    #[test]
    fn test_geotiff_bands_rgba_u8_roundtrip() {
        let bands = vec![
            vec![10.0, 20.0, 30.0, 40.0, 50.0, 60.0],
            vec![11.0, 21.0, 31.0, 41.0, 51.0, 61.0],
            vec![12.0, 22.0, 32.0, 42.0, 52.0, 62.0],
            vec![0.0, 255.0, 128.0, 64.0, 32.0, 16.0],
        ];
        let raster = BandedRaster::new(bands.iter().cloned().map(band_of).collect()).unwrap();

        let mut buf = Vec::new();
        write_geotiff_bands(&raster, &utm_meta(), SampleFormat::U8, &mut buf).unwrap();

        let (count, value) = ifd_tag(&buf, 338).expect("ExtraSamples tag");
        assert_eq!(count, 1);
        assert_eq!(value, 2, "unassociated alpha");
        assert_eq!(ifd_tag(&buf, 277).unwrap().1, 4);

        let (read, meta) = read_geotiff_bands(&buf).unwrap();
        assert_bands_eq(&bands, &read);
        assert_eq!(meta.geo_keys.epsg(), Some(32632));
    }

    #[test]
    fn test_geotiff_bands_f64_roundtrip() {
        let bands = vec![
            vec![1.5, -2.25, 3.0e10, 4.125, -9999.0, 6.5],
            vec![0.1, 0.2, 0.3, 0.4, 0.5, 0.6],
        ];
        let raster = BandedRaster::new(bands.iter().cloned().map(band_of).collect()).unwrap();

        let mut buf = Vec::new();
        write_geotiff_bands(&raster, &utm_meta(), SampleFormat::F64, &mut buf).unwrap();

        assert_eq!(
            ifd_tag(&buf, 262).unwrap().1,
            1,
            "two bands are min-is-black"
        );
        // two shorts pack into the entry itself
        assert_eq!(ifd_tag(&buf, 339).unwrap(), (2, 3 | (3 << 16)));
        let (count, value) = ifd_tag(&buf, 338).expect("ExtraSamples tag");
        assert_eq!((count, value), (1, 0), "second band is unspecified data");

        let (read, _) = read_geotiff_bands(&buf).unwrap();
        assert_bands_eq(&bands, &read);
    }

    #[test]
    fn test_geotiff_bands_u8_clamps_out_of_range() {
        let raster =
            BandedRaster::new(vec![band_of(vec![300.0, -5.0, 12.6, f64::NAN, 255.0, 0.4])])
                .unwrap();

        let mut buf = Vec::new();
        write_geotiff_bands(&raster, &utm_meta(), SampleFormat::U8, &mut buf).unwrap();

        let (read, _) = read_geotiff_bands(&buf).unwrap();
        assert_bands_eq(&[vec![255.0, 0.0, 13.0, 0.0, 255.0, 0.0]], &read);
    }

    #[test]
    fn test_geotiff_bands_reads_single_band_write_geotiff_output() {
        let values = vec![1.5, -2.25, 3.0, 4.125, -9999.0, 6.5];
        let mut buf = Vec::new();
        write_geotiff(&band_of(values.clone()), &utm_meta(), &mut buf).unwrap();

        let (read, meta) = read_geotiff_bands(&buf).unwrap();
        assert_bands_eq(&[values], &read);
        assert_eq!(meta.geo_keys.epsg(), Some(32632));
    }

    #[test]
    fn sample_format_names_and_tiff_pairs_agree() {
        for format in SampleFormat::ALL {
            assert_eq!(SampleFormat::from_name(format.name()), Some(format));
            assert_eq!(
                SampleFormat::from_tiff(format.bits(), format.tag_value()),
                Some(format)
            );
        }
        assert_eq!(SampleFormat::from_name("float64"), None);
        assert_eq!(SampleFormat::from_tiff(24, 1), None);
    }

    #[test]
    fn test_geotiff_bands_roundtrip_every_format() {
        for format in SampleFormat::ALL {
            // inside every format's range, and exact in f32
            let values = vec![0.0, 12.0, 100.0, 5.0, 64.0, 1.0];
            let raster = BandedRaster::new(vec![band_of(values.clone())]).unwrap();

            let mut buf = Vec::new();
            write_geotiff_bands(&raster, &utm_meta(), format, &mut buf).unwrap();
            assert_eq!(
                ifd_tag(&buf, 258).unwrap().1,
                u32::from(format.bits()),
                "{} bits",
                format.name()
            );
            assert_eq!(
                ifd_tag(&buf, 339).unwrap().1,
                u32::from(format.tag_value()),
                "{} sample format",
                format.name()
            );

            let (read, _) = read_geotiff_bands(&buf).unwrap();
            assert_bands_eq(&[values], &read);
        }
    }

    #[test]
    fn test_geotiff_bands_signed_samples_survive() {
        let values = vec![-128.0, -1.0, 0.0, 1.0, 127.0, -64.0];
        let raster = BandedRaster::new(vec![band_of(values.clone())]).unwrap();
        let mut buf = Vec::new();
        write_geotiff_bands(&raster, &utm_meta(), SampleFormat::I8, &mut buf).unwrap();
        let (read, _) = read_geotiff_bands(&buf).unwrap();
        assert_bands_eq(&[values], &read);
    }

    #[test]
    fn test_geotiff_bands_truncated_is_error() {
        let raster = BandedRaster::new(vec![band_of(vec![1.0; 6]), band_of(vec![2.0; 6])]).unwrap();
        let mut buf = Vec::new();
        write_geotiff_bands(&raster, &utm_meta(), SampleFormat::U8, &mut buf).unwrap();
        buf.truncate(buf.len() - 4);
        assert!(read_geotiff_bands(&buf).is_err());
    }

    #[test]
    fn test_read_geotiff_u16_uncompressed_values_match() {
        let values = vec![0.0, 1.0, 255.0, 256.0, 1000.0, 65535.0];
        let raster = BandedRaster::new(vec![band_of(values.clone())]).unwrap();
        let mut buf = Vec::new();
        write_geotiff_bands(&raster, &utm_meta(), SampleFormat::U16, &mut buf).unwrap();

        let (read, meta) = read_geotiff(&buf).unwrap();
        assert_eq!(read.width(), 3);
        assert_eq!(read.height(), 2);
        assert_eq!(meta.geo_keys.epsg(), Some(32632));
        for row in 0..2 {
            for col in 0..3 {
                assert_eq!(
                    read.get(row, col),
                    Some(values[row * 3 + col]),
                    "mismatch at ({row},{col})"
                );
            }
        }
    }

    #[test]
    fn test_read_geotiff_rejects_compressed() {
        let raster = Raster::from_vec(2, 2, vec![1.0; 4], 1.0, -9999.0).unwrap();
        let mut buf = Vec::new();
        write_geotiff(&raster, &utm_meta(), &mut buf).unwrap();
        let ifd = read_u32_at(&buf, 4) as usize;
        let entries = read_u16_at(&buf, ifd) as usize;
        for i in 0..entries {
            let off = ifd + 2 + i * 12;
            if read_u16_at(&buf, off) == 259 {
                buf[off + 8] = 5;
                buf[off + 9] = 0;
                buf[off + 10] = 0;
                buf[off + 11] = 0;
            }
        }
        assert!(read_geotiff(&buf).is_err());
    }

    #[test]
    fn pixel_is_point_moves_the_origin_from_the_pixel_center_to_its_corner() {
        let mut buf = Vec::new();
        write_geotiff(&band_of(vec![1.0; 6]), &pixel_is_point_meta(), &mut buf).unwrap();

        let (_, meta) = read_geotiff(&buf).unwrap();
        assert_eq!(meta.origin_x, 499995.0);
        assert_eq!(meta.origin_y, 4500005.0);
        assert_eq!(meta.pixel_width, 10.0);
        assert_eq!(meta.geo_keys.epsg(), Some(32632));
        assert_eq!(
            meta.geo_keys.short(GT_RASTER_TYPE_KEY),
            Some(RASTER_PIXEL_IS_AREA),
            "the origin is the pixel corner now, so a copy must say PixelIsArea"
        );

        let mut copy = Vec::new();
        write_geotiff(&band_of(vec![1.0; 6]), &meta, &mut copy).unwrap();
        let (_, copied) = read_geotiff(&copy).unwrap();
        assert_eq!(copied.origin_x, 499995.0);
        assert_eq!(copied.origin_y, 4500005.0);
    }

    fn pixel_is_point_meta() -> GeoTiffMetadata {
        let short = |id, value| GeoKey {
            id,
            value: GeoKeyValue::Short(value),
        };
        GeoTiffMetadata {
            geo_keys: GeoKeyDirectory {
                keys: vec![
                    short(GT_MODEL_TYPE_KEY, MODEL_TYPE_PROJECTED),
                    short(GT_RASTER_TYPE_KEY, RASTER_PIXEL_IS_POINT),
                    short(PROJECTED_CRS_KEY, 32632),
                ],
            },
            ..utm_meta()
        }
    }

    #[test]
    fn tiepoint_raster_position_moves_the_origin_to_the_first_pixel() {
        let tiepoint_at_raster_3_2 = |meta: &GeoTiffMetadata| {
            let mut buf = Vec::new();
            write_geotiff(&band_of(vec![1.0; 6]), meta, &mut buf).unwrap();
            let tiepoint_at = ifd_tag(&buf, 33922).unwrap().1 as usize;
            buf[tiepoint_at..tiepoint_at + 8].copy_from_slice(&3.0f64.to_le_bytes());
            buf[tiepoint_at + 8..tiepoint_at + 16].copy_from_slice(&2.0f64.to_le_bytes());
            buf
        };

        let (_, meta) = read_geotiff(&tiepoint_at_raster_3_2(&utm_meta())).unwrap();
        assert_eq!(meta.origin_x, 499970.0);
        assert_eq!(meta.origin_y, 4500020.0);

        let (_, meta) = read_geotiff(&tiepoint_at_raster_3_2(&pixel_is_point_meta())).unwrap();
        assert_eq!(meta.origin_x, 499965.0);
        assert_eq!(meta.origin_y, 4500025.0);
    }

    #[test]
    fn user_defined_keys_are_written_as_the_standard_lays_them_out_and_read_back() {
        let meta = GeoTiffMetadata {
            geo_keys: user_defined_lcc_keys(),
            ..utm_meta()
        };
        let mut buf = Vec::new();
        write_geotiff(&band_of(vec![1.0; 6]), &meta, &mut buf).unwrap();

        let keys_at = ifd_tag(&buf, 34735).unwrap().1 as usize;
        let key = |index: usize| -> [u16; 4] {
            let at = keys_at + 8 + index * 8;
            [0, 2, 4, 6].map(|step| read_u16_at(&buf, at + step))
        };
        assert_eq!(
            [0, 2, 4, 6].map(|step| read_u16_at(&buf, keys_at + step)),
            [1, 1, 0, 16]
        );
        assert_eq!(key(2), [1026, 34737, 11, 0], "text plus its pipe");
        assert_eq!(key(4), [2049, 34737, 7, 11]);
        assert_eq!(key(6), [3072, 0, 1, 32767]);
        assert_eq!(key(10), [3078, 34736, 1, 0]);
        assert_eq!(key(15), [3087, 34736, 1, 5]);
        let (doubles_count, doubles_at) = ifd_tag(&buf, 34736).unwrap();
        assert_eq!(doubles_count, 6);
        assert_eq!(read_f64_at(&buf, doubles_at as usize + 3 * 8), 42.5);
        let (ascii_count, ascii_at) = ifd_tag(&buf, 34737).unwrap();
        let ascii = &buf[ascii_at as usize..(ascii_at + ascii_count) as usize];
        assert_eq!(ascii, b"Daymet LCC|WGS 84|\0");

        let (_, read) = read_geotiff(&buf).unwrap();
        assert_eq!(read.geo_keys, user_defined_lcc_keys());
        assert_eq!(read.geo_keys.epsg(), None);

        let mut copy = Vec::new();
        write_geotiff(&band_of(vec![1.0; 6]), &read, &mut copy).unwrap();
        assert_eq!(
            copy, buf,
            "a copy written from read metadata carries the same keys"
        );
    }

    #[test]
    fn user_defined_keys_survive_the_multi_band_writer_and_short_text_sits_in_the_entry() {
        let mut geo_keys = user_defined_lcc_keys();
        geo_keys.keys[2].value = GeoKeyValue::Ascii("A".into());
        geo_keys.keys.retain(|key| key.id != 2049);
        let meta = GeoTiffMetadata {
            geo_keys,
            ..utm_meta()
        };
        let raster = BandedRaster::new(vec![band_of(vec![1.0; 6]); 3]).unwrap();
        let mut buf = Vec::new();
        write_geotiff_bands(&raster, &meta, SampleFormat::U8, &mut buf).unwrap();

        // "A|" and the closing nul fit the four bytes of the entry
        assert_eq!(
            ifd_tag(&buf, 34737).unwrap(),
            (3, u32::from_le_bytes(*b"A|\0\0"))
        );
        let (_, read) = read_geotiff_bands(&buf).unwrap();
        assert_eq!(read.geo_keys, meta.geo_keys);
        assert_eq!(read.geo_keys.epsg(), None);
    }

    #[test]
    fn epsg_is_the_projected_code_and_only_then_the_geodetic_one() {
        let short = |id, value| GeoKey {
            id,
            value: GeoKeyValue::Short(value),
        };
        let epsg = |keys: Vec<GeoKey>| GeoKeyDirectory { keys }.epsg();
        assert_eq!(epsg(vec![short(1024, 1), short(3072, 32632)]), Some(32632));
        assert_eq!(epsg(vec![short(1024, 2), short(2048, 4326)]), Some(4326));
        assert_eq!(epsg(vec![short(1024, 3), short(2048, 4978)]), Some(4978));
        assert_eq!(epsg(vec![short(1024, 1), short(2048, 4326)]), None);
        assert_eq!(epsg(vec![short(2048, 4326), short(3072, 32767)]), None);
        assert_eq!(epsg(vec![short(1024, 2), short(2048, 32767)]), None);
        assert_eq!(epsg(vec![short(1024, 2), short(2048, 0)]), None);
        assert_eq!(epsg(vec![short(1024, 2), short(2048, 40000)]), None);
        assert_eq!(epsg(Vec::new()), None);
        assert_eq!(GeoKeyDirectory::projected(3857).epsg(), Some(3857));
        assert_eq!(GeoKeyDirectory::geographic(4258).epsg(), Some(4258));
    }

    #[test]
    fn the_caller_states_the_kind_whatever_range_the_code_is_in() {
        let short = |id, value| GeoKey {
            id,
            value: GeoKeyValue::Short(value),
        };
        // epsg 7844 is GDA2020 geographic, 4087 is WGS 84 / World Equidistant Cylindrical
        assert_eq!(
            GeoKeyDirectory::geographic(7844).keys,
            vec![short(1024, 2), short(2048, 7844)]
        );
        assert_eq!(
            GeoKeyDirectory::projected(4087).keys,
            vec![short(1024, 1), short(3072, 4087)]
        );
    }

    #[test]
    fn writing_refuses_keys_the_directory_cannot_hold() {
        let refused = |geo_keys: GeoKeyDirectory| {
            let meta = GeoTiffMetadata {
                geo_keys,
                ..utm_meta()
            };
            write_geotiff(&band_of(vec![1.0; 6]), &meta, &mut Vec::new()).unwrap_err()
        };
        let mut twice = user_defined_lcc_keys();
        twice.keys.push(twice.keys[0].clone());
        assert!(
            refused(twice)
                .to_string()
                .contains("geokey 1024 appears twice")
        );

        let mut nul = user_defined_lcc_keys();
        nul.keys[2].value = GeoKeyValue::Ascii("a\0b".into());
        assert!(refused(nul).to_string().contains("geokey 1026"));
    }

    #[test]
    fn a_pipe_inside_a_citation_round_trips() {
        let mut geo_keys = user_defined_lcc_keys();
        geo_keys.keys[2].value = GeoKeyValue::Ascii("GCS Name = unknown|Primem = Greenwich".into());
        let meta = GeoTiffMetadata {
            geo_keys: geo_keys.clone(),
            ..utm_meta()
        };
        let mut buf = Vec::new();
        write_geotiff(&band_of(vec![1.0; 6]), &meta, &mut buf).unwrap();
        let (_, read) = read_geotiff(&buf).unwrap();
        assert_eq!(read.geo_keys, geo_keys);
    }

    #[test]
    fn test_read_geotiff_u16_multiple_strips() {
        let values = vec![0.0, 1.0, 255.0, 256.0, 1000.0, 65535.0];
        let raster = BandedRaster::new(vec![band_of(values.clone())]).unwrap();
        let mut buf = Vec::new();
        write_geotiff_bands(&raster, &utm_meta(), SampleFormat::U16, &mut buf).unwrap();

        let strip0 = ifd_tag(&buf, 273).unwrap().1;
        let row_bytes = 3 * 2;
        let strip1 = strip0 + row_bytes;
        let offsets_at = buf.len() as u32;
        buf.extend_from_slice(&strip0.to_le_bytes());
        buf.extend_from_slice(&strip1.to_le_bytes());
        let counts_at = buf.len() as u32;
        buf.extend_from_slice(&row_bytes.to_le_bytes());
        buf.extend_from_slice(&row_bytes.to_le_bytes());

        let ifd = read_u32_at(&buf, 4) as usize;
        let entries = read_u16_at(&buf, ifd) as usize;
        for i in 0..entries {
            let off = ifd + 2 + i * 12;
            match read_u16_at(&buf, off) {
                273 => {
                    buf[off + 4..off + 8].copy_from_slice(&2u32.to_le_bytes());
                    buf[off + 8..off + 12].copy_from_slice(&offsets_at.to_le_bytes());
                }
                278 => {
                    buf[off + 8..off + 12].copy_from_slice(&1u32.to_le_bytes());
                }
                279 => {
                    buf[off + 4..off + 8].copy_from_slice(&2u32.to_le_bytes());
                    buf[off + 8..off + 12].copy_from_slice(&counts_at.to_le_bytes());
                }
                _ => {}
            }
        }

        let (read, _) = read_geotiff(&buf).unwrap();
        for row in 0..2 {
            for col in 0..3 {
                assert_eq!(read.get(row, col), Some(values[row * 3 + col]));
            }
        }
    }

    #[test]
    fn typed_bands_widen_their_sentinel_to_nan_and_lend_f64_rasters() {
        let band = TypedBand::I16 {
            samples: SampleGrid::new(2, 2, 10.0, vec![-5, 7, -32768, 0]).unwrap(),
            nodata: Some(-32768),
        };
        let raster = band.to_raster();
        assert!(matches!(raster, Cow::Owned(_)));
        assert_eq!(&raster.data()[..2], &[-5.0, 7.0]);
        assert!(raster.data()[2].is_nan());
        assert_eq!(raster.data()[3], 0.0);
        assert_eq!(raster.cell_size, 10.0);
        assert!(band.is_absent(2));
        assert!(!band.is_absent(3));
        assert_eq!(band.integer_nodata(), Some(-32768.0));

        let unmarked = TypedBand::U8 {
            samples: SampleGrid::new(1, 1, 1.0, vec![0]).unwrap(),
            nodata: None,
        };
        assert!(!unmarked.is_absent(0));
        assert_eq!(unmarked.to_raster().data(), &[0.0]);

        let floats = TypedBand::F32(SampleGrid::new(2, 1, 1.0, vec![1.25, f32::NAN]).unwrap());
        assert_eq!(floats.to_raster().data()[0], 1.25);
        assert!(floats.is_absent(1));

        let wide = Raster::from_vec(2, 1, vec![1.5, f64::NAN], 1.0, f64::NAN).unwrap();
        let band = TypedBand::F64(wide);
        assert!(matches!(band.to_raster(), Cow::Borrowed(_)));
        assert!(band.is_absent(1));
        assert_eq!(band.format(), SampleFormat::F64);

        assert!(SampleGrid::new(2, 2, 1.0, vec![0u8; 3]).is_err());
    }
}
