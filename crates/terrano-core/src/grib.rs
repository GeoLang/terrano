use crate::Error;
use std::io::{BufReader, ErrorKind, Read, Seek, SeekFrom};

const MISSING_U32: u32 = u32::MAX;

#[derive(Debug, Clone)]
pub struct GribField {
    pub discipline: u8,
    pub reference_time: GribTime,
    pub grid_definition: GridDefinition,
    pub product_definition: ProductDefinition,
    pub packing: PackingType,
    pub simple_packing: Option<SimplePacking>,
    pub packed_value_count: usize,
    pub bitmap: GribBitmap,
    pub data_offset: u64,
    pub data_length: usize,
}

#[derive(Debug, Clone)]
pub struct GribTime {
    pub year: u16,
    pub month: u8,
    pub day: u8,
    pub hour: u8,
    pub minute: u8,
    pub second: u8,
}

#[derive(Debug, Clone)]
pub struct GridDefinition {
    pub template: GridTemplate,
    pub point_count: usize,
    pub lat_lon: Option<LatLonGrid>,
}

#[derive(Debug, Clone, Copy, PartialEq)]
pub struct LatLonGrid {
    pub ni: u32,
    pub nj: u32,
    pub lat_first: f64,
    pub lon_first: f64,
    pub lat_last: f64,
    pub lon_last: f64,
    pub di: f64,
    pub dj: f64,
    pub scan_mode: u8,
}

#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum GridTemplate {
    LatLon,
    RotatedLatLon,
    Mercator,
    PolarStereographic,
    LambertConformal,
    GaussianLatLon,
    Unknown(u16),
}

#[derive(Debug, Clone)]
pub struct ProductDefinition {
    pub parameter_category: u8,
    pub parameter_number: u8,
    pub generating_process: u8,
    pub forecast_time: i32,
    pub time_unit: TimeUnit,
    pub level_type: u8,
    pub level_value: Option<f64>,
}

#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum TimeUnit {
    Minute,
    Hour,
    Day,
    Month,
    Year,
    Unknown(u8),
}

#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum PackingType {
    Simple,
    ComplexPacking,
    ComplexPackingWithSpatialDiff,
    Jpeg2000,
    Png,
    Unknown(u16),
}

#[derive(Debug, Clone, Copy)]
pub struct SimplePacking {
    pub reference_value: f32,
    pub binary_scale: i16,
    pub decimal_scale: i16,
    pub bits_per_value: u8,
}

#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum GribBitmap {
    Absent,
    Present { offset: u64, length: usize },
    Predefined(u8),
}

impl GridTemplate {
    pub fn number(self) -> u16 {
        match self {
            Self::LatLon => 0,
            Self::RotatedLatLon => 1,
            Self::Mercator => 10,
            Self::PolarStereographic => 20,
            Self::LambertConformal => 30,
            Self::GaussianLatLon => 40,
            Self::Unknown(n) => n,
        }
    }
}

impl PackingType {
    pub fn number(self) -> u16 {
        match self {
            Self::Simple => 0,
            Self::ComplexPacking => 2,
            Self::ComplexPackingWithSpatialDiff => 3,
            Self::Jpeg2000 => 40,
            Self::Png => 41,
            Self::Unknown(n) => n,
        }
    }
}

pub fn scan_grib<R: Read + Seek>(reader: &mut BufReader<R>) -> Result<Vec<GribField>, Error> {
    reader.seek(SeekFrom::Start(0))?;
    let mut fields = Vec::new();
    loop {
        let message_start = reader.stream_position()?;
        let mut magic = [0u8; 4];
        match reader.read_exact(&mut magic) {
            Ok(()) => {}
            Err(e) if e.kind() == ErrorKind::UnexpectedEof => break,
            Err(e) => return Err(e.into()),
        }
        if &magic != b"GRIB" {
            if !scan_to_grib(reader)? {
                break;
            }
            continue;
        }
        let mut indicator = [0u8; 12];
        reader.read_exact(&mut indicator)?;
        let discipline = indicator[2];
        let edition = indicator[3];
        if edition != 2 {
            return Err(Error::Format(format!(
                "message at byte {message_start} is GRIB edition {edition}, only edition 2 is read"
            )));
        }
        let message_end = message_start + u64::from_be_bytes(be_array(&indicator[4..12]));
        read_message_fields(reader, message_start, message_end, discipline, &mut fields)?;
        reader.seek(SeekFrom::Start(message_end))?;
    }
    Ok(fields)
}

pub fn decode_grib_field<R: Read + Seek>(
    reader: &mut BufReader<R>,
    field: &GribField,
) -> Result<Vec<f64>, Error> {
    let packing = match (field.packing, field.simple_packing) {
        (PackingType::Simple, Some(packing)) => packing,
        (other, _) => {
            return Err(Error::Format(format!(
                "GRIB2 data representation template 5.{} is not supported, only simple packing 5.0",
                other.number()
            )));
        }
    };
    let points = field.grid_definition.point_count;
    let present = match field.bitmap {
        GribBitmap::Absent => vec![true; points],
        GribBitmap::Present { offset, length } => {
            if length * 8 < points {
                return Err(Error::Format(format!(
                    "GRIB2 bitmap holds {} bits for {points} grid points",
                    length * 8
                )));
            }
            let bitmap = read_at(reader, offset, length)?;
            (0..points)
                .map(|point| bitmap[point / 8] & (0x80 >> (point % 8)) != 0)
                .collect()
        }
        GribBitmap::Predefined(indicator) => {
            return Err(Error::Format(format!(
                "GRIB2 predefined bitmap {indicator} is not supported"
            )));
        }
    };
    let present_count = present.iter().filter(|p| **p).count();
    if field.packed_value_count != present_count {
        return Err(Error::Format(format!(
            "GRIB2 field packs {} values for {present_count} grid points with data",
            field.packed_value_count
        )));
    }
    let bits = usize::from(packing.bits_per_value);
    if bits > 64 {
        return Err(Error::Format(format!(
            "GRIB2 field packs {bits} bits per value, past the 64 this reader takes"
        )));
    }
    let data = read_at(reader, field.data_offset, field.data_length)?;
    if data.len() * 8 < present_count * bits {
        return Err(Error::Format(format!(
            "GRIB2 data section holds {} bytes, {present_count} values of {bits} bits need more",
            data.len()
        )));
    }
    let reference = f64::from(packing.reference_value);
    let binary_scale = 2f64.powi(i32::from(packing.binary_scale));
    let decimal_scale = 10f64.powi(-i32::from(packing.decimal_scale));
    let mut packed_index = 0usize;
    let mut values = Vec::with_capacity(points);
    for has_value in present {
        if !has_value {
            values.push(f64::NAN);
            continue;
        }
        let raw = read_bits(&data, packed_index * bits, bits);
        values.push((reference + raw as f64 * binary_scale) * decimal_scale);
        packed_index += 1;
    }
    Ok(values)
}

// ─── Internal helpers ────────────────────────────────────────────────────────

fn scan_to_grib<R: Read + Seek>(reader: &mut BufReader<R>) -> Result<bool, Error> {
    // Scan up to 10KB forward looking for "GRIB"
    let mut buf = [0u8; 1];
    let mut pattern_idx = 0u8;
    let target = b"GRIB";
    for _ in 0..10240 {
        if reader.read_exact(&mut buf).is_err() {
            return Ok(false);
        }
        if buf[0] == target[pattern_idx as usize] {
            pattern_idx += 1;
            if pattern_idx == 4 {
                // Seek back to start of "GRIB"
                reader.seek(SeekFrom::Current(-4))?;
                return Ok(true);
            }
        } else {
            pattern_idx = 0;
        }
    }
    Ok(false)
}

fn read_message_fields<R: Read + Seek>(
    reader: &mut BufReader<R>,
    message_start: u64,
    message_end: u64,
    discipline: u8,
    fields: &mut Vec<GribField>,
) -> Result<(), Error> {
    let missing = |section: &str| {
        Error::Format(format!(
            "GRIB2 message at byte {message_start} has a field with no {section} section"
        ))
    };
    // grib2 carries sections 1 to 6 over to later fields of a message
    let mut reference_time = None;
    let mut grid_definition = None;
    let mut product_definition = None;
    let mut data_representation = None;
    let mut bitmap = None;
    let mut section_start = message_start + 16;
    loop {
        if section_start + 4 > message_end {
            return Err(Error::Format(format!(
                "GRIB2 message at byte {message_start} ends without 7777"
            )));
        }
        reader.seek(SeekFrom::Start(section_start))?;
        let mut header = [0u8; 4];
        reader.read_exact(&mut header)?;
        if &header == b"7777" {
            return Ok(());
        }
        let length = u64::from(u32::from_be_bytes(header));
        if length < 5 || section_start + length > message_end {
            return Err(Error::Format("GRIB2 section overruns message".into()));
        }
        let number = read_u8(reader)?;
        let body_start = section_start + 5;
        let body_length = (length - 5) as usize;
        match number {
            1 => {
                reference_time = Some(parse_identification(&read_at(
                    reader,
                    body_start,
                    body_length,
                )?)?)
            }
            3 => {
                grid_definition = Some(parse_grid_definition(&read_at(
                    reader,
                    body_start,
                    body_length,
                )?)?)
            }
            4 => {
                product_definition = Some(parse_product_definition(&read_at(
                    reader,
                    body_start,
                    body_length,
                )?)?)
            }
            5 => {
                data_representation = Some(parse_data_representation(&read_at(
                    reader,
                    body_start,
                    body_length,
                )?)?)
            }
            6 => {
                if body_length == 0 {
                    return Err(Error::Format(
                        "GRIB2 bitmap section has no indicator".into(),
                    ));
                }
                let indicator = read_u8(reader)?;
                bitmap = Some(match indicator {
                    255 => GribBitmap::Absent,
                    0 => GribBitmap::Present {
                        offset: body_start + 1,
                        length: body_length - 1,
                    },
                    // wmo code table 6.0: 254 reuses the bitmap an earlier field of the message defined
                    254 => match bitmap {
                        Some(earlier @ GribBitmap::Present { .. }) => earlier,
                        _ => {
                            return Err(Error::Format(format!(
                                "GRIB2 message at byte {message_start} reuses a bitmap no earlier field defined"
                            )));
                        }
                    },
                    other => GribBitmap::Predefined(other),
                });
            }
            7 => {
                let (packing, simple_packing, packed_value_count) =
                    data_representation.ok_or_else(|| missing("data representation"))?;
                fields.push(GribField {
                    discipline,
                    reference_time: reference_time
                        .clone()
                        .ok_or_else(|| missing("identification"))?,
                    grid_definition: grid_definition
                        .clone()
                        .ok_or_else(|| missing("grid definition"))?,
                    product_definition: product_definition
                        .clone()
                        .ok_or_else(|| missing("product definition"))?,
                    packing,
                    simple_packing,
                    packed_value_count,
                    bitmap: bitmap.ok_or_else(|| missing("bitmap"))?,
                    data_offset: body_start,
                    data_length: body_length,
                });
            }
            _ => {}
        }
        section_start += length;
    }
}

fn read_at<R: Read + Seek>(
    reader: &mut BufReader<R>,
    offset: u64,
    length: usize,
) -> Result<Vec<u8>, Error> {
    reader.seek(SeekFrom::Start(offset))?;
    let mut bytes = vec![0u8; length];
    reader.read_exact(&mut bytes)?;
    Ok(bytes)
}

fn parse_identification(body: &[u8]) -> Result<GribTime, Error> {
    if body.len() < 14 {
        return Err(Error::Format(
            "GRIB2 identification section too short".into(),
        ));
    }
    Ok(GribTime {
        year: u16_be(body, 7),
        month: body[9],
        day: body[10],
        hour: body[11],
        minute: body[12],
        second: body[13],
    })
}

fn parse_grid_definition(body: &[u8]) -> Result<GridDefinition, Error> {
    if body.len() < 9 {
        return Err(Error::Format(
            "GRIB2 grid definition section too short".into(),
        ));
    }
    let template = grid_template_from(u16_be(body, 7));
    let has_row_list = body[5] != 0;
    let lat_lon = match template {
        GridTemplate::LatLon if !has_row_list => parse_lat_lon(body)?,
        _ => None,
    };
    Ok(GridDefinition {
        template,
        point_count: u32_be(body, 1) as usize,
        lat_lon,
    })
}

fn parse_lat_lon(body: &[u8]) -> Result<Option<LatLonGrid>, Error> {
    if body.len() < 67 {
        return Err(Error::Format(format!(
            "GRIB2 grid template 3.0 takes 67 bytes after the section number, this one has {}",
            body.len()
        )));
    }
    let ni = u32_be(body, 25);
    let nj = u32_be(body, 29);
    let di = u32_be(body, 58);
    let dj = u32_be(body, 62);
    if [ni, nj, di, dj].contains(&MISSING_U32) {
        return Ok(None);
    }
    let basic_angle = u32_be(body, 33);
    let subdivisions = u32_be(body, 37);
    // wmo code table 3.0 note: a basic angle of zero means millionths of a degree
    let degrees_per_unit = match basic_angle {
        0 | MISSING_U32 => 1e-6,
        _ if subdivisions == 0 || subdivisions == MISSING_U32 => {
            return Err(Error::Format(format!(
                "GRIB2 basic angle {basic_angle} has no subdivisions"
            )));
        }
        _ => f64::from(basic_angle) / f64::from(subdivisions),
    };
    let degrees =
        |offset: usize| sign_magnitude(&body[offset..offset + 4]) as f64 * degrees_per_unit;
    Ok(Some(LatLonGrid {
        ni,
        nj,
        lat_first: degrees(41),
        lon_first: degrees(45),
        lat_last: degrees(50),
        lon_last: degrees(54),
        di: f64::from(di) * degrees_per_unit,
        dj: f64::from(dj) * degrees_per_unit,
        scan_mode: body[66],
    }))
}

fn parse_product_definition(body: &[u8]) -> Result<ProductDefinition, Error> {
    if body.len() < 6 {
        return Err(Error::Format(
            "GRIB2 product definition section too short".into(),
        ));
    }
    let mut product = ProductDefinition {
        parameter_category: body[4],
        parameter_number: body[5],
        generating_process: if body.len() > 6 { body[6] } else { 0 },
        forecast_time: 0,
        time_unit: TimeUnit::Hour,
        level_type: 0,
        level_value: None,
    };
    if body.len() >= 23 {
        product.time_unit = time_unit_from(body[12]);
        product.forecast_time = sign_magnitude(&body[13..17]) as i32;
        product.level_type = body[17];
        let scaled_value = u32_be(body, 19);
        product.level_value = match (body[18], scaled_value) {
            (0xFF, _) | (_, MISSING_U32) => None,
            (scale, value) => {
                let scale = sign_magnitude(&[scale]) as i32;
                Some(f64::from(value) * 10.0_f64.powi(-scale))
            }
        };
    }
    Ok(product)
}

fn parse_data_representation(
    body: &[u8],
) -> Result<(PackingType, Option<SimplePacking>, usize), Error> {
    if body.len() < 6 {
        return Err(Error::Format(
            "GRIB2 data representation section too short".into(),
        ));
    }
    let packed_value_count = u32_be(body, 0) as usize;
    let packing = packing_from(u16_be(body, 4));
    let simple = match packing {
        PackingType::Simple if body.len() < 15 => {
            return Err(Error::Format(
                "GRIB2 simple packing section too short".into(),
            ));
        }
        PackingType::Simple => Some(SimplePacking {
            reference_value: f32::from_be_bytes(be_array(&body[6..10])),
            binary_scale: sign_magnitude(&body[10..12]) as i16,
            decimal_scale: sign_magnitude(&body[12..14]) as i16,
            bits_per_value: body[14],
        }),
        _ => None,
    };
    Ok((packing, simple, packed_value_count))
}

fn grid_template_from(n: u16) -> GridTemplate {
    match n {
        0 => GridTemplate::LatLon,
        1 => GridTemplate::RotatedLatLon,
        10 => GridTemplate::Mercator,
        20 => GridTemplate::PolarStereographic,
        30 => GridTemplate::LambertConformal,
        40 => GridTemplate::GaussianLatLon,
        other => GridTemplate::Unknown(other),
    }
}

fn time_unit_from(n: u8) -> TimeUnit {
    match n {
        0 => TimeUnit::Minute,
        1 => TimeUnit::Hour,
        2 => TimeUnit::Day,
        3 => TimeUnit::Month,
        4 => TimeUnit::Year,
        other => TimeUnit::Unknown(other),
    }
}

fn packing_from(n: u16) -> PackingType {
    match n {
        0 => PackingType::Simple,
        2 => PackingType::ComplexPacking,
        3 => PackingType::ComplexPackingWithSpatialDiff,
        40 => PackingType::Jpeg2000,
        41 => PackingType::Png,
        other => PackingType::Unknown(other),
    }
}

fn read_bits(data: &[u8], start: usize, count: usize) -> u64 {
    let mut value = 0u64;
    for bit in start..start + count {
        let set = data[bit / 8] & (0x80 >> (bit % 8)) != 0;
        value = (value << 1) | u64::from(set);
    }
    value
}

// grib2 signed integers are a sign bit above a magnitude
fn sign_magnitude(bytes: &[u8]) -> i64 {
    let raw = bytes
        .iter()
        .fold(0u64, |acc, byte| (acc << 8) | u64::from(*byte));
    let sign_bit = 1u64 << (bytes.len() * 8 - 1);
    let magnitude = (raw & (sign_bit - 1)) as i64;
    if raw & sign_bit != 0 {
        -magnitude
    } else {
        magnitude
    }
}

fn read_u8<R: Read>(reader: &mut R) -> Result<u8, Error> {
    let mut buf = [0u8; 1];
    reader.read_exact(&mut buf)?;
    Ok(buf[0])
}

fn u16_be(data: &[u8], off: usize) -> u16 {
    u16::from_be_bytes([data[off], data[off + 1]])
}

fn u32_be(data: &[u8], off: usize) -> u32 {
    u32::from_be_bytes(be_array(&data[off..off + 4]))
}

fn be_array<const N: usize>(bytes: &[u8]) -> [u8; N] {
    let mut array = [0u8; N];
    array.copy_from_slice(bytes);
    array
}

#[cfg(test)]
mod tests {
    use super::*;
    use std::io::{BufReader, Cursor};

    const MICRODEGREES: i32 = 1_000_000;
    const COLUMNS: usize = 4;
    const ROWS: usize = 3;
    const POINTS: usize = COLUMNS * ROWS;
    const MISSING_POINTS: [usize; 2] = [5, 10];

    struct Grid {
        template: u16,
        first_lat: i32,
        first_lon: i32,
        scanning_mode: u8,
    }

    struct Packing {
        template: u16,
        packed_count: usize,
        reference: f32,
        binary_scale: i16,
        decimal_scale: i16,
        bits: u8,
    }

    fn section(number: u8, body: &[u8]) -> Vec<u8> {
        let mut out = ((body.len() + 5) as u32).to_be_bytes().to_vec();
        out.push(number);
        out.extend(body);
        out
    }

    fn sign_magnitude_32(value: i32) -> [u8; 4] {
        let magnitude = value.unsigned_abs();
        match value < 0 {
            true => (magnitude | 0x8000_0000).to_be_bytes(),
            false => magnitude.to_be_bytes(),
        }
    }

    fn sign_magnitude_16(value: i16) -> [u8; 2] {
        let magnitude = value.unsigned_abs();
        match value < 0 {
            true => (magnitude | 0x8000).to_be_bytes(),
            false => magnitude.to_be_bytes(),
        }
    }

    fn identification_section() -> Vec<u8> {
        let mut body = vec![0u8; 16];
        body[7..9].copy_from_slice(&2024u16.to_be_bytes());
        body[9] = 1;
        body[10] = 15;
        body[11] = 12;
        section(1, &body)
    }

    fn grid_section(grid: &Grid) -> Vec<u8> {
        let mut body = vec![0u8; 67];
        body[1..5].copy_from_slice(&(POINTS as u32).to_be_bytes());
        body[7..9].copy_from_slice(&grid.template.to_be_bytes());
        body[9] = 6;
        body[25..29].copy_from_slice(&(COLUMNS as u32).to_be_bytes());
        body[29..33].copy_from_slice(&(ROWS as u32).to_be_bytes());
        body[37..41].copy_from_slice(&MISSING_U32.to_be_bytes());
        body[41..45].copy_from_slice(&sign_magnitude_32(grid.first_lat));
        body[45..49].copy_from_slice(&sign_magnitude_32(grid.first_lon));
        body[49] = 0x30;
        body[58..62].copy_from_slice(&(MICRODEGREES as u32).to_be_bytes());
        body[62..66].copy_from_slice(&(MICRODEGREES as u32).to_be_bytes());
        body[66] = grid.scanning_mode;
        section(3, &body)
    }

    fn product_section() -> Vec<u8> {
        let mut body = vec![0u8; 29];
        body[12] = 1;
        body[13..17].copy_from_slice(&sign_magnitude_32(-6));
        body[17] = 103;
        body[19..23].copy_from_slice(&2u32.to_be_bytes());
        section(4, &body)
    }

    fn packing_section(packing: &Packing) -> Vec<u8> {
        let mut body = Vec::new();
        body.extend((packing.packed_count as u32).to_be_bytes());
        body.extend(packing.template.to_be_bytes());
        body.extend(packing.reference.to_be_bytes());
        body.extend(sign_magnitude_16(packing.binary_scale));
        body.extend(sign_magnitude_16(packing.decimal_scale));
        body.push(packing.bits);
        body.push(0);
        section(5, &body)
    }

    fn pack(values: &[u64], bits: usize) -> Vec<u8> {
        let mut out = vec![0u8; (values.len() * bits).div_ceil(8)];
        for (index, value) in values.iter().enumerate() {
            for bit in 0..bits {
                if (value >> (bits - 1 - bit)) & 1 == 1 {
                    let position = index * bits + bit;
                    out[position / 8] |= 0x80 >> (position % 8);
                }
            }
        }
        out
    }

    fn message(sections: &[Vec<u8>]) -> Vec<u8> {
        let mut out = b"GRIB\0\0\0\x02".to_vec();
        out.extend([0u8; 8]);
        out.extend(identification_section());
        for s in sections {
            out.extend(s);
        }
        out.extend(b"7777");
        let length = out.len() as u64;
        out[8..16].copy_from_slice(&length.to_be_bytes());
        out
    }

    fn present_points() -> Vec<usize> {
        (0..POINTS)
            .filter(|p| !MISSING_POINTS.contains(p))
            .collect()
    }

    fn bitmap_section() -> Vec<u8> {
        let mut flags = [0u8; 2];
        for point in present_points() {
            flags[point / 8] |= 0x80 >> (point % 8);
        }
        section(6, &[0, flags[0], flags[1]])
    }

    fn simple(bits: u8) -> Packing {
        Packing {
            template: 0,
            packed_count: present_points().len(),
            reference: 10.0,
            binary_scale: -1,
            decimal_scale: 1,
            bits,
        }
    }

    fn fixture() -> Vec<u8> {
        let present = present_points();
        let first = message(&[
            grid_section(&Grid {
                template: 0,
                first_lat: -MICRODEGREES,
                first_lon: 200 * MICRODEGREES,
                scanning_mode: 0x40,
            }),
            product_section(),
            packing_section(&simple(12)),
            bitmap_section(),
            section(
                7,
                &pack(
                    &present.iter().map(|p| *p as u64 * 3).collect::<Vec<_>>(),
                    12,
                ),
            ),
            grid_section(&Grid {
                template: 0,
                first_lat: MICRODEGREES,
                first_lon: 10 * MICRODEGREES,
                scanning_mode: 0x80,
            }),
            product_section(),
            packing_section(&simple(8)),
            section(6, &[254]),
            section(7, &pack(&(0..present.len() as u64).collect::<Vec<_>>(), 8)),
        ]);
        let second = message(&[
            grid_section(&Grid {
                template: 30,
                first_lat: 0,
                first_lon: 0,
                scanning_mode: 0,
            }),
            product_section(),
            packing_section(&Packing {
                template: 3,
                packed_count: POINTS,
                ..simple(8)
            }),
            section(6, &[255]),
            section(7, &[0u8; 12]),
        ]);
        [first, second].concat()
    }

    fn scanned() -> (BufReader<Cursor<Vec<u8>>>, Vec<GribField>) {
        let mut reader = BufReader::new(Cursor::new(fixture()));
        let fields = scan_grib(&mut reader).unwrap();
        (reader, fields)
    }

    fn unpacked(raw: u64) -> f64 {
        (10.0 + raw as f64 * 0.5) * 0.1
    }

    #[test]
    fn scan_reads_template_3_0_and_sign_magnitude_values() {
        let (_, fields) = scanned();
        assert_eq!(fields.len(), 3);
        let field = &fields[0];
        assert_eq!(field.reference_time.year, 2024);
        assert_eq!(field.grid_definition.template, GridTemplate::LatLon);
        assert_eq!(field.grid_definition.point_count, POINTS);
        let grid = field.grid_definition.lat_lon.unwrap();
        assert_eq!((grid.ni, grid.nj), (COLUMNS as u32, ROWS as u32));
        assert!((grid.lat_first + 1.0).abs() < 1e-9);
        assert!((grid.lon_first - 200.0).abs() < 1e-9);
        assert!((grid.di - 1.0).abs() < 1e-9);
        assert_eq!(grid.scan_mode, 0x40);
        let packing = field.simple_packing.unwrap();
        assert_eq!((packing.binary_scale, packing.decimal_scale), (-1, 1));
        assert_eq!(field.product_definition.forecast_time, -6);
        assert_eq!(field.product_definition.level_value, Some(2.0));
        assert_eq!(field.packed_value_count, POINTS - MISSING_POINTS.len());
        assert!(matches!(field.bitmap, GribBitmap::Present { .. }));
        assert_eq!(
            fields[2].grid_definition.template,
            GridTemplate::LambertConformal
        );
        assert!(fields[2].grid_definition.lat_lon.is_none());
    }

    #[test]
    fn decode_scales_twelve_bit_values_and_leaves_bitmap_holes_nan() {
        let (mut reader, fields) = scanned();
        let values = decode_grib_field(&mut reader, &fields[0]).unwrap();
        assert_eq!(values.len(), POINTS);
        for (point, value) in values.iter().enumerate() {
            if MISSING_POINTS.contains(&point) {
                assert!(value.is_nan(), "point {point} is {value}");
            } else {
                let expected = unpacked(point as u64 * 3);
                assert!(
                    (value - expected).abs() < 1e-9,
                    "point {point}: {value} vs {expected}"
                );
            }
        }
    }

    #[test]
    fn a_later_field_reuses_the_bitmap_and_takes_its_own_grid() {
        let (mut reader, fields) = scanned();
        let second = &fields[1];
        assert_eq!(second.bitmap, fields[0].bitmap);
        assert_eq!(second.grid_definition.lat_lon.unwrap().scan_mode, 0x80);
        let values = decode_grib_field(&mut reader, second).unwrap();
        let mut packed = 0u64;
        for (point, value) in values.iter().enumerate() {
            if MISSING_POINTS.contains(&point) {
                assert!(value.is_nan());
                continue;
            }
            assert!((value - unpacked(packed)).abs() < 1e-9);
            packed += 1;
        }
    }

    #[test]
    fn complex_packing_fails_naming_the_template() {
        let (mut reader, fields) = scanned();
        let error = decode_grib_field(&mut reader, &fields[2]).unwrap_err();
        assert!(error.to_string().contains("5.3"), "{error}");
    }

    #[test]
    fn a_bitmap_reuse_with_no_earlier_bitmap_fails() {
        let bytes = message(&[
            grid_section(&Grid {
                template: 0,
                first_lat: 0,
                first_lon: 0,
                scanning_mode: 0,
            }),
            product_section(),
            packing_section(&simple(8)),
            section(6, &[254]),
            section(7, &[0u8; 10]),
        ]);
        let error = scan_grib(&mut BufReader::new(Cursor::new(bytes))).unwrap_err();
        assert!(error.to_string().contains("reuses a bitmap"), "{error}");
    }

    #[test]
    fn a_zero_bit_field_is_its_reference_value() {
        let bytes = message(&[
            grid_section(&Grid {
                template: 0,
                first_lat: 0,
                first_lon: 0,
                scanning_mode: 0,
            }),
            product_section(),
            packing_section(&Packing {
                packed_count: POINTS,
                ..simple(0)
            }),
            section(6, &[255]),
            section(7, &[]),
        ]);
        let mut reader = BufReader::new(Cursor::new(bytes));
        let fields = scan_grib(&mut reader).unwrap();
        let values = decode_grib_field(&mut reader, &fields[0]).unwrap();
        assert_eq!(values, vec![unpacked(0); POINTS]);
    }

    #[test]
    fn grib_edition_1_fails() {
        let mut bytes = b"GRIB\0\0\x20\x01".to_vec();
        bytes.extend([0u8; 24]);
        let error = scan_grib(&mut BufReader::new(Cursor::new(bytes))).unwrap_err();
        assert!(error.to_string().contains("edition 1"), "{error}");
    }
}
