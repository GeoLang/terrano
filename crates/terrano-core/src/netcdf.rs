use crate::Error;
use std::collections::HashMap;
use std::io::{BufReader, Read, Seek, SeekFrom};

#[derive(Debug, Clone)]
pub struct NetCdfMetadata {
    pub dimensions: Vec<Dimension>,
    pub variables: Vec<Variable>,
    pub global_attributes: HashMap<String, AttributeValue>,
    pub record_count: usize,
    record_bytes: u64,
}

#[derive(Debug, Clone)]
pub struct Dimension {
    pub name: String,
    pub size: usize,
    pub is_unlimited: bool,
}

#[derive(Debug, Clone)]
pub struct Variable {
    pub name: String,
    pub data_type: DataType,
    pub dimensions: Vec<String>,
    pub attributes: HashMap<String, AttributeValue>,
    pub shape: Vec<usize>,
    pub begin: u64,
    pub is_record: bool,
}

#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum DataType {
    Byte,
    Short,
    Int,
    Float,
    Double,
    Char,
}

#[derive(Debug, Clone)]
pub enum AttributeValue {
    Text(String),
    Int(Vec<i32>),
    Float(Vec<f32>),
    Double(Vec<f64>),
    Short(Vec<i16>),
    Byte(Vec<i8>),
}

impl DataType {
    fn size_bytes(self) -> usize {
        match self {
            Self::Byte | Self::Char => 1,
            Self::Short => 2,
            Self::Int | Self::Float => 4,
            Self::Double => 8,
        }
    }

    fn from_nc_type(nc_type: u32) -> Result<DataType, Error> {
        match nc_type {
            1 => Ok(Self::Byte),
            2 => Ok(Self::Char),
            3 => Ok(Self::Short),
            4 => Ok(Self::Int),
            5 => Ok(Self::Float),
            6 => Ok(Self::Double),
            other => Err(Error::Format(format!(
                "NetCDF type {other} is not a classic format type"
            ))),
        }
    }
}

pub fn read_netcdf_metadata<R: Read + Seek>(
    reader: &mut BufReader<R>,
) -> Result<NetCdfMetadata, Error> {
    reader.seek(SeekFrom::Start(0))?;
    let mut magic = [0u8; 4];
    reader.read_exact(&mut magic)?;

    // Check magic: "CDF\x01" (classic) or "CDF\x02" (64-bit offset)
    if &magic[0..3] != b"CDF" || (magic[3] != 1 && magic[3] != 2) {
        return Err(Error::Format("not a valid NetCDF classic file".to_string()));
    }

    let version = magic[3];

    let record_count = read_u32(reader)?;
    // netcdf writes 0xFFFFFFFF here while a file is still being streamed
    if record_count == u32::MAX {
        return Err(Error::Format(
            "NetCDF record count is unset, the file was not closed".into(),
        ));
    }
    let record_count = record_count as usize;

    let dimensions = read_dim_list(reader, record_count)?;
    let global_attributes = read_att_list(reader)?;
    let variables = read_var_list(reader, &dimensions, version)?;

    // netcdf classic pads each record variable's slice to four bytes unless it is the only one
    let record_variables: Vec<&Variable> = variables.iter().filter(|v| v.is_record).collect();
    let single = record_variables.len() == 1;
    let record_bytes = record_variables
        .iter()
        .map(|v| {
            let bytes = (v.shape[1..].iter().product::<usize>() * v.data_type.size_bytes()) as u64;
            if single {
                bytes
            } else {
                bytes.next_multiple_of(4)
            }
        })
        .sum();

    Ok(NetCdfMetadata {
        dimensions,
        variables,
        global_attributes,
        record_count,
        record_bytes,
    })
}

pub fn read_netcdf_values<R: Read + Seek>(
    reader: &mut BufReader<R>,
    metadata: &NetCdfMetadata,
    variable_name: &str,
    leading: &[usize],
) -> Result<Vec<f64>, Error> {
    let var = metadata
        .variables
        .iter()
        .find(|v| v.name == variable_name)
        .ok_or_else(|| Error::Format(format!("variable '{variable_name}' not found")))?;
    if leading.len() > var.shape.len() {
        return Err(Error::InvalidInput(format!(
            "{} indices for variable '{variable_name}' of {} dimensions",
            leading.len(),
            var.shape.len()
        )));
    }
    for ((index, size), name) in leading.iter().zip(&var.shape).zip(&var.dimensions) {
        if index >= size {
            return Err(Error::InvalidInput(format!(
                "index {index} is past dimension {name} of size {size} in variable '{variable_name}'"
            )));
        }
    }
    let packing = Packing::of(var)?;
    let raw = match var.is_record && leading.is_empty() {
        true => {
            let mut values = Vec::new();
            for record in 0..metadata.record_count {
                values.extend(read_slab(reader, metadata, var, &[record])?);
            }
            values
        }
        false => read_slab(reader, metadata, var, leading)?,
    };
    Ok(raw.into_iter().map(|v| packing.unpack(v)).collect())
}

// ─── Internal helpers ────────────────────────────────────────────────────────

fn read_slab<R: Read + Seek>(
    reader: &mut BufReader<R>,
    metadata: &NetCdfMetadata,
    var: &Variable,
    leading: &[usize],
) -> Result<Vec<f64>, Error> {
    let slab_values: usize = var.shape[leading.len()..].iter().product();
    let (base, fixed_sizes, fixed_indices) = match var.is_record {
        true => (
            var.begin + leading[0] as u64 * metadata.record_bytes,
            &var.shape[1..leading.len()],
            &leading[1..],
        ),
        false => (var.begin, &var.shape[..leading.len()], leading),
    };
    let linear = fixed_indices
        .iter()
        .zip(fixed_sizes)
        .fold(0usize, |acc, (index, size)| acc * size + index);
    let width = var.data_type.size_bytes();
    let offset = base + (linear * slab_values * width) as u64;
    let decode: fn(&[u8]) -> f64 = match var.data_type {
        DataType::Byte => |b| f64::from(i8::from_be_bytes([b[0]])),
        DataType::Short => |b| f64::from(i16::from_be_bytes([b[0], b[1]])),
        DataType::Int => |b| f64::from(i32::from_be_bytes([b[0], b[1], b[2], b[3]])),
        DataType::Float => |b| f64::from(f32::from_be_bytes([b[0], b[1], b[2], b[3]])),
        DataType::Double => {
            |b| f64::from_be_bytes([b[0], b[1], b[2], b[3], b[4], b[5], b[6], b[7]])
        }
        DataType::Char => {
            return Err(Error::InvalidInput(format!(
                "variable '{}' holds characters, not numbers",
                var.name
            )));
        }
    };
    reader.seek(SeekFrom::Start(offset))?;
    let mut raw = vec![0u8; slab_values * width];
    reader.read_exact(&mut raw)?;
    Ok(raw.chunks_exact(width).map(decode).collect())
}

struct Packing {
    scale_factor: f64,
    add_offset: f64,
    missing_values: Vec<f64>,
}

impl Packing {
    fn of(var: &Variable) -> Result<Packing, Error> {
        let single = |name: &str| -> Result<Option<f64>, Error> {
            match number_attribute(var, name)? {
                None => Ok(None),
                Some(values) if values.len() == 1 => Ok(Some(values[0])),
                Some(values) => Err(Error::Format(format!(
                    "attribute {name} of variable '{}' holds {} values, CF packing takes one",
                    var.name,
                    values.len()
                ))),
            }
        };
        let mut missing_values = number_attribute(var, "missing_value")?.unwrap_or_default();
        missing_values.extend(single("_FillValue")?);
        Ok(Packing {
            scale_factor: single("scale_factor")?.unwrap_or(1.0),
            add_offset: single("add_offset")?.unwrap_or(0.0),
            missing_values,
        })
    }

    fn unpack(&self, raw: f64) -> f64 {
        if raw.is_nan() || self.missing_values.contains(&raw) {
            return f64::NAN;
        }
        raw * self.scale_factor + self.add_offset
    }
}

fn number_attribute(var: &Variable, name: &str) -> Result<Option<Vec<f64>>, Error> {
    Ok(Some(match var.attributes.get(name) {
        None => return Ok(None),
        Some(AttributeValue::Double(values)) => values.clone(),
        Some(AttributeValue::Float(values)) => values.iter().map(|v| f64::from(*v)).collect(),
        Some(AttributeValue::Int(values)) => values.iter().map(|v| f64::from(*v)).collect(),
        Some(AttributeValue::Short(values)) => values.iter().map(|v| f64::from(*v)).collect(),
        Some(AttributeValue::Byte(values)) => values.iter().map(|v| f64::from(*v)).collect(),
        Some(AttributeValue::Text(_)) => {
            return Err(Error::Format(format!(
                "attribute {name} of variable '{}' is text, not a number",
                var.name
            )));
        }
    }))
}

fn read_u32<R: Read>(reader: &mut R) -> Result<u32, Error> {
    let mut buf = [0u8; 4];
    reader.read_exact(&mut buf)?;
    Ok(u32::from_be_bytes(buf))
}

fn read_u64<R: Read>(reader: &mut R) -> Result<u64, Error> {
    let mut buf = [0u8; 8];
    reader.read_exact(&mut buf)?;
    Ok(u64::from_be_bytes(buf))
}

fn read_dim_list<R: Read>(reader: &mut R, record_count: usize) -> Result<Vec<Dimension>, Error> {
    let tag = read_u32(reader)?;
    let count = read_u32(reader)?;
    if tag == 0 && count == 0 {
        return Ok(Vec::new());
    }
    // tag == 0x0000000A => NC_DIMENSION
    let mut dims = Vec::with_capacity(count as usize);
    for _ in 0..count {
        let name = read_name(reader)?;
        // a stored length of zero marks the unlimited dimension
        let size = read_u32(reader)? as usize;
        let is_unlimited = size == 0;
        dims.push(Dimension {
            name,
            size: if is_unlimited { record_count } else { size },
            is_unlimited,
        });
    }
    Ok(dims)
}

fn read_att_list<R: Read>(reader: &mut R) -> Result<HashMap<String, AttributeValue>, Error> {
    let tag = read_u32(reader)?;
    let count = read_u32(reader)?;
    if tag == 0 && count == 0 {
        return Ok(HashMap::new());
    }
    let mut attrs = HashMap::with_capacity(count as usize);
    for _ in 0..count {
        let name = read_name(reader)?;
        let nc_type = read_u32(reader)?;
        let nelems = read_u32(reader)? as usize;
        let value = read_att_value(reader, nc_type, nelems)?;
        attrs.insert(name, value);
    }
    Ok(attrs)
}

fn read_var_list<R: Read>(
    reader: &mut R,
    dims: &[Dimension],
    version: u8,
) -> Result<Vec<Variable>, Error> {
    let tag = read_u32(reader)?;
    let count = read_u32(reader)?;
    if tag == 0 && count == 0 {
        return Ok(Vec::new());
    }
    let mut vars = Vec::with_capacity(count as usize);
    for _ in 0..count {
        let name = read_name(reader)?;
        let ndims = read_u32(reader)? as usize;
        let mut dim_names = Vec::with_capacity(ndims);
        let mut shape = Vec::with_capacity(ndims);
        let mut is_record = false;
        for position in 0..ndims {
            let dim_id = read_u32(reader)? as usize;
            let dim = dims.get(dim_id).ok_or_else(|| {
                Error::Format(format!(
                    "variable '{name}' names dimension {dim_id} of {}",
                    dims.len()
                ))
            })?;
            is_record |= position == 0 && dim.is_unlimited;
            dim_names.push(dim.name.clone());
            shape.push(dim.size);
        }
        let attributes = read_att_list(reader)?;
        let data_type = DataType::from_nc_type(read_u32(reader)?)?;
        let _vsize = read_u32(reader)?;
        let begin = if version == 2 {
            read_u64(reader)?
        } else {
            u64::from(read_u32(reader)?)
        };
        vars.push(Variable {
            name,
            data_type,
            dimensions: dim_names,
            attributes,
            shape,
            begin,
            is_record,
        });
    }
    Ok(vars)
}

fn read_name<R: Read>(reader: &mut R) -> Result<String, Error> {
    let len = read_u32(reader)? as usize;
    let padded = (len + 3) & !3; // 4-byte aligned
    let mut buf = vec![0u8; padded];
    reader.read_exact(&mut buf)?;
    buf.truncate(len);
    String::from_utf8(buf).map_err(|e| Error::Format(e.to_string()))
}

fn read_att_value<R: Read>(
    reader: &mut R,
    nc_type: u32,
    nelems: usize,
) -> Result<AttributeValue, Error> {
    let data_type = DataType::from_nc_type(nc_type)?;
    let byte_len = nelems * data_type.size_bytes();
    let padded = (byte_len + 3) & !3;
    let mut buf = vec![0u8; padded];
    reader.read_exact(&mut buf)?;
    buf.truncate(byte_len);

    let val = match data_type {
        DataType::Byte => {
            AttributeValue::Byte(buf.iter().map(|b| i8::from_be_bytes([*b])).collect())
        }
        DataType::Char => {
            let s = String::from_utf8_lossy(&buf)
                .trim_end_matches('\0')
                .to_string();
            AttributeValue::Text(s)
        }
        DataType::Short => AttributeValue::Short(
            buf.chunks_exact(2)
                .map(|c| i16::from_be_bytes([c[0], c[1]]))
                .collect(),
        ),
        DataType::Int => AttributeValue::Int(
            buf.chunks_exact(4)
                .map(|c| i32::from_be_bytes([c[0], c[1], c[2], c[3]]))
                .collect(),
        ),
        DataType::Float => AttributeValue::Float(
            buf.chunks_exact(4)
                .map(|c| f32::from_be_bytes([c[0], c[1], c[2], c[3]]))
                .collect(),
        ),
        DataType::Double => AttributeValue::Double(
            buf.chunks_exact(8)
                .map(|c| f64::from_be_bytes([c[0], c[1], c[2], c[3], c[4], c[5], c[6], c[7]]))
                .collect(),
        ),
    };
    Ok(val)
}

#[cfg(test)]
mod tests {
    use super::*;
    use std::io::{BufReader, Cursor};

    enum Values {
        Byte(Vec<i8>),
        Short(Vec<i16>),
        Float(Vec<f32>),
        Double(Vec<f64>),
    }

    impl Values {
        fn nc_type(&self) -> u32 {
            match self {
                Values::Byte(_) => 1,
                Values::Short(_) => 3,
                Values::Float(_) => 5,
                Values::Double(_) => 6,
            }
        }

        fn bytes(&self) -> Vec<u8> {
            match self {
                Values::Byte(v) => v.iter().flat_map(|x| x.to_be_bytes()).collect(),
                Values::Short(v) => v.iter().flat_map(|x| x.to_be_bytes()).collect(),
                Values::Float(v) => v.iter().flat_map(|x| x.to_be_bytes()).collect(),
                Values::Double(v) => v.iter().flat_map(|x| x.to_be_bytes()).collect(),
            }
        }
    }

    enum Attribute {
        Text(&'static str),
        Short(i16),
        Float(f32),
    }

    struct Var {
        name: &'static str,
        dimensions: Vec<u32>,
        attributes: Vec<(&'static str, Attribute)>,
        values: Values,
    }

    fn put_name(out: &mut Vec<u8>, name: &str) {
        out.extend((name.len() as u32).to_be_bytes());
        out.extend(name.as_bytes());
        pad(out);
    }

    fn pad(out: &mut Vec<u8>) {
        while !out.len().is_multiple_of(4) {
            out.push(0);
        }
    }

    fn classic_netcdf(
        dimensions: &[(&str, usize)],
        record_dimension: Option<u32>,
        variables: &[Var],
    ) -> Vec<u8> {
        let record_count = record_dimension.map_or(0, |d| dimensions[d as usize].1);
        let is_record = |v: &Var| {
            record_dimension.is_some() && v.dimensions.first() == record_dimension.as_ref()
        };
        let mut out = b"CDF\x01".to_vec();
        out.extend((record_count as u32).to_be_bytes());
        out.extend(10u32.to_be_bytes());
        out.extend((dimensions.len() as u32).to_be_bytes());
        for (index, (name, size)) in dimensions.iter().enumerate() {
            put_name(&mut out, name);
            let stored = if Some(index as u32) == record_dimension {
                0
            } else {
                *size
            };
            out.extend((stored as u32).to_be_bytes());
        }
        out.extend([0u8; 8]);
        out.extend(11u32.to_be_bytes());
        out.extend((variables.len() as u32).to_be_bytes());
        let mut begin_positions = Vec::new();
        for variable in variables {
            put_name(&mut out, variable.name);
            out.extend((variable.dimensions.len() as u32).to_be_bytes());
            for dimension in &variable.dimensions {
                out.extend(dimension.to_be_bytes());
            }
            match variable.attributes.len() {
                0 => out.extend([0u8; 8]),
                count => {
                    out.extend(12u32.to_be_bytes());
                    out.extend((count as u32).to_be_bytes());
                }
            }
            for (name, attribute) in &variable.attributes {
                put_name(&mut out, name);
                let (nc_type, count, bytes) = match attribute {
                    Attribute::Text(text) => (2u32, text.len(), text.as_bytes().to_vec()),
                    Attribute::Short(v) => (3, 1, v.to_be_bytes().to_vec()),
                    Attribute::Float(v) => (5, 1, v.to_be_bytes().to_vec()),
                };
                out.extend(nc_type.to_be_bytes());
                out.extend((count as u32).to_be_bytes());
                out.extend(bytes);
                pad(&mut out);
            }
            out.extend(variable.values.nc_type().to_be_bytes());
            out.extend(0u32.to_be_bytes());
            begin_positions.push(out.len());
            out.extend(0u32.to_be_bytes());
        }
        let mut begins = vec![0usize; variables.len()];
        for (index, variable) in variables.iter().enumerate() {
            if !is_record(variable) {
                begins[index] = out.len();
                out.extend(variable.values.bytes());
                pad(&mut out);
            }
        }
        let records: Vec<usize> = (0..variables.len())
            .filter(|i| is_record(&variables[*i]))
            .collect();
        let single = records.len() == 1;
        let record_start = out.len();
        let mut within_record = 0;
        for &index in &records {
            begins[index] = record_start + within_record;
            let slab = variables[index].values.bytes().len() / record_count.max(1);
            within_record += if single {
                slab
            } else {
                slab.next_multiple_of(4)
            };
        }
        for record in 0..record_count {
            for &index in &records {
                let bytes = variables[index].values.bytes();
                let slab = bytes.len() / record_count;
                out.extend(&bytes[record * slab..(record + 1) * slab]);
                if !single {
                    pad(&mut out);
                }
            }
        }
        for (position, begin) in begin_positions.into_iter().zip(begins) {
            out[position..position + 4].copy_from_slice(&(begin as u32).to_be_bytes());
        }
        out
    }

    fn opened(bytes: Vec<u8>) -> (BufReader<Cursor<Vec<u8>>>, NetCdfMetadata) {
        let mut reader = BufReader::new(Cursor::new(bytes));
        let metadata = read_netcdf_metadata(&mut reader).unwrap();
        (reader, metadata)
    }

    fn float(name: &'static str, dimensions: Vec<u32>, values: Vec<f32>) -> Var {
        Var {
            name,
            dimensions,
            attributes: vec![],
            values: Values::Float(values),
        }
    }

    #[test]
    fn a_second_variable_reads_from_its_own_begin_offset() {
        let (mut reader, meta) = opened(classic_netcdf(
            &[("y", 2), ("x", 2)],
            None,
            &[
                float("temp", vec![0, 1], vec![1.0, 2.0, 3.0, 4.0]),
                float("precip", vec![0, 1], vec![10.0, 20.0, 30.0, 40.0]),
            ],
        ));
        assert!(meta.variables[1].begin > meta.variables[0].begin);
        let precip = read_netcdf_values(&mut reader, &meta, "precip", &[]).unwrap();
        assert_eq!(precip, vec![10.0, 20.0, 30.0, 40.0]);
    }

    #[test]
    fn a_leading_index_reads_one_slice() {
        let values: Vec<f32> = (0..12).map(|v| v as f32).collect();
        let (mut reader, meta) = opened(classic_netcdf(
            &[("level", 3), ("y", 2), ("x", 2)],
            None,
            &[float("u", vec![0, 1, 2], values)],
        ));
        let level = read_netcdf_values(&mut reader, &meta, "u", &[2]).unwrap();
        assert_eq!(level, vec![8.0, 9.0, 10.0, 11.0]);
        let row = read_netcdf_values(&mut reader, &meta, "u", &[1, 1]).unwrap();
        assert_eq!(row, vec![6.0, 7.0]);
        let past = read_netcdf_values(&mut reader, &meta, "u", &[3]).unwrap_err();
        assert!(past.to_string().contains("past dimension level"), "{past}");
    }

    fn record_file() -> Vec<u8> {
        // nine shorts per record pad to twenty bytes beside the time record variable
        let packed: Vec<i16> = (0..3i16)
            .flat_map(|step| {
                (0..9i16).map(move |cell| match (step, cell) {
                    (1, 4) => -32767,
                    (2, 8) => -1,
                    _ => step * 100 + cell,
                })
            })
            .collect();
        classic_netcdf(
            &[("time", 3), ("lat", 3), ("lon", 3)],
            Some(0),
            &[
                float("lat", vec![1], vec![50.0, 40.0, 30.0]),
                Var {
                    name: "time",
                    dimensions: vec![0],
                    attributes: vec![("units", Attribute::Text("hours since 2024-01-01"))],
                    values: Values::Double(vec![0.0, 6.0, 12.0]),
                },
                Var {
                    name: "t2m",
                    dimensions: vec![0, 1, 2],
                    attributes: vec![
                        ("scale_factor", Attribute::Float(0.5)),
                        ("add_offset", Attribute::Float(100.0)),
                        ("_FillValue", Attribute::Short(-32767)),
                        ("missing_value", Attribute::Short(-1)),
                    ],
                    values: Values::Short(packed),
                },
            ],
        )
    }

    #[test]
    fn record_variables_read_per_record_with_padding_and_packing() {
        let (mut reader, meta) = opened(record_file());
        assert_eq!(meta.record_count, 3);
        assert_eq!(meta.dimensions[0].size, 3);
        assert!(meta.dimensions[0].is_unlimited);
        let t2m = meta.variables.iter().find(|v| v.name == "t2m").unwrap();
        assert!(t2m.is_record);
        assert_eq!(t2m.shape, vec![3, 3, 3]);

        let time = read_netcdf_values(&mut reader, &meta, "time", &[]).unwrap();
        assert_eq!(time, vec![0.0, 6.0, 12.0]);
        for step in 0..3usize {
            let values = read_netcdf_values(&mut reader, &meta, "t2m", &[step]).unwrap();
            for (cell, value) in values.iter().enumerate() {
                match (step, cell) {
                    (1, 4) | (2, 8) => assert!(value.is_nan(), "step {step} cell {cell}"),
                    _ => assert_eq!(*value, (step * 100 + cell) as f64 * 0.5 + 100.0),
                }
            }
        }
    }

    #[test]
    fn a_record_variable_with_no_records_reports_the_index_past_its_size() {
        let (mut reader, meta) = opened(classic_netcdf(
            &[("time", 0), ("x", 2)],
            Some(0),
            &[float("v", vec![0, 1], vec![])],
        ));
        let all = read_netcdf_values(&mut reader, &meta, "v", &[]).unwrap();
        assert!(all.is_empty());
        let error = read_netcdf_values(&mut reader, &meta, "v", &[0]).unwrap_err();
        assert!(error.to_string().contains("past dimension time"), "{error}");
    }

    #[test]
    fn bytes_are_signed() {
        let (mut reader, meta) = opened(classic_netcdf(
            &[("y", 2), ("x", 2)],
            None,
            &[Var {
                name: "class",
                dimensions: vec![0, 1],
                attributes: vec![],
                values: Values::Byte(vec![-1, -128, 0, 127]),
            }],
        ));
        let values = read_netcdf_values(&mut reader, &meta, "class", &[]).unwrap();
        assert_eq!(values, vec![-1.0, -128.0, 0.0, 127.0]);
    }
}
