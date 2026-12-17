use std::{env, fs};
use terrano_core::{CogParams, SampleFormat, read_geotiff_bands, write_cog_bands};

fn main() {
    let args: Vec<String> = env::args().collect();
    let [_, input, output] = &args[..] else {
        panic!("usage: geotiff_to_cog <uncompressed stripped geotiff> <output cog>");
    };
    let (bands, metadata) = read_geotiff_bands(&fs::read(input).unwrap()).unwrap();
    for key in &metadata.geo_keys.keys {
        println!("{} {:?}", key.id, key.value);
    }
    let params = CogParams {
        overview_levels: 0,
        geo_keys: metadata.geo_keys,
        origin_x: metadata.origin_x,
        origin_y: metadata.origin_y,
        pixel_width: metadata.pixel_width,
        pixel_height: metadata.pixel_height,
        nodata: Some(bands.bands()[0].nodata.into()),
        format: SampleFormat::F32,
        ..CogParams::default()
    };
    let mut file = fs::File::create(output).unwrap();
    write_cog_bands(&bands, &params, &mut file).unwrap();
}
