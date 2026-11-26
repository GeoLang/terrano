use std::{env, fs, path::PathBuf};
use terrano_core::{
    fill_sinks, flow_accumulation, flow_direction, read_geotiff, stream_order, write_geotiff,
};

fn main() {
    let usage =
        "usage: hydrology <uncompressed dem.tif> <stream threshold in upstream cells> <output dir>";
    let mut args = env::args().skip(1);
    let dem_path = PathBuf::from(args.next().expect(usage));
    let threshold: f64 = args.next().expect(usage).parse().expect(usage);
    let dir = PathBuf::from(args.next().expect(usage));
    fs::create_dir_all(&dir).unwrap();

    let (dem, meta) = read_geotiff(&fs::read(&dem_path).unwrap()).unwrap();
    let filled = fill_sinks(&dem);
    let directions = flow_direction(&filled);
    let accumulation = flow_accumulation(&directions);
    let order = stream_order(&accumulation, &directions, threshold);
    for (name, raster) in [
        ("filled", &filled),
        ("direction", &directions),
        ("accumulation", &accumulation),
        ("order", &order),
    ] {
        let mut file = fs::File::create(dir.join(format!("{name}.tif"))).unwrap();
        write_geotiff(raster, &meta, &mut file).unwrap();
    }
}
