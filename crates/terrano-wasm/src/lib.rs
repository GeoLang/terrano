use terrano_core::{
    BandMath, BandedRaster, CellSpacing, CogParams, Compression, FocalStat, GeoKeyDirectory,
    Neighborhood, Predictor, Raster, RegionPolygon, SampleFormat, SlopeUnit,
};
use wasm_bindgen::prelude::*;

type Answer<T> = Result<T, JsError>;

fn refused(error: terrano_core::Error) -> JsError {
    JsError::new(&error.to_string())
}

// cells without a value are NaN
fn raster(cells: Vec<f64>, width: usize, height: usize, cell_size: f64) -> Answer<Raster> {
    Raster::from_vec(width, height, cells, cell_size, f64::NAN).map_err(refused)
}

fn bands_of(cells: Vec<f64>, width: usize, height: usize) -> Answer<Vec<Raster>> {
    let cells_of_a_band = width * height;
    if cells_of_a_band == 0 || !cells.len().is_multiple_of(cells_of_a_band) {
        return Err(JsError::new(&format!(
            "{} cells are no bands of {width} x {height}",
            cells.len()
        )));
    }
    if cells.len() == cells_of_a_band {
        return Ok(vec![raster(cells, width, height, 1.0)?]);
    }
    cells
        .chunks(cells_of_a_band)
        .map(|band| raster(band.to_vec(), width, height, 1.0))
        .collect()
}

fn square(cell_size: f64) -> CellSpacing {
    CellSpacing {
        x: cell_size,
        y: cell_size,
    }
}

#[wasm_bindgen]
pub fn hillshade(
    heights: Vec<f64>,
    width: usize,
    height: usize,
    cell_size: f64,
    azimuth: f64,
    altitude: f64,
) -> Answer<Vec<u8>> {
    let dem = raster(heights, width, height, cell_size)?;
    Ok(terrano_core::gdaldem_hillshade(
        &dem,
        square(cell_size),
        azimuth,
        altitude,
    ))
}

#[wasm_bindgen]
pub fn slope(
    heights: Vec<f64>,
    width: usize,
    height: usize,
    cell_size: f64,
    unit: &str,
) -> Answer<Vec<f64>> {
    let unit = match unit {
        "degrees" => SlopeUnit::Degrees,
        "percent" => SlopeUnit::Percent,
        _ => return Err(JsError::new(&format!("unknown slope unit {unit:?}"))),
    };
    let dem = raster(heights, width, height, cell_size)?;
    Ok(terrano_core::gdaldem_slope(&dem, square(cell_size), unit).into_data())
}

#[wasm_bindgen]
pub fn aspect(heights: Vec<f64>, width: usize, height: usize) -> Answer<Vec<f64>> {
    let dem = raster(heights, width, height, 1.0)?;
    Ok(terrano_core::gdaldem_aspect(&dem).into_data())
}

// classes are flat (lowest, first above the class, new value) triples
#[wasm_bindgen]
pub fn reclassify(
    cells: Vec<f64>,
    width: usize,
    height: usize,
    classes: &[f64],
) -> Answer<Vec<f64>> {
    if !classes.len().is_multiple_of(3) {
        return Err(JsError::new(
            "a class has a lowest, a highest and a new value",
        ));
    }
    let classes: Vec<(f64, f64, f64)> = classes.chunks(3).map(|c| (c[0], c[1], c[2])).collect();
    let cells = raster(cells, width, height, 1.0)?;
    Ok(terrano_core::reclassify(&cells, &classes).into_data())
}

// the bands lie one after the other
#[wasm_bindgen(js_name = bandMath)]
pub fn band_math(bands: Vec<f64>, width: usize, height: usize, formula: &str) -> Answer<Vec<f64>> {
    let formula = BandMath::new(formula).map_err(refused)?;
    let bands = bands_of(bands, width, height)?;
    Ok(formula.apply(&bands).map_err(refused)?.into_data())
}

// for each line its level, its number of points, and their columns and rows from the corner of the first cell
#[wasm_bindgen]
pub fn contours(
    heights: Vec<f64>,
    width: usize,
    height: usize,
    interval: f64,
    base: f64,
) -> Answer<Vec<f64>> {
    const CELL_CENTRE: f64 = 0.5;
    let dem = raster(heights, width, height, 1.0)?;
    let lines = terrano_core::contours(&dem, interval, base);
    let mut flat = Vec::with_capacity(lines.iter().map(|l| 2 + l.vertices.len() * 2).sum());
    for line in lines {
        flat.extend([line.level, line.vertices.len() as f64]);
        for vertex in line.vertices {
            let (column, row) = vertex.cell_position();
            flat.extend([column + CELL_CENTRE, row + CELL_CENTRE]);
        }
    }
    Ok(flat)
}

// for each area its value, its number of rings, and for each ring its number of points and their columns and rows.
// the outer ring is first
#[wasm_bindgen]
pub fn polygonize(cells: Vec<f64>, width: usize, height: usize) -> Answer<Vec<f64>> {
    let cells = raster(cells, width, height, 1.0)?;
    let mut flat = Vec::new();
    for polygon in terrano_core::polygonize(&cells) {
        flat.extend([polygon.value, polygon.rings.len() as f64]);
        for ring in polygon.rings {
            flat.push(ring.len() as f64);
            flat.extend(ring.into_iter().flat_map(|(column, row)| [column, row]));
        }
    }
    Ok(flat)
}

fn decode_polygons(flat: &[f64], height: usize) -> Answer<Vec<RegionPolygon>> {
    let mut numbers = flat.iter().copied();
    let mut polygons = Vec::new();
    while let Some(value) = numbers.next() {
        let mut next = || {
            numbers
                .next()
                .ok_or_else(|| JsError::new("the list of areas ends inside a ring"))
        };
        let ring_count = next()? as usize;
        let mut rings = Vec::with_capacity(ring_count);
        for _ in 0..ring_count {
            let points = next()? as usize;
            let mut ring = Vec::with_capacity(points);
            for _ in 0..points {
                // rasterize counts up from the south edge
                ring.push((next()?, height as f64 - next()?));
            }
            rings.push(ring);
        }
        polygons.push(RegionPolygon { value, rings });
    }
    Ok(polygons)
}

// takes areas as polygonize returns them, and a later one lies over an earlier one
#[wasm_bindgen]
pub fn rasterize(polygons: &[f64], width: usize, height: usize) -> Answer<Vec<f64>> {
    let polygons = decode_polygons(polygons, height)?;
    let grid = (0.0, 0.0, width as f64, height as f64);
    Ok(terrano_core::rasterize(&polygons, width, height, grid, 1.0, f64::NAN).into_data())
}

#[wasm_bindgen(js_name = focalStats)]
pub fn focal_stats(
    cells: Vec<f64>,
    width: usize,
    height: usize,
    radius: usize,
    shape: &str,
    statistic: &str,
) -> Answer<Vec<f64>> {
    let shape = match shape {
        "square" => Neighborhood::Square,
        "circle" => Neighborhood::Circle,
        _ => return Err(JsError::new(&format!("unknown neighbourhood {shape:?}"))),
    };
    let statistic = match statistic {
        "mean" => FocalStat::Mean,
        "median" => FocalStat::Median,
        "min" => FocalStat::Min,
        "max" => FocalStat::Max,
        "sum" => FocalStat::Sum,
        "range" => FocalStat::Range,
        "standard_deviation" => FocalStat::Std,
        _ => {
            return Err(JsError::new(&format!("unknown statistic {statistic:?}")));
        }
    };
    let cells = raster(cells, width, height, 1.0)?;
    Ok(terrano_core::focal_stats(&cells, radius, shape, statistic).into_data())
}

// for each class its value, count, lowest, highest, mean, sum and standard deviation
#[wasm_bindgen(js_name = zonalStats)]
pub fn zonal_stats(
    cells: Vec<f64>,
    classes: Vec<f64>,
    width: usize,
    height: usize,
) -> Answer<Vec<f64>> {
    let cells = raster(cells, width, height, 1.0)?;
    let classes = raster(classes, width, height, 1.0)?;
    let rows = terrano_core::zonal_stats(&cells, &classes).map_err(refused)?;
    let numbers = |row: terrano_core::ZoneStats| {
        [
            row.zone,
            row.count as f64,
            row.min,
            row.max,
            row.mean,
            row.sum,
            row.std,
        ]
    };
    Ok(rows.into_iter().flat_map(numbers).collect())
}

// 1 where the ground is visible, 0 where it is hidden, and NaN outside the radius, for some of the rows
#[wasm_bindgen]
#[expect(clippy::too_many_arguments)]
pub fn viewshed(
    heights: Vec<f64>,
    width: usize,
    height: usize,
    cell_size: f64,
    column: usize,
    row: usize,
    eye_height: f64,
    radius: f64,
    first_row: usize,
    row_count: usize,
) -> Answer<Vec<f64>> {
    let dem = raster(heights, width, height, cell_size)?;
    if dem
        .get(row, column)
        .is_none_or(|ground| dem.is_nodata(ground))
    {
        return Err(JsError::new("the raster has no height at the observer"));
    }
    let rows = first_row..first_row + row_count;
    Ok(terrano_core::viewshed(&dem, row, column, eye_height, radius, rows).into_data())
}

// starts are flat columns and rows
#[wasm_bindgen(js_name = floodDepth)]
pub fn flood_depth(
    heights: Vec<f64>,
    width: usize,
    height: usize,
    water_level: f64,
    starts: &[usize],
) -> Answer<Vec<f64>> {
    let dem = raster(heights, width, height, 1.0)?;
    let starts: Vec<(usize, usize)> = starts.chunks(2).map(|cell| (cell[1], cell[0])).collect();
    Ok(terrano_core::flood_depth(&dem, water_level, &starts).into_data())
}

fn drained(
    heights: Vec<f64>,
    width: usize,
    height: usize,
    cell_size: f64,
    depressions: &str,
) -> Answer<Raster> {
    let dem = raster(heights, width, height, cell_size)?;
    match depressions {
        "fill" => Ok(terrano_core::fill_sinks(&dem)),
        "breach" => Ok(terrano_core::fill_sinks(&terrano_core::breach_depressions(
            &dem,
        ))),
        _ => Err(JsError::new(&format!(
            "unknown treatment of depressions {depressions:?}"
        ))),
    }
}

#[wasm_bindgen(js_name = removeDepressions)]
pub fn remove_depressions(
    heights: Vec<f64>,
    width: usize,
    height: usize,
    cell_size: f64,
    depressions: &str,
) -> Answer<Vec<f64>> {
    Ok(drained(heights, width, height, cell_size, depressions)?.into_data())
}

#[wasm_bindgen(js_name = flowDirection)]
pub fn flow_direction(
    heights: Vec<f64>,
    width: usize,
    height: usize,
    cell_size: f64,
    depressions: &str,
) -> Answer<Vec<f64>> {
    let dem = drained(heights, width, height, cell_size, depressions)?;
    Ok(terrano_core::flow_direction(&dem).into_data())
}

// square metres that drain through each cell, itself included
#[wasm_bindgen(js_name = contributingArea)]
pub fn contributing_area(
    heights: Vec<f64>,
    width: usize,
    height: usize,
    cell_size: f64,
    depressions: &str,
    partition: &str,
) -> Answer<Vec<f64>> {
    let dem = drained(heights, width, height, cell_size, depressions)?;
    let upstream_cells = match partition {
        "single" => {
            let directions = terrano_core::flow_direction(&dem);
            drop(dem);
            terrano_core::flow_accumulation(&directions)
        }
        "multiple" => terrano_core::multiple_flow_accumulation(&dem),
        _ => return Err(JsError::new(&format!("unknown partition {partition:?}"))),
    };
    let mut area = upstream_cells.into_data();
    for cells in &mut area {
        *cells = (*cells + 1.0) * (cell_size * cell_size);
    }
    Ok(area)
}

#[wasm_bindgen(js_name = drainageBasins)]
pub fn drainage_basins(
    heights: Vec<f64>,
    width: usize,
    height: usize,
    cell_size: f64,
    depressions: &str,
) -> Answer<Vec<f64>> {
    let dem = drained(heights, width, height, cell_size, depressions)?;
    let directions = terrano_core::flow_direction(&dem);
    drop(dem);
    Ok(terrano_core::watershed(&directions).into_data())
}

// bytes of a tiled GeoTIFF. The bands lie one after the other, and cells that are NaN get the nodata number
#[wasm_bindgen(js_name = writeGeotiff)]
#[expect(clippy::too_many_arguments)]
pub fn write_geotiff(
    bands: Vec<f64>,
    width: usize,
    height: usize,
    epsg: u16,
    is_degrees: bool,
    origin_x: f64,
    origin_y: f64,
    cell_size: f64,
    sample_format: &str,
    nodata: f64,
) -> Answer<Vec<u8>> {
    const TILE_SIDE: u32 = 512;
    let format = SampleFormat::ALL
        .into_iter()
        .filter(|format| format.fits_f64())
        .find(|format| format.name() == sample_format)
        .ok_or_else(|| JsError::new(&format!("unknown number format {sample_format:?}")))?;
    let bands = BandedRaster::new(bands_of(bands, width, height)?).map_err(refused)?;
    let params = CogParams {
        tile_width: TILE_SIDE,
        tile_height: TILE_SIDE,
        overview_levels: 0,
        geo_keys: match is_degrees {
            true => GeoKeyDirectory::geographic(epsg),
            false => GeoKeyDirectory::projected(epsg),
        },
        origin_x,
        origin_y,
        pixel_width: cell_size,
        pixel_height: cell_size,
        compression: Compression::Deflate,
        predictor: Predictor::None,
        striped: false,
        nodata: Some(nodata.into()),
        format,
        palette: None,
        mask: false,
    };
    let mut bytes = Vec::new();
    terrano_core::write_cog_bands(&bands, &params, &mut bytes).map_err(refused)?;
    Ok(bytes)
}

// constructing a JsError aborts outside wasm, so the refusals are tested in the viewer
#[cfg(test)]
mod tests {
    use super::*;

    const SIDE: usize = 5;

    // rises 1 m a column and 2 m a row
    fn hillside() -> Vec<f64> {
        (0..SIDE * SIDE)
            .map(|cell| (cell % SIDE + 2 * (cell / SIDE)) as f64)
            .collect()
    }

    #[test]
    fn terrain_tools_give_the_values_of_the_core() {
        let dem = Raster::from_vec(SIDE, SIDE, hillside(), 10.0, f64::NAN).unwrap();
        let degrees = slope(hillside(), SIDE, SIDE, 10.0, "degrees").unwrap();
        let expected = terrano_core::gdaldem_slope(&dem, square(10.0), SlopeUnit::Degrees);
        assert_eq!(degrees[12], expected.data()[12]);
        assert!(degrees[0].is_nan());
        assert_eq!(
            aspect(hillside(), SIDE, SIDE).unwrap()[12],
            333.4349365234375
        );
        let shades = hillshade(hillside(), SIDE, SIDE, 10.0, 315.0, 45.0).unwrap();
        assert_eq!((shades[0], shades[12]), (0, 213));
    }

    #[test]
    fn contours_count_from_the_corner_of_the_first_cell() {
        let flat = contours(hillside(), SIDE, SIDE, 100.0, 1.5).unwrap();
        let [level, points, ref places @ ..] = flat[..] else {
            panic!("no line")
        };
        assert_eq!((level, points as usize * 2), (1.5, places.len()));
        // 1.5 m is half way between the centres of the second and the third cell
        assert!(places.chunks(2).any(|place| place == [2.0, 0.5]));
    }

    #[test]
    fn areas_burnt_back_give_the_classes_they_came_from() {
        let mut classes = vec![1.0; SIDE * SIDE];
        for cell in [6, 7, 11, 12, 24] {
            classes[cell] = 5.0;
        }
        let areas = polygonize(classes.clone(), SIDE, SIDE).unwrap();
        assert_eq!(rasterize(&areas, SIDE, SIDE).unwrap(), classes);
    }

    #[test]
    fn band_math_reads_bands_that_lie_one_after_the_other() {
        let bands = vec![1.0, 4.0, 3.0, 4.0];
        let index = band_math(bands, 2, 1, "(b1 - b0) / (b1 + b0)").unwrap();
        assert_eq!(index, [0.5, 0.0]);
    }

    #[test]
    fn statistics_of_windows_and_classes() {
        let mean = focal_stats(hillside(), SIDE, SIDE, 1, "square", "mean").unwrap();
        assert_eq!(mean[12], 6.0);
        let rows = zonal_stats(vec![1.0, 3.0, 8.0], vec![7.0, 7.0, 9.0], 3, 1).unwrap();
        assert_eq!(rows[..7], [7.0, 2.0, 1.0, 3.0, 2.0, 4.0, 1.0]);
        assert_eq!(rows[7], 9.0);
    }

    #[test]
    fn water_runs_down_the_hillside() {
        let directions = flow_direction(hillside(), SIDE, SIDE, 10.0, "breach").unwrap();
        assert_eq!(
            directions[12], 32.0,
            "3 m over 14 m is steeper than 2 m over 10 m"
        );
        let area = contributing_area(hillside(), SIDE, SIDE, 10.0, "fill", "single").unwrap();
        assert_eq!(
            area[0], 2500.0,
            "all cells drain through the north-west corner"
        );
        let basins = drainage_basins(hillside(), SIDE, SIDE, 10.0, "breach").unwrap();
        assert_eq!(basins, [1.0; SIDE * SIDE]);
        let depths = flood_depth(hillside(), SIDE, SIDE, 2.5, &[0, 0]).unwrap();
        assert_eq!(depths[..3], [2.5, 1.5, 0.5]);
        assert!(depths[3].is_nan());
    }

    #[test]
    fn a_wall_hides_the_ground_behind_it() {
        let mut heights = vec![0.0; 7];
        heights[3] = 50.0;
        let seen = viewshed(heights, 7, 1, 1.0, 0, 0, 1.7, 100.0, 0, 1).unwrap();
        assert_eq!(seen, [1.0, 1.0, 1.0, 1.0, 0.0, 0.0, 0.0]);
    }

    #[test]
    fn a_written_file_has_its_place_and_its_empty_cells() {
        let cells = vec![1.0, f64::NAN, 3.0, 4.0, 5.0, 6.0, 7.0, 8.0];
        let bytes = write_geotiff(
            cells,
            2,
            2,
            32632,
            false,
            400_000.0,
            5_200_000.0,
            30.0,
            "u8",
            255.0,
        )
        .unwrap();
        let reader = terrano_core::CogReader::open(bytes.as_slice()).unwrap();
        let meta = reader.meta().unwrap();
        assert_eq!(meta.geo_keys.epsg(), Some(32632));
        assert_eq!((meta.origin_x, meta.pixel_width), (400_000.0, 30.0));
        let bands = reader.read_window_bands(0, 0, 0, 2, 2).unwrap();
        assert_eq!(bands.band(1).unwrap().data(), [5.0, 6.0, 7.0, 8.0]);
        let first = bands.band(0).unwrap();
        assert!(first.is_nodata(first.data()[1]));
    }
}
