use crate::Raster;
use crate::hydrology::downstream_index;

pub fn height_above_drainage(dem: &Raster, flow_dir: &Raster, streams: &Raster) -> Raster {
    let cells = dem.data().len();
    let mut stream_heights = vec![f64::NAN; cells];
    let mut traced = vec![false; cells];
    let mut path = Vec::new();
    for start in 0..cells {
        let mut next = Some(start);
        let mut stream_height = f64::NAN;
        while let Some(index) = next {
            if traced[index] {
                stream_height = stream_heights[index];
                break;
            }
            traced[index] = true;
            path.push(index);
            if !streams.is_nodata(streams.data()[index]) {
                stream_height = dem.data()[index];
                break;
            }
            next = downstream_index(flow_dir, index);
        }
        for index in path.drain(..) {
            stream_heights[index] = stream_height;
        }
    }
    let heights = dem.data().iter().zip(stream_heights);
    let heights = heights
        .map(|(ground, stream_height)| ground - stream_height)
        .collect();
    Raster::from_vec(dem.width(), dem.height(), heights, dem.cell_size, f64::NAN)
        .expect("one height for each cell of the dem")
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::flow_direction;

    #[test]
    fn heights_are_above_the_stream_cell_the_flow_reaches() {
        // both slopes fall to the middle column, which falls south, and the east column falls off the raster
        #[rustfmt::skip]
        let valley = vec![
            90.0, 50.0, 10.0, 40.0, 95.0, 20.0,
            80.0, 45.0,  9.0, 35.0, 85.0, 15.0,
            70.0, 40.0,  8.0, 30.0, 75.0, 10.0,
        ];
        let dem = Raster::from_vec(6, 3, valley, 10.0, -9999.0).unwrap();
        let mut streams = Raster::new(6, 3, 10.0, f64::NAN);
        streams.set(1, 2, 1.0);
        streams.set(2, 2, 1.0);
        let heights = height_above_drainage(&dem, &flow_direction(&dem), &streams);
        let row = |row: usize| &heights.data()[row * 6..row * 6 + 5];
        // the first row's valley cell flows to the stream's first cell, at 9
        assert_eq!(row(0)[..4], [81.0, 41.0, 1.0, 31.0]);
        assert_eq!(row(2)[..4], [62.0, 32.0, 0.0, 22.0]);
        assert_eq!(row(1)[2], 0.0);
        for row in 0..3 {
            assert!(heights.get(row, 5).unwrap().is_nan(), "row {row}");
        }
    }
}
