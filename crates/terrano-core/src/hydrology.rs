use crate::Raster;

/// D8 flow direction encoding.
/// Encodes direction as power of 2: 1=E, 2=SE, 4=S, 8=SW, 16=W, 32=NW, 64=N, 128=NE
pub fn flow_direction(dem: &Raster) -> Raster {
    let mut result = Raster::new(dem.width(), dem.height(), dem.cell_size, dem.nodata);
    let diag = dem.cell_size * std::f64::consts::SQRT_2;

    // D8 neighbor offsets: E, SE, S, SW, W, NW, N, NE
    let dr: [i32; 8] = [0, 1, 1, 1, 0, -1, -1, -1];
    let dc: [i32; 8] = [1, 1, 0, -1, -1, -1, 0, 1];
    let dist: [f64; 8] = [
        dem.cell_size,
        diag,
        dem.cell_size,
        diag,
        dem.cell_size,
        diag,
        dem.cell_size,
        diag,
    ];
    let codes: [f64; 8] = [1.0, 2.0, 4.0, 8.0, 16.0, 32.0, 64.0, 128.0];

    for row in 0..dem.height() {
        for col in 0..dem.width() {
            let center = dem.get(row, col).unwrap();
            if dem.is_nodata(center) {
                continue;
            }

            let mut max_drop = 0.0;
            let mut best_dir = 0.0;
            let mut steepest_fall = 0.0;
            let mut steepest_fall_distance = 1.0;
            let mut steepest_fall_dir = 0.0;

            for d in 0..8 {
                let nr = row as i32 + dr[d];
                let nc = col as i32 + dc[d];
                if nr < 0 || nr >= dem.height() as i32 || nc < 0 || nc >= dem.width() as i32 {
                    continue;
                }
                let neighbor = dem.get(nr as usize, nc as usize).unwrap();
                if dem.is_nodata(neighbor) {
                    continue;
                }
                let fall = center - neighbor;
                let drop = fall / dist[d];
                if drop > max_drop {
                    max_drop = drop;
                    best_dir = codes[d];
                }
                if fall * steepest_fall_distance > steepest_fall * dist[d] {
                    steepest_fall = fall;
                    steepest_fall_distance = dist[d];
                    steepest_fall_dir = codes[d];
                }
            }
            // f64 division rounds the subnormal falls fill_sinks leaves near 0.0 to a drop of 0
            if best_dir == 0.0 {
                best_dir = steepest_fall_dir;
            }
            result.set(row, col, best_dir);
        }
    }
    result
}

pub(crate) fn downstream_index(flow_dir: &Raster, index: usize) -> Option<usize> {
    let dr: [i32; 8] = [0, 1, 1, 1, 0, -1, -1, -1];
    let dc: [i32; 8] = [1, 1, 0, -1, -1, -1, 0, 1];
    let codes: [f64; 8] = [1.0, 2.0, 4.0, 8.0, 16.0, 32.0, 64.0, 128.0];

    let dir = flow_dir.data()[index];
    if flow_dir.is_nodata(dir) {
        return None;
    }
    let d = codes.iter().position(|code| (dir - code).abs() < 0.5)?;
    let w = flow_dir.width();
    let nr = (index / w) as i32 + dr[d];
    let nc = (index % w) as i32 + dc[d];
    if nr < 0 || nr >= flow_dir.height() as i32 || nc < 0 || nc >= w as i32 {
        return None;
    }
    Some(nr as usize * w + nc as usize)
}

/// Compute flow accumulation from a D8 flow direction raster.
/// Each cell's value represents the number of upstream cells that flow into it.
pub fn flow_accumulation(flow_dir: &Raster) -> Raster {
    let w = flow_dir.width();
    let h = flow_dir.height();
    let downstream: Vec<Option<usize>> = (0..w * h)
        .map(|index| downstream_index(flow_dir, index))
        .collect();

    let mut pending_inflows = vec![0u32; w * h];
    for &receiver in downstream.iter().flatten() {
        pending_inflows[receiver] += 1;
    }
    let mut complete_cells: Vec<usize> = (0..w * h)
        .filter(|&index| pending_inflows[index] == 0)
        .collect();
    let mut accum = vec![0u32; w * h];
    while let Some(index) = complete_cells.pop() {
        let Some(receiver) = downstream[index] else {
            continue;
        };
        accum[receiver] += accum[index] + 1;
        pending_inflows[receiver] -= 1;
        if pending_inflows[receiver] == 0 {
            complete_cells.push(receiver);
        }
    }

    let mut result = Raster::new(w, h, flow_dir.cell_size, flow_dir.nodata);
    for row in 0..h {
        for col in 0..w {
            let val = flow_dir.get(row, col).unwrap();
            if flow_dir.is_nodata(val) {
                continue;
            }
            result.set(row, col, accum[row * w + col] as f64);
        }
    }
    result
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn test_flow_direction_simple_slope() {
        // 3x3 DEM sloping from NW to SE
        #[rustfmt::skip]
        let data = vec![
            9.0, 8.0, 7.0,
            6.0, 5.0, 4.0,
            3.0, 2.0, 1.0,
        ];
        let dem = Raster::from_vec(3, 3, data, 1.0, -9999.0).unwrap();
        let fd = flow_direction(&dem);
        // Center cell (5.0): S neighbor (2.0) has drop 3/1=3.0, SE (1.0) has drop 4/√2=2.83
        // Steepest gradient is S (code 4)
        let center_dir = fd.get(1, 1).unwrap();
        assert_eq!(center_dir, 4.0); // S (steepest slope per unit distance)
    }

    #[test]
    fn test_flow_direction_east_slope() {
        // 3x3 DEM sloping east
        #[rustfmt::skip]
        let data = vec![
            3.0, 2.0, 1.0,
            3.0, 2.0, 1.0,
            3.0, 2.0, 1.0,
        ];
        let dem = Raster::from_vec(3, 3, data, 1.0, -9999.0).unwrap();
        let fd = flow_direction(&dem);
        let center_dir = fd.get(1, 1).unwrap();
        assert_eq!(center_dir, 1.0); // E
    }
}
