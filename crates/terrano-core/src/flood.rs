use crate::Raster;

pub fn flood_depth(dem: &Raster, water_level: f64, starting_cells: &[(usize, usize)]) -> Raster {
    let mut depths = Raster::new(dem.width(), dem.height(), dem.cell_size, f64::NAN);
    let mut newly_flooded = |row: usize, column: usize| {
        let Some(ground) = dem.get(row, column) else {
            return false;
        };
        let is_dry = depths.get(row, column).is_some_and(f64::is_nan);
        let floods = is_dry && !dem.is_nodata(ground) && ground < water_level;
        if floods {
            depths.set(row, column, water_level - ground);
        }
        floods
    };
    let mut spreading: Vec<(usize, usize)> = starting_cells
        .iter()
        .copied()
        .filter(|&(row, column)| newly_flooded(row, column))
        .collect();
    while let Some((row, column)) = spreading.pop() {
        for neighbour_row in row.saturating_sub(1)..=row + 1 {
            for neighbour_column in column.saturating_sub(1)..=column + 1 {
                if newly_flooded(neighbour_row, neighbour_column) {
                    spreading.push((neighbour_row, neighbour_column));
                }
            }
        }
    }
    depths
}

#[cfg(test)]
mod tests {
    use super::*;

    const DRY: f64 = f64::NAN;

    fn assert_depths(depths: &Raster, expected: &[f64]) {
        assert_eq!(depths.data().len(), expected.len());
        for (cell, (got, want)) in depths.data().iter().zip(expected).enumerate() {
            assert!(
                got == want || (got.is_nan() && want.is_nan()),
                "cell {cell}: got {got}, want {want}, all {:?}",
                depths.data()
            );
        }
    }

    #[test]
    fn a_dam_keeps_the_low_ground_behind_it_dry_until_the_water_is_above_it() {
        #[rustfmt::skip]
        let valley = vec![
            1.0, 2.0, 8.0, 2.0, 1.0,
            1.0, 3.0, 6.0, 3.0, 0.0,
            1.0, 2.0, 8.0, 2.0, 1.0,
        ];
        let dem = Raster::from_vec(5, 3, valley, 30.0, -9999.0).unwrap();
        #[rustfmt::skip]
        let below_the_dam = [
            4.0, 3.0, DRY, DRY, DRY,
            4.0, 2.0, DRY, DRY, DRY,
            4.0, 3.0, DRY, DRY, DRY,
        ];
        assert_depths(&flood_depth(&dem, 5.0, &[(1, 0)]), &below_the_dam);
        // ground at the water level itself is dry
        assert!(flood_depth(&dem, 6.0, &[(1, 0)]).data()[7].is_nan());
        #[rustfmt::skip]
        let over_the_dam = [
            6.0, 5.0, DRY, 5.0, 6.0,
            6.0, 4.0, 1.0, 4.0, 7.0,
            6.0, 5.0, DRY, 5.0, 6.0,
        ];
        assert_depths(&flood_depth(&dem, 7.0, &[(1, 0)]), &over_the_dam);
    }

    #[test]
    fn water_follows_a_diagonal_channel_and_stops_at_nodata() {
        let channel = vec![
            1.0, 9.0, 9.0, 9.0, //
            9.0, 2.0, 9.0, 9.0, //
            9.0, 9.0, -9999.0, 9.0, //
            9.0, 9.0, 9.0, 1.0,
        ];
        let dem = Raster::from_vec(4, 4, channel, 30.0, -9999.0).unwrap();
        let mut expected = [DRY; 16];
        (expected[0], expected[5]) = (4.0, 3.0);
        assert_depths(&flood_depth(&dem, 5.0, &[(0, 0)]), &expected);
        expected[15] = 4.0;
        assert_depths(&flood_depth(&dem, 5.0, &[(0, 0), (3, 3)]), &expected);
    }
}
