use crate::{Error, Raster};

#[derive(Debug, Clone, Copy, PartialEq)]
pub enum DespeckleFilter {
    Lee { looks: f64 },
    Kuan { looks: f64 },
    Frost { deramp: f64 },
    GammaMap { looks: f64 },
}

impl DespeckleFilter {
    fn check(self) -> Result<(), Error> {
        let (name, value) = match self {
            DespeckleFilter::Lee { looks }
            | DespeckleFilter::Kuan { looks }
            | DespeckleFilter::GammaMap { looks } => ("looks", looks),
            DespeckleFilter::Frost { deramp } => ("deramp", deramp),
        };
        if !(value.is_finite() && value > 0.0) {
            return Err(Error::InvalidInput(format!(
                "despeckle {name} is {value}, not a number above 0"
            )));
        }
        Ok(())
    }
}

struct WindowCell {
    value: f64,
    distance: f64,
}

fn filtered(window: &[WindowCell], center: f64, filter: DespeckleFilter) -> f64 {
    let count = window.len() as f64;
    let mean = window.iter().map(|cell| cell.value).sum::<f64>() / count;
    if window.len() == 1 || mean == 0.0 {
        return mean;
    }
    let squares: f64 = window
        .iter()
        .map(|cell| (cell.value - mean) * (cell.value - mean))
        .sum();
    let squared_variation = squares / (count - 1.0) / (mean * mean);
    match filter {
        DespeckleFilter::Lee { looks } if squared_variation > 1.0 / looks => {
            mean + (1.0 - 1.0 / looks / squared_variation) * (center - mean)
        }
        DespeckleFilter::Kuan { looks } if squared_variation > 1.0 / looks => {
            let weight = (1.0 - 1.0 / looks / squared_variation) / (1.0 + 1.0 / looks);
            mean + weight * (center - mean)
        }
        DespeckleFilter::GammaMap { looks } if squared_variation >= 2.0 / looks => center,
        DespeckleFilter::GammaMap { looks } if squared_variation > 1.0 / looks => {
            let alpha = (1.0 + 1.0 / looks) / (squared_variation - 1.0 / looks);
            let beta = alpha - looks - 1.0;
            let discriminant = beta * beta * mean * mean + 4.0 * alpha * looks * mean * center;
            (beta * mean + discriminant.sqrt()) / (2.0 * alpha)
        }
        DespeckleFilter::Lee { .. }
        | DespeckleFilter::Kuan { .. }
        | DespeckleFilter::GammaMap { .. } => mean,
        DespeckleFilter::Frost { deramp } => {
            let decay = deramp * squared_variation;
            let (mut weighted, mut weights) = (0.0, 0.0);
            for cell in window {
                let weight = (-decay * cell.distance).exp();
                weighted += weight * cell.value;
                weights += weight;
            }
            weighted / weights
        }
    }
}

pub fn despeckle(raster: &Raster, radius: usize, filter: DespeckleFilter) -> Result<Raster, Error> {
    filter.check()?;
    let (width, height) = (raster.width(), raster.height());
    let mut result = Raster::new(width, height, raster.cell_size, raster.nodata);
    let reach = radius as isize;
    let offsets: Vec<(isize, isize)> = (-reach..=reach)
        .flat_map(|rows| (-reach..=reach).map(move |cols| (rows, cols)))
        .collect();
    let mut window: Vec<WindowCell> = Vec::with_capacity(offsets.len());

    for row in 0..height {
        for col in 0..width {
            let center = raster.data()[row * width + col];
            if raster.is_nodata(center) {
                continue;
            }
            window.clear();
            window.extend(offsets.iter().filter_map(|&(rows, cols)| {
                let value =
                    raster.get(row.checked_add_signed(rows)?, col.checked_add_signed(cols)?)?;
                (!raster.is_nodata(value)).then(|| WindowCell {
                    value,
                    distance: ((rows * rows + cols * cols) as f64).sqrt(),
                })
            }));
            result.set(row, col, filtered(&window, center, filter));
        }
    }
    Ok(result)
}

#[cfg(test)]
mod tests {
    use super::*;

    const NODATA: f64 = -9999.0;

    // mean 10, variance 20, so the squared coefficient of variation is 0.2
    const WINDOW: [f64; 9] = [8.0, 4.0, 12.0, 16.0, 16.0, 4.0, 8.0, 12.0, 10.0];

    fn filtered_center(cells: [f64; 9], filter: DespeckleFilter) -> f64 {
        let raster = Raster::from_vec(3, 3, cells.to_vec(), 1.0, NODATA).unwrap();
        despeckle(&raster, 1, filter).unwrap().get(1, 1).unwrap()
    }

    fn assert_close(got: f64, expected: f64) {
        assert!((got - expected).abs() < 1e-12, "{got}, expected {expected}");
    }

    #[test]
    fn lee_weighs_the_center_by_the_variation_that_speckle_leaves_over() {
        let lee = |looks| filtered_center(WINDOW, DespeckleFilter::Lee { looks });
        assert_close(lee(10.0), 13.0);
        assert_close(lee(4.0), 10.0);
    }

    #[test]
    fn kuan_divides_the_lee_weight_by_one_plus_the_speckle_variation() {
        let kuan = |looks| filtered_center(WINDOW, DespeckleFilter::Kuan { looks });
        assert_close(kuan(10.0), 10.0 + 30.0 / 11.0);
        assert_close(kuan(4.0), 10.0);
    }

    #[test]
    fn frost_weights_fall_with_the_distance_to_the_center() {
        // weights halve per pixel: 1 for the center, 1/2 for the sides, 2^-sqrt(2) for the corners
        let deramp = std::f64::consts::LN_2 / 0.2;
        let corner = 2f64.powf(-std::f64::consts::SQRT_2);
        assert_close(
            filtered_center(WINDOW, DespeckleFilter::Frost { deramp }),
            (16.0 + 36.0 / 2.0 + 38.0 * corner) / (1.0 + 4.0 / 2.0 + 4.0 * corner),
        );
    }

    #[test]
    fn gamma_map_has_a_branch_for_each_range_of_variation() {
        let gamma_map = |looks| filtered_center(WINDOW, DespeckleFilter::GammaMap { looks });
        assert_close(gamma_map(4.0), 10.0);
        // looks 8 gives a = 1.125 / 0.075 = 15 and b = 6
        assert_close(gamma_map(8.0), (60.0 + 80400f64.sqrt()) / 30.0);
        assert_close(gamma_map(20.0), 16.0);
    }

    #[test]
    fn nodata_cells_have_no_part_in_the_statistics_or_the_frost_weights() {
        // the four valid cells have mean 10, variance 16
        let cells = [NODATA, 8.0, NODATA, 8.0, 16.0, 8.0, NODATA, NODATA, NODATA];
        assert_close(
            filtered_center(cells, DespeckleFilter::Lee { looks: 12.5 }),
            13.0,
        );
        let deramp = std::f64::consts::LN_2 / 0.16;
        assert_close(
            filtered_center(cells, DespeckleFilter::Frost { deramp }),
            (16.0 + 24.0 / 2.0) / (1.0 + 3.0 / 2.0),
        );
        let raster = Raster::from_vec(3, 3, cells.to_vec(), 1.0, NODATA).unwrap();
        let out = despeckle(&raster, 1, DespeckleFilter::Lee { looks: 12.5 }).unwrap();
        assert_eq!(out.get(0, 0), Some(NODATA));
    }

    #[test]
    fn a_cell_with_no_valid_neighbour_and_an_all_zero_window_keep_their_values() {
        for filter in every_filter() {
            let mut cells = [NODATA; 9];
            cells[4] = 7.0;
            assert_eq!(filtered_center(cells, filter), 7.0, "{filter:?}");
            assert_eq!(filtered_center([0.0; 9], filter), 0.0, "{filter:?}");
        }
    }

    #[test]
    fn looks_and_deramp_must_be_above_zero() {
        let raster = Raster::from_vec(3, 3, WINDOW.to_vec(), 1.0, NODATA).unwrap();
        for value in [0.0, -1.0, f64::NAN, f64::INFINITY] {
            for (filter, name) in [
                (DespeckleFilter::Lee { looks: value }, "looks"),
                (DespeckleFilter::Kuan { looks: value }, "looks"),
                (DespeckleFilter::GammaMap { looks: value }, "looks"),
                (DespeckleFilter::Frost { deramp: value }, "deramp"),
            ] {
                let error = despeckle(&raster, 1, filter).unwrap_err().to_string();
                assert!(error.contains(name), "{error}");
            }
        }
    }

    fn every_filter() -> [DespeckleFilter; 4] {
        [
            DespeckleFilter::Lee { looks: 4.0 },
            DespeckleFilter::Kuan { looks: 4.0 },
            DespeckleFilter::Frost { deramp: 0.1 },
            DespeckleFilter::GammaMap { looks: 4.0 },
        ]
    }

    fn uniform_above_zero(state: &mut u64) -> f64 {
        // splitmix64
        *state = state.wrapping_add(0x9e37_79b9_7f4a_7c15);
        let mut mixed = *state;
        mixed = (mixed ^ (mixed >> 30)).wrapping_mul(0xbf58_476d_1ce4_e5b9);
        mixed = (mixed ^ (mixed >> 27)).wrapping_mul(0x94d0_49bb_1331_11eb);
        mixed ^= mixed >> 31;
        ((mixed >> 11) + 1) as f64 / (1u64 << 53) as f64
    }

    #[test]
    fn four_look_speckle_on_constant_power_keeps_its_mean_and_varies_less() {
        const POWER: f64 = 0.08;
        const SIDE: usize = 256;
        let mut state = 1;
        let speckled: Vec<f64> = (0..SIDE * SIDE)
            .map(|_| {
                // the mean of four exponential draws has a gamma distribution of 4 looks
                let draws: f64 = (0..4).map(|_| -uniform_above_zero(&mut state).ln()).sum();
                POWER * draws / 4.0
            })
            .collect();
        let raster = Raster::from_vec(SIDE, SIDE, speckled, 1.0, NODATA).unwrap();
        let mean_and_variation = |raster: &Raster| {
            let count = raster.data().len() as f64;
            let mean = raster.data().iter().sum::<f64>() / count;
            let squares = raster.data().iter().map(|cell| (cell - mean).powi(2));
            (mean, (squares.sum::<f64>() / count).sqrt() / mean)
        };
        let (_, variation_before) = mean_and_variation(&raster);
        assert!((variation_before - 0.5).abs() < 0.01, "{variation_before}");
        for filter in every_filter() {
            let (mean, variation) = mean_and_variation(&despeckle(&raster, 2, filter).unwrap());
            // gamma map is the most probable power, which is below the mean of a gamma distribution
            let largest_shift = match filter {
                DespeckleFilter::GammaMap { .. } => 0.03,
                _ => 0.01,
            };
            assert!(
                (mean / POWER - 1.0).abs() < largest_shift,
                "{filter:?}: mean {mean}"
            );
            assert!(
                variation < variation_before / 2.0,
                "{filter:?}: variation {variation}, {variation_before} before"
            );
        }
    }
}
