use crate::{CellSpacing, Error, Raster};
use std::cmp::Ordering;

#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum Landform {
    Flat = 1,
    Peak = 2,
    Ridge = 3,
    Shoulder = 4,
    Spur = 5,
    Slope = 6,
    Hollow = 7,
    Footslope = 8,
    Valley = 9,
    Pit = 10,
}

impl Landform {
    fn from_directions(lower: usize, higher: usize) -> Landform {
        // jasiewicz and stepinski 2013 assign each pair of counts to one of ten landforms
        match (lower, higher) {
            (0, 0..=2) | (1, 0..=1) | (2, 0) => Landform::Flat,
            (8, 0) => Landform::Peak,
            (5..=7, 0..=1) | (6, 2) => Landform::Ridge,
            (2, 1) | (3..=4, 0..=1) => Landform::Shoulder,
            (4, 2) | (5, 2..=3) => Landform::Spur,
            (2, 2..=3) | (3, 2..=4) | (4, 3..=4) => Landform::Slope,
            (2, 4..=5) | (3, 5) => Landform::Hollow,
            (0, 3..=4) | (1, 2..=4) => Landform::Footslope,
            (0..=1, 5..=7) | (2, 6) => Landform::Valley,
            (0, 8) => Landform::Pit,
            _ => unreachable!("{lower} lower and {higher} higher of eight directions"),
        }
    }
}

const NO_LANDFORM: f64 = 0.0;

const DIRECTIONS: [(isize, isize); 8] = [
    (0, 1),
    (-1, 1),
    (-1, 0),
    (-1, -1),
    (0, -1),
    (1, -1),
    (1, 0),
    (1, 1),
];

struct LineOfSight {
    row_step: isize,
    col_step: isize,
    distances: Vec<f64>,
}

impl LineOfSight {
    fn new(
        (row_step, col_step): (isize, isize),
        spacing: CellSpacing,
        search_distance: f64,
        longest_side: usize,
    ) -> LineOfSight {
        let step = (row_step as f64 * spacing.y).hypot(col_step as f64 * spacing.x);
        let neighbour = std::iter::once(step);
        let further = (2..longest_side)
            .map(|steps| steps as f64 * step)
            .take_while(|&distance| distance < search_distance);
        LineOfSight {
            row_step,
            col_step,
            distances: neighbour.chain(further).collect(),
        }
    }

    fn ground_ahead(
        &self,
        dem: &Raster,
        row: usize,
        col: usize,
        flat_gradient: f64,
    ) -> Option<Ordering> {
        let ground = dem.data()[row * dem.width() + col];
        let inside = steps_inside(row, self.row_step, dem.height()).min(steps_inside(
            col,
            self.col_step,
            dem.width(),
        ));
        let stride = self.row_step * dem.width() as isize + self.col_step;
        let mut index = row * dem.width() + col;
        let (mut steepest_up, mut steepest_down) = (f64::NEG_INFINITY, f64::INFINITY);
        for distance in self.distances.iter().take(inside) {
            index = index.wrapping_add_signed(stride);
            let elevation = dem.data()[index];
            if dem.is_nodata(elevation) {
                continue;
            }
            let gradient = (elevation - ground) / distance;
            steepest_up = steepest_up.max(gradient);
            steepest_down = steepest_down.min(gradient);
        }
        if steepest_up < steepest_down {
            return None;
        }
        if steepest_up.abs().max(steepest_down.abs()) <= flat_gradient {
            return Some(Ordering::Equal);
        }
        Some((steepest_up + steepest_down).total_cmp(&0.0))
    }
}

fn steps_inside(position: usize, step: isize, side: usize) -> usize {
    match step {
        -1 => position,
        1 => side - 1 - position,
        _ => usize::MAX,
    }
}

pub fn geomorphon(
    dem: &Raster,
    spacing: CellSpacing,
    search_distance: f64,
    flatness_degrees: f64,
) -> Result<Raster, Error> {
    if !(search_distance.is_finite() && search_distance > 0.0) {
        return Err(Error::InvalidInput(format!(
            "geomorphon search distance is {search_distance}, not a number above 0"
        )));
    }
    if !(0.0..90.0).contains(&flatness_degrees) {
        return Err(Error::InvalidInput(format!(
            "geomorphon flatness is {flatness_degrees} degrees, not from 0 to below 90"
        )));
    }
    let flat_gradient = flatness_degrees.to_radians().tan();
    let (width, height) = (dem.width(), dem.height());
    let lines_of_sight = DIRECTIONS
        .map(|direction| LineOfSight::new(direction, spacing, search_distance, width.max(height)));
    let mut result = Raster::new(width, height, dem.cell_size, NO_LANDFORM);
    for row in 0..height {
        for col in 0..width {
            if dem.is_nodata(dem.data()[row * width + col]) {
                continue;
            }
            let (mut lower, mut higher, mut level) = (0, 0, 0);
            for line_of_sight in &lines_of_sight {
                match line_of_sight.ground_ahead(dem, row, col, flat_gradient) {
                    Some(Ordering::Less) => lower += 1,
                    Some(Ordering::Greater) => higher += 1,
                    Some(Ordering::Equal) => level += 1,
                    None => break,
                }
            }
            if lower + higher + level == DIRECTIONS.len() {
                let landform = Landform::from_directions(lower, higher);
                result.set(row, col, f64::from(landform as u8));
            }
        }
    }
    Ok(result)
}

#[cfg(test)]
mod tests {
    use super::*;

    const CELL: f64 = 10.0;
    const SQUARE: CellSpacing = CellSpacing { x: CELL, y: CELL };
    const SIDE: usize = 9;

    fn terrain(elevation: impl Fn(f64, f64) -> f64) -> Raster {
        let cells = (0..SIDE * SIDE)
            .map(|index| {
                let (row, col) = (index / SIDE, index % SIDE);
                elevation(col as f64 - 4.0, row as f64 - 4.0)
            })
            .collect();
        Raster::from_vec(SIDE, SIDE, cells, CELL, f64::NAN).unwrap()
    }

    fn center(dem: &Raster) -> f64 {
        let landforms = geomorphon(dem, SQUARE, 35.0, 1.0).unwrap();
        landforms.get(4, 4).unwrap()
    }

    fn center_of(elevation: impl Fn(f64, f64) -> f64) -> f64 {
        center(&terrain(elevation))
    }

    #[test]
    fn simple_surfaces_have_the_landform_they_are_named_after() {
        assert_eq!(center_of(|_, _| 100.0), 1.0, "flat");
        assert_eq!(center_of(|x, y| -5.0 * x.hypot(y)), 2.0, "peak");
        assert_eq!(center_of(|x, _| -5.0 * x.abs()), 3.0, "ridge");
        assert_eq!(center_of(|x, _| -5.0 * x.max(0.0)), 4.0, "shoulder");
        assert_eq!(center_of(|x, _| 5.0 * x), 6.0, "slope");
        assert_eq!(center_of(|x, _| 5.0 * x.max(0.0)), 8.0, "footslope");
        assert_eq!(center_of(|x, _| 5.0 * x.abs()), 9.0, "valley");
        assert_eq!(center_of(|x, y| 5.0 * x.hypot(y)), 10.0, "pit");
        // min falls in four directions and rises in two, max falls in two and rises in four
        assert_eq!(center_of(|x, y| x.min(x + y)), 5.0, "spur");
        assert_eq!(center_of(|x, y| x.max(x + y)), 7.0, "hollow");
    }

    #[test]
    fn classes_beside_spur_and_hollow_are_the_published_ones() {
        for (lower, higher, landform) in [
            (4, 3, Landform::Slope),
            (3, 4, Landform::Slope),
            (6, 2, Landform::Ridge),
            (2, 6, Landform::Valley),
        ] {
            let assigned = Landform::from_directions(lower, higher);
            assert_eq!(assigned, landform, "{lower} lower and {higher} higher");
        }
    }

    #[test]
    fn upside_down_terrain_has_the_opposite_landform() {
        for lower in 0..=8 {
            for higher in 0..=8 - lower {
                let upside_down = match Landform::from_directions(lower, higher) {
                    Landform::Flat => Landform::Flat,
                    Landform::Peak => Landform::Pit,
                    Landform::Ridge => Landform::Valley,
                    Landform::Shoulder => Landform::Footslope,
                    Landform::Spur => Landform::Hollow,
                    Landform::Slope => Landform::Slope,
                    Landform::Hollow => Landform::Spur,
                    Landform::Footslope => Landform::Shoulder,
                    Landform::Valley => Landform::Ridge,
                    Landform::Pit => Landform::Peak,
                };
                assert_eq!(Landform::from_directions(higher, lower), upside_down);
            }
        }
    }

    #[test]
    fn a_rim_counts_only_inside_the_search_distance() {
        let rim = terrain(|x, y| {
            if x.abs().max(y.abs()) == 3.0 {
                20.0
            } else {
                0.0
            }
        });
        let search_with = |spacing, distance| {
            let landforms = geomorphon(&rim, spacing, distance, 1.0).unwrap();
            landforms.get(4, 4).unwrap()
        };
        let search = |distance| search_with(SQUARE, distance);
        // the rim is 30 away along rows and columns and 42.4 along diagonals
        assert_eq!(search(30.0), 1.0);
        assert_eq!(search(31.0), 8.0);
        assert_eq!(search(43.0), 10.0);
        // columns 2 wide bring the diagonal rim to 30.6
        assert_eq!(search_with(CellSpacing { x: 2.0, y: CELL }, 31.0), 10.0);
    }

    #[test]
    fn rows_and_columns_have_separate_spacing() {
        // a ridge along the column with a drop three rows north and south
        let ridge = terrain(|x, y| -5.0 * x.abs() - if y.abs() == 3.0 { 20.0 } else { 0.0 });
        let center_with = |spacing| {
            let landforms = geomorphon(&ridge, spacing, 25.0, 1.0).unwrap();
            landforms.get(4, 4).unwrap()
        };
        assert_eq!(center_with(CellSpacing { x: 2.0, y: 10.0 }), 3.0);
        assert_eq!(center_with(CellSpacing { x: 10.0, y: 2.0 }), 2.0);
    }

    #[test]
    fn ground_flatter_than_the_threshold_is_flat() {
        let tilted_by = |degrees: f64| center_of(|x, _| x * CELL * degrees.to_radians().tan());
        assert_eq!(tilted_by(0.99), 1.0);
        // the four diagonals of a plane rise by 0.71 of its slope
        assert_eq!(tilted_by(1.5), 6.0);
    }

    #[test]
    fn lines_of_sight_cross_nodata_and_cells_without_one_are_nodata() {
        let mut dem = terrain(|x, y| 5.0 * x.hypot(y));
        dem.set(4, 5, f64::NAN);
        assert_eq!(center(&dem), 10.0);
        dem.set(4, 6, f64::NAN);
        dem.set(4, 7, f64::NAN);
        assert_eq!(center(&dem), 0.0);
        let landforms = geomorphon(&dem, SQUARE, 35.0, 1.0).unwrap();
        for side in 0..SIDE {
            for (row, col) in [(0, side), (SIDE - 1, side), (side, 0), (side, SIDE - 1)] {
                assert_eq!(landforms.get(row, col), Some(0.0), "row {row} column {col}");
            }
        }
        assert_eq!(landforms.get(4, 5), Some(0.0));
    }

    #[test]
    fn bad_settings_are_named() {
        let dem = terrain(|_, _| 0.0);
        for (search_distance, flatness, name) in [
            (0.0, 1.0, "search"),
            (f64::INFINITY, 1.0, "search"),
            (35.0, -1.0, "flatness"),
            (35.0, 90.0, "flatness"),
            (35.0, f64::NAN, "flatness"),
        ] {
            let error = geomorphon(&dem, SQUARE, search_distance, flatness).unwrap_err();
            assert!(error.to_string().contains(name), "{error}");
        }
    }
}
