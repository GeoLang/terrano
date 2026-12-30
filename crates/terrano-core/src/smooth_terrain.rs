// The steps of smooth_terrain are those of FeaturePreservingSmoothing in WhiteboxTools:
//
// The MIT License (MIT)
//
// Copyright (c) 2017-2021 John Lindsay
//
// Permission is hereby granted, free of charge, to any person obtaining a copy
// of this software and associated documentation files (the "Software"), to deal
// in the Software without restriction, including without limitation the rights
// to use, copy, modify, merge, publish, distribute, sublicense, and/or sell
// copies of the Software, and to permit persons to whom the Software is
// furnished to do so, subject to the following conditions:
//
// The above copyright notice and this permission notice shall be included in all
// copies or substantial portions of the Software.
//
// THE SOFTWARE IS PROVIDED "AS IS", WITHOUT WARRANTY OF ANY KIND, EXPRESS OR
// IMPLIED, INCLUDING BUT NOT LIMITED TO THE WARRANTIES OF MERCHANTABILITY,
// FITNESS FOR A PARTICULAR PURPOSE AND NONINFRINGEMENT. IN NO EVENT SHALL THE
// AUTHORS OR COPYRIGHT HOLDERS BE LIABLE FOR ANY CLAIM, DAMAGES OR OTHER
// LIABILITY, WHETHER IN AN ACTION OF CONTRACT, TORT OR OTHERWISE, ARISING FROM,
// OUT OF OR IN CONNECTION WITH THE SOFTWARE OR THE USE OR OTHER DEALINGS IN THE
// SOFTWARE.

use crate::{CellSpacing, Error, Raster};

// whitebox's default window is 11 cells a side
const ORIENTATION_RADIUS: usize = 5;
// 10 and 20 passes raised ridges of 0.5 m lidar terrain and took no more noise out
const HEIGHT_PASSES: usize = 5;
const GRADIENT_REACH: usize = 1;
pub const SMOOTH_TERRAIN_REACH_CELLS: usize = GRADIENT_REACH + ORIENTATION_RADIUS + HEIGHT_PASSES;
const NEIGHBOURS: [(isize, isize); 8] = [
    (-1, -1),
    (-1, 0),
    (-1, 1),
    (0, -1),
    (0, 1),
    (1, -1),
    (1, 0),
    (1, 1),
];

#[derive(Clone, Copy)]
struct Orientation {
    rise_east: f64,
    rise_south: f64,
    inverse_normal_length: f64,
}

impl Orientation {
    const ABSENT: Orientation = Orientation {
        rise_east: 0.0,
        rise_south: 0.0,
        inverse_normal_length: 0.0,
    };

    fn new(rise_east: f64, rise_south: f64) -> Orientation {
        let squared_length = rise_east * rise_east + rise_south * rise_south + 1.0;
        Orientation {
            rise_east,
            rise_south,
            inverse_normal_length: 1.0 / squared_length.sqrt(),
        }
    }

    fn is_absent(self) -> bool {
        self.inverse_normal_length == 0.0
    }

    fn cosine_to(self, other: Orientation) -> f64 {
        let product = self.rise_east * other.rise_east + self.rise_south * other.rise_south + 1.0;
        product * self.inverse_normal_length * other.inverse_normal_length
    }
}

fn height_at(dem: &Raster, row: usize, col: usize, (down, right): (isize, isize)) -> Option<f64> {
    let height = dem.get(
        row.checked_add_signed(down)?,
        col.checked_add_signed(right)?,
    )?;
    (!dem.is_nodata(height)).then_some(height)
}

fn rise_per_cell(before: Option<f64>, middle: Option<f64>, after: Option<f64>) -> Option<f64> {
    match (before, middle, after) {
        (Some(before), _, Some(after)) => Some((after - before) / 2.0),
        (Some(before), Some(middle), None) => Some(middle - before),
        (None, Some(middle), Some(after)) => Some(after - middle),
        _ => None,
    }
}

fn mean_rise(rises: [Option<f64>; 3]) -> f64 {
    // horn 1981 counts the middle row or column twice
    let (mut sum, mut weights) = (0.0, 0.0);
    for (rise, weight) in rises.into_iter().zip([1.0, 2.0, 1.0]) {
        if let Some(rise) = rise {
            sum += weight * rise;
            weights += weight;
        }
    }
    if weights == 0.0 { 0.0 } else { sum / weights }
}

fn cell_orientations(dem: &Raster, spacing: CellSpacing) -> Vec<Orientation> {
    const LINES: [isize; 3] = [-1, 0, 1];
    let width = dem.width();
    let orientation = |index: usize| {
        let at = |down, right| height_at(dem, index / width, index % width, (down, right));
        if at(0, 0).is_none() {
            return Orientation::ABSENT;
        }
        let eastward = LINES.map(|row| rise_per_cell(at(row, -1), at(row, 0), at(row, 1)));
        let southward = LINES.map(|col| rise_per_cell(at(-1, col), at(0, col), at(1, col)));
        Orientation::new(
            mean_rise(eastward) / spacing.x,
            mean_rise(southward) / spacing.y,
        )
    };
    (0..dem.data().len()).map(orientation).collect()
}

fn smoothed_orientations(
    orientations: &[Orientation],
    width: usize,
    weight: impl Fn(Orientation, Orientation) -> f64,
) -> Vec<Orientation> {
    let height = orientations.len() / width;
    let around = |position: usize, side: usize| {
        position.saturating_sub(ORIENTATION_RADIUS)..(position + ORIENTATION_RADIUS + 1).min(side)
    };
    let smoothed = |(index, &orientation): (usize, &Orientation)| {
        if orientation.is_absent() {
            return Orientation::ABSENT;
        }
        let columns = around(index % width, width);
        let (mut rise_east, mut rise_south, mut weights) = (0.0, 0.0, 0.0);
        for row in around(index / width, height) {
            for neighbour in &orientations[row * width + columns.start..row * width + columns.end] {
                let weight = weight(orientation, *neighbour);
                rise_east += weight * neighbour.rise_east;
                rise_south += weight * neighbour.rise_south;
                weights += weight;
            }
        }
        Orientation::new(rise_east / weights, rise_south / weights)
    };
    orientations.iter().enumerate().map(smoothed).collect()
}

#[derive(Clone, Copy)]
struct StepToPlanes {
    shares: [f32; 8],
    level_step: f32,
}

fn steps_to_planes(
    orientations: &[Orientation],
    width: usize,
    spacing: CellSpacing,
    weight: impl Fn(Orientation, Orientation) -> f64,
) -> Vec<StepToPlanes> {
    let step = |(index, &orientation): (usize, &Orientation)| {
        let (row, col) = (index / width, index % width);
        let neighbour_at = |(down, right): (isize, isize)| {
            let col = col.checked_add_signed(right).filter(|&col| col < width)?;
            orientations.get(row.checked_add_signed(down)? * width + col)
        };
        // without the cell itself, a ditch one cell wide swings up and down from pass to pass
        let mut weights = weight(orientation, orientation);
        let mut level_step = 0.0;
        let of_neighbours = NEIGHBOURS.map(|(down, right)| {
            let neighbour = *neighbour_at((down, right)).unwrap_or(&Orientation::ABSENT);
            let weight = weight(orientation, neighbour);
            let rise = neighbour.rise_east * right as f64 * spacing.x
                + neighbour.rise_south * down as f64 * spacing.y;
            weights += weight;
            level_step -= weight * rise;
            weight
        });
        StepToPlanes {
            shares: of_neighbours.map(|weight| (weight / weights) as f32),
            level_step: (level_step / weights) as f32,
        }
    };
    orientations.iter().enumerate().map(step).collect()
}

pub fn smooth_terrain(
    dem: &Raster,
    spacing: CellSpacing,
    widest_angle_degrees: f64,
    largest_change: f64,
) -> Result<Raster, Error> {
    if !(widest_angle_degrees > 0.0 && widest_angle_degrees < 90.0) {
        return Err(Error::InvalidInput(format!(
            "the widest angle of smooth_terrain is {widest_angle_degrees} degrees, not between 0 and 90"
        )));
    }
    if !(largest_change.is_finite() && largest_change > 0.0) {
        return Err(Error::InvalidInput(format!(
            "the largest change of smooth_terrain is {largest_change}, not a number above 0"
        )));
    }
    let (width, height) = (dem.width(), dem.height());
    let mut result = Raster::new(width, height, dem.cell_size, dem.nodata);
    if width == 0 || height == 0 {
        return Ok(result);
    }
    let smallest_cosine = widest_angle_degrees.to_radians().cos();
    // sun and others 2007 square how far the cosine of the angle is above that of the widest one
    let weight = |of_cell: Orientation, of_neighbour: Orientation| {
        let above = of_cell.cosine_to(of_neighbour) - smallest_cosine;
        above.max(0.0).powi(2)
    };
    let steps = {
        let noisy = cell_orientations(dem, spacing);
        let smoothed = smoothed_orientations(&noisy, width, weight);
        drop(noisy);
        steps_to_planes(&smoothed, width, spacing, weight)
    };
    let present = |height: f64| !dem.is_nodata(height);
    // zero times nan is nan
    let mut heights: Vec<f64> = dem
        .data()
        .iter()
        .map(|&height| if present(height) { height } else { 0.0 })
        .collect();
    let mut before = heights.clone();
    for _ in 0..HEIGHT_PASSES {
        std::mem::swap(&mut before, &mut heights);
        for row in 0..height {
            let rows = [row.saturating_sub(1), row, (row + 1).min(height - 1)];
            for col in 0..width {
                let cell = row * width + col;
                let original = dem.data()[cell];
                if !present(original) {
                    continue;
                }
                let columns = [col.saturating_sub(1), col, (col + 1).min(width - 1)];
                let step = &steps[cell];
                let mut change = f64::from(step.level_step);
                for (share, (down, right)) in step.shares.iter().zip(NEIGHBOURS) {
                    let neighbour =
                        rows[(down + 1) as usize] * width + columns[(right + 1) as usize];
                    change += f64::from(*share) * (before[neighbour] - before[cell]);
                }
                heights[cell] = (before[cell] + change)
                    .clamp(original - largest_change, original + largest_change);
            }
        }
    }
    for (index, height) in heights.into_iter().enumerate() {
        if present(dem.data()[index]) {
            result.data_mut()[index] = height;
        }
    }
    Ok(result)
}

#[cfg(test)]
mod tests {
    use super::*;

    const NODATA: f64 = -9999.0;
    const SIDE: usize = 41;
    const SQUARE: CellSpacing = CellSpacing { x: 1.0, y: 1.0 };

    fn terrain(height: impl Fn(usize, usize) -> f64) -> Raster {
        let cells = (0..SIDE * SIDE)
            .map(|index| height(index / SIDE, index % SIDE))
            .collect();
        Raster::from_vec(SIDE, SIDE, cells, 1.0, NODATA).unwrap()
    }

    fn largest_difference(a: &Raster, b: &Raster) -> f64 {
        let differences = a.data().iter().zip(b.data()).map(|(a, b)| (a - b).abs());
        differences.fold(0.0, f64::max)
    }

    fn chequered(height: f64, row: usize, col: usize) -> f64 {
        if (row + col).is_multiple_of(2) {
            height
        } else {
            -height
        }
    }

    #[test]
    fn a_plane_stays_a_plane_up_to_its_edges_and_a_hole_stays_a_hole() {
        let spacing = CellSpacing { x: 5.0, y: 10.0 };
        let is_hole = |row: usize, col: usize| (15..18).contains(&row) && (20..30).contains(&col);
        let plane = terrain(|row, col| {
            if is_hole(row, col) {
                return NODATA;
            }
            900.0 + 0.4 * col as f64 * spacing.x - 0.3 * row as f64 * spacing.y
        });
        let smoothed = smooth_terrain(&plane, spacing, 20.0, 1.0).unwrap();
        assert!(largest_difference(&smoothed, &plane) < 1e-4);
        assert_eq!(smoothed.get(16, 25), Some(NODATA));
    }

    #[test]
    fn noise_goes_and_a_change_ends_at_its_largest() {
        let level = terrain(|_, _| 0.0);
        let noise = terrain(|row, col| chequered(0.3, row, col));
        let smoothed = smooth_terrain(&noise, SQUARE, 20.0, 1.0).unwrap();
        // the noise is a slope in the edge cells
        for row in 12..SIDE - 12 {
            for col in 12..SIDE - 12 {
                assert!(smoothed.get(row, col).unwrap().abs() < 1e-3, "{row} {col}");
            }
        }
        let limited = smooth_terrain(&noise, SQUARE, 20.0, 0.1).unwrap();
        assert!((limited.get(20, 20).unwrap() - 0.2).abs() < 1e-9);
        assert!((limited.get(20, 21).unwrap() + 0.2).abs() < 1e-9);
        assert!(largest_difference(&limited, &level) < 0.3 + 1e-9);
    }

    fn ditch(depth: f64) -> Raster {
        // horn's gradient beside it is half of the depth, 26.6 degrees for 1 and 14 for 0.5
        terrain(|_, col| if col == 20 { -depth } else { 0.0 })
    }

    #[test]
    fn a_ditch_stays_where_its_banks_are_steeper_than_the_angle() {
        let deep = ditch(1.0);
        let smoothed = smooth_terrain(&deep, SQUARE, 20.0, 1.0).unwrap();
        assert!(largest_difference(&smoothed, &deep) < 1e-6);
        let shallow = ditch(0.5);
        let smoothed = smooth_terrain(&shallow, SQUARE, 20.0, 1.0).unwrap();
        assert!(smoothed.get(20, 20).unwrap() > -0.45);
        let kept = smooth_terrain(&shallow, SQUARE, 10.0, 1.0).unwrap();
        assert!(largest_difference(&kept, &shallow) < 1e-6);
    }

    #[test]
    fn noise_on_the_bottom_of_a_narrow_ditch_goes() {
        let bottom = |row: usize| if row.is_multiple_of(2) { -0.9 } else { -1.1 };
        let noisy = terrain(|row, col| if col == 20 { bottom(row) } else { 0.0 });
        let smoothed = smooth_terrain(&noisy, SQUARE, 20.0, 1.0).unwrap();
        for row in 12..SIDE - 12 {
            let height = smoothed.get(row, 20).unwrap();
            assert!((height + 1.0).abs() < 1e-3, "row {row}: {height}");
        }
    }

    #[test]
    fn a_terrain_turned_by_half_a_turn_gives_the_same_heights() {
        let hills = |row: usize, col: usize| {
            let (x, y) = (col as f64, row as f64);
            4.0 * (x / 6.0).sin() * (y / 9.0).cos() + 0.4 * (x * 12.9 + y * 78.2).sin()
        };
        let turned = terrain(|row, col| hills(SIDE - 1 - row, SIDE - 1 - col));
        let mut turned = smooth_terrain(&turned, SQUARE, 20.0, 1.0).unwrap();
        turned.data_mut().reverse();
        let smoothed = smooth_terrain(&terrain(hills), SQUARE, 20.0, 1.0).unwrap();
        assert!(largest_difference(&smoothed, &turned) < 1e-5);
        assert!(largest_difference(&smoothed, &terrain(hills)) > 0.1);
    }

    #[test]
    fn rough_hills_have_the_heights_of_a_second_calculation() {
        let spacing = CellSpacing { x: 1.0, y: 1.5 };
        let hills = terrain(|row, col| {
            let (x, y) = (col as f64, row as f64);
            4.0 * (x / 6.0).sin() * (y / 9.0).cos() + 0.4 * (x * 12.9 + y * 78.2).sin()
        });
        let smoothed = smooth_terrain(&hills, spacing, 20.0, 1.0).unwrap();
        // numpy gave these from the description of the op, with unit normals in place of cosines of gradients
        for (row, col, expected) in [
            (0, 0, 0.21645),
            (7, 30, -2.85248),
            (12, 0, 0.02559),
            (20, 20, 0.50733),
            (25, 26, 3.68014),
            (33, 11, -3.52459),
        ] {
            let height = smoothed.get(row, col).unwrap();
            assert!((height - expected).abs() < 1e-4, "{row} {col}: {height}");
        }
    }

    #[test]
    fn a_largest_change_of_zero_and_an_angle_of_ninety_are_refused() {
        let level = terrain(|_, _| 0.0);
        assert!(smooth_terrain(&level, SQUARE, 90.0, 1.0).is_err());
        assert!(smooth_terrain(&level, SQUARE, 20.0, 0.0).is_err());
    }
}
