use std::collections::{BTreeMap, HashMap};

use crate::Raster;

/// A contour line (connected polyline at a single elevation).
#[derive(Debug, Clone)]
pub struct ContourLine {
    pub level: f64,
    pub level_index: i64,
    pub vertices: Vec<ContourVertex>,
}

#[derive(Debug, Clone, Copy, PartialEq)]
pub struct ContourVertex {
    pub row: usize,
    pub col: usize,
    pub row_fraction: f64,
    pub col_fraction: f64,
}

impl ContourVertex {
    pub fn cell_position(&self) -> (f64, f64) {
        (
            self.col as f64 + self.col_fraction,
            self.row as f64 + self.row_fraction,
        )
    }

    fn across(row: usize, col: usize, fraction: f64) -> ContourVertex {
        if fraction == 1.0 {
            return ContourVertex::at_center(row, col + 1);
        }
        ContourVertex {
            row,
            col,
            row_fraction: 0.0,
            col_fraction: fraction,
        }
    }

    fn down(row: usize, col: usize, fraction: f64) -> ContourVertex {
        if fraction == 1.0 {
            return ContourVertex::at_center(row + 1, col);
        }
        ContourVertex {
            row,
            col,
            row_fraction: fraction,
            col_fraction: 0.0,
        }
    }

    fn at_center(row: usize, col: usize) -> ContourVertex {
        ContourVertex {
            row,
            col,
            row_fraction: 0.0,
            col_fraction: 0.0,
        }
    }
}

#[derive(Debug, Clone, Copy)]
struct ContourSegment {
    start: ContourVertex,
    end: ContourVertex,
}

/// Generate contour lines from a DEM raster using marching squares.
///
/// # Arguments
/// * `dem` — input elevation raster
/// * `interval` — elevation interval between contours
/// * `base` — base elevation to start contours from (often 0.0)
///
/// # Returns
/// Vector of contour lines, each with a level and vertex list.
pub fn contours(dem: &Raster, interval: f64, base: f64) -> Vec<ContourLine> {
    if !interval.is_finite() || interval <= 0.0 || dem.width() < 2 || dem.height() < 2 {
        return Vec::new();
    }

    // Find elevation range
    let mut min_z = f64::MAX;
    let mut max_z = f64::MIN;
    for row in 0..dem.height() {
        for col in 0..dem.width() {
            let v = dem.get(row, col).unwrap();
            if !dem.is_nodata(v) {
                min_z = min_z.min(v);
                max_z = max_z.max(v);
            }
        }
    }

    if min_z > max_z {
        return Vec::new();
    }

    let first_index = ((min_z - base) / interval).ceil();
    let last_index = ((max_z - base) / interval).floor();
    // f64 holds every integer up to 2^53 exactly
    let exact = |index: f64| index.is_finite() && index.abs() <= 2f64.powi(53);
    if !exact(first_index) || !exact(last_index) {
        return Vec::new();
    }

    // running sums round differently in windows with different minima
    let level_at = |level_index: i64| base + level_index as f64 * interval;
    let mut segments_by_level: BTreeMap<i64, Vec<ContourSegment>> = BTreeMap::new();

    for row in 0..dem.height() - 1 {
        for col in 0..dem.width() - 1 {
            let corners = [
                (row, col),
                (row, col + 1),
                (row + 1, col + 1),
                (row + 1, col),
            ]
            .map(|(row, col)| dem.get(row, col).unwrap());
            if corners.iter().any(|&corner| dem.is_nodata(corner)) {
                continue;
            }
            let lowest = corners.into_iter().fold(f64::INFINITY, f64::min);
            let highest = corners.into_iter().fold(f64::NEG_INFINITY, f64::max);
            // the division rounds, so a level on a corner can be one index further out
            let first = (((lowest - base) / interval).ceil() - 1.0).max(first_index);
            let last = (((highest - base) / interval).floor() + 1.0).min(last_index);
            for level_index in first as i64..=last as i64 {
                let segments = segments_in_square(row, col, corners, level_at(level_index));
                if !segments.is_empty() {
                    segments_by_level
                        .entry(level_index)
                        .or_default()
                        .extend(segments);
                }
            }
        }
    }

    segments_by_level
        .into_iter()
        .flat_map(|(level_index, segments)| {
            connect_segments(segments, level_at(level_index), level_index)
        })
        .collect()
}

fn segments_in_square(
    row: usize,
    col: usize,
    [tl, tr, br, bl]: [f64; 4],
    level: f64,
) -> Vec<ContourSegment> {
    // Classify corners: 1 if above or at level, 0 if below
    let case = ((tl >= level) as u8)
        | (((tr >= level) as u8) << 1)
        | (((br >= level) as u8) << 2)
        | (((bl >= level) as u8) << 3);

    let top = ContourVertex::across(row, col, lerp_edge(tl, tr, level));
    let right = ContourVertex::down(row, col + 1, lerp_edge(tr, br, level));
    let bottom = ContourVertex::across(row + 1, col, lerp_edge(bl, br, level));
    let left = ContourVertex::down(row, col, lerp_edge(tl, bl, level));

    match case {
        1 => vec![seg(left, top)],
        2 => vec![seg(top, right)],
        3 => vec![seg(left, right)],
        4 => vec![seg(right, bottom)],
        // gdal_contour pairs a saddle's top edge with its right, bottom with left
        5 => vec![seg(right, top), seg(left, bottom)],
        6 => vec![seg(top, bottom)],
        7 => vec![seg(left, bottom)],
        8 => vec![seg(bottom, left)],
        9 => vec![seg(bottom, top)],
        10 => vec![seg(top, right), seg(bottom, left)],
        11 => vec![seg(bottom, right)],
        12 => vec![seg(right, left)],
        13 => vec![seg(right, top)],
        14 => vec![seg(top, left)],
        // all corners above or all below
        _ => Vec::new(),
    }
}

fn seg(start: ContourVertex, end: ContourVertex) -> ContourSegment {
    ContourSegment { start, end }
}

/// Linear interpolation along an edge to find where the contour crosses.
fn lerp_edge(v1: f64, v2: f64, level: f64) -> f64 {
    if (v2 - v1).abs() < 1e-12 {
        0.5
    } else {
        (level - v1) / (v2 - v1)
    }
}

struct SegmentLinker {
    segments: Vec<ContourSegment>,
    used: Vec<bool>,
    segments_at_cell: HashMap<(usize, usize), Vec<usize>>,
}

impl SegmentLinker {
    fn new(segments: Vec<ContourSegment>) -> SegmentLinker {
        let mut segments_at_cell: HashMap<(usize, usize), Vec<usize>> = HashMap::new();
        for (index, segment) in segments.iter().enumerate() {
            for vertex in [segment.start, segment.end] {
                segments_at_cell
                    .entry((vertex.row, vertex.col))
                    .or_default()
                    .push(index);
            }
        }
        SegmentLinker {
            used: vec![false; segments.len()],
            segments,
            segments_at_cell,
        }
    }

    fn vertices_beyond(&mut self, mut tip: ContourVertex) -> Vec<ContourVertex> {
        let mut vertices = Vec::new();
        while let Some(index) = self.first_unused_at(tip) {
            self.used[index] = true;
            let segment = &self.segments[index];
            tip = if segment.start == tip {
                segment.end
            } else {
                segment.start
            };
            vertices.push(tip);
        }
        vertices
    }

    fn first_unused_at(&self, vertex: ContourVertex) -> Option<usize> {
        self.segments_at_cell[&(vertex.row, vertex.col)]
            .iter()
            .copied()
            .find(|&index| {
                let segment = &self.segments[index];
                !self.used[index] && (segment.start == vertex || segment.end == vertex)
            })
    }
}

fn connect_segments(
    segments: Vec<ContourSegment>,
    level: f64,
    level_index: i64,
) -> Vec<ContourLine> {
    let mut linker = SegmentLinker::new(segments);
    let mut lines = Vec::new();

    for first in 0..linker.segments.len() {
        if linker.used[first] {
            continue;
        }
        linker.used[first] = true;

        let ContourSegment { start, end } = linker.segments[first];
        let after = linker.vertices_beyond(end);
        let mut vertices = linker.vertices_beyond(start);
        vertices.reverse();
        vertices.extend([start, end]);
        vertices.extend(after);

        lines.push(ContourLine {
            level,
            level_index,
            vertices,
        });
    }

    lines
}

pub fn fill_sinks(dem: &Raster) -> Raster {
    // barnes, lehman and mulla 2014 priority-flood, epsilon variant
    use std::cmp::Ordering;
    use std::collections::BinaryHeap;

    let w = dem.width();
    let h = dem.height();
    let mut output = dem.clone();
    let mut in_queue = vec![false; w * h];

    // Min-heap (reverse ordering for BinaryHeap which is max-heap)
    #[derive(PartialEq)]
    struct Cell {
        elevation: f64,
        row: usize,
        col: usize,
    }

    impl Eq for Cell {}

    impl PartialOrd for Cell {
        fn partial_cmp(&self, other: &Self) -> Option<Ordering> {
            Some(self.cmp(other))
        }
    }

    impl Ord for Cell {
        fn cmp(&self, other: &Self) -> Ordering {
            // Reverse for min-heap behavior
            other
                .elevation
                .partial_cmp(&self.elevation)
                .unwrap_or(Ordering::Equal)
        }
    }

    let mut heap = BinaryHeap::new();

    // 8-connected neighbors
    let dr: [i32; 8] = [0, 1, 1, 1, 0, -1, -1, -1];
    let dc: [i32; 8] = [1, 1, 0, -1, -1, -1, 0, 1];

    // Initialize: cells on the edge or next to nodata are outlets
    for row in 0..h {
        for col in 0..w {
            let val = dem.get(row, col).unwrap();
            if dem.is_nodata(val) {
                continue;
            }
            let is_outlet = (0..8).any(|d| {
                let nr = row as i32 + dr[d];
                let nc = col as i32 + dc[d];
                nr < 0
                    || nr >= h as i32
                    || nc < 0
                    || nc >= w as i32
                    || dem.is_nodata(dem.get(nr as usize, nc as usize).unwrap())
            });
            if is_outlet {
                heap.push(Cell {
                    elevation: val,
                    row,
                    col,
                });
                in_queue[row * w + col] = true;
            }
        }
    }

    // Process cells in elevation order
    while let Some(cell) = heap.pop() {
        for d in 0..8 {
            let nr = cell.row as i32 + dr[d];
            let nc = cell.col as i32 + dc[d];

            if nr < 0 || nr >= h as i32 || nc < 0 || nc >= w as i32 {
                continue;
            }

            let nr = nr as usize;
            let nc = nc as usize;
            let idx = nr * w + nc;

            if in_queue[idx] {
                continue;
            }

            in_queue[idx] = true;
            let neighbor_val = dem.get(nr, nc).unwrap();

            if dem.is_nodata(neighbor_val) {
                continue;
            }

            // flow_direction gives cells with no strictly lower neighbour no direction
            let filled_val = if neighbor_val <= cell.elevation {
                cell.elevation.next_up()
            } else {
                neighbor_val
            };
            output.set(nr, nc, filled_val);

            heap.push(Cell {
                elevation: filled_val,
                row: nr,
                col: nc,
            });
        }
    }

    output
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn test_contours_simple_slope() {
        // 5x5 DEM with linear slope from 0 to 4
        let mut data = Vec::new();
        for row in 0..5 {
            for _col in 0..5 {
                data.push(row as f64);
            }
        }
        let dem = Raster::from_vec(5, 5, data, 1.0, -9999.0).unwrap();
        let result = contours(&dem, 1.0, 0.0);

        // Should have contours at 1, 2, 3 (0 and 4 are exact boundaries)
        let levels: Vec<f64> = result.iter().map(|c| c.level).collect();
        assert!(levels.contains(&1.0));
        assert!(levels.contains(&2.0));
        assert!(levels.contains(&3.0));
    }

    #[test]
    fn test_contours_have_vertices() {
        // 4x4 ramp
        let data: Vec<f64> = (0..16).map(|i| (i / 4) as f64 * 10.0).collect();
        let dem = Raster::from_vec(4, 4, data, 1.0, -9999.0).unwrap();
        let result = contours(&dem, 5.0, 0.0);

        for line in &result {
            assert!(
                line.vertices.len() >= 2,
                "contour at {} has {} vertices",
                line.level,
                line.vertices.len()
            );
        }
    }

    fn window(
        value: impl Fn(usize, usize) -> f64,
        first_row: usize,
        first_col: usize,
        rows: usize,
        cols: usize,
    ) -> Raster {
        let mut data = Vec::with_capacity(rows * cols);
        for row in first_row..first_row + rows {
            for col in first_col..first_col + cols {
                data.push(value(row, col));
            }
        }
        Raster::from_vec(cols, rows, data, 1.0, -9999.0).unwrap()
    }

    #[test]
    fn a_level_is_the_same_in_windows_with_different_minima() {
        let ramp = |row: usize, col: usize| 0.37 * col as f64 + 0.011 * row as f64;
        let levels = |dem: &Raster| -> HashMap<i64, u64> {
            contours(dem, 0.1, 0.05)
                .iter()
                .map(|line| (line.level_index, line.level.to_bits()))
                .collect()
        };
        let low = levels(&window(ramp, 0, 0, 4, 20));
        let high = levels(&window(ramp, 0, 9, 4, 11));
        let shared: Vec<i64> = high
            .keys()
            .filter(|k| low.contains_key(k))
            .copied()
            .collect();
        assert!(shared.len() >= 10, "only {} shared levels", shared.len());
        for k in shared {
            assert_eq!(low[&k], high[&k], "level index {k}");
            assert_eq!(f64::from_bits(low[&k]), 0.05 + k as f64 * 0.1);
        }
    }

    #[test]
    fn a_base_far_outside_the_data_returns_instead_of_looping() {
        let dem = Raster::from_vec(2, 2, vec![1.0, 2.0, 3.0, 4.0], 1.0, -9999.0).unwrap();
        for base in [-1e19, 1e19, f64::NEG_INFINITY, f64::INFINITY, f64::NAN] {
            assert!(contours(&dem, 1.0, base).is_empty(), "base {base}");
        }
        assert_eq!(contours(&dem, 1.0, 0.5).len(), 3);
    }

    fn cone(row: usize, col: usize) -> f64 {
        300.0 - 7.3 * (col as f64 - 9.4).hypot(row as f64 - 7.7)
    }

    type GlobalCrossing = (i64, usize, usize, u64, u64);

    fn global_crossings(
        dem: &Raster,
        first_row: usize,
        first_col: usize,
        keep: impl Fn(&ContourVertex, usize, usize) -> bool,
    ) -> Vec<GlobalCrossing> {
        let mut crossings: Vec<GlobalCrossing> = contours(dem, 10.0, 0.0)
            .iter()
            .flat_map(|line| line.vertices.iter().map(move |v| (line.level_index, v)))
            .filter(|(_, v)| keep(v, v.row + first_row, v.col + first_col))
            .map(|(level_index, v)| {
                (
                    level_index,
                    v.row + first_row,
                    v.col + first_col,
                    v.row_fraction.to_bits(),
                    v.col_fraction.to_bits(),
                )
            })
            .collect();
        crossings.sort_unstable();
        crossings.dedup();
        crossings
    }

    #[test]
    fn windows_sharing_a_column_pair_agree_on_its_crossings_bit_for_bit() {
        // the squares between columns 9 and 10 lie in both windows
        let in_shared_squares = |v: &ContourVertex, _: usize, col: usize| {
            col == 9 || (col == 10 && v.col_fraction == 0.0)
        };
        let left = global_crossings(&window(cone, 0, 0, 16, 11), 0, 0, in_shared_squares);
        let right = global_crossings(&window(cone, 0, 9, 16, 11), 0, 9, in_shared_squares);
        assert!(left.len() >= 8, "only {} crossings", left.len());
        assert_eq!(left, right);
    }

    #[test]
    fn windows_sharing_a_row_pair_agree_on_its_crossings_bit_for_bit() {
        // the squares between rows 7 and 8 lie in both windows
        let in_shared_squares = |v: &ContourVertex, row: usize, _: usize| {
            row == 7 || (row == 8 && v.row_fraction == 0.0)
        };
        let upper = global_crossings(&window(cone, 0, 0, 9, 20), 0, 0, in_shared_squares);
        let lower = global_crossings(&window(cone, 7, 0, 9, 20), 7, 0, in_shared_squares);
        assert!(upper.len() >= 8, "only {} crossings", upper.len());
        assert_eq!(upper, lower);
    }

    fn square_edge(v: &ContourVertex) -> &'static str {
        match (v.row, v.col, v.row_fraction > 0.0, v.col_fraction > 0.0) {
            (0, 0, false, true) => "top",
            (0, 1, true, false) => "right",
            (1, 0, false, true) => "bottom",
            (0, 0, true, false) => "left",
            other => panic!("{other:?} is not on an edge of the square"),
        }
    }

    #[test]
    fn a_saddle_pairs_its_top_edge_with_its_right_and_its_bottom_with_its_left() {
        // gdal_contour 3.13 draws these same pairs for every square and level below
        let saddles = [
            ([10.0, 0.0, 2.0, 10.0], 5.0),
            ([10.0, 0.0, 0.0, 8.0], 5.0),
            ([10.0, 0.0, 0.0, 10.0], 2.0),
            ([10.0, 0.0, 0.0, 10.0], 8.0),
            ([0.0, 10.0, 10.0, 0.0], 2.0),
            ([0.0, 10.0, 10.0, 0.0], 8.0),
        ];
        for (values, level) in saddles {
            let dem = Raster::from_vec(2, 2, values.to_vec(), 1.0, -9999.0).unwrap();
            let mut pairs: Vec<[&str; 2]> = contours(&dem, level, 0.0)
                .iter()
                .filter(|line| line.level == level)
                .map(|line| {
                    let mut ends = [
                        square_edge(&line.vertices[0]),
                        square_edge(&line.vertices[line.vertices.len() - 1]),
                    ];
                    ends.sort_unstable();
                    ends
                })
                .collect();
            pairs.sort_unstable();
            assert_eq!(
                pairs,
                [["bottom", "left"], ["right", "top"]],
                "{values:?} at level {level}"
            );
        }
    }

    #[test]
    fn segments_join_into_one_ring_around_a_peak_and_one_line_that_grows_both_ways() {
        let positions = |cols: usize, values: &[f64]| -> Vec<Vec<(f64, f64)>> {
            let rows = values.len() / cols;
            let dem = Raster::from_vec(cols, rows, values.to_vec(), 1.0, -9999.0).unwrap();
            let lines = contours(&dem, 100.0, 5.0);
            lines
                .iter()
                .map(|line| line.vertices.iter().map(|v| v.cell_position()).collect())
                .collect()
        };
        #[rustfmt::skip]
        let peak = [
            0.0,  0.0, 0.0,
            0.0, 10.0, 0.0,
            0.0,  0.0, 0.0,
        ];
        let ring = [(1.0, 0.5), (0.5, 1.0), (1.0, 1.5), (1.5, 1.0), (1.0, 0.5)];
        assert_eq!(positions(3, &peak), [ring]);

        #[rustfmt::skip]
        let spur = [
            0.0,  0.0,  0.0, 0.0,
            0.0, 10.0, 10.0, 0.0,
            0.0, 10.0, 10.0, 0.0,
        ];
        let around_spur = [
            (2.5, 2.0),
            (2.5, 1.0),
            (2.0, 0.5),
            (1.0, 0.5),
            (0.5, 1.0),
            (0.5, 2.0),
        ];
        assert_eq!(positions(4, &spur), [around_spur]);
    }

    #[test]
    fn a_peak_as_high_as_a_level_has_a_ring_at_it_beside_higher_ground() {
        let (interval, base) = (0.1, 0.3);
        for level_index in 1..40 {
            let peak = base + level_index as f64 * interval;
            let mut values = vec![base; 9 * 5];
            values[2 * 9 + 2] = peak;
            values[2 * 9 + 6] = 10.0;
            let dem = Raster::from_vec(9, 5, values, 1.0, -9999.0).unwrap();
            let levels_around_peak: Vec<i64> = contours(&dem, interval, base)
                .iter()
                .filter(|line| line.vertices.iter().all(|vertex| vertex.col <= 3))
                .map(|line| line.level_index)
                .filter(|&index| index > 0)
                .collect();
            let expected: Vec<i64> = (1..=level_index).collect();
            assert_eq!(levels_around_peak, expected);
        }
    }

    #[test]
    fn test_fill_sinks_flat() {
        let data = vec![5.0; 25];
        let dem = Raster::from_vec(5, 5, data, 1.0, -9999.0).unwrap();
        let filled = fill_sinks(&dem);
        for row in 0..5 {
            for col in 0..5 {
                let level = filled.get(row, col).unwrap();
                let is_edge = row == 0 || row == 4 || col == 0 || col == 4;
                if is_edge {
                    assert_eq!(level, 5.0, "edge ({row},{col})");
                } else {
                    assert!(
                        level > 5.0 && level < 5.0 + 1e-12,
                        "({row},{col}) at {level}"
                    );
                }
            }
        }
    }

    #[test]
    fn test_fill_sinks_drains_into_nodata() {
        // a ring at 3 around a nodata hole, inside a rim at 10
        #[rustfmt::skip]
        let data = vec![
            10.0, 10.0,    10.0, 10.0, 10.0,
            10.0,  3.0,     3.0,  3.0, 10.0,
            10.0,  3.0, -9999.0,  3.0, 10.0,
            10.0,  3.0,     3.0,  3.0, 10.0,
            10.0, 10.0,    10.0, 10.0, 10.0,
        ];
        let dem = Raster::from_vec(5, 5, data, 1.0, -9999.0).unwrap();
        let filled = fill_sinks(&dem);
        for row in 1..4 {
            for col in 1..4 {
                if (row, col) == (2, 2) {
                    continue;
                }
                assert_eq!(filled.get(row, col).unwrap(), 3.0, "({row},{col})");
            }
        }
        assert_eq!(filled.get(2, 2).unwrap(), -9999.0);
    }

    #[test]
    fn test_fill_sinks_single_pit() {
        // 5x5 grid: edges slope from 10 down to 3 at bottom-center,
        // interior at 5, with center pit at 1.
        // The outlet is at bottom edge (value 3), so interior fills to 5 (min surrounding).
        #[rustfmt::skip]
        let data = vec![
            10.0, 10.0, 10.0, 10.0, 10.0,
            10.0,  5.0,  5.0,  5.0, 10.0,
            10.0,  5.0,  1.0,  5.0, 10.0,
            10.0,  5.0,  5.0,  5.0, 10.0,
            10.0, 10.0,  3.0, 10.0, 10.0,
        ];
        let dem = Raster::from_vec(5, 5, data, 1.0, -9999.0).unwrap();
        let filled = fill_sinks(&dem);

        // The center pit is raised just above 5.0 (level of surrounding cells)
        // since water can now drain out through the 3.0 outlet at bottom
        let center = filled.get(2, 2).unwrap();
        assert!(
            center > 5.0 && center < 5.0 + 1e-12,
            "pit should be filled to just above 5.0, got {center}"
        );

        // Edge cells should remain unchanged
        assert_eq!(filled.get(0, 0).unwrap(), 10.0);
        // Outlet should remain unchanged
        assert_eq!(filled.get(4, 2).unwrap(), 3.0);
    }

    #[test]
    fn test_fill_sinks_preserves_drainage() {
        // Slope from top to bottom — no sinks, should be unchanged
        let mut data = Vec::new();
        for row in 0..5 {
            for _col in 0..5 {
                data.push((4 - row) as f64); // decreasing from top to bottom
            }
        }
        let dem = Raster::from_vec(5, 5, data.clone(), 1.0, -9999.0).unwrap();
        let filled = fill_sinks(&dem);
        for (i, &expected) in data.iter().enumerate() {
            let row = i / 5;
            let col = i % 5;
            assert_eq!(filled.get(row, col).unwrap(), expected);
        }
    }
}
