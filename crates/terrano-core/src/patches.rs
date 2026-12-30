use std::ops::Range;

use crate::Raster;

#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum Connectedness {
    Four,
    Eight,
}

pub const NO_PATCH: u32 = u32::MAX;

#[derive(Debug, Clone)]
pub struct PatchLabels {
    // of each cell, in the order of their first cells, NO_PATCH on nodata
    pub patches: Vec<u32>,
    pub values: Vec<f64>,
}

fn first_cell(parents: &mut [u32], mut cell: u32) -> u32 {
    while parents[cell as usize] != cell {
        let above = parents[parents[cell as usize] as usize];
        parents[cell as usize] = above;
        cell = above;
    }
    cell
}

pub fn label_patches(raster: &Raster, connectedness: Connectedness) -> PatchLabels {
    let (width, cells) = (raster.width(), raster.data());
    assert!(cells.len() < NO_PATCH as usize, "cell numbers have 32 bits");
    // the parent of a cell is an earlier cell of its patch until the second pass
    let mut patches = vec![NO_PATCH; cells.len()];
    for (index, &value) in cells.iter().enumerate() {
        if raster.is_nodata(value) {
            continue;
        }
        patches[index] = index as u32;
        let column = index % width;
        let is_below = index >= width;
        let diagonals = is_below && connectedness == Connectedness::Eight;
        let earlier = [
            (column > 0, 1),
            (is_below, width),
            (diagonals && column > 0, width + 1),
            (diagonals && column + 1 < width, width - 1),
        ];
        for (_, distance) in earlier.into_iter().filter(|(is_inside, _)| *is_inside) {
            let other = index - distance;
            if cells[other] == value {
                let first = first_cell(&mut patches, index as u32);
                let of_other = first_cell(&mut patches, other as u32);
                patches[first.max(of_other) as usize] = first.min(of_other);
            }
        }
    }
    let mut values = Vec::new();
    for index in 0..patches.len() {
        let parent = patches[index];
        if parent == index as u32 {
            patches[index] = values.len() as u32;
            values.push(cells[index]);
        } else if parent != NO_PATCH {
            patches[index] = patches[parent as usize];
        }
    }
    PatchLabels { patches, values }
}

#[derive(Debug, Clone, Copy, PartialEq)]
pub struct Patch {
    pub value: f64,
    pub cells: u64,
    // cell sides around the patch and its holes
    pub sides: u64,
    pub sides_at_other_patches: u64,
    // between the middles of the closest cells, to the nearest patch with the same value
    pub cells_to_nearest: Option<f64>,
}

impl Patch {
    pub fn shape_index(&self) -> f64 {
        self.sides as f64 / (4.0 * (self.cells as f64).sqrt())
    }
}

#[derive(Debug, Clone, Copy)]
struct RimCell {
    column: u32,
    row: u32,
    patch: u32,
}

pub fn measure_patches(labels: &PatchLabels, width: usize) -> Vec<Patch> {
    let mut patches: Vec<Patch> = labels
        .values
        .iter()
        .map(|&value| Patch {
            value,
            cells: 0,
            sides: 0,
            sides_at_other_patches: 0,
            cells_to_nearest: None,
        })
        .collect();
    let cells = &labels.patches;
    let mut rim: Vec<RimCell> = Vec::new();
    for (index, &patch) in cells.iter().enumerate() {
        if patch == NO_PATCH {
            continue;
        }
        let column = index % width;
        let behind_sides = [
            (column > 0).then(|| cells[index - 1]),
            (column + 1 < width).then(|| cells[index + 1]),
            index.checked_sub(width).map(|above| cells[above]),
            cells.get(index + width).copied(),
        ];
        let others = behind_sides.iter().filter(|side| **side != Some(patch));
        let at_patches = others
            .clone()
            .filter(|side| !matches!(side, None | Some(NO_PATCH)));
        let (sides, at_patches) = (others.count() as u64, at_patches.count() as u64);
        let measured = &mut patches[patch as usize];
        measured.cells += 1;
        measured.sides += sides;
        measured.sides_at_other_patches += at_patches;
        // the closest cells of two patches lie at their rims
        if sides > 0 {
            rim.push(RimCell {
                column: column as u32,
                row: (index / width) as u32,
                patch,
            });
        }
    }
    let value_of = |cell: &RimCell| labels.values[cell.patch as usize];
    rim.sort_unstable_by(|a, b| value_of(a).total_cmp(&value_of(b)));
    let mut squared_distances = vec![u64::MAX; patches.len()];
    for of_class in rim.chunk_by_mut(|a, b| value_of(a) == value_of(b)) {
        let tree = RimTree::new(of_class);
        for cell in tree.cells {
            tree.find_nearer(0, cell, &mut squared_distances[cell.patch as usize]);
        }
    }
    for (patch, squared) in patches.iter_mut().zip(squared_distances) {
        patch.cells_to_nearest = (squared < u64::MAX).then(|| (squared as f64).sqrt());
    }
    patches
}

struct RimNode {
    cells: Range<usize>,
    columns: (u32, u32),
    rows: (u32, u32),
    // set when all cells are of one patch
    only_patch: Option<u32>,
    children: Option<[usize; 2]>,
}

impl RimNode {
    fn squared_distance(&self, cell: &RimCell) -> u64 {
        let outside = |place: u32, (low, high): (u32, u32)| {
            u64::from(low.saturating_sub(place) + place.saturating_sub(high))
        };
        outside(cell.column, self.columns).pow(2) + outside(cell.row, self.rows).pow(2)
    }
}

struct RimTree<'a> {
    cells: &'a [RimCell],
    nodes: Vec<RimNode>,
}

impl RimTree<'_> {
    fn new(cells: &mut [RimCell]) -> RimTree<'_> {
        let mut nodes = Vec::new();
        add_node(cells, 0, &mut nodes);
        RimTree { cells, nodes }
    }

    fn find_nearer(&self, node: usize, cell: &RimCell, nearest_squared: &mut u64) {
        let node = &self.nodes[node];
        if node.only_patch == Some(cell.patch) || node.squared_distance(cell) >= *nearest_squared {
            return;
        }
        if let Some(mut children) = node.children {
            children.sort_by_key(|child| self.nodes[*child].squared_distance(cell));
            for child in children {
                self.find_nearer(child, cell, nearest_squared);
            }
            return;
        }
        for other in &self.cells[node.cells.clone()] {
            if other.patch != cell.patch {
                let columns = u64::from(other.column.abs_diff(cell.column));
                let rows = u64::from(other.row.abs_diff(cell.row));
                *nearest_squared = (*nearest_squared).min(columns * columns + rows * rows);
            }
        }
    }
}

fn add_node(cells: &mut [RimCell], first: usize, nodes: &mut Vec<RimNode>) -> usize {
    const MOST_CELLS_OF_A_LEAF: usize = 8;
    let ends = |place: fn(&RimCell) -> u32| {
        let places = cells.iter().map(place);
        places.fold((u32::MAX, 0), |(low, high), place| {
            (low.min(place), high.max(place))
        })
    };
    let (columns, rows) = (ends(|cell| cell.column), ends(|cell| cell.row));
    let patch = cells[0].patch;
    let is_one_patch = cells.iter().all(|cell| cell.patch == patch);
    let node = nodes.len();
    nodes.push(RimNode {
        cells: first..first + cells.len(),
        columns,
        rows,
        only_patch: is_one_patch.then_some(patch),
        children: None,
    });
    if cells.len() > MOST_CELLS_OF_A_LEAF {
        let is_wide = columns.1 - columns.0 >= rows.1 - rows.0;
        let middle = cells.len() / 2;
        cells.select_nth_unstable_by_key(middle, |cell| match is_wide {
            true => cell.column,
            false => cell.row,
        });
        let (lower, upper) = cells.split_at_mut(middle);
        let lower = add_node(lower, first, nodes);
        let upper = add_node(upper, first + middle, nodes);
        nodes[node].children = Some([lower, upper]);
    }
    node
}

#[derive(Debug, Clone, Copy, PartialEq)]
pub struct PatchStatistics {
    pub patches: u64,
    pub cells: u64,
    pub largest_cells: u64,
    pub mean_cells: f64,
    pub standard_deviation_cells: f64,
    pub mean_shape_index: f64,
    pub mean_shape_index_by_area: f64,
    // a side between two of the patches counts at both
    pub sides_at_other_patches: u64,
    // of the patches that have another one of their value
    pub mean_cells_to_nearest: Option<f64>,
}

impl PatchStatistics {
    pub fn of<'a>(patches: impl Iterator<Item = &'a Patch> + Clone) -> Option<PatchStatistics> {
        let count = patches.clone().count() as f64;
        let largest_cells = patches.clone().map(|patch| patch.cells).max()?;
        let cells: u64 = patches.clone().map(|patch| patch.cells).sum();
        let sum_of = |value: &dyn Fn(&Patch) -> f64| patches.clone().map(value).sum::<f64>();
        let mean_cells = cells as f64 / count;
        let squares = sum_of(&|patch| (patch.cells as f64 - mean_cells).powi(2));
        let distances = patches.clone().filter_map(|patch| patch.cells_to_nearest);
        let with_neighbour = distances.clone().count();
        Some(PatchStatistics {
            patches: count as u64,
            cells,
            largest_cells,
            mean_cells,
            standard_deviation_cells: (squares / count).sqrt(),
            mean_shape_index: sum_of(&|patch| patch.shape_index()) / count,
            mean_shape_index_by_area: sum_of(&|patch| patch.shape_index() * patch.cells as f64)
                / cells as f64,
            sides_at_other_patches: patches.map(|patch| patch.sides_at_other_patches).sum(),
            mean_cells_to_nearest: (with_neighbour > 0)
                .then(|| distances.sum::<f64>() / with_neighbour as f64),
        })
    }
}

#[derive(Debug, Clone, Copy, PartialEq)]
pub struct ClassDiversity {
    pub classes: usize,
    // with natural logarithms
    pub shannon: f64,
    // the chance that two random cells have different classes
    pub simpson: f64,
    // 0 for one class
    pub pielou_evenness: f64,
}

impl ClassDiversity {
    pub fn of(cells_of_classes: impl Iterator<Item = u64> + Clone) -> ClassDiversity {
        let counts = cells_of_classes.filter(|cells| *cells > 0);
        let cells: u64 = counts.clone().sum();
        let shares = counts.map(|of_class| of_class as f64 / cells as f64);
        let classes = shares.clone().count();
        // the logarithm of 1 times -1 is -0
        let shannon = shares.clone().map(|share| share * share.recip().ln()).sum();
        ClassDiversity {
            classes,
            shannon,
            simpson: 1.0 - shares.map(|share| share * share).sum::<f64>(),
            pielou_evenness: match classes {
                0 | 1 => 0.0,
                _ => shannon / (classes as f64).ln(),
            },
        }
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    const NODATA: f64 = 0.0;

    fn drawn(rows: &[&str]) -> Raster {
        let cells = rows.iter().flat_map(|row| row.bytes());
        let cells = cells.map(|cell| match cell {
            b'.' => NODATA,
            class => f64::from(class - b'0'),
        });
        Raster::from_vec(rows[0].len(), rows.len(), cells.collect(), 10.0, NODATA).unwrap()
    }

    fn measured(raster: &Raster, connectedness: Connectedness) -> Vec<Patch> {
        measure_patches(&label_patches(raster, connectedness), raster.width())
    }

    #[test]
    fn patches_are_numbered_by_their_first_cell() {
        // the arms of the 1 meet in the last row
        let raster = drawn(&["12121", "12.21", "11111"]);
        let labels = label_patches(&raster, Connectedness::Four);
        assert_eq!(labels.values, [1.0, 2.0, 1.0, 2.0]);
        #[rustfmt::skip]
        assert_eq!(labels.patches, [
            0, 1, 2, 3, 0,
            0, 1, NO_PATCH, 3, 0,
            0, 0, 0, 0, 0,
        ]);
    }

    #[test]
    fn cells_that_touch_at_a_corner_are_one_patch_only_with_eight_neighbours() {
        for rows in [["122", "212", "221"], ["221", "212", "122"]] {
            let raster = drawn(&rows);
            let count = |connectedness| label_patches(&raster, connectedness).values.len();
            assert_eq!(count(Connectedness::Four), 5);
            assert_eq!(count(Connectedness::Eight), 2);
        }
    }

    #[test]
    fn the_ends_of_a_row_are_not_neighbours() {
        let raster = drawn(&["3333", "1221", "3333"]);
        for connectedness in [Connectedness::Four, Connectedness::Eight] {
            let labels = label_patches(&raster, connectedness);
            assert_eq!(labels.values, [3.0, 1.0, 2.0, 1.0, 3.0]);
        }
    }

    #[test]
    fn a_ring_has_the_sides_of_its_hole_and_no_edge_at_the_border_or_at_nodata() {
        let raster = drawn(&["1111", "1211", "11.1"]);
        let patches = measured(&raster, Connectedness::Four);
        let [ring, hole] = patches[..] else {
            panic!("{patches:?}");
        };
        // 14 around the whole, 4 at the 2 and 3 at the nodata cell, whose open side is not the ring's
        assert_eq!((ring.cells, ring.sides), (10, 14 - 1 + 4 + 3));
        assert_eq!(ring.sides_at_other_patches, 4);
        assert_eq!((hole.sides, hole.sides_at_other_patches), (4, 4));
        assert_eq!(hole.shape_index(), 1.0);
        assert_eq!(ring.shape_index(), 20.0 / (4.0 * 10f64.sqrt()));
    }

    #[test]
    fn the_distance_is_that_of_the_closest_cells_of_another_patch_of_the_class() {
        let raster = drawn(&["1112222", "2222221", "3222222", "2221122"]);
        let distances: Vec<_> = measured(&raster, Connectedness::Four)
            .iter()
            .map(|patch| (patch.value, patch.cells_to_nearest))
            .collect();
        assert_eq!(
            distances,
            [
                (1.0, Some(10f64.sqrt())),
                (2.0, None),
                (1.0, Some(8f64.sqrt())),
                (3.0, None),
                (1.0, Some(8f64.sqrt())),
            ]
        );
    }

    fn distances_by_every_pair(labels: &PatchLabels, width: usize) -> Vec<Option<f64>> {
        let cells = labels.patches.iter().enumerate();
        let cells = cells.filter(|(_, patch)| **patch != NO_PATCH);
        let mut squared = vec![usize::MAX; labels.values.len()];
        for (cell, &patch) in cells.clone() {
            for (other, &of_other) in cells.clone() {
                let [value, other_value] = [patch, of_other].map(|it| labels.values[it as usize]);
                if of_other != patch && other_value == value {
                    let columns = (cell % width).abs_diff(other % width);
                    let rows = (cell / width).abs_diff(other / width);
                    let nearest = &mut squared[patch as usize];
                    *nearest = (*nearest).min(columns * columns + rows * rows);
                }
            }
        }
        let distance = |squared: usize| (squared < usize::MAX).then(|| (squared as f64).sqrt());
        squared.into_iter().map(distance).collect()
    }

    #[test]
    fn distances_are_those_of_every_pair_of_cells() {
        for (width, height, block) in [(37, 29, 1), (50, 31, 5), (48, 48, 9)] {
            let cells = (0..width * height).map(|index| {
                let (column, row) = (index % width / block, index / width / block);
                let spread = (column * 7919 + row * 104729 + column * row * 31) % 1009;
                (spread % 5) as f64
            });
            let raster = Raster::from_vec(width, height, cells.collect(), 1.0, NODATA).unwrap();
            for connectedness in [Connectedness::Four, Connectedness::Eight] {
                let labels = label_patches(&raster, connectedness);
                let patches = measure_patches(&labels, width);
                assert!(patches.len() > 9, "{} patches", patches.len());
                let distances: Vec<_> = patches.iter().map(|it| it.cells_to_nearest).collect();
                assert_eq!(distances, distances_by_every_pair(&labels, width));
            }
        }
    }

    #[test]
    fn statistics_of_a_class_are_those_worked_out_by_hand() {
        // squares of 4 and 1 cells and a bar of 1 by 4 of class 1
        let raster = drawn(&["1122222", "1122122", "2222222", "1111222"]);
        let patches = measured(&raster, Connectedness::Four);
        let of_class = patches.iter().filter(|patch| patch.value == 1.0);
        let statistics = PatchStatistics::of(of_class).unwrap();
        assert_eq!(statistics.patches, 3);
        assert_eq!((statistics.cells, statistics.largest_cells), (9, 4));
        assert_eq!(statistics.mean_cells, 3.0);
        assert!((statistics.standard_deviation_cells - 2f64.sqrt()).abs() < 1e-12);
        assert!((statistics.mean_shape_index - 3.25 / 3.0).abs() < 1e-12);
        assert!((statistics.mean_shape_index_by_area - (4.0 + 1.0 + 5.0) / 9.0).abs() < 1e-12);
        assert_eq!(statistics.sides_at_other_patches, 4 + 4 + 5);
        let mean = (2.0 + 5f64.sqrt() + 2.0) / 3.0;
        assert!((statistics.mean_cells_to_nearest.unwrap() - mean).abs() < 1e-12);
        assert_eq!(PatchStatistics::of([].iter()), None);
    }

    #[test]
    fn diversity_is_that_of_the_shares_of_the_classes() {
        let half_and_quarters = ClassDiversity::of([4, 0, 2, 2].into_iter());
        assert_eq!(half_and_quarters.classes, 3);
        assert!((half_and_quarters.shannon - 1.5 * 2f64.ln()).abs() < 1e-12);
        assert!((half_and_quarters.simpson - 0.625).abs() < 1e-12);
        let evenness = 1.5 * 2f64.ln() / 3f64.ln();
        assert!((half_and_quarters.pielou_evenness - evenness).abs() < 1e-12);
        let one_class = ClassDiversity::of([7].into_iter());
        assert_eq!((one_class.shannon, one_class.simpson), (0.0, 0.0));
        assert!(one_class.shannon.is_sign_positive());
        assert_eq!(one_class.pielou_evenness, 0.0);
    }
}
