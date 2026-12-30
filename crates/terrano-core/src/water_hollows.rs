use std::cmp::Ordering;
use std::collections::BinaryHeap;

use crate::drainage::{is_outlet, neighbours};
use crate::{GridCell, Raster};

#[derive(Debug, Clone, PartialEq)]
pub struct WaterHollow {
    pub water_level: f64,
    // the dry cell its water leaves over
    pub spill: GridCell,
    // the spill cell is on the raster's edge or beside nodata
    pub spills_at_edge: bool,
    pub area: f64,
    pub volume: f64,
    pub greatest_depth: f64,
}

#[derive(Debug, Clone)]
pub struct WaterHollows {
    // the largest volume first
    pub hollows: Vec<WaterHollow>,
    // 1 in the cells of the first hollow, NaN in dry cells
    pub numbers: Raster,
}

#[derive(PartialEq)]
struct DryCell {
    ground: f64,
    index: usize,
}

impl Eq for DryCell {}

impl PartialOrd for DryCell {
    fn partial_cmp(&self, other: &Self) -> Option<Ordering> {
        Some(self.cmp(other))
    }
}

impl Ord for DryCell {
    fn cmp(&self, other: &Self) -> Ordering {
        // BinaryHeap pops its greatest item first
        other
            .ground
            .total_cmp(&self.ground)
            .then(other.index.cmp(&self.index))
    }
}

pub fn water_hollows(dem: &Raster, smallest_volume: f64) -> WaterHollows {
    // barnes, lehman and mulla 2014, priority-flood with a plain queue for the cells of a depression
    let ground = dem.data();
    let cell_area = dem.cell_size.powi(2);
    let mut reached: Vec<bool> = ground.iter().map(|&height| dem.is_nodata(height)).collect();
    let mut lowest_dry = BinaryHeap::new();
    for index in 0..ground.len() {
        if !reached[index] && is_outlet(dem, index) {
            reached[index] = true;
            lowest_dry.push(DryCell {
                ground: ground[index],
                index,
            });
        }
    }

    let mut found: Vec<(WaterHollow, Vec<usize>)> = Vec::new();
    while let Some(DryCell {
        ground: water_level,
        index: spill,
    }) = lowest_dry.pop()
    {
        for (beside, _) in neighbours(dem, spill) {
            if reached[beside] {
                continue;
            }
            reached[beside] = true;
            if ground[beside] >= water_level {
                lowest_dry.push(DryCell {
                    ground: ground[beside],
                    index: beside,
                });
                continue;
            }
            let mut cells = vec![beside];
            let mut next = 0;
            while next < cells.len() {
                for (other, _) in neighbours(dem, cells[next]) {
                    if reached[other] {
                        continue;
                    }
                    reached[other] = true;
                    if ground[other] < water_level {
                        cells.push(other);
                    } else {
                        lowest_dry.push(DryCell {
                            ground: ground[other],
                            index: other,
                        });
                    }
                }
                next += 1;
            }
            let depths = cells.iter().map(|&cell| water_level - ground[cell]);
            let volume = depths.clone().sum::<f64>() * cell_area;
            if volume >= smallest_volume {
                let hollow = WaterHollow {
                    water_level,
                    spill: GridCell {
                        row: spill / dem.width(),
                        column: spill % dem.width(),
                    },
                    spills_at_edge: is_outlet(dem, spill),
                    area: cells.len() as f64 * cell_area,
                    volume,
                    greatest_depth: depths.fold(0.0, f64::max),
                };
                found.push((hollow, cells));
            }
        }
    }

    found.sort_by(|(a, _), (b, _)| b.volume.total_cmp(&a.volume));
    let mut numbers = Raster::new(dem.width(), dem.height(), dem.cell_size, f64::NAN);
    let mut hollows = Vec::with_capacity(found.len());
    for (hollow, cells) in found {
        hollows.push(hollow);
        for cell in cells {
            numbers.data_mut()[cell] = hollows.len() as f64;
        }
    }
    WaterHollows { hollows, numbers }
}

#[derive(Debug, Clone, PartialEq)]
pub struct HeightGap {
    pub area: f64,
    // the lowest of the cells around it, where water leaves into it first
    pub lowest_beside: GridCell,
    // of the hollow it is in once it is ground as high as lowest_beside, 0 where there is none
    pub volume_when_closed: f64,
}

pub fn height_gaps(dem: &Raster, smallest_volume: f64) -> Vec<HeightGap> {
    let (width, height) = (dem.width(), dem.height());
    let heights = dem.data();
    let mut reached: Vec<bool> = heights
        .iter()
        .map(|&height| !dem.is_nodata(height))
        .collect();
    let mut closed = dem.clone();
    // the first cell of each gap beside its other numbers
    let mut found: Vec<(usize, HeightGap)> = Vec::new();
    for first in 0..heights.len() {
        if reached[first] {
            continue;
        }
        reached[first] = true;
        let mut cells = vec![first];
        let mut touches_edge = false;
        let mut lowest_beside: Option<usize> = None;
        let mut next = 0;
        while next < cells.len() {
            let (row, column) = (cells[next] / width, cells[next] % width);
            touches_edge |= row == 0 || column == 0 || row + 1 == height || column + 1 == width;
            for (other, _) in neighbours(dem, cells[next]) {
                if dem.is_nodata(heights[other]) {
                    if !reached[other] {
                        reached[other] = true;
                        cells.push(other);
                    }
                } else if lowest_beside.is_none_or(|lowest| heights[other] < heights[lowest]) {
                    lowest_beside = Some(other);
                }
            }
            next += 1;
        }
        let Some(lowest) = lowest_beside.filter(|_| !touches_edge) else {
            continue;
        };
        for &cell in &cells {
            closed.data_mut()[cell] = heights[lowest];
        }
        let gap = HeightGap {
            area: cells.len() as f64 * dem.cell_size.powi(2),
            lowest_beside: GridCell {
                row: lowest / width,
                column: lowest % width,
            },
            volume_when_closed: 0.0,
        };
        found.push((first, gap));
    }
    if found.is_empty() {
        return Vec::new();
    }
    let hollows = water_hollows(&closed, smallest_volume);
    for (cell, gap) in &mut found {
        let number = hollows.numbers.data()[*cell];
        if !number.is_nan() {
            gap.volume_when_closed = hollows.hollows[number as usize - 1].volume;
        }
    }
    let mut gaps: Vec<HeightGap> = found.into_iter().map(|(_, gap)| gap).collect();
    gaps.sort_by(|a, b| {
        (b.volume_when_closed.total_cmp(&a.volume_when_closed)).then(b.area.total_cmp(&a.area))
    });
    gaps
}

#[cfg(test)]
mod tests {
    use super::*;

    const CELL: f64 = 10.0;
    const GAP: f64 = -9999.0;

    fn dem(columns: usize, heights: Vec<f64>) -> Raster {
        Raster::from_vec(columns, heights.len() / columns, heights, CELL, GAP).unwrap()
    }

    fn cells_of(found: &WaterHollows, number: f64) -> Vec<usize> {
        let numbers = found.numbers.data().iter().enumerate();
        numbers
            .filter(|(_, value)| **value == number)
            .map(|(cell, _)| cell)
            .collect()
    }

    fn cell(row: usize, column: usize) -> GridCell {
        GridCell { row, column }
    }

    #[test]
    fn a_box_pit_is_full_to_the_notch_in_its_rim() {
        #[rustfmt::skip]
        let found = water_hollows(&dem(7, vec![
            9.0, 9.0, 9.0, 9.0, 9.0, 9.0, 9.0,
            9.0, 9.0, 9.0, 9.0, 9.0, 9.0, 9.0,
            9.0, 9.0, 5.0, 5.0, 4.0, 8.0, 7.0,
            9.0, 9.0, 5.0, 5.0, 5.0, 9.0, 9.0,
            9.0, 9.0, 9.0, 9.0, 9.0, 9.0, 9.0,
        ]), 0.0);
        let hollow = WaterHollow {
            water_level: 8.0,
            spill: cell(2, 5),
            spills_at_edge: false,
            area: 600.0,
            volume: (5.0 * 3.0 + 4.0) * 100.0,
            greatest_depth: 4.0,
        };
        assert_eq!(found.hollows, [hollow]);
        assert_eq!(cells_of(&found, 1.0), [16, 17, 18, 23, 24, 25]);
    }

    #[test]
    fn hollows_inside_a_hollow_are_one_with_the_level_of_the_outer_rim() {
        #[rustfmt::skip]
        let found = water_hollows(&dem(7, vec![
            9.0, 9.0, 9.0, 9.0, 9.0, 9.0, 9.0,
            9.0, 3.0, 5.0, 6.0, 5.0, 1.0, 9.0,
            9.0, 9.0, 9.0, 9.0, 9.0, 9.0, 9.0,
        ]), 0.0);
        let [hollow] = found.hollows.as_slice() else {
            panic!("{:?}", found.hollows);
        };
        assert_eq!((hollow.water_level, hollow.greatest_depth), (9.0, 8.0));
        assert_eq!(hollow.volume, (6.0 + 4.0 + 3.0 + 4.0 + 8.0) * 100.0);
    }

    #[test]
    fn the_largest_hollow_is_the_first_and_small_ones_are_left_out() {
        #[rustfmt::skip]
        let two_pits = dem(7, vec![
            9.0, 9.0, 9.0, 9.0, 9.0, 9.0, 9.0,
            9.0, 8.0, 9.0, 9.0, 9.0, 4.0, 9.0,
            9.0, 9.0, 9.0, 9.0, 9.0, 9.0, 9.0,
        ]);
        let volumes = |found: &WaterHollows| -> Vec<f64> {
            found.hollows.iter().map(|hollow| hollow.volume).collect()
        };
        let all = water_hollows(&two_pits, 50.0);
        assert_eq!(volumes(&all), [500.0, 100.0]);
        assert_eq!(
            (cells_of(&all, 1.0), cells_of(&all, 2.0)),
            (vec![12], vec![8])
        );
        let large = water_hollows(&two_pits, 200.0);
        assert_eq!(volumes(&large), [500.0]);
        assert!(large.numbers.data()[8].is_nan());
    }

    #[test]
    fn water_drains_at_the_edge_and_into_a_gap() {
        // the pit is open to the east at 6 m
        #[rustfmt::skip]
        let mut pit = dem(6, vec![
            9.0, 9.0, 9.0, 9.0, 9.0, 9.0,
            9.0, 9.0, 4.0, 5.0, 5.0, 6.0,
            9.0, 9.0, 9.0, 9.0, 9.0, 9.0,
        ]);
        let at_the_edge = water_hollows(&pit, 0.0);
        let [hollow] = at_the_edge.hollows.as_slice() else {
            panic!("{:?}", at_the_edge.hollows);
        };
        assert_eq!((hollow.water_level, hollow.volume), (6.0, 400.0));
        assert_eq!((hollow.spill, hollow.spills_at_edge), (cell(1, 5), true));

        pit.set(1, 4, GAP);
        let beside_a_gap = water_hollows(&pit, 0.0);
        let [hollow] = beside_a_gap.hollows.as_slice() else {
            panic!("{:?}", beside_a_gap.hollows);
        };
        assert_eq!((hollow.water_level, hollow.volume), (5.0, 100.0));
        assert_eq!((hollow.spill, hollow.spills_at_edge), (cell(1, 3), true));
        assert_eq!(cells_of(&beside_a_gap, 1.0), [8]);
    }

    #[test]
    fn water_leaves_over_a_corner_of_the_rim() {
        #[rustfmt::skip]
        let found = water_hollows(&dem(5, vec![
            9.0, 9.0, 9.0, 9.0, 9.0,
            9.0, 4.0, 9.0, 9.0, 9.0,
            9.0, 9.0, 6.0, 5.0, 3.0,
            9.0, 9.0, 9.0, 9.0, 9.0,
        ]), 0.0);
        let [hollow] = found.hollows.as_slice() else {
            panic!("{:?}", found.hollows);
        };
        assert_eq!((hollow.water_level, hollow.spill), (6.0, cell(2, 2)));
    }

    #[test]
    fn a_gap_in_the_floor_of_a_pit_has_the_water_of_the_pit_and_one_on_a_slope_has_none() {
        #[rustfmt::skip]
        let heights = vec![
            9.0, 9.0, 9.0, 9.0, 9.0, 9.0, 9.0, GAP,
            9.0, 4.0, 4.0, 4.0, 9.0, 8.0, 7.0, 6.0,
            9.0, 4.0, GAP, 4.0, 9.0, GAP, 6.5, 6.0,
            9.0, 4.0, 4.0, 3.0, 9.0, 8.0, 7.0, 6.0,
            9.0, 9.0, 9.0, 9.0, 9.0, 8.0, 7.0, 6.0,
        ];
        let dem = dem(8, heights);
        assert!(water_hollows(&dem, 200.0).hollows.is_empty());
        let in_pit = HeightGap {
            area: 100.0,
            lowest_beside: cell(3, 3),
            volume_when_closed: (7.0 * 5.0 + 2.0 * 6.0) * 100.0,
        };
        let on_slope = HeightGap {
            area: 100.0,
            lowest_beside: cell(2, 6),
            volume_when_closed: 0.0,
        };
        assert_eq!(height_gaps(&dem, 200.0), [in_pit, on_slope]);
    }

    #[test]
    fn gaps_have_the_volume_of_their_own_pit_and_the_largest_is_the_first() {
        // pits of 100, 1000 and 1800 cubic metres
        #[rustfmt::skip]
        let dem = dem(10, vec![
            9.0, 9.0, 9.0, 9.0, 9.0, 9.0, 9.0, 9.0, 9.0, 9.0,
            9.0, GAP, 8.5, 9.0, GAP, 4.0, 9.0, GAP, 0.0, 9.0,
            9.0, 9.0, 9.0, 9.0, 9.0, 9.0, 9.0, 9.0, 9.0, 9.0,
        ]);
        let gaps = height_gaps(&dem, 200.0);
        let volumes: Vec<f64> = gaps.iter().map(|gap| gap.volume_when_closed).collect();
        assert_eq!(volumes, [1800.0, 1000.0, 0.0]);
        assert_eq!(gaps[0].lowest_beside, cell(1, 8));
    }

    #[test]
    fn water_goes_around_a_corner_and_level_ground_is_dry() {
        #[rustfmt::skip]
        let corner = vec![
            9.0, 9.0, 9.0, 9.0, 9.0,
            9.0, 5.0, 9.0, 9.0, 9.0,
            9.0, 9.0, 5.0, 9.0, 9.0,
            9.0, 9.0, 9.0, 9.0, 9.0,
        ];
        let found = water_hollows(&dem(5, corner), 0.0);
        assert_eq!(found.hollows.len(), 1);
        assert_eq!(cells_of(&found, 1.0), [6, 12]);
        assert!(
            water_hollows(&dem(5, vec![9.0; 20]), 0.0)
                .hollows
                .is_empty()
        );
    }
}
