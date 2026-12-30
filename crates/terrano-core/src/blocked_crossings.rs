use std::cmp::Reverse;
use std::collections::{BinaryHeap, HashMap};
use std::ops::RangeInclusive;

use crate::Raster;
use crate::carve_lines::{GridPoint, cells_under_line};
use crate::drainage::neighbours;

#[derive(Debug, Clone, Copy)]
pub struct CrossingSearch {
    // along the stream and beside it, to each side of a crossing
    pub reach_cells: usize,
    pub least_height: f64,
}

#[derive(Debug, Clone, PartialEq)]
pub struct BlockedCrossing {
    // in the list of crossings
    pub crossing: usize,
    // of the lowest way across the road near the stream, over the ground before the road
    pub dam_height: f64,
}

#[derive(Clone, Copy)]
struct Rise {
    // places in the heights
    lowest: usize,
    crest: usize,
}

fn largest_rise(heights: &[f64]) -> Option<Rise> {
    let mut lowest = 0;
    let mut largest = None;
    let mut largest_height = 0.0;
    for (place, height) in heights.iter().enumerate() {
        if *height < heights[lowest] {
            lowest = place;
        }
        if height - heights[lowest] > largest_height {
            largest_height = height - heights[lowest];
            largest = Some(Rise {
                lowest,
                crest: place,
            });
        }
    }
    largest
}

#[derive(PartialEq)]
struct Reached {
    // the highest ground on the way
    height: f64,
    cell: usize,
}

impl Eq for Reached {}

impl Ord for Reached {
    fn cmp(&self, other: &Self) -> std::cmp::Ordering {
        self.height
            .total_cmp(&other.height)
            .then(self.cell.cmp(&other.cell))
    }
}

impl PartialOrd for Reached {
    fn partial_cmp(&self, other: &Self) -> Option<std::cmp::Ordering> {
        Some(self.cmp(other))
    }
}

struct Way {
    from: usize,
    to: usize,
    // the way leaves this cell by no more than the reach
    middle: usize,
    reach: usize,
}

impl Way {
    fn lowest_height(&self, dem: &Raster) -> Option<f64> {
        let side = 2 * self.reach + 1;
        let place_near = |cell: usize| {
            let row = (cell / dem.width() + self.reach).checked_sub(self.middle / dem.width())?;
            let column =
                (cell % dem.width() + self.reach).checked_sub(self.middle % dem.width())?;
            (row < side && column < side).then_some(row * side + column)
        };
        let mut seen = vec![false; side * side];
        seen[place_near(self.from)?] = true;
        let mut frontier = BinaryHeap::from([Reverse(Reached {
            height: dem.data()[self.from],
            cell: self.from,
        })]);
        while let Some(Reverse(Reached { height, cell })) = frontier.pop() {
            if cell == self.to {
                return Some(height);
            }
            for (other, _) in neighbours(dem, cell) {
                let ground = dem.data()[other];
                let Some(place) = place_near(other) else {
                    continue;
                };
                if !seen[place] && !dem.is_nodata(ground) {
                    seen[place] = true;
                    frontier.push(Reverse(Reached {
                        height: height.max(ground),
                        cell: other,
                    }));
                }
            }
        }
        None
    }
}

struct StreamProfile {
    // from the higher to the lower end
    cells: Vec<usize>,
    heights: Vec<f64>,
}

impl StreamProfile {
    fn new(dem: &Raster, stream: &[GridPoint]) -> StreamProfile {
        let mut cells = cells_under_line(dem, stream);
        let height = |cell: &usize| dem.data()[*cell];
        if cells.first().map(height) < cells.last().map(height) {
            cells.reverse();
        }
        let heights = cells.iter().map(height).collect();
        StreamProfile { cells, heights }
    }

    fn places_of(&self, dem: &Raster, crossings: &[GridPoint]) -> Vec<usize> {
        let place_of_cell: HashMap<usize, usize> = (self.cells.iter().copied()).zip(0..).collect();
        let nearest_place = |at: &GridPoint| {
            let cell = at.row as usize * dem.width() + at.column as usize;
            if let Some(place) = place_of_cell.get(&cell) {
                return *place;
            }
            let cells_away = |place: &usize| {
                let cell = self.cells[*place];
                let (row, column) = (cell / dem.width(), cell % dem.width());
                (row as f64 + 0.5 - at.row).hypot(column as f64 + 0.5 - at.column)
            };
            (0..self.cells.len())
                .min_by(|a, b| cells_away(a).total_cmp(&cells_away(b)))
                .expect("a stream with crossings has cells")
        };
        crossings.iter().map(nearest_place).collect()
    }

    fn rises(&self, window: RangeInclusive<usize>, least_height: f64) -> Vec<Rise> {
        let mut rises = Vec::new();
        let mut lowest = *window.start();
        let mut crest = None;
        for place in window {
            let height = self.heights[place];
            match crest {
                None if height < self.heights[lowest] => lowest = place,
                None if height - self.heights[lowest] >= least_height => crest = Some(place),
                None => {}
                Some(top) if height > self.heights[top] => crest = Some(place),
                // the ground between two rises falls by the least height or more
                Some(top) if self.heights[top] - height >= least_height => {
                    rises.push(Rise { lowest, crest: top });
                    lowest = place;
                    crest = None;
                }
                Some(_) => {}
            }
        }
        rises.extend(crest.map(|crest| Rise { lowest, crest }));
        rises
    }

    fn top_around(&self, crest: usize, least_height: f64) -> RangeInclusive<usize> {
        let is_below = |place: &usize| self.heights[crest] - self.heights[*place] >= least_height;
        let first = (0..crest).rev().find(is_below).map_or(0, |below| below + 1);
        let below = (crest..self.cells.len()).find(is_below);
        first..=below.unwrap_or(self.cells.len()) - 1
    }

    fn crossing_at(&self, crest: usize, places: &[usize], least_height: f64) -> usize {
        let top = self.top_around(crest, least_height);
        let cells_from_top = |place: usize| {
            (top.start().saturating_sub(place)).max(place.saturating_sub(*top.end()))
        };
        (0..places.len())
            .min_by(|&a, &b| {
                let (a, b) = (places[a], places[b]);
                (cells_from_top(a).cmp(&cells_from_top(b)))
                    .then(self.heights[b].total_cmp(&self.heights[a]))
            })
            .expect("a crest is searched around a crossing")
    }

    fn dams_near(&self, place: usize, places: &[usize], search: CrossingSearch) -> Vec<Dam> {
        let first = place.saturating_sub(search.reach_cells);
        let last = (place + search.reach_cells).min(self.cells.len() - 1);
        let rises: Vec<(usize, Rise)> = self
            .rises(first..=last, search.least_height)
            .into_iter()
            .map(|rise| {
                let crossing = self.crossing_at(rise.crest, places, search.least_height);
                (crossing, rise)
            })
            .collect();
        let of_one_crossing: Vec<&[(usize, Rise)]> = rises.chunk_by(|a, b| a.0 == b.0).collect();
        let mut dams = Vec::new();
        for (index, rises) in of_one_crossing.iter().enumerate() {
            let (crossing, Rise { lowest: from, .. }) = rises[0];
            let (_, Rise { crest: to, .. }) = rises[rises.len() - 1];
            let rise = largest_rise(&self.heights[from..=to]).expect("it has a rise");
            let (lowest, crest) = (from + rise.lowest, from + rise.crest);
            let next = of_one_crossing.get(index + 1);
            let end = next.map_or(last, |rises| rises[0].1.lowest);
            let after = (crest..=end).min_by(|&a, &b| self.heights[a].total_cmp(&self.heights[b]));
            dams.push(Dam {
                crossing,
                lowest,
                crest,
                after: after.expect("the crest is one of them"),
                searched_from: place,
            });
        }
        dams
    }
}

struct Dam {
    crossing: usize,
    // places in the cells of the stream
    lowest: usize,
    crest: usize,
    after: usize,
    searched_from: usize,
}

pub fn blocked_crossings(
    dem: &Raster,
    stream: &[GridPoint],
    crossings: &[GridPoint],
    search: CrossingSearch,
) -> Vec<BlockedCrossing> {
    let stream = StreamProfile::new(dem, stream);
    if stream.cells.is_empty() {
        return Vec::new();
    }
    let places = stream.places_of(dem, crossings);
    let rise_of = |dam: &Dam| stream.heights[dam.crest] - stream.heights[dam.lowest];
    let mut highest: Vec<Option<Dam>> = crossings.iter().map(|_| None).collect();
    for (crossing, &place) in places.iter().enumerate() {
        for dam in stream.dams_near(place, &places, search) {
            let is_its_own = dam.crossing == crossing;
            // railways at the far side of a wide embankment have no lower ground in their window, and the road there has
            let is_on_the_same_top = stream
                .top_around(dam.crest, search.least_height)
                .contains(&place);
            if !is_its_own && !is_on_the_same_top {
                continue;
            }
            let known = &mut highest[dam.crossing];
            let is_higher = known.as_ref().is_none_or(|known| {
                rise_of(&dam) > rise_of(known) || is_its_own && rise_of(&dam) == rise_of(known)
            });
            if is_higher {
                *known = Some(dam);
            }
        }
    }
    let mut blocked = Vec::new();
    for dam in highest.into_iter().flatten() {
        let way = Way {
            from: stream.cells[dam.lowest],
            to: stream.cells[dam.after],
            middle: stream.cells[dam.searched_from],
            reach: search.reach_cells,
        };
        let height = way.lowest_height(dem).unwrap_or(stream.heights[dam.crest]);
        let dam_height = height - stream.heights[dam.lowest];
        if dam_height >= search.least_height {
            blocked.push(BlockedCrossing {
                crossing: dam.crossing,
                dam_height,
            });
        }
    }
    blocked
}

#[cfg(test)]
mod tests {
    use super::*;

    // a valley between sides of 50 m, its floor is the middle row of five
    fn valley(floor: &[f64]) -> Raster {
        let sides = vec![50.0; 2 * floor.len()];
        let heights = [&sides, floor, &sides].concat();
        Raster::from_vec(floor.len(), 5, heights, 1.0, f64::NAN).unwrap()
    }

    fn found(dem: &Raster, crossing_columns: &[f64]) -> Vec<BlockedCrossing> {
        let at = |column: f64| GridPoint { column, row: 2.5 };
        let stream = [at(dem.width() as f64 - 0.5), at(0.5)];
        let crossings: Vec<GridPoint> = crossing_columns.iter().map(|&column| at(column)).collect();
        let search = CrossingSearch {
            reach_cells: 3,
            least_height: 0.5,
        };
        blocked_crossings(dem, &stream, &crossings, search)
    }

    #[test]
    fn a_dam_has_its_height_over_the_ground_before_it() {
        let dem = valley(&[20.0, 10.0, 9.0, 14.0, 8.0, 7.0, 6.0, 5.0, 4.0]);
        let blocked = found(&dem, &[3.4, 7.5]);
        assert_eq!(blocked.len(), 1);
        assert_eq!(blocked[0].crossing, 0);
        assert!((blocked[0].dam_height - 5.0).abs() < 1e-9);
    }

    #[test]
    fn two_lanes_on_one_dam_are_one_crossing() {
        let dem = valley(&[20.0, 10.0, 9.0, 14.0, 13.0, 7.0, 6.0, 5.0, 4.0]);
        assert_eq!(found(&dem, &[3.4, 4.6]).len(), 1);
    }

    #[test]
    fn a_lower_way_beside_the_line_counts_and_one_out_of_reach_does_not() {
        let floor = [20.0, 10.0, 9.0, 14.0, 8.0, 7.0, 6.0, 5.0, 4.0];
        let with_way = |heights: [f64; 3]| {
            let mut dem = valley(&floor);
            for (column, height) in (2..5).zip(heights) {
                dem.set(1, column, height);
            }
            found(&dem, &[3.4])
        };
        assert!((with_way([50.0, 11.0, 50.0])[0].dam_height - 2.0).abs() < 1e-9);
        assert!(with_way([8.9, 8.7, 8.5]).is_empty());

        // the same opening four rows from the stream
        let row = |heights: &[f64]| heights.to_vec();
        let road = [30.0, 10.0, 9.5, 14.0, 9.0, 9.0, 9.0, 9.0, 9.0];
        let mut open = road;
        open[3] = 9.2;
        let mut heights = row(&open);
        for _ in 0..3 {
            heights.extend(road);
        }
        heights.extend(floor);
        heights.extend([50.0; 9]);
        let dem = Raster::from_vec(9, 6, heights, 1.0, f64::NAN).unwrap();
        let at = |column: f64| GridPoint { column, row: 4.5 };
        let search = CrossingSearch {
            reach_cells: 3,
            least_height: 0.5,
        };
        let blocked = blocked_crossings(&dem, &[at(0.5), at(8.5)], &[at(3.5)], search);
        assert!((blocked[0].dam_height - 5.0).abs() < 1e-9);
    }

    // a stream that falls 0.1 m a cell from 20 m, with embankments at some places
    fn falling_stream(embankments: &[(std::ops::Range<usize>, f64)]) -> Raster {
        let mut floor: Vec<f64> = (0..60).map(|column| 20.0 - 0.1 * column as f64).collect();
        for (places, height) in embankments {
            floor[places.clone()].fill(*height);
        }
        valley(&floor)
    }

    fn dams(dem: &Raster, crossing_columns: &[f64], reach_cells: usize) -> Vec<(usize, f64)> {
        let at = |column: f64| GridPoint { column, row: 2.5 };
        let crossings: Vec<GridPoint> = crossing_columns.iter().map(|&column| at(column)).collect();
        let search = CrossingSearch {
            reach_cells,
            least_height: 0.5,
        };
        let mut found: Vec<(usize, f64)> =
            blocked_crossings(dem, &[at(0.5), at(59.5)], &crossings, search)
                .into_iter()
                .map(|blocked| (blocked.crossing, blocked.dam_height))
                .collect();
        found.sort_by_key(|(crossing, _)| *crossing);
        found
    }

    fn assert_dams(found: &[(usize, f64)], expected: &[(usize, f64)]) {
        let is_near = |((a, height), (b, expected)): (&(usize, f64), &(usize, f64))| {
            a == b && (height - expected).abs() < 1e-9
        };
        let is_equal = found.len() == expected.len() && found.iter().zip(expected).all(is_near);
        assert!(is_equal, "{found:?} {expected:?}");
    }

    #[test]
    fn roads_close_together_each_have_their_own_dam() {
        // the ground before them is at 19.2, 18.5 and 17.8
        let dem = falling_stream(&[(9..12, 21.1), (16..19, 23.5), (23..26, 20.0)]);
        for reach_cells in [3, 5, 7, 22] {
            let found = dams(&dem, &[10.5, 17.5, 24.5], reach_cells);
            assert_dams(&found, &[(0, 1.9), (1, 5.0), (2, 2.2)]);
            let found = dams(&dem, &[24.5, 10.5, 17.5], reach_cells);
            assert_dams(&found, &[(0, 2.2), (1, 1.9), (2, 5.0)]);
        }
    }

    #[test]
    fn a_road_without_a_dam_does_not_get_that_of_its_neighbour() {
        let dem = falling_stream(&[(20..25, 23.1)]);
        assert_dams(&dams(&dem, &[14.5, 22.5, 28.5], 9), &[(1, 5.0)]);
    }

    #[test]
    fn a_road_and_a_railway_on_one_embankment_are_one_dam_at_the_higher_one() {
        // the road is at 22 and the railway beside it at 23, the ground before both at 18.1
        let dem = falling_stream(&[(20..25, 22.0), (25..30, 23.0)]);
        assert_dams(&dams(&dem, &[22.5, 27.5], 10), &[(1, 4.9)]);
        let dem = falling_stream(&[(20..25, 23.0), (25..30, 22.0)]);
        assert_dams(&dams(&dem, &[22.5, 27.5], 10), &[(0, 4.9)]);
    }

    #[test]
    fn two_crests_are_two_dams_when_the_ground_between_them_falls_enough() {
        let with_ground_between =
            |height| falling_stream(&[(20..23, 22.0), (23..26, height), (26..29, 22.0)]);
        let one = dams(&with_ground_between(21.6), &[21.5, 27.5], 10);
        assert_dams(&one, &[(0, 3.9)]);
        let two = dams(&with_ground_between(21.4), &[21.5, 27.5], 10);
        assert_dams(&two, &[(0, 3.9), (1, 0.6)]);
    }

    #[test]
    fn a_hollow_out_of_reach_before_the_road_does_not_count() {
        let mut dem = falling_stream(&[(20..23, 23.0)]);
        dem.set(2, 16, 10.0);
        assert_dams(&dams(&dem, &[21.5], 3), &[(0, 4.9)]);
        assert_dams(&dams(&dem, &[21.5], 7), &[(0, 13.0)]);

        // a road without a dam reaches the hollow and the embankment of the other road
        let mut dem = falling_stream(&[(20..23, 23.0)]);
        dem.set(2, 15, 10.0);
        assert_dams(&dams(&dem, &[16.5, 21.5], 5), &[(1, 4.9)]);
    }

    #[test]
    fn a_way_beside_the_road_ends_at_the_lowest_ground_behind_it() {
        // the ground of the stream rises again two cells behind the road
        let mut dem = falling_stream(&[(20..24, 23.0), (25..26, 22.5)]);
        assert_dams(&dams(&dem, &[20.5], 5), &[(0, 4.9)]);
        for column in 20..24 {
            dem.set(1, column, f64::NAN);
        }
        assert_dams(&dams(&dem, &[20.5], 5), &[(0, 4.9)]);
        for column in 20..24 {
            dem.set(1, column, 20.0);
        }
        assert_dams(&dams(&dem, &[20.5], 5), &[(0, 1.9)]);
    }

    #[test]
    fn a_track_at_the_foot_of_a_wide_embankment_keeps_its_own_dam() {
        // the ground before the track is at 19.2 and before the motorway at 18.8
        let dem = falling_stream(&[(9..11, 21.2), (13..40, 24.8)]);
        for crossings in [[10.5, 26.5], [26.5, 10.5]] {
            let track = usize::from(crossings[0] > crossings[1]);
            let mut expected = [(track, 2.0), (1 - track, 6.0)];
            expected.sort_by_key(|(crossing, _)| *crossing);
            assert_dams(&dams(&dem, &crossings, 16), &expected);
        }
        let dem = falling_stream(&[(13..40, 24.8)]);
        assert_dams(&dams(&dem, &[10.5, 26.5], 16), &[(1, 6.0)]);
    }

    #[test]
    fn a_higher_railway_at_the_far_side_of_the_embankment_has_the_whole_height() {
        // its window of 12 cells starts on the embankment
        let dem = falling_stream(&[(15..30, 22.0), (30..38, 22.3)]);
        assert_dams(&dams(&dem, &[20.5, 34.5], 12), &[(1, 3.7)]);
    }

    #[test]
    fn roads_far_apart_on_level_ground_are_searched_each_by_itself() {
        // a bank without a road is between them, out of reach of both
        let mut floor = vec![10.0; 60];
        floor[28..31].fill(13.0);
        floor[48..51].fill(12.0);
        assert_dams(&dams(&valley(&floor), &[9.5, 49.5], 6), &[(1, 2.0)]);
    }
}
