use crate::Raster;
use std::cmp::Ordering;
use std::collections::BinaryHeap;

pub(crate) fn neighbours(
    dem: &Raster,
    index: usize,
) -> impl Iterator<Item = (usize, f64)> + Clone + use<> {
    let (width, height) = (dem.width(), dem.height());
    let (row, column) = (index / width, index % width);
    let straight = dem.cell_size;
    let diagonal = dem.cell_size * std::f64::consts::SQRT_2;
    [
        (0, 1, straight),
        (1, 1, diagonal),
        (1, 0, straight),
        (1, -1, diagonal),
        (0, -1, straight),
        (-1, -1, diagonal),
        (-1, 0, straight),
        (-1, 1, diagonal),
    ]
    .into_iter()
    .filter_map(move |(rows, columns, distance)| {
        let row = row.checked_add_signed(rows).filter(|&row| row < height)?;
        let column = column
            .checked_add_signed(columns)
            .filter(|&column| column < width)?;
        Some((row * width + column, distance))
    })
}

pub(crate) fn is_outlet(dem: &Raster, index: usize) -> bool {
    let (row, column) = (index / dem.width(), index % dem.width());
    let on_edge = row == 0 || column == 0 || row + 1 == dem.height() || column + 1 == dem.width();
    on_edge || neighbours(dem, index).any(|(other, _)| dem.is_nodata(dem.data()[other]))
}

fn has_lower_neighbour(dem: &Raster, index: usize) -> bool {
    let elevation = dem.data()[index];
    neighbours(dem, index)
        .map(|(other, _)| dem.data()[other])
        .any(|other| !dem.is_nodata(other) && other < elevation)
}

struct Pit {
    elevation: f64,
    cells: Vec<usize>,
}

fn pits_from_lowest(dem: &Raster) -> Vec<Pit> {
    let elevations = dem.data();
    let drains = |index: usize| is_outlet(dem, index) || has_lower_neighbour(dem, index);
    let mut visited = vec![false; elevations.len()];
    let mut pits = Vec::new();
    for start in 0..elevations.len() {
        let elevation = elevations[start];
        if visited[start] || dem.is_nodata(elevation) || drains(start) {
            continue;
        }
        visited[start] = true;
        let mut cells = vec![start];
        let mut next = 0;
        while next < cells.len() {
            for (other, _) in neighbours(dem, cells[next]) {
                if !visited[other] && elevations[other] == elevation {
                    visited[other] = true;
                    cells.push(other);
                }
            }
            next += 1;
        }
        if !cells.iter().any(|&cell| drains(cell)) {
            pits.push(Pit { elevation, cells });
        }
    }
    pits.sort_by(|a, b| a.elevation.total_cmp(&b.elevation));
    pits
}

struct PathStep {
    cut_area: f64,
    length: f64,
    cell: usize,
    previous: usize,
}

impl Ord for PathStep {
    fn cmp(&self, other: &Self) -> Ordering {
        // BinaryHeap pops its greatest item first
        other
            .cut_area
            .total_cmp(&self.cut_area)
            .then(other.length.total_cmp(&self.length))
            .then(other.cell.cmp(&self.cell))
            .then(other.previous.cmp(&self.previous))
    }
}

impl PartialOrd for PathStep {
    fn partial_cmp(&self, other: &Self) -> Option<Ordering> {
        Some(self.cmp(other))
    }
}

impl PartialEq for PathStep {
    fn eq(&self, other: &Self) -> bool {
        self.cmp(other) == Ordering::Equal
    }
}

impl Eq for PathStep {}

const UNREACHED: usize = usize::MAX;

fn next_steps<'a>(
    step: &PathStep,
    level: f64,
    ground: &'a Raster,
    previous_cells: &'a [usize],
) -> impl Iterator<Item = PathStep> + 'a {
    let (cell, cut_area, length) = (step.cell, step.cut_area, step.length);
    neighbours(ground, cell)
        .filter(|&(other, _)| previous_cells[other] == UNREACHED)
        .map(move |(other, distance)| {
            let cut = (ground.data()[other] - level).max(0.0);
            PathStep {
                cut_area: cut_area + cut * distance,
                length: length + distance,
                cell: other,
                previous: cell,
            }
        })
}

pub fn breach_depressions(dem: &Raster) -> Raster {
    // lindsay and dhun 2015 least-cost breaching, from flats as well as single cells
    let mut ground = dem.clone();
    let mut previous_cells = vec![UNREACHED; dem.data().len()];
    let mut reached = Vec::new();
    let mut frontier = BinaryHeap::new();

    for pit in pits_from_lowest(dem) {
        let touches_an_earlier_cut = pit
            .cells
            .iter()
            .flat_map(|&cell| neighbours(dem, cell))
            .map(|(other, _)| (dem.data()[other], ground.data()[other]))
            .any(|(before, now)| now != before && now <= pit.elevation);
        if touches_an_earlier_cut {
            continue;
        }

        // single noise cells far under their surroundings otherwise get a cut to their full depth
        let level = pit
            .cells
            .iter()
            .flat_map(|&cell| neighbours(&ground, cell))
            .map(|(other, _)| ground.data()[other])
            .filter(|&elevation| elevation > pit.elevation)
            .fold(f64::INFINITY, f64::min);
        for &cell in &pit.cells {
            ground.data_mut()[cell] = level;
            previous_cells[cell] = cell;
        }
        for &cell in &pit.cells {
            let start = PathStep {
                cut_area: 0.0,
                length: 0.0,
                cell,
                previous: cell,
            };
            frontier.extend(next_steps(&start, level, &ground, &previous_cells));
        }

        let end = loop {
            let step = frontier
                .pop()
                .expect("a raster edge or nodata cell ends every search");
            if previous_cells[step.cell] != UNREACHED {
                continue;
            }
            previous_cells[step.cell] = step.previous;
            reached.push(step.cell);
            if ground.data()[step.cell] < level || is_outlet(&ground, step.cell) {
                break step.cell;
            }
            frontier.extend(next_steps(&step, level, &ground, &previous_cells));
        };

        let mut cell = end;
        loop {
            let elevation = &mut ground.data_mut()[cell];
            *elevation = elevation.min(level);
            let previous = previous_cells[cell];
            if previous == cell {
                break;
            }
            cell = previous;
        }

        frontier.clear();
        for cell in reached.drain(..).chain(pit.cells) {
            previous_cells[cell] = UNREACHED;
        }
    }
    ground
}

pub(crate) fn outflow_weights(
    dem: &Raster,
    index: usize,
) -> Option<impl Iterator<Item = (usize, f64)> + Clone> {
    // holmgren 1994 recommends 4 to 6
    const SLOPE_EXPONENT: i32 = 5;

    let elevations = dem.data();
    let lower = neighbours(dem, index).filter_map(move |(other, distance)| {
        let fall = elevations[index] - elevations[other];
        let is_lower = !dem.is_nodata(elevations[other]) && fall > 0.0;
        is_lower.then_some((other, fall, distance))
    });
    // f64 division rounds the subnormal falls fill_sinks leaves near 0.0 to a slope of 0
    let (_, steepest_fall, steepest_distance) = lower
        .clone()
        .reduce(|a, b| if b.1 * a.2 > a.1 * b.2 { b } else { a })?;
    Some(lower.map(move |(other, fall, distance)| {
        let slope_ratio = fall / steepest_fall * (steepest_distance / distance);
        (other, slope_ratio.powi(SLOPE_EXPONENT))
    }))
}

pub fn multiple_flow_accumulation(dem: &Raster) -> Raster {
    let elevations = dem.data();
    let mut from_highest: Vec<usize> = (0..elevations.len())
        .filter(|&index| !dem.is_nodata(elevations[index]))
        .collect();
    from_highest.sort_unstable_by(|&a, &b| elevations[b].total_cmp(&elevations[a]));

    let mut upstream_cells = Raster::new(dem.width(), dem.height(), dem.cell_size, dem.nodata);
    for &index in &from_highest {
        upstream_cells.data_mut()[index] = 0.0;
    }
    for index in from_highest {
        let Some(weights) = outflow_weights(dem, index) else {
            continue;
        };
        let total: f64 = weights.clone().map(|(_, weight)| weight).sum();
        let outflow = upstream_cells.data()[index] + 1.0;
        for (other, weight) in weights {
            upstream_cells.data_mut()[other] += outflow * weight / total;
        }
    }
    upstream_cells
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::{fill_sinks, flow_accumulation, flow_direction, stream_order, watershed};

    fn grid(width: usize, height: usize, elevation: impl Fn(usize, usize) -> f64) -> Raster {
        let data = (0..width * height)
            .map(|index| elevation(index / width, index % width))
            .collect();
        Raster::from_vec(width, height, data, 10.0, -9999.0).unwrap()
    }

    fn walled_valley() -> Raster {
        // a valley falling south along column 10, closed at row 10 by a wall whose crest falls to the east
        grid(21, 21, |row, column| {
            let valley = 100.0 - row as f64 + 2.0 * column.abs_diff(10) as f64;
            if row == 10 {
                valley.max(100.0 - 0.1 * column as f64)
            } else {
                valley
            }
        })
    }

    fn accumulation_at_the_terminal_cells(dem: &Raster, upstream_cells: &Raster) -> f64 {
        (0..dem.data().len())
            .filter(|&index| !dem.is_nodata(dem.data()[index]) && !has_lower_neighbour(dem, index))
            .map(|index| upstream_cells.data()[index] + 1.0)
            .sum()
    }

    #[test]
    fn a_breach_keeps_the_stream_in_the_valley_a_wall_closes() {
        let dem = walled_valley();
        let breached = breach_depressions(&dem);
        for row in 0..21 {
            for column in 0..21 {
                let (before, after) = (dem.get(row, column), breached.get(row, column));
                match (row, column) {
                    // the pit in row 9 at 91 raised to its lowest neighbour, row 8 at 92
                    (9, 10) | (10, 10) => assert_eq!(after, Some(92.0), "({row},{column})"),
                    _ => assert_eq!(after, before, "({row},{column})"),
                }
            }
        }
        let stream_column_at_the_wall = |conditioned: &Raster| {
            let directions = flow_direction(conditioned);
            let accumulation = flow_accumulation(&directions);
            let order = stream_order(&accumulation, &directions, 100.0);
            (0..21)
                .filter(|&column| order.get(10, column).unwrap() >= 1.0)
                .collect::<Vec<_>>()
        };
        assert_eq!(stream_column_at_the_wall(&fill_sinks(&breached)), vec![10]);
        assert_ne!(stream_column_at_the_wall(&fill_sinks(&dem)), vec![10]);
    }

    #[test]
    fn a_cut_through_a_pit_of_its_height_stays_open() {
        #[rustfmt::skip]
        let dem = Raster::from_vec(4, 5, vec![
            9.0, 6.0, 8.0, 7.0,
            6.0, 2.0, 1.0, 9.0,
            4.0, 5.0, 3.0, 6.0,
            9.0, 2.0, 3.0, 9.0,
            3.0, 8.0, 9.0, 9.0,
        ], 10.0, -9999.0).unwrap();
        // the pit at 1 is raised to 2, then cutting 3 and the corner at 3 costs 10 + 14.1, and the 4 in the west 28.3
        #[rustfmt::skip]
        let expected = [
            9.0, 6.0, 8.0, 7.0,
            6.0, 2.0, 2.0, 9.0,
            4.0, 5.0, 2.0, 6.0,
            9.0, 2.0, 3.0, 9.0,
            2.0, 8.0, 9.0, 9.0,
        ];
        assert_eq!(breach_depressions(&dem).data(), expected);
    }

    #[test]
    fn of_two_cuts_of_equal_ground_the_shorter_is_made() {
        #[rustfmt::skip]
        let dem = Raster::from_vec(3, 4, vec![
            9.0, 6.0, 9.0,
            9.0, 5.0, 9.0,
            9.0, 4.0, 9.0,
            9.0, 6.0, 9.0,
        ], 10.0, -9999.0).unwrap();
        #[rustfmt::skip]
        let expected = [
            9.0, 6.0, 9.0,
            9.0, 5.0, 9.0,
            9.0, 5.0, 9.0,
            9.0, 5.0, 9.0,
        ];
        assert_eq!(breach_depressions(&dem).data(), expected);
    }

    #[test]
    fn nothing_is_left_to_fill_after_a_breach_of_noise() {
        let noise = |row: usize, column: usize| {
            ((row * 7919 + column * 104_729 + row * column * 31) % 9973) as f64 / 1000.0
        };
        let in_whole_metres = |row, column| noise(row, column).round();
        for dem in [grid(60, 50, noise), grid(60, 50, in_whole_metres)] {
            let breached = breach_depressions(&dem);
            let filled = fill_sinks(&breached);
            let raised = filled.data().iter().zip(breached.data());
            // fill_sinks adds one f64 step per cell on flats
            let closed = raised.filter(|(after, before)| *after - *before > 1e-9);
            assert_eq!(closed.count(), 0);
        }
    }

    #[test]
    fn a_breached_noisy_dem_with_lakes_and_a_hole_drains_every_cell_without_cycles() {
        let (width, height) = (60, 50);
        let dem = grid(width, height, |row, column| {
            if (20..23).contains(&row) && (30..33).contains(&column) {
                return -9999.0;
            }
            if (30..40).contains(&row) && (5..20).contains(&column) {
                return 0.0;
            }
            let noise = (row * 7919 + column * 104_729 + row * column * 31) % 97;
            (noise / 10) as f64
        });
        let conditioned = fill_sinks(&breach_depressions(&dem));
        let valid_cells = (width * height - 9) as f64;

        let directions = flow_direction(&conditioned);
        for start in 0..width * height {
            let mut cell = start;
            let mut steps = 0;
            while let Some(next) = crate::hydrology::downstream_index(&directions, cell) {
                cell = next;
                steps += 1;
                assert!(steps < width * height, "cell {start} drains in a cycle");
            }
            assert!(
                dem.is_nodata(dem.data()[start]) || is_outlet(&dem, cell),
                "cell {start} ends at {cell}, inside the raster"
            );
        }
        assert_eq!(
            accumulation_at_the_terminal_cells(&conditioned, &flow_accumulation(&directions)),
            valid_cells
        );
        assert!(
            watershed(&directions)
                .data()
                .iter()
                .filter(|&&label| label != -9999.0)
                .all(|&label| label >= 1.0)
        );

        let multiple = multiple_flow_accumulation(&conditioned);
        let drained = accumulation_at_the_terminal_cells(&conditioned, &multiple);
        assert!(
            (drained - valid_cells).abs() < 1e-6,
            "{drained} of {valid_cells}"
        );
        assert!(multiple.is_nodata(multiple.get(21, 31).unwrap()));
    }

    #[test]
    fn multiple_flow_splits_by_the_fifth_power_of_the_slope() {
        // one peak over a plane falling 2 east and 1 south
        let dem = grid(3, 3, |row, column| 100.0 - 2.0 * column as f64 - row as f64);
        let accumulation = multiple_flow_accumulation(&dem);
        // the north west corner falls 2 east, 1 south and 3 over a diagonal
        let (east, south) = (32.0, 1.0);
        let south_east = (3.0 / std::f64::consts::SQRT_2).powi(5);
        let total = east + south + south_east;
        let close = |got: Option<f64>, expected: f64| {
            let got = got.unwrap();
            assert!((got - expected).abs() < 1e-12, "{got} is not {expected}");
        };
        close(accumulation.get(0, 0), 0.0);
        close(accumulation.get(1, 0), south / total);
        close(accumulation.get(2, 2), 8.0);
    }

    #[test]
    fn multiple_flow_crosses_a_filled_flat_at_sea_level() {
        let outlet = (6, 3);
        let dem = grid(7, 7, |row, column| {
            let in_flat = (1..6).contains(&row) && (1..6).contains(&column);
            if in_flat || (row, column) == outlet {
                0.0
            } else {
                10.0
            }
        });
        let accumulation = multiple_flow_accumulation(&fill_sinks(&dem));
        let drained = accumulation.get(outlet.0, outlet.1).unwrap();
        assert!((drained - 48.0).abs() < 1e-9, "{drained}");
    }
}
