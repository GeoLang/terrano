use std::collections::HashMap;

use crate::{Error, Raster, RegionPolygon, rasterize};

#[derive(Debug, Clone, Copy, PartialEq)]
pub struct GridPlace {
    // in cells, the centre of the north-west cell is at 0, 0 and rows count to the south
    pub column: f64,
    pub row: f64,
}

#[derive(Debug, Clone, PartialEq)]
pub struct HeightLine {
    pub height: f64,
    pub places: Vec<GridPlace>,
}

#[derive(Debug, Clone, Copy, PartialEq)]
pub struct SpotHeight {
    pub height: f64,
    pub place: GridPlace,
}

#[derive(Debug, Clone, Copy)]
struct KnownHeight {
    place: GridPlace,
    height: f64,
    weight: f64,
}

struct KnownHeights<'a> {
    width: usize,
    height: usize,
    lines: &'a [HeightLine],
    spots: &'a [SpotHeight],
    // rounding grows with the size of the heights
    subtracted: f64,
}

impl KnownHeights<'_> {
    fn for_each(&self, mut visit_on_grid: impl FnMut(KnownHeight)) {
        let mut visit = |known: KnownHeight| {
            if is_on_grid(known.place, self.width, self.height) {
                visit_on_grid(known);
            }
        };
        // the error on alpine slopes over 30 degrees with contours 20 m apart was 1.4 m with 10, 0.5 with 100 and 0.4 with 1000
        const WEIGHT: f64 = 100.0;
        // 100 left one summit of ten missed by over a metre
        const WEIGHT_OF_SPOT: f64 = 1000.0;
        for line in self.lines {
            for ends in line.places.windows(2) {
                let (across, down) = (ends[1].column - ends[0].column, ends[1].row - ends[0].row);
                let length = across.hypot(down);
                let pieces = length.ceil().max(1.0);
                for piece in 0..pieces as usize {
                    let along = (piece as f64 + 0.5) / pieces;
                    visit(KnownHeight {
                        place: GridPlace {
                            column: ends[0].column + along * across,
                            row: ends[0].row + along * down,
                        },
                        height: line.height - self.subtracted,
                        weight: WEIGHT * length / pieces,
                    });
                }
            }
        }
        for spot in self.spots {
            visit(KnownHeight {
                place: spot.place,
                height: spot.height - self.subtracted,
                weight: WEIGHT_OF_SPOT,
            });
        }
    }

    fn mean_cells_between_lines(&self, ground: &KnownGround) -> f64 {
        let enclosed = ground.is_inside.iter().filter(|is_inside| **is_inside);
        let sides = self.lines.iter().flat_map(|line| line.places.windows(2));
        let length: f64 = sides
            .map(|ends| (ends[1].column - ends[0].column).hypot(ends[1].row - ends[0].row))
            .sum();
        enclosed.count() as f64 / length
    }
}

#[derive(Debug, Clone, Copy, Default)]
struct KnownFactors {
    own: f32,
    east: f32,
    south_west: f32,
    south: f32,
    south_east: f32,
}

struct MatrixRow {
    own: f64,
    others: f64,
}

struct TensionGrid {
    width: usize,
    height: usize,
    // 0 leaves a bent plate, and a high one pulls neighbouring cells to one height
    tension: Vec<f32>,
}

impl TensionGrid {
    fn with_cells_twice_as_wide(&self) -> TensionGrid {
        let (width, height) = (self.width.div_ceil(2), self.height.div_ceil(2));
        let mut sums = vec![0.0; width * height];
        let mut counts = vec![0.0; width * height];
        for (cell, tension) in self.tension.iter().enumerate() {
            let coarse_cell = cell / self.width / 2 * width + cell % self.width / 2;
            sums[coarse_cell] += tension;
            counts[coarse_cell] += 1.0;
        }
        let means = sums.iter().zip(counts).map(|(sum, count)| sum / count);
        TensionGrid {
            width,
            height,
            tension: means.collect(),
        }
    }
}

struct Level {
    width: usize,
    height: usize,
    bending: f64,
    tension: Vec<f32>,
    known: Vec<KnownFactors>,
}

impl Level {
    fn new(grid: TensionGrid, cell_size: f64, heights: &KnownHeights) -> (Level, Vec<f64>) {
        let TensionGrid {
            width,
            height,
            tension,
        } = grid;
        let mut known = vec![KnownFactors::default(); width * height];
        let mut target = vec![0.0; width * height];
        let in_cells = |at: f64| (at + 0.5) / cell_size - 0.5;
        heights.for_each(
            |KnownHeight {
                 place,
                 height: value,
                 weight,
             }| {
                let (column, east) = cell_and_share(in_cells(place.column), width);
                let (row, south) = cell_and_share(in_cells(place.row), height);
                let shares = [
                    (1.0 - east) * (1.0 - south),
                    east * (1.0 - south),
                    (1.0 - east) * south,
                    east * south,
                ];
                let corner = row * width + column;
                let corners = [corner, corner + 1, corner + width, corner + width + 1];
                let factor = |a: usize, b: usize| (weight * shares[a] * shares[b]) as f32;
                for (index, cell) in corners.into_iter().enumerate() {
                    known[cell].own += factor(index, index);
                    target[cell] += weight * shares[index] * value;
                }
                known[corners[0]].east += factor(0, 1);
                known[corners[0]].south += factor(0, 2);
                known[corners[0]].south_east += factor(0, 3);
                known[corners[1]].south_west += factor(1, 2);
                known[corners[1]].south += factor(1, 3);
                known[corners[2]].east += factor(2, 3);
            },
        );
        let level = Level {
            width,
            height,
            bending: cell_size.powi(-2),
            tension,
            known,
        };
        (level, target)
    }

    #[inline(always)]
    fn row_of(&self, values: &[f64], row: usize, column: usize) -> MatrixRow {
        let (width, height) = (self.width, self.height);
        let cell = row * width + column;
        let is_inside = row >= 2 && column >= 2 && row + 2 < height && column + 2 < width;
        let bend = match is_inside {
            true => {
                let near = values[cell - 1]
                    + values[cell + 1]
                    + values[cell - width]
                    + values[cell + width];
                let diagonal = values[cell - width - 1]
                    + values[cell - width + 1]
                    + values[cell + width - 1]
                    + values[cell + width + 1];
                let far = values[cell - 2]
                    + values[cell + 2]
                    + values[cell - 2 * width]
                    + values[cell + 2 * width];
                MatrixRow {
                    own: 20.0,
                    others: far + 2.0 * diagonal - 8.0 * near,
                }
            }
            false => self.bend_at_edge(values, row, column),
        };
        let mut own = self.bending * bend.own;
        let mut others = self.bending * bend.others;

        let (has_west, has_east) = (column > 0, column + 1 < width);
        let mut pull = |neighbour: usize| {
            let tension = f64::from(self.tension[cell] + self.tension[neighbour]) / 2.0;
            own += tension;
            others -= tension * values[neighbour];
        };
        if has_west {
            pull(cell - 1);
        }
        if has_east {
            pull(cell + 1);
        }
        if row > 0 {
            pull(cell - width);
        }
        if row + 1 < height {
            pull(cell + width);
        }

        let known = &self.known[cell];
        own += f64::from(known.own);
        let mut add =
            |factor: f32, neighbour: usize| others += f64::from(factor) * values[neighbour];
        if has_east {
            add(known.east, cell + 1);
        }
        if has_west {
            add(self.known[cell - 1].east, cell - 1);
        }
        if row + 1 < height {
            add(known.south, cell + width);
            if has_east {
                add(known.south_east, cell + width + 1);
            }
            if has_west {
                add(known.south_west, cell + width - 1);
            }
        }
        if row > 0 {
            let above = cell - width;
            add(self.known[above].south, above);
            if has_west {
                add(self.known[above - 1].south_east, above - 1);
            }
            if has_east {
                add(self.known[above + 1].south_west, above + 1);
            }
        }
        MatrixRow { own, others }
    }

    fn bend_at_edge(&self, values: &[f64], row: usize, column: usize) -> MatrixRow {
        let (width, height) = (self.width, self.height);
        let cell = row * width + column;
        let (mut own, mut others) = (0.0, 0.0);
        for (position, length, step) in [(column, width, 1), (row, height, width)] {
            if position >= 2 {
                own += 1.0;
                others += values[cell - 2 * step] - 2.0 * values[cell - step];
            }
            if position >= 1 && position + 1 < length {
                own += 4.0;
                others -= 2.0 * (values[cell - step] + values[cell + step]);
            }
            if position + 2 < length {
                own += 1.0;
                others += values[cell + 2 * step] - 2.0 * values[cell + step];
            }
        }
        let rows = [
            row.checked_sub(1),
            Some(row + 1).filter(|row| *row < height),
        ];
        let columns = [
            column.checked_sub(1),
            Some(column + 1).filter(|column| *column < width),
        ];
        for other_row in rows.into_iter().flatten() {
            for other_column in columns.into_iter().flatten() {
                own += 2.0;
                others += 2.0
                    * (values[other_row * width + other_column]
                        - values[other_row * width + column]
                        - values[row * width + other_column]);
            }
        }
        MatrixRow { own, others }
    }

    fn times(&self, values: &[f64], product: &mut [f64]) {
        for (cell, product) in product.iter_mut().enumerate() {
            let MatrixRow { own, others } =
                self.row_of(values, cell / self.width, cell % self.width);
            *product = own * values[cell] + others;
        }
    }

    fn relax(&self, values: &mut [f64], target: &[f64], cells: impl Iterator<Item = usize>) {
        for cell in cells {
            let MatrixRow { own, others } =
                self.row_of(values, cell / self.width, cell % self.width);
            values[cell] = (target[cell] - others) / own;
        }
    }

    fn residual_on(&self, coarser: &Level, values: &[f64], target: &[f64]) -> Vec<f64> {
        let mut sums = vec![0.0; coarser.width * coarser.height];
        for (cell, target) in target.iter().enumerate() {
            let (row, column) = (cell / self.width, cell % self.width);
            let MatrixRow { own, others } = self.row_of(values, row, column);
            let residual = target - own * values[cell] - others;
            for (coarse_cell, share) in self.bilinear_shares_of(coarser, row, column) {
                sums[coarse_cell] += share * residual;
            }
        }
        sums
    }

    fn add_from(&self, coarser: &Level, coarse_values: &[f64], values: &mut [f64]) {
        for (cell, value) in values.iter_mut().enumerate() {
            let shares = self.bilinear_shares_of(coarser, cell / self.width, cell % self.width);
            *value += shares
                .iter()
                .map(|(coarse_cell, share)| share * coarse_values[*coarse_cell])
                .sum::<f64>();
        }
    }

    fn bilinear_shares_of(&self, coarser: &Level, row: usize, column: usize) -> [(usize, f64); 4] {
        let on_coarser = |cell: usize| (cell as f64 + 0.5) / 2.0 - 0.5;
        let (coarse_column, east) = cell_and_share(on_coarser(column), coarser.width);
        let (coarse_row, south) = cell_and_share(on_coarser(row), coarser.height);
        let corner = coarse_row * coarser.width + coarse_column;
        [
            (corner, (1.0 - east) * (1.0 - south)),
            (corner + 1, east * (1.0 - south)),
            (corner + coarser.width, (1.0 - east) * south),
            (corner + coarser.width + 1, east * south),
        ]
    }
}

fn is_on_grid(place: GridPlace, width: usize, height: usize) -> bool {
    let is_within = |at: f64, count: usize| (-0.5..=count as f64 - 0.5).contains(&at);
    is_within(place.column, width) && is_within(place.row, height)
}

fn cell_and_share(at: f64, length: usize) -> (usize, f64) {
    // the share is below 0 or above 1 in the outer half of an edge cell, which continues the slope of the two cells beside it
    let cell = (at.floor().max(0.0) as usize).min(length - 2);
    (cell, at - cell as f64)
}

fn multigrid_v_cycle(levels: &[Level], target: &[f64]) -> Vec<f64> {
    let level = &levels[0];
    let cells = level.known.len();
    let mut values = vec![0.0; cells];
    let sweeps = if levels.len() == 1 { 50 } else { 2 };
    for _ in 0..sweeps {
        level.relax(&mut values, target, 0..cells);
    }
    if let Some(coarser) = levels.get(1) {
        let coarse_target = level.residual_on(coarser, &values, target);
        let correction = multigrid_v_cycle(&levels[1..], &coarse_target);
        level.add_from(coarser, &correction, &mut values);
    }
    // conjugate gradients need a symmetric preconditioner, so these sweeps run backwards
    for _ in 0..sweeps {
        level.relax(&mut values, target, (0..cells).rev());
    }
    values
}

fn dot(a: &[f64], b: &[f64]) -> f64 {
    a.iter().zip(b).map(|(a, b)| a * b).sum()
}

fn solve_by_conjugate_gradients(
    levels: &[Level],
    values: &mut [f64],
    target: Vec<f64>,
    tolerance: f64,
    most_steps: usize,
) {
    let level = &levels[0];
    let mut product = vec![0.0; values.len()];
    level.times(values, &mut product);
    let mut residual = target;
    for (residual, product) in residual.iter_mut().zip(&product) {
        *residual -= product;
    }
    let mut direction = multigrid_v_cycle(levels, &residual);
    let mut remaining = dot(&residual, &direction);
    for _ in 0..most_steps {
        level.times(&direction, &mut product);
        let curvature = dot(&direction, &product);
        // both are 0 on a surface that is solved exactly, and rounding can leave them below
        if !(remaining > 0.0 && curvature > 0.0) {
            break;
        }
        let step = remaining / curvature;
        let mut largest_change = 0f64;
        for (cell, value) in values.iter_mut().enumerate() {
            let change = step * direction[cell];
            *value += change;
            largest_change = largest_change.max(change.abs());
            residual[cell] -= step * product[cell];
        }
        if largest_change < tolerance {
            break;
        }
        let corrected = multigrid_v_cycle(levels, &residual);
        let next = dot(&residual, &corrected);
        let kept = next / remaining;
        remaining = next;
        for (direction, corrected) in direction.iter_mut().zip(corrected) {
            *direction = corrected + kept * *direction;
        }
    }
}

struct KnownGround {
    width: usize,
    height: usize,
    // the centre of the cell is in the convex hull of all lines and points
    is_inside: Vec<bool>,
}

impl KnownGround {
    fn new(width: usize, height: usize, places: impl Iterator<Item = GridPlace>) -> KnownGround {
        // rasterize has y to the north
        let hull = RegionPolygon {
            value: 1.0,
            rings: vec![convex_hull(places.map(|at| (at.column, -at.row)).collect())],
        };
        let bounds = (-0.5, 0.5 - height as f64, width as f64 - 0.5, 0.5);
        let inside = rasterize(&[hull], width, height, bounds, 1.0, 0.0);
        KnownGround {
            width,
            height,
            is_inside: inside.data().iter().map(|value| *value == 1.0).collect(),
        }
    }

    fn has_ground_around(&self, place: GridPlace) -> bool {
        let is_on_edge = |at: f64, count: usize| at < 1.0 || at > count as f64 - 2.0;
        let is_beside_edge =
            is_on_edge(place.column, self.width) || is_on_edge(place.row, self.height);
        let mut cells = cells_around(place, self.width, self.height).into_iter();
        !is_beside_edge && !cells.any(|cell| self.is_past_its_edge(cell))
    }

    fn is_past_its_edge(&self, cell: usize) -> bool {
        // lines that end at the edge of a map sheet can end a part of a cell before it
        let (row, column) = (cell / self.width, cell % self.width);
        let around = [
            Some(cell),
            (column > 0).then(|| cell - 1),
            (column + 1 < self.width).then(|| cell + 1),
            (row > 0).then(|| cell - self.width),
            (row + 1 < self.height).then(|| cell + self.width),
        ];
        around
            .into_iter()
            .flatten()
            .any(|cell| !self.is_inside[cell])
    }
}

fn convex_hull(mut places: Vec<(f64, f64)>) -> Vec<(f64, f64)> {
    places.sort_unstable_by(|a, b| a.0.total_cmp(&b.0).then(a.1.total_cmp(&b.1)));
    places.dedup();
    let left_turning = |places: &mut dyn Iterator<Item = &(f64, f64)>| {
        let mut chain: Vec<(f64, f64)> = Vec::new();
        for &place in places {
            while let [.., before, last] = chain[..]
                && (last.0 - before.0) * (place.1 - before.1)
                    <= (last.1 - before.1) * (place.0 - before.0)
            {
                chain.pop();
            }
            chain.push(place);
        }
        chain
    };
    let mut ring = left_turning(&mut places.iter());
    ring.extend(left_turning(&mut places.iter().rev()).into_iter().skip(1));
    ring
}

#[derive(Debug, Default)]
struct LineEnds {
    bridges: Vec<HeightLine>,
    without_bridge: Vec<GridPlace>,
}

impl LineEnds {
    fn new(ground: &KnownGround, lines: &[HeightLine]) -> LineEnds {
        // cells, one line cut in two by a map sheet has a smaller gap
        const LONGEST_BRIDGE: f64 = 1.0;
        // a map over a few wide cells has thousands of ends in one of them
        const MOST_ENDS_COMPARED: usize = 16;
        let ends: Vec<(f64, GridPlace)> = lines
            .iter()
            .filter_map(|line| {
                let (first, last) = (*line.places.first()?, *line.places.last()?);
                (first != last).then_some([(line.height, first), (line.height, last)])
            })
            .flatten()
            .collect();
        let square = |place: GridPlace| {
            let in_bridges = |at: f64| (at / LONGEST_BRIDGE).floor() as i64;
            (in_bridges(place.column), in_bridges(place.row))
        };
        let mut of_height_in_square: HashMap<(u64, i64, i64), Vec<usize>> = HashMap::new();
        for (index, (height, place)) in ends.iter().enumerate() {
            let (column, row) = square(*place);
            let key = (height.to_bits(), column, row);
            of_height_in_square.entry(key).or_default().push(index);
        }
        let mut found = LineEnds::default();
        for (index, (of_line, place)) in ends.iter().enumerate() {
            let (column, row) = square(*place);
            let around = (-1..=1).flat_map(|down| (-1..=1).map(move |across| (across, down)));
            let nearest = around
                .filter_map(|(across, down)| {
                    let key = (of_line.to_bits(), column + across, row + down);
                    of_height_in_square.get(&key)
                })
                .flat_map(|others| others.iter().take(MOST_ENDS_COMPARED))
                .filter(|other| **other != index)
                .map(|other| ends[*other].1)
                .map(|other| {
                    let distance = (other.column - place.column).hypot(other.row - place.row);
                    (distance, other)
                })
                .filter(|(distance, _)| *distance <= LONGEST_BRIDGE)
                .min_by(|a, b| a.0.total_cmp(&b.0));
            match nearest {
                Some((_, other)) => found.bridges.push(HeightLine {
                    height: *of_line,
                    places: vec![*place, other],
                }),
                None => found
                    .without_bridge
                    .extend(ground.has_ground_around(*place).then_some(*place)),
            }
        }
        found
    }
}

fn cells_around(place: GridPlace, width: usize, height: usize) -> [usize; 4] {
    let (column, _) = cell_and_share(place.column, width);
    let (row, _) = cell_and_share(place.row, height);
    let corner = row * width + column;
    [corner, corner + 1, corner + width, corner + width + 1]
}

#[derive(Debug, Clone, Copy)]
struct Crossing {
    // 2 * cell for the edge to the cell in the east, and one more for the edge to the south
    edge: u32,
    share: f32,
    height: f64,
}

fn crossings_in_order_of_edges<'a>(
    width: usize,
    height: usize,
    lines: impl Iterator<Item = &'a HeightLine>,
) -> Vec<Crossing> {
    let mut found = Vec::new();
    for line in lines {
        for ends in line.places.windows(2) {
            let (from, to) = (ends[0], ends[1]);
            for_each_grid_line(from.column, to.column, width, |column, along| {
                let row = from.row + along * (to.row - from.row);
                if let Some((above, share)) = between_cells(row, height) {
                    found.push(Crossing {
                        edge: (2 * (above * width + column) + 1) as u32,
                        share,
                        height: line.height,
                    });
                }
            });
            for_each_grid_line(from.row, to.row, height, |row, along| {
                let column = from.column + along * (to.column - from.column);
                if let Some((west, share)) = between_cells(column, width) {
                    found.push(Crossing {
                        edge: (2 * (row * width + west)) as u32,
                        share,
                        height: line.height,
                    });
                }
            });
        }
    }
    found.sort_unstable_by(|a, b| a.edge.cmp(&b.edge).then(a.share.total_cmp(&b.share)));
    found
}

fn for_each_grid_line(from: f64, to: f64, count: usize, mut visit: impl FnMut(usize, f64)) {
    let (low, high) = (from.min(to), from.max(to));
    // a corner on a grid line belongs to one of its two sides, so the line is crossed there once
    let first = (low.floor() + 1.0).max(0.0);
    let last = high.floor().min(count as f64 - 1.0);
    if first <= last {
        for at in first as usize..=last as usize {
            visit(at, (at as f64 - from) / (to - from));
        }
    }
}

fn between_cells(at: f64, count: usize) -> Option<(usize, f32)> {
    let before = at.floor();
    let is_between = before >= 0.0 && before + 1.0 < count as f64;
    is_between.then_some((before as usize, (at - before) as f32))
}

#[derive(Debug, Clone, Copy)]
struct Range {
    low: f64,
    high: f64,
}

impl Range {
    const EMPTY: Range = Range {
        low: f64::INFINITY,
        high: f64::NEG_INFINITY,
    };
    const ANY: Range = Range {
        low: f64::NEG_INFINITY,
        high: f64::INFINITY,
    };

    fn include(&mut self, height: f64) {
        self.low = self.low.min(height);
        self.high = self.high.max(height);
    }
}

struct Regions {
    // cells without a line between them have the same number
    of_cell: Vec<u32>,
    possible_heights: Vec<Range>,
    // none on a map without ground between two contours
    usual_step: Option<f64>,
}

impl Regions {
    fn new(ground: &KnownGround, lines: &[HeightLine], spots: &[SpotHeight]) -> Regions {
        let (width, height) = (ground.width, ground.height);
        let ends = LineEnds::new(ground, lines);
        let crossings =
            crossings_in_order_of_edges(width, height, lines.iter().chain(&ends.bridges));
        let of_cell = connected_cells(ground, &crossings);
        let count = of_cell.iter().max().map_or(0, |last| *last as usize + 1);
        let mut touched = vec![Range::EMPTY; count];
        for of_edge in crossings.chunk_by(|a, b| a.edge == b.edge) {
            let edge = of_edge[0].edge as usize;
            let first = edge / 2;
            let second = if edge % 2 == 0 {
                first + 1
            } else {
                first + width
            };
            touched[of_cell[first] as usize].include(of_edge[0].height);
            touched[of_cell[second] as usize].include(of_edge[of_edge.len() - 1].height);
        }
        let mut has_open_end = vec![false; count];
        for place in ends.without_bridge {
            for cell in cells_around(place, width, height) {
                has_open_end[of_cell[cell] as usize] = true;
            }
        }
        let usual_step = median_step_between_contours(&touched, &of_cell);
        let mut possible_heights = possible_heights(&touched, &has_open_end, usual_step, lines);
        for spot in spots {
            if is_on_grid(spot.place, width, height) {
                for cell in cells_around(spot.place, width, height) {
                    possible_heights[of_cell[cell] as usize].include(spot.height);
                }
            }
        }
        Regions {
            of_cell,
            possible_heights,
            usual_step,
        }
    }

    // the part of the difference between two contours that a height can be past them
    const SHARE_OF_RANGE: f64 = 0.01;

    fn raise_tension(
        &self,
        values: &[f64],
        subtracted: f64,
        first: f32,
        tension: &mut [f32],
    ) -> bool {
        const FACTOR: f32 = 10.0;
        // stiffer surfaces leave the lines: the error in the rhone valley was 2.2 m with 1 and 3.9 without a limit, and 2.5 with 0.3
        const HIGHEST: f32 = 1.0;
        // the few cells beside a line in a steep place are past it on any surface
        const SHARE_OF_CELLS: f64 = 0.05;
        #[derive(Clone, Copy, Default)]
        struct Cells {
            all: u32,
            past: u32,
        }
        let mut cells = vec![Cells::default(); self.possible_heights.len()];
        for (value, region) in values.iter().zip(&self.of_cell) {
            let Range { low, high } = self.possible_heights[*region as usize];
            let height = value + subtracted;
            let cells = &mut cells[*region as usize];
            cells.all += 1;
            let allowed = Self::SHARE_OF_RANGE * (high - low);
            cells.past += u32::from(height < low - allowed || height > high + allowed);
        }
        let mut is_raised = false;
        for (tension, region) in tension.iter_mut().zip(&self.of_cell) {
            let Cells { all, past } = cells[*region as usize];
            if *tension < HIGHEST && f64::from(past) > SHARE_OF_CELLS * f64::from(all) {
                *tension = (*tension * FACTOR).max(first).min(HIGHEST);
                is_raised = true;
            }
        }
        is_raised
    }

    fn keep_in_possible_heights(&self, values: &mut [f64], subtracted: f64) {
        for (value, region) in values.iter_mut().zip(&self.of_cell) {
            let Range { low, high } = self.possible_heights[*region as usize];
            *value = value.clamp(low - subtracted, high - subtracted);
        }
    }
}

fn edges_and_neighbours(
    cell: usize,
    width: usize,
    height: usize,
) -> impl Iterator<Item = (usize, usize)> {
    let (row, column) = (cell / width, cell % width);
    let around = [
        (column + 1 < width).then(|| (2 * cell, cell + 1)),
        (column > 0).then(|| (2 * (cell - 1), cell - 1)),
        (row + 1 < height).then(|| (2 * cell + 1, cell + width)),
        (row > 0).then(|| (2 * (cell - width) + 1, cell - width)),
    ];
    around.into_iter().flatten()
}

fn connected_cells(ground: &KnownGround, crossings: &[Crossing]) -> Vec<u32> {
    let (width, height) = (ground.width, ground.height);
    let mut is_crossed = vec![false; 2 * width * height];
    for crossing in crossings {
        is_crossed[crossing.edge as usize] = true;
    }
    const NO_REGION: u32 = u32::MAX;
    let mut region_of = vec![NO_REGION; width * height];
    let mut waiting = Vec::new();
    let mut region = 0;
    for start in 0..region_of.len() {
        if region_of[start] != NO_REGION {
            continue;
        }
        region_of[start] = region;
        // the ground past the ends of the lines would join all regions that reach it
        if !ground.is_past_its_edge(start) {
            waiting.push(start);
        }
        while let Some(cell) = waiting.pop() {
            for (edge, neighbour) in edges_and_neighbours(cell, width, height) {
                let is_joined = !is_crossed[edge]
                    && region_of[neighbour] == NO_REGION
                    && !ground.is_past_its_edge(neighbour);
                if is_joined {
                    region_of[neighbour] = region;
                    waiting.push(neighbour);
                }
            }
        }
        region += 1;
    }

    // corner cells are beside edge cells only
    const ROUNDS: usize = 2;
    let mut has_region: Vec<bool> = (0..region_of.len())
        .map(|cell| !ground.is_past_its_edge(cell))
        .collect();
    for _ in 0..ROUNDS {
        let had_region = has_region.clone();
        let edge_cells = (0..region_of.len()).filter(|cell| ground.is_inside[*cell]);
        for cell in edge_cells.filter(|cell| !had_region[*cell]) {
            let mut around = edges_and_neighbours(cell, width, height);
            if let Some((_, neighbour)) =
                around.find(|(edge, neighbour)| !is_crossed[*edge] && had_region[*neighbour])
            {
                region_of[cell] = region_of[neighbour];
                has_region[cell] = true;
            }
        }
    }
    region_of
}

fn possible_heights(
    touched: &[Range],
    has_open_end: &[bool],
    usual_step: Option<f64>,
    lines: &[HeightLine],
) -> Vec<Range> {
    let mut heights: Vec<f64> = lines.iter().map(|line| line.height).collect();
    heights.sort_unstable_by(f64::total_cmp);
    heights.dedup();
    let usual_step = usual_step.unwrap_or(f64::INFINITY);
    let of_region = |(touched, has_open_end): (&Range, &bool)| {
        if touched.low > touched.high {
            return Range::ANY;
        }
        if touched.low < touched.high {
            // the ground inside a contour with a gap is in one region with the ground outside
            let past_contours = if *has_open_end { usual_step } else { 0.0 };
            return Range {
                low: touched.low - past_contours,
                high: touched.high + past_contours,
            };
        }
        let height = touched.low;
        let index = heights.partition_point(|other| *other < height);
        let below = index.checked_sub(1).map(|index| height - heights[index]);
        let above = heights.get(index + 1).map(|above| above - height);
        // half contours are drawn on flat ground only, so the next height in the list can be too near
        Range {
            low: height - usual_step.max(below.unwrap_or(0.0)),
            high: height + usual_step.max(above.unwrap_or(0.0)),
        }
    };
    touched.iter().zip(has_open_end).map(of_region).collect()
}

fn median_step_between_contours(touched: &[Range], of_cell: &[u32]) -> Option<f64> {
    let mut cells = vec![0u64; touched.len()];
    for region in of_cell {
        cells[*region as usize] += 1;
    }
    let mut steps: Vec<(f64, u64)> = touched
        .iter()
        .zip(cells)
        .filter(|(range, _)| range.low < range.high)
        .map(|(range, cells)| (range.high - range.low, cells))
        .collect();
    steps.sort_unstable_by(|a, b| a.0.total_cmp(&b.0));
    let half = steps
        .iter()
        .map(|(_, cells)| cells)
        .sum::<u64>()
        .div_ceil(2);
    let mut counted = 0;
    let median = steps.iter().find(|(_, cells)| {
        counted += cells;
        counted >= half
    });
    median.map(|(step, _)| *step)
}

fn check(lines: &[HeightLine], spots: &[SpotHeight]) -> Result<(), Error> {
    let of_lines = lines
        .iter()
        .flat_map(|line| line.places.iter().map(|place| (line.height, *place)));
    let of_spots = spots.iter().map(|spot| (spot.height, spot.place));
    let mut count = 0;
    for (height, GridPlace { column, row }) in of_lines.chain(of_spots) {
        if !(height.is_finite() && column.is_finite() && row.is_finite()) {
            return Err(Error::InvalidInput(format!(
                "a height of {height} at column {column} and row {row} is not finite"
            )));
        }
        count += 1;
    }
    match count {
        0 => Err(Error::InvalidInput(
            "there is no line and no point with a height".into(),
        )),
        _ => Ok(()),
    }
}

struct Equations {
    // cells of a level are twice as wide as those of the one before
    levels: Vec<Level>,
    targets: Vec<Vec<f64>>,
}

impl Equations {
    fn new(mut grid: TensionGrid, heights: &KnownHeights) -> Equations {
        const FEWEST_CELLS_TO_HALVE: usize = 7;
        let (mut levels, mut targets) = (Vec::new(), Vec::new());
        let mut cell_size = 1.0;
        loop {
            let coarser = (grid.width.min(grid.height) >= FEWEST_CELLS_TO_HALVE)
                .then(|| grid.with_cells_twice_as_wide());
            let (level, target) = Level::new(grid, cell_size, heights);
            levels.push(level);
            targets.push(target);
            match coarser {
                Some(coarser) => grid = coarser,
                None => return Equations { levels, targets },
            }
            cell_size *= 2.0;
        }
    }

    fn surface_from_coarse_to_fine(self, tolerance: f64) -> Vec<f64> {
        const STEPS_OF_COARSER_LEVELS: usize = 6;
        let levels = &self.levels;
        let mut values = vec![0.0; levels[levels.len() - 1].known.len()];
        for (index, target) in self.targets.into_iter().enumerate().rev() {
            if let Some(coarser) = levels.get(index + 1) {
                let mut finer = vec![0.0; levels[index].known.len()];
                levels[index].add_from(coarser, &values, &mut finer);
                values = finer;
            }
            let most_steps = match index {
                0 => MOST_STEPS,
                _ => STEPS_OF_COARSER_LEVELS,
            };
            solve_by_conjugate_gradients(
                &levels[index..],
                &mut values,
                target,
                tolerance,
                most_steps,
            );
        }
        values
    }

    fn next_surface(mut self, values: &mut [f64], tolerance: f64) {
        let target = self.targets.swap_remove(0);
        solve_by_conjugate_gradients(&self.levels, values, target, tolerance, MOST_STEPS);
    }
}

// real contours took up to 28, and ground a thousand cells wide without a line more than 100
const MOST_STEPS: usize = 100;

pub fn heights_from_contours(
    width: usize,
    height: usize,
    cell_size: f64,
    lines: &[HeightLine],
    spots: &[SpotHeight],
) -> Result<Raster, Error> {
    check(lines, spots)?;
    // a slope takes two cells
    let (solved_width, solved_height) = (width.max(2), height.max(2));
    let all_heights = || {
        let of_lines = lines.iter().map(|line| line.height);
        of_lines.chain(spots.iter().map(|spot| spot.height))
    };
    let mut span = Range::EMPTY;
    all_heights().for_each(|height| span.include(height));
    let middle = (span.low + span.high) / 2.0;
    let tolerance = 1e-6 * (span.high - span.low);
    let places_of_lines = lines.iter().flat_map(|line| line.places.iter().copied());
    let places = places_of_lines.chain(spots.iter().map(|spot| spot.place));
    let ground = KnownGround::new(solved_width, solved_height, places);
    let regions = Regions::new(&ground, lines, spots);
    let known = KnownHeights {
        width: solved_width,
        height: solved_height,
        lines,
        spots,
        subtracted: middle,
    };
    let mut tension = vec![0.0; solved_width * solved_height];
    let equations = |tension: &[f32]| {
        let grid = TensionGrid {
            width: solved_width,
            height: solved_height,
            tension: tension.to_vec(),
        };
        Equations::new(grid, &known)
    };
    let tolerance_of_rounds = match regions.usual_step {
        Some(step) => tolerance.max(Regions::SHARE_OF_RANGE * step),
        None => tolerance,
    };
    let mut values = equations(&tension).surface_from_coarse_to_fine(tolerance_of_rounds);

    // three times as much changed the error on six maps of the alps by 6 to 13 % both ways
    const FIRST_TENSION: f64 = 0.3;
    // with the square of the spacing, a grid of finer cells gets the same surface
    let first_tension = (FIRST_TENSION / known.mean_cells_between_lines(&ground).powi(2)) as f32;
    while regions.raise_tension(&values, middle, first_tension, &mut tension) {
        equations(&tension).next_surface(&mut values, tolerance_of_rounds);
    }
    equations(&tension).next_surface(&mut values, tolerance);
    // tension leaves heights 18 m past the lines beside a wall with 20 contours in a cell
    regions.keep_in_possible_heights(&mut values, middle);

    let cells = (0..height * width).map(|cell| {
        let solved_cell = cell / width * solved_width + cell % width;
        match ground.is_inside[solved_cell] {
            true => values[solved_cell] + middle,
            false => f64::NAN,
        }
    });
    Raster::from_vec(width, height, cells.collect(), cell_size, f64::NAN)
}

#[cfg(test)]
mod tests {
    use super::*;

    fn line(height: f64, places: impl IntoIterator<Item = (f64, f64)>) -> HeightLine {
        let places = places.into_iter();
        HeightLine {
            height,
            places: places
                .map(|(column, row)| GridPlace { column, row })
                .collect(),
        }
    }

    fn circle(height: f64, radius: f64) -> HeightLine {
        let around = (0..=90).map(|step| f64::from(step) * std::f64::consts::TAU / 90.0);
        line(
            height,
            around.map(|angle| (20.0 + radius * angle.cos(), 20.0 + radius * angle.sin())),
        )
    }

    fn hill() -> Vec<HeightLine> {
        const SUMMIT: f64 = 47.0;
        let radius_at = |height: f64| ((SUMMIT - height) / 0.1).sqrt();
        [10.0, 20.0, 30.0, 40.0]
            .map(|height| circle(height, radius_at(height)))
            .into()
    }

    fn surface(lines: &[HeightLine], spots: &[SpotHeight]) -> Raster {
        heights_from_contours(41, 41, 1.0, lines, spots).unwrap()
    }

    #[test]
    fn contours_of_a_plane_give_the_plane() {
        // height = 3 column + 4 row, on a grid with sides of different lengths
        let on_plane = |height: f64| {
            let row_at = move |column: f64| (height - 3.0 * column) / 4.0;
            line(height, [(-20.0, row_at(-20.0)), (70.0, row_at(70.0))])
        };
        let lines: Vec<HeightLine> = (0..12)
            .map(|step| on_plane(20.0 * f64::from(step) + 9.3))
            .collect();
        let plane = heights_from_contours(50, 23, 1.0, &lines, &[]).unwrap();
        for row in 0..23 {
            for column in 0..50 {
                let expected = 3.0 * column as f64 + 4.0 * row as f64;
                let found = plane.get(row, column).unwrap();
                let is_between_contours = (9.3..229.3).contains(&expected);
                assert_eq!(found.is_nan(), !is_between_contours, "{expected}");
                if !is_between_contours {
                    continue;
                }
                assert!((found - expected).abs() < 0.01, "{found} not {expected}");
            }
        }
    }

    #[test]
    fn a_hilltop_rises_above_its_highest_contour() {
        let hill = surface(&hill(), &[]);
        let top = hill.get(20, 20).unwrap();
        assert!((top - 47.0).abs() < 1.0, "{top}");
        let between = hill.get(20, 20 + 13).unwrap();
        assert!((between - (47.0 - 0.1 * 169.0)).abs() < 0.3, "{between}");
    }

    #[test]
    fn a_hilltop_inside_a_contour_with_a_gap_is_not_cut() {
        let mut lines = hill();
        // 1.7 cells
        lines[3].places.drain(43..46);
        let (after, before) = (lines[3].places.split_off(43), lines[3].places.clone());
        lines[3].places = after;
        lines.push(HeightLine {
            height: 40.0,
            places: before,
        });
        let top = surface(&lines, &[]).get(20, 20).unwrap();
        assert!((top - 47.0).abs() < 1.0, "{top}");
    }

    #[test]
    fn a_spot_height_sets_the_summit() {
        let summit = SpotHeight {
            height: 58.0,
            place: GridPlace {
                column: 20.0,
                row: 20.0,
            },
        };
        let top = surface(&hill(), &[summit]).get(20, 20).unwrap();
        assert!((top - 58.0).abs() < 0.1, "{top}");
    }

    #[test]
    fn flat_ground_below_a_steep_slope_stays_between_its_contours() {
        let across = |height: f64, column: f64| line(height, [(column, -0.5), (column, 40.5)]);
        let mut lines: Vec<HeightLine> = (0..5)
            .map(|step| across(100.0 - 20.0 * f64::from(step), 2.0 + f64::from(step)))
            .collect();
        lines.push(across(0.0, 38.0));
        let ground = surface(&lines, &[]);
        for column in 7..38 {
            let height = ground.get(20, column).unwrap();
            assert!((-0.5..20.5).contains(&height), "{height} in {column}");
        }
    }

    #[test]
    fn wide_ground_without_a_line_stays_between_its_contours() {
        let across = |height: f64, column: f64| line(height, [(column, -0.5), (column, 149.5)]);
        let lines = [(100.0, 1.0), (90.0, 2.3), (80.0, 3.6), (0.0, 147.0)];
        let lines = lines.map(|(height, column)| across(height, column));
        let ground = heights_from_contours(150, 150, 1.0, &lines, &[]).unwrap();
        for column in 4..147 {
            let height = ground.get(75, column).unwrap();
            assert!((-1.0..81.0).contains(&height), "{height} in {column}");
        }
    }

    fn lines_of_a_wall() -> Vec<HeightLine> {
        // ground that rises by 0.1 a cell, with a wall of 20 between columns 30 and 31, and a contour for each metre
        let column_at = |height: f64| match height {
            4.0..=23.0 => 30.0 + (height - 3.4) / 20.1,
            ..4.0 => (height - 0.4) / 0.1,
            _ => (height - 20.4) / 0.1,
        };
        let lines = (1..=26).map(|step| {
            let height = f64::from(step);
            let column = column_at(height);
            line(height, [(column, -0.5), (column, 40.5)])
        });
        lines.collect()
    }

    #[test]
    fn level_ground_on_both_sides_of_a_wall_stays_between_its_contours() {
        let ground = heights_from_contours(60, 41, 1.0, &lines_of_a_wall(), &[]).unwrap();
        for column in 6..=56 {
            let wall = if column > 30 { 20.0 } else { 0.0 };
            let expected = 0.4 + 0.1 * column as f64 + wall;
            let height = ground.get(20, column).unwrap();
            assert!(
                (height - expected).abs() < 1.0,
                "{height} not {expected} in {column}"
            );
        }
    }

    #[test]
    fn cells_at_the_edge_have_the_limits_of_the_ground_beside_them() {
        let across = |height: f64, row: f64| line(height, [(-0.5, row), (40.5, row)]);
        // a wall above level ground, both up to the last column
        let rows = [
            (100.0, 1.1),
            (80.0, 1.3),
            (60.0, 1.5),
            (40.0, 1.7),
            (20.0, 1.9),
        ];
        let mut lines: Vec<HeightLine> = rows.map(|(height, row)| across(height, row)).into();
        lines.push(across(0.0, 39.6));
        let ground = surface(&lines, &[]);
        for column in [0, 40] {
            for row in 3..39 {
                let height = ground.get(row, column).unwrap();
                assert!(
                    (0.0..=20.0).contains(&height),
                    "{height} in {row}, {column}"
                );
            }
        }
    }

    #[test]
    fn the_ground_behind_a_wall_has_the_limits_of_its_last_contour() {
        let lines = lines_of_a_wall();
        let places = lines.iter().flat_map(|line| line.places.iter().copied());
        let regions = Regions::new(&KnownGround::new(60, 41, places), &lines, &[]);
        let limits_in = |column: usize| {
            let Range { low, high } =
                regions.possible_heights[regions.of_cell[20 * 60 + column] as usize];
            (low, high)
        };
        assert_eq!(limits_in(29), (3.0, 4.0));
        assert_eq!(limits_in(32), (23.0, 24.0));
    }

    #[test]
    fn ground_past_the_ends_of_the_lines_joins_no_regions() {
        // the slope and flat ground of the test before, on a sheet with empty cells around it
        let across = |height: f64, column: f64| line(height, [(column, 10.0), (column, 50.0)]);
        let mut lines: Vec<HeightLine> = (0..5)
            .map(|step| across(100.0 - 20.0 * f64::from(step), 12.0 + f64::from(step)))
            .collect();
        lines.push(across(0.0, 48.0));
        let ground = heights_from_contours(60, 60, 1.0, &lines, &[]).unwrap();
        assert!(ground.get(30, 5).unwrap().is_nan() && ground.get(5, 30).unwrap().is_nan());
        for column in 17..48 {
            let height = ground.get(30, column).unwrap();
            assert!((-0.5..20.5).contains(&height), "{height} in {column}");
        }
    }

    #[test]
    fn a_half_contour_elsewhere_does_not_lower_a_hilltop() {
        let ranges = |lines: &[HeightLine]| {
            let places = lines.iter().flat_map(|line| line.places.iter().copied());
            let regions = Regions::new(&KnownGround::new(41, 41, places), lines, &[]);
            regions.possible_heights[regions.of_cell[20 * 41 + 20] as usize]
        };
        let mut lines = hill();
        assert_eq!((ranges(&lines).low, ranges(&lines).high), (30.0, 50.0));
        lines.push(line(45.0, [(1.2, 1.2), (1.8, 1.2), (1.8, 1.8), (1.2, 1.2)]));
        assert_eq!((ranges(&lines).low, ranges(&lines).high), (30.0, 50.0));
    }

    #[test]
    fn one_height_is_level_ground_on_any_grid() {
        for (width, height) in [(1, 1), (1, 9), (30, 1), (8, 8)] {
            let level = line(12.0, [(-1.0, -1.0), (90.0, -1.0), (-1.0, 90.0), (0.4, 0.3)]);
            let ground = heights_from_contours(width, height, 1.0, &[level], &[]).unwrap();
            assert_eq!(ground.data().len(), width * height);
            assert!(
                ground
                    .data()
                    .iter()
                    .all(|value| (value - 12.0).abs() < 1e-9)
            );
        }
    }

    #[test]
    fn heights_that_are_missing_or_not_finite_are_refused() {
        let refusal = |lines: &[HeightLine]| {
            let refused = heights_from_contours(9, 9, 1.0, lines, &[]);
            refused.unwrap_err().to_string()
        };
        assert!(refusal(&[]).contains("no line"));
        let nan = line(f64::NAN, [(1.0, 1.0), (2.0, 2.0)]);
        assert!(refusal(&[nan]).contains("not finite"));
    }
}
