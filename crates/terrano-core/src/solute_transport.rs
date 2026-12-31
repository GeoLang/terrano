use rayon::prelude::*;

use crate::groundwater::GroundwaterFlow;
use crate::{Error, Raster};

#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum PollutantSource {
    // the source keeps its concentration
    Lasting,
    // the source has its concentration at the start only
    Once,
}

#[derive(Debug, Clone, Copy)]
pub struct Pollutant<'a> {
    // milligrams in a litre of groundwater, nodata where the ground is clean
    pub concentrations: &'a Raster,
    pub source: PollutantSource,
    // the share of the ground the water moves through
    pub porosity: f64,
    // metres, along the flow and across it
    pub longitudinal_dispersivity: f64,
    pub transverse_dispersivity: f64,
    // how many times slower than the water it moves, since it clings to the ground
    pub retardation: f64,
    pub decay_per_day: f64,
}

#[derive(Debug, Clone, Copy, Default, PartialEq)]
pub struct PollutantBudget {
    // all in kilograms
    pub at_start: f64,
    pub from_source: f64,
    pub to_fixed_levels: f64,
    pub to_springs: f64,
    pub to_wells: f64,
    pub decayed: f64,
    pub in_the_ground: f64,
}

impl PollutantBudget {
    pub fn error_share(&self) -> f64 {
        let put_in = self.at_start + self.from_source;
        let accounted_for = self.to_fixed_levels
            + self.to_springs
            + self.to_wells
            + self.decayed
            + self.in_the_ground;
        match put_in > 0.0 {
            true => (put_in - accounted_for).abs() / put_in,
            false => 0.0,
        }
    }
}

#[derive(Debug, Clone)]
pub struct PollutantSpread {
    // milligrams per litre
    pub concentration: Raster,
    pub budget: PollutantBudget,
    // cells with a pollutant in a river or lake, or without a groundwater level
    pub sources_left_out: usize,
}

// a pollutant this much thinner than its source is not followed further
const FOLLOWED_SHARE: f64 = 1e-9;

struct Face {
    // cubic metres a day to the east or to the south
    flow: f64,
    // the exchange by dispersion for a difference of one across the face
    dispersion: f64,
    // and for a difference of one along it
    cross_dispersion: f64,
}

struct Ground<'a> {
    flow: &'a GroundwaterFlow,
    east: Vec<Face>,
    south: Vec<Face>,
    // cubic metres of water for each milligram per litre, with the pollutant that clings to the ground
    volumes: Vec<f64>,
    // the share of its content that can leave a cell in a day
    rates: Vec<f64>,
    is_held: Vec<bool>,
}

#[derive(Clone, Copy)]
struct Window {
    first_row: usize,
    last_row: usize,
    first_column: usize,
    last_column: usize,
}

impl Window {
    fn cells(&self) -> usize {
        (self.last_row - self.first_row + 1) * (self.last_column - self.first_column + 1)
    }
}

struct Exchange {
    // grams a day through the sides of the cells of a window
    east: Vec<f64>,
    south: Vec<f64>,
}

fn limited(one: f64, other: f64) -> f64 {
    if one * other <= 0.0 {
        return 0.0;
    }
    // van leer 1977, the monotonized central difference
    let central = 0.5 * (one + other).abs();
    central
        .min(2.0 * one.abs())
        .min(2.0 * other.abs())
        .copysign(one)
}

impl<'a> Ground<'a> {
    fn new(flow: &'a GroundwaterFlow, pollutant: &Pollutant) -> Ground<'a> {
        // a film of water has a wave that takes ever shorter steps in time
        const LEAST_DEPTH_METRES: f64 = 0.01;
        let cells = flow.is_free.len();
        let width = flow.width;
        let square_metres = flow.cell_size * flow.cell_size;
        let face = |cell: usize, axis: Axis| {
            let (to, along) = match axis {
                Axis::East => (&flow.east, &flow.south),
                Axis::South => (&flow.south, &flow.east),
            };
            let is_last = match axis {
                Axis::East => cell % width == width - 1,
                Axis::South => cell + width >= cells,
            };
            let (step, step_along) = match axis {
                Axis::East => (1, width),
                Axis::South => (width, 1),
            };
            let through = to[cell];
            if is_last || !(flow.is_free[cell] && flow.is_free[cell + step]) {
                return Face {
                    flow: through,
                    dispersion: 0.0,
                    cross_dispersion: 0.0,
                };
            }
            let before = |cell: usize| {
                let has_before = match axis {
                    Axis::East => cell >= width,
                    Axis::South => !cell.is_multiple_of(width),
                };
                if has_before {
                    along[cell - step_along]
                } else {
                    0.0
                }
            };
            let other = cell + step;
            let beside = 0.25 * (along[cell] + before(cell) + along[other] + before(other));
            let speed = through.hypot(beside);
            if speed == 0.0 {
                return Face {
                    flow: 0.0,
                    dispersion: 0.0,
                    cross_dispersion: 0.0,
                };
            }
            // scheidegger's tensor, from cubic metres a day through a side to those for a gradient over one cell
            let (longitudinal, transverse) = (
                pollutant.longitudinal_dispersivity / flow.cell_size,
                pollutant.transverse_dispersivity / flow.cell_size,
            );
            Face {
                flow: through,
                dispersion: (longitudinal * through * through + transverse * beside * beside)
                    / speed,
                cross_dispersion: (longitudinal - transverse) * through * beside / speed,
            }
        };
        let faces = |axis: Axis| {
            (0..cells)
                .into_par_iter()
                .map(|cell| face(cell, axis))
                .collect()
        };
        let (east, south): (Vec<Face>, Vec<Face>) = (faces(Axis::East), faces(Axis::South));
        let volumes: Vec<f64> = flow
            .depths
            .iter()
            .map(|depth| {
                let water = depth.max(LEAST_DEPTH_METRES) * square_metres * pollutant.porosity;
                water * pollutant.retardation
            })
            .collect();
        let rate = |cell: usize| {
            if !flow.is_free[cell] {
                return 0.0;
            }
            let west = (!cell.is_multiple_of(width)).then(|| &east[cell - 1]);
            let north = (cell >= width).then(|| &south[cell - width]);
            let arriving = [west, north].into_iter().flatten();
            let leaving = [&east[cell], &south[cell]].into_iter();
            let spreading: f64 = arriving
                .clone()
                .chain(leaving.clone())
                .map(|face| face.dispersion + face.cross_dispersion.abs())
                .sum();
            let flowing: f64 = arriving.map(|face| (-face.flow).max(0.0)).sum::<f64>()
                + leaving.map(|face| face.flow.max(0.0)).sum::<f64>()
                + flow.springs[cell]
                + flow.pumped[cell];
            // the limiter gives a face up to twice the concentration of the cell
            2.0 * (flowing + spreading) / volumes[cell]
        };
        Ground {
            rates: (0..cells).into_par_iter().map(rate).collect(),
            is_held: (0..cells)
                .map(|cell| {
                    let concentration = pollutant.concentrations.data()[cell];
                    pollutant.source == PollutantSource::Lasting
                        && flow.is_free[cell]
                        && !pollutant.concentrations.is_nodata(concentration)
                })
                .collect(),
            volumes,
            flow,
            east,
            south,
        }
    }

    fn window(&self, concentrations: &[f64], within: Window, trace: f64) -> Option<Window> {
        // a step in time has two stages, and each one reaches one cell further
        const MARGIN: usize = 2;
        let width = self.flow.width;
        let polluted_columns = |row: usize| {
            let row = &concentrations[row * width..(row + 1) * width];
            let first = (within.first_column..=within.last_column).find(|at| row[*at] > trace)?;
            let last = (first..=within.last_column)
                .rev()
                .find(|at| row[*at] > trace)?;
            Some((first, last))
        };
        let rows = within.first_row..=within.last_row;
        let polluted =
            rows.filter_map(|row| polluted_columns(row).map(|(first, last)| (row, first, last)));
        let polluted: Vec<(usize, usize, usize)> = polluted.collect();
        let (first_row, ..) = polluted.first()?;
        let (last_row, ..) = polluted.last()?;
        let first_column = polluted.iter().map(|(_, first, _)| first).min()?;
        let last_column = polluted.iter().map(|(.., last)| last).max()?;
        let height = concentrations.len() / width;
        Some(Window {
            first_row: first_row.saturating_sub(MARGIN),
            last_row: (last_row + MARGIN).min(height - 1),
            first_column: first_column.saturating_sub(MARGIN),
            last_column: (last_column + MARGIN).min(width - 1),
        })
    }

    fn fastest_rate(&self, window: Window) -> f64 {
        let width = self.flow.width;
        (window.first_row..=window.last_row)
            .into_par_iter()
            .map(|row| {
                let row = &self.rates[row * width..(row + 1) * width];
                let rates = row[window.first_column..=window.last_column].iter();
                rates.copied().fold(0.0, f64::max)
            })
            .reduce(|| 0.0, f64::max)
    }

    fn difference(&self, concentrations: &[f64], cell: usize, step: usize) -> f64 {
        let next = cell + step;
        let is_last = match step {
            1 => next.is_multiple_of(self.flow.width),
            _ => next >= concentrations.len(),
        };
        if is_last || !(self.flow.is_free[cell] && self.flow.is_free[next]) {
            return 0.0;
        }
        concentrations[next] - concentrations[cell]
    }

    fn slope(&self, concentrations: &[f64], cell: usize, step: usize) -> f64 {
        let is_first = match step {
            1 => cell.is_multiple_of(self.flow.width),
            _ => cell < step,
        };
        if is_first {
            return 0.0;
        }
        limited(
            self.difference(concentrations, cell - step, step),
            self.difference(concentrations, cell, step),
        )
    }

    fn through(&self, face: &Face, concentrations: &[f64], cell: usize, axis: Axis) -> f64 {
        let is_free = &self.flow.is_free;
        let (step, step_along) = match axis {
            Axis::East => (1, self.flow.width),
            Axis::South => (self.flow.width, 1),
        };
        let next = cell + step;
        let mut through = 0.0;
        if face.flow > 0.0 && is_free[cell] {
            let slope = self.slope(concentrations, cell, step);
            through += face.flow * (concentrations[cell] + 0.5 * slope);
        } else if face.flow < 0.0 && is_free[next] {
            let slope = self.slope(concentrations, next, step);
            through += face.flow * (concentrations[next] - 0.5 * slope);
        }
        if face.dispersion > 0.0 {
            through -= face.dispersion * (concentrations[next] - concentrations[cell]);
        }
        if face.cross_dispersion != 0.0 {
            // sharma and hammett 2007, so that no concentration falls below zero
            let along = limited(
                self.slope(concentrations, cell, step_along),
                self.slope(concentrations, next, step_along),
            );
            through -= face.cross_dispersion * along;
        }
        through
    }

    fn set_exchange(&self, concentrations: &[f64], window: Window, exchange: &mut Exchange) {
        let width = self.flow.width;
        let set = |(row, (east, south)): (usize, (&mut [f64], &mut [f64]))| {
            let row = window.first_row + row;
            for column in window.first_column..=window.last_column {
                let cell = row * width + column;
                east[column] = match column < window.last_column {
                    true => self.through(&self.east[cell], concentrations, cell, Axis::East),
                    false => 0.0,
                };
                south[column] = match row < window.last_row {
                    true => self.through(&self.south[cell], concentrations, cell, Axis::South),
                    false => 0.0,
                };
            }
        };
        let rows = window.first_row * width..(window.last_row + 1) * width;
        exchange.east[rows.clone()]
            .par_chunks_mut(width)
            .zip(exchange.south[rows].par_chunks_mut(width))
            .enumerate()
            .for_each(set);
    }

    fn step(
        &self,
        concentrations: &[f64],
        window: Window,
        days: f64,
        exchange: &mut Exchange,
        after: &mut [f64],
        average_with: Option<&[f64]>,
    ) -> Left {
        self.set_exchange(concentrations, window, exchange);
        let width = self.flow.width;
        let (east, south) = (&exchange.east, &exchange.south);
        let step_row = |(row, after): (usize, &mut [f64])| {
            let row = window.first_row + row;
            let mut left = Left::default();
            let columns = window.first_column..=window.last_column;
            for (column, after) in columns.clone().zip(&mut after[columns]) {
                let cell = row * width + column;
                let from_west = if column > window.first_column {
                    east[cell - 1]
                } else {
                    0.0
                };
                let from_north = if row > window.first_row {
                    south[cell - width]
                } else {
                    0.0
                };
                let arriving = from_west - east[cell] + from_north - south[cell];
                if !self.flow.is_free[cell] {
                    left.to_fixed_levels += arriving;
                    continue;
                }
                let concentration = concentrations[cell];
                let to_springs = self.flow.springs[cell] * concentration;
                let to_wells = self.flow.pumped[cell] * concentration;
                left.to_springs += to_springs;
                left.to_wells += to_wells;
                let gained = arriving - to_springs - to_wells;
                if self.is_held[cell] {
                    left.from_source -= gained;
                    continue;
                }
                let stepped = concentration + gained * days / self.volumes[cell];
                *after = match average_with {
                    Some(start) => 0.5 * (start[cell] + stepped),
                    None => stepped,
                };
            }
            left
        };
        let rows = window.first_row * width..(window.last_row + 1) * width;
        let by_row: Vec<Left> = after[rows]
            .par_chunks_mut(width)
            .enumerate()
            .map(step_row)
            .collect();
        by_row.into_iter().fold(Left::default(), Left::plus)
    }

    fn decay_in_grams(&self, concentrations: &mut [f64], window: Window, kept: f64) -> f64 {
        let width = self.flow.width;
        let mut gone = 0.0;
        for row in window.first_row..=window.last_row {
            for cell in row * width + window.first_column..=row * width + window.last_column {
                if self.flow.is_free[cell] && !self.is_held[cell] {
                    gone += concentrations[cell] * (1.0 - kept) * self.volumes[cell];
                    concentrations[cell] *= kept;
                }
            }
        }
        gone
    }

    fn grams(&self, concentrations: &[f64]) -> f64 {
        let cells = concentrations.iter().zip(&self.volumes);
        let free = cells
            .zip(&self.flow.is_free)
            .filter(|(_, is_free)| **is_free);
        free.map(|((concentration, volume), _)| concentration * volume)
            .sum()
    }
}

#[derive(Clone, Copy)]
enum Axis {
    East,
    South,
}

#[derive(Clone, Copy, Default)]
struct Left {
    // grams a day
    from_source: f64,
    to_fixed_levels: f64,
    to_springs: f64,
    to_wells: f64,
}

impl Left {
    fn plus(self, other: Left) -> Left {
        Left {
            from_source: self.from_source + other.from_source,
            to_fixed_levels: self.to_fixed_levels + other.to_fixed_levels,
            to_springs: self.to_springs + other.to_springs,
            to_wells: self.to_wells + other.to_wells,
        }
    }
}

fn check(flow: &GroundwaterFlow, pollutant: &Pollutant, days: f64) -> Result<(), Error> {
    let concentrations = pollutant.concentrations;
    if concentrations.width() != flow.width || concentrations.data().len() != flow.is_free.len() {
        return Err(Error::IncompatibleRasters);
    }
    let refused = |reason: String| Err(Error::InvalidInput(reason));
    let positive = |value: f64| value.is_finite() && value > 0.0;
    let zero_or_more = |value: f64| value.is_finite() && value >= 0.0;
    if !(positive(pollutant.porosity) && pollutant.porosity <= 1.0) {
        return refused(format!(
            "the porosity is {}, not from 0 to 1",
            pollutant.porosity
        ));
    }
    if !positive(days) {
        return refused(format!(
            "a pollutant needs a time above zero, got {days} days"
        ));
    }
    if !(pollutant.retardation.is_finite() && pollutant.retardation >= 1.0) {
        return refused(format!(
            "the retardation is {}, and the least is 1",
            pollutant.retardation
        ));
    }
    let (longitudinal, transverse) = (
        pollutant.longitudinal_dispersivity,
        pollutant.transverse_dispersivity,
    );
    if !(zero_or_more(transverse) && longitudinal.is_finite() && longitudinal >= transverse) {
        return refused(format!(
            "the dispersivities are {longitudinal} m along the flow and {transverse} m across it"
        ));
    }
    if !zero_or_more(pollutant.decay_per_day) {
        return refused(format!("the decay is {} a day", pollutant.decay_per_day));
    }
    Ok(())
}

pub fn most_cell_steps(cells: f64) -> f64 {
    const STEPS_OF_THE_AREA: f64 = 1000.0;
    const OF_A_SMALL_AREA: f64 = 2e8;
    const OF_A_LARGE_AREA: f64 = 1e9;
    (STEPS_OF_THE_AREA * cells).clamp(OF_A_SMALL_AREA, OF_A_LARGE_AREA)
}

pub fn solute_transport(
    flow: &GroundwaterFlow,
    pollutant: &Pollutant,
    days: f64,
) -> Result<PollutantSpread, Error> {
    const LARGEST_BALANCE_ERROR_SHARE: f64 = 1e-3;
    const GRAMS_PER_KILOGRAM: f64 = 1000.0;
    // of the longest step that gives no concentration below zero
    const STABLE_SHARE: f64 = 0.9;
    check(flow, pollutant, days)?;
    let width = flow.width;
    let height = flow.is_free.len() / width;
    let given = pollutant.concentrations;
    let mut concentrations = vec![0.0; flow.is_free.len()];
    let mut sources_left_out = 0;
    for (cell, &value) in given.data().iter().enumerate() {
        if given.is_nodata(value) {
            continue;
        }
        if !(value.is_finite() && value >= 0.0) {
            return Err(Error::InvalidInput(format!(
                "a concentration is {value} mg/l"
            )));
        }
        if flow.is_free[cell] {
            concentrations[cell] = value;
        } else {
            sources_left_out += 1;
        }
    }
    let highest = concentrations.iter().copied().fold(0.0, f64::max);
    if highest == 0.0 {
        let has_no_cell = given.data().iter().all(|value| given.is_nodata(*value));
        let reason = if has_no_cell {
            "none of the polluted places covers the middle of a cell, they are outside the area or smaller than a cell. A point, a larger place or smaller cells can help"
        } else if sources_left_out > 0 {
            "every polluted place is in a river, a lake or ground without a groundwater level"
        } else {
            "the concentration of every polluted place is 0 mg/l"
        };
        return Err(Error::InvalidInput(reason.into()));
    }
    let most_cell_steps = most_cell_steps(flow.is_free.len() as f64);
    let ground = Ground::new(flow, pollutant);
    let trace = FOLLOWED_SHARE * highest;
    let anywhere = Window {
        first_row: 0,
        last_row: height - 1,
        first_column: 0,
        last_column: width - 1,
    };
    let mut budget = PollutantBudget {
        at_start: ground.grams(&concentrations),
        ..PollutantBudget::default()
    };
    let mut exchange = Exchange {
        east: vec![0.0; concentrations.len()],
        south: vec![0.0; concentrations.len()],
    };
    let mut halfway = concentrations.clone();
    let mut after = concentrations.clone();
    let mut window = anywhere;
    let mut elapsed = 0.0;
    let mut cell_steps = 0.0;
    while elapsed < days {
        let Some(polluted) = ground.window(&concentrations, window, trace) else {
            break;
        };
        window = polluted;
        let remaining = days - elapsed;
        let step = (STABLE_SHARE / ground.fastest_rate(window)).min(remaining);
        cell_steps += window.cells() as f64;
        let needed = cell_steps + window.cells() as f64 * (remaining / step);
        if needed > most_cell_steps {
            return Err(Error::NoSolution(format!(
                "the pollutant moves so fast that {days} days take too many steps. Larger cells, fewer days, fewer polluted places or a smaller area around them can help"
            )));
        }
        let first = ground.step(
            &concentrations,
            window,
            step,
            &mut exchange,
            &mut halfway,
            None,
        );
        let second = ground.step(
            &halfway,
            window,
            step,
            &mut exchange,
            &mut after,
            Some(&concentrations),
        );
        let left = first.plus(second);
        let grams = |grams_a_day: f64| 0.5 * step * grams_a_day;
        budget.from_source += grams(left.from_source);
        budget.to_fixed_levels += grams(left.to_fixed_levels);
        budget.to_springs += grams(left.to_springs);
        budget.to_wells += grams(left.to_wells);
        std::mem::swap(&mut concentrations, &mut after);
        if pollutant.decay_per_day > 0.0 {
            let kept = (-pollutant.decay_per_day * step).exp();
            budget.decayed += ground.decay_in_grams(&mut concentrations, window, kept);
        }
        // the last step ends a rounding error before or after the time
        elapsed = if step == remaining {
            days
        } else {
            elapsed + step
        };
    }
    budget.in_the_ground = ground.grams(&concentrations);
    let error_share = budget.error_share();
    if error_share.is_nan() || error_share > LARGEST_BALANCE_ERROR_SHARE {
        return Err(Error::NoSolution(format!(
            "the pollutant that is put in and accounted for differs by {:.3} %, so its spread is not reliable",
            100.0 * error_share
        )));
    }
    for (value, is_free) in concentrations.iter_mut().zip(&flow.is_free) {
        if !is_free {
            *value = f64::NAN;
        }
    }
    let kilograms = |grams: f64| grams / GRAMS_PER_KILOGRAM;
    Ok(PollutantSpread {
        concentration: Raster::from_vec(width, height, concentrations, flow.cell_size, f64::NAN)?,
        budget: PollutantBudget {
            at_start: kilograms(budget.at_start),
            from_source: kilograms(budget.from_source),
            to_fixed_levels: kilograms(budget.to_fixed_levels),
            to_springs: kilograms(budget.to_springs),
            to_wells: kilograms(budget.to_wells),
            decayed: kilograms(budget.decayed),
            in_the_ground: kilograms(budget.in_the_ground),
        },
        sources_left_out,
    })
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::groundwater::{Aquifer, AquiferKind, Well, groundwater};

    const CELL: f64 = 5.0;

    fn raster(width: usize, height: usize, value: impl Fn(usize, usize) -> f64) -> Raster {
        let values = (0..width * height).map(|cell| value(cell % width, cell / width));
        Raster::from_vec(width, height, values.collect(), CELL, f64::NAN).unwrap()
    }

    fn uniform_flow(width: usize, height: usize, wells: &[Well]) -> GroundwaterFlow {
        // a confined layer 10 m thick between two rivers, with water that moves 1 m a day to the east
        let length = (width - 1) as f64 * CELL;
        let top = raster(width, height, |_, _| 10.0);
        let bottom = raster(width, height, |_, _| 0.0);
        let conductivity = raster(width, height, |_, _| 25.0);
        let recharge = raster(width, height, |_, _| 0.0);
        let fixed_levels = raster(width, height, |column, _| match column {
            0 => 50.0 + 0.01 * length,
            _ if column == width - 1 => 50.0,
            _ => f64::NAN,
        });
        let aquifer = Aquifer {
            kind: AquiferKind::Confined,
            top: &top,
            bottom: &bottom,
            conductivity: &conductivity,
            recharge: &recharge,
            fixed_levels: &fixed_levels,
        };
        groundwater(&aquifer, wells, None).unwrap().flow
    }

    fn pollutant(concentrations: &Raster) -> Pollutant<'_> {
        Pollutant {
            concentrations,
            source: PollutantSource::Lasting,
            porosity: 0.25,
            longitudinal_dispersivity: 10.0,
            transverse_dispersivity: 1.0,
            retardation: 1.0,
            decay_per_day: 0.0,
        }
    }

    fn complementary_error_function(x: f64) -> f64 {
        // abramowitz and stegun 7.1.26, off by at most 1.5e-7
        if x < 0.0 {
            return 2.0 - complementary_error_function(-x);
        }
        let t = 1.0 / (1.0 + 0.327_591_1 * x);
        let factors = [
            1.061_405_429,
            -1.453_152_027,
            1.421_413_741,
            -0.284_496_736,
            0.254_829_592,
        ];
        let polynomial = factors.iter().fold(0.0, |sum, factor| (sum + factor) * t);
        polynomial * (-x * x).exp()
    }

    fn ogata_banks(distance: f64, days: f64, speed: f64, dispersion: f64, decay: f64) -> f64 {
        // ogata and banks 1961, with the decay of bear 1979
        let faster = (speed * speed + 4.0 * decay * dispersion).sqrt();
        let spread = 2.0 * (dispersion * days).sqrt();
        let term = |speed_of_term: f64, sign: f64| {
            let exponent = distance * (speed - sign * faster) / (2.0 * dispersion);
            exponent.exp()
                * complementary_error_function((distance - speed_of_term * days) / spread)
        };
        0.5 * (term(faster, 1.0) + term(-faster, -1.0))
    }

    #[test]
    fn a_lasting_source_spreads_as_ogata_and_banks_say() {
        let (width, days) = (160, 300.0);
        let flow = uniform_flow(width, 5, &[]);
        let source = raster(
            width,
            5,
            |column, _| if column == 1 { 100.0 } else { f64::NAN },
        );
        for (retardation, decay_per_day) in [(1.0, 0.0), (2.0, 0.0), (1.0, 0.004), (2.0, 0.004)] {
            let pollutant = Pollutant {
                retardation,
                decay_per_day,
                ..pollutant(&source)
            };
            let spread = solute_transport(&flow, &pollutant, days).unwrap();
            assert!(spread.budget.error_share() < 1e-6, "{:?}", spread.budget);
            let speed = 1.0 / retardation;
            for column in (5..120).step_by(5) {
                let distance = (column - 1) as f64 * CELL;
                let share = ogata_banks(distance, days, speed, 10.0 * speed, decay_per_day);
                let got = spread.concentration.get(2, column).unwrap();
                assert!(
                    (got - 100.0 * share).abs() < 1.0,
                    "retardation {retardation}, decay {decay_per_day}, {distance} m: {got} is not {}",
                    100.0 * share
                );
            }
        }
    }

    #[test]
    fn a_spill_drifts_with_the_water_and_widens_by_its_dispersivities() {
        let (width, height, days) = (121, 61, 200.0);
        let flow = uniform_flow(width, height, &[]);
        let source = raster(width, height, |column, row| {
            if (column, row) == (30, 30) {
                1000.0
            } else {
                f64::NAN
            }
        });
        let pollutant = Pollutant {
            source: PollutantSource::Once,
            ..pollutant(&source)
        };
        let spread = solute_transport(&flow, &pollutant, days).unwrap();
        let cells = spread.concentration.data().iter().enumerate();
        let polluted: Vec<(f64, f64, f64)> = cells
            .filter(|(_, value)| !value.is_nan())
            .map(|(cell, value)| {
                (
                    *value,
                    (cell % width) as f64 * CELL,
                    (cell / width) as f64 * CELL,
                )
            })
            .collect();
        let total: f64 = polluted.iter().map(|(value, ..)| value).sum();
        let mean = |of: &dyn Fn(f64, f64) -> f64| {
            polluted
                .iter()
                .map(|(value, x, y)| value * of(*x, *y))
                .sum::<f64>()
                / total
        };
        let (east, south) = (mean(&|x, _| x), mean(&|_, y| y));
        assert!((total / 1000.0 - 1.0).abs() < 1e-3, "{total}");
        assert!((east - 350.0).abs() < 1.0, "{east}");
        assert!((south - 150.0).abs() < 1e-6, "{south}");
        // the variance is twice the dispersivity times the way, 200 m
        let along = mean(&|x, _| (x - east).powi(2));
        let across = mean(&|_, y| (y - south).powi(2));
        assert!((along / 4000.0 - 1.0).abs() < 0.05, "{along}");
        assert!((across / 400.0 - 1.0).abs() < 0.05, "{across}");
        let lowest = polluted
            .iter()
            .map(|(value, ..)| *value)
            .fold(0.0, f64::min);
        assert!(lowest >= 0.0, "{lowest}");
    }

    #[test]
    fn a_well_takes_a_pollutant_out_and_the_kilograms_add_up() {
        let (width, height) = (81, 41);
        let well = Well {
            row: 20,
            column: 50,
            pumped_cubic_metres_per_day: 300.0,
        };
        let flow = uniform_flow(width, height, &[well]);
        let source = raster(width, height, |column, row| {
            if column == 20 && (15..=25).contains(&row) {
                50.0
            } else {
                f64::NAN
            }
        });
        let pollutant = Pollutant {
            source: PollutantSource::Once,
            decay_per_day: 0.001,
            ..pollutant(&source)
        };
        let budget = solute_transport(&flow, &pollutant, 1000.0).unwrap().budget;
        // 11 cells of 25 m² with 2.5 m of water and 50 g in a cubic metre
        assert!((budget.at_start - 34.375).abs() < 1e-9, "{budget:?}");
        assert!(budget.to_wells > 0.7 * budget.at_start, "{budget:?}");
        assert!(budget.decayed > 0.05 * budget.at_start, "{budget:?}");
        assert!(budget.in_the_ground < 0.02 * budget.at_start, "{budget:?}");
        assert!(budget.error_share() < 1e-6, "{budget:?}");
    }

    #[test]
    fn a_pollutant_without_a_cell_to_start_in_is_refused_with_the_reason() {
        let flow = uniform_flow(20, 5, &[]);
        for (reason, polluted_column, concentration) in [
            ("in a river", Some(0), 1.0),
            ("the middle of a cell", None, 1.0),
            ("is 0 mg/l", Some(3), 0.0),
        ] {
            let source = raster(20, 5, |column, _| match Some(column) == polluted_column {
                true => concentration,
                false => f64::NAN,
            });
            let refused = solute_transport(&flow, &pollutant(&source), 1.0).unwrap_err();
            assert!(refused.to_string().contains(reason), "{refused}");
        }
    }

    #[test]
    fn a_strong_well_thins_out_the_pollutant_in_its_cell_as_fast_as_it_pumps() {
        let (width, height, pumped) = (41, 41, 500.0);
        let well = Well {
            row: 20,
            column: 20,
            pumped_cubic_metres_per_day: pumped,
        };
        let flow = uniform_flow(width, height, &[well]);
        let source = raster(width, height, |column, row| match (column, row) {
            (20, 20) => 1000.0,
            _ => f64::NAN,
        });
        let pollutant = Pollutant {
            source: PollutantSource::Once,
            longitudinal_dispersivity: 0.0,
            transverse_dispersivity: 0.0,
            ..pollutant(&source)
        };
        // the cell has 62.5 m³ of water and clean water flows in
        let days = 0.2;
        let spread = solute_transport(&flow, &pollutant, days).unwrap();
        let share = spread.concentration.get(20, 20).unwrap() / 1000.0;
        let expected = (-pumped * days / 62.5).exp();
        assert!((share - expected).abs() < 0.04, "{share} is not {expected}");
    }

    #[test]
    fn thin_groundwater_holds_little_of_a_pollutant() {
        let (width, height) = (21, 5);
        let aquifer = Aquifer {
            kind: AquiferKind::Unconfined,
            top: &raster(width, height, |_, _| 10.0),
            bottom: &raster(width, height, |_, _| 0.0),
            conductivity: &raster(width, height, |_, _| 5.0),
            recharge: &raster(width, height, |_, _| 0.0),
            fixed_levels: &raster(width, height, |column, _| match column {
                0 | 20 => 1.5,
                _ => f64::NAN,
            }),
        };
        let flow = groundwater(&aquifer, &[], None).unwrap().flow;
        let source = raster(
            width,
            height,
            |column, _| {
                if column == 10 { 40.0 } else { f64::NAN }
            },
        );
        let budget = solute_transport(&flow, &pollutant(&source), 1.0)
            .unwrap()
            .budget;
        // 5 cells of 25 m² with 1.5 m of water in a quarter of the ground
        assert!((budget.at_start - 1.875).abs() < 1e-5, "{budget:?}");
    }

    fn oblique_flow(side: usize, degrees: f64) -> GroundwaterFlow {
        // water that moves 1 m a day, turned from the east toward the south
        let (east, south) = (degrees.to_radians().cos(), degrees.to_radians().sin());
        let top = raster(side, side, |_, _| 10.0);
        let bottom = raster(side, side, |_, _| 0.0);
        let conductivity = raster(side, side, |_, _| 25.0);
        let recharge = raster(side, side, |_, _| 0.0);
        let fixed_levels = raster(side, side, |column, row| {
            let is_edge = [column, row].iter().any(|at| *at == 0 || *at == side - 1);
            match is_edge {
                true => 50.0 - 0.01 * CELL * (east * column as f64 + south * row as f64),
                false => f64::NAN,
            }
        });
        let aquifer = Aquifer {
            kind: AquiferKind::Confined,
            top: &top,
            bottom: &bottom,
            conductivity: &conductivity,
            recharge: &recharge,
            fixed_levels: &fixed_levels,
        };
        groundwater(&aquifer, &[], None).unwrap().flow
    }

    #[test]
    fn a_spill_widens_along_the_flow_at_any_angle_to_the_cells() {
        let (side, days) = (121, 200.0);
        for (degrees, spill) in [(20.0, 35), (45.0, 35), (200.0, 85)] {
            let flow = oblique_flow(side, degrees);
            let source = raster(side, side, |column, row| {
                if (column, row) == (spill, spill) {
                    1000.0
                } else {
                    f64::NAN
                }
            });
            let pollutant = Pollutant {
                source: PollutantSource::Once,
                ..pollutant(&source)
            };
            let spread = solute_transport(&flow, &pollutant, days).unwrap();
            let (east, south) = (
                f64::to_radians(degrees).cos(),
                f64::to_radians(degrees).sin(),
            );
            let values = spread.concentration.data().iter().enumerate();
            let polluted: Vec<(f64, f64, f64)> = values
                .filter(|(_, value)| !value.is_nan())
                .map(|(cell, value)| {
                    let x = ((cell % side) as f64 - spill as f64) * CELL;
                    let y = ((cell / side) as f64 - spill as f64) * CELL;
                    (*value, east * x + south * y, east * y - south * x)
                })
                .collect();
            let total: f64 = polluted.iter().map(|(value, ..)| value).sum();
            let mean = |of: &dyn Fn(f64, f64) -> f64| {
                let weighted = polluted.iter().map(|(value, a, b)| value * of(*a, *b));
                weighted.sum::<f64>() / total
            };
            let way = mean(&|along, _| along);
            let aside = mean(&|_, across| across);
            assert!((way - 200.0).abs() < 1.0, "{degrees}: {way}");
            assert!(aside.abs() < 1.0, "{degrees}: {aside}");
            let along = mean(&|along, _| (along - way).powi(2)) / 4000.0;
            let across = mean(&|_, across| (across - aside).powi(2)) / 400.0;
            assert!((along - 1.0).abs() < 0.05, "{degrees}: {along}");
            // cells of 5 m add 0.15 m to the dispersivity across the flow, which is 1 m
            assert!((across - 1.0).abs() < 0.2, "{degrees}: {across}");
        }
    }

    #[test]
    fn a_spill_at_the_edge_of_the_area_stays_in_the_ground() {
        let (width, height) = (121, 41);
        let flow = uniform_flow(width, height, &[]);
        let spread_from = |spill: usize| {
            let source = raster(width, height, |column, row| {
                if (column, row) == (30, spill) {
                    1000.0
                } else {
                    f64::NAN
                }
            });
            let pollutant = Pollutant {
                source: PollutantSource::Once,
                ..pollutant(&source)
            };
            solute_transport(&flow, &pollutant, 100.0).unwrap()
        };
        let (north, south) = (spread_from(0), spread_from(height - 1));
        for spread in [&north, &south] {
            let PollutantBudget {
                at_start,
                in_the_ground,
                ..
            } = spread.budget;
            assert!((in_the_ground / at_start - 1.0).abs() < 1e-3);
        }
        for row in 0..height {
            for column in 1..width - 1 {
                let one = north.concentration.get(row, column).unwrap();
                let other = south.concentration.get(height - 1 - row, column).unwrap();
                assert!((one - other).abs() < 1e-6, "{one} is not {other}");
            }
        }
    }

    #[test]
    fn a_polluted_place_in_a_river_is_counted_as_left_out() {
        let flow = uniform_flow(20, 5, &[]);
        let source = raster(20, 5, |column, _| if column < 3 { 1.0 } else { f64::NAN });
        let spread = solute_transport(&flow, &pollutant(&source), 1.0).unwrap();
        assert_eq!(spread.sources_left_out, 5);
        for (column, has_value) in [(0, false), (1, true), (18, true), (19, false)] {
            let concentration = spread.concentration.get(2, column).unwrap();
            assert_eq!(concentration.is_finite(), has_value, "column {column}");
        }
    }

    #[test]
    fn a_time_with_too_many_steps_is_refused_with_the_ways_out() {
        let flow = uniform_flow(40, 5, &[]);
        let source = raster(40, 5, |column, _| if column == 1 { 1.0 } else { f64::NAN });
        let refused = solute_transport(&flow, &pollutant(&source), 1e9).unwrap_err();
        let refused = refused.to_string();
        for way_out in ["Larger cells", "smaller area", "fewer polluted places"] {
            assert!(refused.contains(way_out), "{refused}");
        }
        assert!(!refused.contains("fit"), "{refused}");
    }

    #[test]
    fn a_spring_takes_the_pollutant_out_with_its_water() {
        let (width, height) = (31, 5);
        let top = raster(width, height, |_, _| 10.0);
        let fixed_levels = raster(width, height, |column, _| match column {
            0 | 30 => 9.0,
            _ => f64::NAN,
        });
        let aquifer = Aquifer {
            kind: AquiferKind::Unconfined,
            top: &top,
            bottom: &raster(width, height, |_, _| 0.0),
            conductivity: &raster(width, height, |_, _| 0.5),
            recharge: &raster(width, height, |_, _| 0.02),
            fixed_levels: &fixed_levels,
        };
        let water = groundwater(&aquifer, &[], None).unwrap();
        assert_eq!(water.level.get(2, 15), Some(10.0));
        // level ground in the middle, where all rain comes out again and nothing flows aside
        let source = raster(
            width,
            height,
            |column, _| {
                if column == 15 { 10.0 } else { f64::NAN }
            },
        );
        let pollutant = Pollutant {
            source: PollutantSource::Once,
            ..pollutant(&source)
        };
        let budget = solute_transport(&water.flow, &pollutant, 50.0)
            .unwrap()
            .budget;
        // 20 mm a day thin out 2.5 m of water
        let left = (-0.02f64 / 2.5 * 50.0).exp();
        for (kilograms, share) in [
            (budget.in_the_ground, left),
            (budget.to_springs, 1.0 - left),
        ] {
            let got = kilograms / budget.at_start;
            assert!((got - share).abs() < 0.02, "{got} is not {share}");
        }
    }
}
