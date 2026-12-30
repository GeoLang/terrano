use std::collections::{HashMap, HashSet};

use crate::fuel_models::{FuelModel, fuel_model};
use crate::least_cost::{CostSearch, Move, Offset};
use crate::terrain::gradient;
use crate::{CellSpacing, Error, GridCell, LeastCosts, Raster};

#[derive(Debug, Clone, Copy, PartialEq)]
pub struct FuelMoisture {
    // shares of the dry weight, for dead fuel up to 6, 25 and 76 mm thick
    pub dead: [f64; 3],
    pub living_grass: f64,
    pub living_shrubs: f64,
}

#[derive(Debug, Clone, Copy, PartialEq)]
pub struct FireWeather {
    // 10 m above open ground
    pub wind_metres_per_second: f64,
    // clockwise from north
    pub wind_from_degrees: f64,
    pub moisture: FuelMoisture,
}

#[derive(Debug, Clone, Copy, PartialEq)]
pub struct ClassFuel {
    pub class: f64,
    pub fuel_model: f64,
    // of the wind at 10 m, worked out from the depth of the fuel on open ground when it is none
    pub share_of_wind_at_flames: Option<f64>,
}

pub fn check_class_fuels(fuels: &[ClassFuel]) -> Result<(), Error> {
    let mut classes = HashSet::new();
    for &ClassFuel {
        class,
        fuel_model: code,
        share_of_wind_at_flames: share,
    } in fuels
    {
        if !classes.insert(class.to_bits()) {
            return Err(Error::InvalidInput(format!(
                "class {class} is in the table twice"
            )));
        }
        if fuel_model(code).is_none() {
            return Err(Error::InvalidInput(format!(
                "class {class} has the fuel model {code}, which is none of the 53"
            )));
        }
        if let Some(share) = share
            && !(share.is_finite() && share > 0.0)
        {
            return Err(Error::InvalidInput(format!(
                "the share of the wind at the flames of class {class} is {share}, and it has to be above 0"
            )));
        }
    }
    Ok(())
}

impl FireWeather {
    pub fn check(&self) -> Result<(), Error> {
        let FuelMoisture {
            dead: [thin, middle, thick],
            living_grass,
            living_shrubs,
        } = self.moisture;
        let positive = [
            ("moisture of thin dead fuel", thin),
            ("moisture of middle dead fuel", middle),
            ("moisture of thick dead fuel", thick),
            ("moisture of living grass", living_grass),
            ("moisture of living shrubs", living_shrubs),
        ];
        for (name, value) in positive {
            if !(value.is_finite() && value > 0.0) {
                return Err(Error::InvalidInput(format!(
                    "the {name} is {value}, and it has to be above 0"
                )));
            }
        }
        let wind = self.wind_metres_per_second;
        if !(wind.is_finite() && wind >= 0.0) {
            return Err(Error::InvalidInput(format!(
                "the wind speed is {wind}, and it has to be at least 0"
            )));
        }
        if !self.wind_from_degrees.is_finite() {
            return Err(Error::InvalidInput(format!(
                "the wind direction is {}",
                self.wind_from_degrees
            )));
        }
        Ok(())
    }
}

#[derive(Debug, Clone)]
#[non_exhaustive]
pub struct FireSpread {
    // where the fire is fastest, and 0 where the fuel is too wet
    pub metres_per_minute: Raster,
    // clockwise from north, without a value where the fire is as fast in every direction
    pub heading_degrees: Raster,
    // of the ellipse a fire grows to, with its start in a focus
    pub eccentricity: Raster,
}

// of dry wood
const POUNDS_PER_CUBIC_FOOT: f64 = 32.0;

struct Particles {
    surface_to_volume: f64,
    load: f64,
    moisture: f64,
}

struct Category {
    particles: Vec<Particles>,
    // of the surface of all particles
    share_of_surface: Vec<f64>,
    surface: f64,
}

impl Category {
    fn new(particles: Vec<Particles>) -> Category {
        let surfaces: Vec<f64> = particles
            .iter()
            .map(|of| of.surface_to_volume * of.load / POUNDS_PER_CUBIC_FOOT)
            .collect();
        let surface: f64 = surfaces.iter().sum();
        Category {
            share_of_surface: surfaces.iter().map(|of| of / surface).collect(),
            particles,
            surface,
        }
    }

    fn mean(&self, value: impl Fn(&Particles) -> f64) -> f64 {
        let shares = self.share_of_surface.iter();
        shares
            .zip(&self.particles)
            .map(|(share, of)| share * value(of))
            .sum()
    }

    fn net_load(&self) -> f64 {
        // particles of one size class share a weight, page 15 of albini 1976, int-gtr-30
        const MINERAL_CONTENT: f64 = 0.0555;
        const SIZE_CLASSES: [f64; 5] = [1200.0, 192.0, 96.0, 48.0, 16.0];
        let size_class = |of: &Particles| {
            let mut limits = SIZE_CLASSES.iter();
            limits.position(|limit| of.surface_to_volume >= *limit)
        };
        let weight = |of: &Particles| match size_class(of) {
            None => 0.0,
            class => self.mean(|other| f64::from(u8::from(size_class(other) == class))),
        };
        self.particles
            .iter()
            .map(|of| weight(of) * of.load * (1.0 - MINERAL_CONTENT))
            .sum()
    }

    fn load_that_heats(&self, falloff: f64, value: impl Fn(&Particles) -> f64) -> f64 {
        self.particles
            .iter()
            .map(|of| value(of) * of.load * (-falloff / of.surface_to_volume).exp())
            .sum()
    }
}

fn mean_of_both(dead: &Category, living: &Category, value: impl Fn(&Particles) -> f64) -> f64 {
    let surface = dead.surface + living.surface;
    [dead, living]
        .map(|category| category.surface / surface * category.mean(&value))
        .iter()
        .sum()
}

fn moisture_damping(moisture: f64, extinction: f64) -> f64 {
    // a mean of equal moistures can be one float below them
    const ROUNDING: f64 = 1e-12;
    if moisture >= extinction * (1.0 - ROUNDING) {
        return 0.0;
    }
    let ratio = moisture / extinction;
    1.0 - 2.59 * ratio + 5.11 * ratio.powi(2) - 3.52 * ratio.powi(3)
}

const FEET_PER_METRE: f64 = 1.0 / 0.3048;
const FEET_PER_MINUTE_OF_A_METRE_PER_SECOND: f64 = 60.0 * FEET_PER_METRE;

struct FuelBed {
    dead: Category,
    living: Category,
    // of both, per foot
    surface_to_volume: f64,
    // pounds per cubic foot
    bulk_density: f64,
    packing: f64,
    // of the packing with the fastest reaction
    relative_packing: f64,
}

impl FuelBed {
    fn of(model: &FuelModel, moisture: &FuelMoisture) -> FuelBed {
        let [thin, middle, thick, grass, shrubs] = model.loads;
        let [thin_surface, grass_surface, shrub_surface] = model.fine_surface_to_volume;
        let cured_grass = match model.grass_cures {
            true => grass * (1.33 - 1.11 * moisture.living_grass).clamp(0.0, 1.0),
            false => 0.0,
        };
        let category = |particles: &[(f64, f64, f64)]| {
            let with_load = particles.iter().filter(|(_, load, _)| *load > 0.0);
            let particles = with_load.map(|&(surface_to_volume, load, moisture)| Particles {
                surface_to_volume,
                load,
                moisture,
            });
            Category::new(particles.collect())
        };
        let dead = category(&[
            (thin_surface, thin, moisture.dead[0]),
            (109.0, middle, moisture.dead[1]),
            (30.0, thick, moisture.dead[2]),
            (grass_surface, cured_grass, moisture.dead[0]),
        ]);
        let living = category(&[
            (grass_surface, grass - cured_grass, moisture.living_grass),
            (shrub_surface, shrubs, moisture.living_shrubs),
        ]);
        let load: f64 = model.loads.iter().sum();
        let bulk_density = load / model.depth_feet;
        let packing = bulk_density / POUNDS_PER_CUBIC_FOOT;
        let surface_to_volume = mean_of_both(&dead, &living, |of| of.surface_to_volume);
        FuelBed {
            dead,
            living,
            surface_to_volume,
            bulk_density,
            packing,
            relative_packing: packing / (3.348 * surface_to_volume.powf(-0.8189)),
        }
    }
}

#[derive(Debug)]
struct FuelBehaviour {
    // british thermal units per square foot and minute, and the other fields are in feet and minutes too
    reaction_intensity: f64,
    still_rate_per_intensity: f64,
    wind_factor: f64,
    slope_coefficient: f64,
    wind_coefficient: f64,
    wind_exponent: f64,
}

fn share_of_wind_over_open_fuel(depth_feet: f64) -> f64 {
    // equation 1 of andrews 2012, rmrs-gtr-266, is for wind 20 feet above the fuel
    const WIND_AT_10_METRES_OVER_WIND_AT_20_FEET: f64 = 1.15;
    let profile = ((20.0 + 0.36 * depth_feet) / (0.13 * depth_feet)).ln();
    1.83 / profile / WIND_AT_10_METRES_OVER_WIND_AT_20_FEET
}

impl FuelBehaviour {
    fn of(
        model: &FuelModel,
        share_of_wind_at_flames: Option<f64>,
        weather: &FireWeather,
    ) -> FuelBehaviour {
        // rothermel 1972, int-115, with the changes of albini 1976, int-gtr-30, both in table 6 of rmrs-gtr-371
        let FuelBed {
            dead,
            living,
            surface_to_volume,
            bulk_density,
            packing,
            relative_packing,
        } = FuelBed::of(model, &weather.moisture);

        let extinction = model.dead_moisture_of_extinction;
        let mut burning_load =
            dead.net_load() * moisture_damping(dead.mean(|of| of.moisture), extinction);
        if living.surface > 0.0 {
            let fine_dead = dead.load_that_heats(138.0, |_| 1.0);
            let fine_moisture = dead.load_that_heats(138.0, |of| of.moisture) / fine_dead;
            let dead_to_living = fine_dead / living.load_that_heats(500.0, |_| 1.0);
            let living_extinction =
                (2.9 * dead_to_living * (1.0 - fine_moisture / extinction) - 0.226).max(extinction);
            burning_load += living.net_load()
                * moisture_damping(living.mean(|of| of.moisture), living_extinction);
        }

        const SILICA_FREE_MINERAL_CONTENT: f64 = 0.01;
        let mineral_damping = 0.174 * SILICA_FREE_MINERAL_CONTENT.powf(-0.19);
        let fastest_reaction = {
            let power = surface_to_volume.powf(1.5);
            power / (495.0 + 0.0594 * power)
        };
        let exponent = 133.0 * surface_to_volume.powf(-0.7913);
        let reaction = fastest_reaction
            * relative_packing.powf(exponent)
            * (exponent * (1.0 - relative_packing)).exp();
        let reaction_intensity = reaction * burning_load * model.heat_content * mineral_damping;
        let propagating_share = ((0.792 + 0.681 * surface_to_volume.sqrt()) * (packing + 0.1))
            .exp()
            / (192.0 + 0.2595 * surface_to_volume);
        let heat_to_ignite = mean_of_both(&dead, &living, |of| {
            (-138.0 / of.surface_to_volume).exp() * (250.0 + 1116.0 * of.moisture)
        });

        let wind_exponent = 0.02526 * surface_to_volume.powf(0.54);
        let wind_coefficient = 7.47
            * (-0.133 * surface_to_volume.powf(0.55)).exp()
            * relative_packing.powf(-0.715 * (-3.59e-4 * surface_to_volume).exp());
        let share_of_wind = share_of_wind_at_flames
            .unwrap_or_else(|| share_of_wind_over_open_fuel(model.depth_feet));
        let wind =
            weather.wind_metres_per_second * share_of_wind * FEET_PER_MINUTE_OF_A_METRE_PER_SECOND;
        FuelBehaviour {
            reaction_intensity,
            still_rate_per_intensity: propagating_share / (bulk_density * heat_to_ignite),
            wind_factor: wind_coefficient * wind.powf(wind_exponent),
            slope_coefficient: 5.275 * packing.powf(-0.3),
            wind_coefficient,
            wind_exponent,
        }
    }

    fn still_rate(&self) -> f64 {
        self.reaction_intensity * self.still_rate_per_intensity
    }

    fn effective_wind(&self, factor: f64) -> f64 {
        (factor / self.wind_coefficient).powf(1.0 / self.wind_exponent)
            / FEET_PER_MINUTE_OF_A_METRE_PER_SECOND
    }
}

const LONGEST_FIRE: f64 = 8.0;

fn length_to_width(effective_wind: f64) -> f64 {
    // equation 13 of finney 1998, rmrs-rp-4
    let ratio =
        0.936 * (0.2566 * effective_wind).exp() + 0.461 * (-0.1548 * effective_wind).exp() - 0.397;
    ratio.clamp(1.0, LONGEST_FIRE)
}

fn eccentricity_of(length_to_width: f64) -> f64 {
    (1.0 - length_to_width.powi(-2)).sqrt()
}

pub fn fire_spread(
    dem: &Raster,
    classes: &Raster,
    fuels: &[ClassFuel],
    spacing: CellSpacing,
    weather: &FireWeather,
) -> Result<FireSpread, Error> {
    weather.check()?;
    check_class_fuels(fuels)?;
    let (width, height) = (dem.width(), dem.height());
    if (width, height) != (classes.width(), classes.height()) {
        return Err(Error::IncompatibleRasters);
    }
    let empty = || Raster::new(width, height, dem.cell_size, f64::NAN);
    let mut spread = FireSpread {
        metres_per_minute: empty(),
        heading_degrees: empty(),
        eccentricity: empty(),
    };
    let (wind_from_east, wind_from_north) = weather.wind_from_degrees.to_radians().sin_cos();
    let behaviours: HashMap<u64, FuelBehaviour> = fuels
        .iter()
        .map(|fuel| {
            let model = fuel_model(fuel.fuel_model).expect("the fuels are checked");
            let share = fuel.share_of_wind_at_flames;
            let behaviour = FuelBehaviour::of(&model, share, weather);
            (fuel.class.to_bits(), behaviour)
        })
        .collect();
    for row in 1..height.saturating_sub(1) {
        for column in 1..width.saturating_sub(1) {
            let index = row * width + column;
            let class = classes.data()[index];
            let (rise_east, rise_south) = gradient(dem, spacing, row, column);
            let has_slope = rise_east.is_finite() && rise_south.is_finite();
            let has_no_ground = dem.is_nodata(dem.data()[index]) || !has_slope;
            if has_no_ground || classes.is_nodata(class) {
                continue;
            }
            let Some(fuel) = behaviours.get(&class.to_bits()) else {
                continue;
            };
            let steepness = rise_east.hypot(rise_south);
            // the slope factor grows with the square of the steepness
            let slope_pull = fuel.slope_coefficient * steepness;
            let east = slope_pull * rise_east - fuel.wind_factor * wind_from_east;
            let north = -slope_pull * rise_south - fuel.wind_factor * wind_from_north;
            let factor = east.hypot(north);
            let rate = fuel.still_rate() * (1.0 + factor) / FEET_PER_METRE;
            spread.metres_per_minute.set(row, column, rate);
            if rate > 0.0 {
                let ratio = length_to_width(fuel.effective_wind(factor));
                let eccentricity = eccentricity_of(ratio);
                spread.eccentricity.set(row, column, eccentricity);
                if factor > 0.0 {
                    let heading = east.atan2(north).to_degrees().rem_euclid(360.0);
                    spread.heading_degrees.set(row, column, heading);
                }
            }
        }
    }
    Ok(spread)
}

#[derive(Clone, Copy, Default)]
struct BurningCell {
    slowness: f64,
    // in rows and columns, as the gradient
    pull: (f64, f64),
    gradient: (f64, f64),
    move_set: u16,
}

impl BurningCell {
    fn minutes_per_metre(&self, (down, right): (f64, f64)) -> f64 {
        let climb = self.gradient.0 * down + self.gradient.1 * right;
        self.slowness * (1.0 + climb * climb).sqrt() - self.pull.0 * down - self.pull.1 * right
    }
}

struct MoveSets {
    moves: Vec<Move>,
    of_heading_and_length: Vec<Vec<u16>>,
}

const HEADINGS: usize = 360;
const LENGTHS_TO_WIDTH: [f64; 8] = [1.0, 1.25, 1.5, 2.0, 3.0, 4.0, 6.0, LONGEST_FIRE];

impl MoveSets {
    fn new(raster_width: usize) -> MoveSets {
        let mut moves = Vec::new();
        let mut known: HashMap<Offset, u16> = HashMap::new();
        let mut of_heading_and_length = Vec::with_capacity(HEADINGS * LENGTHS_TO_WIDTH.len());
        for heading in 0..HEADINGS {
            let (right, up) = (heading as f64).to_radians().sin_cos();
            for ratio in LENGTHS_TO_WIDTH {
                let of_ellipse = moves_of_an_ellipse(eccentricity_of(ratio), (-up, right));
                let indices = of_ellipse.into_iter().map(|to| {
                    *known.entry(to).or_insert_with(|| {
                        moves.push(Move::new(to, raster_width));
                        (moves.len() - 1) as u16
                    })
                });
                of_heading_and_length.push(indices.collect());
            }
        }
        MoveSets {
            moves,
            of_heading_and_length,
        }
    }

    fn index_for(heading_degrees: f64, eccentricity: f64) -> u16 {
        let heading = heading_degrees.round() as usize % HEADINGS;
        let ratio = (1.0 - eccentricity * eccentricity).sqrt().recip();
        let length = LENGTHS_TO_WIDTH
            .iter()
            .position(|of_set| ratio <= *of_set)
            // the square root rounds the longest ratio up
            .unwrap_or(LENGTHS_TO_WIDTH.len() - 1);
        (heading * LENGTHS_TO_WIDTH.len() + length) as u16
    }

    fn of(&self, cell: &BurningCell) -> impl Iterator<Item = &Move> {
        let indices = &self.of_heading_and_length[usize::from(cell.move_set)];
        indices.iter().map(|index| &self.moves[usize::from(*index)])
    }
}

fn moves_of_an_ellipse(eccentricity: f64, heading: (f64, f64)) -> Vec<Offset> {
    // sixteen even moves take a fire eight times as long as wide 4.5 times the time in the worst direction
    const LONGEST_DETOUR: f64 = 0.01;
    const SIDES: [Offset; 5] = [(0, 1), (1, 0), (0, -1), (-1, 0), (0, 1)];
    let minutes = |(rows, columns): Offset| {
        let (rows, columns) = (rows as f64, columns as f64);
        rows.hypot(columns) - eccentricity * (rows * heading.0 + columns * heading.1)
    };
    let mut moves = Vec::new();
    for ends in SIDES.windows(2) {
        let mut last = ends[0];
        let mut ahead = vec![ends[1]];
        moves.push(last);
        while let Some(&next) = ahead.last() {
            let between = (last.0 + next.0, last.1 + next.1);
            if minutes(last) + minutes(next) > (1.0 + LONGEST_DETOUR) * minutes(between) {
                ahead.push(between);
                continue;
            }
            last = next;
            ahead.pop();
            if !ahead.is_empty() {
                moves.push(last);
            }
        }
    }
    moves
}

pub fn fire_arrival_minutes(
    dem: &Raster,
    spread: FireSpread,
    starts: &[GridCell],
    longest_minutes: f64,
) -> Result<LeastCosts, Error> {
    let FireSpread {
        metres_per_minute: mut rates,
        heading_degrees,
        eccentricity,
    } = spread;
    let width = dem.width();
    if [&rates, &heading_degrees, &eccentricity]
        .iter()
        .any(|raster| (raster.width(), raster.height()) != (width, dem.height()))
    {
        return Err(Error::IncompatibleRasters);
    }
    let spacing = CellSpacing {
        x: dem.cell_size,
        y: dem.cell_size,
    };
    let mut cells = vec![BurningCell::default(); rates.data().len()];
    for (index, cell) in cells.iter_mut().enumerate() {
        let rate = rates.data()[index];
        // too wet or without fuel
        if rates.is_nodata(rate) || rate <= 0.0 {
            rates.data_mut()[index] = f64::NAN;
            continue;
        }
        let (rise_east, rise_south) = gradient(dem, spacing, index / width, index % width);
        let eccentricity = eccentricity.data()[index];
        let heading = heading_degrees.data()[index];
        // a round fire has no heading
        let heading = if heading.is_nan() { 0.0 } else { heading };
        let slowness = 1.0 / (rate * (1.0 - eccentricity));
        let (right, up) = heading.to_radians().sin_cos();
        let climb = rise_east * right - rise_south * up;
        // the ellipse lies on the slope, and its heading is shorter on the map
        let pull = eccentricity * slowness / (1.0 + climb * climb).sqrt();
        *cell = BurningCell {
            slowness,
            pull: (
                pull * (climb * rise_south - up),
                pull * (climb * rise_east + right),
            ),
            gradient: (rise_south, rise_east),
            move_set: MoveSets::index_for(heading, eccentricity),
        };
    }
    drop((heading_degrees, eccentricity));
    let move_sets = MoveSets::new(width);
    let search = CostSearch {
        surface: &rates,
        starts,
        highest_cost: longest_minutes,
    };
    search.run(
        |from| move_sets.of(&cells[from]),
        |from, step| {
            let direction = step.direction();
            let per_metre: f64 = step
                .crossed_from(from)
                .map(|(cell, share)| cells[cell].minutes_per_metre(direction) * share)
                .sum();
            per_metre * step.length_in_cells * dem.cell_size
        },
    )
}

#[cfg(test)]
mod tests {
    use super::*;

    const METRES_PER_SECOND_OF_A_MILE_PER_HOUR: f64 = 0.44704;
    const FEET_PER_MINUTE_OF_A_CHAIN_PER_HOUR: f64 = 1.1;
    const SHORT_GRASS: f64 = 1.0;
    const CELL: f64 = 30.0;

    fn weather(wind_metres_per_second: f64, moisture: FuelMoisture) -> FireWeather {
        FireWeather {
            wind_metres_per_second,
            wind_from_degrees: 270.0,
            moisture,
        }
    }

    fn percent(dead: [f64; 3], living: f64) -> FuelMoisture {
        FuelMoisture {
            dead: dead.map(|percent| percent / 100.0),
            living_grass: living / 100.0,
            living_shrubs: living / 100.0,
        }
    }

    fn fuel(class: f64, fuel_model: f64) -> ClassFuel {
        ClassFuel {
            class,
            fuel_model,
            share_of_wind_at_flames: Some(1.0),
        }
    }

    fn behaviour(code: f64, wind_miles_per_hour: f64, moisture: FuelMoisture) -> FuelBehaviour {
        let wind = wind_miles_per_hour * METRES_PER_SECOND_OF_A_MILE_PER_HOUR;
        FuelBehaviour::of(
            &fuel_model(code).unwrap(),
            Some(1.0),
            &weather(wind, moisture),
        )
    }

    #[test]
    fn rates_are_those_of_the_exercises_of_rothermel_1983() {
        // pages 55 to 58 of int-gtr-143: fuel model, moistures, miles per hour, slope,
        // then chains in an hour and the reaction intensity
        let exercises = [
            (5.0, [4.0, 5.0, 5.0], 90.0, 4.0, 0.3, 19.3 / 0.75, 3142.0),
            (6.0, [8.0, 7.0, 5.0], 100.0, 2.0, 0.0, 9.8, 1796.0),
            (3.0, [10.0, 10.0, 10.0], 100.0, 0.0, 0.05, 3.8, 2585.0),
            (5.0, [3.0, 5.0, 5.0], 100.0, 0.0, 0.0, 1.3, 3211.0),
            (5.0, [3.0, 5.0, 5.0], 100.0, 5.0, 0.0, 28.0, 3211.0),
            (5.0, [3.0, 5.0, 5.0], 100.0, 10.0, 0.0, 71.5, 3211.0),
            (9.0, [3.0, 5.0, 7.0], 100.0, 0.0, 0.0, 1.1, 2899.0),
            (9.0, [3.0, 5.0, 7.0], 100.0, 5.0, 0.0, 11.9, 2899.0),
            (9.0, [3.0, 5.0, 7.0], 100.0, 10.0, 0.0, 36.5, 2899.0),
            (3.0, [2.0, 2.0, 2.0], 100.0, 3.0, 0.05, 96.6, 3825.0),
            (3.0, [5.0, 5.0, 5.0], 100.0, 3.0, 0.05, 68.8, 3059.0),
            (3.0, [10.0, 10.0, 10.0], 100.0, 3.0, 0.05, 49.1, 2585.0),
            (1.0, [3.0, 3.0, 3.0], 100.0, 0.0, 0.0, 5.3, 939.0),
        ];
        for (code, dead, living, wind, slope, chains, intensity) in exercises {
            let fuel = behaviour(code, wind, percent(dead, living));
            let slope_factor = fuel.slope_coefficient * f64::powi(slope, 2);
            let rate = fuel.still_rate() * (1.0 + fuel.wind_factor + slope_factor);
            let found = rate / FEET_PER_MINUTE_OF_A_CHAIN_PER_HOUR;
            assert!((found - chains).abs() < 0.08, "{code}: {found} {chains}");
            let of_printed = fuel.reaction_intensity / intensity;
            assert!((of_printed - 1.0).abs() < 1e-3, "{code}: {of_printed}");
        }
    }

    #[test]
    fn factors_and_curing_are_those_andrews_prints() {
        // tables 22 to 24 of rmrs-gtr-371: wind factor at 6 miles per hour, slope factor
        // at 100 percent and the wind as strong as that slope
        for (code, wind, slope, effective) in [
            (2.0, 20.5, 24.8, 6.7),
            (9.0, 12.9, 16.0, 6.8),
            (165.0, 11.1, 17.0, 8.6),
            (188.0, 9.2, 13.9, 8.0),
        ] {
            let fuel = behaviour(code, 6.0, percent([8.0; 3], 100.0));
            assert!((fuel.wind_factor - wind).abs() < 0.08, "{code}: {fuel:?}");
            let factor = fuel.slope_coefficient;
            assert!((factor - slope).abs() < 0.08, "{code}: {fuel:?}");
            let found = fuel.effective_wind(factor) / METRES_PER_SECOND_OF_A_MILE_PER_HOUR;
            assert!((found - effective).abs() < 0.08, "{code}: {found}");
        }
        // page 75: the grass of GR2 cured whole and not at all
        for (living, intensity) in [(30.0, 940.0), (120.0, 86.0)] {
            let fuel = behaviour(102.0, 6.0, percent([10.0; 3], living));
            let of_printed = fuel.reaction_intensity / intensity;
            assert!((of_printed - 1.0).abs() < 0.01, "{living}: {fuel:?}");
        }
    }

    #[test]
    fn fuel_beds_are_those_andrews_prints() {
        // table 8 of rmrs-gtr-371: fuel model, moisture of extinction, surface to volume,
        // pounds per cubic foot and relative packing
        #[rustfmt::skip]
        let printed = [
            (1.0, 0.12, 3500.0, 0.03, 0.25),
            (2.0, 0.15, 2784.0, 0.18, 1.14),
            (3.0, 0.25, 1500.0, 0.06, 0.21),
            (4.0, 0.2, 1739.0, 0.12, 0.52),
            (5.0, 0.2, 1683.0, 0.08, 0.33),
            (6.0, 0.25, 1564.0, 0.11, 0.43),
            (7.0, 0.4, 1552.0, 0.09, 0.34),
            (8.0, 0.3, 1889.0, 1.15, 5.17),
            (9.0, 0.25, 2484.0, 0.80, 4.50),
            (10.0, 0.25, 1764.0, 0.55, 2.35),
            (11.0, 0.15, 1182.0, 0.53, 1.62),
            (12.0, 0.2, 1145.0, 0.69, 2.06),
            (13.0, 0.25, 1159.0, 0.89, 2.68),
            (101.0, 0.15, 2054.0, 0.05, 0.22),
            (102.0, 0.15, 1820.0, 0.05, 0.22),
            (103.0, 0.3, 1290.0, 0.05, 0.15),
            (104.0, 0.15, 1826.0, 0.05, 0.22),
            (105.0, 0.4, 1631.0, 0.09, 0.35),
            (106.0, 0.4, 2006.0, 0.11, 0.51),
            (107.0, 0.15, 1834.0, 0.10, 0.43),
            (108.0, 0.3, 1302.0, 0.10, 0.33),
            (109.0, 0.4, 1612.0, 0.10, 0.40),
            (121.0, 0.15, 1832.0, 0.07, 0.30),
            (122.0, 0.15, 1827.0, 0.08, 0.35),
            (123.0, 0.4, 1614.0, 0.08, 0.33),
            (124.0, 0.4, 1631.0, 0.28, 1.12),
            (141.0, 0.15, 1674.0, 0.09, 0.36),
            (142.0, 0.15, 1672.0, 0.38, 1.56),
            (143.0, 0.4, 1371.0, 0.18, 0.64),
            (144.0, 0.3, 1682.0, 0.07, 0.30),
            (145.0, 0.15, 1252.0, 0.07, 0.21),
            (146.0, 0.3, 1144.0, 0.13, 0.39),
            (147.0, 0.15, 1233.0, 0.11, 0.35),
            (148.0, 0.4, 1386.0, 0.16, 0.57),
            (149.0, 0.4, 1378.0, 0.16, 0.56),
            (161.0, 0.2, 1606.0, 0.28, 1.12),
            (162.0, 0.3, 1767.0, 0.19, 0.82),
            (163.0, 0.3, 1611.0, 0.11, 0.45),
            (164.0, 0.12, 2216.0, 0.60, 3.06),
            (165.0, 0.25, 1224.0, 0.64, 2.03),
            (181.0, 0.3, 1716.0, 1.56, 6.49),
            (182.0, 0.25, 1806.0, 1.35, 5.87),
            (183.0, 0.2, 1532.0, 0.84, 3.19),
            (184.0, 0.25, 1568.0, 0.71, 2.75),
            (185.0, 0.25, 1713.0, 0.62, 2.56),
            (186.0, 0.25, 1936.0, 0.73, 3.37),
            (187.0, 0.25, 1229.0, 1.12, 3.56),
            (188.0, 0.35, 1770.0, 1.27, 5.42),
            (189.0, 0.35, 1733.0, 1.08, 4.52),
            (201.0, 0.25, 1653.0, 0.71, 2.87),
            (202.0, 0.25, 1884.0, 0.59, 2.63),
            (203.0, 0.25, 1935.0, 0.43, 1.97),
            (204.0, 0.25, 1907.0, 0.24, 1.08),
        ];
        assert_eq!(printed.len(), crate::fuel_model_codes().count());
        for (code, extinction, surface_to_volume, bulk_density, relative_packing) in printed {
            let model = fuel_model(code).unwrap();
            let bed = FuelBed::of(&model, &percent([8.0; 3], 100.0));
            // the table has 1500 for the living fuel of model 7, albini has 1550
            let rounding = if code == 7.0 { 12.0 } else { 0.6 };
            let found = bed.surface_to_volume;
            assert!(
                (found - surface_to_volume).abs() < rounding,
                "{code}: {found}"
            );
            let found = bed.bulk_density;
            assert!((found - bulk_density).abs() < 0.006, "{code}: {found}");
            let found = bed.relative_packing;
            assert!((found - relative_packing).abs() < 0.006, "{code}: {found}");
            assert_eq!(model.dead_moisture_of_extinction, extinction, "{code}");
        }
    }

    #[test]
    fn a_fire_is_as_long_as_the_equation_of_finney_and_at_most_8_times_its_width() {
        // 0.936 exp(1.283) + 0.461 exp(-0.774) - 0.397 for 5 metres a second
        let found = length_to_width(5.0);
        assert!((found - 3.1922).abs() < 1e-3, "{found}");
        assert_eq!(length_to_width(0.0), 1.0);
        assert_eq!(length_to_width(20.0), 8.0);
    }

    #[test]
    fn a_fire_heads_up_a_slope_to_any_side_and_on_cells_of_any_shape() {
        let calm = weather(0.0, DRY);
        for (east, north, degrees) in [(0.0, 0.5, 0.0), (0.0, -0.5, 180.0), (0.4, 0.4, 45.0)] {
            let site = Site::new(21, |x, y| 3000.0 + east * x - north * y);
            let spread = site.spread(&calm);
            let rate = spread.metres_per_minute.get(10, 10).unwrap();
            let heading = spread.heading_degrees.get(10, 10).unwrap();
            // 359.99 is as near to 0 as 0.01
            let turned = (heading - degrees + 180.0).rem_euclid(360.0) - 180.0;
            assert!(turned.abs() < 1e-9, "{heading}");
            let (right, up) = degrees.to_radians().sin_cos();
            let (right, up) = (right.round() as isize, up.round() as isize);
            let arrival = site.arrival(&calm, f64::INFINITY);
            let row = 10usize.strict_add_signed(-6 * up);
            let column = 10usize.strict_add_signed(6 * right);
            let minutes = arrival.costs().get(row, column).unwrap();
            let metres = 6.0 * CELL * (right as f64).hypot(up as f64);
            assert_close(minutes, metres * 1f64.hypot(east.hypot(north)) / rate);
        }

        // rises by 0.3 m a metre to the east and to the north, over cells twice as high as wide
        let spacing = CellSpacing { x: 10.0, y: 20.0 };
        let heights = (0..25).map(|index| {
            let (row, column) = (index / 5, index % 5);
            500.0 + 0.3 * (10.0 * column as f64 - 20.0 * row as f64)
        });
        let dem = Raster::from_vec(5, 5, heights.collect(), 10.0, f64::NAN).unwrap();
        let grass = Raster::from_vec(5, 5, vec![SHORT_GRASS; 25], 10.0, f64::NAN).unwrap();
        let spread = fire_spread(&dem, &grass, &[fuel(1.0, 1.0)], spacing, &calm).unwrap();
        assert_close(spread.heading_degrees.get(2, 2).unwrap(), 45.0);
    }

    #[test]
    fn a_move_takes_the_time_of_each_fuel_it_crosses() {
        const TALL_GRASS: f64 = 3.0;
        let mut site = Site::new(21, |_, _| 0.0);
        for row in 0..21 {
            for column in 11..21 {
                site.fuel_models.set(row, column, TALL_GRASS);
            }
        }
        let calm = weather(0.0, DRY);
        let spread = site.spread(&calm);
        let slow = spread.metres_per_minute.get(10, 10).unwrap();
        let fast = spread.metres_per_minute.get(10, 11).unwrap();
        assert!((fast / slow - 1.0).abs() > 0.1, "{slow} {fast}");
        let arrival = site.arrival(&calm, f64::INFINITY);
        let minutes = arrival.costs().get(10, 11).unwrap();
        assert_close(minutes, CELL / 2.0 / slow + CELL / 2.0 / fast);
    }

    #[test]
    fn classes_of_one_fuel_can_have_other_shares_of_the_wind() {
        let mut site = Site::new(5, |_, _| 0.0);
        let (in_the_open, under_trees, unlisted) = (30.0, 10.0, 80.0);
        site.fuel_models.set(2, 1, in_the_open);
        site.fuel_models.set(2, 2, under_trees);
        site.fuel_models.set(2, 3, unlisted);
        let fuels = [
            ClassFuel {
                share_of_wind_at_flames: None,
                ..fuel(in_the_open, SHORT_GRASS)
            },
            ClassFuel {
                share_of_wind_at_flames: Some(0.1),
                ..fuel(under_trees, SHORT_GRASS)
            },
        ];
        let spacing = CellSpacing { x: CELL, y: CELL };
        let spread_of = |fuels: &[ClassFuel], wind: f64| {
            let weather = weather(wind, DRY);
            fire_spread(&site.dem, &site.fuel_models, fuels, spacing, &weather)
        };
        let spread = spread_of(&fuels, 5.0).unwrap();
        let rate = |column| spread.metres_per_minute.get(2, column).unwrap();
        let with_all_the_wind = |wind| {
            let spread = spread_of(&[fuel(under_trees, SHORT_GRASS)], wind).unwrap();
            spread.metres_per_minute.get(2, 2).unwrap()
        };
        assert_close(rate(2), with_all_the_wind(0.5));
        let of_open_ground = share_of_wind_over_open_fuel(1.0);
        assert_close(rate(1), with_all_the_wind(5.0 * of_open_ground));
        assert!(rate(3).is_nan());

        for (fuels, reason) in [
            (
                vec![fuel(7.0, 1.0), fuel(7.0, 2.0)],
                "class 7 is in the table twice",
            ),
            (vec![fuel(7.0, 14.0)], "class 7 has the fuel model 14"),
            (
                vec![ClassFuel {
                    share_of_wind_at_flames: Some(0.0),
                    ..fuel(7.0, 1.0)
                }],
                "of class 7 is 0",
            ),
        ] {
            let error = spread_of(&fuels, 5.0).unwrap_err().to_string();
            assert!(error.contains(reason), "{error}");
        }
    }

    #[test]
    fn wind_at_the_flames_of_a_foot_of_open_grass_is_a_third_of_that_at_10_metres() {
        // 1.83 / ln(20.36 / 0.13) of the wind at 20 feet, which is 1 / 1.15 of that at 10 metres
        let share = share_of_wind_over_open_fuel(1.0);
        assert!((share - 0.36212 / 1.15).abs() < 1e-4, "{share}");
    }

    struct Site {
        dem: Raster,
        fuel_models: Raster,
        side: usize,
    }

    impl Site {
        fn new(side: usize, height: impl Fn(f64, f64) -> f64) -> Site {
            let heights = (0..side * side)
                .map(|index| height((index % side) as f64 * CELL, (index / side) as f64 * CELL))
                .collect();
            Site {
                dem: Raster::from_vec(side, side, heights, CELL, f64::NAN).unwrap(),
                fuel_models: Raster::from_vec(
                    side,
                    side,
                    vec![SHORT_GRASS; side * side],
                    CELL,
                    f64::NAN,
                )
                .unwrap(),
                side,
            }
        }

        fn spread(&self, weather: &FireWeather) -> FireSpread {
            let spacing = CellSpacing { x: CELL, y: CELL };
            let codes = crate::fuel_model_codes().map(f64::from);
            let fuels: Vec<ClassFuel> = codes.map(|code| fuel(code, code)).collect();
            fire_spread(&self.dem, &self.fuel_models, &fuels, spacing, weather).unwrap()
        }

        fn middle(&self) -> GridCell {
            GridCell {
                row: self.side / 2,
                column: self.side / 2,
            }
        }

        fn arrival(&self, weather: &FireWeather, longest_minutes: f64) -> LeastCosts {
            let spread = self.spread(weather);
            fire_arrival_minutes(&self.dem, spread, &[self.middle()], longest_minutes).unwrap()
        }
    }

    const DRY: FuelMoisture = FuelMoisture {
        dead: [0.05, 0.06, 0.07],
        living_grass: 0.6,
        living_shrubs: 0.9,
    };

    fn assert_close(found: f64, expected: f64) {
        assert!((found / expected - 1.0).abs() < 1e-9, "{found} {expected}");
    }

    #[test]
    fn a_fire_grows_to_the_ellipse_of_its_wind_in_every_direction() {
        let site = Site::new(81, |_, _| 100.0);
        // the longest ellipse, one of twice its width and a circle, with a heading between two axes
        for (wind, worst) in [(12.0, 0.06), (2.7, 0.03), (0.0, 0.02)] {
            let weather = FireWeather {
                wind_from_degrees: 197.0,
                ..weather(wind, DRY)
            };
            let spread = site.spread(&weather);
            let at = |raster: &Raster| raster.get(5, 5).unwrap();
            let rate = at(&spread.metres_per_minute);
            let eccentricity = at(&spread.eccentricity);
            assert_eq!(eccentricity == 0.0, wind == 0.0);
            let arrival = site.arrival(&weather, f64::INFINITY);
            let (mut sum, mut count) = (0.0, 0.0);
            for row in 1..80 {
                for column in 1..80 {
                    let (east, north) = (column as f64 - 40.0, 40.0 - row as f64);
                    if east.hypot(north) < 10.0 {
                        continue;
                    }
                    let from_heading = east.atan2(north) - 17f64.to_radians();
                    let of_ellipse =
                        rate * (1.0 - eccentricity) / (1.0 - eccentricity * from_heading.cos());
                    let minutes = east.hypot(north) * CELL / of_ellipse;
                    let late = arrival.costs().get(row, column).unwrap() / minutes - 1.0;
                    assert!(
                        (-1e-9..worst).contains(&late),
                        "{wind} {row} {column}: {late}"
                    );
                    sum += late;
                    count += 1.0;
                }
            }
            assert!(sum / count < 0.01, "{wind}: {}", sum / count);
        }
    }

    #[test]
    fn a_fire_heads_up_a_slope_and_its_way_is_that_on_the_ground() {
        // rises to the east by 0.6 m per metre
        let site = Site::new(21, |east, _| 0.6 * east);
        let calm = weather(0.0, DRY);
        let spread = site.spread(&calm);
        assert_close(spread.heading_degrees.get(10, 10).unwrap(), 90.0);
        let rate = spread.metres_per_minute.get(10, 10).unwrap();
        let eccentricity = spread.eccentricity.get(10, 10).unwrap();
        let level = Site::new(21, |_, _| 0.0).spread(&calm);
        assert!(rate > 3.0 * level.metres_per_minute.get(10, 10).unwrap());

        let ground_metres = 8.0 * CELL * 1f64.hypot(0.6);
        let arrival = site.arrival(&calm, f64::INFINITY);
        let at = |column| arrival.costs().get(10, column).unwrap();
        assert_close(at(18), ground_metres / rate);
        let down = rate * (1.0 - eccentricity) / (1.0 + eccentricity);
        assert_close(at(2), ground_metres / down);

        // wind down the slope works against it
        let downhill_wind = FireWeather {
            wind_from_degrees: 90.0,
            ..weather(20.0, DRY)
        };
        let spread = site.spread(&downhill_wind);
        assert_close(spread.heading_degrees.get(10, 10).unwrap(), 270.0);
        assert!(
            site.arrival(&calm, at(18) * 0.9)
                .costs()
                .get(10, 18)
                .unwrap()
                .is_nan()
        );
    }

    #[test]
    fn a_fire_goes_round_what_does_not_burn() {
        let mut site = Site::new(41, |_, _| 0.0);
        for row in 0..30 {
            // a river, a fuel too wet to burn and a missing height
            site.fuel_models.set(row, 30, 98.0);
        }
        site.fuel_models.set(5, 5, 104.0);
        site.dem.set(35, 5, f64::NAN);
        site.dem.set(35, 15, f64::INFINITY);
        let wet = FuelMoisture {
            dead: [0.1; 3],
            living_grass: 1.2,
            ..DRY
        };
        let weather = weather(3.0, wet);
        let arrival = site.arrival(&weather, f64::INFINITY);
        let at = |row, column| arrival.costs().get(row, column).unwrap();
        assert!(
            at(20, 30).is_nan() && at(35, 5).is_nan() && at(34, 4).is_nan() && at(34, 15).is_nan()
        );
        assert!(at(0, 20).is_nan() && at(1, 20) > 0.0);
        assert!(at(20, 35) > at(33, 35));
        let behind = GridCell {
            row: 20,
            column: 32,
        };
        let path = arrival.path_to(behind).unwrap();
        assert_eq!((path[0], path[path.len() - 1]), (site.middle(), behind));
        assert!(path.iter().any(|cell| cell.row >= 30), "{path:?}");
    }

    #[test]
    fn fuel_past_its_moisture_of_extinction_has_a_rate_of_0() {
        let mut site = Site::new(5, |_, _| 0.0);
        site.fuel_models.set(2, 3, 8.0);
        let damp = FuelMoisture {
            dead: [0.2; 3],
            ..DRY
        };
        let spread = site.spread(&weather(5.0, damp));
        assert_eq!(spread.metres_per_minute.get(2, 2), Some(0.0));
        // the mean moisture of a fuel is a float below its limit in some of these
        for code in crate::fuel_model_codes().map(f64::from) {
            let extinction = fuel_model(code).unwrap().dead_moisture_of_extinction;
            for living_grass in [0.25, 3.0] {
                let at_extinction = FuelMoisture {
                    dead: [extinction; 3],
                    living_grass,
                    living_shrubs: 3.0,
                };
                let fuel = behaviour(code, 5.0, at_extinction);
                assert_eq!(fuel.reaction_intensity, 0.0, "{code} {living_grass}");
            }
        }
        assert!(spread.heading_degrees.get(2, 2).unwrap().is_nan());
        assert!(spread.metres_per_minute.get(2, 3).unwrap() > 0.0);
        let middle = [site.middle()];
        let error = fire_arrival_minutes(&site.dem, spread, &middle, 60.0).unwrap_err();
        assert!(error.to_string().contains("row 2, column 2"), "{error}");

        let dry = weather(-1.0, DRY).check().unwrap_err().to_string();
        assert!(dry.contains("wind speed is -1"), "{dry}");
    }

    #[test]
    fn a_code_names_one_fuel_model() {
        let mut codes: Vec<u16> = crate::fuel_model_codes().collect();
        assert_eq!(codes.len(), 53);
        codes.dedup();
        assert_eq!(codes.len(), 53);
        assert!(
            codes
                .iter()
                .all(|code| fuel_model(f64::from(*code)).is_some())
        );
    }
}
