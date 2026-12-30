const POUNDS_PER_SQUARE_FOOT_OF_A_TON_PER_ACRE: f64 = 2000.0 / 43560.0;

#[derive(Debug, Clone, Copy, PartialEq)]
pub(crate) struct FuelModel {
    pub(crate) code: u16,
    // dead fuel of 1, 10 and 100 hours, living grass and living shrubs
    pub(crate) loads: [f64; 5],
    // of dead fuel of 1 hour, living grass and living shrubs, per foot
    pub(crate) fine_surface_to_volume: [f64; 3],
    pub(crate) depth_feet: f64,
    pub(crate) dead_moisture_of_extinction: f64,
    // british thermal units per pound
    pub(crate) heat_content: f64,
    pub(crate) grass_cures: bool,
}

// table 7 of albini 1976, int-gtr-30, page 92, loads in pounds per square foot
#[rustfmt::skip]
const ORIGINAL: [FuelModel; 13] = [
    FuelModel { code: 1, loads: [0.034, 0.0, 0.0, 0.0, 0.0], fine_surface_to_volume: [3500.0, 0.0, 0.0], depth_feet: 1.0, dead_moisture_of_extinction: 0.12, heat_content: 8000.0, grass_cures: false },
    FuelModel { code: 2, loads: [0.092, 0.046, 0.023, 0.023, 0.0], fine_surface_to_volume: [3000.0, 1500.0, 0.0], depth_feet: 1.0, dead_moisture_of_extinction: 0.15, heat_content: 8000.0, grass_cures: false },
    FuelModel { code: 3, loads: [0.138, 0.0, 0.0, 0.0, 0.0], fine_surface_to_volume: [1500.0, 0.0, 0.0], depth_feet: 2.5, dead_moisture_of_extinction: 0.25, heat_content: 8000.0, grass_cures: false },
    FuelModel { code: 4, loads: [0.23, 0.184, 0.092, 0.0, 0.23], fine_surface_to_volume: [2000.0, 0.0, 1500.0], depth_feet: 6.0, dead_moisture_of_extinction: 0.2, heat_content: 8000.0, grass_cures: false },
    FuelModel { code: 5, loads: [0.046, 0.023, 0.0, 0.0, 0.092], fine_surface_to_volume: [2000.0, 0.0, 1500.0], depth_feet: 2.0, dead_moisture_of_extinction: 0.2, heat_content: 8000.0, grass_cures: false },
    FuelModel { code: 6, loads: [0.069, 0.115, 0.092, 0.0, 0.0], fine_surface_to_volume: [1750.0, 0.0, 0.0], depth_feet: 2.5, dead_moisture_of_extinction: 0.25, heat_content: 8000.0, grass_cures: false },
    FuelModel { code: 7, loads: [0.052, 0.086, 0.069, 0.0, 0.017], fine_surface_to_volume: [1750.0, 0.0, 1550.0], depth_feet: 2.5, dead_moisture_of_extinction: 0.4, heat_content: 8000.0, grass_cures: false },
    FuelModel { code: 8, loads: [0.069, 0.046, 0.115, 0.0, 0.0], fine_surface_to_volume: [2000.0, 0.0, 0.0], depth_feet: 0.2, dead_moisture_of_extinction: 0.3, heat_content: 8000.0, grass_cures: false },
    FuelModel { code: 9, loads: [0.134, 0.019, 0.007, 0.0, 0.0], fine_surface_to_volume: [2500.0, 0.0, 0.0], depth_feet: 0.2, dead_moisture_of_extinction: 0.25, heat_content: 8000.0, grass_cures: false },
    FuelModel { code: 10, loads: [0.138, 0.092, 0.23, 0.0, 0.092], fine_surface_to_volume: [2000.0, 0.0, 1500.0], depth_feet: 1.0, dead_moisture_of_extinction: 0.25, heat_content: 8000.0, grass_cures: false },
    FuelModel { code: 11, loads: [0.069, 0.207, 0.253, 0.0, 0.0], fine_surface_to_volume: [1500.0, 0.0, 0.0], depth_feet: 1.0, dead_moisture_of_extinction: 0.15, heat_content: 8000.0, grass_cures: false },
    FuelModel { code: 12, loads: [0.184, 0.644, 0.759, 0.0, 0.0], fine_surface_to_volume: [1500.0, 0.0, 0.0], depth_feet: 2.3, dead_moisture_of_extinction: 0.2, heat_content: 8000.0, grass_cures: false },
    FuelModel { code: 13, loads: [0.322, 1.058, 1.288, 0.0, 0.0], fine_surface_to_volume: [1500.0, 0.0, 0.0], depth_feet: 3.0, dead_moisture_of_extinction: 0.25, heat_content: 8000.0, grass_cures: false },
];

// table 7 of scott and burgan 2005, rmrs-gtr-153, page 18, loads in tons per acre
#[rustfmt::skip]
const STANDARD: [FuelModel; 40] = [
    FuelModel { code: 101, loads: [0.1, 0.0, 0.0, 0.3, 0.0], fine_surface_to_volume: [2200.0, 2000.0, 0.0], depth_feet: 0.4, dead_moisture_of_extinction: 0.15, heat_content: 8000.0, grass_cures: true }, // GR1
    FuelModel { code: 102, loads: [0.1, 0.0, 0.0, 1.0, 0.0], fine_surface_to_volume: [2000.0, 1800.0, 0.0], depth_feet: 1.0, dead_moisture_of_extinction: 0.15, heat_content: 8000.0, grass_cures: true }, // GR2
    FuelModel { code: 103, loads: [0.1, 0.4, 0.0, 1.5, 0.0], fine_surface_to_volume: [1500.0, 1300.0, 0.0], depth_feet: 2.0, dead_moisture_of_extinction: 0.3, heat_content: 8000.0, grass_cures: true }, // GR3
    FuelModel { code: 104, loads: [0.25, 0.0, 0.0, 1.9, 0.0], fine_surface_to_volume: [2000.0, 1800.0, 0.0], depth_feet: 2.0, dead_moisture_of_extinction: 0.15, heat_content: 8000.0, grass_cures: true }, // GR4
    FuelModel { code: 105, loads: [0.4, 0.0, 0.0, 2.5, 0.0], fine_surface_to_volume: [1800.0, 1600.0, 0.0], depth_feet: 1.5, dead_moisture_of_extinction: 0.4, heat_content: 8000.0, grass_cures: true }, // GR5
    FuelModel { code: 106, loads: [0.1, 0.0, 0.0, 3.4, 0.0], fine_surface_to_volume: [2200.0, 2000.0, 0.0], depth_feet: 1.5, dead_moisture_of_extinction: 0.4, heat_content: 9000.0, grass_cures: true }, // GR6
    FuelModel { code: 107, loads: [1.0, 0.0, 0.0, 5.4, 0.0], fine_surface_to_volume: [2000.0, 1800.0, 0.0], depth_feet: 3.0, dead_moisture_of_extinction: 0.15, heat_content: 8000.0, grass_cures: true }, // GR7
    FuelModel { code: 108, loads: [0.5, 1.0, 0.0, 7.3, 0.0], fine_surface_to_volume: [1500.0, 1300.0, 0.0], depth_feet: 4.0, dead_moisture_of_extinction: 0.3, heat_content: 8000.0, grass_cures: true }, // GR8
    FuelModel { code: 109, loads: [1.0, 1.0, 0.0, 9.0, 0.0], fine_surface_to_volume: [1800.0, 1600.0, 0.0], depth_feet: 5.0, dead_moisture_of_extinction: 0.4, heat_content: 8000.0, grass_cures: true }, // GR9
    FuelModel { code: 121, loads: [0.2, 0.0, 0.0, 0.5, 0.65], fine_surface_to_volume: [2000.0, 1800.0, 1800.0], depth_feet: 0.9, dead_moisture_of_extinction: 0.15, heat_content: 8000.0, grass_cures: true }, // GS1
    FuelModel { code: 122, loads: [0.5, 0.5, 0.0, 0.6, 1.0], fine_surface_to_volume: [2000.0, 1800.0, 1800.0], depth_feet: 1.5, dead_moisture_of_extinction: 0.15, heat_content: 8000.0, grass_cures: true }, // GS2
    FuelModel { code: 123, loads: [0.3, 0.25, 0.0, 1.45, 1.25], fine_surface_to_volume: [1800.0, 1600.0, 1600.0], depth_feet: 1.8, dead_moisture_of_extinction: 0.4, heat_content: 8000.0, grass_cures: true }, // GS3
    FuelModel { code: 124, loads: [1.9, 0.3, 0.1, 3.4, 7.1], fine_surface_to_volume: [1800.0, 1600.0, 1600.0], depth_feet: 2.1, dead_moisture_of_extinction: 0.4, heat_content: 8000.0, grass_cures: true }, // GS4
    FuelModel { code: 141, loads: [0.25, 0.25, 0.0, 0.15, 1.3], fine_surface_to_volume: [2000.0, 1800.0, 1600.0], depth_feet: 1.0, dead_moisture_of_extinction: 0.15, heat_content: 8000.0, grass_cures: true }, // SH1
    FuelModel { code: 142, loads: [1.35, 2.4, 0.75, 0.0, 3.85], fine_surface_to_volume: [2000.0, 0.0, 1600.0], depth_feet: 1.0, dead_moisture_of_extinction: 0.15, heat_content: 8000.0, grass_cures: false }, // SH2
    FuelModel { code: 143, loads: [0.45, 3.0, 0.0, 0.0, 6.2], fine_surface_to_volume: [1600.0, 0.0, 1400.0], depth_feet: 2.4, dead_moisture_of_extinction: 0.4, heat_content: 8000.0, grass_cures: false }, // SH3
    FuelModel { code: 144, loads: [0.85, 1.15, 0.2, 0.0, 2.55], fine_surface_to_volume: [2000.0, 0.0, 1600.0], depth_feet: 3.0, dead_moisture_of_extinction: 0.3, heat_content: 8000.0, grass_cures: false }, // SH4
    FuelModel { code: 145, loads: [3.6, 2.1, 0.0, 0.0, 2.9], fine_surface_to_volume: [750.0, 0.0, 1600.0], depth_feet: 6.0, dead_moisture_of_extinction: 0.15, heat_content: 8000.0, grass_cures: false }, // SH5
    FuelModel { code: 146, loads: [2.9, 1.45, 0.0, 0.0, 1.4], fine_surface_to_volume: [750.0, 0.0, 1600.0], depth_feet: 2.0, dead_moisture_of_extinction: 0.3, heat_content: 8000.0, grass_cures: false }, // SH6
    FuelModel { code: 147, loads: [3.5, 5.3, 2.2, 0.0, 3.4], fine_surface_to_volume: [750.0, 0.0, 1600.0], depth_feet: 6.0, dead_moisture_of_extinction: 0.15, heat_content: 8000.0, grass_cures: false }, // SH7
    FuelModel { code: 148, loads: [2.05, 3.4, 0.85, 0.0, 4.35], fine_surface_to_volume: [750.0, 0.0, 1600.0], depth_feet: 3.0, dead_moisture_of_extinction: 0.4, heat_content: 8000.0, grass_cures: false }, // SH8
    FuelModel { code: 149, loads: [4.5, 2.45, 0.0, 1.55, 7.0], fine_surface_to_volume: [750.0, 1800.0, 1500.0], depth_feet: 4.4, dead_moisture_of_extinction: 0.4, heat_content: 8000.0, grass_cures: true }, // SH9
    FuelModel { code: 161, loads: [0.2, 0.9, 1.5, 0.2, 0.9], fine_surface_to_volume: [2000.0, 1800.0, 1600.0], depth_feet: 0.6, dead_moisture_of_extinction: 0.2, heat_content: 8000.0, grass_cures: true }, // TU1
    FuelModel { code: 162, loads: [0.95, 1.8, 1.25, 0.0, 0.2], fine_surface_to_volume: [2000.0, 0.0, 1600.0], depth_feet: 1.0, dead_moisture_of_extinction: 0.3, heat_content: 8000.0, grass_cures: false }, // TU2
    FuelModel { code: 163, loads: [1.1, 0.15, 0.25, 0.65, 1.1], fine_surface_to_volume: [1800.0, 1600.0, 1400.0], depth_feet: 1.3, dead_moisture_of_extinction: 0.3, heat_content: 8000.0, grass_cures: true }, // TU3
    FuelModel { code: 164, loads: [4.5, 0.0, 0.0, 0.0, 2.0], fine_surface_to_volume: [2300.0, 0.0, 2000.0], depth_feet: 0.5, dead_moisture_of_extinction: 0.12, heat_content: 8000.0, grass_cures: false }, // TU4
    FuelModel { code: 165, loads: [4.0, 4.0, 3.0, 0.0, 3.0], fine_surface_to_volume: [1500.0, 0.0, 750.0], depth_feet: 1.0, dead_moisture_of_extinction: 0.25, heat_content: 8000.0, grass_cures: false }, // TU5
    FuelModel { code: 181, loads: [1.0, 2.2, 3.6, 0.0, 0.0], fine_surface_to_volume: [2000.0, 0.0, 0.0], depth_feet: 0.2, dead_moisture_of_extinction: 0.3, heat_content: 8000.0, grass_cures: false }, // TL1
    FuelModel { code: 182, loads: [1.4, 2.3, 2.2, 0.0, 0.0], fine_surface_to_volume: [2000.0, 0.0, 0.0], depth_feet: 0.2, dead_moisture_of_extinction: 0.25, heat_content: 8000.0, grass_cures: false }, // TL2
    FuelModel { code: 183, loads: [0.5, 2.2, 2.8, 0.0, 0.0], fine_surface_to_volume: [2000.0, 0.0, 0.0], depth_feet: 0.3, dead_moisture_of_extinction: 0.2, heat_content: 8000.0, grass_cures: false }, // TL3
    FuelModel { code: 184, loads: [0.5, 1.5, 4.2, 0.0, 0.0], fine_surface_to_volume: [2000.0, 0.0, 0.0], depth_feet: 0.4, dead_moisture_of_extinction: 0.25, heat_content: 8000.0, grass_cures: false }, // TL4
    FuelModel { code: 185, loads: [1.15, 2.5, 4.4, 0.0, 0.0], fine_surface_to_volume: [2000.0, 0.0, 0.0], depth_feet: 0.6, dead_moisture_of_extinction: 0.25, heat_content: 8000.0, grass_cures: false }, // TL5
    FuelModel { code: 186, loads: [2.4, 1.2, 1.2, 0.0, 0.0], fine_surface_to_volume: [2000.0, 0.0, 0.0], depth_feet: 0.3, dead_moisture_of_extinction: 0.25, heat_content: 8000.0, grass_cures: false }, // TL6
    FuelModel { code: 187, loads: [0.3, 1.4, 8.1, 0.0, 0.0], fine_surface_to_volume: [2000.0, 0.0, 0.0], depth_feet: 0.4, dead_moisture_of_extinction: 0.25, heat_content: 8000.0, grass_cures: false }, // TL7
    FuelModel { code: 188, loads: [5.8, 1.4, 1.1, 0.0, 0.0], fine_surface_to_volume: [1800.0, 0.0, 0.0], depth_feet: 0.3, dead_moisture_of_extinction: 0.35, heat_content: 8000.0, grass_cures: false }, // TL8
    FuelModel { code: 189, loads: [6.65, 3.3, 4.15, 0.0, 0.0], fine_surface_to_volume: [1800.0, 0.0, 0.0], depth_feet: 0.6, dead_moisture_of_extinction: 0.35, heat_content: 8000.0, grass_cures: false }, // TL9
    FuelModel { code: 201, loads: [1.5, 3.0, 11.0, 0.0, 0.0], fine_surface_to_volume: [2000.0, 0.0, 0.0], depth_feet: 1.0, dead_moisture_of_extinction: 0.25, heat_content: 8000.0, grass_cures: false }, // SB1
    FuelModel { code: 202, loads: [4.5, 4.25, 4.0, 0.0, 0.0], fine_surface_to_volume: [2000.0, 0.0, 0.0], depth_feet: 1.0, dead_moisture_of_extinction: 0.25, heat_content: 8000.0, grass_cures: false }, // SB2
    FuelModel { code: 203, loads: [5.5, 2.75, 3.0, 0.0, 0.0], fine_surface_to_volume: [2000.0, 0.0, 0.0], depth_feet: 1.2, dead_moisture_of_extinction: 0.25, heat_content: 8000.0, grass_cures: false }, // SB3
    FuelModel { code: 204, loads: [5.25, 3.5, 5.25, 0.0, 0.0], fine_surface_to_volume: [2000.0, 0.0, 0.0], depth_feet: 2.7, dead_moisture_of_extinction: 0.25, heat_content: 8000.0, grass_cures: false }, // SB4
];

pub(crate) fn fuel_model(code: f64) -> Option<FuelModel> {
    let has_code = |model: &&FuelModel| f64::from(model.code) == code;
    if let Some(model) = ORIGINAL.iter().find(has_code) {
        return Some(*model);
    }
    let model = STANDARD.iter().find(has_code)?;
    // the loads of ORIGINAL are in pounds per square foot too
    Some(FuelModel {
        loads: model
            .loads
            .map(|load| load * POUNDS_PER_SQUARE_FOOT_OF_A_TON_PER_ACRE),
        ..*model
    })
}

pub fn fuel_model_codes() -> impl Iterator<Item = u16> {
    ORIGINAL.iter().chain(&STANDARD).map(|model| model.code)
}
