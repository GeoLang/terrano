//! Terrano — Raster algebra and terrain analysis engine.
//!
//! Grid-based raster operations including map algebra, hillshade, slope, aspect,
//! and hydrological analysis.

mod algebra;
mod band_math;
mod banded;
mod basin;
mod best_areas;
mod blocked_crossings;
mod carve_lines;
mod cog;
mod contour;
mod curvature;
mod despeckle;
mod drainage;
mod error;
mod flood;
mod focal;
mod forest_fragmentation;
mod fuel_models;
mod gdaldem;
mod geomorphon;
mod geotiff;
pub mod grib;
mod groundwater;
mod height_above_drainage;
mod heights_from_contours;
mod horizon;
mod hydrology;
mod landslide_rain;
mod least_cost;
mod ls_factor;
mod multigrid;
mod pairwise_weights;
mod patches;
mod plant_water_use;
mod polygonize;
mod raise_walls;
mod raster;
mod rasterize;
mod runoff;
mod series;
mod smooth_terrain;
mod solar;
mod solar_period;
mod solute_transport;
mod storm_runoff;
mod streams;
mod suitability;
mod summed_area;
mod tasseled_cap;
mod terrain;
mod terrain_position;
mod timeseries;
mod two_groups;
mod valley_flatness;
mod viewshed;
mod water_hollows;
mod watershed;
mod wetness_index;
mod wildfire;
mod zonal;

pub use algebra::{BinaryOp, UnaryOp, reclassify};
pub use band_math::BandMath;
pub use banded::BandedRaster;
pub use basin::{
    Basin, BasinRelief, HEIGHT_CURVE_POINTS, NearestStream, StreamSearch, basin_above,
    basin_relief, nearest_stream,
};
pub use best_areas::{AreaGoal, BestArea, BestAreas, best_areas};
pub use blocked_crossings::{BlockedCrossing, CrossingSearch, blocked_crossings};
pub use carve_lines::{GridPoint, LineToCarve, carve_lines};
pub use cog::{
    CogParams, CogReader, CogTile, Compression, EncodedTile, MaskedBands, Overview, Predictor,
    RangeRead, cog_tile_order, encoded_mask_tile, encoded_tile, extract_tile, generate_overviews,
    typed_tile_bytes, write_cog, write_cog_bands, write_cog_encoded_tiles, write_cog_tiles,
};
pub use contour::{ContourLine, ContourVertex, contours, fill_sinks};
pub use curvature::{
    fitted_profile_curvature, fitted_tangential_curvature, profile_curvature, tangential_curvature,
};
pub use despeckle::{DespeckleFilter, despeckle};
pub use drainage::{breach_depressions, multiple_flow_accumulation};
pub use error::Error;
pub use flood::flood_depth;
pub use focal::{FocalStat, Neighborhood, focal_stats};
pub use forest_fragmentation::{ForestFragment, NO_FOREST, forest_fragmentation};
pub use fuel_models::fuel_model_codes;
pub use gdaldem::{NO_SHADE, SlopeUnit, gdaldem_aspect, gdaldem_hillshade, gdaldem_slope};
pub use geomorphon::{Landform, geomorphon};
pub use geotiff::{
    SampleGrid, TypedBand, read_geotiff, read_geotiff_bands, write_geotiff, write_geotiff_bands,
};
pub use geotiff_reader::{
    CogLevel, Complex, GT_RASTER_TYPE_KEY, GeoKey, GeoKeyDirectory, GeoKeyValue, GeoTiffMetadata,
    Georeferencing, Nodata, RASTER_PIXEL_IS_AREA, RpcCoefficients, Sample, SampleFormat,
};
pub use groundwater::{
    Aquifer, AquiferKind, CellCounts, Groundwater, GroundwaterFlow, PumpingTime, WaterBudget, Well,
    groundwater,
};
pub use height_above_drainage::height_above_drainage;
pub use heights_from_contours::{GridPlace, HeightLine, SpotHeight, heights_from_contours};
pub use horizon::{Horizon, PointOnTerrain, SunPath};
pub use hydrology::{flow_accumulation, flow_direction};
pub use landslide_rain::{HillsideSoil, SlopeStability, SlopeState, landslide_rain};
pub use least_cost::{GridCell, LeastCosts, cumulative_cost, walking_time};
pub use ls_factor::ls_factor;
pub use pairwise_weights::{MOST_COMPARED, PairwiseWeights, pairwise_weights};
pub use patches::{
    ClassDiversity, Connectedness, NO_PATCH, Patch, PatchLabels, PatchStatistics, label_patches,
    measure_patches,
};
pub use plant_water_use::{
    DayAndLatitude, DayOfWeather, hargreaves_evapotranspiration, vapour_pressure_of_mean_humidity,
};
pub use polygonize::{RegionPolygon, polygonize};
pub use raise_walls::{Crest, Wall, raise_walls};
pub use raster::Raster;
pub use rasterize::rasterize;
pub use runoff::{Runoff, Storm, estimated_runoff_cell_steps, runoff};
pub use series::{
    Departure, FEWEST_VALUES_BEFORE, FEWEST_VALUES_OF_A_TREND, Season, SeasonLimits, SeriesTrend,
    TrendTest, departure_of, season_of,
};
pub use smooth_terrain::{SMOOTH_TERRAIN_REACH_CELLS, smooth_terrain};
pub use solar::{
    CellOnEarth, ClearSky, DailySun, GroundOffset, SunOnSlopes, SunPosition, daily_sun,
    sun_on_slopes,
};
pub use solar_period::{MOST_SUNS_OF_A_PERIOD, solar_energy_of_period};
pub use solute_transport::{
    Pollutant, PollutantBudget, PollutantSource, PollutantSpread, most_cell_steps, solute_transport,
};
pub use storm_runoff::{curve_number_runoff_mm, kirpich_minutes, watershed_lag_minutes};
pub use streams::{StreamNetwork, StreamPiece, StreamSize, flow_path, path_length, stream_basins};
pub use suitability::{Criterion, RuledOutValues, Scoring, check_criteria, suitability};
pub use summed_area::{CellBlock, WindowReach};
pub use tasseled_cap::{TASSELED_CAP_BANDS, TasseledCap, TasseledCapSensor, tasseled_cap};
pub use terrain::{
    CellSpacing, aspect, aspect_with_spacing, hillshade, hillshade_with_spacing, slope,
    slope_with_spacing,
};
pub use terrain_position::{
    LargestDeviation, SlopePosition, height_percentile, largest_deviation, slope_position,
};
pub use timeseries::{GapFill, GapFilled};
pub use two_groups::{
    FEWEST_CELLS_OF_A_PEAK, GroupOfValues, Histogram, NoWaterFound, TwoGroups, WaterAndLand,
};
pub use valley_flatness::valley_flatness;
pub use viewshed::{VIEWSHED_HIDDEN, VIEWSHED_VISIBLE, viewshed};
pub use water_hollows::{HeightGap, WaterHollow, WaterHollows, height_gaps, water_hollows};
pub use watershed::{stream_order, watershed};
pub use wetness_index::wetness_index;
pub use wildfire::{
    ClassFuel, FireSpread, FireWeather, FuelMoisture, check_class_fuels, fire_arrival_minutes,
    fire_spread,
};
pub use zonal::{ZoneStats, zonal_stats};
