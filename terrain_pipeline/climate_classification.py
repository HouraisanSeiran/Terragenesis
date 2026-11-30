"""Monthly terrestrial climate diagnostics, independently implementing Beck (2023).

Table 1: https://www.nature.com/articles/s41597-023-02549-6/tables/1
No author implementation is copied. Input precipitation is monthly total mm,
temperature is monthly mean degrees C, and month 0 is January. X east/Z south.
"""
from __future__ import annotations

import numpy as np

VERSION = "beck2023-table1-terrestrial-1"
MONTH_DAYS = np.array([31, 28, 31, 30, 31, 30, 31, 31, 30, 31, 30, 31], dtype=np.float64)
KG_CODES = (
    "Af", "Am", "Aw", "BWh", "BWk", "BSh", "BSk", "Csa", "Csb", "Csc",
    "Cwa", "Cwb", "Cwc", "Cfa", "Cfb", "Cfc", "Dsa", "Dsb", "Dsc", "Dsd",
    "Dwa", "Dwb", "Dwc", "Dwd", "Dfa", "Dfb", "Dfc", "Dfd", "ET", "EF",
)
KG_CODE_TO_ID = {code: index + 1 for index, code in enumerate(KG_CODES)}
OCEAN_ID = 0
NODATA_ID = 65535
POTENTIAL_BIOMES = {
    0: "ocean", 1: "tropical_rainforest", 2: "tropical_seasonal_woodland",
    3: "savanna_and_seasonal_grassland", 4: "arid_sparse_vegetation",
    5: "steppe_and_semi_desert", 6: "summer_dry_scrub_and_woodland",
    7: "warm_humid_seasonal_forest", 8: "cool_maritime_woodland_and_meadow",
    9: "cold_temperate_mixed_forest", 10: "boreal_woodland",
    11: "tundra_low_vegetation", 12: "potential_ice_and_periglacial_rock",
    NODATA_ID: "unknown",
}


def _monthly_inputs(temperature, precipitation, latitude_deg):
    temperature = np.asarray(temperature, dtype=np.float64)
    precipitation = np.asarray(precipitation, dtype=np.float64)
    if temperature.ndim < 1 or temperature.shape[0] != 12 or precipitation.shape != temperature.shape:
        raise ValueError("matching twelve-month temperature and precipitation arrays required")
    try:
        latitude = np.broadcast_to(np.asarray(latitude_deg, dtype=np.float64), temperature.shape[1:])
    except ValueError as error:
        raise ValueError("latitude must broadcast to the spatial shape") from error
    if np.any(np.isfinite(precipitation) & (precipitation < 0.0)):
        raise ValueError("precipitation cannot be negative")
    if np.any(np.isfinite(latitude) & (np.abs(latitude) > 90.0)):
        raise ValueError("latitude outside [-90,90] degrees")
    valid = np.isfinite(temperature).all(axis=0) & np.isfinite(precipitation).all(axis=0) & np.isfinite(latitude)
    return temperature, precipitation, latitude, valid


def _seasonal(values, summer_first):
    """Return warm/cold April–September or October–March six-month halves."""
    first = values[3:9]
    second = np.concatenate((values[9:], values[:3]), axis=0)
    summer = np.where(summer_first[None, ...], first, second)
    winter = np.where(summer_first[None, ...], second, first)
    return summer, winter


def _day_length_hours(latitude_deg):
    centers = np.cumsum(MONTH_DAYS) - MONTH_DAYS / 2.0
    declination = np.deg2rad(23.44) * np.sin(2.0 * np.pi * (centers - 80.0) / 365.0)
    shape = (12,) + (1,) * np.ndim(latitude_deg)
    latitude_rad = np.deg2rad(latitude_deg)
    cosine = -np.tan(latitude_rad)[None, ...] * np.tan(declination.reshape(shape))
    return 24.0 / np.pi * np.arccos(np.clip(cosine, -1.0, 1.0))


def _thornthwaite_pet(temperature, latitude):
    """Temperature-only potential ET; never withdraws actual soil water."""
    positive = np.maximum(temperature, 0.0)
    heat_index = np.sum((positive / 5.0) ** 1.514, axis=0)
    exponent = 6.75e-7 * heat_index ** 3 - 7.71e-5 * heat_index ** 2 + 0.01792 * heat_index + 0.49239
    ratio = np.divide(10.0 * positive, heat_index, out=np.zeros_like(positive), where=heat_index > 0.0)
    shape = (12,) + (1,) * latitude.ndim
    return 16.0 * (MONTH_DAYS.reshape(shape) / 30.0) * (_day_length_hours(latitude) / 12.0) * ratio ** exponent


def classify_climate(monthly_temperature_c, monthly_precipitation_mm, latitude_deg, *, ocean_mask=None, valid_mask=None):
    """Classify all 30 KG classes and retain continuous terrestrial diagnostics.

    Equal-temperature half-year ties use the geographical hemisphere (NH at the
    equator). Summer-dry takes precedence if both s and w criteria are true;
    this explicit tie policy resolves the overlapping Table 1 tests. Ocean=0,
    unknown=65535, land IDs 1..30 follow KG_CODES and never depend on occurrence.
    """
    temperature, precipitation, latitude, valid = _monthly_inputs(
        monthly_temperature_c, monthly_precipitation_mm, latitude_deg)
    shape = temperature.shape[1:]
    ocean = np.zeros(shape, dtype=bool) if ocean_mask is None else np.broadcast_to(np.asarray(ocean_mask, dtype=bool), shape)
    if valid_mask is not None:
        valid &= np.broadcast_to(np.asarray(valid_mask, dtype=bool), shape)
    land = valid & ~ocean
    # Missing cells remain missing in diagnostics; safe placeholders are local
    # arithmetic only and are never exposed as plausible classification input.
    temp = np.where(np.isfinite(temperature), temperature, 0.0)
    rain = np.where(np.isfinite(precipitation), precipitation, 0.0)
    mean = temp.mean(axis=0)
    cold = temp.min(axis=0)
    hot = temp.max(axis=0)
    annual_rain = rain.sum(axis=0)
    dry = rain.min(axis=0)
    first_warmth = temp[3:9].mean(axis=0)
    second_warmth = np.concatenate((temp[9:], temp[:3]), axis=0).mean(axis=0)
    summer_first = (first_warmth > second_warmth) | ((first_warmth == second_warmth) & (latitude >= 0.0))
    summer_rain, winter_rain = _seasonal(rain, summer_first)
    summer_total = summer_rain.sum(axis=0)
    winter_total = winter_rain.sum(axis=0)
    summer_fraction = np.divide(summer_total, annual_rain, out=np.full(shape, np.nan), where=annual_rain > 0.0)
    # Exactly 70% belongs to the intermediate branch, as Table 1 says >70%.
    summer_dominated = (annual_rain > 0.0) & (summer_total > 0.7 * annual_rain)
    winter_dominated = (annual_rain > 0.0) & (winter_total > 0.7 * annual_rain)
    threshold = 2.0 * mean + np.where(winter_dominated, 0.0, np.where(summer_dominated, 28.0, 14.0))
    arid = annual_rain < 10.0 * threshold
    desert = annual_rain < 5.0 * threshold
    dry_summer = (summer_rain.min(axis=0) < 40.0) & (summer_rain.min(axis=0) < winter_rain.max(axis=0) / 3.0)
    dry_winter = winter_rain.min(axis=0) < summer_rain.max(axis=0) / 10.0
    season = np.where(dry_summer, "s", np.where(dry_winter, "w", "f"))
    warm_count = np.sum(temp > 10.0, axis=0)
    subtype = np.where(hot >= 22.0, "a", np.where(warm_count >= 4, "b", np.where(cold < -38.0, "d", "c")))
    code = np.full(shape, "", dtype="<U3")
    code = np.where(arid, np.char.add(np.where(desert, "BW", "BS"), np.where(mean >= 18.0, "h", "k")), code)
    tropical = ~arid & (cold >= 18.0)
    code = np.where(tropical, np.where(dry >= 60.0, "Af", np.where(dry >= 100.0 - annual_rain / 25.0, "Am", "Aw")), code)
    temperate = ~arid & (hot > 10.0) & (cold > 0.0) & (cold < 18.0)
    continental = ~arid & (hot > 10.0) & (cold <= 0.0)
    code = np.where(temperate, np.char.add(np.char.add("C", season), np.where(subtype == "d", "c", subtype)), code)
    code = np.where(continental, np.char.add(np.char.add("D", season), subtype), code)
    code = np.where(~arid & (hot <= 10.0), np.where(hot > 0.0, "ET", "EF"), code)
    ids = np.full(shape, NODATA_ID, dtype=np.uint16)
    biome = np.full(shape, NODATA_ID, dtype=np.uint16)
    for name, identifier in KG_CODE_TO_ID.items():
        mask = land & (code == name)
        ids[mask] = identifier
        if name == "Af":
            potential = 1
        elif name == "Am":
            potential = 2
        elif name == "Aw":
            potential = 3
        elif name.startswith("BW"):
            potential = 4
        elif name.startswith("BS"):
            potential = 5
        elif name.startswith("Cs"):
            potential = 6
        elif name.startswith("C") and name.endswith("a"):
            potential = 7
        elif name.startswith("C"):
            potential = 8
        elif name.startswith("D"):
            potential = 9 if name[-1] in "ab" else 10
        else:
            potential = 11 if name == "ET" else 12
        biome[mask] = potential
    ids[ocean & valid] = OCEAN_ID
    biome[ocean & valid] = 0
    code = np.where(land, code, np.where(ocean & valid, "Oc", "NA"))
    pet = _thornthwaite_pet(temp, np.where(np.isfinite(latitude), latitude, 0.0))
    annual_pet = pet.sum(axis=0)
    dryness = np.divide(annual_pet, annual_rain, out=np.full(shape, np.inf), where=annual_rain > 0.0)
    dryness = np.where((annual_pet == 0.0) & (annual_rain == 0.0), np.nan, dryness)
    # Separate units; these are distances to rule surfaces, not uncertainty.
    margin_c = np.minimum.reduce((np.abs(cold - 18.0), np.abs(cold), np.abs(hot - 10.0), np.abs(hot), np.abs(hot - 22.0), np.abs(cold + 38.0), np.abs(mean - 18.0)))
    margin_mm = np.minimum.reduce((np.abs(annual_rain - 10.0 * threshold), np.abs(annual_rain - 5.0 * threshold), np.abs(dry - 60.0), np.abs(dry - (100.0 - annual_rain / 25.0)), np.abs(summer_rain.min(axis=0) - 40.0), np.abs(summer_rain.min(axis=0) - winter_rain.max(axis=0) / 3.0), np.abs(winter_rain.min(axis=0) - summer_rain.max(axis=0) / 10.0)))
    arrays = {
        "koppen_geiger_id": ids, "koppen_geiger_code": code,
        "potential_biome_id": biome,
        "annual_temperature_c": np.sum(temp * MONTH_DAYS.reshape((12,) + (1,) * len(shape)), axis=0) / 365.0,
        "classification_mean_temperature_c": mean,
        "precipitation_mm_yr": annual_rain, "temperature_amplitude_c": hot - cold,
        "coldest_month_temperature_c": cold, "warmest_month_temperature_c": hot,
        "wettest_month": np.argmax(rain, axis=0).astype(np.uint8) + 1,
        "driest_month": np.argmin(rain, axis=0).astype(np.uint8) + 1,
        "coldest_month": np.argmin(temp, axis=0).astype(np.uint8) + 1,
        "warmest_month": np.argmax(temp, axis=0).astype(np.uint8) + 1,
        "koppen_summer_april_september": summer_first,
        "koppen_summer_rain_fraction": summer_fraction,
        "koppen_aridity_threshold_mm_yr": 10.0 * threshold,
        "monthly_pet_mm": pet, "PET_mm": annual_pet,
        "dryness_index": dryness,
        "water_deficit_mm_yr": np.maximum(pet - rain, 0.0).sum(axis=0),
        "freezing_month_count": np.sum(temp <= 0.0, axis=0).astype(np.uint8),
        "threshold_margin_c": margin_c, "threshold_margin_mm": margin_mm,
        "threshold_sensitive_mask": (margin_c <= 0.5) | (margin_mm <= 10.0),
        "valid_mask": valid, "land_classification_mask": land,
    }
    for name, value in list(arrays.items()):
        if name in {"koppen_geiger_id", "koppen_geiger_code", "potential_biome_id", "valid_mask", "land_classification_mask"}:
            continue
        mask = land[None, ...] if value.ndim == len(shape) + 1 else land
        if value.dtype.kind == "f":
            arrays[name] = np.where(mask, value, np.nan)
        elif value.dtype.kind in "ui":
            arrays[name] = np.where(mask, value, 0).astype(value.dtype)
        else:
            arrays[name] = mask & value
    return {"arrays": arrays, "metadata": {
        "version": VERSION, "rules_source": "Beck et al. 2023 Table 1, DOI 10.1038/s41597-023-02549-6",
        "code_to_id": {"Oc": OCEAN_ID, **KG_CODE_TO_ID, "NA": NODATA_ID},
        "potential_biomes": POTENTIAL_BIOMES,
        "koppen_season_definition": "warmer six-month mean of April-September and October-March; equal means use hemisphere, equator NH",
        "rule_priority": "B before A/C/D/E; summer-dry before winter-dry if both true",
        "classification_temperature_statistic": "arithmetic mean of twelve monthly means",
        "physical_annual_temperature_statistic": "noleap365 day-weighted mean",
        "aridity_rule": "Pthreshold=2*MAT+(0 if winter rain>70%, 28 if summer rain>70%, else 14); B if MAP<10*Pthreshold",
        "pet_method": "Thornthwaite 1948 temperature-only, monthly-midpoint astronomical day length; no actual ET withdrawal",
        "pet_limitations": "empirical temperature-only potential demand; no humidity/radiation/wind calibration; not FAO-56 Penman-Monteith",
        "dryness_index_definition": "annual PET / annual precipitation; positive PET and zero rain=+inf; both zero=NaN",
        "threshold_margin_definition": "minimum absolute distance to listed rule surfaces, separate C and mm; may include inactive surfaces, not observational confidence",
        "land_cover_semantics": "potential biome only; realized land cover must come from the ecological process inventory",
    }}


def monsoon_diagnostics(monthly_precipitation_mm, monthly_wind_x_m_s, monthly_wind_z_m_s, latitude_deg, *, min_wind_speed_m_s=1.0, reversal_angle_threshold_deg=120.0, valid_mask=None):
    """Five-month rainfall domain and independent vector wind reversal tests."""
    rain = np.asarray(monthly_precipitation_mm, dtype=np.float64)
    wind_x = np.asarray(monthly_wind_x_m_s, dtype=np.float64)
    wind_z = np.asarray(monthly_wind_z_m_s, dtype=np.float64)
    if rain.ndim < 1 or rain.shape[0] != 12 or wind_x.shape != rain.shape or wind_z.shape != rain.shape:
        raise ValueError("matching twelve-month rainfall and wind arrays required")
    if min_wind_speed_m_s <= 0.0 or not 0.0 <= reversal_angle_threshold_deg <= 180.0:
        raise ValueError("positive reliable wind speed and angle in [0,180] required")
    if np.any(np.isfinite(rain) & (rain < 0.0)):
        raise ValueError("precipitation cannot be negative")
    latitude = np.broadcast_to(np.asarray(latitude_deg, dtype=np.float64), rain.shape[1:])
    valid = np.isfinite(rain).all(axis=0) & np.isfinite(latitude)
    wind_valid = np.isfinite(wind_x).all(axis=0) & np.isfinite(wind_z).all(axis=0) & np.isfinite(latitude)
    if np.any(np.isfinite(latitude) & (np.abs(latitude) > 90.0)):
        raise ValueError("latitude outside [-90,90]")
    if valid_mask is not None:
        valid &= np.broadcast_to(np.asarray(valid_mask, dtype=bool), latitude.shape)
        wind_valid &= np.broadcast_to(np.asarray(valid_mask, dtype=bool), latitude.shape)
    summer_indices = np.array([4, 5, 6, 7, 8])
    winter_indices = np.array([10, 11, 0, 1, 2])
    north = latitude >= 0.0
    annual = rain.sum(axis=0)
    north_summer = rain[summer_indices].sum(axis=0)
    north_winter = rain[winter_indices].sum(axis=0)
    summer_total = np.where(north, north_summer, north_winter)
    winter_total = np.where(north, north_winter, north_summer)
    summer_days = np.where(north, MONTH_DAYS[summer_indices].sum(), MONTH_DAYS[winter_indices].sum())
    winter_days = np.where(north, MONTH_DAYS[winter_indices].sum(), MONTH_DAYS[summer_indices].sum())
    difference = summer_total / summer_days - winter_total / winter_days
    fraction = np.divide(summer_total, annual, out=np.full(latitude.shape, np.nan), where=annual > 0.0)
    rainfall_mask = valid & (difference > 2.0) & (fraction > 0.55)
    seasonal_wind = []
    for component in (wind_x, wind_z):
        first = np.sum(component[summer_indices] * MONTH_DAYS[summer_indices].reshape((5,) + (1,) * latitude.ndim), axis=0) / MONTH_DAYS[summer_indices].sum()
        second = np.sum(component[winter_indices] * MONTH_DAYS[winter_indices].reshape((5,) + (1,) * latitude.ndim), axis=0) / MONTH_DAYS[winter_indices].sum()
        seasonal_wind.append((np.where(north, first, second), np.where(north, second, first)))
    summer_x, winter_x = seasonal_wind[0]
    summer_z, winter_z = seasonal_wind[1]
    summer_speed = np.hypot(summer_x, summer_z)
    winter_speed = np.hypot(winter_x, winter_z)
    speed_slack = 16.0 * np.finfo(np.float64).eps * max(1.0, min_wind_speed_m_s)
    reliable = wind_valid & (summer_speed >= min_wind_speed_m_s - speed_slack) & (winter_speed >= min_wind_speed_m_s - speed_slack)
    denominator = summer_speed * winter_speed
    cosine = np.divide(summer_x * winter_x + summer_z * winter_z, denominator, out=np.ones(latitude.shape), where=denominator > 0.0)
    angle = np.where(reliable, np.rad2deg(np.arccos(np.clip(cosine, -1.0, 1.0))), np.nan)
    angle_slack = 16.0 * np.finfo(np.float64).eps * max(1.0, reversal_angle_threshold_deg)
    reversal = reliable & (angle >= reversal_angle_threshold_deg - angle_slack)
    # A descriptive wet-season interval, independent of domain/reversal tests.
    # Longest circular run above annual mean daily rain; first start wins ties.
    day_shape = (12,) + (1,) * latitude.ndim
    wet = rain / MONTH_DAYS.reshape(day_shape) > annual[None, ...] / 365.0
    longest = np.zeros(latitude.shape, dtype=np.uint8)
    onset = np.zeros(latitude.shape, dtype=np.uint8)
    cessation = np.zeros(latitude.shape, dtype=np.uint8)
    for start in range(12):
        active = wet[start] & ~wet[(start - 1) % 12]
        length = np.zeros(latitude.shape, dtype=np.uint8)
        for step in range(12):
            active &= wet[(start + step) % 12]
            length += active.astype(np.uint8)
        replace = valid & (length > longest)
        longest = np.where(replace, length, longest).astype(np.uint8)
        onset = np.where(replace, start + 1, onset).astype(np.uint8)
        cessation = np.where(replace, ((start + length.astype(np.int16) - 1) % 12) + 1, cessation).astype(np.uint8)
    arrays = {
        "rainfall_monsoon_mask": rainfall_mask, "wind_reversal_mask": reversal,
        "coupled_monsoon_mask": rainfall_mask & reversal,
        "rainfall_monsoon_valid_mask": valid,
        "wind_data_valid_mask": wind_valid,
        "wind_reversal_valid_mask": reliable,
        "summer_rain_fraction": np.where(valid, fraction, np.nan),
        "summer_winter_rain_rate_difference_mm_day": np.where(valid, difference, np.nan),
        "reversal_angle_deg": angle,
        "summer_mean_wind_x_m_s": np.where(wind_valid, summer_x, np.nan),
        "summer_mean_wind_z_m_s": np.where(wind_valid, summer_z, np.nan),
        "winter_mean_wind_x_m_s": np.where(wind_valid, winter_x, np.nan),
        "winter_mean_wind_z_m_s": np.where(wind_valid, winter_z, np.nan),
        "summer_mean_wind_speed_m_s": np.where(wind_valid, summer_speed, np.nan),
        "winter_mean_wind_speed_m_s": np.where(wind_valid, winter_speed, np.nan),
        "wet_season_start_month": onset,
        "wet_season_end_month": cessation,
        "wet_season_month_count": longest,
    }
    return {"arrays": arrays, "metadata": {
        "monsoon_season_definition": "NH summer MJJAS, winter NDJFM; SH exchanged; noleap365; seasonal wind vectors day-weighted",
        "rainfall_definition": "Hsu, Li and Wang 2011 section 2: summer-winter rate>2 mm/day and summer/annual rain>0.55",
        "wind_definition": "engineering test, not a universal literature criterion",
        "minimum_wind_speed_m_s": min_wind_speed_m_s,
        "reversal_angle_threshold_deg": reversal_angle_threshold_deg,
        "wind_threshold_roundoff_policy": "16 float64 eps times max(1, threshold), solely for vector norm/acos equality roundoff",
        "zero_rain_policy": "fraction NaN and rainfall domain false",
        "calm_wind_policy": "angle NaN and wind_reversal_valid_mask false",
        "wet_season_interval_definition": "longest circular run with monthly daily rain above annual daily mean; ties first January-order start; no wet run or invalid=0",
        "vector_convention": "flow-to X east, Z south; means of components, never means of bearings",
    }}
# --- potential biomes from monthly climate and explicit terrain ---------------
# Declared engineering rules, not an observational calibration.  Biome ids stay
# the POTENTIAL_BIOMES constants above: no new id is invented, and no population,
# carbon stock, biodiversity or river discharge is produced here.

BIOME_TERRAIN_VERSION = "biome-climate-terrain-rules-1"

BIOME_OVERRIDE_NONE = 0
BIOME_OVERRIDE_OCEAN = 1
BIOME_OVERRIDE_POLAR_ICE_TEMPERATURE = 2
BIOME_OVERRIDE_ALPINE_ICE_ELEVATION = 3
BIOME_OVERRIDE_ALPINE_TUNDRA_ELEVATION = 4
BIOME_OVERRIDE_BARE_ROCK_MATERIAL = 5
BIOME_OVERRIDE_WATER_EVIDENCE_WETLAND = 6
BIOME_OVERRIDE_MISSING = 7
BIOME_OVERRIDE_POLAR_TUNDRA_TEMPERATURE = 8
BIOME_OVERRIDE_CODES = {
    BIOME_OVERRIDE_NONE: "climate_rules_only",
    BIOME_OVERRIDE_OCEAN: "ocean",
    BIOME_OVERRIDE_POLAR_ICE_TEMPERATURE: "polar_ice_temperature",
    BIOME_OVERRIDE_ALPINE_ICE_ELEVATION: "alpine_ice_elevation",
    BIOME_OVERRIDE_ALPINE_TUNDRA_ELEVATION: "alpine_tundra_elevation",
    BIOME_OVERRIDE_BARE_ROCK_MATERIAL: "bare_rock_material",
    BIOME_OVERRIDE_WATER_EVIDENCE_WETLAND: "water_evidence_wetland",
    BIOME_OVERRIDE_MISSING: "missing_input",
    BIOME_OVERRIDE_POLAR_TUNDRA_TEMPERATURE: "polar_tundra_temperature",
}

# Rule surfaces.  Every number is a declared threshold chosen for a coarse
# world map; none of them is fitted to observations.
BIOME_RULE_THRESHOLDS = {
    "polar_ice_warmest_month_c": 0.0,
    "alpine_tundra_warmest_month_c": 10.0,
    "alpine_ice_elevation_m": 4800.0,
    "alpine_treeline_elevation_m": 3600.0,
    "arid_annual_precipitation_mm": 250.0,
    "semi_arid_annual_precipitation_mm": 500.0,
    "tropical_coldest_month_c": 18.0,
    "tropical_rainforest_driest_month_mm": 60.0,
    "dry_month_precipitation_mm": 30.0,
    "dry_season_month_count": 3,
    "warm_mean_annual_temperature_c": 12.0,
    "cool_mean_annual_temperature_c": 6.0,
    "cold_temperate_mean_annual_temperature_c": 3.0,
    "mediterranean_warm_quarter_rain_fraction": 0.7,
}
BIOME_BARE_ROCK_ID = 4
BIOME_WETLAND_MIN_SOIL_MOISTURE_MM = 150.0
BIOME_WETLAND_MAX_SLOPE_DEG = 2.0
BIOME_WETLAND_MIN_SOIL_CAPACITY_MM = 300.0
BIOME_WETLAND_INFILTRATION_FRACTION = 0.9375
BIOME_WETLAND_ET_FRACTION = 1.0

# Declared hydrology parameters per stable biome id, for a later finite soil
# bucket.  ``infiltration_fraction`` and ``quickflow_fraction`` are an exact
# partition of incoming rain (they sum to one in binary), so nothing is left
# unaccounted; ``et_fraction`` scales atmosphere-supplied potential ET and never
# withdraws water by itself.  Ids 0 and 65535 are placeholders that must not be
# consumed: hydrology arrays are NaN outside land.
BIOME_HYDROLOGY_PARAMETERS = {
    0: {"soil_capacity_mm": 0.0, "infiltration_fraction": 0.0, "quickflow_fraction": 1.0, "et_fraction": 0.0},
    1: {"soil_capacity_mm": 260.0, "infiltration_fraction": 0.8125, "quickflow_fraction": 0.1875, "et_fraction": 1.0},
    2: {"soil_capacity_mm": 210.0, "infiltration_fraction": 0.75, "quickflow_fraction": 0.25, "et_fraction": 0.9375},
    3: {"soil_capacity_mm": 150.0, "infiltration_fraction": 0.625, "quickflow_fraction": 0.375, "et_fraction": 0.875},
    4: {"soil_capacity_mm": 30.0, "infiltration_fraction": 0.25, "quickflow_fraction": 0.75, "et_fraction": 0.4375},
    5: {"soil_capacity_mm": 80.0, "infiltration_fraction": 0.4375, "quickflow_fraction": 0.5625, "et_fraction": 0.6875},
    6: {"soil_capacity_mm": 120.0, "infiltration_fraction": 0.5625, "quickflow_fraction": 0.4375, "et_fraction": 0.8125},
    7: {"soil_capacity_mm": 220.0, "infiltration_fraction": 0.8125, "quickflow_fraction": 0.1875, "et_fraction": 0.9375},
    8: {"soil_capacity_mm": 200.0, "infiltration_fraction": 0.75, "quickflow_fraction": 0.25, "et_fraction": 0.8125},
    9: {"soil_capacity_mm": 180.0, "infiltration_fraction": 0.6875, "quickflow_fraction": 0.3125, "et_fraction": 0.6875},
    10: {"soil_capacity_mm": 120.0, "infiltration_fraction": 0.5625, "quickflow_fraction": 0.4375, "et_fraction": 0.5},
    11: {"soil_capacity_mm": 60.0, "infiltration_fraction": 0.375, "quickflow_fraction": 0.625, "et_fraction": 0.375},
    12: {"soil_capacity_mm": 10.0, "infiltration_fraction": 0.125, "quickflow_fraction": 0.875, "et_fraction": 0.125},
    NODATA_ID: {"soil_capacity_mm": 0.0, "infiltration_fraction": 0.0, "quickflow_fraction": 1.0, "et_fraction": 0.0},
}
BIOME_HYDROLOGY_FIELDS = ("soil_capacity_mm", "infiltration_fraction", "quickflow_fraction", "et_fraction")


def biome_hydrology_parameters(biome_id):
    """Copy of the declared hydrology parameters of one stable biome id."""
    identifier = int(biome_id)
    if identifier not in BIOME_HYDROLOGY_PARAMETERS:
        raise ValueError(f"unknown biome id {biome_id}")
    return dict(BIOME_HYDROLOGY_PARAMETERS[identifier])


def _terrain_slope_deg(elevation_m, spacing_m):
    """Central-difference surface slope in degrees; edges use one-sided stencils.

    Missing elevations are filled with zero only to obtain the finite difference;
    the slope of a missing cell itself stays NaN.  This is a coarse diagnostic,
    not a valley-wall or cliff resolver.
    """
    if elevation_m.ndim > 2:
        raise ValueError("elevation must be a two-dimensional grid")
    filled = np.where(np.isfinite(elevation_m), elevation_m, 0.0)
    if elevation_m.ndim == 0:
        return np.zeros((), dtype=np.float64)
    # A one-cell axis has no difference to take and stays flat, so a single cell
    # or a one-row strip is a legitimate (if uninformative) input.
    gradients = []
    for axis in range(elevation_m.ndim):
        if elevation_m.shape[axis] < 2:
            gradients.append(np.zeros(filled.shape, dtype=np.float64))
        else:
            gradients.append(np.gradient(filled, spacing_m, axis=axis))
    if len(gradients) == 1:
        return np.degrees(np.arctan(np.abs(gradients[0])))
    gradient_z, gradient_x = gradients[0], gradients[1]
    return np.degrees(np.arctan(np.hypot(gradient_x, gradient_z)))


def biome_from_climate_and_terrain(monthly_temperature_c, monthly_precipitation_mm, elevation_m, spacing_m, *, ocean_mask=None, valid_mask=None, slope_deg=None, soil_moisture_mm=None, bare_rock_mask=None, growing_season_pet_mm=None):
    """Potential biome plus declared hydrology parameters from climate and terrain.

    The twelve-month temperature and precipitation arrays decide the body of the
    class through temperature-rain rule bands; terrain elevation, slope and a bare
    rock material mask may override it, and ocean wins over everything.  Same
    inputs always give bit-identical output: there is no noise, no random label
    and no occurrence-dependent code.

    ``elevation_m`` is the terrain the climate was sampled on, in metres; it is
    not re-weighted into temperature here, because the caller already owns the
    lapse adjustment.  ``spacing_m`` is the cell size used only to derive a slope
    when ``slope_deg`` is not supplied.  ``soil_moisture_mm`` is evidence of water
    actually held in the soil; a wetland is declared only for deep soil water on
    nearly flat ground, never from a large rain total alone.

    Declared outputs are per-biome soil capacity, infiltration/quickflow shares and
    an ET coefficient for a later finite soil bucket.  No discharge, channel
    volume, population, carbon stock or biodiversity quantity is produced here.
    """
    temperature = np.asarray(monthly_temperature_c, dtype=np.float64)
    precipitation = np.asarray(monthly_precipitation_mm, dtype=np.float64)
    if temperature.ndim < 1 or temperature.shape[0] != 12 or precipitation.shape != temperature.shape:
        raise ValueError("matching twelve-month temperature and precipitation arrays required")
    elevation = np.asarray(elevation_m, dtype=np.float64)
    shape = temperature.shape[1:]
    if elevation.shape != shape:
        raise ValueError("elevation must match the spatial shape")
    spacing = float(spacing_m)
    if not np.isfinite(spacing) or spacing <= 0.0:
        raise ValueError("positive finite cell spacing required")
    if np.any(np.isfinite(precipitation) & (precipitation < 0.0)):
        raise ValueError("precipitation cannot be negative")

    def broadcast(value, name, dtype):
        if value is None:
            return None
        try:
            return np.broadcast_to(np.asarray(value, dtype=dtype), shape)
        except ValueError as error:
            raise ValueError(f"{name} must broadcast to the spatial shape") from error

    ocean = broadcast(ocean_mask, "ocean_mask", bool)
    ocean = np.zeros(shape, dtype=bool) if ocean is None else ocean
    rock = broadcast(bare_rock_mask, "bare_rock_mask", bool)
    rock = np.zeros(shape, dtype=bool) if rock is None else rock
    supplied_slope = broadcast(slope_deg, "slope_deg", np.float64)
    moisture = broadcast(soil_moisture_mm, "soil_moisture_mm", np.float64)
    if supplied_slope is not None and np.any(np.isfinite(supplied_slope) & ((supplied_slope < 0.0) | (supplied_slope > 90.0))):
        raise ValueError("slope outside [0,90] degrees")
    if moisture is not None and np.any(np.isfinite(moisture) & (moisture < 0.0)):
        raise ValueError("soil moisture cannot be negative")
    valid = np.isfinite(temperature).all(axis=0) & np.isfinite(precipitation).all(axis=0) & np.isfinite(elevation)
    if valid_mask is not None:
        valid &= np.broadcast_to(np.asarray(valid_mask, dtype=bool), shape)
    land = valid & ~ocean
    temp = np.where(np.isfinite(temperature), temperature, 0.0)
    rain = np.where(np.isfinite(precipitation), precipitation, 0.0)
    threshold = BIOME_RULE_THRESHOLDS

    days = MONTH_DAYS.reshape((12,) + (1,) * len(shape))
    mean_temperature = np.sum(temp * days, axis=0) / 365.0
    coldest = temp.min(axis=0)
    warmest = temp.max(axis=0)
    annual_rain = rain.sum(axis=0)
    driest_month = rain.min(axis=0)
    wettest_month = rain.max(axis=0)
    dry_months = np.sum(rain < threshold["dry_month_precipitation_mm"], axis=0).astype(np.uint8)
    # Warm and cold quarters follow the supplied temperature, so no hemisphere or
    # latitude argument is needed; stable sorting keeps ties on the earlier month.
    warm_order = np.argsort(-temp, axis=0, kind="stable")[:3]
    cold_order = np.argsort(temp, axis=0, kind="stable")[:3]
    warm_quarter_rain = np.take_along_axis(rain, warm_order, axis=0).sum(axis=0)
    cold_quarter_rain = np.take_along_axis(rain, cold_order, axis=0).sum(axis=0)

    arid = annual_rain < threshold["arid_annual_precipitation_mm"]
    semi_arid = (annual_rain >= threshold["arid_annual_precipitation_mm"]) & (annual_rain < threshold["semi_arid_annual_precipitation_mm"])
    tropical_grassland = np.zeros(shape, bool)
    if growing_season_pet_mm is not None:
        pet = np.asarray(growing_season_pet_mm, np.float64)
        if pet.shape != rain.shape or not np.isfinite(pet[:, land]).all() or np.any(pet[:, land] < 0.):
            raise ValueError("growing-season PET must be finite nonnegative monthly depths on land")
        growing = (temp >= 5.) & land[None]
        demand = np.sum(pet, axis=0, where=growing)
        supply = np.sum(rain, axis=0, where=growing)
        enough_months = (growing.sum(axis=0) >= 3) & (demand > 0.)
        arid = np.where(enough_months, supply < .2*demand, arid)
        semi_arid = np.where(enough_months, (supply >= .2*demand) & (supply < .5*demand), semi_arid)
        # Warm semi-arid land can support seasonal woody cover if at least two
        # growing months meet demand. Persistently dry land stays sparse.
        wet_months = np.sum(growing & (pet > 0.) & (rain >= pet), axis=0)
        tropical_grassland = (coldest >= threshold["tropical_coldest_month_c"]) & semi_arid & (wet_months >= 2)
        semi_arid &= ~tropical_grassland
    temperate_or_warm = ~arid & ~semi_arid
    tropical = temperate_or_warm & (coldest >= threshold["tropical_coldest_month_c"])
    rainforest = tropical & (driest_month >= threshold["tropical_rainforest_driest_month_mm"])
    seasonal_woodland = tropical & ~rainforest & (dry_months <= threshold["dry_season_month_count"])
    savanna = (tropical & ~rainforest & ~seasonal_woodland) | tropical_grassland
    seasonal_woodland &= ~tropical_grassland
    rainforest &= ~tropical_grassland
    extra_tropical = temperate_or_warm & ~tropical
    warm = extra_tropical & (mean_temperature >= threshold["warm_mean_annual_temperature_c"])
    summer_dry = warm & (warm_quarter_rain < threshold["mediterranean_warm_quarter_rain_fraction"] * cold_quarter_rain) & (dry_months >= 1)
    warm_forest = warm & ~summer_dry
    cool = extra_tropical & (mean_temperature < threshold["warm_mean_annual_temperature_c"]) & (mean_temperature >= threshold["cool_mean_annual_temperature_c"])
    cold_temperate = extra_tropical & (mean_temperature < threshold["cool_mean_annual_temperature_c"]) & (mean_temperature >= threshold["cold_temperate_mean_annual_temperature_c"])

    biome = np.full(shape, 10, dtype=np.uint16)
    biome = np.where(cold_temperate, 9, biome)
    biome = np.where(cool, 8, biome)
    biome = np.where(summer_dry, 6, biome)
    biome = np.where(warm_forest, 7, biome)
    biome = np.where(savanna, 3, biome)
    biome = np.where(seasonal_woodland, 2, biome)
    biome = np.where(rainforest, 1, biome)
    biome = np.where(semi_arid, 5, biome)
    biome = np.where(arid, 4, biome)
    # Ocean keeps the stable id 0 (as classify_climate does); only cells whose
    # climate or elevation is actually missing become the unknown id.
    biome = np.where(valid & ocean, OCEAN_ID, np.where(land, biome, NODATA_ID))
    reason = np.full(shape, BIOME_OVERRIDE_MISSING, dtype=np.uint8)
    reason = np.where(land, BIOME_OVERRIDE_NONE, reason)
    reason = np.where(valid & ocean, BIOME_OVERRIDE_OCEAN, reason)

    rock_cells = land & rock
    # A bare-rock cell takes the sparse-vegetation id and its already shallow,
    # low-infiltration parameters; no second multiplicative penalty is stacked.
    biome = np.where(rock_cells, BIOME_BARE_ROCK_ID, biome)
    reason = np.where(rock_cells, BIOME_OVERRIDE_BARE_ROCK_MATERIAL, reason)
    alpine_ice = land & (elevation >= threshold["alpine_ice_elevation_m"])
    biome = np.where(alpine_ice, 12, biome)
    reason = np.where(alpine_ice, BIOME_OVERRIDE_ALPINE_ICE_ELEVATION, reason)
    alpine_tundra = land & ~alpine_ice & (elevation >= threshold["alpine_treeline_elevation_m"])
    biome = np.where(alpine_tundra, 11, biome)
    reason = np.where(alpine_tundra, BIOME_OVERRIDE_ALPINE_TUNDRA_ELEVATION, reason)
    polar_ice = land & (warmest <= threshold["polar_ice_warmest_month_c"])
    biome = np.where(polar_ice, 12, biome)
    reason = np.where(polar_ice, BIOME_OVERRIDE_POLAR_ICE_TEMPERATURE, reason)
    tundra = land & ~polar_ice & (warmest <= threshold["alpine_tundra_warmest_month_c"])
    biome = np.where(tundra, 11, biome)
    reason = np.where(tundra, BIOME_OVERRIDE_POLAR_TUNDRA_TEMPERATURE, reason)

    slope = _terrain_slope_deg(elevation, spacing) if supplied_slope is None else np.where(np.isfinite(supplied_slope), np.abs(supplied_slope), np.nan)
    wetland = np.zeros(shape, dtype=bool)
    if moisture is not None:
        flat = np.isfinite(slope) & (slope <= BIOME_WETLAND_MAX_SLOPE_DEG)
        # Only cells whose biome still comes from the climate rules may become a
        # wetland, so the reason array keeps one unambiguous explanation per cell.
        wetland = land & (reason == BIOME_OVERRIDE_NONE) & np.isfinite(moisture) & (moisture >= BIOME_WETLAND_MIN_SOIL_MOISTURE_MM) & flat
    reason = np.where(wetland, BIOME_OVERRIDE_WATER_EVIDENCE_WETLAND, reason)

    parameters = {}
    for name in BIOME_HYDROLOGY_FIELDS:
        value = np.full(shape, np.nan)
        for identifier, table in BIOME_HYDROLOGY_PARAMETERS.items():
            value = np.where(land & (biome == identifier), table[name], value)
        parameters[name] = value
    soil = parameters["soil_capacity_mm"]
    infiltration = parameters["infiltration_fraction"]
    evapotranspiration = parameters["et_fraction"]
    if np.any(wetland):
        soil = np.where(wetland, np.fmax(soil, BIOME_WETLAND_MIN_SOIL_CAPACITY_MM), soil)
        infiltration = np.where(wetland, BIOME_WETLAND_INFILTRATION_FRACTION, infiltration)
        evapotranspiration = np.where(wetland, BIOME_WETLAND_ET_FRACTION, evapotranspiration)
    quickflow = np.where(np.isfinite(infiltration), 1.0 - infiltration, np.nan)

    biome_name = np.full(shape, "unknown", dtype="<U40")
    for identifier, name in POTENTIAL_BIOMES.items():
        biome_name = np.where(biome == identifier, name, biome_name)

    arrays = {
        "biome_id": biome,
        "biome_name": biome_name,
        "biome_override_reason": reason,
        "mean_annual_temperature_c": mean_temperature,
        "coldest_month_temperature_c": coldest,
        "warmest_month_temperature_c": warmest,
        "temperature_amplitude_c": warmest - coldest,
        "precipitation_mm_yr": annual_rain,
        "driest_month_precipitation_mm": driest_month,
        "wettest_month_precipitation_mm": wettest_month,
        "dry_month_count": dry_months,
        "warm_quarter_precipitation_mm": warm_quarter_rain,
        "cold_quarter_precipitation_mm": cold_quarter_rain,
        "warm_quarter_precipitation_fraction": np.divide(warm_quarter_rain, annual_rain, out=np.full(shape, np.nan), where=annual_rain > 0.0),
        "slope_deg": slope,
        "soil_capacity_mm": soil,
        "infiltration_fraction": infiltration,
        "quickflow_fraction": quickflow,
        "et_fraction": evapotranspiration,
        "bare_rock_mask": rock_cells,
        "water_evidence_wetland_mask": wetland,
        "land_mask": land,
        "valid_mask": valid,
    }
    for name, value in list(arrays.items()):
        if value.dtype.kind == "f":
            arrays[name] = np.where(land, value, np.nan)
    # Integer climate diagnostics follow classify_climate's policy: zero outside land.
    arrays["dry_month_count"] = np.where(land, dry_months, 0).astype(np.uint8)
    return {"arrays": arrays, "metadata": {
        "version": BIOME_TERRAIN_VERSION,
        "rules_source": "declared temperature-rain rule bands (Whittaker-style lookup used by the second-stage biome plan); thresholds chosen for a coarse world map, no upstream implementation copied",
        "parameter_status": "declared engineering scenario parameters, not observationally calibrated",
        "stable_biome_ids": POTENTIAL_BIOMES,
        "temperature_statistic": "noleap365 day-weighted mean of twelve monthly means",
        "season_definition": "three warmest and three coldest months ordered by the supplied monthly temperature, stable ties on the earlier month; no latitude needed",
        "dry_month_definition": f"monthly precipitation below {threshold['dry_month_precipitation_mm']} mm",
        "rule_priority": "ocean > polar ice (warmest month) > alpine tundra/ice elevation > bare rock material > arid bands > tropical/thermal bands",
        "bare_rock_policy": f"explicit rock uses sparse-vegetation id {BIOME_BARE_ROCK_ID} and its declared shallow-soil parameters; no second multiplicative penalty",
        "wetland_policy": "requires supplied soil moisture above the declared depth on ground flatter than the declared slope; a large rain total alone never creates a wetland",
        "wetland_id_policy": "POTENTIAL_BIOMES has no wetland id, so a wetland is a mask plus adjusted parameters and the climate biome id is kept",
        "hydrology_parameters": BIOME_HYDROLOGY_PARAMETERS,
        "hydrology_field_units": {"soil_capacity_mm": "mm", "infiltration_fraction": "fraction of incoming rain", "quickflow_fraction": "fraction of incoming rain, exactly 1-infiltration_fraction; this is the runoff coefficient a later bucket consumes", "et_fraction": "multiplier on atmosphere-supplied potential ET, dimensionless"},
        "not_produced": "no river discharge, channel volume, population, species distribution, carbon stock or biodiversity quantity",
        "ocean_semantics": "ocean id 0; hydrology arrays are NaN outside land",
        "slope_limitations": "coarse finite-difference slope; missing elevations enter the stencil as zero, so only the missing cell itself is NaN; a one-cell axis counts as flat",
    }}
