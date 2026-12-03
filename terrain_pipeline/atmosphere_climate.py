"""Bounded monthly thermal-wind and conservative finite-column moisture model.

An engineering climate forcing model, not a weather forecast or a 3-D GCM.
World vectors use X east, Z south. Temperatures are C; time is physical seconds.
The ocean solver owns prescribed monthly SST, never the atmosphere's water.
"""
from __future__ import annotations

from dataclasses import asdict, dataclass, fields
import hashlib
import json
from typing import Mapping

import numpy as np
from scipy.ndimage import gaussian_filter

from terrain_pipeline.atmosphere_moisture import MoistureStep
from terrain_pipeline.climate_classification import MONTH_DAYS, monsoon_diagnostics

VERSION = "thermal-wind-conservative-column-5"
EDGES = ("west", "east", "north", "south")


@dataclass(frozen=True)
class AtmosphereParameters:
    """Explicit uncalibrated regional approximation parameters, all SI."""
    land_heat_capacity_j_m2_k: float = 2.0e7
    ocean_heat_capacity_j_m2_k: float = 1.23e8
    land_sea_heat_capacity_contrast: bool = True
    radiative_feedback_w_m2_k: float = 12.0
    shortwave_absorptivity: float = 0.45
    coastal_heat_exchange_w_m2_k: float = 8.0
    coastal_mixing_scale_m: float = 100000.0
    thermal_pressure_scale_m: float = 80000.0
    pressure_response_pa_k: float = 45.0
    reference_pressure_pa: float = 101325.0
    air_density_kg_m3: float = 1.2
    rotation_rate_s_inv: float = 7.292e-5
    wind_damping_s_inv: float = 8.0e-5
    transport_to_surface_wind_ratio: float = 1.35
    lapse_rate_c_per_m: float = 0.0065
    effective_moisture_layer_depth_m: float = 2200.0
    vertical_humidity_factor: float = 0.55
    evaporation_drag_coefficient: float = 0.0013
    land_evaporation_fraction: float = 0.65
    minimum_evaporation_wind_m_s: float = 0.5
    condensation_relative_humidity: float = 0.82
    condensation_timescale_s: float = 21600.0
    orographic_condensation_depth_m: float = 1800.0
    soil_storage_capacity_mm: float = 150.0
    initial_soil_water_mm: float = 75.0
    moisture_step_s: float = 86400.0
    months_to_run: int = 12
    maximum_monthly_steps: int = 4096

    def __post_init__(self):
        numeric = {field.name: getattr(self, field.name) for field in fields(self) if field.name != "land_sea_heat_capacity_contrast"}
        if any(not np.isfinite(value) for value in numeric.values()):
            raise ValueError("finite atmospheric parameters required")
        nonnegative = {"rotation_rate_s_inv", "lapse_rate_c_per_m", "coastal_heat_exchange_w_m2_k", "pressure_response_pa_k", "land_evaporation_fraction", "initial_soil_water_mm", "shortwave_absorptivity", "evaporation_drag_coefficient"}
        if any(value < 0.0 if name in nonnegative else value <= 0.0 for name, value in numeric.items()):
            raise ValueError("positive atmospheric scales and nonnegative source coefficients required")
        for name in ("shortwave_absorptivity", "vertical_humidity_factor", "condensation_relative_humidity", "land_evaporation_fraction"):
            if getattr(self, name) > 1.0:
                raise ValueError(name + " must not exceed one")
        if self.initial_soil_water_mm > self.soil_storage_capacity_mm:
            raise ValueError("initial soil water exceeds capacity")
        if type(self.months_to_run) is not int or not 1 <= self.months_to_run <= 432:
            raise ValueError("months_to_run must be an integer in [1,432]")
        if type(self.maximum_monthly_steps) is not int or self.maximum_monthly_steps < 1:
            raise ValueError("integer maximum_monthly_steps required")


def _parameters(parameters):
    if parameters is None:
        return AtmosphereParameters()
    if isinstance(parameters, AtmosphereParameters):
        return parameters
    if isinstance(parameters, Mapping):
        return AtmosphereParameters(**parameters)
    raise ValueError("AtmosphereParameters or a parameter mapping required")


def _monthly_field(value, shape, name):
    field = np.asarray(value, dtype=np.float64)
    if field.shape == (12,):
        field = field[:, None, None]
    try:
        field = np.broadcast_to(field, (12, *shape))
    except ValueError as error:
        raise ValueError(name + " must broadcast to [12,z,x]") from error
    if not np.isfinite(field).all():
        raise ValueError(name + " must be finite")
    return field


def _boundary(boundary, shape):
    if not isinstance(boundary, Mapping):
        raise ValueError("an explicit atmospheric boundary mapping is required")
    boundary = boundary.get("atmosphere", boundary)
    if not isinstance(boundary, Mapping) or not boundary.get("provenance"):
        raise ValueError("boundary provenance is required")
    edge_types = boundary.get("edge_types")
    if not isinstance(edge_types, Mapping) or set(edge_types) != set(EDGES):
        raise ValueError("explicit west/east/north/south atmospheric edge_types required")
    masks = {}
    for edge in EDGES:
        size = shape[0] if edge in ("west", "east") else shape[1]
        value = np.asarray(edge_types[edge])
        if value.ndim == 0:
            value = np.full(size, str(value))
        if value.shape != (size,) or np.any(~np.isin(value, ("open", "closed"))):
            raise ValueError("atmospheric edges must be explicit open/closed segments; periodic/unknown not inferred")
        masks[edge] = value == "open"
    # Even a closed column needs an explicitly declared large-scale thermal
    # and wind scenario. No source is silently invented at a regional window.
    names = ("monthly_temperature_c", "monthly_relative_humidity", "monthly_wind_x_m_s", "monthly_wind_z_m_s")
    result = {}
    for name in names:
        candidate = boundary.get(name)
        if candidate is None and name == "monthly_temperature_c":
            candidate = boundary.get("monthly_reference_temperature_c")
        if candidate is None:
            raise ValueError("missing explicit boundary field " + name)
        result[name] = _monthly_field(candidate, shape, name)
    if np.any((result["monthly_relative_humidity"] < 0.0) | (result["monthly_relative_humidity"] > 1.0)):
        raise ValueError("boundary relative humidity must lie in [0,1]")
    return result, masks, boundary


def daily_mean_insolation_w_m2(latitude_deg, *, solar_constant_w_m2=1361.0, obliquity_deg=23.44, year_days=365.0):
    """Month-midpoint daily TOA insolation; Earth-style noleap year unless the planet parameters say otherwise.

    Game scenario (circular orbit, no eccentricity, not observed). ``year_days`` rescales the month table
    (exactly the 365-day table at 365) and the equinox day 80 with it; the defaults reproduce the
    historical values bit for bit."""
    month_days = MONTH_DAYS if year_days == 365.0 else MONTH_DAYS * (year_days / 365.0)
    centers = np.cumsum(month_days) - month_days / 2.0
    declination = np.deg2rad(obliquity_deg) * np.sin(2.0 * np.pi * (centers - 80.0 * (year_days / 365.0)) / year_days)
    latitude = np.deg2rad(np.asarray(latitude_deg, dtype=np.float64))[None, ...]
    declination = declination.reshape((12,) + (1,) * (latitude.ndim - 1))
    hour_angle = np.arccos(np.clip(-np.tan(latitude) * np.tan(declination), -1.0, 1.0))
    insolation = solar_constant_w_m2 / np.pi * (hour_angle * np.sin(latitude) * np.sin(declination) + np.cos(latitude) * np.cos(declination) * np.sin(hour_angle))
    return np.maximum(insolation, 0.0)


def saturation_specific_humidity(temperature_c, pressure_pa=101325.0):
    """Bolton-style liquid-water saturation pressure, bounded -80..60 C."""
    temperature = np.clip(np.asarray(temperature_c, dtype=np.float64), -80.0, 60.0)
    vapor_pressure = 611.2 * np.exp(17.67 * temperature / (temperature + 243.5))
    pressure = np.asarray(pressure_pa, dtype=np.float64)
    return 0.622 * vapor_pressure / np.maximum(pressure - 0.378 * vapor_pressure, 1000.0)


def _gradient(field, spacing_m):
    """One-sided external gradients, never periodic north/south wrapping."""
    if field.shape[1] > 1:
        east = np.gradient(field, spacing_m, axis=1)
    else:
        east = np.zeros_like(field)
    if field.shape[0] > 1:
        south = np.gradient(field, spacing_m, axis=0)
    else:
        south = np.zeros_like(field)
    return east, south


def _faces(wind_x, wind_z, open_masks):
    rows, columns = wind_x.shape
    east = np.empty((rows, columns + 1), dtype=np.float64)
    south = np.empty((rows + 1, columns), dtype=np.float64)
    east[:, 1:-1] = 0.5 * (wind_x[:, :-1] + wind_x[:, 1:])
    south[1:-1] = 0.5 * (wind_z[:-1] + wind_z[1:])
    east[:, 0] = wind_x[:, 0] * open_masks["west"]
    east[:, -1] = wind_x[:, -1] * open_masks["east"]
    south[0] = wind_z[0] * open_masks["north"]
    south[-1] = wind_z[-1] * open_masks["south"]
    return east, south


MONTHLY_GRID_FIELDS = (
    "monthly_temperature_c", "monthly_precipitation_mm", "monthly_wind10_x_m_s", "monthly_wind10_z_m_s",
    "monthly_transport_wind_x_m_s", "monthly_transport_wind_z_m_s", "monthly_sea_level_pressure_proxy_pa",
    "monthly_land_surface_temperature_c", "monthly_land_sea_contrast_c", "monthly_reference_temperature_c",
    "monthly_initial_column_water_kg_m2", "monthly_final_column_water_kg_m2", "monthly_mean_column_water_kg_m2",
    "monthly_evaporation_mm", "monthly_ocean_evaporation_mm", "monthly_land_evaporation_mm",
    "monthly_orographic_precipitation_mm", "monthly_convective_precipitation_mm",
    "monthly_bulk_saturation_column_kg_m2",
    "monthly_ascent_precipitation_mm", "monthly_top_moisture_input_kg_m2",
    "monthly_top_vapor_output_kg_m2", "monthly_top_air_input_kg", "monthly_top_air_output_kg",
    "monthly_air_divergence_s_inv", "monthly_top_reference_specific_humidity",
    "monthly_top_saturation_specific_humidity", "monthly_exterior_reference_specific_humidity",
    "monthly_initial_soil_water_mm", "monthly_final_soil_water_mm", "monthly_runoff_mm",
    "monthly_initial_land_heat_j_m2", "monthly_final_land_heat_j_m2", "monthly_net_land_heat_input_j_m2",
    "monthly_onshore_moisture_flux_kg_m_s", "monthly_absorbed_shortwave_w_m2",
)


def _state_field(state, name, default, shape, *, nonnegative=False):
    value = np.array(state.get(name, default), dtype=np.float64, copy=True)
    if value.shape != shape or not np.isfinite(value).all() or (nonnegative and np.any(value < 0.0)):
        raise ValueError("invalid atmospheric restart " + name)
    return value


def solve_atmosphere(bed_m, ocean_mask, latitude_deg, monthly_sst_c, *, spacing_m, boundary, parameters=None, initial_state=None, allow_new_forcing=False):
    """Advance one or more months, retaining restorable month-boundary state.

    Default advances 12 actual noleap months. The coordinating climate product
    alternates this annual solve with the ocean, checking complete-year output
    differences. A first year is never asserted to be a converged climatology.
    Moisture uses unsplit implicit upwind and simultaneous rain sinks (daily
    default), retaining first-order transport diffusion. Land ET is soil-limited;
    ocean ET is an explicitly imposed moisture source from the SST reservoir.
    """
    p = _parameters(parameters)
    bed = np.asarray(bed_m, dtype=np.float64)
    ocean = np.asarray(ocean_mask, dtype=bool)
    if bed.ndim != 2 or min(bed.shape) < 1 or ocean.shape != bed.shape or not np.isfinite(bed).all():
        raise ValueError("finite bed [z,x] and matching ocean mask required")
    if not np.isfinite(spacing_m) or spacing_m <= 0.0:
        raise ValueError("positive finite spacing_m required")
    latitude = np.broadcast_to(np.asarray(latitude_deg, dtype=np.float64), bed.shape)
    if not np.isfinite(latitude).all() or np.any(np.abs(latitude) > 90.0):
        raise ValueError("finite latitude in [-90,90] required")
    sst = np.asarray(monthly_sst_c, dtype=np.float64)
    if sst.shape != (12, *bed.shape) or not np.isfinite(sst[:, ocean]).all():
        raise ValueError("twelve monthly SST grids finite on all ocean cells required")
    background, open_masks, boundary_spec = _boundary(boundary, bed.shape)
    reference = background["monthly_temperature_c"]
    land = ~ocean
    height_adjustment = p.lapse_rate_c_per_m * np.maximum(bed, 0.0)
    local_pressure = p.reference_pressure_pa * np.exp(-np.maximum(bed, 0.0) / 8400.0)
    state = {} if initial_state is None else initial_state
    if not isinstance(state, Mapping) or (state and state.get("version") != VERSION):
        raise ValueError("atmospheric restart version mismatch")
    month_index = state.get("month_index", 0)
    completed_years = state.get("completed_years", 0)
    total_months = state.get("total_months", 0)
    if any(type(value) is not int or value < 0 for value in (month_index, completed_years, total_months)) or month_index > 11:
        raise ValueError("invalid restart calendar phase")
    static_parameters = asdict(p)
    static_parameters.pop("months_to_run")
    static_parameters.pop("maximum_monthly_steps")
    static_hash = hashlib.sha256(json.dumps({"version": VERSION, "shape": bed.shape, "spacing_m": float(spacing_m), "parameters": static_parameters, "boundary_provenance": boundary_spec["provenance"]}, sort_keys=True, ensure_ascii=False).encode("utf-8"))
    for field in (bed, ocean, latitude, *(open_masks[edge] for edge in EDGES)):
        static_hash.update(np.ascontiguousarray(field).tobytes())
    static_identity = static_hash.hexdigest()
    forcing_hash = hashlib.sha256()
    for field in (np.where(ocean[None, ...], sst, 0.0), *(background[name] for name in sorted(background))):
        forcing_hash.update(np.ascontiguousarray(field).tobytes())
    forcing_identity = forcing_hash.hexdigest()
    if state and state.get("static_identity") != static_identity:
        raise ValueError("atmospheric restart source/grid/parameters/boundary identity mismatch")
    forcing_changed = bool(state and state.get("forcing_identity") != forcing_identity)
    if forcing_changed and not allow_new_forcing:
        raise ValueError("atmospheric restart forcing mismatch; allow_new_forcing=True explicitly requests a warm start")
    if forcing_changed and month_index != 0:
        raise ValueError("changed atmospheric forcing may only warm-start at a complete-year boundary")
    land_temperature = _state_field(state, "land_temperature_c", reference[0] - height_adjustment, bed.shape)
    carrier_mass = p.air_density_kg_m3 * p.effective_moisture_layer_depth_m
    # This legacy humidity-profile weight scales the bulk saturation/initial
    # water only. It never reduces carrier mass or the continuity/top fluxes.
    layer_mass = carrier_mass * p.vertical_humidity_factor
    water = _state_field(state, "column_water_kg_m2",
        layer_mass * saturation_specific_humidity(reference[0] - height_adjustment, local_pressure)
        * background["monthly_relative_humidity"][0], bed.shape, nonnegative=True)
    soil = _state_field(state, "soil_water_mm", np.where(land, p.initial_soil_water_mm, 0.0), bed.shape, nonnegative=True)
    if np.any(soil[land] > p.soil_storage_capacity_mm) or np.any(soil[ocean] != 0.0):
        raise ValueError("restart soil storage exceeds declared land reservoir")
    old_arrays = state.get("monthly_arrays", {})
    arrays = {}
    for name in MONTHLY_GRID_FIELDS:
        value = np.array(old_arrays.get(name, np.full((12, *bed.shape), np.nan)), dtype=np.float64, copy=True)
        if value.shape != (12, *bed.shape):
            raise ValueError("invalid restart monthly array " + name)
        arrays[name] = value
    for name in ("monthly_boundary_moisture_in_kg", "monthly_boundary_moisture_out_kg",
                 "monthly_boundary_air_in_kg", "monthly_boundary_air_out_kg"):
        value = np.array(old_arrays.get(name, np.full((12, 4), np.nan)), dtype=np.float64, copy=True)
        if value.shape != (12, 4):
            raise ValueError("invalid restart boundary moisture ledger")
        arrays[name] = value
    available_months = np.array(state.get("available_months", np.zeros(12, dtype=bool)), dtype=bool, copy=True)
    if available_months.shape != (12,):
        raise ValueError("invalid restart monthly availability")
    previous_cycle = state.get("previous_complete_cycle")
    heat_capacity = p.land_heat_capacity_j_m2_k if p.land_sea_heat_capacity_contrast else p.ocean_heat_capacity_j_m2_k
    insolation = daily_mean_insolation_w_m2(latitude)
    annual_solar = np.sum(insolation * MONTH_DAYS[:, None, None], axis=0) / 365.0
    solar_anomaly = p.shortwave_absorptivity * (insolation - annual_solar)
    mask_sigma = max(0.0, p.coastal_mixing_scale_m / spacing_m)
    nearby_ocean = gaussian_filter(ocean.astype(np.float64), sigma=mask_sigma, mode="nearest")
    height_x, height_z = _gradient(np.maximum(bed, 0.0), spacing_m)
    # Gradient of smoothed land fraction points ocean -> land. Units normalized
    # to produce an onshore diagnostic, not an additional moisture source.
    coast_x, coast_z = _gradient(gaussian_filter(land.astype(np.float64), 1.0, mode="nearest"), spacing_m)
    coast_norm = np.hypot(coast_x, coast_z)
    coast_x = np.divide(coast_x, coast_norm, out=np.zeros_like(bed), where=coast_norm > 0.0)
    coast_z = np.divide(coast_z, coast_norm, out=np.zeros_like(bed), where=coast_norm > 0.0)
    coriolis = 2.0 * p.rotation_rate_s_inv * np.sin(np.deg2rad(latitude))
    convergence = {"compared_complete_cycles": False, "converged": False}
    max_courant = 0.0
    cell_area = float(spacing_m ** 2)
    for offset in range(p.months_to_run):
        month = (month_index + offset) % 12
        if month == 0:
            available_months[:] = False
        duration = float(MONTH_DAYS[month] * 86400.0)
        number_steps = int(np.ceil(duration / p.moisture_step_s))
        if number_steps > p.maximum_monthly_steps:
            raise ValueError("atmospheric monthly step budget exceeded")
        dt = duration / number_steps
        background_temp = reference[month]
        nearby_sst = gaussian_filter(np.where(ocean, sst[month], 0.0), sigma=mask_sigma, mode="nearest")
        nearby_sst = np.divide(nearby_sst, nearby_ocean, out=background_temp.copy(), where=nearby_ocean > 1e-12)
        # Land responds to the insolation anomaly; ocean seasonality is supplied
        # by its prescribed reference/heat boundary. Large-scale air temperature
        # remains an external reference with local land thermal memory.
        coastal_exchange = p.coastal_heat_exchange_w_m2_k * nearby_ocean
        feedback = p.radiative_feedback_w_m2_k + coastal_exchange
        equilibrium = (p.radiative_feedback_w_m2_k * background_temp + coastal_exchange * nearby_sst + solar_anomaly[month]) / feedback - height_adjustment
        initial_temperature = land_temperature.copy()
        decay = np.exp(-feedback * duration / heat_capacity)
        final_temperature = equilibrium + (initial_temperature - equilibrium) * decay
        mean_temperature = equilibrium + (initial_temperature - equilibrium) * (1.0 - decay) / (feedback * duration / heat_capacity)
        land_temperature = np.where(land, final_temperature, np.where(ocean, sst[month], final_temperature))
        surface_temperature = np.where(ocean, sst[month], mean_temperature)
        air_temperature = surface_temperature
        # Remove the declared lapse contribution before using surface thermal
        # state as a sea-level pressure proxy; mountains are not artificial
        # permanent thermal high-pressure reservoirs.
        anomaly = gaussian_filter(surface_temperature + height_adjustment - background_temp, sigma=p.thermal_pressure_scale_m / spacing_m, mode="nearest")
        pressure = p.reference_pressure_pa - p.pressure_response_pa_k * anomaly
        pressure_x, pressure_z = _gradient(pressure, spacing_m)
        acceleration_x = -pressure_x / p.air_density_kg_m3
        acceleration_z = -pressure_z / p.air_density_kg_m3
        denominator = p.wind_damping_s_inv ** 2 + coriolis ** 2
        # X-east/Z-south: r*u + f*w = ax, r*w - f*u = az.
        thermal_x = (p.wind_damping_s_inv * acceleration_x - coriolis * acceleration_z) / denominator
        thermal_z = (coriolis * acceleration_x + p.wind_damping_s_inv * acceleration_z) / denominator
        wind_x = background["monthly_wind_x_m_s"][month] + thermal_x
        wind_z = background["monthly_wind_z_m_s"][month] + thermal_z
        transport_x = p.transport_to_surface_wind_ratio * wind_x
        transport_z = p.transport_to_surface_wind_ratio * wind_z
        speed = np.hypot(wind_x, wind_z)
        east_faces, south_faces = _faces(transport_x, transport_z, open_masks)
        max_courant = max(max_courant, float(np.max(np.abs(transport_x) + np.abs(transport_z))) * dt / spacing_m)
        saturation = layer_mass * saturation_specific_humidity(air_temperature, local_pressure)
        exterior_specific = (saturation_specific_humidity(background_temp - height_adjustment, local_pressure)
            * background["monthly_relative_humidity"][month])
        exterior_water = layer_mass * exterior_specific
        surface_specific = saturation_specific_humidity(np.where(ocean, sst[month], air_temperature))
        uplift_m_s = np.maximum(transport_x * height_x + transport_z * height_z, 0.0)
        top_height = np.maximum(bed, 0.) + p.effective_moisture_layer_depth_m
        top_pressure = p.reference_pressure_pa * np.exp(-top_height / 8400.)
        reference_top_temperature = background_temp - p.lapse_rate_c_per_m * top_height
        reference_top_specific = (background["monthly_relative_humidity"][month]
            * saturation_specific_humidity(reference_top_temperature, top_pressure))
        local_top_temperature = air_temperature - p.lapse_rate_c_per_m * p.effective_moisture_layer_depth_m
        local_top_saturation = saturation_specific_humidity(local_top_temperature, top_pressure)
        moisture_step = MoistureStep(east_faces, south_faces, spacing_m, dt, exterior_water,
            p.condensation_relative_humidity * saturation,
            uplift_m_s / p.orographic_condensation_depth_m, 1.0 / p.condensation_timescale_s,
            orographic_threshold_kg_m2=saturation,
            top_reference_water_kg_m2=carrier_mass * reference_top_specific,
            top_saturation_water_kg_m2=carrier_mass * local_top_saturation)
        rainfall = np.zeros_like(bed)
        orographic_rain = np.zeros_like(bed)
        convective_rain = np.zeros_like(bed)
        ascent_rain = np.zeros_like(bed)
        top_input = np.zeros_like(bed)
        top_vapor_output = np.zeros_like(bed)
        evaporation = np.zeros_like(bed)
        runoff = np.zeros_like(bed)
        water_mean = np.zeros_like(bed)
        incoming = np.zeros(4)
        outgoing = np.zeros(4)
        arrays["monthly_initial_column_water_kg_m2"][month] = water
        arrays["monthly_initial_soil_water_mm"][month] = soil
        for step in range(number_steps):
            relative_humidity = np.divide(water, saturation, out=np.zeros_like(water), where=saturation > 0.0)
            demand = p.air_density_kg_m3 * p.evaporation_drag_coefficient * np.maximum(speed, p.minimum_evaporation_wind_m_s) * surface_specific * np.maximum(1.0 - relative_humidity, 0.0) * dt
            # Latent-energy demand is bounded by declared absorbed shortwave;
            # no invisible unlimited external land evaporation reservoir.
            energy_limit = p.shortwave_absorptivity * insolation[month] * dt / 2.5e6
            demand = np.minimum(demand, energy_limit)
            evaporation_step = np.where(ocean, demand, np.minimum(demand * p.land_evaporation_fraction, soil))
            soil -= np.where(land, evaporation_step, 0.0)
            water += evaporation_step
            water, incoming_step, outgoing_step, convective, orographic = moisture_step.advance(water)
            ascent = moisture_step.last_ascent_precipitation_mm
            precipitation_step = convective + orographic + ascent
            soil_input = np.where(land, precipitation_step, 0.0)
            excess = np.maximum(soil + soil_input - p.soil_storage_capacity_mm, 0.0)
            soil = np.where(land, soil + soil_input - excess, 0.0)
            rainfall += precipitation_step
            orographic_rain += orographic
            convective_rain += convective
            ascent_rain += ascent
            top_input += moisture_step.top_water_input_kg_m2
            top_vapor_output += moisture_step.last_top_vapor_output_kg_m2
            evaporation += evaporation_step
            runoff += excess
            incoming += incoming_step * cell_area
            outgoing += outgoing_step * cell_area
            water_mean += water / number_steps
        values = {
            "monthly_temperature_c": air_temperature,
            "monthly_precipitation_mm": rainfall,
            "monthly_wind10_x_m_s": wind_x, "monthly_wind10_z_m_s": wind_z,
            "monthly_transport_wind_x_m_s": transport_x, "monthly_transport_wind_z_m_s": transport_z,
            "monthly_sea_level_pressure_proxy_pa": pressure,
            "monthly_land_surface_temperature_c": np.where(land, mean_temperature, np.nan),
            "monthly_land_sea_contrast_c": np.where(land, mean_temperature - nearby_sst, np.nan),
            "monthly_reference_temperature_c": background_temp,
            "monthly_final_column_water_kg_m2": water,
            "monthly_mean_column_water_kg_m2": water_mean,
            "monthly_evaporation_mm": evaporation,
            "monthly_ocean_evaporation_mm": np.where(ocean, evaporation, 0.0),
            "monthly_land_evaporation_mm": np.where(land, evaporation, 0.0),
            "monthly_orographic_precipitation_mm": orographic_rain,
            "monthly_convective_precipitation_mm": convective_rain,
            "monthly_bulk_saturation_column_kg_m2": saturation,
            "monthly_ascent_precipitation_mm": ascent_rain,
            "monthly_top_moisture_input_kg_m2": top_input,
            "monthly_top_vapor_output_kg_m2": top_vapor_output,
            "monthly_top_air_input_kg": duration * carrier_mass * cell_area * moisture_step.descent_rate_s_inv,
            "monthly_top_air_output_kg": duration * carrier_mass * cell_area * moisture_step.ascent_rate_s_inv,
            "monthly_air_divergence_s_inv": moisture_step.air_divergence_s_inv,
            "monthly_top_reference_specific_humidity": reference_top_specific,
            "monthly_top_saturation_specific_humidity": local_top_saturation,
            "monthly_exterior_reference_specific_humidity": exterior_specific,
            "monthly_final_soil_water_mm": soil,
            "monthly_runoff_mm": runoff,
            "monthly_initial_land_heat_j_m2": np.where(land, heat_capacity * initial_temperature, 0.0),
            "monthly_final_land_heat_j_m2": np.where(land, heat_capacity * final_temperature, 0.0),
            "monthly_net_land_heat_input_j_m2": np.where(land, (p.radiative_feedback_w_m2_k * (background_temp - height_adjustment - mean_temperature) + coastal_exchange * (nearby_sst - height_adjustment - mean_temperature) + solar_anomaly[month]) * duration, 0.0),
            "monthly_onshore_moisture_flux_kg_m_s": water_mean * (transport_x * coast_x + transport_z * coast_z),
            "monthly_absorbed_shortwave_w_m2": p.shortwave_absorptivity * insolation[month],
        }
        for name, value in values.items():
            arrays[name][month] = value
        arrays["monthly_boundary_moisture_in_kg"][month] = incoming
        arrays["monthly_boundary_moisture_out_kg"][month] = outgoing
        arrays["monthly_boundary_air_in_kg"][month] = duration * carrier_mass * spacing_m * np.array([
            np.maximum(east_faces[:, 0], 0.).sum(), -np.minimum(east_faces[:, -1], 0.).sum(),
            np.maximum(south_faces[0], 0.).sum(), -np.minimum(south_faces[-1], 0.).sum()])
        arrays["monthly_boundary_air_out_kg"][month] = duration * carrier_mass * spacing_m * np.array([
            -np.minimum(east_faces[:, 0], 0.).sum(), np.maximum(east_faces[:, -1], 0.).sum(),
            -np.minimum(south_faces[0], 0.).sum(), np.maximum(south_faces[-1], 0.).sum()])
        available_months[month] = True
        if month == 11:
            completed_years += 1
            if previous_cycle is not None:
                changes = {}
                for label, name, threshold in (("temperature_c", "monthly_temperature_c", 0.05), ("wind_vector_m_s", "monthly_wind10_x_m_s", 0.05), ("relative_rainfall", "monthly_precipitation_mm", 0.01)):
                    difference = np.abs(arrays[name] - np.asarray(previous_cycle[name]))
                    if label == "wind_vector_m_s":
                        difference = np.hypot(difference, arrays["monthly_wind10_z_m_s"] - np.asarray(previous_cycle["monthly_wind10_z_m_s"]))
                    if label == "relative_rainfall":
                        difference /= np.maximum(1.0, np.asarray(previous_cycle[name]))
                    changes[label] = {"p95": float(np.percentile(difference, 95.0)), "maximum": float(np.max(difference)), "count_exceeding_threshold": int(np.count_nonzero(difference > threshold)), "threshold": threshold}
                convergence = {"compared_complete_cycles": True, "converged": all(value["p95"] <= value["threshold"] for value in changes.values()), "changes": changes}
            previous_cycle = {name: arrays[name].copy() for name in ("monthly_temperature_c", "monthly_wind10_x_m_s", "monthly_wind10_z_m_s", "monthly_precipitation_mm")}
    total_months += p.months_to_run
    next_month = (month_index + p.months_to_run) % 12
    restart_arrays = {name: value.copy() for name, value in arrays.items()}
    restart = {
        "version": VERSION, "static_identity": static_identity, "forcing_identity": forcing_identity,
        "month_index": next_month, "completed_years": completed_years,
        "total_months": total_months, "land_temperature_c": land_temperature,
        "column_water_kg_m2": water, "soil_water_mm": soil,
        "monthly_arrays": restart_arrays, "available_months": available_months.copy(),
        "previous_complete_cycle": previous_cycle,
    }
    arrays["monthly_wind_x_m_s"] = arrays["monthly_wind10_x_m_s"]
    arrays["monthly_wind_z_m_s"] = arrays["monthly_wind10_z_m_s"]
    arrays["monthly_column_water_kg_m2"] = arrays["monthly_mean_column_water_kg_m2"]
    arrays["monthly_sea_level_pressure_pa"] = arrays["monthly_sea_level_pressure_proxy_pa"]
    arrays["monthly_onshore_moisture_flux"] = arrays["monthly_onshore_moisture_flux_kg_m_s"]
    arrays["monthly_available_mask"] = available_months.copy()
    arrays["coastality_ocean_fraction"] = nearby_ocean
    full = bool(available_months.all())
    if full:
        monsoon = monsoon_diagnostics(arrays["monthly_precipitation_mm"], arrays["monthly_transport_wind_x_m_s"], arrays["monthly_transport_wind_z_m_s"], latitude)
        arrays.update(monsoon["arrays"])
        arrays["onshore_moisture_flux_kg_m_s"] = np.sum(arrays["monthly_onshore_moisture_flux_kg_m_s"] * MONTH_DAYS[:, None, None], axis=0) / 365.0
        annual_rain = arrays["monthly_precipitation_mm"].sum(axis=0)
        arrays["orographic_rain_contribution_fraction"] = np.divide(arrays["monthly_orographic_precipitation_mm"].sum(axis=0), annual_rain, out=np.full(bed.shape, np.nan), where=annual_rain > 0.0)
    else:
        monsoon = {"metadata": {"status": "pending-complete-twelve-month-cycle"}}
    selected = available_months
    initial_kg = np.nansum(arrays["monthly_initial_column_water_kg_m2"], axis=(1, 2)) * cell_area
    final_kg = np.nansum(arrays["monthly_final_column_water_kg_m2"], axis=(1, 2)) * cell_area
    evaporation_kg = np.nansum(arrays["monthly_evaporation_mm"], axis=(1, 2)) * cell_area
    precipitation_kg = np.nansum(arrays["monthly_precipitation_mm"], axis=(1, 2)) * cell_area
    boundary_net = arrays["monthly_boundary_moisture_in_kg"].sum(axis=1) - arrays["monthly_boundary_moisture_out_kg"].sum(axis=1)
    top_input_kg = np.nansum(arrays["monthly_top_moisture_input_kg_m2"], axis=(1, 2)) * cell_area
    top_output_kg = np.nansum(arrays["monthly_top_vapor_output_kg_m2"], axis=(1, 2)) * cell_area
    residual = initial_kg + evaporation_kg + boundary_net + top_input_kg - top_output_kg - precipitation_kg - final_kg
    scale = np.maximum.reduce((np.abs(initial_kg), np.abs(final_kg), evaporation_kg, precipitation_kg,
                               top_input_kg, top_output_kg, np.ones(12)))
    air_top_input = np.nansum(arrays["monthly_top_air_input_kg"], axis=(1, 2))
    air_top_output = np.nansum(arrays["monthly_top_air_output_kg"], axis=(1, 2))
    air_horizontal_input = arrays["monthly_boundary_air_in_kg"].sum(axis=1)
    air_horizontal_output = arrays["monthly_boundary_air_out_kg"].sum(axis=1)
    air_residual = air_horizontal_input + air_top_input - air_horizontal_output - air_top_output
    air_scale = np.maximum.reduce((air_horizontal_input, air_horizontal_output, air_top_input,
                                  air_top_output, np.ones(12)))
    land_heat_residual = arrays["monthly_initial_land_heat_j_m2"] + arrays["monthly_net_land_heat_input_j_m2"] - arrays["monthly_final_land_heat_j_m2"]
    budgets = {
        "monthly_atmospheric_water_residual_kg": np.where(selected, residual, np.nan),
        "maximum_relative_atmospheric_water_residual": float(np.max(np.abs(residual[selected]) / scale[selected])),
        "maximum_absolute_atmospheric_water_residual_kg": float(np.max(np.abs(residual[selected]))),
        "monthly_fixed_air_carrier_residual_kg": np.where(selected, air_residual, np.nan),
        "maximum_relative_air_carrier_residual": float(np.max(np.abs(air_residual[selected])/air_scale[selected])),
        "maximum_land_heat_residual_j_m2": float(np.nanmax(np.abs(land_heat_residual[selected]))),
        "water_identity": "sum(initial_column+evaporation+top_moisture_input-precipitation-top_vapor_output-final_column)*cell_area+boundary_in-boundary_out=0",
        "air_carrier_identity": "fixed M=rho*H; horizontal_air_in+top_air_in-horizontal_air_out-top_air_out=0; every archived air flux is kg",
        "soil_identity": "initial_soil-land_evaporation+land_precipitation-runoff-final_soil=0 per cell",
        "heat_identity": "initial_land_heat+net_land_heat_input-final_land_heat=0; reference is C not absolute K",
    }
    return {"arrays": arrays, "state": restart, "budgets": budgets, "metadata": {
        "version": VERSION, "parameters": asdict(p), "converged": bool(convergence["converged"] and full and next_month == 0),
        "convergence": convergence, "complete_twelve_month_cycle": full,
        "completed_years": completed_years, "next_month_index": next_month,
        "months_advanced": p.months_to_run, "calendar": "noleap365", "month_axis": list(range(1, 13)),
        "static_identity": static_identity, "forcing_identity": forcing_identity,
        "forcing_changed": forcing_changed,
        "restart_semantics": "exact restart requires identical inputs; explicit allow_new_forcing permits changed monthly forcing at full-year boundary with unchanged static domain and physics",
        "climate_nature": "idealized_monthly_climatology_candidate; coordinator must also check coupled SST convergence",
        "boundary_provenance": boundary_spec["provenance"],
        "boundary_edge_order": list(EDGES),
        "boundary_edge_types": {name: np.where(open_masks[name], "open", "closed").tolist() for name in EDGES},
        "exterior_humidity_definition": "q=declared_external_RH*qsat(Treference_sealevel-lapse*max(bed,0),pref*exp(-max(bed,0)/8400)); horizontal boundary column=layer_mass*q; default initial column uses month0 of this reference; explicit restart water is retained",
        "vector_convention": "X east/Z south, flow-to, m/s",
        "wind_definition": "10m engineering thermal-pressure proxy plus declared external background; transport wind is effective surface-to-" + str(p.effective_moisture_layer_depth_m) + "m bulk layer, not an observed pressure level",
        "pressure_definition": "sea-level thermal-pressure proxy, not resolved meteorological sea-level pressure",
        "effective_transport_layer_depth_m": p.effective_moisture_layer_depth_m,
        "thermal_definition": "C*dT/dt=lambda*(Treference-lapse*height-T)+coastal_exchange*(SSTnear-lapse*height-T)+absorbed_TOA_seasonal_anomaly; exact monthly linear integration; state is local-altitude temperature",
        "ocean_thermal_ownership": "SST and ocean effective heat capacity supplied by ocean solver; this module neither advances nor duplicates ocean heat inventory",
        "soil_water_ownership": "finite auxiliary recycling reservoir in the idealized climate scenario; not a duplicate or replacement of realized environmental soil water inventory",
        "moisture_method": "positive unsplit backward-Euler finite-volume upwind with simultaneous finite-rate excess-condensation thermal/orographic sinks and continuity-derived slab top exchange; finite land soil reservoir",
        "orographic_condensation": {
            "law": "rain_oro=dt*koro*max(W_new-S_local,0); koro=max(transport_wind dot gradient(max(bed,0)),0)/orographic_condensation_depth",
            "saturation": "S_local=rho_air*H*bulk_humidity_profile_weight*qsat(local_monthly_temperature,local_pressure); archived as monthly_bulk_saturation_column_kg_m2",
            "thermal_sink": "rain_thermal=dt*kconv*max(W_new-condensation_RH*S_local,0); both active sets solved simultaneously with transport/top exchange",
            "terrain_cooling": "local monthly temperature already includes the declared lapse adjustment once; no additional cooling or timestep-dependent threshold",
            "scope": "declared engineering excess-condensation closure; not a reproduction of saturated upslope theory and not observationally calibrated"},
        "air_column_closure": {
            "kind": "constant-density-fixed-mass-mixed-slab", "carrier_mass_kg_m2": carrier_mass,
            "air_mass_definition": "rho_air*effective_layer_depth; humidity profile factor never scales carrier mass",
            "bulk_humidity_profile_weight": p.vertical_humidity_factor,
            "bulk_humidity_weight_role": "legacy bulk saturation and initial/horizontal reference column weight; not carrier mass or top specific humidity",
            "divergence_definition": "D=(east_high-east_low+south_high-south_low)/spacing using same shared transport faces including closed boundary masks",
            "top_air_exchange": "descent=M*max(D,0); ascent=M*max(-D,0), kg/m2/s",
            "top_reference_profile": "Tref_top=Tref_sealevel-lapse*(max(bed,0)+H); ptop=pref*exp(-(max(bed,0)+H)/8400); qtop=declared_external_RH*qsat(Tref_top,ptop)",
            "top_partition": "same implicit W: vapor=dt*ascent_rate*min(W,M*qsat(Tlocal-lapse*H,ptop)); ascent rain=dt*ascent_rate*max(W-M*qsat_top_local,0)",
            "ownership": "external top air/water boundary; not a native environmental stock or an additional ocean water owner",
            "rain_components": "thermal-only convective + orographic + ascent condensate; total reaches soil once",
            "calibration": "declared lapse-profile external boundary approximation, not new observations or a 3D GCM"},
        "maximum_moisture_courant_number": max_courant,
        "terrain_correction": "lapse rate and wind-dependent orographic removal applied here exactly once; input bed is unmodified terrain",
        "spatial_dependence": "finite prepared regional domain and declared external boundaries; neighboring windows must share parent product, not solve independently",
        "monsoon": monsoon["metadata"],
        "capability_flags": {"conservative_column_water": True, "fixed_air_carrier_continuity": True, "explicit_top_moisture_exchange": True, "finite_soil_water": True, "thermal_land_sea_response": True, "coriolis_with_equatorial_drag": True, "weather_prediction": False, "resolved_vertical_convection": False, "observationally_calibrated": False, "three_dimensional_global_circulation": False},
        "limitations": ["engineering parameters, not calibrated ERA5/GPCP normals", "orographic rain is a finite-rate local bulk saturation-excess closure, not resolved uplift/cloud microphysics", "first-order upwind has grid-scale numerical diffusion", "fixed-density mixed slab and prescribed top humidity profile omit resolved vertical dynamics/entrainment and latent heat feedback", "monthly winds omit transient storm moisture covariance", "linear thermal energy does not explicitly resolve cloud/latent feedback", "cold liquid-water saturation is approximate; no separate ice cloud microphysics", "only month-boundary restart, no intra-month checkpoint"],
    }}


# --- Diagnostic twelve-month rain field (issue 02, appended 2026-11-09) -------
#
# This section adds one prepare-style entry over the issue-01 steady kernel. It
# never touches ``solve_atmosphere``, ``AtmosphereParameters`` defaults, the
# module ``VERSION`` or ``MoistureStep`` behaviour.

DIAGNOSTIC_RAIN_VERSION = "diagnostic-monthly-rain-1"
#: Engineering effective condensation scale of the monthly diagnostic solve.
#: Deliberately its own constant (not a re-export of the 01 kernel default) so
#: the diagnostic field can be retuned without moving the kernel identity.
DEFAULT_DIAGNOSTIC_LIFT_SCALE_M = 800.0
#: Positive linear moisture sink (1/s) that keeps every monthly steady solve
#: nonsingular where no terrain lift occurs. Declared engineering value.
DEFAULT_DIAGNOSTIC_BACKGROUND_RAIN_RATE_S_INV = 1.0e-5
DEFAULT_LAND_RECYCLING_TOLERANCE = 1.0e-3     # game track: relative change of the land evaporation rate
DEFAULT_MAX_LAND_RECYCLING_ITERATIONS = 60
MAX_LAND_RECYCLING_FRACTION = 0.95            # strictly below 1: only part of the fallen water returns
#: Default boundary set of the diagnostic solve: a closed domain, matching the
#: issue-01 kernel default so no exterior source is silently invented.
DIAGNOSTIC_RAIN_OPEN_FACES = ()
#: Frozen engineering parameter set used only for the optional uncalibrated
#: ocean evaporation formula. Values are the existing declared family; nothing
#: is recalibrated here.
_DIAGNOSTIC_ENGINEERING = AtmosphereParameters()

DIAGNOSTIC_MONTHLY_FIELDS = (
    "monthly_temperature_c",
    "monthly_wind_x_m_s",
    "monthly_wind_z_m_s",
    "monthly_wind_speed_m_s",
    "monthly_precipitation_mm",
    "monthly_background_precipitation_mm",
    "monthly_terrain_precipitation_mm",
    "monthly_column_water_kg_m2",
    "monthly_evaporation_mm",
    "monthly_ocean_evaporation_mm",
    "monthly_land_evaporation_mm",
)

DIAGNOSTIC_MONTHLY_LEDGERS = (
    "monthly_evaporation_kg",
    "monthly_background_precipitation_kg",
    "monthly_terrain_precipitation_kg",
    "monthly_precipitation_kg",
    "monthly_supply_kg",
    "monthly_rain_sink_kg",
    "monthly_residual_kg",
)


def _diagnostic_monthly_field(value, shape, name):
    """Broadcast one driver to [12,z,x] without inventing values."""
    field = np.asarray(value, dtype=np.float64)
    if field.shape == (12,):
        field = field[:, None, None]
    try:
        field = np.broadcast_to(field, (12, *shape))
    except ValueError as error:
        raise ValueError(name + " must broadcast to [12,z,x]") from error
    return np.array(field, dtype=np.float64, copy=True)


def _diagnostic_masked_ocean(field, ocean, name):
    """Allow NaN only under the ocean mask; never hand NaN to the kernel.

    Ocean cells may legitimately be absent from a prescribed ocean field. Those
    cells are replaced by the month's finite-cell mean and the substitution is
    declared in the metadata; a NaN on a land cell is always an input error.
    """
    missing = ~np.isfinite(field)
    if not missing.any():
        return field
    if np.any(missing & ~ocean[None, ...]):
        raise ValueError(name + " must be finite on land; NaN is only accepted under ocean_mask")
    filled = field.copy()
    for month in range(12):
        present = np.isfinite(field[month])
        if not present.any():
            raise ValueError(name + " has no finite cell in month " + str(month + 1))
        filled[month] = np.where(present, field[month], float(np.mean(field[month][present])))
    return filled


def _ocean_evaporation_kg_m2_s(temperature_c, wind_speed_m_s, gustiness_m_s=0.0):
    """Uncalibrated bulk ocean evaporation from monthly temperature and wind.

    ``rho_air*Cd*max(|u|,u_min)*qsat(T)*(1-RH_ref)`` with the existing declared
    engineering constants. No energy budget, no soil, no calibration.
    Game track: ``gustiness_m_s`` > 0 replaces max(|u|,u_min) by the effective
    speed sqrt(|u|^2 + g^2) (sub-monthly gusts and convective eddies that a
    monthly mean wind leaves out); 0 keeps the formula above exactly.
    """
    parameters = _DIAGNOSTIC_ENGINEERING
    saturation = saturation_specific_humidity(temperature_c)
    speed = (np.hypot(wind_speed_m_s, gustiness_m_s) if gustiness_m_s > 0.0
             else np.maximum(wind_speed_m_s, parameters.minimum_evaporation_wind_m_s))
    transfer = parameters.air_density_kg_m3 * parameters.evaporation_drag_coefficient * speed
    return transfer * saturation * (1.0 - parameters.condensation_relative_humidity)


PARALLEL_MIN_MONTH_CELLS = 60000      # smaller grids solve the months serially (process start-up dominates)
# One month's kernel/partition temporaries per worker, per cell, plus the worker process itself. Measured
# 2026-11-18 on the 500 x 1000 B1 planet grid: workers held 0.13-0.16 GB mid-solve; the former 2048 B/cell
# (~1 GB per worker) let only 3 of 15 workers run with ~4 GB free.
MONTH_WORKER_BYTES_PER_CELL = 512
MONTH_WORKER_BASE_BYTES = 200 * 2 ** 20


def _exterior_edge_columns_by_month(columns, shape, open_sides):
    """K4: per-month {side: edge-cell column} for the open sides of a [12,z,x] exterior field.

    Returns (list of 12 mappings, (minimum, maximum) of the field). Each column must be finite
    and nonnegative; the solver reads only the edge cells, so interior values are never used.
    """
    field = np.asarray(columns, dtype=np.float64)
    if field.shape != (12,) + tuple(shape):
        raise ValueError("exterior_water_kg_m2 array must have shape (12, z, x)")
    if not np.isfinite(field).all() or np.any(field < 0.0):
        raise ValueError("finite nonnegative exterior water column array required")
    edges = dict(west=field[:, :, 0], east=field[:, :, -1], north=field[:, 0, :], south=field[:, -1, :])
    months = [{side: edges[side][month] for side in sorted(open_sides)} for month in range(12)]
    return months, (float(np.min(field)), float(np.max(field)))


def _diagnostic_month(task):
    """One calendar month: steady budget, plus the optional land-recycling fixed point.

    Module level so worker processes can run it; the serial path calls the same function,
    so a month's result does not depend on where it ran."""
    from terrain_pipeline.atmosphere_moisture import steady_moisture_budget
    from terrain_pipeline.atmosphere_moisture_partition import (
        MONTH_FACTOR_CACHE_BYTES, _TileFactors, partitioned_steady_moisture_budget)
    month, ocean = task["month"], task["ocean"]
    duration = float(task["month_days"][month] * 86400.0)
    wind_x, wind_z = task["wind_x"], task["wind_z"]
    speed = np.hypot(wind_x, wind_z)
    evaporation_speed = speed if task["evaporation_speed"] is None else task["evaporation_speed"]
    if task["supplied_evaporation_mm"] is not None:
        month_evaporation_mm = task["supplied_evaporation_mm"]
    else:
        ocean_rate = _ocean_evaporation_kg_m2_s(task["temperature"], evaporation_speed, task["gustiness"])
        month_evaporation_mm = np.where(ocean, ocean_rate * duration, 0.0)
    evaporation_rate = month_evaporation_mm / duration
    faces_x, faces_z = _faces(wind_x, wind_z, task["open_masks"])
    bed = task["bed"]
    lift_bed = np.maximum(bed, 0.0) if task["terrain_lift_enabled"] else np.zeros_like(bed)
    partition_options = dict(task["partition_options"])
    solver_kind = partition_options.pop("solver", "tiles")
    factors = sweep = None
    if task["partitioned"] and solver_kind == "sweep":
        # Whole-domain ordered Gauss-Seidel; one solver per month warm-starts the recycling solves.
        from terrain_pipeline.atmosphere_moisture_sweep import SweepSolver, sweep_steady_moisture_budget
        sweep = SweepSolver(*task["bed"].shape, partition_options.get("tolerance", 1e-10),
                            partition_options.get("max_sweeps", 500))
    elif task["partitioned"]:
        factors = _TileFactors(MONTH_FACTOR_CACHE_BYTES)

    def solve(rate):
        if not task["partitioned"]:
            return steady_moisture_budget(lift_bed, faces_x, faces_z, task["spacing"],
                                          rate, task["exterior_water"], task["rain_rate"],
                                          lift_scale_m=task["lift_scale"], open_faces=task["open_sides"],
                                          max_orographic_rate_s_inv=task["max_oro_rate"])
        if sweep is not None:
            return sweep_steady_moisture_budget(
                lift_bed, faces_x, faces_z, task["spacing"], rate, task["exterior_water"], task["rain_rate"],
                lift_scale_m=task["lift_scale"], open_faces=task["open_sides"], periodic_x=task["periodic_x"],
                row_width_factor=task["row_width_factor"], face_width_factor=task["face_width_factor"],
                max_orographic_rate_s_inv=task["max_oro_rate"], _solver=sweep, **partition_options)
        return partitioned_steady_moisture_budget(
            lift_bed, faces_x, faces_z, task["spacing"], rate, task["exterior_water"], task["rain_rate"],
            lift_scale_m=task["lift_scale"], open_faces=task["open_sides"], periodic_x=task["periodic_x"],
            row_width_factor=task["row_width_factor"], face_width_factor=task["face_width_factor"],
            max_orographic_rate_s_inv=task["max_oro_rate"], _factors=factors, **partition_options)

    if task["partitioned"] and task["periodic_x"]:
        # One shared wrap face between the last and the first column.
        faces_x[:, 0] = faces_x[:, -1] = 0.5 * (wind_x[:, -1] + wind_x[:, 0])
    budget = solve(evaporation_rate)
    recycling_record = None
    recycling = task["recycling"]
    if recycling > 0.0:
        # Fixed point E_land = min(f * P(E), potential): P is linear in E and f < 1,
        # so the map contracts. The steady kernel itself is unchanged.
        land = ~ocean
        potential = np.where(ocean, 0.0, _ocean_evaporation_kg_m2_s(task["temperature"], evaporation_speed, task["gustiness"]))
        changes = []
        for _ in range(task["recycling_limit"]):
            land_rate = np.minimum(recycling * budget["precipitation_kg_m2_s"], potential)
            updated = np.where(ocean, evaporation_rate, land_rate)
            if land.any():
                scale = max(float(np.max(updated[land])), 1e-300)
                change = float(np.max(np.abs(updated - evaporation_rate)[land])) / scale
            else:
                change = 0.0
            changes.append(change)
            evaporation_rate = updated
            budget = solve(evaporation_rate)
            if change <= task["recycling_tolerance"]:
                break
        else:
            raise RuntimeError("land recycling did not converge in %d iterations (last change %.3g)"
                               % (task["recycling_limit"], changes[-1]))
        month_evaporation_mm = evaporation_rate * duration
        wet = land & (budget["precipitation_kg_m2_s"] > 0)
        recycling_record = {
            "iterations": len(changes), "final_relative_change": changes[-1],
            "max_land_evaporation_to_precipitation": float(np.max(
                np.where(wet, evaporation_rate / np.where(wet, budget["precipitation_kg_m2_s"], 1.0), 0.0)))}
    return budget, month_evaporation_mm, faces_x, faces_z, speed, recycling_record


def _run_diagnostic_months(tasks, shape):
    """Months are independent: worker processes on large grids (recommended count, TG_WORKERS), else serial."""
    cells = int(shape[0]) * int(shape[1])
    workers = 1
    if cells >= PARALLEL_MIN_MONTH_CELLS:
        from terrain_pipeline.atmosphere_moisture_partition import MONTH_FACTOR_CACHE_BYTES
        from terrain_pipeline.parallel_workers import recommended_workers
        factor_bytes = (MONTH_FACTOR_CACHE_BYTES if tasks[0]["partitioned"]
                        and tasks[0]["partition_options"].get("solver", "tiles") == "tiles" else 0)
        workers = recommended_workers(len(tasks),
            per_worker_bytes=MONTH_WORKER_BYTES_PER_CELL * cells + MONTH_WORKER_BASE_BYTES + factor_bytes)
    if workers <= 1:
        return [_diagnostic_month(task) for task in tasks]
    from concurrent.futures import ProcessPoolExecutor
    with ProcessPoolExecutor(max_workers=workers) as pool:
        return list(pool.map(_diagnostic_month, tasks))


def solve_diagnostic_monthly_rain(
        bed_m, ocean_mask, monthly_temperature_c, monthly_wind_x_m_s,
        monthly_wind_z_m_s, *, spacing_m, monthly_evaporation_mm=None,
        exterior_water_kg_m2=0.0, open_faces=DIAGNOSTIC_RAIN_OPEN_FACES,
        evaporation_provenance=None,
        background_rain_rate_s_inv=DEFAULT_DIAGNOSTIC_BACKGROUND_RAIN_RATE_S_INV,
        lift_scale_m=DEFAULT_DIAGNOSTIC_LIFT_SCALE_M,
        terrain_lift_enabled=True, partition=None, periodic_x=False,
        row_width_factor=None, face_width_factor=None,
        max_orographic_rate_s_inv=None, land_recycling_fraction=0.0,
        land_recycling_tolerance=DEFAULT_LAND_RECYCLING_TOLERANCE,
        max_land_recycling_iterations=DEFAULT_MAX_LAND_RECYCLING_ITERATIONS,
        evaporation_gustiness_m_s=0.0, monthly_evaporation_wind_speed_m_s=None, month_days=None):
    """Twelve independent monthly steady moisture solves on one coarse grid.

    Each calendar month is one two-dimensional steady budget via the issue-01
    kernel ``steady_moisture_budget``. There is no daily stepping, no outer
    iteration and no joint month-to-month convergence, so this entry produces a
    diagnostic monthly rain field -- not a spun-up climatology.

    Inputs (every array on the same cell grid, X east / Z south):

    - ``bed_m`` [z,x]: terrain bed, metres. No nodata cells.
    - ``ocean_mask`` [z,x]: True where the cell is ocean.
    - ``monthly_temperature_c`` [12,z,x] or [12] or scalar: monthly temperature.
      Echoed back unchanged; only the optional ocean evaporation formula reads
      it. NaN is accepted only under ``ocean_mask`` and is then replaced by that
      month's finite-cell mean (recorded in the metadata).
    - ``monthly_wind_x_m_s`` / ``monthly_wind_z_m_s``: monthly flow wind used
      directly on the shared faces (m/s). No thermal wind is re-derived here and
      an annual mean wind is never substituted for a monthly value.
    - ``spacing_m``: cell spacing, metres.
    - ``monthly_evaporation_mm`` [12,z,x] / [12] / scalar (optional): explicit
      monthly evaporation depth, mm per month (1 mm = 1 kg/m2). When supplied,
      ``evaporation_provenance`` must state where those depths come from. These
      are scenario forcings: a land depth is **not** read from a finite
      soil-water inventory and is not claimed to be one.
    - ``exterior_water_kg_m2`` (scalar, or array [12,z,x]): water column used on open boundary
      sides. The array form (K4 pressure-belt exterior) is read only on the edge cells of each open
      side (west [:,0], east [:,-1], north [0,:], south [-1,:]) and kept per month; a scalar keeps the
      historical single column.
    - ``open_faces``: subset of ``EDGES``; unlisted sides are no-flow.
    - ``background_rain_rate_s_inv``: strictly positive linear sink (1/s).
    - ``lift_scale_m``: effective condensation scale height (m) of the kernel.
    - ``terrain_lift_enabled``: explicit switch for the terrain-lift comparison.
      False passes a zero bed to the kernel, so ``phi`` is identically zero and
      only the background rain remains. The issue-01 kernel is untouched.
    - ``partition`` (optional dict of ``max_tile_cells``, ``tolerance``,
      ``max_sweeps``), ``periodic_x`` and the planet row metric
      ``row_width_factor`` / ``face_width_factor``: when any is given each month
      is solved by ``atmosphere_moisture_partition`` (tiles exchanging border
      columns until converged; ``periodic_x`` joins west and east with the
      averaged wrap-face wind). Omitting all four keeps the single-domain kernel
      call and its exact results.

    - ``land_recycling_fraction`` (game track, default 0): when > 0 and no
      explicit evaporation is supplied, land evaporation is the share of the
      same month's local precipitation re-evaporated, capped by the bulk
      potential evaporation of that cell (the ocean formula). Each month is a
      fixed-point iteration of the unchanged steady kernel until the largest
      change of the land evaporation rate, relative to the largest rate, is
      within ``land_recycling_tolerance``. Only water that fell is returned to
      the air (fraction < 1), so no water is created at the land surface. With
      the default 0 the results and metadata are exactly the previous ones.
    - ``evaporation_gustiness_m_s`` (game track, default 0): bulk evaporation
      (ocean and the land recycling cap) uses sqrt(|u|^2 + g^2) instead of
      max(|u|, u_min). Default 0: results and metadata unchanged.
    - ``monthly_evaporation_wind_speed_m_s`` (optional): nonnegative speed
      for bulk evaporation and the land recycling cap, independent of transport.
    - ``month_days`` (optional, game track planet year): twelve positive month lengths in days. Default
      ``None`` is the 365-day table and keeps results and metadata exactly as before.

    Returns ``{"arrays": ..., "budgets": ..., "metadata": ...}``.

    Arrays are the ``[12,z,x]`` fields of ``DIAGNOSTIC_MONTHLY_FIELDS`` plus
    ``monthly_east_faces_m_s`` [12,z,x+1], ``monthly_south_faces_m_s``
    [12,z+1,x] and ``annual_precipitation_mm`` [z,x] (sum of the twelve months).
    Depths are mm per month = ``rate_kg_m2_s * month_seconds`` using the actual
    noleap month length, so February and January are never the same month.

    Limitations kept explicit: two-dimensional single layer, no top exchange, no
    cloud/radiation coupling, no noise input of any kind, closed-by-default
    boundaries, one full rectangular domain per call (no chunk assembly), and no
    wiring to the ``world_climate`` product, the default world, biomes or the
    river network.
    """
    # Local import keeps the pre-existing module header byte-identical; the
    # issue-01 kernel stays an explicit dependency of this added entry only.
    from terrain_pipeline.atmosphere_moisture import STEADY_BUDGET_VERSION, steady_moisture_budget
    from terrain_pipeline.atmosphere_moisture_partition import PARTITION_VERSION, partitioned_steady_moisture_budget

    bed = np.asarray(bed_m, dtype=np.float64)
    ocean = np.asarray(ocean_mask, dtype=bool)
    if bed.ndim != 2 or min(bed.shape) < 1 or ocean.shape != bed.shape:
        raise ValueError("finite bed [z,x] and a matching ocean mask required")
    if not np.isfinite(bed).all():
        raise ValueError("finite bed [z,x] required; nodata cells are not supported")
    shape = bed.shape
    days_table = MONTH_DAYS if month_days is None else np.asarray(month_days, dtype=np.float64)
    if days_table.shape != (12,) or not np.isfinite(days_table).all() or np.any(days_table <= 0.0):
        raise ValueError("month_days must be twelve finite positive month lengths")
    spacing = float(spacing_m)
    exterior_is_columns = np.ndim(exterior_water_kg_m2) > 0
    exterior_water = 0.0 if exterior_is_columns else float(exterior_water_kg_m2)
    rain_rate = float(background_rain_rate_s_inv)
    lift_scale = float(lift_scale_m)
    max_oro_rate = None if max_orographic_rate_s_inv is None else float(max_orographic_rate_s_inv)
    if max_oro_rate is not None and (not np.isfinite(max_oro_rate) or max_oro_rate < 0.0):
        raise ValueError("finite nonnegative max_orographic_rate_s_inv required")
    if not np.isfinite([spacing, exterior_water, rain_rate, lift_scale]).all():
        raise ValueError("finite spacing, exterior water, background rain rate and lift scale required")
    if spacing <= 0.0 or rain_rate <= 0.0 or lift_scale <= 0.0:
        raise ValueError("positive spacing, background rain rate and lift scale required")
    if not exterior_is_columns and exterior_water < 0.0:
        raise ValueError("nonnegative exterior water column required")
    recycling = float(land_recycling_fraction)
    gustiness = float(evaporation_gustiness_m_s)
    if not np.isfinite(gustiness) or gustiness < 0.0:
        raise ValueError("evaporation_gustiness_m_s must be finite and nonnegative")
    recycling_tolerance = float(land_recycling_tolerance)
    recycling_limit = int(max_land_recycling_iterations)
    if not np.isfinite(recycling) or not 0.0 <= recycling < MAX_LAND_RECYCLING_FRACTION:
        raise ValueError("land_recycling_fraction must be in [0, %g)" % MAX_LAND_RECYCLING_FRACTION)
    if not np.isfinite(recycling_tolerance) or recycling_tolerance <= 0.0 or recycling_limit < 1:
        raise ValueError("positive land recycling tolerance and iteration limit required")
    if recycling > 0.0 and monthly_evaporation_mm is not None:
        raise ValueError("land recycling derives land evaporation; do not also supply monthly_evaporation_mm")
    if type(terrain_lift_enabled) is not bool:
        raise ValueError("terrain_lift_enabled must be an explicit boolean")
    open_sides = frozenset(open_faces)
    unknown = open_sides.difference(EDGES)
    if unknown:
        raise ValueError("unknown open boundary sides: " + str(sorted(unknown)))
    exterior_months = None
    exterior_range = None
    if exterior_is_columns:
        exterior_months, exterior_range = _exterior_edge_columns_by_month(exterior_water_kg_m2, shape, open_sides)
    if type(periodic_x) is not bool:
        raise ValueError("periodic_x must be an explicit boolean")
    if periodic_x and open_sides & {"west", "east"}:
        raise ValueError("a periodic x domain has no west/east exterior")
    partitioned = (partition is not None or periodic_x
                   or row_width_factor is not None or face_width_factor is not None)
    partition_options = {}
    if partition is not None:
        if (not isinstance(partition, Mapping)
                or set(partition) - {"max_tile_cells", "tolerance", "max_sweeps", "solver"}):
            raise ValueError("partition accepts only max_tile_cells, tolerance, max_sweeps and solver")
        if partition.get("solver", "tiles") not in ("tiles", "sweep"):
            raise ValueError("partition solver must be 'tiles' or 'sweep'")
        partition_options = dict(partition)
    partition_months = []
    temperature = _diagnostic_monthly_field(monthly_temperature_c, shape, "monthly_temperature_c")
    wind_x = _diagnostic_monthly_field(monthly_wind_x_m_s, shape, "monthly_wind_x_m_s")
    wind_z = _diagnostic_monthly_field(monthly_wind_z_m_s, shape, "monthly_wind_z_m_s")
    evaporation_speed = None
    if monthly_evaporation_wind_speed_m_s is not None:
        evaporation_speed = _diagnostic_monthly_field(monthly_evaporation_wind_speed_m_s, shape,
                                                      "monthly_evaporation_wind_speed_m_s")
        if not np.isfinite(evaporation_speed).all() or np.any(evaporation_speed < 0.):
            raise ValueError("monthly_evaporation_wind_speed_m_s must be finite and nonnegative")
    ocean_nan_fill = False
    for name, field in (("monthly_temperature_c", temperature),
                        ("monthly_wind_x_m_s", wind_x), ("monthly_wind_z_m_s", wind_z)):
        if not np.isfinite(field).all():
            ocean_nan_fill = True
        filled = _diagnostic_masked_ocean(field, ocean, name)
        if name == "monthly_temperature_c":
            temperature = filled
        elif name == "monthly_wind_x_m_s":
            wind_x = filled
        else:
            wind_z = filled

    supplied_evaporation = monthly_evaporation_mm is not None
    if supplied_evaporation:
        if not isinstance(evaporation_provenance, str) or not evaporation_provenance.strip():
            raise ValueError("explicit monthly_evaporation_mm requires an evaporation_provenance string")
        evaporation_mm = _diagnostic_monthly_field(monthly_evaporation_mm, shape, "monthly_evaporation_mm")
        if not np.isfinite(evaporation_mm).all() or np.any(evaporation_mm < 0.0):
            raise ValueError("finite nonnegative monthly evaporation depths required")
        evaporation_source = evaporation_provenance.strip()
        land_evaporation_nature = ("caller-supplied scenario monthly depth forcing; not a finite "
                                   "soil-water inventory and not a realizable land water stock")
    else:
        evaporation_mm = None
        evaporation_source = ("ocean: uncalibrated bulk transfer "
                              "rho*Cd*max(|u|,u_min)*qsat(T)*(1-RH_ref) mapped to a monthly depth; "
                              "land: zero because no land water source was supplied")
        land_evaporation_nature = "zero; no land evaporation is invented without an explicit source"
        if recycling > 0.0:
            evaporation_source = ("ocean: uncalibrated bulk transfer "
                                  "rho*Cd*max(|u|,u_min)*qsat(T)*(1-RH_ref) mapped to a monthly depth; "
                                  "land: game-track recycling min(land_recycling_fraction * same-month local "
                                  "precipitation, bulk potential evaporation), iterated to a fixed point")
            land_evaporation_nature = ("game-track recycling of water that fell on the cell in the same month; "
                                       "never more than that precipitation, not a soil-water inventory")
    recycling_months = []

    west_east = np.array([edge in open_sides for edge in EDGES[:2]])
    open_masks = {
        "west": np.full(shape[0], bool(west_east[0])),
        "east": np.full(shape[0], bool(west_east[1])),
        "north": np.full(shape[1], bool("north" in open_sides)),
        "south": np.full(shape[1], bool("south" in open_sides)),
    }
    arrays = {name: np.full((12, *shape), np.nan) for name in DIAGNOSTIC_MONTHLY_FIELDS}
    arrays["monthly_east_faces_m_s"] = np.zeros((12, shape[0], shape[1] + 1))
    arrays["monthly_south_faces_m_s"] = np.zeros((12, shape[0] + 1, shape[1]))
    ledgers = {name: np.zeros(12) for name in DIAGNOSTIC_MONTHLY_LEDGERS}
    boundary_in = np.zeros((12, 4))
    boundary_out = np.zeros((12, 4))
    cell_area = spacing * spacing
    shared = dict(bed=bed, ocean=ocean, open_masks=open_masks, terrain_lift_enabled=terrain_lift_enabled,
                  partitioned=partitioned, periodic_x=periodic_x, spacing=spacing,
                  exterior_water=exterior_water, rain_rate=rain_rate, lift_scale=lift_scale,
                  open_sides=tuple(sorted(open_sides)), max_oro_rate=max_oro_rate,
                  row_width_factor=row_width_factor, face_width_factor=face_width_factor,
                  partition_options=partition_options, recycling=recycling,
                  recycling_tolerance=recycling_tolerance, recycling_limit=recycling_limit, gustiness=gustiness,
                  month_days=days_table)
    tasks = [dict(shared, month=month, temperature=temperature[month], wind_x=wind_x[month],
                  wind_z=wind_z[month],
                  **({} if exterior_months is None else dict(exterior_water=exterior_months[month])),
                  evaporation_speed=evaporation_speed[month] if evaporation_speed is not None else None,
                  supplied_evaporation_mm=evaporation_mm[month] if supplied_evaporation else None)
             for month in range(12)]
    for month, result in enumerate(_run_diagnostic_months(tasks, shape)):
        budget, month_evaporation_mm, faces_x, faces_z, speed, recycling_record = result
        duration = float(days_table[month] * 86400.0)
        if recycling_record is not None:
            recycling_months.append(recycling_record)
        if partitioned:
            record = budget["partition"]
            partition_months.append({key: record[key] for key in (
                "tiles", "sweeps", "internal_exchange_in_kg_s", "internal_exchange_out_kg_s",
                "internal_exchange_imbalance_kg_s")} | {"final_relative_change": record["relative_change_history"][-1]}
                | ({"relative_residual": record["relative_residual"]} if "relative_residual" in record else {}))
        arrays["monthly_temperature_c"][month] = temperature[month]
        arrays["monthly_wind_x_m_s"][month] = wind_x[month]
        arrays["monthly_wind_z_m_s"][month] = wind_z[month]
        arrays["monthly_wind_speed_m_s"][month] = speed
        arrays["monthly_precipitation_mm"][month] = budget["precipitation_kg_m2_s"] * duration
        arrays["monthly_background_precipitation_mm"][month] = budget["background_rain_kg_m2_s"] * duration
        arrays["monthly_terrain_precipitation_mm"][month] = budget["terrain_rain_kg_m2_s"] * duration
        arrays["monthly_column_water_kg_m2"][month] = budget["water_kg_m2"]
        arrays["monthly_evaporation_mm"][month] = month_evaporation_mm
        arrays["monthly_ocean_evaporation_mm"][month] = np.where(ocean, month_evaporation_mm, 0.0)
        arrays["monthly_land_evaporation_mm"][month] = np.where(ocean, 0.0, month_evaporation_mm)
        arrays["monthly_east_faces_m_s"][month] = faces_x
        arrays["monthly_south_faces_m_s"][month] = faces_z
        boundary_in[month] = budget["boundary_in_kg_s"] * duration
        boundary_out[month] = budget["boundary_out_kg_s"] * duration
        ledgers["monthly_evaporation_kg"][month] = budget["evaporation_kg_s"] * duration
        ledgers["monthly_background_precipitation_kg"][month] = budget["background_rain_kg_s"] * duration
        ledgers["monthly_terrain_precipitation_kg"][month] = budget["terrain_rain_kg_s"] * duration
        ledgers["monthly_precipitation_kg"][month] = budget["precipitation_kg_s"] * duration
        ledgers["monthly_residual_kg"][month] = budget["residual_kg_s"] * duration
        ledgers["monthly_supply_kg"][month] = (ledgers["monthly_evaporation_kg"][month]
                                               + float(np.sum(boundary_in[month])))
        ledgers["monthly_rain_sink_kg"][month] = ledgers["monthly_precipitation_kg"][month]

    arrays["annual_precipitation_mm"] = arrays["monthly_precipitation_mm"].sum(axis=0)
    scale = np.maximum.reduce((
        ledgers["monthly_evaporation_kg"] + ledgers["monthly_supply_kg"],
        ledgers["monthly_precipitation_kg"] + boundary_out.sum(axis=1), np.ones(12)))
    relative = np.abs(ledgers["monthly_residual_kg"]) / scale
    budgets = {
        "monthly_water_residual_kg": ledgers["monthly_residual_kg"],
        "monthly_boundary_in_kg": boundary_in,
        "monthly_boundary_out_kg": boundary_out,
        "maximum_relative_water_residual": float(np.max(relative)),
        "annual_precipitation_kg": float(np.sum(ledgers["monthly_precipitation_kg"])),
        "annual_precipitation_mm_mean": float(np.mean(arrays["annual_precipitation_mm"])),
        "annual_precipitation_mm_sum_over_area": (
            float(np.sum(arrays["annual_precipitation_mm"]) * cell_area) if row_width_factor is None
            else float(np.sum(arrays["annual_precipitation_mm"] * cell_area * np.asarray(row_width_factor)[:, None]))),
        "cell_area_m2": cell_area if row_width_factor is None else "spacing_m**2 * row_width_factor per row",
        "identity": ("per month at steady state: sum(precipitation*area) = sum(evaporation*area) "
                     "+ boundary_in - boundary_out, with zero initial/final storage change"),
        "monthly_residual_kg_formula": "precipitation_kg + boundary_out - evaporation_kg - boundary_in",
    }
    metadata = {
        "version": DIAGNOSTIC_RAIN_VERSION,
        "algorithm": ("twelve independent two-dimensional steady moisture budgets, one per "
                      "calendar month; no time stepping and no joint convergence"),
        "kernel_identity": STEADY_BUDGET_VERSION,
        "calendar": "noleap365" if month_days is None else "caller-supplied-month-days",
        "month_axis": list(range(1, 13)),
        "month_days": [float(value) for value in days_table],
        "month_seconds": [float(days_table[month] * 86400.0) for month in range(12)],
        "depth_to_mass": ("1 mm of water = 1 kg/m2; monthly depth = rate_kg_m2_s * "
                          "that month's seconds, never an annual-mean wind rescaled to a month"),
        "vector_convention": "X east / Z south, flow-to faces, m/s",
        "wind_definition": ("caller-supplied monthly flow wind placed directly on the shared "
                            "kernel faces; unlike solve_atmosphere no thermal pressure wind is "
                            "derived inside this entry"),
        "temperature_definition": ("caller-supplied monthly temperature echoed unchanged; only the "
                                   "optional ocean evaporation formula reads it"),
        "ocean_nan_fill": ("NaN accepted only under ocean_mask and replaced by that month's "
                           "finite-cell mean; never passed to the kernel" if ocean_nan_fill else "none"),
        "evaporation_source": evaporation_source,
        "land_evaporation_nature": land_evaporation_nature,
        "land_evaporation_from_soil_inventory": False,
        **({"land_recycling": {"fraction": recycling, "tolerance": recycling_tolerance,
                               "max_iterations": recycling_limit, "months": recycling_months,
                               "rule": "E_land = min(fraction * same-month local precipitation, bulk potential "
                                       "evaporation); fixed-point iterations of the unchanged steady kernel"}}
           if recycling > 0.0 else {}),
        **({"evaporation_gustiness_m_s": gustiness,
            "evaporation_speed_rule": "sqrt(|u|^2 + gustiness^2) replaces max(|u|, u_min) (game track)"}
           if gustiness > 0.0 else {}),
        **({"bulk_evaporation_wind_source": "explicit-speed-independent-of-transport"}
           if evaporation_speed is not None else {}),
        "ocean_evaporation_calibration": "none; declared engineering bulk transfer, not observationally calibrated",
        "exterior_water_kg_m2": exterior_water,
        "open_faces": sorted(open_sides),
        "closed_faces": [edge for edge in EDGES if edge not in open_sides],
        "background_rain_rate_s_inv": rain_rate,
        "lift_scale_m": lift_scale,
        "terrain_lift_enabled": terrain_lift_enabled,
        "terrain_lift_definition": ("h=max(bed,0) upslope lift with phi=1-exp(-lift/lift_scale_m); "
                                    "terrain_lift_enabled=False passes a zero bed so phi is exactly zero"),
        "noise_free": ("no sample_climate, grid_rainfall, interval_seasonal_storm_rain_mm or any "
                       "other noise field is read; rain comes only from the declared evaporation, "
                       "exterior water, wind and terrain budget"),
        "product_wiring": {"world_climate_product": False, "default_world": False,
                           "river_network": False, "biome": False, "snow_ice": False},
        "capability_flags": {"monthly_steady_rain_field": True, "twelve_month_calendar": True,
                             "terrain_causal_rain": True, "independent_water_ledger": True,
                             "joint_monthly_convergence": False, "three_dimensional": False,
                             "observationally_calibrated": False, "weather_prediction": False},
        "limitations": [
            "two-dimensional single-layer steady budget per month; no vertical structure or top exchange",
            "months are solved independently, so no memory, spin-up or joint convergence is claimed",
            "no cloud, radiation or latent-heat coupling; ocean evaporation option is uncalibrated",
            "land evaporation is zero or an explicit scenario depth, never a realized soil inventory",
            "closed domain by default; open sides use one scalar exterior water column",
            "one rectangular domain per call; no chunk assembly, nodata cells or cross-window seams",
            "not wired to the world_climate product, the default world, biomes, snow/ice or the river network",
        ],
    }
    if max_oro_rate is not None:
        metadata["max_orographic_rate_s_inv"] = max_oro_rate
    if exterior_months is not None:
        metadata["exterior_water_kg_m2"] = "monthly edge-cell columns from a caller-supplied [12,z,x] array"
        metadata["exterior_water_range_kg_m2"] = [exterior_range[0], exterior_range[1]]
        metadata["limitations"] = [
            "open sides take monthly edge-cell columns from the caller-supplied array; the scalar column is not used"
            if text.startswith("closed domain by default; open sides use one scalar") else text
            for text in metadata["limitations"]]
    if partitioned:
        metadata["partition"] = {
            "version": PARTITION_VERSION, "periodic_x": periodic_x,
            "row_metric": row_width_factor is not None, "options": partition_options, "months": partition_months,
            "method": ("tiles exchange border water columns and bed heights until the largest relative column "
                       "change is within tolerance; same unique steady state as one whole-domain solve"),
        }
        metadata["limitations"] = [item for item in metadata["limitations"]
                                   if not item.startswith("one rectangular domain per call")] + [
            "partitioned: tiles converge to the whole-domain solution within the stated tolerance; "
            "periodic x wraps one row of faces; the row metric scales east-west lengths by cos(latitude)"]
        if partition_options.get("solver") == "sweep":
            from terrain_pipeline.atmosphere_moisture_sweep import SWEEP_VERSION
            metadata["partition"].update(
                version=SWEEP_VERSION,
                method=("whole-domain operator (periodic x and row metric included) solved by Gauss-Seidel "
                        "cycles of four ordered sweeps until the largest relative column change is within "
                        "tolerance; same unique steady state, no tiles"))
    return {"arrays": arrays, "budgets": budgets, "ledgers": ledgers, "metadata": metadata}
