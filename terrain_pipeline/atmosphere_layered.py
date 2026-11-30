"""Monthly climate coordinator for absolute-height cut-cell air and vapor.

The air graph resolves a linear dry thermal response; its temperature profile
remains prescribed. Soil and thermal memory belong to this forcing scenario,
not to the native environment. This is an explicitly selected engineering
backend, with no air enthalpy or latent-heat feedback claimed.
"""
from __future__ import annotations

from dataclasses import asdict, dataclass
import hashlib
import json
from collections.abc import Mapping
from pathlib import Path
import tempfile

import numpy as np
from scipy.ndimage import gaussian_filter

from terrain_pipeline.atmosphere_climate import (
    EDGES, _boundary, _parameters, _state_field, _gradient,
    daily_mean_insolation_w_m2, saturation_specific_humidity,
)
from terrain_pipeline.atmosphere_layered_moisture import LayeredMoistureStep
from terrain_pipeline.climate_classification import MONTH_DAYS, monsoon_diagnostics

VERSION = 'cut-cell-thermal-moisture-1'


@dataclass(frozen=True)
class LayeredParameters:
    layer_edges_m: tuple = tuple(float(v) for v in range(0, 10001, 500))
    top_open: bool = True
    thermal_forcing: bool = True
    thermal_decay_depth_m: float = 2200.
    temperature_anomaly_profile: str = 'uniform'
    max_air_cells: int = 4000000
    max_air_faces: int = 12000000

    def __post_init__(self):
        edges = np.asarray(self.layer_edges_m, float)
        if (edges.ndim != 1 or len(edges) < 2 or not np.isfinite(edges).all()
                or edges[0] != 0. or np.any(np.diff(edges) <= 0.)):
            raise ValueError('Layer edges must increase from sea level zero')
        if self.temperature_anomaly_profile not in ('uniform', 'decay'):
            raise ValueError('temperature_anomaly_profile must be uniform or decay')
        if not np.isfinite(self.thermal_decay_depth_m) or self.thermal_decay_depth_m <= 0.:
            raise ValueError('Positive finite thermal decay depth required')
        if type(self.top_open) is not bool or type(self.thermal_forcing) is not bool:
            raise ValueError('Explicit boolean top_open and thermal_forcing required')
        for value in (self.max_air_cells, self.max_air_faces):
            if type(value) is not int or value < 1:
                raise ValueError('Positive integer air graph budgets required')


def _layered_parameters(value):
    if value is None:
        return LayeredParameters()
    if isinstance(value, LayeredParameters):
        return value
    if isinstance(value, Mapping):
        return LayeredParameters(**value)
    raise ValueError('LayeredParameters or a parameter mapping required')


def air_graph_counts(bed_m, layer_edges_m):
    """Count true air cells/shared faces without constructing the sparse graph."""
    bed = np.maximum(np.asarray(bed_m, float), 0.)
    edges = np.asarray(layer_edges_m, float)
    cells = faces = previous = 0
    for low, high in zip(edges[:-1], edges[1:]):
        present = bed < high
        count = int(present.sum())
        faces += int((present[:, :-1] & present[:, 1:]).sum())
        faces += int((present[:-1] & present[1:]).sum())
        # Every air cell in the previous layer continues into this layer.
        faces += previous
        previous = count
        cells += count
    return dict(air_cells=cells, internal_air_faces=faces)


def _low_wind(flow, bed, depth_m):
    """Area-weight opposing faces, then volume-average the lowest depth_m."""
    k, z, x = flow['cell_kzx'].T
    column = z * bed.shape[1] + x
    thickness = flow['cell_thickness_m']
    upper = flow['cell_height_m'] + thickness / 2.
    lower = upper - thickness
    low_volume = np.maximum(np.minimum(upper, bed[z, x]+depth_m)-lower, 0.)
    denominator = np.bincount(column, weights=low_volume, minlength=bed.size)
    velocities = []
    for direction in ('x', 'z'):
        cell_velocity = flow['cell_velocity_'+direction+'_m_s']
        velocities.append((np.bincount(column, weights=cell_velocity*low_volume,
            minlength=bed.size)/denominator).reshape(bed.shape))
    return velocities


GRID_FIELDS = (
    'monthly_temperature_c', 'monthly_precipitation_mm', 'monthly_resolved_precipitation_mm',
    'monthly_wind10_x_m_s', 'monthly_wind10_z_m_s',
    'monthly_transport_wind_x_m_s', 'monthly_transport_wind_z_m_s',
    'monthly_land_surface_temperature_c', 'monthly_land_sea_contrast_c',
    'monthly_reference_temperature_c', 'monthly_initial_column_water_kg_m2',
    'monthly_final_column_water_kg_m2', 'monthly_mean_column_water_kg_m2',
    'monthly_evaporation_mm', 'monthly_land_evaporation_mm', 'monthly_ocean_evaporation_mm',
    'monthly_unused_evaporation_cap_mm', 'monthly_initial_soil_water_mm',
    'monthly_final_soil_water_mm', 'monthly_runoff_mm',
    'monthly_initial_land_heat_j_m2', 'monthly_final_land_heat_j_m2',
    'monthly_net_land_heat_input_j_m2', 'monthly_absorbed_shortwave_w_m2',
    'monthly_onshore_moisture_flux_kg_m_s',
)


def _archive(state, shape, cells, ocean, available, directory=None):
    def allocate(name, dimensions):
        if directory is None:
            return np.full(dimensions, np.nan)
        value = np.lib.format.open_memmap(directory/(name+'.npy'), mode='w+',
            dtype=np.float64, shape=dimensions)
        value[:] = np.nan
        value.flush()
        return value

    old = state.get('monthly_arrays', {})
    specifications = {name: (12, *shape) for name in GRID_FIELDS}
    for name in ('monthly_boundary_moisture_in_kg', 'monthly_boundary_moisture_out_kg',
                 'monthly_boundary_air_in_kg', 'monthly_boundary_air_out_kg'):
        specifications[name] = (12, 5)
    for name in ('monthly_initial_air_specific_humidity', 'monthly_final_air_specific_humidity',
                 'monthly_sum_step_final_air_specific_humidity', 'monthly_cell_precipitation_kg',
                 'monthly_pressure_potential_m2_s2'):
        specifications[name] = (12, cells)
    # Adjacent monthly initial/final stocks are the same physical inventory.
    # Store thirteen month boundaries, retaining both public [12,N] views.
    history = allocate('air_month_boundaries', (13, cells))
    initial_name = 'monthly_initial_air_specific_humidity'
    final_name = 'monthly_final_air_specific_humidity'
    if old and initial_name in old and final_name in old:
        initial = np.asarray(old[initial_name])
        final = np.asarray(old[final_name])
        consecutive = available[1:] & available[:-1]
        if (initial.shape == (12, cells) and final.shape == (12, cells)
                and not np.array_equal(initial[1:][consecutive], final[:-1][consecutive])):
            raise ValueError('Discontinuous layered restart month-boundary humidity')
    arrays = {}
    for name, expected in specifications.items():
        if old and name not in old:
            raise ValueError('Missing layered restart monthly array '+name)
        if name in (initial_name, final_name):
            value = history[:12] if name == initial_name else history[1:]
            if old:
                if np.shape(old[name]) != expected:
                    raise ValueError('Invalid layered restart monthly array '+name)
                value[:] = old[name]
        else:
            value = allocate(name, expected)
            if old:
                if np.shape(old[name]) != expected:
                    raise ValueError('Invalid layered restart monthly array '+name)
                value[:] = old[name]
        if value.shape != expected:
            raise ValueError('Invalid layered restart monthly array '+name)
        if old:
            selected = value[available]
            if name == 'monthly_land_surface_temperature_c':
                selected = selected[:, ~ocean]
            if not np.isfinite(selected).all():
                raise ValueError('Nonfinite available restart monthly array '+name)
        arrays[name] = value
        if isinstance(value, np.memmap):
            value.flush()
    return arrays


def _working_progress(directory, **record):
    if directory is not None:
        temporary = directory/'progress.tmp'
        temporary.write_text(json.dumps(record, allow_nan=False), encoding='utf-8')
        temporary.replace(directory/'progress.json')


def solve_layered_atmosphere(bed_m, ocean_mask, latitude_deg, monthly_sst_c, *,
        spacing_m, boundary, parameters=None, layered_parameters=None,
        initial_state=None, allow_new_forcing=False, diagnostic_directory=None):
    """Advance actual calendar months with exact month-boundary restoration.

    Changed SST/exterior forcing can explicitly warm-start only at January.
    Air q, finite soil water, and land temperature are retained on that path.
    Array diagnostics archive true kg stocks and transfers, without labelling
    resolved condensate as the old three empirical precipitation components.
    An explicit diagnostic_directory backs monthly archives with ordinary
    float64 NPY mappings; callers own its lifetime until arrays are released.
    """
    from terrain_pipeline.atmosphere_airflow import AirDomain

    p, lp = _parameters(parameters), _layered_parameters(layered_parameters)
    bed = np.asarray(bed_m, float)
    raw_ocean = np.asarray(ocean_mask)
    if (bed.ndim != 2 or min(bed.shape) < 1 or not np.isfinite(bed).all()
            or raw_ocean.shape != bed.shape or not np.isin(raw_ocean, (0, 1)).all()):
        raise ValueError('Finite bed [z,x] and matching boolean ocean mask required')
    if not np.isfinite(spacing_m) or spacing_m <= 0.:
        raise ValueError('Positive finite spacing_m required')
    ocean = raw_ocean.astype(bool)
    land = ~ocean
    latitude = np.broadcast_to(np.asarray(latitude_deg, float), bed.shape)
    if not np.isfinite(latitude).all() or np.any(abs(latitude) > 90.):
        raise ValueError('Finite latitude in [-90,90] required')
    sst = np.asarray(monthly_sst_c, float)
    if sst.shape != (12, *bed.shape) or not np.isfinite(sst[:, ocean]).all():
        raise ValueError('Twelve monthly SST grids finite on ocean required')
    height = np.maximum(bed, 0.)
    if np.any(height >= lp.layer_edges_m[-1]):
        raise ValueError('Layer top must exceed every terrain height')
    background, open_masks, boundary_spec = _boundary(boundary, bed.shape)
    reference = background['monthly_temperature_c']
    state = {} if initial_state is None else initial_state
    if not isinstance(state, Mapping) or (state and state.get('version') != VERSION):
        raise ValueError('Layered atmospheric restart version mismatch')
    if state:
        required = {'month_index', 'total_months', 'completed_years', 'land_temperature_c',
            'soil_water_mm', 'air_specific_humidity', 'available_months', 'monthly_arrays',
            'monthly_flow_metadata', 'static_identity', 'forcing_identity'}
        if not required.issubset(state):
            raise ValueError('Missing required layered restart state: '+str(sorted(required-set(state))))
    month_index = state.get('month_index', 0)
    total_months = state.get('total_months', 0)
    if (type(month_index) is not int or not 0 <= month_index < 12
            or type(total_months) is not int or total_months < 0
            or total_months % 12 != month_index):
        raise ValueError('Invalid restart calendar phase')
    if state and (type(state['completed_years']) is not int or state['completed_years'] != total_months//12):
        raise ValueError('Inconsistent restart completed year count')
    physics = asdict(p)
    for key in ('months_to_run', 'maximum_monthly_steps'):
        physics.pop(key)
    static_hash = hashlib.sha256(json.dumps(dict(version=VERSION, shape=bed.shape,
        spacing_m=float(spacing_m), parameters=physics, layered=asdict(lp),
        boundary_provenance=boundary_spec['provenance']), sort_keys=True).encode())
    for value in (bed, ocean, latitude, *(open_masks[e] for e in EDGES)):
        static_hash.update(np.ascontiguousarray(value).tobytes())
    static_identity = static_hash.hexdigest()
    forcing_hash = hashlib.sha256()
    for value in (np.where(ocean[None], sst, 0.), *(background[n] for n in sorted(background))):
        forcing_hash.update(np.ascontiguousarray(value).tobytes())
    forcing_identity = forcing_hash.hexdigest()
    if state and state.get('static_identity') != static_identity:
        raise ValueError('Layered restart source/grid/physics/boundary identity mismatch')
    changed = bool(state and state.get('forcing_identity') != forcing_identity)
    if changed and (not allow_new_forcing or month_index != 0):
        raise ValueError('Changed atmospheric forcing requires explicit full-year warm start')
    temperature = _state_field(state, 'land_temperature_c',
        reference[0]-p.lapse_rate_c_per_m*height, bed.shape)
    soil = _state_field(state, 'soil_water_mm',
        np.where(land, p.initial_soil_water_mm, 0.), bed.shape, nonnegative=True)
    if np.any(soil[land] > p.soil_storage_capacity_mm) or np.any(soil[ocean] != 0.):
        raise ValueError('Restart soil outside finite land storage')
    available = np.asarray(state.get('available_months', np.zeros(12, bool))).copy()
    if available.shape != (12,) or available.dtype.kind != 'b':
        raise ValueError('Invalid restart monthly availability')
    if month_index and (not np.array_equal(available, np.arange(12) < month_index)
                        or not state.get('monthly_arrays')):
        raise ValueError('Midyear restart needs the preceding monthly archive')
    domain = AirDomain(height, spacing_m=spacing_m, layer_edges_m=lp.layer_edges_m,
        open_masks=open_masks, top_open=lp.top_open,
        max_cells=lp.max_air_cells, max_faces=lp.max_air_faces)
    heat_capacity = (p.land_heat_capacity_j_m2_k if p.land_sea_heat_capacity_contrast
                     else p.ocean_heat_capacity_j_m2_k)
    solar = daily_mean_insolation_w_m2(latitude)
    anomaly = p.shortwave_absorptivity*(solar-np.sum(solar*MONTH_DAYS[:, None, None], axis=0)/365.)
    sigma = p.coastal_mixing_scale_m/spacing_m
    nearby_ocean = gaussian_filter(ocean.astype(float), sigma=sigma, mode='nearest')
    exchange = p.coastal_heat_exchange_w_m2_k*nearby_ocean
    feedback = p.radiative_feedback_w_m2_k+exchange
    coast_x, coast_z = _gradient(gaussian_filter(land.astype(float), 1., mode='nearest'), spacing_m)
    norm = np.hypot(coast_x, coast_z)
    coast_x = np.divide(coast_x, norm, out=np.zeros_like(bed), where=norm > 0.)
    coast_z = np.divide(coast_z, norm, out=np.zeros_like(bed), where=norm > 0.)
    area = float(spacing_m**2)
    q = arrays = None
    storage = None
    monthly_flow_metadata = list(state.get('monthly_flow_metadata', [None]*12))
    if len(monthly_flow_metadata) != 12:
        raise ValueError('Invalid monthly flow metadata')
    for offset in range(p.months_to_run):
        month = (month_index+offset) % 12
        _working_progress(storage, stage='airflow', month=month+1,
            completed_months_before_call=total_months, completed_months_this_call=offset)
        if month == 0:
            available[:] = False
        duration = float(MONTH_DAYS[month]*86400.)
        steps = int(np.ceil(duration/p.moisture_step_s))
        if steps > p.maximum_monthly_steps:
            raise ValueError('Atmospheric monthly step budget exceeded')
        dt = duration/steps
        nearby_sst = gaussian_filter(np.where(ocean, sst[month], 0.), sigma=sigma, mode='nearest')
        nearby_sst = np.divide(nearby_sst, nearby_ocean, out=reference[month].copy(), where=nearby_ocean > 1e-12)
        equilibrium = ((p.radiative_feedback_w_m2_k*reference[month]+exchange*nearby_sst+anomaly[month])
                       /feedback-p.lapse_rate_c_per_m*height)
        initial_temperature = temperature.copy()
        decay = np.exp(-feedback*duration/heat_capacity)
        final_temperature = equilibrium+(temperature-equilibrium)*decay
        mean_temperature = equilibrium+(temperature-equilibrium)*(1.-decay)/(feedback*duration/heat_capacity)
        temperature = np.where(land, final_temperature, sst[month])
        surface = np.where(ocean, sst[month], mean_temperature)
        flow = domain.solve(
            p.transport_to_surface_wind_ratio*background['monthly_wind_x_m_s'][month],
            p.transport_to_surface_wind_ratio*background['monthly_wind_z_m_s'][month],
            reference[month], surface, damping_s_inv=p.wind_damping_s_inv,
            lapse_rate_c_per_m=p.lapse_rate_c_per_m,
            thermal_decay_depth_m=lp.thermal_decay_depth_m, thermal_forcing=lp.thermal_forcing)
        k, z, x = flow['cell_kzx'].T
        column = z*bed.shape[1]+x
        count = len(k)
        if arrays is None:
            if diagnostic_directory is not None:
                parent = Path(diagnostic_directory)
                parent.mkdir(parents=True, exist_ok=True)
                storage = Path(tempfile.mkdtemp(prefix='air-', dir=parent))
            arrays = _archive(state, bed.shape, count, ocean,
                np.asarray(state.get('available_months', np.zeros(12, bool))), storage)
            mass = p.air_density_kg_m3*flow['cell_volume_m3']
            surface_indices = np.full(bed.size, count, dtype=np.int64)
            np.minimum.at(surface_indices, column, np.arange(count))
            if np.any(surface_indices == count):
                raise ValueError('Every terrain column must have actual air support')
            initial_q = (background['monthly_relative_humidity'][month, z, x]
                * saturation_specific_humidity(reference[month, z, x]
                    -p.lapse_rate_c_per_m*flow['cell_height_m'],
                    p.reference_pressure_pa*np.exp(-flow['cell_height_m']/8400.)))
            q = _state_field(state, 'air_specific_humidity', initial_q, (count,), nonnegative=True)
            del initial_q
        low_x, low_z = _low_wind(flow, height, p.effective_moisture_layer_depth_m)
        wind_x, wind_z = low_x/p.transport_to_surface_wind_ratio, low_z/p.transport_to_surface_wind_ratio
        cell_height = flow['cell_height_m']
        thermal_anomaly = surface[z, x]+p.lapse_rate_c_per_m*height[z, x]-reference[month, z, x]
        if lp.temperature_anomaly_profile == 'decay':
            thermal_anomaly *= np.exp(-(cell_height-height[z, x])/lp.thermal_decay_depth_m)
        local_air = reference[month, z, x]-p.lapse_rate_c_per_m*cell_height+thermal_anomaly
        saturation = saturation_specific_humidity(local_air,
            p.reference_pressure_pa*np.exp(-cell_height/8400.))
        bc, side = flow['boundary_cell'], flow['boundary_side']
        bh = flow['boundary_height_m']
        exterior = (background['monthly_relative_humidity'][month, z[bc], x[bc]]
            * saturation_specific_humidity(reference[month, z[bc], x[bc]]-p.lapse_rate_c_per_m*bh,
                p.reference_pressure_pa*np.exp(-bh/8400.)))
        surface_qsat = saturation_specific_humidity(surface,
            p.reference_pressure_pa*np.exp(-height/8400.)).ravel()
        alpha = (dt*p.air_density_kg_m3*p.evaporation_drag_coefficient
                 *np.hypot(wind_x, wind_z)*area*np.where(land, p.land_evaporation_fraction, 1.)).ravel()
        stepper = LayeredMoistureStep(flow, dt_s=dt, density_kg_m3=p.air_density_kg_m3,
            exterior_specific_humidity=exterior, saturation_specific_humidity=saturation,
            surface_indices=surface_indices, surface_saturation_specific_humidity=surface_qsat,
            surface_exchange_kg=alpha, condensation_rate_s_inv=1./p.condensation_timescale_s,
            condensation_relative_humidity=p.condensation_relative_humidity)
        arrays['monthly_pressure_potential_m2_s2'][month] = flow['pressure_potential_m2_s2']
        boundary_flux = flow['boundary_outward_m3_s']
        flow_metadata = flow['metadata']
        # The moisture operator now owns its transport matrix. Do not retain
        # dry-flow velocities, forcing, pressure and internal Q throughout all
        # humidity steps; true static geometry remains owned by AirDomain.
        del flow
        def column_sum(value):
            return np.bincount(column, weights=value, minlength=bed.size).reshape(bed.shape)/area
        arrays['monthly_initial_air_specific_humidity'][month] = q
        arrays['monthly_initial_column_water_kg_m2'][month] = column_sum(mass*q)
        arrays['monthly_initial_soil_water_mm'][month] = soil
        rain = np.zeros(count)
        sumq = np.zeros(count)
        outgoing = np.zeros(len(bc))
        et = np.zeros(bed.shape)
        unused = np.zeros(bed.shape)
        runoff = np.zeros(bed.shape)
        energy_cap = p.shortwave_absorptivity*solar[month]*dt/2.5e6
        # Keep the finite reservoir and the min(cap,E) subtraction in kg.
        # A kg->mm roundtrip before subtraction can otherwise make an exactly
        # exhausted reservoir slightly negative on the next step.
        soil_kg = soil*area
        energy_cap_kg = energy_cap*area
        _working_progress(storage, stage='moisture', month=month+1, completed_steps=0,
            monthly_steps=steps, dt_s=dt, completed_months_before_call=total_months,
            completed_months_this_call=offset)
        for step_index in range(steps):
            cap = np.where(land, np.minimum(energy_cap_kg, soil_kg), energy_cap_kg)
            result = stepper.advance(q, cap.ravel())
            q = result['q']
            sumq += q
            rain += result['rain_kg']
            outgoing += result['boundary_out_kg']
            actual_kg = result['actual_surface_et_kg'].reshape(bed.shape)
            soil_rain_kg = np.bincount(column, weights=result['rain_kg'], minlength=bed.size).reshape(bed.shape)
            after_kg = soil_kg-np.where(land, actual_kg, 0.)+np.where(land, soil_rain_kg, 0.)
            overflow_kg = np.maximum(after_kg-p.soil_storage_capacity_mm*area, 0.)
            soil_kg = np.where(land, after_kg-overflow_kg, 0.)
            et += actual_kg/area
            unused += result['unused_surface_cap_kg'].reshape(bed.shape)/area
            runoff += overflow_kg/area
            _working_progress(storage, stage='moisture', month=month+1,
                completed_steps=step_index+1, monthly_steps=steps, dt_s=dt,
                completed_months_before_call=total_months, completed_months_this_call=offset)
        soil = soil_kg/area
        rainfall = column_sum(rain)
        mean_water = column_sum(mass*sumq/steps)
        values = dict(monthly_temperature_c=surface,
            monthly_precipitation_mm=rainfall, monthly_resolved_precipitation_mm=rainfall,
            monthly_wind10_x_m_s=wind_x, monthly_wind10_z_m_s=wind_z,
            monthly_transport_wind_x_m_s=low_x, monthly_transport_wind_z_m_s=low_z,
            monthly_land_surface_temperature_c=np.where(land, mean_temperature, np.nan),
            monthly_land_sea_contrast_c=np.where(land, mean_temperature-nearby_sst, 0.),
            monthly_reference_temperature_c=reference[month],
            monthly_final_column_water_kg_m2=column_sum(mass*q),
            monthly_mean_column_water_kg_m2=mean_water,
            monthly_evaporation_mm=et, monthly_land_evaporation_mm=np.where(land, et, 0.),
            monthly_ocean_evaporation_mm=np.where(ocean, et, 0.),
            monthly_unused_evaporation_cap_mm=unused, monthly_final_soil_water_mm=soil,
            monthly_runoff_mm=runoff,
            monthly_initial_land_heat_j_m2=np.where(land, heat_capacity*initial_temperature, 0.),
            monthly_final_land_heat_j_m2=np.where(land, heat_capacity*final_temperature, 0.),
            monthly_net_land_heat_input_j_m2=np.where(land, (p.radiative_feedback_w_m2_k
                *(reference[month]-p.lapse_rate_c_per_m*height-mean_temperature)
                +exchange*(nearby_sst-p.lapse_rate_c_per_m*height-mean_temperature)+anomaly[month])*duration, 0.),
            monthly_absorbed_shortwave_w_m2=p.shortwave_absorptivity*solar[month],
            monthly_onshore_moisture_flux_kg_m_s=mean_water*(low_x*coast_x+low_z*coast_z),
            monthly_final_air_specific_humidity=q,
            monthly_sum_step_final_air_specific_humidity=sumq,
            monthly_cell_precipitation_kg=rain)
        for name, value in values.items():
            arrays[name][month] = value
        for name, value in (
            ('monthly_boundary_moisture_in_kg', steps*stepper.boundary_in_kg),
            ('monthly_boundary_moisture_out_kg', outgoing),
            ('monthly_boundary_air_in_kg', duration*p.air_density_kg_m3*np.maximum(-boundary_flux, 0.)),
            ('monthly_boundary_air_out_kg', duration*p.air_density_kg_m3*np.maximum(boundary_flux, 0.))):
            arrays[name][month] = np.bincount(side, weights=value, minlength=5)
        monthly_flow_metadata[month] = dict(flow=flow_metadata,
            moisture_steps=steps, dt_s=dt, factorizations=stepper.factorizations,
            gmres_iterations=stepper.linear_iterations,
            maximum_scaled_residual_q=stepper.maximum_accepted_scaled_residual_q,
            maximum_specific_humidity=float(q.max()), maximum_relative_humidity=float(np.max(q/saturation)))
        del stepper, result, sumq, rain, outgoing, values
        available[month] = True
        if storage is not None:
            for value in arrays.values():
                value.flush()
            _working_progress(storage, stage='month-complete', month=month+1,
                completed_steps=steps, monthly_steps=steps,
                completed_months_before_call=total_months, completed_months_this_call=offset+1)
    next_month = (month_index+p.months_to_run) % 12
    total_months += p.months_to_run
    restart = dict(version=VERSION, static_identity=static_identity,
        forcing_identity=forcing_identity, month_index=next_month,
        total_months=total_months, completed_years=total_months//12,
        land_temperature_c=temperature.copy(), soil_water_mm=soil.copy(),
        air_specific_humidity=q.copy(), available_months=available.copy(),
        monthly_arrays=arrays, monthly_flow_metadata=monthly_flow_metadata)
    # The restart archive is shared with diagnostics, but none of the arrays
    # supplied in initial_state is changed. The annual product coordinator
    # drops this archive before retaining its physical restart stocks.
    output = dict(arrays)
    output['monthly_wind_x_m_s'] = arrays['monthly_wind10_x_m_s']
    output['monthly_wind_z_m_s'] = arrays['monthly_wind10_z_m_s']
    output['monthly_column_water_kg_m2'] = arrays['monthly_mean_column_water_kg_m2']
    output['monthly_available_mask'] = available.copy()
    output['coastality_ocean_fraction'] = nearby_ocean
    output.update(air_cell_kzx=domain.geometry['cell_kzx'], air_cell_height_m=cell_height,
        air_cell_volume_m3=domain.geometry['cell_volume_m3'], layer_edges_m=np.asarray(lp.layer_edges_m))
    full = bool(available.all())
    if full:
        monsoon = monsoon_diagnostics(arrays['monthly_precipitation_mm'],
            arrays['monthly_transport_wind_x_m_s'], arrays['monthly_transport_wind_z_m_s'], latitude)
        output.update(monsoon['arrays'])
        output['onshore_moisture_flux_kg_m_s'] = np.sum(
            arrays['monthly_onshore_moisture_flux_kg_m_s']*MONTH_DAYS[:, None, None], axis=0)/365.
    else:
        monsoon = dict(metadata=dict(status='pending-complete-twelve-month-cycle'))
    initial = arrays['monthly_initial_column_water_kg_m2'].sum((1, 2))*area
    final = arrays['monthly_final_column_water_kg_m2'].sum((1, 2))*area
    evaporated = arrays['monthly_evaporation_mm'].sum((1, 2))*area
    precipitation = arrays['monthly_precipitation_mm'].sum((1, 2))*area
    incoming = arrays['monthly_boundary_moisture_in_kg'].sum(axis=1)
    outgoing = arrays['monthly_boundary_moisture_out_kg'].sum(axis=1)
    residual = initial+evaporated+incoming-outgoing-precipitation-final
    scale = np.maximum.reduce((abs(initial), abs(final), evaporated, precipitation,
                               incoming, outgoing, np.ones(12)))
    soil_residual = (arrays['monthly_initial_soil_water_mm']-arrays['monthly_land_evaporation_mm']
        +np.where(land, arrays['monthly_precipitation_mm'], 0.)-arrays['monthly_runoff_mm']
        -arrays['monthly_final_soil_water_mm'])
    heat_residual = (arrays['monthly_initial_land_heat_j_m2']
        +arrays['monthly_net_land_heat_input_j_m2']-arrays['monthly_final_land_heat_j_m2'])
    carrier_in = arrays['monthly_boundary_air_in_kg'].sum(axis=1)
    carrier_out = arrays['monthly_boundary_air_out_kg'].sum(axis=1)
    budgets = dict(monthly_atmospheric_water_residual_kg=np.where(available, residual, np.nan),
        maximum_relative_atmospheric_water_residual=float(np.max(abs(residual[available])/scale[available])),
        maximum_absolute_atmospheric_water_residual_kg=float(np.max(abs(residual[available]))),
        monthly_fixed_air_carrier_residual_kg=carrier_in-carrier_out,
        maximum_relative_air_carrier_residual=float(np.max(abs(carrier_in[available]-carrier_out[available])
            /np.maximum(1., np.maximum(carrier_in[available], carrier_out[available])))),
        maximum_soil_residual_mm=float(np.max(abs(soil_residual[available]))),
        maximum_land_heat_residual_j_m2=float(np.max(abs(heat_residual[available]))),
        water_identity='initial_air+actual_ET+all_boundary_in-all_boundary_out-resolved_rain-final_air=0; top included once as side 4',
        soil_identity='initial_soil-actual_land_ET+land_rain-runoff-final_soil=0 per column',
        heat_identity='initial_land_heat+integrated_net_land_heat-final_land_heat=0; Celsius reference')
    return dict(arrays=output, state=restart, budgets=budgets,
        _diagnostic_directory=None if storage is None else str(storage), metadata=dict(
        version=VERSION, parameters=asdict(p), layered_parameters=asdict(lp),
        complete_twelve_month_cycle=full, completed_years=total_months//12,
        next_month_index=next_month, months_advanced=p.months_to_run,
        calendar='noleap365', month_axis=list(range(1, 13)),
        static_identity=static_identity, forcing_identity=forcing_identity, forcing_changed=changed,
        boundary_provenance=boundary_spec['provenance'], boundary_edge_order=[*EDGES, 'top'],
        boundary_edge_types={e: np.where(open_masks[e], 'open', 'closed').tolist() for e in EDGES},
        top_open=lp.top_open, monthly_flow=monthly_flow_metadata,
        air_temperature_profile=lp.temperature_anomaly_profile,
        temperature_definition='reference-lapse*actual_air_height+surface_sealevel_anomaly; optional anomaly decay over thermal_decay_depth',
        wind_definition='incident-face area mean cell velocity, actual-air-volume average over bed to bed+effective_moisture_layer_depth; divided by transport_to_surface_wind_ratio for uncalibrated 10m proxy',
        vector_convention='X east/Z south, flow-to, m/s',
        pressure_definition='nominal-midplane perturbation potential, m2/s2; algebraic extension may lie below bed; not sea-level meteorological pressure',
        rainfall_definition='resolved excess condensate from actual shared-air transport, deposited once to underlying surface; no fabricated thermal/orographic/ascent split',
        evaporation_definition='implicit E=min(soil/shortwave cap,dt*rho*Cd*low_wind10*area*land_fraction*max(qsat_surface-q_new_bottom,0)); unused cap never enters air or leaves soil',
        soil_water_ownership='finite climate recycling reservoir; not native environmental water stock',
        ocean_thermal_ownership='prescribed SST and externally supplied ocean vapor; no duplicate ocean water or heat owner',
        air_graph=air_graph_counts(height, lp.layer_edges_m), monsoon=monsoon['metadata'],
        limitations=['linear dry damped momentum; nominal pressure points and first-order curved terrain sampling',
            'prescribed air temperature, no coupled air enthalpy or condensation latent-heat response',
            'first-order implicit upwind; no added vertical turbulent mixing',
            'low-layer volume mean scaled to 10m is an engineering proxy, not observed 10m wind',
            'finite external scenario; full-world quality, vertical resolution and cost require validation']))
