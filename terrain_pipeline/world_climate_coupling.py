"""Source-bound dual-grid exchange and staged transient climate coordination.

The existing ocean and cut-cell air solvers own their physics. This module owns
grid support, exchange, calendar phases and completed-stage restart boundaries.
"""
from __future__ import annotations

from copy import deepcopy
import time

import numpy as np
from scipy.sparse import coo_matrix

from terrain_pipeline import world_climate as base
from terrain_pipeline.common_infra import array_sha256, identity

VERSION = 'regional-dual-grid-layered-climate-1'


def _exact_factor(source, spacing):
    ratio = spacing / source['spacing_m']
    factor = int(round(ratio))
    if factor < 1 or not np.isclose(ratio, factor, rtol=0., atol=1.e-12):
        raise ValueError('Dual grid spacing must be an exact native-grid multiple')
    if any(n % factor for n in np.shape(source['elevation_m'])):
        raise ValueError('Dual grid must tile the complete native source')
    return factor


class AreaExchange:
    """Wet-area overlap through the common native cells; no nesting assumed."""

    def __init__(self, ocean_mask, ocean_factor, atmosphere_factor, spacing_m):
        wet = np.asarray(ocean_mask, bool)
        nz, nx = wet.shape
        if any(n % f for n in wet.shape for f in (ocean_factor, atmosphere_factor)):
            raise ValueError('Exchange grids must tile their common native support')
        self.ocean_shape = (nz // ocean_factor, nx // ocean_factor)
        self.atmosphere_shape = (nz // atmosphere_factor, nx // atmosphere_factor)
        z, x = np.nonzero(wet)
        row = (z // atmosphere_factor) * self.atmosphere_shape[1] + x // atmosphere_factor
        col = (z // ocean_factor) * self.ocean_shape[1] + x // ocean_factor
        self.overlap_m2 = coo_matrix((np.full(len(z), spacing_m**2), (row, col)),
            shape=(np.prod(self.atmosphere_shape), np.prod(self.ocean_shape))).tocsr()
        self.air_wet_area_m2 = np.asarray(self.overlap_m2.sum(axis=1)).ravel()
        self.sea_wet_area_m2 = np.asarray(self.overlap_m2.sum(axis=0)).ravel()

    def sst_to_atmosphere(self, field, dry_reference):
        values = np.asarray(field, float)
        flat = values.reshape((-1, np.prod(self.ocean_shape)))
        wet = self.sea_wet_area_m2 > 0.
        if not np.isfinite(flat[:, wet]).all():
            raise ValueError('Nonfinite SST on actual ocean support')
        totals = (self.overlap_m2 @ np.where(wet[None], flat, 0.).T).T
        result = np.broadcast_to(dry_reference, (*values.shape[:-2], *self.atmosphere_shape)).copy()
        np.divide(totals, self.air_wet_area_m2, out=result.reshape(totals.shape),
            where=self.air_wet_area_m2 > 0.)
        return result

    def wind_to_ocean(self, field):
        values = np.asarray(field, float)
        flat = values.reshape((-1, np.prod(self.atmosphere_shape)))
        if not np.isfinite(flat).all():
            raise ValueError('Nonfinite atmospheric wind')
        totals = (self.overlap_m2.T @ flat.T).T
        result = np.zeros_like(totals)
        np.divide(totals, self.sea_wet_area_m2, out=result, where=self.sea_wet_area_m2 > 0.)
        return result.reshape((*values.shape[:-2], *self.ocean_shape))


def prepare_context(source, config, references=None):
    cfg = base._config(config)
    bed, wet = base._source(source, cfg)
    of = _exact_factor(source, cfg['ocean_spacing_m'])
    af = _exact_factor(source, cfg['atmosphere_spacing_m'])
    single = {k: v for k, v in cfg.items() if k not in ('ocean_spacing_m', 'atmosphere_spacing_m')}
    sea = base.prepare_context(source, dict(single, macro_spacing_m=cfg['ocean_spacing_m']), references)
    air = base.prepare_context(source, dict(single, macro_spacing_m=cfg['atmosphere_spacing_m']), references)
    # Air cells have a single declared surface type. Keep positive land relief
    # averaged over the entire cell, including the lost coastal/island area.
    blocks = (bed.shape[0] // af, af, bed.shape[1] // af, af)
    air['ocean_mask'] = air['ocean_fraction'] >= .5
    mean_height = np.maximum(bed, 0.).reshape(blocks).mean(axis=(1, 3))
    air['bed_m'] = np.where(air['ocean_mask'], -0.01, mean_height)
    expanded_wet = np.repeat(np.repeat(air['ocean_mask'], af, axis=0), af, axis=1)
    expanded_height = np.repeat(np.repeat(np.maximum(air['bed_m'], 0.), af, axis=0), af, axis=1)
    loss = dict(native_land_cells_lost_to_ocean=int((~wet & expanded_wet).sum()),
        native_ocean_cells_lost_to_land=int((wet & ~expanded_wet).sum()),
        mixed_atmosphere_cells=int(((air['ocean_fraction'] > 0.) & (air['ocean_fraction'] < 1.)).sum()),
        maximum_positive_relief_loss_m=float(np.maximum(np.maximum(bed, 0.)-expanded_height, 0.).max()),
        surface_rule='ocean if wet area >= 50%; land elevation is cell mean of native positive elevation')
    return dict(ocean=sea, atmosphere=air,
        exchange=AreaExchange(wet, of, af, source['spacing_m']), terrain_loss=loss,
        unresolved_split_ocean_blocks=sea['unresolved_split_ocean_blocks'],
        reference=sea['reference'], reference_identity=sea['reference_identity'])


def plan_context(source, config, references=None, *, file_backed_diagnostics=False):
    from terrain_pipeline.atmosphere_layered import air_graph_counts, GRID_FIELDS
    cfg = base._config(config)
    context = prepare_context(source, cfg, references)
    air, sea = context['atmosphere'], context['ocean']
    counts = air_graph_counts(air['bed_m'], cfg['layered_atmosphere']['layer_edges_m'])
    n, f = counts['air_cells'], counts['internal_air_faces']
    ac, oc = air['bed_m'].size, sea['bed_m'].size
    archive = int((49*n+len(GRID_FIELDS)*12*ac)*8+4*12*5*8)
    working = int(n*1024+f*128)
    # Ocean arrays, annual checkpoint and one active air archive overlap.
    sea_allowance = int(oc*12*8*60)
    air_phase = int(256*2**20+working+sea_allowance+
        ((5*n+len(GRID_FIELDS)*ac)*8 if file_backed_diagnostics else archive*2))
    publication = int(256*2**20+np.size(source['elevation_m'])*12*4*12+sea_allowance)
    missing = []
    if max(ac, oc) > cfg['max_macro_cells']:
        missing.append('macro-grid-exceeds-budget')
    lp = cfg['layered_atmosphere']
    if n > lp['max_air_cells'] or f > lp['max_air_faces']:
        missing.append('air-graph-exceeds-budget')
    if np.max(air['bed_m']) >= lp['layer_edges_m'][-1]:
        missing.append('air-top-below-terrain')
    if context['unresolved_split_ocean_blocks']:
        missing.append('unresolved-ocean-topology')
    return dict(schema=base.SCHEMA, algorithm=VERSION, status='ready' if not missing else 'pending-input',
        missing=missing, source_identity=source['source_identity'], world_seed=source['world_seed'],
        shape_zx=list(np.shape(source['elevation_m'])), spacing_m=float(source['spacing_m']),
        macro_shape_zx=list(air['bed_m'].shape), macro_spacing_m=air['spacing_m'], coarsening_factor=air['factor'],
        atmosphere_grid=_grid_record(air), ocean_grid=_grid_record(sea),
        estimated_peak_increment_bytes=max(air_phase, publication),
        estimated_stage_checkpoint_bytes=archive+sea_allowance,
        layered_air_plan=dict(counts, single_archive_bytes=archive, estimated_increment_bytes=air_phase,
            archive_storage='file-backed-float64' if file_backed_diagnostics else 'memory-float64'),
        unresolved_split_ocean_blocks=len(context['unresolved_split_ocean_blocks']), terrain_loss=context['terrain_loss'],
        reference_identity=context['reference_identity'], maximum_outer_cycles=cfg['max_outer_cycles'],
        requires_network=False, config=cfg)


def _grid_record(context):
    return dict(first_xz_m=context['first_xz_m'], spacing_m=context['spacing_m'],
        shape_zx=list(context['bed_m'].shape), native_factor=context['factor'])


def _close_archive(state, workspace, owner):
    if workspace is None:
        return
    mappings = {}
    for value in state.get('monthly_arrays', {}).values():
        if isinstance(value, np.memmap):
            mappings[id(value._mmap)] = value._mmap
    for mapping in mappings.values():
        mapping.close()
    base._discard_air_workspace(workspace, owner)


def compute_climate(source, config, references=None, *, initial_state=None,
        cycle_callback=None, diagnostic_directory=None, deadline=None):
    from terrain_pipeline.atmosphere_layered import solve_layered_atmosphere
    from terrain_pipeline.ocean_circulation import solve_ocean
    started, cpu = time.perf_counter(), time.process_time()
    cfg = base._config(config)
    plan = plan_context(source, cfg, references, file_backed_diagnostics=diagnostic_directory is not None)
    if plan['status'] != 'ready':
        raise ValueError('Climate preparation pending: '+str(plan['missing']))
    ctx = prepare_context(source, cfg, references)
    air_ctx, sea_ctx, exchange = ctx['atmosphere'], ctx['ocean'], ctx['exchange']
    bed, wet = base._source(source, cfg)
    binding = identity(dict(bed_m=bed, ocean_mask=wet), dict(algorithm=VERSION,
        source_identity=source['source_identity'], plate_identity=source.get('plate_identity'),
        world_seed=source['world_seed'], first_xz_m=list(source['first_xz_m']),
        spacing_m=float(source['spacing_m']), config=cfg, reference_identity=ctx['reference_identity']))
    if initial_state is not None and initial_state.get('binding') != binding:
        raise ValueError('Climate restart source/config/reference/grid binding mismatch')
    state = dict(initial_state) if initial_state is not None else dict(binding=binding,
        phase='warmup', atmosphere=None, ocean=None, winds=None, sea=None,
        air_aux=None, previous_cycle=None, convergence_history=[], stages=[])
    state['convergence_history'] = deepcopy(state['convergence_history'])
    state['stages'] = deepcopy(state['stages'])
    workspace = None

    def check_budget():
        if deadline is not None and time.perf_counter() >= deadline:
            raise base.ClimateBudgetExceeded('Climate wall budget reached; resume from last completed stage checkpoint')

    def commit(kind, stage_started):
        state['stages'].append(dict(stage=kind, cycle=len(state['convergence_history']),
            total_air_months=0 if state['atmosphere'] is None else state['atmosphere']['total_months'],
            wall_seconds=time.perf_counter()-stage_started))
        if cycle_callback is not None:
            cycle_callback(state)
        check_budget()

    while state['phase'] != 'finished':
        check_budget()
        stage_started = time.perf_counter()
        if state['phase'] == 'ocean':
            winds = {key: exchange.wind_to_ocean(value) for key, value in state['winds'].items()}
            old_sea = state['ocean']
            state['sea'] = solve_ocean(sea_ctx['bed_m'], sea_ctx['ocean_mask'],
                winds['monthly_wind_x_m_s'], winds['monthly_wind_z_m_s'], sea_ctx['latitude_deg'],
                sea_ctx['spacing_m'], monthly_reference_sst_c=sea_ctx['monthly_reference_sst_c'],
                boundary=sea_ctx['ocean_boundary'], config=dict(cfg['ocean'], max_cycles=1,
                    stop_on_convergence=False, rotation_rate_s_inv=cfg['rotation_rad_s'], max_cells=cfg['max_macro_cells']),
                initial_state=None if old_sea is None else dict(temperature_c=old_sea['temperature_c']))
            state['ocean'] = state['sea']['state']
            state['phase'] = 'atmosphere'
            commit('ocean-year', stage_started)
            continue
        warmup = state['phase'] == 'warmup'
        sst = (air_ctx['monthly_reference_sst_c'] if warmup else
            exchange.sst_to_atmosphere(state['sea']['arrays']['monthly_sea_temperature_c'], air_ctx['monthly_reference_sst_c']))
        old_air = state['atmosphere']
        old_workspace = workspace
        air = solve_layered_atmosphere(air_ctx['bed_m'], air_ctx['ocean_mask'], air_ctx['latitude_deg'],
            sst, spacing_m=air_ctx['spacing_m'], boundary=air_ctx['atmosphere_boundary'],
            parameters=dict(cfg['atmosphere'], months_to_run=1, rotation_rate_s_inv=cfg['rotation_rad_s']),
            layered_parameters=cfg['layered_atmosphere'], initial_state=old_air,
            allow_new_forcing=True, diagnostic_directory=diagnostic_directory)
        workspace = air.get('_diagnostic_directory')
        state['atmosphere'] = air['state']
        state['air_aux'] = dict(metadata=air['metadata'], budgets=air['budgets'],
            arrays={key: value for key, value in air['arrays'].items() if key not in air['state']['monthly_arrays']})
        # Alias winds in aux point into the archive; reconstruct at publication
        # instead of retaining a second copy of monthly arrays in checkpoints.
        for key in ('monthly_wind_x_m_s', 'monthly_wind_z_m_s', 'monthly_column_water_kg_m2'):
            state['air_aux']['arrays'].pop(key, None)
        if air['state']['month_index'] == 0:
            state['winds'] = {key: np.array(air['arrays'][key], copy=True)
                for key in ('monthly_wind_x_m_s', 'monthly_wind_z_m_s')}
            if warmup:
                state['phase'] = 'ocean'
            else:
                current = {key: np.array(air['arrays'][key], copy=True) for key in
                    ('monthly_temperature_c', 'monthly_precipitation_mm', 'monthly_wind_x_m_s', 'monthly_wind_z_m_s')}
                current['monthly_sea_temperature_c'] = state['sea']['arrays']['monthly_sea_temperature_c']
                previous = state['previous_cycle']
                changes = None if previous is None else base._changes(current, previous, sea_ctx['ocean_mask'], cfg)
                converged = changes is not None and all(changes[key] <= limit for key, limit in (
                    ('monthly_temperature_c', cfg['temperature_tolerance_c']),
                    ('monthly_sea_temperature_c', cfg['temperature_tolerance_c']),
                    ('monthly_wind_vector_m_s', cfg['wind_tolerance_m_s']),
                    ('monthly_precipitation_mm', cfg['precipitation_relative_tolerance'])))
                state['convergence_history'].append(dict(cycle=len(state['convergence_history'])+1,
                    changes_p95=changes, converged=converged))
                state['previous_cycle'] = current
                state['phase'] = 'finished' if converged or len(state['convergence_history']) >= cfg['max_outer_cycles'] else 'ocean'
            if state['phase'] == 'ocean':
                state['atmosphere'] = dict(state['atmosphere'], monthly_arrays={})
                state['air_aux'] = None
        commit('warmup-month' if warmup else 'atmosphere-month', stage_started)
        if old_air is not None:
            _close_archive(old_air, old_workspace, diagnostic_directory)
        if state['phase'] == 'ocean':
            _close_archive(air['state'], workspace, diagnostic_directory)
            workspace = None
        del air
    check_budget()
    result = _publish(source, cfg, ctx, state)
    result['metadata']['costs'] = dict(wall_seconds=time.perf_counter()-started, cpu_seconds=time.process_time()-cpu)
    check_budget()
    return result


def _publish(source, cfg, ctx, state):
    from terrain_pipeline.climate_classification import classify_climate, monsoon_diagnostics
    ac, oc = ctx['atmosphere'], ctx['ocean']
    bed, wet = base._source(source, cfg)
    air_arrays = dict(state['atmosphere']['monthly_arrays'], **state['air_aux']['arrays'])
    air_arrays.update(monthly_wind_x_m_s=air_arrays['monthly_wind10_x_m_s'],
        monthly_wind_z_m_s=air_arrays['monthly_wind10_z_m_s'],
        monthly_column_water_kg_m2=air_arrays['monthly_mean_column_water_kg_m2'])
    sea = state['sea']
    arrays = {key: base._resample(air_arrays[key], bed.shape, ac['factor']).astype(np.float32)
        for key in ('monthly_temperature_c', 'monthly_precipitation_mm', 'monthly_wind_x_m_s', 'monthly_wind_z_m_s')}
    coarse_height = base._resample(np.maximum(ac['bed_m'], 0.), bed.shape, ac['factor'])
    arrays['monthly_temperature_c'] -= (cfg['atmosphere'].get('lapse_rate_c_per_m', .0065)
        *(np.maximum(bed, 0.)-coarse_height)*(~wet))[None]
    for key in ('monthly_current_x_m_s', 'monthly_current_z_m_s', 'monthly_sea_temperature_c'):
        arrays[key] = np.where(wet[None], base._resample(np.nan_to_num(sea['arrays'][key], nan=0.),
            bed.shape, oc['factor'], order=0), np.nan).astype(np.float32)
    lat, lon = base.spatial_fields(bed.shape, source['first_xz_m'], source['spacing_m'], cfg)
    arrays.update(latitude_deg=lat.astype(np.float32), longitude_deg=lon.astype(np.float32),
        ocean_mask=wet, valid_mask=np.ones(bed.shape, bool))
    classified = classify_climate(arrays['monthly_temperature_c'], arrays['monthly_precipitation_mm'], lat, ocean_mask=wet)
    arrays.update(classified['arrays'])
    monsoon = monsoon_diagnostics(arrays['monthly_precipitation_mm'], arrays['monthly_wind_x_m_s'],
        arrays['monthly_wind_z_m_s'], lat, valid_mask=~wet)
    arrays.update(monsoon['arrays'])
    for key in ('temperature_c', 'wind_x_m_s', 'wind_z_m_s', 'sea_temperature_c'):
        arrays[key] = np.sum(arrays['monthly_'+key]*base.MONTH_DAYS[:, None, None], axis=0)/365.
    history = state['convergence_history']
    converged = bool(history[-1]['converged'])
    metadata = dict(schema=base.SCHEMA, algorithm=VERSION, status='complete' if converged else 'candidate-unconverged',
        identity=None, binding=state['binding'], world_seed=source['world_seed'], source_identity=source['source_identity'],
        plate_identity=source.get('plate_identity'), terrain_sha256=array_sha256(bed),
        first_xz_m=list(source['first_xz_m']), spacing_m=float(source['spacing_m']), shape_zx=list(bed.shape),
        macro_grid=_grid_record(ac), atmosphere_grid=_grid_record(ac), ocean_grid=_grid_record(oc),
        exchange_rules=dict(support='common native wet-cell area overlap; non-nested grids',
            sst='ocean-area weighted; dry air cells use explicit reference SST',
            wind='vector components averaged on actual overlapping native ocean area',
            native_spacing_m=float(source['spacing_m'])), terrain_loss=ctx['terrain_loss'],
        config=cfg, reference_identity=ctx['reference_identity'], reference=ctx['reference'],
        spatial_context=dict(kind='fictional-earth-like-regional-equirectangular', earth_reference_location=None,
            axes='X east/Z south, arrays[z,x]', north_south_wrap=False, inherit_plate_periodicity=False,
            latitude_range_deg=[float(lat.min()), float(lat.max())], reference_latitude_deg=cfg['reference_latitude_deg'],
            reference_longitude_deg=cfg['reference_longitude_deg'], radius_m=cfg['radius_m'],
            rotation_rad_s=cfg['rotation_rad_s'], axial_tilt_deg=23.44),
        semantics='idealized_monthly_climatology', calendar='noleap365', month_days=base.MONTH_DAYS.tolist(),
        climate_state_role='forcing-scenario-not-native-stock-owner',
        downscaling='2km publication is not 2km climate resolution; one native-minus-air-grid lapse correction; precipitation derived from coarse air without extra terrain uplift; ocean nearest on original wet support',
        convergence=dict(converged=converged, history=history), ocean=sea['metadata'], atmosphere=state['air_aux']['metadata'],
        classification=classified['metadata'], monsoon=monsoon['metadata'],
        capability_flags=dict(real_wind_driven_rotating_ocean=True, conservative_heat_advection=True,
            land_sea_thermal_response=True, finite_moisture_transport=True, complete_koppen_30=True,
            observationally_calibrated=False, global_infinite_circulation=False))
    def numerical(value):
        if isinstance(value, dict):
            return {str(k): numerical(v) for k, v in value.items() if k not in ('costs', 'identity') and not str(k).endswith('_seconds')}
        if isinstance(value, (list, tuple)):
            return [numerical(v) for v in value]
        return value
    metadata['identity'] = identity(arrays, numerical(metadata))
    def physical(context):
        return {key: context[key] for key in ('bed_m', 'ocean_mask', 'ocean_fraction', 'latitude_deg', 'atmosphere_boundary')}
    return dict(arrays=arrays, metadata=metadata, state=state,
        diagnostics=dict(atmosphere=air_arrays, ocean=sea['arrays'], context=dict(atmosphere=physical(ac),
            ocean=physical(oc), exchange=dict(monthly_sst_on_atmosphere_c=ctx['exchange'].sst_to_atmosphere(
                sea['arrays']['monthly_sea_temperature_c'], ac['monthly_reference_sst_c'])))),
        budgets=dict(atmosphere=state['air_aux']['budgets'], ocean=sea.get('budgets', {})))
