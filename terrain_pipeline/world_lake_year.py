"""Replay saved liquid through stateful land buckets and connected bed lakes.

One empty-stock finite year, not equilibrium or permanent-channel certification.
Snow/ice and climate are immutable upstream inputs and are never recomputed here.
"""
from __future__ import annotations

import numpy as np

from terrain_pipeline.soil_water import monthly_biome_bucket_step

SCHEMA = 'dream-climate-lake-year-1'
MESH_SEED = 15386822478918853569
MONTH_DAYS = (31, 28, 31, 30, 31, 30, 31, 31, 30, 31, 30, 31)
PARAMETERS = ('soil_capacity_mm', 'infiltration_fraction', 'quickflow_fraction', 'et_fraction')


def land_bucket_step(liquid_mm, pet_mm, parameters, land, soil_mm):
    """Stateful extraction of TG world_climate._monthly_land_bucket L746-768.

    Same float64 operation order; no alternate runoff coefficient, drainage term
    or stock reset. Caller transfers inundated soil to lakes BEFORE masking wet.
    """
    land = np.asarray(land, bool)
    rain_input, pet, previous = [np.asarray(v, np.float64) for v in (liquid_mm, pet_mm, soil_mm)]
    if any(v.shape != land.shape or not np.isfinite(v).all() or np.any(v < 0)
           for v in (rain_input, pet, previous)):
        raise ValueError('finite nonnegative liquid/PET/soil on matching land grid required')
    if np.any(previous[~land] != 0):
        raise ValueError('wet/nonland soil must be transferred before land step')
    capacity, infiltration, quickflow, et_factor = [np.where(land, parameters[key], 0.) for key in PARAMETERS]
    if (any(v.shape != land.shape or not np.isfinite(v).all() for v in (capacity, infiltration, quickflow, et_factor))
            or np.any(capacity < 0) or np.any(et_factor < 0)
            or np.any((infiltration < 0) | (infiltration > 1))
            or np.any((quickflow < 0) | (quickflow > 1))
            or not np.allclose((infiltration + quickflow)[land], 1., rtol=0, atol=1.e-14)):
        raise ValueError('invalid biome bucket parameters')
    rain = np.where(land, rain_input, 0.)
    storage, runoff, evap, residual = monthly_biome_bucket_step(
        rain, pet, previous, capacity, infiltration, quickflow, et_factor)
    return dict(soil_mm=storage, runoff_mm=runoff, actual_et_mm=evap, residual_mm=residual)


def compute_year(geometry, liquid_mm, pet_mm, parameters, land, *, month_days=MONTH_DAYS,
                 max_wet_iterations=32, max_cells=1024, output_sink=None, cell_coords_xz_m=None,
                 max_spill_path_nodes=2000000):
    """Finite-year surface-water inventory; optional monthly sink avoids history RAM.

    Explicit monthly operator split: old wet soil -> lake; split upstream liquid
    by MONTH-START wet; dry bucket; settle; transfer newly flooded soil and settle
    until support stabilizes; then lake PET * month-start wet area, coefficient 1,
    limited by connected available lake stock. New inundation is not charged a
    full month's PET. Thus a completely dry initial month has ZERO lake ET.
    Seepage=0 is a declared boundary, not invented groundwater. Actual ET maps
    attribute connected-pool demand, not local column extraction. Hillslope Q and
    schematic CSR spill paths do not claim a unique hydraulic Q inside wet lakes.
    """
    from terrain_pipeline import world_lake_basin_geometry as core, world_graph_hydrology as gh
    drainage, _ = gh.load_terragenesis()
    if geometry.certification.get('status') != 'certified':
        raise ValueError('unresolved lake geometry; refusing publication')
    land = np.asarray(land, bool)
    shape = land.shape
    n = land.size
    if n > max_cells:
        raise ValueError('finite-year compute exceeds explicit max_cells')
    if len(shape) != 2 or geometry.bed_m.size != n:
        raise ValueError('geometry/land grid mismatch')
    liquid, pet = [np.asarray(v) for v in (liquid_mm, pet_mm)]
    if any(v.shape != (12,) + shape for v in (liquid, pet)):
        raise ValueError('matching 12-month liquid/PET required')
    days = np.asarray(month_days, np.float64)
    if days.shape != (12,) or np.any(days <= 0) or not np.isfinite(days).all():
        raise ValueError('invalid month calendar')
    if (type(max_wet_iterations) is not int or max_wet_iterations < 1
            or type(max_spill_path_nodes) is not int or max_spill_path_nodes < 1):
        raise ValueError('positive wet iteration and spill path budgets required')
    area = np.asarray(geometry.area_m2).reshape(shape)
    soil = np.zeros(shape)
    state = core.settle(geometry)
    names = ('soil_mm', 'runoff_mm', 'land_actual_et_mm', 'lake_volume_m3', 'lake_stage_m',
             'lake_depth_m', 'wet_mask', 'lake_et_demand_m3', 'soil_to_lake_m3',
             'direct_lake_liquid_m3', 'terminal_overflow_m3')
    arrays = {name: [] for name in names}
    accounts = []
    monthly_transfers = []
    hillslope_volumes = []
    hillslope_support = []
    actual_lake_et_maps = []
    spill_routes = []
    for month in range(12):
        if any(not np.isfinite(v[month]).all() or np.any(v[month] < 0) for v in (liquid, pet)):
            raise ValueError('finite nonnegative monthly liquid/PET required')
        old_soil = float(np.sum(soil * area / 1000.))
        old_lake = float(state.layer_volume_by_node_m3.sum())
        month_start_wet = state.wet_mask.reshape(shape) & land
        # Rain/PET depths use float64 monthly views, not full-year copies.
        current_liquid = np.asarray(liquid[month], np.float64)
        current_pet = np.asarray(pet[month], np.float64)
        transfers = np.where(month_start_wet, soil * area / 1000., 0.)
        soil = np.where(month_start_wet, 0., soil)
        bucket = land_bucket_step(current_liquid, current_pet, parameters, land & ~month_start_wet, soil)
        soil = bucket['soil_mm']
        direct_lake = np.where(month_start_wet, current_liquid * area / 1000., 0.)
        source = bucket['runoff_mm'] * area / 1000. + direct_lake + transfers
        state = core.settle(geometry, state, source_by_cell_m3=source)
        events = list(state.transfers)
        terminal = state.overflow_by_outlet_m3.copy()
        maximum_wet = state.wet_mask.copy() | month_start_wet.ravel()
        # Each transfer clears its soil once. Bounded support iteration is needed
        # because the extra transferred soil can itself inundate additional land.
        for _ in range(max_wet_iterations):
            inundated = state.wet_mask.reshape(shape) & land & (soil > 0)
            if not inundated.any():
                break
            extra = np.where(inundated, soil * area / 1000., 0.)
            transfers += extra
            soil = np.where(inundated, 0., soil)
            state = core.settle(geometry, state, source_by_cell_m3=extra)
            events.extend(state.transfers)
            maximum_wet |= state.wet_mask
            terminal += state.overflow_by_outlet_m3
        else:
            if np.any(state.wet_mask.reshape(shape) & land & (soil > 0)):
                raise ValueError('inundated-soil support did not stabilize; refusing publication')
        demand = np.where(month_start_wet, current_pet * area / 1000., 0.)
        state = core.settle(geometry, state, withdrawal_by_cell_m3=demand)
        terminal += state.overflow_by_outlet_m3
        actual_lake_et = float(state.actual_withdrawal_m3)
        actual_map = state.actual_withdrawal_by_cell_m3.reshape(shape)
        if output_sink is None:
            actual_lake_et_maps.append(actual_map)
            monthly_transfers.append(events)
        # Defined only on slope receiver edges before entry to any monthly wet
        # support. Source/spill paths inside the pool have no unique hydraulic Q.
        # Cut OUTGOING wet edges, not incoming edges: upstream volume reaches
        # the first wet cell but never crosses the pool on a bed receiver.
        slope_receiver = np.where(maximum_wet, -1, geometry.receiver)
        hillslope = drainage.accumulate_graph(slope_receiver, geometry.order,
            (bucket['runoff_mm'] * area / 1000.).ravel())
        support = land.ravel() & ~maximum_wet & (geometry.receiver >= 0)
        path_nodes = 0
        for event in events:
            for cell in event.path:
                path_nodes += 1
                if path_nodes > max_spill_path_nodes:
                    raise ValueError('monthly spill path node budget exceeded; refusing publication')
                support[cell] = False  # separate schematic spill layer, not complete slope-only Q
        hillslope[~support] = np.nan
        if output_sink is None:
            hillslope_volumes.append(hillslope.reshape(shape))
            hillslope_support.append(support.reshape(shape))
        land_et = float(np.sum(bucket['actual_et_mm'] * area / 1000.))
        input_m3 = float(np.sum(np.where(land, current_liquid, 0.) * area / 1000.))
        new_soil = float(np.sum(soil * area / 1000.))
        new_lake = float(state.layer_volume_by_node_m3.sum())
        residual = old_soil + old_lake + input_m3 - new_soil - new_lake - land_et - actual_lake_et - terminal.sum()
        scale = max(old_soil + old_lake + input_m3, 1.)
        if not np.isfinite(residual) or abs(residual) > 1e-9 * scale or abs(state.balance_error_m3) > 1e-9 * scale:
            raise ValueError('monthly water account failed; refusing publication')
        values = (soil, bucket['runoff_mm'], bucket['actual_et_mm'], state.volume_by_cell_m3.reshape(shape),
                  state.stage_by_cell_m.reshape(shape), np.maximum(state.stage_by_cell_m - geometry.bed_m, 0.).reshape(shape),
                  state.wet_mask.reshape(shape), demand, transfers, direct_lake, terminal.reshape(shape))
        month_values = dict(zip(names, values))
        month_values.update(hillslope_routed_volume_m3=hillslope.reshape(shape),
                            hillslope_discharge_m3_s=hillslope.reshape(shape) / (days[month] * 86400.),
                            hillslope_q_support=support.reshape(shape), lake_actual_et_m3=actual_map,
                            flow_wet_support=maximum_wet.reshape(shape))
        if output_sink is None:
            for name, value in zip(names, values):
                arrays[name].append(np.array(value, copy=True))
        else:
            output_sink(month, month_values)
        if cell_coords_xz_m is not None:
            spill_routes.append(_spill_routes([events], [maximum_wet], np.asarray(cell_coords_xz_m),
                                              [days[month]], month_index=month, max_path_nodes=max_spill_path_nodes)[0])
        accounts.append(dict(month=month + 1, liquid_input_m3=input_m3, initial_soil_m3=old_soil,
                             initial_lake_m3=old_lake, final_soil_m3=new_soil, final_lake_m3=new_lake,
                             land_et_m3=land_et, lake_et_m3=actual_lake_et,
                             lake_et_unmet_m3=float(state.unmet_withdrawal_m3),
                             soil_transfer_m3=float(transfers.sum()), terminal_overflow_m3=float(terminal.sum()),
                             residual_m3=float(residual)))
    history = {} if output_sink is not None else {**{name: np.stack(values) for name, values in arrays.items()},
                        'hillslope_routed_volume_m3': np.stack(hillslope_volumes),
                        'hillslope_discharge_m3_s': np.stack(hillslope_volumes) / (days[:, None, None] * 86400.),
                        'hillslope_q_support': np.stack(hillslope_support),
                        'lake_actual_et_m3': np.stack(actual_lake_et_maps)}
    return dict(schema=SCHEMA, status='finite-year-surface-water', publishable=True, arrays=history,
                geometry_certification=geometry.certification, geometry_identity=geometry.geometry_identity,
                geometry_node_semantics='exclusive TG single-sink pool DAG plus zero-stock terminal nodes; not merge layers',
                spill_routes=spill_routes,
                lake_actual_et_map_semantics='connected-pool demand attribution, NOT local water-column extraction',
                accounts=accounts, transfer_events=monthly_transfers,
                flow_scope='hillslope runoff to first wet cell/bed sink only; spill transfers separate; wet interior flow unknown',
                month_days=days.tolist(), initial_stocks='soil=0, lake=0; saved liquid/SWE/ice immutable',
                lake_evaporation='monthly PET engineering proxy coefficient 1; month-start wet only; availability limited',
                splitting='dry first month has zero lake ET; new wet cells not charged whole-month PET',
                monthly_geometry_scope='hillslope cuts use maximum ever-wet support within month; lake background uses final wet after ET; monthly approximation may show retreated dry ground without a river',
                spill_support_scope='all cells traversed by schematic spill/terminal paths are unknown hillslope Q; both-direction gross is netted only in separate spill symbols',
                seepage_m3=0., channel_q_available=False,
                missing=['unique hydraulic lake-interior channel flux: intentionally not modeled'],
                lake_interior_q='unknown/unsupported; not a prerequisite for connected-pool inventory',
                scope='one finite empty-lake year; no steady state or perennial-channel certification')


def _spill_routes(events_by_month, wet_by_month, coords, month_days, max_segments=18000, month_index=0,
                  max_path_nodes=2000000):
    """Net schematic gross transfers on reproducible CSR paths, never lake Q.

    A crossed edge may be traversed in both directions during split settling;
    cancel opposing gross amounts, omit zero, and declare remaining routes as
    monthly net *symbol* transfers. Dry-only edge geometry avoids wet-lake chords.
    """
    routes = []
    for month, events in enumerate(events_by_month):
        net = {}
        count = 0
        for event in events:
            previous = None
            for cell in event.path:
                count += 1
                if count > max_path_nodes:
                    raise ValueError('monthly spill path node budget exceeded; refusing publication')
                if previous is None:
                    previous = cell
                    continue
                a, b = previous, cell
                previous = cell
                key = tuple(sorted((a, b)))
                net[key] = net.get(key, 0.) + (event.volume_m3 if a < b else -event.volume_m3)
        wet = np.asarray(wet_by_month[month]).ravel()
        current = []
        for (lo, hi), amount in sorted(net.items()):
            if abs(amount) < 1e-12 or wet[lo] or wet[hi]:
                continue
            a, b = (lo, hi) if amount > 0 else (hi, lo)
            volume = abs(float(amount))
            current.append(dict(id=f'spill-m{month+month_index+1:02d}:{a}-{b}', month=month + month_index + 1,
                                nodes=[a, b], points_xz_m=coords[[a, b]].tolist(),
                                net_transferred_volume_m3=volume,
                                symbol_mean_m3_s=volume / (month_days[month] * 86400.),
                                path_semantics='deterministic CSR schematic net transfer; NOT hydraulic receiver Q',
                                blue=True, symbol_width=1.0))
        if len(current) > max_segments:
            raise ValueError('spill route symbols exceed max_segments; refusing publication')
        routes.append(current)
    return routes


