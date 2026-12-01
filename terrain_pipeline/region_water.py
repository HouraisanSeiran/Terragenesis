"""Seasonal runoff, finite reservoir overflow and a coastal water/sediment event."""

import numpy as np

from .drainage import _order, accumulate_with_pools
from .pyramid_runoff_downscale import SmithBarstadParameters, downscale_month, orographic_anomaly_mm_h
from .pyramid_tile_grid import GridWindow


MONTH_DAYS = (31, 28, 31, 30, 31, 30, 31, 31, 30, 31, 30, 31)
SCENARIO = SmithBarstadParameters(0.000025, 2800, 0.006, 500, 500)


def lake_geometry(result, spacing):
    labels = result.lake_id.ravel()
    indices = np.flatnonzero(labels)
    indices = indices[np.argsort(labels[indices], kind='stable')]
    offsets = np.searchsorted(labels[indices], np.arange(1, len(result.basins) + 2))
    return [(indices[start:end], np.sort(result.physical_bed_m.ravel()[indices[start:end]]))
            for start, end in zip(offsets[:-1], offsets[1:])]


def lake_stage(sorted_bed, volume, cell_area):
    count = np.arange(1, sorted_bed.size + 1)
    prefix = sorted_bed.cumsum()
    depth_area = volume / cell_area
    filled = np.searchsorted(count * sorted_bed - prefix, depth_area, side='right') - 1
    return float((depth_area + prefix[filled]) / count[filled])


def check_lake_overflow(receiver, order, labels, anchors, capacity, storage):
    """Stress the nearest spill on a copy of the year-end inventory."""
    if not anchors.size:
        return {'status': 'not_applicable', 'reason': 'no geometric basin in this region'}
    lake = int(np.argmin(capacity - storage))
    extra = max(1., capacity[lake] * 0.001)
    addition = float(capacity[lake] - storage[lake] + extra)
    initial = float(storage.sum())
    local = np.zeros(receiver.size)
    local[anchors[lake]] = addition
    test_storage = storage.copy()
    flow, _ = accumulate_with_pools(local, order, receiver, labels, anchors, capacity, test_storage)
    released = float(flow[anchors[lake]])
    outlet = float(flow[receiver == -1].sum())
    error = initial + addition - float(test_storage.sum()) - outlet
    tolerance = 1e-10 * max(1, initial + addition)
    if abs(released - extra) > tolerance or abs(error) > tolerance or released <= 0:
        raise RuntimeError('Lake overflow check did not release excess or close its budget')
    return dict(status='passed', basin=lake + 1, spill_node=int(anchors[lake]), added_m3=addition,
                overflow_m3=released, terminal_export_m3=outlet, water_residual_m3=error)


def replay_partition_flow(receiver, order, owner, crossing, local, reference, labels, anchors, capacity, starting_storage,
                          lake_receivers, lake_imports):
    """Rebuild each partition from local forcing and received boundary packets."""
    targets = receiver[crossing]
    imports = np.zeros_like(local)
    np.add.at(imports, targets, reference[crossing])
    np.add.at(imports, lake_receivers, lake_imports)
    internal = receiver.copy()
    internal[crossing] = -1
    rebuilt = np.zeros_like(reference)
    inventory = starting_storage.copy()
    for partition in np.unique(owner[order]):
        scope = order[owner[order] == partition]
        pools = owner[anchors] == partition
        working = starting_storage.copy()
        values, _ = accumulate_with_pools(local + imports, scope, internal, labels, anchors, capacity, working)
        rebuilt[scope] = values[scope]
        inventory[pools] = working[pools]
    return rebuilt, inventory


def seasonal_water(window, result, land, owner, runoff_fraction=0.35, *, audit_partitions=False):
    """Redistribute prescribed land runoff and route it over twelve independent months with carry-over storage."""
    if not 0 < runoff_fraction <= 1:
        raise ValueError('Runoff fraction must be in (0, 1]')
    if any(v % 2 for v in (window.col_start, window.col_stop, window.row_start, window.row_stop)):
        raise ValueError('Monthly downscaling requires parent bounds aligned to pairs of 960 m cells')
    coarse = GridWindow(window.spacing_m * 2, window.col_start // 2, window.row_start // 2,
                        window.col_stop // 2, window.row_stop // 2)
    cell_area = window.spacing_m**2
    land_area = land.reshape(coarse.shape[0], 2, coarse.shape[1], 2).sum(axis=(1, 3)) * cell_area
    receiver = result.collapsed_receiver
    representatives = result.collapsed_node
    order = _order(receiver, receiver != -2)[::-1].copy()
    active_cross = np.flatnonzero(receiver >= 0)
    active_cross = active_cross[owner[active_cross] != owner[receiver[active_cross]]]
    lake_cross = np.flatnonzero(owner != owner[representatives])
    lake_targets = representatives[lake_cross]
    local_cells = owner == owner[representatives]
    anchors = np.array([entry['spill_node'] for entry in result.basins], dtype=np.int64)
    labels = np.full(land.size, -1, np.int64)
    labels[anchors] = np.arange(anchors.size)
    geometry = lake_geometry(result, window.spacing_m)
    spill = np.array([entry['spill_level_m'] for entry in result.basins])
    capacity = np.array([np.maximum(level - heights, 0).sum() * cell_area
                         for level, (_, heights) in zip(spill, geometry)])
    storage = np.zeros_like(capacity)
    ocean = ~land.ravel()
    endpoints = receiver == -1
    coastal_donors = np.flatnonzero((receiver >= 0) & ~ocean & ocean[np.maximum(receiver, 0)])
    months, flows, levels, storages, lake_overflows, lake_packets = [], [], [], [], [], []
    annual_rain = np.zeros(window.shape)
    dz, dx = np.gradient(result.physical_bed_m, window.spacing_m)
    for month, days in enumerate(MONTH_DAYS):
        phase = 2 * np.pi * (month - 6) / 12
        hours = 24 * days
        background = 0.12 + 0.05 * np.cos(phase)
        wind = 10 + 3 * np.cos(phase)
        args = dict(wind_u_m_s=wind, wind_v_m_s=2., parameters=SCENARIO,
                    boundary='reflect', halo_cells=8)
        parent_m3 = land_area * (background * hours / 1000) * runoff_fraction
        runoff = downscale_month(parent_m3, coarse, result.physical_bed_m, window, land,
                                 background_mm_h=background, minimum_background_fraction=0.05, **args)
        coarse_rebuilt = runoff.reshape(coarse.shape[0], 2, coarse.shape[1], 2).sum(axis=(1, 3))
        parent_error = float(np.max(np.abs(coarse_rebuilt - parent_m3)))
        rain_rate = np.maximum(background + orographic_anomaly_mm_h(
            result.physical_bed_m, window.spacing_m, **args), 0)
        annual_rain += rain_rate * hours
        rise = wind * dx + 2 * dz
        windward, leeward = land & (rise > 0), land & (rise < 0)
        cell_runoff = runoff.ravel()
        packets = cell_runoff[lake_cross]
        lake_packets.append(packets)
        local = np.bincount(representatives, weights=cell_runoff, minlength=land.size)
        starting_storage = storage.copy() if audit_partitions else None
        beginning = float(storage.sum())
        flow, retained = accumulate_with_pools(local, order, receiver, labels, anchors, capacity, storage)
        outlet = float(flow[endpoints].sum())
        before = float(parent_m3.sum())
        error = before + beginning - outlet - float(storage.sum())
        if not np.allclose(coarse_rebuilt, parent_m3, rtol=1e-12, atol=1e-7) or abs(error) > 1e-10 * max(1, before + beginning):
            raise RuntimeError('Monthly runoff or lake budget does not close')
        if not np.isclose(retained, storage.sum() - beginning, rtol=1e-10, atol=1e-6):
            raise RuntimeError('Reservoir storage change does not match lake routing')
        levels.append([min(limit, lake_stage(bed, volume, cell_area)) if volume > 0 else np.nan
                       for (_, bed), volume, limit in zip(geometry, storage, spill)])
        storages.append(storage.copy())
        lake_overflows.append(flow[anchors].copy())
        flows.append(flow / (hours * 3600))
        months.append(dict(month=month + 1, days=days, wind_x_m_s=float(wind), wind_z_m_s=2.,
                           windward_rain_mm=float(rain_rate[windward].mean() * hours) if windward.any() else None,
                           leeward_rain_mm=float(rain_rate[leeward].mean() * hours) if leeward.any() else None,
                           runoff_m3=before, coastal_export_m3=float(flow[endpoints & ocean].sum()),
                           outer_export_m3=float(flow[endpoints & ~ocean].sum()),
                           earlier_storage_m3=beginning, storage_m3=float(storage.sum()),
                           lake_overflow_m3=float(flow[anchors].sum()), water_residual_m3=float(error),
                           coarse_cell_max_error_m3=parent_error))
        if audit_partitions:
            owned_runoff = np.bincount(representatives[local_cells], weights=cell_runoff[local_cells], minlength=land.size)
            rebuilt, inventory = replay_partition_flow(receiver, order, owner, active_cross, owned_runoff, flow,
                                                        labels, anchors, capacity, starting_storage, lake_targets, packets)
            if (not np.allclose(rebuilt, flow, rtol=1e-12, atol=1e-7)
                    or not np.allclose(inventory, storage, rtol=1e-12, atol=1e-7)):
                raise RuntimeError('Partition replay disagrees with joint flow or lake storage')
            def owner_totals(cells, values):
                return np.bincount(owner[cells], weights=values, minlength=int(owner.max()) + 1)

            targets = receiver[active_cross]
            across = flow[active_cross]
            residual = (owner_totals(slice(None), cell_runoff) + owner_totals(anchors, starting_storage - storage)
                        + owner_totals(targets, across) - owner_totals(active_cross, across)
                        + owner_totals(lake_targets, packets) - owner_totals(lake_cross, packets)
                        - owner_totals(endpoints, flow[endpoints]))
            if np.max(np.abs(residual)) > 1e-10 * max(1., before + beginning):
                raise RuntimeError('Partition water budget does not close')
            months[-1].update(replay_max_flow_error_m3=float(np.max(np.abs(rebuilt - flow))),
                              replay_max_storage_error_m3=float(np.max(np.abs(inventory - storage), initial=0)),
                              partition_residual_m3=residual.tolist(), river_transfer_m3=float(across.sum()),
                              lake_member_transfer_m3=float(packets.sum()),
                              boundary_transfer_m3=float(across.sum() + packets.sum()))
    month_q = np.array(flows)
    report = dict(passed=True, forcing='declared seasonal winds, background rain and runoff coefficient',
                  runoff_fraction=runoff_fraction, months=months, basins=len(result.basins),
                  wet_basins_at_end=int(np.count_nonzero(storage > 0)),
                  spilling_basins=int(np.count_nonzero(np.max(np.array(lake_overflows), axis=0) > 0)),
                  spill_check=check_lake_overflow(receiver, order, labels, anchors, capacity, storage))
    arrays = dict(monthly_discharge_m3_s=month_q.reshape((12, *window.shape)), annual_rain_mm=annual_rain,
                  lake_stage_m=np.array(levels), lake_storage_m3=np.array(storages),
                  lake_overflow_m3=np.array(lake_overflows), lake_capacity_m3=capacity,
                  monthly_cross_discharge_m3_s=month_q[:, active_cross], cross_donor=active_cross,
                  cross_receiver=receiver[active_cross], hydraulic_receiver=receiver.reshape(window.shape),
                  representative=representatives.reshape(window.shape), lake_member_donor=lake_cross,
                  lake_member_receiver=lake_targets, monthly_lake_member_transfer_m3=np.array(lake_packets))
    return report, arrays, coastal_donors


def run_delta(window, bed, land, month_q, donors, seed, out):
    """Use a monthly mean at the strongest mouth as a short declared FV scenario."""
    if not donors.size:
        return {'status': 'not_applicable', 'reason': 'no land-to-ocean receiver in this window'}
    from .environment_delta_fv import FVDeltaConfig, advance, initialize, save
    from .surface_rivers.metric_fv_coastal_sediment import BedloadConfig

    values = month_q.reshape(12, -1)[:, donors]
    month, index = np.unravel_index(np.argmax(values), values.shape)
    q = float(values[month, index])
    if q <= 0:
        return {'status': 'not_applicable', 'reason': 'no positive discharge at a mouth'}
    donor = int(donors[index])
    z, x = divmod(donor, window.shape[1])
    z0, x0 = max(0, z - 7), max(0, x - 7)
    source = bed[z0:z + 8, x0:x + 8]
    ocean = ~land[z0:z + 8, x0:x + 8]
    if not (ocean[0].any() or ocean[-1].any() or ocean[:, 0].any() or ocean[:, -1].any()):
        return {'status': 'not_applicable', 'reason': 'mouth crop has no open marine edge'}
    dx = window.spacing_m
    origin = (window.first_xz_m[0] + x0 * dx, window.first_xz_m[1] + z0 * dx)
    inlet = (z - z0) * source.shape[1] + x - x0
    config = FVDeltaConfig(sea_mean_m=1., bedload=BedloadConfig(wave_height_m=0., max_bed_change_m=.05))
    product = initialize(source, ocean, [inlet], origin_m_xz=origin, spacing_m=dx, erodible_cover_m=0.25,
                         source_world_identity=str(seed), source_identity=f'{seed}:{window.cell_bounds_m}', config=config)
    seconds = 30.
    # Declared 0.05 kg/m³ dry sediment and 2650 kg/m³ mineral density.
    event = dict(id='mouth-30s', source=f'routed-month-{month + 1}', time_start_s=0., time_end_s=seconds,
                 water_m3=q * seconds, solid_m3=q * seconds * 0.05 / 2650.)
    result = advance(product, [event])
    save(out / 'delta-event.npz', result)
    arrays, meta = result['arrays'], result['metadata']
    ledger = meta['ledger']
    water = float(arrays['depth_m'].sum() * dx**2)
    solid = float(((arrays['bed_m'] - arrays['floor_m']) * dx**2 * (1 - config.bedload.porosity)).sum()
                  + arrays['suspended_solid_m3'].sum())
    return dict(status='passed', month=int(month + 1), inlet_parent_cell=donor, discharge_m3_s=q,
                seconds=seconds, sea_stage_m=config.sea_mean_m, sediment_concentration_kg_m3=0.05,
                initial_water_m3=meta['initial_water_m3'],
                final_water_m3=water, initial_solid_m3=meta['initial_bed_solid_m3'], final_solid_m3=solid,
                water_residual_m3=water + ledger['water_export_m3'] - meta['initial_water_m3']
                - ledger['water_input_m3'] - ledger['sea_import_m3'],
                solid_residual_m3=solid + ledger['solid_export_m3'] - meta['initial_bed_solid_m3']
                - ledger['solid_input_m3'], maximum_bed_change_m=float(np.max(np.abs(arrays['bed_m'] - source))),
                **ledger)
