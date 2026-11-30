"""World-scale generation adapter over irregular routing and sediment rate kernels.

Equivalent shaping rounds are not a transient hydraulic simulation. All stocks
are solid m3; only the Exner conversion introduces depositional pore volume.
"""
from types import SimpleNamespace

import numpy as np
from numba import njit

from terrain_pipeline import drainage
from terrain_pipeline.surface_hydraulics import _hydraulics
from terrain_pipeline.surface_rivers.metric_bed_update import bed_from_inventory
from terrain_pipeline.surface_rivers.metric_sediment import MaterialParameters, _rates


def routing(bed, ocean, lagoon, mesh):
    outlets = np.asarray(ocean, bool) | np.asarray(lagoon, bool)
    outlets = outlets.copy()
    outlets[[0, -1], :] = True
    outlets[:, [0, -1]] = True
    return drainage.route_graph(np.asarray(bed, np.float64), outlets, mesh)


def lake_balance(local_m3, receiver, order, lake_id, bed, filled, cell_area_m2, initial_storage=None, *, compute_surface=True):
    """Reuse capacity-limited pool routing, with explicit empty initial lakes."""
    labels = np.asarray(lake_id, np.int64).ravel() - 1
    present = np.unique(labels[labels >= 0])
    if present.size:
        labels = np.where(labels >= 0, np.searchsorted(present, labels), -1).astype(np.int64)
    count = present.size
    capacity = np.bincount(labels[labels >= 0], weights=np.maximum(np.asarray(filled).ravel() - np.asarray(bed).ravel(), 0.)[labels >= 0] * cell_area_m2, minlength=count)
    rank = np.empty(labels.size, np.int64)
    rank[np.asarray(order)] = np.arange(labels.size)
    anchor_rank = np.full(count, labels.size, np.int64)
    np.minimum.at(anchor_rank, labels[labels >= 0], rank[labels >= 0])
    anchors = np.asarray(order)[anchor_rank]
    storage = np.zeros(count) if initial_storage is None else np.asarray(initial_storage, np.float64).copy()
    if storage.shape != capacity.shape or np.any((storage < 0) | (storage > capacity)):
        raise ValueError('lake initial storage differs from capacity')
    before = storage.copy()
    flow, retained = drainage.route_pool_interval(np.asarray(local_m3, np.float64).ravel(), np.asarray(order, np.int64), np.asarray(receiver, np.int64), labels, anchors, capacity, storage)
    surface = np.full(labels.size, np.nan)
    if not compute_surface:
        return flow, surface, dict(initial_storage_m3=float(before.sum()), final_storage_m3=float(storage.sum()), retained_m3=float(retained), capacity_m3=float(capacity.sum()), storage_by_pool_m3=storage)
    # A constant level is solved from actual capacity, never equated to spill level.
    lake_cells = np.flatnonzero(labels >= 0)
    grouped = lake_cells[np.argsort(labels[lake_cells], kind='stable')]
    edges = np.r_[0, np.cumsum(np.bincount(labels[lake_cells], minlength=count))]
    for label in range(count):
        if storage[label] <= 0.:
            continue
        cells = grouped[edges[label]:edges[label + 1]]
        heights = np.asarray(bed).ravel()[cells]
        low, high = float(heights.min()), float(np.asarray(filled).ravel()[cells].max())
        for _ in range(40):
            mid = (low + high) / 2
            if np.maximum(mid - heights, 0.).sum() * cell_area_m2 > storage[label]:
                high = mid
            else:
                low = mid
        wet = cells[heights < (low + high) / 2]
        surface[wet] = (low + high) / 2
    return flow, surface, dict(initial_storage_m3=float(before.sum()), final_storage_m3=float(storage.sum()), retained_m3=float(retained), capacity_m3=float(capacity.sum()), storage_by_pool_m3=storage)


def representative_hydraulics(bed, receiver, discharge, mesh, roughness=.04):
    """Invert the existing rectangular Manning kernel with fixed iterations."""
    bed = np.asarray(bed, np.float64).ravel()
    rec = np.asarray(receiver, np.int64).ravel()
    q = np.asarray(discharge, np.float64).ravel()
    distance = np.full(bed.size, float(mesh.spacing_m))
    edge = rec >= 0
    dx = mesh.node_x_m[edge] - mesh.node_x_m[rec[edge]]
    period = getattr(mesh, 'period_x_m', None)
    if period:                                   # east-west wrapped game world: fold across the seam
        dx = dx - period * np.rint(dx / period)
    distance[edge] = np.hypot(dx, mesh.node_z_m[edge] - mesh.node_z_m[rec[edge]])
    slope = np.zeros(bed.size)
    slope[edge] = np.maximum(0., (bed[edge] - bed[rec[edge]]) / distance[edge])
    width = np.minimum(float(mesh.spacing_m), np.maximum(1., 4. * np.sqrt(q)))
    roughness_field = np.broadcast_to(np.asarray(roughness, np.float64).ravel(), (bed.size,)).copy()
    if not np.isfinite(roughness_field).all() or np.any(roughness_field <= 0):
        raise ValueError('positive finite actual Manning roughness required')
    network = SimpleNamespace(length_m=distance, width_m=width, bed_slope=slope, roughness=roughness_field, terminal_kind=np.full(bed.size, 'interior', dtype='U16'))
    low = np.zeros(bed.size)
    high = np.full(bed.size, 1000.)
    for _ in range(32):
        middle = (low + high) / 2
        volume = middle * width * distance
        solved_q = _hydraulics(network, volume)[2]
        below = solved_q < q
        low = np.where(below, middle, low)
        high = np.where(below, high, middle)
    depth = np.where((q > 0) & (slope > 0), (low + high) / 2, 0.)
    return dict(width_m=width, depth_m=depth, slope=slope, length_m=distance, volume_m3=depth * width * distance)


@njit(cache=True)
def _transport(receiver, order, capacity, loose_limit, rock_limit, loose, ocean, lagoon, lakes, protected, mobile_initial):
    mobile = mobile_initial.copy()
    deposited = np.zeros(loose.size)
    loose_erosion = np.zeros(loose.size)
    rock_erosion = np.zeros(loose.size)
    marine = np.zeros(loose.size)
    external = np.zeros(loose.size)
    outgoing = np.zeros(loose.size)
    for index in range(order.size - 1, -1, -1):
        cell = order[index]
        if ocean[cell] or lagoon[cell]:
            marine[cell] += mobile[cell]
            mobile[cell] = 0.
            continue
        target = receiver[cell]
        if target < 0:
            external[cell] += mobile[cell]
            mobile[cell] = 0.
            continue
        if lakes[cell]:
            deposited[cell] += mobile[cell]
            mobile[cell] = 0.
        elif not protected[cell]:
            deficit = max(0., capacity[cell] - mobile[cell])
            eroded = min(loose[cell], loose_limit[cell], deficit)
            loose_erosion[cell] = eroded
            mobile[cell] += eroded
            # Bedrock is exposed only once the finite loose cover is exhausted.
            if loose[cell] - eroded <= 1e-12:
                eroded_rock = min(rock_limit[cell], max(0., capacity[cell] - mobile[cell]))
                rock_erosion[cell] = eroded_rock
                mobile[cell] += eroded_rock
            excess = max(0., mobile[cell] - capacity[cell])
            deposited[cell] += excess
            mobile[cell] -= excess
        outgoing[cell] = mobile[cell]
        mobile[target] += mobile[cell]
        mobile[cell] = 0.
    return deposited, loose_erosion, rock_erosion, marine, external, mobile, outgoing


@njit(cache=True)
def _transport_limited(receiver, order, capacity, loose_limit, rock_limit, loose,
                       ocean, lagoon, lakes, protected, mobile_initial,
                       deposition_limit, porosity):
    """Carry undeposited sediment downstream; never discard an excess stock."""
    mobile = mobile_initial.copy()
    deposited = np.zeros(loose.size)
    loose_erosion = np.zeros(loose.size)
    rock_erosion = np.zeros(loose.size)
    marine = np.zeros(loose.size)
    external = np.zeros(loose.size)
    outgoing = np.zeros(loose.size)
    for index in range(order.size - 1, -1, -1):
        cell = order[index]
        if ocean[cell] or lagoon[cell]:
            marine[cell] += mobile[cell]
            mobile[cell] = 0.
            continue
        target = receiver[cell]
        if target < 0:
            external[cell] += mobile[cell]
            mobile[cell] = 0.
            continue
        if lakes[cell]:
            deposited[cell] = min(mobile[cell], deposition_limit[cell])
            mobile[cell] -= deposited[cell]
        elif not protected[cell]:
            deficit = max(0., capacity[cell] - mobile[cell])
            eroded = min(loose[cell], loose_limit[cell], deficit)
            loose_erosion[cell] = eroded
            mobile[cell] += eroded
            if loose[cell] - eroded <= 1e-12:
                eroded_rock = min(rock_limit[cell], max(0., capacity[cell] - mobile[cell]))
                rock_erosion[cell] = eroded_rock
                mobile[cell] += eroded_rock
            excess = max(0., mobile[cell] - capacity[cell])
            # Net Exner rise, including material eroded earlier in this round.
            cap = deposition_limit[cell] + eroded + rock_erosion[cell]*(1-porosity[cell])
            deposited[cell] = min(excess, cap)
            mobile[cell] -= deposited[cell]
        outgoing[cell] = mobile[cell]
        mobile[target] += mobile[cell]
        mobile[cell] = 0.
    return deposited, loose_erosion, rock_erosion, marine, external, mobile, outgoing


def shape_round(bed, initial_bed, initial_loose, loose, rock_removed, mobile, receiver, order, discharge, mesh, ocean, lagoon, lake_id, protected, materials, config, *, max_deposition_height_m=None):
    roughness = materials.get('manning_n', config['roughness'])
    hydraulic = representative_hydraulics(bed, receiver, discharge, mesh, roughness=roughness)
    count = np.asarray(bed).size
    porosity = np.broadcast_to(np.asarray(materials.get('porosity', .35)), np.asarray(bed).shape).ravel()
    erodibility = np.broadcast_to(np.asarray(materials.get('erodibility', materials.get('erodibility_index', .5))), np.asarray(bed).shape).ravel()
    domain = SimpleNamespace(width_m=hydraulic['width_m'], bed_area_m2=np.full(count, mesh.spacing_m ** 2), is_lake=np.asarray(lake_id).ravel() > 0)
    forcing = SimpleNamespace(water_volume_m3=hydraulic['volume_m3'][None], water_depth_m=hydraulic['depth_m'][None], water_outflow_m3_s=np.asarray(discharge).reshape(1, -1), friction_slope=hydraulic['slope'][None])
    material = MaterialParameters()
    tau, capacity, _, _, loose_rate, rock_rate = _rates(domain, forcing, material, 0, np.asarray(mobile), np.asarray(loose), np.asarray(rock_removed))
    exposure = float(config['equivalent_exposure_seconds'])
    maximum = float(config['max_round_bed_change_m']) * mesh.spacing_m ** 2
    loose_limit = np.minimum(loose_rate * exposure * erodibility, maximum * (1 - porosity))
    rock_limit = np.minimum(rock_rate * exposure * erodibility, maximum)
    rock_limit = np.minimum(rock_limit, np.maximum(0., float(config['rock_reserve_m']) * mesh.spacing_m ** 2 - rock_removed))
    available_bulk = np.minimum(maximum, np.maximum(0., np.asarray(bed).ravel() - .01) * mesh.spacing_m ** 2)
    loose_limit = np.minimum(loose_limit, available_bulk * (1 - porosity))
    rock_limit = np.minimum(rock_limit, np.maximum(0., available_bulk - loose_limit / (1 - porosity)))
    if max_deposition_height_m is None:
        dep, le, re, sea, ext, moving, outgoing = _transport(np.asarray(receiver, np.int64), np.asarray(order, np.int64), capacity * exposure, loose_limit, rock_limit, loose, np.asarray(ocean).ravel(), np.asarray(lagoon).ravel(), domain.is_lake, np.asarray(protected).ravel(), mobile)
    else:
        limit = np.broadcast_to(np.asarray(max_deposition_height_m, dtype=float), np.asarray(bed).shape).ravel()
        if not np.isfinite(limit).all() or np.any(limit < 0):
            raise ValueError('finite nonnegative deposition height limit required')
        dep, le, re, sea, ext, moving, outgoing = _transport_limited(
            np.asarray(receiver, np.int64), np.asarray(order, np.int64), capacity * exposure,
            loose_limit, rock_limit, loose, np.asarray(ocean).ravel(), np.asarray(lagoon).ravel(),
            domain.is_lake, np.asarray(protected).ravel(), mobile,
            limit * mesh.spacing_m**2 * (1-porosity), porosity)
    next_loose = loose - le + dep
    next_rock = rock_removed + re
    next_bed = bed_from_inventory(np.asarray(initial_bed).ravel(), initial_loose, next_loose, next_rock, mesh.spacing_m ** 2, porosity).reshape(np.asarray(bed).shape)
    # Coast protection is enforced through stock placement, not a post-hoc bed clamp.
    return next_bed, next_loose, next_rock, moving, dict(deposited_solid_m3=dep, eroded_loose_solid_m3=le, eroded_rock_m3=re, marine_solid_m3=sea, external_solid_m3=ext, outgoing_solid_m3=outgoing, shear_pa=tau), hydraulic


def route_monthly_water(bed, filled, receiver, order, lake_id, cell_area_m2,
                        monthly_runoff_m3, monthly_precipitation_mm,
                        monthly_evaporation_mm, month_seconds, *, initial_storage_m3=None):
    """Route explicit monthly volumes on the saved downstream-first graph.

    Monthly fields have shape (months, *bed.shape) or (months, bed.size).
    Runoff is potential terrestrial volume per cell, never accumulated upstream.
    Lake IDs are positive pool IDs, zero means land. Pool storage follows sorted
    positive IDs. Discharge is monthly mean m3/s; the final mean uses all seconds.
    Wet area is fixed at each month's start. Dry exposed pool cells keep their
    terrestrial runoff; wet cells receive direct rain instead. No climate runs.
    """
    from hashlib import sha256
    from terrain_pipeline.lake import LakeStorage
    bed = np.asarray(bed, np.float64)
    filled = np.asarray(filled, np.float64)
    n = bed.size
    if not n or filled.shape != bed.shape or not np.isfinite(bed).all() or not np.isfinite(filled).all() or np.any(filled < bed):
        raise ValueError('finite matching bed/filled with nonnegative fill required')
    area = np.asarray(cell_area_m2, np.float64)
    if area.ndim != 0 or not np.isfinite(area) or area <= 0:
        raise ValueError('positive finite equal cell area required')
    area = float(area)
    rec = np.asarray(receiver)
    flood_order = np.asarray(order)
    ids = np.asarray(lake_id)
    if rec.dtype.kind not in 'iu' or flood_order.dtype.kind not in 'iu' or ids.dtype.kind not in 'iu':
        raise ValueError('integer receiver, order and lake labels required')
    if rec.shape != (n,) or flood_order.shape != (n,) or ids.shape != bed.shape or np.any(ids < 0):
        raise ValueError('matching flat graph and nonnegative lake labels required')
    rec = rec.astype(np.int64, copy=False)
    flood_order = flood_order.astype(np.int64, copy=False)
    # Shared graph validator also checks downstream-first order and DAG edges.
    drainage.accumulate_graph(rec, flood_order, np.zeros(n))
    seconds = np.asarray(month_seconds, np.float64)
    if seconds.ndim != 1 or not seconds.size or not np.isfinite(seconds).all() or np.any(seconds <= 0):
        raise ValueError('positive finite seconds per monthly interval required')
    months = seconds.size
    def monthly(values, name):
        values = np.asarray(values, np.float64)
        if values.shape not in ((months, n), (months,) + bed.shape) or not np.isfinite(values).all() or np.any(values < 0):
            raise ValueError('finite nonnegative monthly field required: ' + name)
        return values.reshape(months, n)
    runoff = monthly(monthly_runoff_m3, 'runoff_m3')
    rain = monthly(monthly_precipitation_mm, 'precipitation_mm')
    evaporation = monthly(monthly_evaporation_mm, 'evaporation_mm')
    present = np.unique(ids[ids > 0])
    labels = np.where(ids.ravel() > 0, np.searchsorted(present, ids.ravel()), -1).astype(np.int64)
    count = present.size
    rank = np.empty(n, np.int64)
    rank[flood_order] = np.arange(n)
    anchors = np.empty(count, np.int64)
    geometries = []
    geometry_identity = sha256(bed.tobytes() + filled.tobytes() + ids.tobytes()).hexdigest()
    lake_cells = np.flatnonzero(labels >= 0)
    grouped = lake_cells[np.argsort(labels[lake_cells], kind='stable')]
    offsets = np.r_[0, np.cumsum(np.bincount(labels[lake_cells], minlength=count))]
    for pool in range(count):
        cells = grouped[offsets[pool]:offsets[pool + 1]]
        levels = filled.ravel()[cells]
        if np.any(levels != levels[0]) or np.any(levels <= bed.ravel()[cells]):
            raise ValueError('each lake pool requires positive fill at a common spill level')
        anchors[pool] = cells[np.argmin(rank[cells])]
        # IDs and footprints come from the caller's saved graph pool inventory.
        geometries.append(LakeStorage(cells, bed.ravel()[cells].copy(), np.full(cells.size, area),
            int(cells[np.argmin(bed.ravel()[cells])]), float(levels[0]), geometry_identity,
            'caller saved connected equal-spill graph pool; topology identity belongs to caller'))
    capacity = np.array([lake.capacity_m3 for lake in geometries])
    storage = np.zeros(count) if initial_storage_m3 is None else np.asarray(initial_storage_m3, np.float64).copy()
    if storage.shape != (count,) or not np.isfinite(storage).all() or np.any(storage < 0) or np.any(storage > capacity):
        raise ValueError('initial_storage_m3 must match sorted pools and lie within capacity')
    monthly_flow = np.empty((months, n))
    stocks = np.empty((months, count))
    ledger = []
    for month in range(months):
        wet = np.zeros(n, bool)
        for pool, lake in enumerate(geometries):
            wet[lake.cell_ids] = lake.wet_mask_at_stage(lake.stage_at_volume(storage[pool]))
        land_input = np.where(wet, 0., runoff[month])
        direct_rain = np.where(wet, rain[month] * area / 1000., 0.)
        local = land_input + direct_rain
        before = float(storage.sum())
        loss_demand = np.bincount(labels[wet], weights=evaporation[month, wet] * area / 1000., minlength=count)
        actual_loss = np.zeros(count)
        flow, retained = drainage.route_pool_interval(local, flood_order, rec, labels, anchors, capacity, storage,
                                                     loss_demand, actual_loss)
        if not np.isfinite(flow).all() or not np.isfinite(storage).all():
            raise ValueError('monthly water volume exceeds finite float64 range')
        monthly_flow[month] = flow
        stocks[month] = storage
        exported = float(flow[rec < 0].sum())
        after = float(storage.sum())
        ledger.append(dict(interval_seconds=float(seconds[month]), land_input_m3=float(land_input.sum()),
            direct_rain_m3=float(direct_rain.sum()), evaporation_m3=float(actual_loss.sum()), storage_before_m3=before,
            storage_after_m3=after, export_m3=exported,
            residual_m3=before + float(local.sum()) - after - exported - float(actual_loss.sum())))
    surface = np.full(n, np.nan)
    for pool, lake in enumerate(geometries):
        if storage[pool] > 0:
            stage = lake.stage_at_volume(storage[pool])
            surface[lake.cell_ids[lake.wet_mask_at_stage(stage)]] = stage
    monthly_q = monthly_flow / seconds[:, None]
    arrays = dict(monthly_discharge_m3_s=monthly_q.reshape((months,) + bed.shape),
        discharge_m3_s=(monthly_flow.sum(axis=0) / seconds.sum()).reshape(bed.shape),
        water_surface_m=surface.reshape(bed.shape), wet_mask=np.isfinite(surface).reshape(bed.shape),
        lake_storage_m3=storage,
        monthly_lake_storage_m3=stocks, lake_pool_ids=present.copy(), lake_anchor_cell_id=anchors)
    metadata = dict(algorithm='explicit-monthly-graph-water-v1', monthly_ledger=ledger,
        month_seconds=seconds.tolist(), storage_shape='pool; sorted positive lake_pool_ids',
        order='downstream first; receivers precede donors',
        wet_area_policy='fixed at interval start; dry pool cells retain terrestrial runoff',
        discharge_policy='interval mean; overall discharge weighted by interval seconds',
        lake_flow_policy='only anchor is pool outflow; other pool flow entries are intermediate inflow',
        forcing_policy='caller supplied monthly volumes/depths; no climate generation',
        loss_policy='potential demand on initial wet cells; capped by old stock plus same-interval inflow before overflow',
        calibrated=False)
    return dict(arrays=arrays, metadata=metadata)


@njit(cache=True)
def _spill_pool_stages(bed, grouped_cells, offsets, storage, capacity, crest, area):
    stages = crest.copy()
    for pool in range(storage.size):
        if storage[pool] >= capacity[pool]:
            continue
        start, stop = offsets[pool], offsets[pool + 1]
        first = grouped_cells[start]
        level = bed[first]
        remaining_volume = storage[pool]
        wet_area = area[first]
        for index in range(start + 1, stop):
            cell = grouped_cells[index]
            next_level = bed[cell]
            increment = (next_level - level) * wet_area
            if remaining_volume <= increment:
                stages[pool] = level + remaining_volume / wet_area
                break
            remaining_volume -= increment
            wet_area += area[cell]
            level = next_level
        else:
            stages[pool] = min(crest[pool], level + remaining_volume / wet_area)
    return stages


@njit(cache=True)
def _fill_spill_branch(node, entry, volume, children, face_owner, leaf_rank, right_rank,
                       capacity, storage, free, transfers):
    if volume <= 0. or free[node] <= 0.:
        return volume
    left, right = children[node]
    initial = volume
    if left >= 0:
        if leaf_rank[entry] < right_rank[node]:
            volume = _fill_spill_branch(left, entry, volume, children, face_owner, leaf_rank, right_rank,
                                        capacity, storage, free, transfers)
            remaining = _fill_spill_branch(right, face_owner[node, 1], volume, children, face_owner,
                                           leaf_rank, right_rank, capacity, storage, free, transfers)
            transfers[node] += volume - remaining
        else:
            volume = _fill_spill_branch(right, entry, volume, children, face_owner, leaf_rank, right_rank,
                                        capacity, storage, free, transfers)
            remaining = _fill_spill_branch(left, face_owner[node, 0], volume, children, face_owner,
                                           leaf_rank, right_rank, capacity, storage, free, transfers)
            transfers[node] -= volume - remaining
        volume = remaining
    kept = min(volume, max(capacity[node] - storage[node], 0.))
    storage[node] += kept
    volume -= kept
    free[node] = max(free[node] - (initial - volume), 0.)
    return volume


@njit(cache=True)
def _route_spill_tree(local, order, receiver, pool, anchors, cell_order, cell_offsets, bed_receiver,
                      node_order, node_offsets, sinks, children, face_owner, leaf_rank, right_rank,
                      capacity, leaf_storage, demand, channel_retention, bed_transfer, outlet_transfer):
    flow = local.copy()
    storage = np.zeros(capacity.size)
    surplus = np.zeros_like(storage)
    free = np.zeros_like(storage)
    transfers = np.zeros_like(storage)
    anchor_bed_flow = np.zeros(anchors.size)
    loss = 0.
    channel_loss = 0.
    for index in range(order.size - 1, -1, -1):
        cell = order[index]
        group = pool[cell]
        if group >= 0:
            if cell != anchors[group]:
                continue
            for pos in range(cell_offsets[group], cell_offsets[group + 1]):
                member = cell_order[pos]
                target = bed_receiver[member]
                if target >= 0:
                    sent = flow[member]
                    if channel_retention is not None:
                        sent *= channel_retention[member]
                        channel_loss += flow[member] - sent
                    if bed_transfer is not None:
                        bed_transfer[member] = sent
                    flow[target] += sent
            for pos in range(node_offsets[group], node_offsets[group + 1]):
                node = node_order[pos]
                left, right = children[node]
                if left < 0:
                    available = flow[sinks[node]] + leaf_storage[node]
                    evaporated = min(available, demand[node])
                    available -= evaporated
                    loss += evaporated
                else:
                    left_flow, right_flow = surplus[left], surplus[right]
                    if left_flow > 0. and free[right] > 0.:
                        remaining = _fill_spill_branch(right, face_owner[node, 1], left_flow, children,
                            face_owner, leaf_rank, right_rank, capacity, storage, free, transfers)
                        transfers[node] += left_flow - remaining
                        left_flow = remaining
                    if right_flow > 0. and free[left] > 0.:
                        remaining = _fill_spill_branch(left, face_owner[node, 0], right_flow, children,
                            face_owner, leaf_rank, right_rank, capacity, storage, free, transfers)
                        transfers[node] -= right_flow - remaining
                        right_flow = remaining
                    available = left_flow + right_flow
                storage[node] = min(capacity[node], available)
                surplus[node] = available - storage[node]
                free[node] = capacity[node] - storage[node]
                if left >= 0:
                    free[node] += free[left] + free[right]
            anchor_bed_flow[group] = flow[cell]
            flow[cell] = surplus[node_order[node_offsets[group + 1] - 1]]
        target = receiver[cell]
        if target >= 0:
            sent = flow[cell]
            if channel_retention is not None and group < 0:
                sent *= channel_retention[cell]
                channel_loss += flow[cell] - sent
            if outlet_transfer is not None:
                outlet_transfer[cell] = sent
            flow[target] += sent
    return flow, storage, loss, transfers, anchor_bed_flow, channel_loss


@njit(cache=True)
def _spill_accounting(local, order, receiver, anchors, spill):
    """Conservative transfers on the accounting graph, not drawable lake channels."""
    water = local.copy()
    net_pool_use = np.zeros_like(water)
    anchor_index = np.full(water.size, -1, np.int64)
    anchor_index[anchors] = np.arange(anchors.size)
    for pos in range(order.size - 1, -1, -1):
        node = order[pos]
        pool = anchor_index[node]
        if pool >= 0:
            net_pool_use[node] = water[node] - spill[pool]
            water[node] = spill[pool]
        target = receiver[node]
        if target >= 0:
            water[target] += water[node]
    return water, net_pool_use


@njit(cache=True)
def _pool_accounting_receivers(receiver, labels, anchors, indptr, indices):
    """Use one adjacent accounting tree per lake, feeding the actual spill anchor."""
    result = receiver.copy()
    queue = np.empty(receiver.size, np.int64)
    visited = np.zeros(receiver.size, np.bool_)
    for group in range(anchors.size):
        anchor = anchors[group]
        visited[anchor] = True
        queue[0] = anchor
        front, end = 0, 1
        while front < end:
            node = queue[front]
            front += 1
            for edge in range(indptr[node], indptr[node + 1]):
                target = indices[edge]
                if labels[target] == group and not visited[target]:
                    visited[target] = True
                    result[target] = node
                    queue[end] = target
                    end += 1
    return result


class SpillPoolRouter:
    """Monthly fill–spill–merge on the true bed within each outer flood pool."""

    def __init__(self, bed, original, salt, area_m2, mesh, *, separate_adjacent_pools=False):
        from terrain_pipeline.world_csr_reservoir_adapter import _leaf_owners

        self.shape = bed.shape
        self.bed = np.asarray(bed, np.float64).ravel()
        self.receiver = original['receiver']
        self.order = original['order']
        self.area_m2 = np.broadcast_to(np.asarray(area_m2, np.float64), bed.shape).ravel()
        if not np.isfinite(self.area_m2).all() or np.any(self.area_m2 <= 0.):
            raise ValueError('lake cell areas must be finite and positive')
        filled = original['filled'].ravel()
        self._salt = np.asarray(salt, dtype=bool).ravel().copy()
        pool_ids = np.where(self._salt, 0, original['lake_id'].ravel())
        self.pool_ids = np.unique(pool_ids[pool_ids > 0])
        self.cells = np.flatnonzero(pool_ids > 0)
        self.labels = np.full(bed.size, -1, np.int64)
        self.labels[self.cells] = np.searchsorted(self.pool_ids, pool_ids[self.cells])
        pool = self.labels[self.cells]
        count = self.pool_ids.size
        rank = np.empty(bed.size, np.int64)
        rank[self.order] = np.arange(bed.size)
        anchor_rank = np.full(count, bed.size, np.int64)
        np.minimum.at(anchor_rank, pool, rank[self.cells])
        self.anchors = self.order[anchor_rank]
        owner, bed_receiver, sinks = _leaf_owners(
            self.bed, mesh.indptr, mesh.indices, self.labels >= 0,
            partition=self.labels if separate_adjacent_pools else None,
        )
        self.owner, self.bed_receiver, self.sinks = owner, bed_receiver, sinks
        inside = drainage._order(bed_receiver, self.labels >= 0)
        self.cell_order = inside[np.argsort(self.labels[inside], kind='stable')]
        self.cell_offsets = np.r_[0, np.cumsum(np.bincount(pool, minlength=count))]
        members = self.cells[np.lexsort((self.bed[self.cells], owner[self.cells]))]
        offsets = np.r_[0, np.cumsum(np.bincount(owner[self.cells], minlength=sinks.size))]
        groups = [members[start:stop] for start, stop in zip(offsets[:-1], offsets[1:])]
        parent = [-1] * sinks.size
        children = [(-1, -1)] * sinks.size
        faces = [(-1, -1)] * sinks.size
        births = self.bed[sinks].tolist()
        pools = self.labels[sinks].tolist()
        union = list(range(sinks.size))

        def root(node):
            while union[node] != node:
                union[node] = union[union[node]]
                node = union[node]
            return node

        source = np.repeat(np.arange(self.bed.size), np.diff(mesh.indptr))
        target = np.asarray(mesh.indices)
        crossing = ((source < target) & (self.labels[source] >= 0) & (self.labels[source] == self.labels[target])
                    & (owner[source] != owner[target]))
        source, target = source[crossing], target[crossing]
        sills = np.maximum(self.bed[source], self.bed[target])
        for edge in np.lexsort((target, source, sills)):
            first, second = int(source[edge]), int(target[edge])
            left, right = root(owner[first]), root(owner[second])
            if left == right:
                continue
            node = len(parent)
            parent[left] = parent[right] = union[left] = union[right] = node
            parent.append(-1)
            union.append(node)
            children.append((left, right))
            faces.append((first, second))
            births.append(sills[edge])
            pools.append(pools[left])
            combined = np.r_[groups[left], groups[right]]
            groups.append(combined[np.argsort(self.bed[combined], kind='stable')])

        self.birth = np.asarray(births, float)
        self.parent = np.asarray(parent, np.int64)
        self.children = np.asarray(children, np.int64).reshape(-1, 2)
        self.faces = np.asarray(faces, np.int64).reshape(-1, 2)
        self.face_owner = owner[self.faces]
        pools = np.asarray(pools, np.int64)
        roots = np.flatnonzero(self.parent < 0)
        if not np.all(np.bincount(pools[roots], minlength=count) == 1):
            raise ValueError('outer spill pool is disconnected on the routing mesh')
        self.node_order = np.argsort(pools, kind='stable')
        self.node_offsets = np.r_[0, np.cumsum(np.bincount(pools, minlength=count))]
        self.crest = self.birth[self.parent]
        self.crest[roots] = filled[self.anchors[pools[roots]]]
        self.grouped = np.concatenate(groups) if groups else np.empty(0, np.int64)
        self.offsets = np.r_[0, np.cumsum([len(group) for group in groups], dtype=np.int64)]
        self.capacity = np.array([np.sum(np.maximum(level - self.bed[group], 0.) * self.area_m2[group])
                                  for level, group in zip(self.crest, groups)])
        self.base = np.zeros_like(self.capacity)
        self.base[sinks.size:] = self.capacity[self.children[sinks.size:]].sum(axis=1)
        self.layer_capacity = np.maximum(self.capacity - self.base, 0.)
        self._account_graph = None
        self._mesh = mesh
        self.leaf_rank = np.empty(sinks.size, np.int64)
        self.right_rank = np.zeros(self.parent.size, np.int64)
        rank = 0
        stack = roots.tolist()
        while stack:
            node = stack.pop()
            if node < 0:
                self.right_rank[~node] = rank
            elif node < sinks.size:
                self.leaf_rank[node] = rank
                rank += 1
            else:
                left, right = self.children[node]
                stack.extend((int(right), ~node, int(left)))

    def geometry(self, storage):
        stages = _spill_pool_stages(self.bed, self.grouped, self.offsets, storage + self.base,
                                    self.capacity, self.crest, self.area_m2)
        active = _spill_stage_owners(self.parent, (storage > 0.) & (stages > self.birth + 1e-7))
        surface = np.full(self.bed.size, np.nan)
        labels = np.zeros(self.bed.size, np.int64)
        cell_node = active[self.owner[self.cells]]
        stages_by_cell = stages[cell_node]
        surface[self.cells] = np.where(stages_by_cell > self.bed[self.cells] + 1e-7, stages_by_cell, np.nan)
        labels[self.cells] = np.where(np.isfinite(surface[self.cells]), cell_node + 1, 0)
        return surface, labels, stages

    def interval(self, runoff_m3, precipitation_mm, evaporation_mm, seconds, *, initial_storage_m3=None,
                 retain_accounting=False, channel_retention=None, retain_edge_transfers=False,
                 boundary_inflow_m3=None):
        """Route an interval, optionally retaining a fraction of flow per dry link.

        ``channel_retention`` is a same-shape grid of fractions in [0, 1], indexed
        by donor cell. It applies to terrestrial receiver links and true-bed
        links inside exposed parts of candidate pools. Wetness is fixed at
        interval start, as for direct rain and evaporation. Water leaving a
        pool as spill is not a dry link; loss can begin at its first downstream
        dry donor. Salt donors, terminal exports and internal saddle transfers
        are also exempt. Reported cell Q is before loss on its outgoing link.

        The optional pool accounting graph assumes lossless bed conveyance; use
        the interval ledger for conservation when channel retention is supplied.
        Edge transfers report actual conveyed volumes after losses, separately
        for true-bed links in pools and the external receiver graph. Pool
        saddle transfers remain in the interval metadata.
        """
        if channel_retention is not None:
            if retain_accounting:
                raise ValueError('channel retention is incompatible with lossless pool accounting')
            channel_retention = np.asarray(channel_retention, np.float64)
            if (channel_retention.shape != self.shape or not np.isfinite(channel_retention).all()
                    or np.any((channel_retention < 0.) | (channel_retention > 1.))):
                raise ValueError('channel_retention must be a same-shape grid of finite fractions in [0, 1]')
        storage = np.zeros_like(self.capacity) if initial_storage_m3 is None else initial_storage_m3
        before = float(storage.sum())
        old_surface, _, old_stages = self.geometry(storage)
        wet = np.isfinite(old_surface)
        if channel_retention is not None:
            channel_retention = np.where(wet | self._salt, 1., channel_retention.ravel())
        land = np.where(wet, 0., runoff_m3.ravel())
        rain = np.where(wet, precipitation_mm.ravel() * self.area_m2 / 1000., 0.)
        if boundary_inflow_m3 is not None:
            inflow = np.asarray(boundary_inflow_m3, np.float64)
            if inflow.shape != self.shape or not np.isfinite(inflow).all() or np.any(inflow < 0.):
                raise ValueError('boundary_inflow_m3 must be a same-shape nonnegative volume grid')
            # Incoming rivers reach the pool whether the receiving cell is wet or dry.
            land += inflow.ravel()
        demand = np.bincount(self.owner[wet], weights=evaporation_mm.ravel()[wet] * self.area_m2[wet] / 1000.,
                             minlength=self.sinks.size)
        inventory_owner = _spill_stage_owners(self.parent, storage > 0.)
        leaf_owner = inventory_owner[:self.sinks.size]
        depth = np.maximum(old_stages[inventory_owner[self.owner[self.cells]]] - self.bed[self.cells], 0.)
        leaf_storage = np.bincount(self.owner[self.cells], weights=depth * self.area_m2[self.cells], minlength=self.sinks.size)
        geometric = np.bincount(leaf_owner, weights=leaf_storage, minlength=storage.size)
        ledger_stock = np.bincount(inventory_owner, weights=storage, minlength=storage.size)
        scale = np.divide(ledger_stock, geometric, out=np.zeros_like(storage), where=geometric > 0.)
        leaf_storage = np.where(leaf_owner == np.arange(self.sinks.size), storage[:self.sinks.size],
                                leaf_storage * scale[leaf_owner])
        bed_transfer = np.zeros_like(land) if retain_edge_transfers else None
        outlet_transfer = np.zeros_like(land) if retain_edge_transfers else None
        flow, storage, loss, transfers, anchor_bed_flow, channel_loss = _route_spill_tree(land + rain, self.order, self.receiver,
            self.labels, self.anchors, self.cell_order, self.cell_offsets, self.bed_receiver,
            self.node_order, self.node_offsets, self.sinks, self.children, self.face_owner,
            self.leaf_rank, self.right_rank, self.layer_capacity, leaf_storage, demand, channel_retention,
            bed_transfer, outlet_transfer)
        surface, owner_id, _ = self.geometry(storage)
        wet = np.isfinite(surface)
        head = np.where(wet, surface, self.bed)
        channel_receiver = self.receiver.copy()
        channel_receiver[self.cells] = self.bed_receiver[self.cells]
        active_anchors = self.anchors[(flow[self.anchors] > 0) & wet[self.anchors]]
        channel_receiver[wet] = -1
        channel_receiver[active_anchors] = self.receiver[active_anchors]
        nodes = np.flatnonzero(channel_receiver >= 0)
        rising = nodes[head[channel_receiver[nodes]] > head[nodes] + 1e-7]
        channel_receiver[rising] = -1
        channel_order = drainage._order(channel_receiver, np.ones(self.bed.size, bool))[::-1].copy()
        exported = float(flow[self.receiver < 0].sum())
        accounting = {}
        if retain_edge_transfers:
            accounting.update(bed_transfer_m3=bed_transfer, receiver_transfer_m3=outlet_transfer)
        if retain_accounting:
            if self._account_graph is None:
                from terrain_pipeline.common_infra import receiver_first_order

                account_rec = _pool_accounting_receivers(self.receiver, self.labels, self.anchors,
                    self._mesh.indptr, self._mesh.indices)
                self._account_graph = account_rec, receiver_first_order(
                    account_rec, cycle_message='pool accounting graph contains a cycle')
            account_rec, account_order = self._account_graph
            inputs = land + rain
            through, pool_use = _spill_accounting(inputs, account_order, account_rec, self.anchors, flow[self.anchors])
            if not np.isclose(pool_use.sum(), float(storage.sum()) - before + loss, rtol=1.e-8,
                              atol=1.e-9 * max(float(inputs.sum()), before, 1.)):
                raise ValueError('spill accounting and physical pool balance differ')
            accounting = dict(accounting_local_m3=inputs, accounting_flow_m3=through,
                              accounting_pool_use_m3=pool_use, accounting_receiver=account_rec)
        # A dry outlet cell can carry water downhill into its own lake without
        # releasing anything over the sill. Publish that bed flow on the dry
        # channel; only actual spill has already been routed past the pool.
        dry_anchors = ~wet[self.anchors]
        flow[self.anchors[dry_anchors]] = anchor_bed_flow[dry_anchors]
        after = float(storage.sum())
        row = dict(interval_seconds=float(seconds), land_input_m3=float(land.sum()), direct_rain_m3=float(rain.sum()),
                   evaporation_m3=loss, storage_before_m3=before, storage_after_m3=after, export_m3=exported,
                   residual_m3=before + float(land.sum()) + float(rain.sum()) - after - loss - exported)
        if channel_retention is not None:
            row['channel_loss_m3'] = channel_loss
            row['residual_m3'] -= channel_loss
        if boundary_inflow_m3 is not None:
            row['boundary_inflow_m3'] = float(inflow.sum())
        return dict(arrays=dict(monthly_discharge_m3_s=(flow / seconds).reshape((1,) + self.shape),
                    lake_storage_m3=storage, wet_mask=wet.reshape(self.shape), water_surface_m=surface.reshape(self.shape),
                    lake_pool_ids=np.arange(1, storage.size + 1), lake_anchor_cell_id=self.anchors,
                    owner_id=owner_id.reshape(self.shape), channel_receiver=channel_receiver,
                    channel_order=channel_order, **accounting),
                    metadata=dict(algorithm='tg-natural-fill-spill-merge-monthly-2', monthly_ledger=[row],
                    transfers=[dict(saddle_cells=self.faces[node].tolist(), sill_m=float(self.birth[node]),
                                    left_to_right_m3=float(transfers[node])) for node in np.flatnonzero(transfers)],
                    lake_flow_policy='true-bed subpool storage; cross actual saddles before filling shared stage',
                    non_channel_uphill_edges=int(rising.size)))


@njit(cache=True)
def _spill_stage_owners(parent, merged):
    active = np.arange(parent.size)
    for node in range(parent.size - 1, -1, -1):
        above = parent[node]
        if above >= 0 and merged[active[above]]:
            active[node] = active[above]
    return active


def route_csr_water_interval(network, runoff_m3, precipitation_mm, evaporation_mm, seconds, *,
                             initial_storage_m3=None, reuse_dry_route=False):
    """One explicit monthly source impulse and TG finite-conductance exchange.

    Real-bed sink owners have exclusive hypsometry. Adjacent owners exchange
    only over their actual CSR saddle; partial disconnected subbasins never
    share a lake stock. Interbasin face volumes are schematic transfers, while
    channel discharge describes real-bed hillslopes to first wet cell/sink.
    """
    g = network.reservoirs
    shape, z = network.shape, network.bed_m
    n = z.size
    stocks = np.zeros(0 if g is None else g.owner_count) if initial_storage_m3 is None else np.asarray(initial_storage_m3, float)
    state = (dict(wet_mask=np.zeros(n,bool),stage_by_cell_m=z.copy(),depth_by_cell_m=np.zeros(n))
             if g is None else g.geometry_at_volumes(stocks))
    wet = state['wet_mask']
    def field(value):
        value = np.asarray(value,float).reshape(n)
        if not np.isfinite(value).all() or np.any(value<0):
            raise ValueError('finite nonnegative same-grid water input required')
        return value
    if not np.isfinite(seconds) or seconds <= 0:
        raise ValueError('positive finite interval seconds required')
    runoff, rain, evaporation = map(field,(runoff_m3,precipitation_mm,evaporation_mm))
    land_input = np.where(wet,0.,runoff)
    direct_rain = np.where(wet,rain*network.area_m2/1000.,0.)
    local = land_input+direct_rain
    demand = np.where(wet,evaporation*network.area_m2/1000.,0.)
    free = np.ones(n,bool) if g is None else g.cell_owner < 0
    free_flow = drainage.accumulate_graph(network.receiver,network.order,np.where(free,local,0.))
    export = np.where(network.terminal,free_flow,0.)
    boundary_source = np.zeros(n)
    before = float(stocks.sum())
    loss, correction, transfers = 0., 0., []
    if g is not None:
        supplied = g.aggregate_cells(local)
        result = g.advance(stocks+supplied,np.zeros(g.owner_count),float(seconds),
                           withdrawal_m3=g.aggregate_cells(demand))
        stocks = result['owner_stocks_m3']
        loss = float(result['withdrawn_m3'].sum())
        correction = float(result['budget']['roundoff_correction_m3'])
        boundary_source = np.zeros(n)
        for face, amount in zip(g.topology['engineering_boundaries'],result['boundary_exports_m3']):
            boundary_source[face['receiver_cell_id']] += amount
        boundary_flow = drainage.accumulate_graph(network.receiver,network.order,boundary_source)
        export[network.terminal] += boundary_flow[network.terminal]
        for face, amount in zip(g.topology['faces'],result['face_net_m3']):
            a,b=face['cell_ids']
            if amount < 0: a,b=b,a
            if abs(amount)>0:
                transfers.append(dict(nodes=[int(a),int(b)],volume_m3=abs(float(amount)),
                    semantics='CSR saddle transfer; not visible channel discharge'))
        state = g.geometry_at_volumes(stocks)
    wet = state['wet_mask']
    # Routing head includes actual stored-water stage at the current shore.
    from terrain_pipeline.world_lake_basin_geometry import _bed_routes
    if g is None and reuse_dry_route:
        rec, order = network.receiver.copy(), network.order.copy()
    else:
        rec,order,_ = _bed_routes(state['stage_by_cell_m'],network.mesh.indptr,network.mesh.indices,network.terminal)
    rec[wet]=-1
    flow = drainage.accumulate_graph(rec,order,land_input+boundary_source)
    flow[network.terminal] = export[network.terminal]
    surface = np.where(wet,state['stage_by_cell_m'],np.nan)
    anchors = np.zeros(0,np.int64) if g is None else np.asarray(g.topology['arrays']['leaf_ids'],np.int64)
    ids = np.zeros(n,np.int32) if g is None else np.where(g.cell_owner>=0,g.cell_owner+1,0).astype(np.int32)
    row=dict(interval_seconds=float(seconds),land_input_m3=float(land_input.sum()),
        direct_rain_m3=float(direct_rain.sum()),evaporation_m3=loss,storage_before_m3=before,
        storage_after_m3=float(stocks.sum()),export_m3=float(export.sum()),
        roundoff_correction_m3=correction,
        residual_m3=before+float(local.sum())+correction-loss-float(stocks.sum())-float(export.sum()))
    return dict(arrays=dict(monthly_discharge_m3_s=(flow/seconds).reshape((1,)+shape),
        lake_storage_m3=stocks,wet_mask=wet.reshape(shape),water_surface_m=surface.reshape(shape),
        lake_pool_ids=np.arange(1,stocks.size+1),lake_anchor_cell_id=anchors,
        owner_id=ids.reshape(shape),channel_receiver=rec,channel_order=order),
        metadata=dict(algorithm='tg-csr-monthly-water-1',monthly_ledger=[row],
            transfers=transfers,storage_shape='exclusive real-bed sink owners',
            lake_flow_policy='finite TG saddle exchange; hillslope channel Q excludes schematic transfers'))
