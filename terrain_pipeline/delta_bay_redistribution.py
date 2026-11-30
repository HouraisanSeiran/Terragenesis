"""Finite geological replacement of existing bay cover, without physical time.

Minimum-cost D4 routing is a declared placement preference, not solved water
flow or calibrated sediment dynamics. All protection is supplied as bounds.
"""
import math

import numpy as np
from scipy import ndimage
from skimage.graph import MCP_Geometric


def _smoothstep(value):
    value = np.clip(value, 0., 1.)
    return value**2 * (3. - 2. * value)


def _raster(value, shape, name):
    array = np.asarray(value)
    if (array.shape != shape or array.dtype.kind not in 'fiu'
            or not np.isfinite(array).all()):
        raise ValueError(f'{name} must be a matching finite real raster')
    return array.astype(np.float64, copy=False)


def _sources(source_cells, wet):
    result = []
    try:
        for cell in source_cells:
            if (len(cell) != 2 or any(isinstance(v, (bool, np.bool_))
                    or not isinstance(v, (int, np.integer)) for v in cell)):
                raise ValueError('source cells must be integer row/column pairs')
            row, col = map(int, cell)
            if not (0 <= row < wet.shape[0] and 0 <= col < wet.shape[1] and wet[row, col]):
                raise ValueError('source cells must be in-grid wet flow cells')
            result.append((row, col))
    except (TypeError, IndexError) as exc:
        raise ValueError('source cells must be integer row/column pairs') from exc
    if len(set(result)) != len(result):
        raise ValueError('source cells must be unique')
    return sorted(result)


def _transition_cost(cost, components, component_id, bounds, spacing, transition):
    """Extend one component's finite costs within its padded local crop."""
    local = (components[bounds] == component_id) & np.isfinite(cost[bounds])
    cells = np.argwhere(local)
    origin = np.array([axis.start for axis in bounds])
    lower = np.maximum(origin + cells.min(axis=0) - 1, 0)
    upper = np.minimum(origin + cells.max(axis=0) + 2, cost.shape)
    crop = tuple(slice(int(a), int(b)) for a, b in zip(lower, upper))
    valid = (components[crop] == component_id) & np.isfinite(cost[crop])
    nearest = ndimage.distance_transform_edt(~valid, return_distances=False, return_indices=True)
    extended = cost[crop][tuple(nearest)]
    gradients = [np.gradient(extended, spacing, axis=axis) if extended.shape[axis] > 1
                 else np.zeros_like(extended) for axis in (0, 1)]
    scale = np.maximum(np.hypot(*gradients), 1.) * transition
    return crop, scale


def _allocate_receiver(cost, capacity, transition_cost, target):
    if target <= 0. or not len(capacity):
        return np.zeros_like(capacity), None
    if target >= float(capacity.sum()):
        return capacity.copy(), float(np.max(cost + transition_cost))
    lo = 0.
    hi = float(np.max(cost + transition_cost))
    for _ in range(64):
        cutoff = (lo + hi) * .5
        proposed = capacity * _smoothstep((cutoff - cost) / transition_cost)
        if float(proposed.sum()) > target:
            hi = cutoff
        else:
            lo = cutoff
    allocated = capacity * _smoothstep((lo - cost) / transition_cost)
    actual = float(allocated.sum())
    if actual > target:
        allocated *= target / actual
    return allocated, lo


def redistribute_bay_cover(bed_m, cover_thickness_m, *, flow_mask, source_cells,
                           donor_floor_m, receiver_ceiling_m, spacing_m, porosity=.4,
                           max_transfer_solid_m3=40e6, front_transition_m=1500., max_path_m=25000.):
    """Pair bounded cover cuts with source-reachable coastal accommodation.

    Flow is D4-connected negative-bed cells inside flow_mask. Sources are exact
    wet row/column cells, never relocated. Floors/ceilings must leave zero
    capacity outside flow_mask and donor/receiver capacities cannot overlap.
    Both capacities receive the physical path-end taper before stock solving.
    Components share a binding total budget by one common feasible-stock ratio.
    No-op beds retain exact input dtype/bytes; changed beds are float64.
    """
    original = np.asarray(bed_m)
    if original.ndim != 2 or not original.size:
        raise ValueError('bed_m must be a nonempty two-dimensional raster')
    bed = _raster(original, original.shape, 'bed_m')
    cover = _raster(cover_thickness_m, bed.shape, 'cover_thickness_m')
    floor = _raster(donor_floor_m, bed.shape, 'donor_floor_m')
    ceiling = _raster(receiver_ceiling_m, bed.shape, 'receiver_ceiling_m')
    flow = np.asarray(flow_mask)
    if flow.shape != bed.shape or flow.dtype.kind != 'b':
        raise ValueError('flow_mask must be a matching boolean raster')
    parameters = (spacing_m, porosity, max_transfer_solid_m3, front_transition_m, max_path_m)
    if (any(isinstance(v, (bool, np.bool_)) or not isinstance(v, (int, float, np.integer, np.floating))
            or not math.isfinite(v) for v in parameters)
            or spacing_m <= 0 or not 0 <= porosity < 1 or max_transfer_solid_m3 < 0
            or not 0 < front_transition_m <= max_path_m):
        raise ValueError('invalid metric lengths, porosity or finite transfer budget')
    if (np.any(cover < 0.) or np.any(floor > bed) or np.any(floor < bed-cover)
            or np.any(ceiling < bed)):
        raise ValueError('invalid nonnegative cover or donor/receiver bounds')
    donor_depth = bed - floor
    receiver_depth = ceiling - bed
    if np.any((donor_depth > 0.) & (receiver_depth > 0.)):
        raise ValueError('donor and receiver accommodation must not overlap')
    if np.any((~flow) & ((donor_depth > 0.) | (receiver_depth > 0.))):
        raise ValueError('positive accommodation outside flow_mask is forbidden')
    wet = flow & (bed < 0.)
    sources = _sources(source_cells, wet)
    components, component_count = ndimage.label(wet)
    distance = np.full(bed.shape, np.inf)
    cost = np.full(bed.shape, np.inf)
    if sources:
        distance, _ = MCP_Geometric(np.where(wet, 1., np.inf),
            fully_connected=False, sampling=(spacing_m,spacing_m)).find_costs(sources)
        resistance = 1. + .055 * np.maximum(-bed, 0.)
        cost, _ = MCP_Geometric(np.where(wet,resistance,np.inf),
            fully_connected=False, sampling=(spacing_m,spacing_m)).find_costs(sources)
    reachable = np.isfinite(distance) & (distance <= max_path_m) & wet
    path_weight = np.zeros(bed.shape)
    path_weight[reachable] = _smoothstep((max_path_m-distance[reachable]) / front_transition_m)
    factor = float(spacing_m)**2 * (1. - float(porosity))
    donor_capacity = donor_depth * path_weight * factor
    receiver_capacity = receiver_depth * path_weight * factor
    cut = np.zeros(bed.shape)
    fill = np.zeros(bed.shape)
    front_fraction = np.zeros(bed.shape)
    # Group cells with a stable order so the stock reductions keep the same
    # row-major summation as the previous per-component masks.
    wet_ids = np.flatnonzero(wet)
    labels = components.ravel()[wet_ids]
    grouped_ids = wet_ids[np.argsort(labels, kind='stable')] if component_count > 1 else wet_ids
    offsets = np.cumsum(np.bincount(labels, minlength=component_count + 1))
    source_counts = np.bincount(np.array([components[cell] for cell in sources], dtype=np.intp),
                                minlength=component_count + 1)
    del wet_ids, labels
    donors_by_cell, receivers_by_cell = donor_capacity.ravel(), receiver_capacity.ravel()
    cut_by_cell, fill_by_cell = cut.ravel(), fill.ravel()
    records = []
    for component_id, (start, end) in enumerate(zip(offsets[:-1], offsets[1:]), 1):
        cells = grouped_ids[start:end]
        donors = float(donors_by_cell[cells].sum())
        receivers = float(receivers_by_cell[cells].sum())
        records.append(dict(component_id=component_id,
            source_count=int(source_counts[component_id]),
            donor_capacity_solid_m3=donors, receiver_capacity_solid_m3=receivers,
            feasible_solid_m3=min(donors,receivers)))
    feasible = float(sum(r['feasible_solid_m3'] for r in records))
    total_target = min(float(max_transfer_solid_m3), feasible)
    ratio = total_target / feasible if feasible > 0. else 0.
    bounds = ndimage.find_objects(components, max_label=component_count) if ratio > 0. else ()
    for record, start, end in zip(records, offsets[:-1], offsets[1:]):
        component_id = record['component_id']
        cells = grouped_ids[start:end]
        target = record['feasible_solid_m3'] * ratio
        cutoff = None
        if target > 0.:
            crop, transition_cost = _transition_cost(cost, components, component_id,
                bounds[component_id - 1], float(spacing_m), float(front_transition_m))
            receiver = receiver_capacity[crop] > 0.
            receiver &= components[crop] == component_id
            # Cost ordering is stable even when all entries have equal cost.
            ids = np.flatnonzero(receiver)
            order = ids[np.argsort(cost[crop].ravel()[ids], kind='stable')]
            allocated, cutoff = _allocate_receiver(cost[crop].ravel()[order],
                receiver_capacity[crop].ravel()[order], transition_cost.ravel()[order], target)
            positions = np.unravel_index(order, receiver.shape)
            fill[crop][positions] = allocated
            front_fraction[crop][positions] = allocated / receiver_capacity[crop][positions]
            actual = float(allocated.sum())
            cut_by_cell[cells] = donors_by_cell[cells] * (actual / record['donor_capacity_solid_m3'])
        removed = float(cut_by_cell[cells].sum())
        placed = float(fill_by_cell[cells].sum())
        record.update(budget_target_solid_m3=target, cut_solid_m3=removed, fill_solid_m3=placed,
            unfilled_receiver_capacity_solid_m3=record['receiver_capacity_solid_m3']-placed,
            solid_residual_m3=placed-removed, transport_cost_cutoff_m=cutoff)
    output = bed + (fill-cut)/factor if np.any(cut) or np.any(fill) else original.copy()
    delta_solid = (output.astype(np.float64)-bed) * factor
    delta_by_cell = delta_solid.ravel()
    for record, start, end in zip(records, offsets[:-1], offsets[1:]):
        net = float(delta_by_cell[grouped_ids[start:end]].sum())
        record.update(net_dem_solid_m3=net,
            dem_reconciliation_residual_m3=net-record['solid_residual_m3'])
    gross_cut, gross_fill = float(cut.sum()),float(fill.sum())
    net = float(delta_solid.sum())
    ledger = dict(cut_solid_m3=gross_cut,fill_solid_m3=gross_fill,
        net_dem_solid_m3=net,solid_residual_m3=gross_fill-gross_cut,
        dem_reconciliation_residual_m3=net-(gross_fill-gross_cut),
        max_transfer_solid_m3=float(max_transfer_solid_m3),feasible_solid_m3=feasible,
        component_budget_scale=ratio,unused_budget_solid_m3=max(0.,float(max_transfer_solid_m3)-gross_fill),
        declared_donor_capacity_solid_m3=float(donor_depth[flow].sum()*factor),
        declared_receiver_capacity_solid_m3=float(receiver_depth[flow].sum()*factor),
        effective_donor_capacity_solid_m3=float(donor_capacity.sum()),
        effective_receiver_capacity_solid_m3=float(receiver_capacity.sum()),
        unfilled_declared_receiver_capacity_solid_m3=float(receiver_depth[flow].sum()*factor)-gross_fill,
        components=records,external_solid_m3=0.,external_water_m3=0.,event_solid_m3=0.,physical_elapsed_s=0.)
    identity = dict(algorithm='finite-geological-bay-cover-redistribution-v1',
        spacing_m=float(spacing_m),porosity=float(porosity),source_cells=[list(s) for s in sources],
        max_transfer_solid_m3=float(max_transfer_solid_m3),front_transition_m=float(front_transition_m),
        max_path_m=float(max_path_m),routing='skimage.graph.MCP_Geometric, fully_connected=False, metric sampling; wet flow D4',
        transport_resistance='1 + 0.055*max(-bed_m,0), geometric face averaging',
        path_capacity_taper='smoothstep((max_path_m-D4_distance_m)/front_transition_m), clipped0..1, before stock solve for donor and receiver',
        receiver_front='stable cost order; smoothstep cutoff; transition_cost=max(local metric cost gradient,1)*front_transition_m; finite component-only cost extension;64-step bisection',
        semantics='alternative placement of finite existing cover at geological t0; no water-flow solve, physical years, external supply or entrainment')
    return dict(bed_m=output,cut_solid_m3=cut,fill_solid_m3=fill,path_distance_m=distance,
        transport_cost_m=cost,component_id=components,reachable_mask=reachable,
        donor_capacity_solid_m3=donor_capacity,receiver_capacity_solid_m3=receiver_capacity,
        path_weight=path_weight,front_fraction=front_fraction,ledger=ledger,identity=identity)
