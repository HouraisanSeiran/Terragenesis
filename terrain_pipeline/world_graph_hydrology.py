"""Irregular-graph hydrology for the fast world layer (no D8, no 8-neighbour direction set).

Extracted from ``app/world_relief/td_freeze_v6.py`` / ``td_hydro.py`` so the fast world layer does not import any D8 module.
Routing and accumulation are Terragenesis ``terrain_pipeline.drainage`` (``grid_mesh``, ``route_graph``,
``accumulate_graph``), imported read-only. Needs numba: run with the Terragenesis venv.

Coarse-scale changes against v6: the breach-then-lake loop has a small ``max_passes`` (default 4: later passes only lower a few
shallow pits), thresholds are given by the caller in m2 and scale with the grid spacing.
"""
from __future__ import annotations

import hashlib
from pathlib import Path

import numpy as np
from scipy import ndimage, sparse
from scipy.sparse import csgraph

EPS_DROP = 0.01          # m of fall per breached node
WET_TOL = 1e-4           # m, filled-minus-bed tolerance for depression membership
RUNOFF_LAKES_POLICY = 'runoff-lakes-v3'
RUNOFF_LAKES_ALGORITHM = 'terragenesis-natural-fill-spill-merge-runoff-lakes-2'
SMOOTH_STRENGTH = 0.25
SMOOTH_MAX_OFFSET_FRAC = 0.2     # of the grid spacing (v6: 200 m at 960 m)
SMOOTH_PASSES = 4
TG_FILES = ('terrain_pipeline/drainage.py', 'terrain_pipeline/world_graph_hydrology.py', 'terrain_pipeline/world_lake_basin_geometry.py', 'terrain_pipeline/world_process_hydrology.py', 'terrain_pipeline/world_csr_reservoir_adapter.py', 'terrain_pipeline/world_csr_reservoir_year.py', 'terrain_pipeline/world_lake_year.py', 'terrain_pipeline/world_river_flow_network.py', 'terrain_pipeline/world_surface_hydrology.py', 'terrain_pipeline/world_climate_hydrology.py', 'terrain_pipeline/world_environment.py', 'terrain_pipeline/world_climate.py', 'terrain_pipeline/world_glacier.py', 'terrain_pipeline/world_config.py', 'terrain_pipeline/common_infra.py', 'terrain_pipeline/basin_storage.py', 'terrain_pipeline/lake.py', 'terrain_pipeline/runoff.py', 'terrain_pipeline/soil_water.py', 'terrain_pipeline/climate_forcing.py', 'terrain_pipeline/surface_hydraulics.py', 'terrain_pipeline/surface_rivers/metric_bed_update.py', 'terrain_pipeline/surface_rivers/metric_sediment.py', 'terrain_pipeline/surface_rivers/metric_backbone_precompute.py')


def terragenesis_root():
    return Path(__file__).resolve().parents[1]


def load_terragenesis(root=None):
    from terrain_pipeline import drainage
    return drainage, drainage


def build_graph(shape, first, spacing, mesh_seed, period_x_m=None):
    """The TG irregular mesh. With ``period_x_m`` (east-west wrapped game worlds) the last and first columns are
    joined: each row pair across the seam gets its horizontal edge and the shorter of the two quad diagonals,
    edge lengths use the periodic x distance, and the mesh carries ``period_x_m``. Existing edges keep their order."""
    _, grid = load_terragenesis()
    mesh = grid.grid_mesh(tuple(int(v) for v in shape), x0_m=float(first[0]), z0_m=float(first[1]), dx_m=float(spacing),
                          world_seed=int(mesh_seed))
    if not period_x_m:
        return mesh
    return _join_seam(mesh, float(period_x_m))


def wrap_dx(mesh, dx):
    """x differences folded into one period for a wrapped mesh; unchanged otherwise."""
    period = getattr(mesh, 'period_x_m', None)
    if not period:
        return dx
    return dx - period * np.rint(np.asarray(dx, np.float64) / period)


def _join_seam(mesh, period):
    from dataclasses import fields, make_dataclass
    rows, cols = mesh.shape
    if cols < 3:
        raise ValueError('a wrapped mesh needs at least three columns')
    x, z = mesh.node_x_m, mesh.node_z_m
    east = np.arange(rows) * cols + cols - 1
    west = np.arange(rows) * cols
    pairs = [(int(e), int(w)) for e, w in zip(east, west)]
    for r in range(rows - 1):
        a = (int(east[r]), int(west[r + 1])); b = (int(east[r + 1]), int(west[r]))
        la = np.hypot(x[a[1]] + period - x[a[0]], z[a[1]] - z[a[0]])
        lb = np.hypot(x[b[1]] + period - x[b[0]], z[b[1]] - z[b[0]])
        pairs.append(a if la <= lb else b)
    extra = {}
    for e, w in pairs:
        extra.setdefault(e, []).append(w); extra.setdefault(w, []).append(e)
    n = rows * cols
    counts = np.diff(mesh.indptr).astype(np.int64)
    add = np.zeros(n, np.int64)
    for node, targets in extra.items():
        add[node] = len(targets)
    indptr = np.concatenate([[0], np.cumsum(counts + add)]).astype(mesh.indptr.dtype)
    indices = np.empty(int(indptr[-1]), mesh.indices.dtype)
    lengths = np.empty(int(indptr[-1]), np.float64)
    for node in range(n):
        a0, a1 = int(mesh.indptr[node]), int(mesh.indptr[node + 1])
        b0 = int(indptr[node]); k = a1 - a0
        indices[b0:b0 + k] = mesh.indices[a0:a1]
        lengths[b0:b0 + k] = mesh.edge_length_m[a0:a1]
        for j, target in enumerate(sorted(extra.get(node, ()))):
            indices[b0 + k + j] = target
            dx = x[target] - x[node]; dx -= period * np.rint(dx / period)
            lengths[b0 + k + j] = np.hypot(dx, z[target] - z[node])
    for array in (indptr, indices, lengths):
        array.flags.writeable = False
    cls = make_dataclass('PeriodicMesh', [('period_x_m', float, 0.0)], bases=(type(mesh),), frozen=True)
    values = {f.name: getattr(mesh, f.name) for f in fields(mesh)}
    values.update(indptr=indptr, indices=indices, edge_length_m=lengths)
    return cls(**values, period_x_m=period)


# ------------------------------------------------------------------ depressions / breaching
def graph_depression_labels(mesh, bed, filled, ocean):
    n = bed.size
    wet = (filled - bed > WET_TOL) & ~ocean
    src = np.repeat(np.arange(n, dtype=np.int32), np.diff(mesh.indptr))
    dst = mesh.indices
    both = wet[src] & wet[dst] & (filled[src] == filled[dst])
    g = sparse.coo_matrix((np.ones(int(both.sum()), np.int8), (src[both], dst[both])), shape=(n, n))
    _, comp = csgraph.connected_components(g, directed=False)
    labels = np.zeros(n, np.int64)
    _, inverse = np.unique(comp[wet], return_inverse=True)
    labels[wet] = inverse + 1
    return labels, wet


def prepare_spill_route(bed, mesh, outlets):
    """Prepare the shared lake solver's route from a declared finite outlet mask."""
    drainage, _ = load_terragenesis()
    bed = np.asarray(bed, dtype=np.float64)
    outlets = np.asarray(outlets, dtype=bool)
    route = drainage.route_graph(bed, outlets, mesh)
    labels, _ = graph_depression_labels(mesh, bed.ravel(), route.filled.ravel(), outlets.ravel())
    return dict(filled=route.filled, lake_id=labels.reshape(bed.shape),
                receiver=route.receiver, order=route.order)


def unit_stats(bed, filled, labels):
    flat = labels.ravel()
    wet_idx = np.flatnonzero(flat)
    if wet_idx.size == 0:
        e = np.zeros(0)
        return dict(count=e.astype(np.int64), level=e, depth=e, pit=e.astype(np.int64))
    lab = flat[wet_idx]
    bed_flat = bed.ravel()
    order = np.lexsort((bed_flat[wet_idx], lab))
    sorted_lab = lab[order]
    first = np.r_[0, np.flatnonzero(np.diff(sorted_lab)) + 1]
    pit = wet_idx[order[first]]
    count = np.bincount(lab - 1)
    level = filled.ravel()[pit]
    return dict(count=count, level=level, depth=level - bed_flat[pit], pit=pit)


def classify(stats, bed, spacing, depth_min_m, area_min_m2):
    """keep = deep AND wide, or a closed basin whose lowest node is below sea level."""
    area = stats['count'] * float(spacing) ** 2
    below_sea = bed.ravel()[stats['pit']] < 0 if stats['pit'].size else np.zeros(0, bool)
    return ((stats['depth'] >= depth_min_m) & (area >= area_min_m2)) | below_sea


def breach_graph(bed, receiver, pits, ocean):
    base = np.asarray(bed).ravel()
    new = base.copy()
    rec = np.asarray(receiver).ravel()
    oc = np.asarray(ocean).ravel()
    cut = 0
    for p in pits:
        cur = int(p); prof = float(base[cur]); floor = 0.0 if prof >= 0 else -np.inf
        for _ in range(base.size):
            nxt = int(rec[cur])
            if nxt < 0 or oc[nxt]:
                break
            if base[nxt] < prof - EPS_DROP:
                break
            prof = max(prof - EPS_DROP, floor)
            if new[nxt] > prof:
                new[nxt] = prof; cut += 1
            cur = nxt
    return new.reshape(np.shape(bed)), cut


def lake_filter(keep, labels, receiver, order, spacing, drain, forbid=None, min_catch_m2=0.0):
    """v4 lake rules on top of classify: a depression touching a `forbid` node (ridge envelope) is not a lake, and a lake
    needs a contributing area of at least min_catch_m2 at its outlet. Rejected depressions are breached like shallow ones."""
    info = dict(rejected_on_ridge=0, rejected_small_catchment=0)
    if keep.size == 0 or (forbid is None and min_catch_m2 <= 0):
        return keep, info
    flat = np.asarray(labels).ravel()
    if forbid is not None:
        hit = np.bincount(flat[np.asarray(forbid).ravel() & (flat > 0)], minlength=keep.size + 1)[1:keep.size + 1] > 0
        info['rejected_on_ridge'] = int((keep & hit).sum())
        keep = keep & ~hit
    if min_catch_m2 > 0:
        area = np.asarray(drain.accumulate_graph(np.asarray(receiver, np.int64), np.asarray(order, np.int64),
                                                 np.full(flat.size, spacing * spacing))).ravel()
        catch = np.zeros(keep.size + 1)
        np.maximum.at(catch, flat, area)
        small = catch[1:] < float(min_catch_m2)
        info['rejected_small_catchment'] = int((keep & small).sum())
        keep = keep & ~small
    return keep, info


def hydrology(bed0, ocean, mesh, outlets, depth_min_m, area_min_m2, max_passes=4, log=None, forbid=None, min_catch_m2=0.0,
              retain_original_route=False):
    """Breach-then-lake on the irregular graph. Returns dict(bed, filled, receiver, order, area_m2, lake_id, ...).

    forbid / min_catch_m2 (v4, default off = unchanged behaviour): see lake_filter."""
    drain, _ = load_terragenesis()
    spacing = float(mesh.spacing_m)
    bed = np.asarray(bed0, np.float64).copy()
    oc = np.asarray(ocean, bool).ravel()
    passes = []; route = None; original_route = None
    for k in range(max_passes):
        route = drain.route_graph(bed, outlets, mesh)
        filled = np.asarray(route.filled).ravel()
        labels, _ = graph_depression_labels(mesh, bed.ravel(), filled, oc)
        if retain_original_route and original_route is None:
            original_route = dict(filled=filled.reshape(bed.shape).copy(), lake_id=labels.astype(np.int32).reshape(bed.shape),
                                  receiver=np.asarray(route.receiver, np.int64).copy(), order=np.asarray(route.order, np.int64).copy())
        st = unit_stats(bed.ravel(), filled, labels)
        keep = classify(st, bed.ravel(), spacing, depth_min_m, area_min_m2)
        keep, finfo = lake_filter(keep, labels, route.receiver, route.order, spacing, drain, forbid, min_catch_m2)
        failing = np.flatnonzero(~keep)
        passes.append(dict(pass_index=k, depressions=int(keep.size), failing=int(failing.size), kept=int(keep.sum()), **finfo))
        if log:
            log(passes[-1])
        if failing.size == 0:
            break
        bed, cut = breach_graph(bed, np.asarray(route.receiver), st['pit'][failing], oc)
        passes[-1]['cells_lowered'] = int(cut)
        route = None
        if cut == 0:
            break
    if route is None:
        route = drain.route_graph(bed, outlets, mesh)
    filled = np.asarray(route.filled).ravel()
    labels, _ = graph_depression_labels(mesh, bed.ravel(), filled, oc)
    if retain_original_route and original_route is None:
        original_route = dict(filled=filled.reshape(bed.shape).copy(), lake_id=labels.astype(np.int32).reshape(bed.shape),
                              receiver=np.asarray(route.receiver, np.int64).copy(), order=np.asarray(route.order, np.int64).copy())
    st = unit_stats(bed.ravel(), filled, labels)
    keep = classify(st, bed.ravel(), spacing, depth_min_m, area_min_m2)
    keep, _ = lake_filter(keep, labels, route.receiver, route.order, spacing, drain, forbid, min_catch_m2)
    remap = np.zeros(keep.size + 1, np.int64)
    remap[1:][keep] = np.arange(1, int(keep.sum()) + 1)
    lake_id = remap[labels]
    receiver = np.array(route.receiver, np.int64)
    order = np.array(route.order, np.int64)
    area = drain.accumulate_graph(receiver, order, np.full(receiver.size, spacing * spacing))
    result = dict(bed=bed, filled=filled.reshape(bed.shape), receiver=receiver, order=order, area_m2=np.asarray(area).ravel(),
                  lake_id=lake_id.astype(np.int32).reshape(bed.shape), passes=passes,
                  unresolved_depressions=int((~keep).sum()), kept_lakes=int(keep.sum()))
    if original_route is not None:
        result['original_route'] = original_route
    return result


def route_area(bed, outlets, mesh):
    """One routing + accumulation (used by the optional coarse erosion). Returns (filled, receiver, order, area_m2)."""
    drain, _ = load_terragenesis()
    route = drain.route_graph(bed, outlets, mesh)
    receiver = np.asarray(route.receiver, np.int64)
    order = np.asarray(route.order, np.int64)
    sp = float(mesh.spacing_m)
    area = np.asarray(drain.accumulate_graph(receiver, order, np.full(receiver.size, sp * sp))).ravel()
    return np.asarray(route.filled).ravel(), receiver, order, area


def receiver_order(receiver):
    """Receiver-first order after explicit lake-interior routing; reject cycles."""
    from terrain_pipeline.common_infra import receiver_first_order

    rec = np.asarray(receiver, np.int64).ravel()
    return receiver_first_order(rec, cycle_message='Lake routing introduced a receiver cycle')


def select_terrain_lakes(elevation, hyd, mesh, ocean, spacing, threshold, *, protected=None, lagoon=None,
                         min_depth_m=5.0, min_area_m2=300e6, min_catch_m2=3000e6, catchment_ratio=2.0, min_cells=6):
    """Qualify spill lakes on the original bed; supply is an explicit terrain-only assumption.

    The existing deep/large-or-negative shortlist is checked against original, unbreached
    depressions. Each accepted basin uses one original natural spill and a graph BFS to
    connect its submerged nodes. No lake bed or spill barrier is excavated. Direct exterior
    land catchment counts each upstream cell once, stopping at the first original basin.
    """
    drain, _ = load_terragenesis()
    shape = np.shape(elevation)
    bed = np.asarray(elevation, np.float64).ravel()
    original = hyd['original_route']
    raw_labels = np.asarray(original['lake_id'], np.int32).ravel()
    filled = np.asarray(original['filled'], np.float64).ravel()
    receiver = np.asarray(original['receiver'], np.int64).ravel().copy()
    order = np.asarray(original['order'], np.int64).ravel()
    candidate = np.asarray(hyd['lake_id'], np.int32).ravel()
    candidate_level = np.asarray(hyd['filled'], np.float64).ravel()
    oc = np.asarray(ocean, bool).ravel()
    fixed = oc.copy()
    if protected is not None:
        fixed |= np.asarray(protected, bool).ravel()
    if lagoon is not None:
        fixed |= np.asarray(lagoon, bool).ravel()
    cell_area = float(spacing)**2
    area = np.asarray(drain.accumulate_graph(receiver, order, np.full(bed.size, cell_area))).ravel()
    owner = raw_labels.copy()
    for node in order.tolist():
        nxt = int(receiver[node])
        if owner[node] == 0 and nxt >= 0:
            owner[node] = owner[nxt]
    exterior = np.bincount(owner[(raw_labels == 0) & ~oc], minlength=int(raw_labels.max(initial=0)) + 1) * cell_area
    valid = np.flatnonzero(receiver >= 0)
    inlet = valid[(raw_labels[valid] != raw_labels[receiver[valid]]) & (raw_labels[receiver[valid]] > 0)]
    active_inlet = inlet[area[inlet] >= np.asarray(threshold).ravel()[inlet]]
    inlet_count = np.bincount(raw_labels[receiver[active_inlet]], minlength=len(exterior))
    rank = np.empty(bed.size, np.int64)
    rank[order] = np.arange(bed.size)
    lake_id = np.zeros(bed.size, np.int32)
    surface = np.full(bed.size, np.nan)
    routed = np.zeros(bed.size, bool)
    decisions = []
    used_components = set()
    for label in np.unique(candidate[candidate > 0]).tolist():
        potential = np.flatnonzero((candidate == label) & (candidate_level > bed + WET_TOL))
        components = np.unique(raw_labels[potential])
        components = components[components > 0]
        # A later shallow breach may attach extra original basins to a kept
        # candidate. Only a complete original component at the same natural
        # level is eligible; newly attached cut-only pieces are excluded.
        matching = []
        for item in components.tolist():
            component_nodes = np.flatnonzero(raw_labels == item)
            if (np.all(candidate[component_nodes] == label)
                    and np.allclose(candidate_level[component_nodes], filled[component_nodes], atol=WET_TOL, rtol=0)):
                matching.append(item)
        if len(matching) == 1:
            components = np.asarray(matching)
        reasons = []
        component = int(components[0]) if len(components) == 1 else 0
        nodes = np.flatnonzero(raw_labels == component) if component else np.zeros(0, np.int64)
        if not component or not np.all(candidate[nodes] == label) or component in used_components:
            reasons.append('original_basin_extent_mismatch')
        if nodes.size and not np.allclose(candidate_level[nodes], filled[nodes], atol=WET_TOL, rtol=0):
            reasons.append('original_spill_level_mismatch')
        level = float(filled[nodes[0]]) if nodes.size else 0.
        depth = float((level - bed[nodes]).max(initial=0.))
        lake_area = float(nodes.size * cell_area)
        exterior_area = float(exterior[component]) if component else 0.
        n_inlet = int(inlet_count[component]) if component else 0
        if nodes.size < int(min_cells) or lake_area < float(min_area_m2):
            reasons.append('too_small')
        if depth < float(min_depth_m):
            reasons.append('too_shallow')
        if exterior_area < max(float(min_catch_m2), float(catchment_ratio) * lake_area):
            reasons.append('insufficient_direct_land_catchment')
        if not n_inlet:
            reasons.append('no_active_inflow')
        if fixed[nodes].any():
            reasons.append('protected_or_ocean')
        if nodes.size:
            zz, xx = np.divmod(nodes, shape[1])
            edge_x = np.zeros(xx.shape, bool) if getattr(mesh, 'period_x_m', None) else (xx == 0) | (xx == shape[1] - 1)
            if np.any((zz == 0) | (zz == shape[0] - 1) | edge_x):
                reasons.append('boundary_crossing')
        spill = int(nodes[np.argmin(rank[nodes])]) if nodes.size else -1
        downstream = int(receiver[spill]) if spill >= 0 else -1
        if downstream < 0 or (spill >= 0 and (raw_labels[downstream] == component or bed[downstream] > level + WET_TOL)):
            reasons.append('no_original_natural_spill')
        accepted = not reasons
        record = dict(candidate_id=int(label), original_basin_id=component, accepted=accepted,
                      rejection_reasons=reasons, area_m2=lake_area, maximum_depth_m=depth, water_level_m=level,
                      direct_land_catchment_m2=exterior_area, active_inlet_edges=n_inlet,
                      spill_node=spill if accepted else None, spill_receiver=downstream if accepted else None)
        if accepted:
            next_id = len(used_components) + 1
            lake_id[nodes] = next_id
            surface[nodes] = level
            queue = [spill]
            routed[spill] = True
            for node in queue:
                for neighbor in mesh.indices[mesh.indptr[node]:mesh.indptr[node + 1]]:
                    neighbor = int(neighbor)
                    if lake_id[neighbor] == next_id and not routed[neighbor]:
                        receiver[neighbor] = node
                        routed[neighbor] = True
                        queue.append(neighbor)
            if len(queue) != len(nodes):
                raise ValueError('Original lake component is disconnected on the routing graph')
            used_components.add(component)
            record['lake_id'] = next_id
        decisions.append(record)
    order = receiver_order(receiver)
    area = np.asarray(drain.accumulate_graph(receiver, order, np.full(bed.size, cell_area))).ravel()
    return dict(lake_id=lake_id.reshape(shape), water_surface_m=surface.reshape(shape), receiver=receiver, order=order,
                area_m2=area, decisions=decisions, policy=dict(min_depth_m=float(min_depth_m), min_area_m2=float(min_area_m2),
                min_cells=int(min_cells), min_direct_land_catchment_m2=float(min_catch_m2), catchment_to_lake_ratio=float(catchment_ratio),
                water_supply='assumed sustained inflow; geometric/direct-catchment gates, not a simulated climate or lake-water balance'))


def condition_dry_channels(elevation, hyd, ocean, spacing, threshold, *, protected=None, lagoon=None, land_min_m=2.0, lakes=None):
    """Condition dry channels and retain only lakes compatible with their final inflow.

    A lower upstream dry pit cannot feed a fixed higher lake without backwater.
    Reject that receiving lake, restore its original interior route, and repeat
    from the original bed. The accepted set strictly shrinks on each retry, so
    the candidate count bounds this operation; there is no fixed pass cap.
    """
    if lakes is None:
        return _condition_dry_channels_once(elevation, hyd, ocean, spacing, threshold,
            protected=protected, lagoon=lagoon, land_min_m=land_min_m)
    working = dict(lakes)
    working['lake_id'] = np.asarray(lakes['lake_id'], np.int32).copy()
    working['water_surface_m'] = np.asarray(lakes['water_surface_m'], np.float64).copy()
    working['decisions'] = [dict(row, rejection_reasons=list(row['rejection_reasons'])) for row in lakes['decisions']]
    ids = working['lake_id'].ravel()
    water = working['water_surface_m'].ravel()
    original = hyd['original_route']
    original_receiver = np.asarray(original['receiver'], np.int64).ravel()
    raw_labels = np.asarray(original['lake_id'], np.int32).ravel()
    route = dict(hyd, receiver=np.asarray(lakes['receiver'], np.int64).copy(), order=lakes['order'])
    retries = 0
    while True:
        result, active, stats = _condition_dry_channels_once(elevation, route, ocean, spacing, threshold,
            protected=protected, lagoon=lagoon, land_min_m=land_min_m, lakes=working)
        rec = result['receiver']
        wet = ids > 0
        head = np.asarray(result['filled']).ravel()
        incoming = np.flatnonzero(active & (rec >= 0) & ~wet)
        incoming = incoming[wet[rec[incoming]]]
        uphill = incoming[head[rec[incoming]] > head[incoming] + WET_TOL]
        incompatible = set(ids[rec[uphill]].tolist())
        # Repeat the conservative direct-land gate on the final route, after
        # negative dry sinks have stopped receivers. Stop ownership at every
        # original basin, just as provisional selection does.
        owner = raw_labels.copy()
        for node in result['order'].tolist():
            nxt = int(rec[node])
            if owner[node] == 0 and nxt >= 0:
                owner[node] = owner[nxt]
        exterior = np.bincount(owner[(raw_labels == 0) & ~np.asarray(ocean, bool).ravel()],
            minlength=int(raw_labels.max(initial=0)) + 1) * float(spacing)**2
        inlet_count = np.bincount(ids[rec[incoming]], minlength=int(ids.max(initial=0)) + 1)
        rejected = []
        for row in working['decisions']:
            if not row['accepted']:
                continue
            label = row['lake_id']
            row['final_direct_land_catchment_m2'] = float(exterior[row['original_basin_id']])
            row['final_active_inlet_edges'] = int(inlet_count[label])
            reasons = row['rejection_reasons']
            if label in incompatible:
                reasons.append('incompatible_upstream_dry_base_level')
            minimum = max(working['policy']['min_direct_land_catchment_m2'],
                working['policy']['catchment_to_lake_ratio'] * row['area_m2'])
            if row['final_direct_land_catchment_m2'] < minimum:
                reasons.append('insufficient_final_direct_land_catchment')
            if not row['final_active_inlet_edges']:
                reasons.append('no_final_active_inflow')
            if reasons:
                row['accepted'] = False
                row['rejected_lake_id'] = row.pop('lake_id')
                row['spill_node'] = None
                row['spill_receiver'] = None
                rejected.append(label)
        if not rejected:
            break
        removed = np.isin(ids, rejected)
        ids[removed] = 0
        water[removed] = np.nan
        receiver = np.asarray(route['receiver'], np.int64).copy()
        receiver[removed] = original_receiver[removed]
        route.update(receiver=receiver, order=receiver_order(receiver))
        retries += 1
    # Removing lakes leaves holes in the provisional IDs. Compact only after
    # convergence, keeping final receiver geometry and all decision identities.
    surviving = np.unique(ids[ids > 0])
    mapping = np.zeros(int(ids.max(initial=0)) + 1, np.int32)
    mapping[surviving] = np.arange(1, surviving.size + 1)
    result['lake_id'] = mapping[ids].reshape(np.shape(elevation))
    result['kept_lakes'] = int(surviving.size)
    for row in working['decisions']:
        if row['accepted']:
            row['lake_id'] = int(mapping[row['lake_id']])
    stats.update(accepted_lakes=int(surviving.size), lake_decisions=working['decisions'],
                 lake_rejection_retries=retries)
    return result, active, stats


def _condition_dry_channels_once(elevation, hyd, ocean, spacing, threshold, *, protected=None, lagoon=None, land_min_m=2.0, lakes=None):
    """Publish continuous terrain-only channels; potential flood levels do not imply stored water.

    Keep the existing acyclic graph, except that negative inland beds are explicit closed sinks.
    Lower only active mutable channel cells from the original terrain to remove rises along
    receiver paths. Do not inherit old breach cuts from now-terminated negative-basin paths.
    Fixed island/water beds stay byte-identical; remaining rises are counted.
    This is geometric excavation on a finite coarse graph, not a water/sediment simulation.
    """
    drain, _ = load_terragenesis()
    shape = np.shape(elevation)
    before = np.asarray(elevation, np.float64).ravel()
    oc = np.asarray(ocean, bool).ravel()
    salt = np.zeros(before.size, bool) if lagoon is None else np.asarray(lagoon, bool).ravel()
    support = np.zeros(before.size, bool) if protected is None else np.asarray(protected, bool).ravel()
    lake_id = np.zeros(shape, np.int32) if lakes is None else np.asarray(lakes['lake_id'], np.int32)
    wet = lake_id.ravel() > 0
    water = np.full(before.size, np.nan) if lakes is None else np.asarray(lakes['water_surface_m']).ravel()
    closed = (before < 0) & ~oc & ~salt & ~wet
    fixed = oc | salt | closed | support | wet
    receiver = np.asarray(hyd['receiver'], np.int64).ravel().copy()
    stopped = int(np.count_nonzero(closed & (receiver >= 0)))
    receiver[closed] = -1
    order = np.asarray(hyd['order'], np.int64)
    area = np.asarray(drain.accumulate_graph(receiver, order, np.full(before.size, float(spacing)**2))).ravel()
    active = active_rivers(receiver, order, area, oc | salt, threshold)
    bed = before.copy()
    mutable = active & ~fixed
    bed_list = bed.tolist()
    rec_list = receiver.tolist()
    mutable_list = mutable.tolist()
    for node in order[::-1].tolist():
        downstream = rec_list[node]
        if downstream >= 0 and active[node] and mutable_list[downstream]:
            head = water[node] if wet[node] else bed_list[node]
            bed_list[downstream] = min(bed_list[downstream], max(float(land_min_m), head))
    bed = np.asarray(bed_list, np.float64)
    nodes = np.flatnonzero(active & (receiver >= 0))
    head = np.where(wet, water, bed)
    uphill = nodes[head[receiver[nodes]] > head[nodes] + WET_TOL]
    cuts = np.maximum(before - bed, 0.)
    result = dict(hyd)
    result.update(bed=bed.reshape(shape), filled=np.where(wet, water, bed).reshape(shape), receiver=receiver, order=order, area_m2=area,
                  lake_id=lake_id, kept_lakes=int(lake_id.max(initial=0)),
                  candidate_lake_id=np.asarray(hyd['lake_id'], np.int32).copy(),
                  candidate_water_surface_m=np.where(np.asarray(hyd['lake_id']) > 0, hyd['filled'], np.nan))
    stats = dict(policy='conditional-lakes-v2', changed_cells=int(np.count_nonzero(cuts)),
                 max_cut_m=float(cuts.max(initial=0.)), cut_volume_m3=float(cuts.sum()*float(spacing)**2),
                 closed_sink_nodes=int(closed.sum()), stopped_negative_receiver_edges=stopped,
                 residual_uphill_edges=int(uphill.size),
                 residual_protected_uphill_edges=int(np.count_nonzero(fixed[receiver[uphill]])),
                 max_residual_rise_m=float((head[receiver[uphill]]-head[uphill]).max(initial=0.)),
                 candidate_lakes=int(np.max(hyd['lake_id'], initial=0)),
                 scope='active channels on the fixed finite irregular graph; land floor in m; geometric cuts without sediment budget')
    if lakes is not None:
        stats.update(accepted_lakes=int(lake_id.max(initial=0)), lake_policy=lakes['policy'], lake_decisions=lakes['decisions'])
    return result, active, stats


# ------------------------------------------------------------------ river extraction
def water_forcing(elevation, ocean, spacing, first, seed, supplied=None):
    """Read explicit months, or sample TG's existing local synthetic climate."""
    load_terragenesis()
    from terrain_pipeline.common_infra import identity
    from terrain_pipeline.climate_forcing import MONTH_DAYS
    from terrain_pipeline.soil_water import temperature_index_pet_rate_mm_h
    shape = np.shape(elevation)
    if supplied is None:
        from terrain_pipeline.world_environment import climate_fields
        climate = climate_fields(elevation, world_seed=seed, first_xz_m=first,
            spacing_m=spacing, ocean_mask=ocean, config={'climate_backend': 'legacy-synthetic'})
        supplied = dict(climate['arrays'], source='TG world_environment.climate_fields legacy-synthetic',
                        climate_identity=climate['metadata']['identity'])
    else:
        supplied = dict(supplied)
        if not isinstance(supplied.get('source'), str) or not supplied['source'].strip():
            raise ValueError('water forcing requires an explicit source')
    seconds = np.asarray(supplied.get('month_seconds', MONTH_DAYS * 86400.), np.float64)
    if seconds.shape != (12,) or not np.isfinite(seconds).all() or np.any(seconds <= 0) or np.any(seconds > 32*86400):
        raise ValueError('water forcing requires 12 positive monthly intervals of at most 32 days')
    result = {}
    for key in ('monthly_precipitation_mm', 'monthly_temperature_c', 'monthly_runoff_m3', 'monthly_evaporation_mm'):
        if key not in supplied:
            if key in ('monthly_precipitation_mm', 'monthly_temperature_c'):
                raise ValueError('missing water forcing field: ' + key)
            continue
        value = np.asarray(supplied[key], np.float64)
        if value.shape not in ((12, *shape), (12, np.prod(shape))) or not np.isfinite(value).all():
            raise ValueError('finite same-grid 12-month field required: ' + key)
        if key != 'monthly_temperature_c' and np.any(value < 0):
            raise ValueError('negative water forcing: ' + key)
        result[key] = value.reshape((12, *shape)).copy()
    if 'monthly_evaporation_mm' not in result:
        result['monthly_evaporation_mm'] = temperature_index_pet_rate_mm_h(
            result['monthly_temperature_c']) * seconds[:, None, None] / 3600.
        evaporation = 'TG temperature-index PET proxy for open water; uncalibrated, no lake energy model'
    else:
        evaporation = 'explicit supplied open-water potential evaporation mm/interval'
    if 'monthly_runoff_m3' not in result and not np.array_equal(seconds, MONTH_DAYS * 86400.):
        raise ValueError('TG soil/snow forcing requires the supplied 365-day calendar; other calendars need explicit monthly_runoff_m3')
    meta = dict(source=supplied['source'], climate_identity=supplied.get('climate_identity'),
                evaporation=evaporation, month_seconds=seconds.tolist(),
                calendar='caller 12 consecutive months; annual forcing repeats during declared spinup', calibrated=False)
    meta['identity'] = identity(dict(**result, month_seconds=seconds), meta)
    return result, seconds, meta


def _shore_receivers(bed, mesh, pools, wet, receiver, anchors, overflow):
    """Physical bed routing ends at actual wet shores and every dry bed sink.

    Flood receivers describe schematic interbasin transfers; they cannot supply
    visible dry channels. In particular, a partial lake never pulls a dry sink
    over an internal saddle. Spill transfers are accounted separately.
    """
    from terrain_pipeline.world_lake_basin_geometry import _bed_routes
    terminal = np.asarray(receiver).ravel() < 0
    rec, _, _ = _bed_routes(np.asarray(bed).ravel(), mesh.indptr, mesh.indices, terminal)
    rec[np.asarray(wet).ravel()] = -1
    return rec


def land_runoff_month(fields, month, seconds, dry, soil, snow, area, parameters):
    """Advance the existing snow and soil stocks on dry cells; return m³ and dry-cell terms."""
    from terrain_pipeline.world_environment import _constant_month_bucket, diagnostic_snow_ice
    from terrain_pipeline.soil_water import temperature_index_pet_rate_mm_h

    shape = snow.shape
    dry = np.asarray(dry, bool).reshape(shape)
    dry_flat = dry.ravel()
    snow_result = diagnostic_snow_ice(fields['monthly_temperature_c'][month:month+1],
        fields['monthly_precipitation_mm'][month:month+1], ocean_mask=~dry,
        initial_snow_swe_mm=np.where(dry, snow, 0.), start_month=month+1,
        parameters={'year_end_snow_to_ice_fraction': 0.})
    liquid = snow_result['arrays']['monthly_liquid_water_input_to_bucket_mm'][0].ravel()[dry_flat]
    snow.ravel()[dry_flat] = snow_result['state']['snow_swe_mm'].ravel()[dry_flat]
    state = soil[:, dry_flat].copy()
    pet = temperature_index_pet_rate_mm_h(fields['monthly_temperature_c'][month].ravel()[dry_flat])
    runoff_mm, et = _constant_month_bucket(liquid, state, pet, int(round(seconds/3600.)),
        parameters.infiltration_capacity_mm_h, parameters.soil_capacity_mm,
        parameters.percolation_mm_h, parameters.fast_tau_s, parameters.slow_tau_s)
    soil[:, dry_flat] = state
    local = np.zeros(snow.size)
    dry_area = np.broadcast_to(area, shape).ravel()[dry_flat]
    local[dry_flat] = runoff_mm * dry_area/1000.
    return local.reshape(shape), liquid, et, dry_area


def flow_hydrology(elevation, hyd, mesh, ocean, spacing, threshold, *, world_seed,
                   first_xz_m, params, forcing=None, protected=None, lagoon=None, lake_overflow=True,
                   cell_area_m2=None, retain_monthly_channels=False, retain_spill_accounting=False):
    """Run the shared monthly fill–spill–merge solver on a prepared drainage graph.

    The caller supplies outlet and domain policy through ``hyd['original_route']``.
    Product adapters choose which of the resulting channels to display or retain.
    """
    if not lake_overflow:
        raise ValueError('flow_hydrology uses fill–spill–merge; finite-conductance CSR is an explicit scenario')
    drain, _ = load_terragenesis()
    from terrain_pipeline.common_infra import identity
    from terrain_pipeline.world_process_hydrology import SpillPoolRouter
    from terrain_pipeline.runoff import RunoffParameters, _close, _first_object
    bed = np.asarray(elevation, np.float64)
    shape = bed.shape
    area = float(spacing)**2 if cell_area_m2 is None else np.broadcast_to(
        np.asarray(cell_area_m2, np.float64), shape)
    flat_area = np.broadcast_to(area, shape).ravel()
    if cell_area_m2 is not None and (not np.isfinite(flat_area).all() or np.any(flat_area <= 0.)):
        raise ValueError('water cell areas must be finite and positive')
    def land_volume(depth):
        return float((depth * area).sum() / 1000.)
    salt = np.asarray(ocean, bool).copy()
    if lagoon is not None:
        salt |= np.asarray(lagoon, bool)
    original = hyd['original_route']
    receiver = np.asarray(original['receiver'], np.int64).ravel().copy()
    order = np.asarray(original['order'], np.int64)
    filled = np.asarray(original['filled'], np.float64)
    pools = np.asarray(original['lake_id'], np.int32).copy()
    pools[salt] = 0
    # Frozen island support must not acquire new world-water bodies.
    if protected is not None:
        excluded = np.unique(pools[np.asarray(protected, bool)])
        pools[np.isin(pools, excluded[excluded > 0])] = 0
    fields, seconds, source = water_forcing(bed, salt, spacing, first_xz_m, world_seed, forcing)
    spinup = int(params.get('water_spinup_years', 2))
    output = int(params.get('water_output_years', 1))
    if not 0 <= spinup <= 5 or not 1 <= output <= 3:
        raise ValueError('water spinup must be 0..5 years and output 1..3 years')
    spill_router = SpillPoolRouter(bed, dict(original, lake_id=pools), salt, area, mesh)
    stock = None
    wet = np.zeros(shape, bool)
    soil = np.zeros((3, bed.size))
    snow = np.zeros(shape)
    rp = RunoffParameters()
    output_q, output_runoff, ledgers, warmup_ledger, soil_ledgers = [], [], [], [], []
    saddle_transfer_months = []
    monthly_channels = []
    accounting = {key: [] for key in ('accounting_local_m3', 'accounting_flow_m3', 'accounting_pool_use_m3')}
    for year in range(spinup + output):
        for month in range(12):
            if 'monthly_runoff_m3' in fields:
                local = np.where(salt | wet, 0., fields['monthly_runoff_m3'][month])
            else:
                dry = ~salt & ~wet
                before_soil = land_volume(soil.sum(axis=0).reshape(shape))
                before_snow = land_volume(snow)
                # Do not run a shadow snow/soil column under an actual lake.
                # Existing submerged stores stay frozen until exposed again.
                local, liquid, et, dry_area = land_runoff_month(
                    fields, month, seconds[month], dry, soil, snow, area, rp)
                soil_ledgers.append(dict(year=year, month=month+1,
                    input_liquid_m3=float(np.sum(liquid * dry_area)/1000.),
                    initial_storage_m3=before_soil, final_storage_m3=land_volume(soil.sum(axis=0).reshape(shape)),
                    initial_snow_m3=before_snow, final_snow_m3=land_volume(snow),
                    actual_et_m3=float(np.sum(et * dry_area)/1000.), runoff_m3=float(local.sum())))
            result = spill_router.interval(local,
                fields['monthly_precipitation_mm'][month],
                fields['monthly_evaporation_mm'][month], seconds[month], initial_storage_m3=stock,
                retain_accounting=retain_spill_accounting)
            stock = result['arrays']['lake_storage_m3']
            wet = result['arrays']['wet_mask']
            row = dict(result['metadata']['monthly_ledger'][0], year=year, month=month+1)
            if 'monthly_runoff_m3' not in fields:
                s = soil_ledgers[-1]
                row['precipitation_m3'] = land_volume(np.where(salt, 0., fields['monthly_precipitation_mm'][month]))
                row['soil_et_m3'] = s['actual_et_m3']
                row['whole_water_residual_m3'] = (row['precipitation_m3'] + row['storage_before_m3']
                    + s['initial_storage_m3'] + s['initial_snow_m3'] - row['storage_after_m3']
                    - s['final_storage_m3'] - s['final_snow_m3'] - row['evaporation_m3']
                    - s['actual_et_m3'] - row['export_m3'])
            (warmup_ledger if year < spinup else ledgers).append(row)
            if year >= spinup:
                output_q.append(result['arrays']['monthly_discharge_m3_s'][0])
                output_runoff.append(local)
                saddle_transfer_months.append(dict(year=year, month=month+1, transfers=result['metadata']['transfers']))
                if retain_monthly_channels and year == spinup + output - 1:
                    monthly_channels.append(result['arrays']['channel_receiver'].astype(np.int32))
                if retain_spill_accounting:
                    for key in accounting:
                        accounting[key].append(result['arrays'][key].reshape(shape))
    arrays = result['arrays']
    surface = arrays['water_surface_m']
    labels = np.where(wet, arrays['owner_id'], 0).astype(np.int32)
    anchors = arrays['lake_anchor_cell_id']
    channel_receiver = arrays['channel_receiver']
    channel_order = arrays['channel_order']
    channel_q = arrays['monthly_discharge_m3_s'][0].ravel()
    channel_area = np.asarray(drain.accumulate_graph(receiver, order, flat_area)).ravel()
    mean_q = np.sum(np.asarray(output_q)*np.tile(seconds, output)[:, None, None], axis=0)/(seconds.sum()*output)
    wet_count = np.count_nonzero(np.asarray(output_q) >= float(params.get('river_active_q_m3_s', .001)), axis=0)
    seeds = (channel_area >= np.asarray(threshold).ravel()) & (channel_q >= float(params.get('river_min_mean_q_m3_s', 2.)))
    seeds &= ~salt.ravel() & (channel_q > 0)
    # Display persistence is evaluated on land after full water accounting.
    # Lowland suppression cannot delete local rainfall or stop inherited trunks.
    seeds &= wet_count.ravel() >= int(params.get('river_seasonal_months', 2))*output
    flowing_spills = anchors[wet.ravel()[anchors] & (channel_receiver[anchors] >= 0)]
    seeds[flowing_spills] |= channel_q[flowing_spills] > 0.
    active = _close(seeds, channel_receiver, channel_order[::-1]) & ~salt.ravel() & (channel_q > 0)
    owner, _ = _first_object(active.astype(np.uint8), channel_receiver, channel_order[::-1])
    channel_nodes = np.flatnonzero(active & (channel_receiver >= 0))
    channel_head = np.where(wet, surface, bed).ravel()
    channel_rise = channel_head[channel_receiver[channel_nodes]] - channel_head[channel_nodes]
    uphill = channel_rise > WET_TOL
    hydro = dict(hyd, bed=bed.copy(), filled=np.where(wet, surface, bed), receiver=receiver, order=order,
        area_m2=channel_area, lake_id=labels, channel_receiver=channel_receiver,
        channel_order=channel_order, channel_area_m2=channel_area,
        candidate_lake_id=pools, candidate_water_surface_m=np.where(pools > 0, filled, np.nan))
    water_arrays = dict(discharge_m3_s=mean_q, monthly_discharge_m3_s=np.asarray(output_q),
        monthly_runoff_m3=np.asarray(output_runoff), monthly_precipitation_mm=np.tile(fields['monthly_precipitation_mm'], (output, 1, 1)),
        monthly_temperature_c=np.tile(fields['monthly_temperature_c'], (output, 1, 1)),
        monthly_evaporation_mm=np.tile(fields['monthly_evaporation_mm'], (output, 1, 1)),
        lake_storage_m3=np.where(wet, np.nan_to_num(surface-bed)*area, 0.),
        channel_discharge_m3_s=channel_q.reshape(shape), channel_mask=active.reshape(shape),
        channel_receiver=channel_receiver.reshape(shape).astype(np.int32),
        first_receiving_channel_node_id=owner.reshape(shape), wet_month_count=wet_count.astype(np.uint8))
    if retain_monthly_channels:
        water_arrays['last_year_channel_receiver'] = np.asarray(monthly_channels)
    if retain_spill_accounting:
        water_arrays.update({key: np.asarray(values) for key, values in accounting.items()})
        water_arrays['accounting_receiver'] = arrays['accounting_receiver']
    metadata = dict(algorithm=RUNOFF_LAKES_ALGORITHM, forcing=source, forcing_identity=source['identity'],
        spinup_years=spinup, output_years=output, month_seconds=np.tile(seconds, output).tolist(),
        water_ledger=ledgers, spinup_ledger=warmup_ledger, soil_ledger=soil_ledgers,
        pool_ids=arrays['lake_pool_ids'].tolist(), pool_storage_m3=stock.tolist(),
        lake_anchor_cell_id=anchors.tolist(),
        discharge='time-weighted dry-bed and exterior spill flow; internal saddle transfers tracked separately',
        channel_discharge='last output month; stored-water surplus starts at the outer lake outlet',
        channel_policy='TG runoff._close/_first_object; terrain thresholds seed channels only, all land runoff remains routed',
        channel_policies=['true-bed runoff within pools; connected subpools fill, spill or merge at real saddles',
            'outer spills follow the original flood route; mapped channel heads must be non-increasing'],
        lake_policy=result['metadata'], saddle_transfers=result['metadata']['transfers'],
        monthly_saddle_transfers=saddle_transfer_months, calibrated=False, equilibrium_claim=False,
        limitations=['finite priority-flood graph with explicit external exports',
            'capacity-limited monthly spill; no rating curve, groundwater, wave travel or hydraulic calibration',
            'lake evaporation uses month-start wet area; submerged soil/snow stocks remain frozen',
            'mapped dry and spill edges cannot climb the displayed end-month head'])
    if cell_area_m2 is not None:
        from terrain_pipeline.common_infra import array_sha256
        metadata['cell_area_sha256'] = array_sha256(flat_area.reshape(shape))
        if 'monthly_runoff_m3' not in fields:
            water_arrays['snow_swe_mm'] = snow
    metadata['identity'] = identity(water_arrays, metadata)
    stats = dict(policy=RUNOFF_LAKES_POLICY, accepted_lakes=int(np.unique(labels[labels > 0]).size),
        candidate_lakes=int(np.unique(pools[pools > 0]).size), changed_cells=0, max_cut_m=0., cut_volume_m3=0.,
        active_receiver_edges=int(channel_nodes.size), residual_uphill_edges=int(uphill.sum()),
        max_residual_rise_m=float(channel_rise[uphill].max(initial=0.)),
        lake_policy='actual TG monthly water stock; no geometric supply assumption',
        scope='finite graph and explicit monthly forcing; no new terrain excavation')
    return hydro, active, stats, dict(arrays=water_arrays, metadata=metadata)


def zoned_threshold(elevation, spacing, lo, hi, split=0.015, smooth=3):
    gz, gx = np.gradient(np.asarray(elevation, np.float64), float(spacing))
    sm = ndimage.uniform_filter(np.hypot(gx, gz), smooth)
    return np.where(sm >= split, lo, hi)


def active_rivers(receiver, order, area, ocean, threshold):
    rec = np.asarray(receiver, np.int64).ravel(); oc = np.asarray(ocean, bool).ravel()
    active = ((np.asarray(area).ravel() >= np.asarray(threshold).ravel()) & ~oc)
    act = active.tolist(); r = rec.tolist(); o = oc.tolist()
    for cur in np.asarray(order)[::-1].tolist():
        if act[cur]:
            nxt = r[cur]
            if nxt >= 0 and not o[nxt]:
                act[nxt] = True
    return np.asarray(act, bool)


def _stable_id(i, first, spacing, nx):
    x = first[0] + (int(i) % nx) * spacing; z = first[1] + (int(i) // nx) * spacing
    return 'r-' + hashlib.sha256(f'{x:.3f},{z:.3f}'.encode()).hexdigest()[:20]


def trace_lines(receiver, area, active, shape, first, spacing, *, discharge=None):
    rec = np.asarray(receiver, np.int64).ravel(); area = np.asarray(area).ravel(); nx = shape[1]
    sel = rec[active]; sel = sel[sel >= 0]
    indeg = np.bincount(sel, minlength=rec.size)
    is_start = active & (indeg != 1)
    r = rec.tolist(); act = active.tolist(); ind = indeg.tolist(); st = is_start.tolist()
    lines = []
    for s in np.flatnonzero(is_start & (rec >= 0)).tolist():
        path = [s]; cur = s
        while True:
            nxt = r[cur]
            if nxt < 0:
                break
            path.append(nxt); cur = nxt
            if not act[cur] or ind[cur] != 1:
                break
        end = path[-1]
        down = _stable_id(end, first, spacing, nx) if (st[end] and r[end] >= 0) else None
        lines.append(dict(id=_stable_id(s, first, spacing, nx), downstream_id=down, nodes=path,
                          head_area_km2=float(area[s] / 1e6), outlet_area_km2=float(area[end] / 1e6)))
    upstream = {line['id']: [] for line in lines}
    for line in lines:
        if line['downstream_id'] in upstream:
            upstream[line['downstream_id']].append(line['id'])
    for line in lines:
        line['upstream_ids'] = sorted(upstream[line['id']])
    return sorted(lines, key=lambda line: line['id'])


def _crossing_nodes(x, z, ea, eb, bucket):
    xl = x.tolist(); zl = z.tolist(); a_l = ea.tolist(); b_l = eb.tolist()
    buckets = {}; bad = set()
    for e in range(len(a_l)):
        a, b = a_l[e], b_l[e]
        ax, az, bx, bz = xl[a], zl[a], xl[b], zl[b]
        x0, x1 = int(min(ax, bx) // bucket), int(max(ax, bx) // bucket)
        z0, z1 = int(min(az, bz) // bucket), int(max(az, bz) // bucket)
        near = set()
        for ix in range(x0, x1 + 1):
            for iz in range(z0, z1 + 1):
                near.update(buckets.get((ix, iz), ()))
        for o in near:
            c, d = a_l[o], b_l[o]
            if c == a or c == b or d == a or d == b:
                continue
            cx, cz, dx, dz = xl[c], zl[c], xl[d], zl[d]
            o1 = (bx - ax) * (cz - az) - (bz - az) * (cx - ax)
            o2 = (bx - ax) * (dz - az) - (bz - az) * (dx - ax)
            o3 = (dx - cx) * (az - cz) - (dz - cz) * (ax - cx)
            o4 = (dx - cx) * (bz - cz) - (dz - cz) * (bx - cx)
            if o1 * o2 < 0 and o3 * o4 < 0:
                bad.update((a, b, c, d))
        for ix in range(x0, x1 + 1):
            for iz in range(z0, z1 + 1):
                buckets.setdefault((ix, iz), []).append(e)
    return bad


def smooth_centerline(px, pz, receiver, active, spacing, strength=SMOOTH_STRENGTH, passes=SMOOTH_PASSES, period_x_m=None):
    """Move only degree-2 channel nodes toward the donor/receiver midpoint; topology unchanged, crossings reverted.

    With ``period_x_m`` neighbour offsets are folded into one period, and seam-crossing channel edges are left
    out of the crossing test (their raw x span is the whole map)."""
    max_offset_m = SMOOTH_MAX_OFFSET_FRAC * float(spacing)
    px = np.asarray(px, np.float64); pz = np.asarray(pz, np.float64)
    x = px.copy(); z = pz.copy(); n = x.size
    rec = np.asarray(receiver, np.int64).ravel(); act = np.flatnonzero(active)
    ok = rec[act] >= 0
    ea, eb = act[ok], rec[act[ok]]
    indeg = np.bincount(eb, minlength=n)
    donor = np.full(n, -1, np.int64); donor[eb] = ea
    mv = np.flatnonzero(active & (indeg == 1) & (rec >= 0))
    if mv.size == 0 or strength <= 0 or passes <= 0:
        return x, z, 0
    d, r = donor[mv], rec[mv]
    fold = (lambda v: v - period_x_m * np.rint(v / period_x_m)) if period_x_m else (lambda v: v)
    if period_x_m:
        keep = np.abs(px[ea] - px[eb]) <= period_x_m / 2
        ea, eb = ea[keep], eb[keep]
    for _ in range(passes):
        if period_x_m:
            nxx = x[mv] + strength * 0.5 * (fold(x[d] - x[mv]) + fold(x[r] - x[mv]))
        else:
            nxx = x[mv] + strength * (0.5 * (x[d] + x[r]) - x[mv])
        nzz = z[mv] + strength * (0.5 * (z[d] + z[r]) - z[mv])
        ox, oz = nxx - px[mv], nzz - pz[mv]
        scale = np.minimum(1.0, max_offset_m / np.maximum(np.hypot(ox, oz), 1e-9))
        x[mv] = px[mv] + ox * scale; z[mv] = pz[mv] + oz * scale
    reverted = 0
    for _ in range(8):
        bad = _crossing_nodes(x, z, ea, eb, 2.0 * spacing)
        if not bad:
            break
        idx = np.fromiter(bad, np.int64)
        x[idx] = px[idx]; z[idx] = pz[idx]; reverted += idx.size
    else:
        x[:] = px; z[:] = pz
    return x, z, reverted


def unwrap_river_points(rivers, period_x_m):
    """Make each river polyline continuous across the east-west seam of a wrapped world: every vertex is
    moved by whole periods to lie within half a period of the previous one. Lines that cross the seam then
    extend past the map edge; renderers draw them again one period over. Topology is unchanged."""
    half = period_x_m / 2
    for river in rivers:
        for key in ('points_xz_m', 'coordinates_xz_m'):
            pts = river.get(key)
            if not pts:
                continue
            prev = pts[0][0]
            for pt in pts[1:]:
                pt[0] -= period_x_m * round((pt[0] - prev) / period_x_m) if abs(pt[0] - prev) > half else 0.0
                prev = pt[0]
    return rivers


def standard_lines(lines, px, pz, shape, ocean, wet, *, discharge=None):
    """Raw (receiver-trace) lines and rivers-v1 lines with node positions as coordinates."""
    nz, nx = shape
    ocean = np.asarray(ocean, bool).ravel(); wet = np.asarray(wet, bool).ravel()
    raw = []; result = []
    for line in lines:
        coords = [[float(px[i]), float(pz[i])] for i in line['nodes']]
        raw.append(dict(id=line['id'], downstream_id=line['downstream_id'], coordinates_xz_m=coords,
                        head_area_km2=line['head_area_km2'], outlet_area_km2=line['outlet_area_km2'],
                        upstream_ids=line['upstream_ids']))
        e = line['nodes'][-1]; iz, ix = divmod(int(e), nx)
        outlet = 'ocean' if ocean[e] else 'edge' if ix in (0, nx - 1) or iz in (0, nz - 1) else 'lake' if wet[e] else 'closed'
        result.append(dict(id=line['id'], points_xz_m=coords, downstream_id=line['downstream_id'],
                           upstream_ids=line['upstream_ids'], drainage_area_m2=line['outlet_area_km2'] * 1e6,
                           head_drainage_area_m2=line['head_area_km2'] * 1e6, outlet=outlet))
        if discharge is not None:
            q = np.asarray(discharge).ravel()[line['nodes']]
            result[-1].update(head_discharge_m3_s=float(q[0]), discharge_m3_s=float(q[-1]),
                              point_discharge_m3_s=q.tolist(), discharge_scenario='last output month')
    by_id = {v['id']: v for v in result}
    for item in result:
        cur = item; seen = set()
        while cur['downstream_id'] is not None:
            if cur['id'] in seen:
                raise ValueError('cyclic river')
            seen.add(cur['id']); cur = by_id[cur['downstream_id']]
        item['outlet'] = cur['outlet']
    return raw, result


def through_lake_lines(lines, lake_id, first, spacing):
    """Each maximal run of >=2 consecutive points in a kept lake becomes one chord (display/topology connection)."""
    nz, nx = lake_id.shape
    out = []; n_through = 0; n_whole = 0; pts_before = 0; pts_after = 0
    for line in lines:
        c = np.asarray(line['points_xz_m'], np.float64)
        ix = np.clip(np.rint((c[:, 0] - first[0]) / spacing).astype(int), 0, nx - 1)
        iz = np.clip(np.rint((c[:, 1] - first[1]) / spacing).astype(int), 0, nz - 1)
        wet = lake_id[iz, ix] > 0
        item = dict(line); pts_before += len(c)
        if not wet.any():
            item.update(through_lake=False, lake_spans=[])
            out.append(item); pts_after += len(c)
            continue
        keep = np.ones(len(c), bool); runs = []; i = 0; n = len(c)
        while i < n:
            if wet[i]:
                j = i
                while j + 1 < n and wet[j + 1]:
                    j += 1
                if j > i:
                    runs.append((i, j)); keep[i + 1:j] = False
                i = j + 1
            else:
                i += 1
        new_pts = c[keep]; new_index = np.cumsum(keep) - 1
        item['points_xz_m'] = [[float(x), float(z)] for x, z in new_pts]
        item['through_lake'] = bool(runs)
        item['lake_spans'] = [[int(new_index[a]), int(new_index[b])] for a, b in runs]
        item['wholly_in_lake'] = bool(wet.all())
        item['lake_ids'] = sorted({int(v) for v in lake_id[iz, ix][wet]})
        n_through += bool(runs); n_whole += bool(wet.all()); pts_after += len(new_pts)
        out.append(item)
    return out, dict(lines=len(lines), through_lake_lines=n_through, wholly_in_lake_lines=n_whole,
                     points_before=pts_before, points_after=pts_after)


def _dry_runs(dry):
    m = np.concatenate([[0], np.asarray(dry, np.int8), [0]])
    d = np.diff(m)
    return list(zip(np.flatnonzero(d == 1).tolist(), np.flatnonzero(d == -1).tolist()))


def _mid_x(a, b, period_x_m):
    """x of the midpoint of two nodes; on a wrapped world the shorter way round the seam."""
    if not period_x_m:
        return float(0.5 * (a + b))
    d = b - a
    return float(a + 0.5 * (d - period_x_m * round(d / period_x_m)))


def cut_lines_at_lakes(lines, px, pz, area, shape, ocean, lake_flat, *, discharge=None, period_x_m=None,
                       shore_cell_ids=False, open_rim=True, hydraulic_head_m=None):
    """rivers-v1 lines cut at the lake shore (v4): every maximal run of non-lake nodes of a receiver-trace line becomes one
    piece; a piece next to a lake ends (or starts) at the midpoint between its last dry node and the first lake node, so no
    river is drawn over a lake surface and no through-lake chord exists. Pieces flowing into a lake carry to_lake (lake index),
    pieces leaving one carry from_lake. The first piece keeps the line id when the line starts dry, other pieces get
    '<id>~<k>'; downstream ids that no longer exist become None, upstream ids are rebuilt. Returns (rivers, lake_links)."""
    nz, nx = shape
    oc = np.asarray(ocean, bool).ravel(); lk = np.asarray(lake_flat).ravel(); area = np.asarray(area).ravel()
    heads = None if hydraulic_head_m is None else np.asarray(hydraulic_head_m).ravel()
    out = []
    for line in lines:
        nodes = list(line['nodes'])
        wet = lk[nodes] > 0
        n = len(nodes)
        for k, (a, b) in enumerate(_dry_runs(~wet)):
            seg = nodes[a:b]
            coords = [[float(px[i]), float(pz[i])] for i in seg]
            from_lake = to_lake = None
            if a > 0:
                j, i = nodes[a - 1], nodes[a]
                coords.insert(0, [_mid_x(px[i], px[j], period_x_m), float(0.5 * (pz[i] + pz[j]))]); from_lake = int(lk[j])
            if b < n:
                i, j = nodes[b - 1], nodes[b]
                coords.append([_mid_x(px[i], px[j], period_x_m), float(0.5 * (pz[i] + pz[j]))]); to_lake = int(lk[j])
            if len(coords) < 2:
                continue
            e = seg[-1]; iz, ix = divmod(int(e), nx)
            if to_lake is not None:
                outlet = 'lake'
            else:
                rim = iz in (0, nz-1) or (not period_x_m and ix in (0, nx-1))
                outlet = 'ocean' if oc[e] else 'edge' if open_rim and rim else 'closed'
            out.append(dict(id=line['id'] if (k == 0 and a == 0) else '%s~%d' % (line['id'], k), points_xz_m=coords,
                            downstream_id=line['downstream_id'] if b == n else None, upstream_ids=[],
                            drainage_area_m2=float(area[seg[-1]]), head_drainage_area_m2=float(area[seg[0]]), outlet=outlet,
                            from_lake=from_lake, to_lake=to_lake, through_lake=False, lake_spans=[]))
            if shore_cell_ids:
                if from_lake is not None:
                    out[-1]['from_lake_cell_id'] = int(nodes[a - 1])
                if to_lake is not None:
                    out[-1]['to_lake_cell_id'] = int(nodes[b])
            if discharge is not None:
                q = np.asarray(discharge).ravel()[seg].tolist()
                if from_lake is not None:
                    q.insert(0, q[0])
                if to_lake is not None:
                    q.append(q[-1])
                out[-1].update(head_discharge_m3_s=float(q[0]), discharge_m3_s=float(q[-1]),
                    point_discharge_m3_s=q, discharge_scenario='last output month')
            if heads is not None:
                stage = heads[seg].tolist()
                if a > 0:
                    stage.insert(0, float((heads[nodes[a-1]] + heads[seg[0]]) / 2.))
                if b < n:
                    stage.append(float((heads[seg[-1]] + heads[nodes[b]]) / 2.))
                out[-1]['stage_m'] = stage
    by_id = {v['id']: v for v in out}
    for v in out:
        if v['downstream_id'] is not None and v['downstream_id'] not in by_id:
            v['downstream_id'] = None
    for v in out:
        if v['downstream_id'] is not None:
            by_id[v['downstream_id']]['upstream_ids'].append(v['id'])
    for v in out:
        v['upstream_ids'].sort()
    terminal_kind = {}
    for v in out:                                   # final outlet of every chain
        node, seen = v['id'], set()
        while node is not None and node not in terminal_kind:
            if node in seen:
                raise ValueError('cyclic river')
            seen.add(node)
            end = by_id[node]
            node = end['downstream_id']
        kind = end['outlet'] if node is None else terminal_kind[node]
        terminal_kind.update(dict.fromkeys(seen, kind))
        v['outlet'] = terminal_kind[v['id']]
    links = {int(i): dict(inflow=[], outflow=[]) for i in np.unique(lk[lk > 0]).tolist()}
    for v in out:
        if v['to_lake'] is not None:
            links.setdefault(v['to_lake'], dict(inflow=[], outflow=[]))['inflow'].append(v['id'])
        if v['from_lake'] is not None:
            links.setdefault(v['from_lake'], dict(inflow=[], outflow=[]))['outflow'].append(v['id'])
    return sorted(out, key=lambda v: v['id']), links


def river_lake_overlap(rivers, lake_id, first, spacing, samples=8, skip_chords=False):
    """Length (m) of drawn river line lying over kept lake cells: every segment is sampled at `samples` interior points
    (nearest cell). skip_chords=True leaves out through-lake chord edges (lake_spans), i.e. what the atlas draws."""
    nz, nx = lake_id.shape
    total = 0.0; over = 0.0; lines_over = 0
    t = (np.arange(samples) + 0.5) / samples
    for line in rivers:
        c = np.asarray(line['points_xz_m'], np.float64)
        if len(c) < 2:
            continue
        a, b = c[:-1], c[1:]
        seglen = np.hypot(*(b - a).T)
        use = np.ones(len(seglen), bool)
        if skip_chords and line.get('through_lake'):
            for s0, s1 in line.get('lake_spans') or ():
                lo, hi = sorted((int(s0), int(s1)))
                use[lo:hi] = False
        q = a[:, None, :] + (b - a)[:, None, :] * t[None, :, None]
        ix = np.clip(np.rint((q[..., 0] - first[0]) / spacing).astype(int), 0, nx - 1)
        iz = np.clip(np.rint((q[..., 1] - first[1]) / spacing).astype(int), 0, nz - 1)
        frac = (lake_id[iz, ix] > 0).mean(axis=1)
        o = float((frac * seglen)[use].sum())
        total += float(seglen[use].sum()); over += o; lines_over += o > 0
    return dict(river_length_km=total / 1e3, over_lake_km=over / 1e3, lines_over_lake=int(lines_over), samples_per_segment=samples)


# ------------------------------------------------------------------ lake polygons
def _rings(mask):
    """Trace directed exposed pixel edges; four-neighbour components keep diagonal lakes apart."""
    nz, nx = mask.shape; edges = {}

    def edge(a, b):
        edges.setdefault(a, []).append(b)
    for z, x in np.argwhere(mask):
        z = int(z); x = int(x)
        if z == 0 or not mask[z - 1, x]: edge((x, z), (x + 1, z))
        if x == nx - 1 or not mask[z, x + 1]: edge((x + 1, z), (x + 1, z + 1))
        if z == nz - 1 or not mask[z + 1, x]: edge((x + 1, z + 1), (x, z + 1))
        if x == 0 or not mask[z, x - 1]: edge((x, z + 1), (x, z))
    rings = []
    while edges:
        start = min(edges); current = start; previous = (start[0] - 1, start[1]); ring = [start]
        while True:
            candidates = edges[current]
            incoming = (current[0] - previous[0], current[1] - previous[1])

            def priority(p):
                v = (p[0] - current[0], p[1] - current[1])
                cross = incoming[0] * v[1] - incoming[1] * v[0]
                dot = incoming[0] * v[0] + incoming[1] * v[1]
                return (2 if cross > 0 else 1 if dot > 0 else 0 if cross < 0 else -1, p)
            nxt = max(candidates, key=priority)
            candidates.remove(nxt)
            if not candidates:
                del edges[current]
            previous, current = current, nxt; ring.append(current)
            if current == start:
                break
            if len(ring) > 4 * mask.size + 1:
                raise ValueError('lake outline did not close')
        rings.append(ring)
    return rings


def lake_vectors_labeled(lake_id, filled, first, spacing, *, cell_area_m2=None):
    """Pixel-edge lake polygons, one per kept lake id (potential priority-flood level)."""
    lakes = []
    cell_area = None if cell_area_m2 is None else np.broadcast_to(cell_area_m2, lake_id.shape)

    def signed_area(r):
        return sum(a[0] * b[1] - b[0] * a[1] for a, b in zip(r, r[1:])) / 2
    for label, bounds in enumerate(ndimage.find_objects(lake_id), 1):
        if bounds is None:
            continue
        lake_mask = lake_id[bounds] == label
        parts, nparts = ndimage.label(lake_mask)
        for part in range(1, nparts + 1):
            mask = parts == part
            rings = _rings(mask)
            outer = [r for r in rings if signed_area(r) > 0]
            holes = [r for r in rings if signed_area(r) < 0]
            start = int(np.flatnonzero(mask)[0]); row, col = divmod(start, mask.shape[1])

            def coords(r):
                return [[float(first[0] + (x + bounds[1].start - .5) * spacing),
                         float(first[1] + (z + bounds[0].start - .5) * spacing)] for x, z in r]
            surfaces = filled[bounds][mask]
            for k, r in enumerate(outer):
                stable = hashlib.sha256(f'{first}:{spacing}:{bounds[0].start + row}:{bounds[1].start + col}:{k}'.encode()).hexdigest()[:20]
                lakes.append(dict(id='lake-' + stable, lake_index=int(label), ring_xz_m=coords(r), holes_xz_m=[coords(h) for h in holes],
                                  surface_m=float(surfaces.max()), surface_range_m=[float(surfaces.min()), float(surfaces.max())],
                                  area_m2=int(mask.sum()) * spacing ** 2 if cell_area is None else
                                      float(cell_area[bounds][mask].sum()),
                                  meaning='potential priority-flood lake kept after breaching (deep and wide), not permanent water or balanced lake'))
    return sorted(lakes, key=lambda v: v['id'])
