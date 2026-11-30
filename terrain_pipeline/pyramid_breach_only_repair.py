"""Candidate repair keeping every unbreached depression out of physical fill.

R1 supplies basin labelling, bounded excavation and GM routing unchanged.
Only explicit callers use this candidate; the historical R1 entry is untouched.
"""
import numpy as np

from .drainage import accumulate_flow, flood_route_arrays
from .pyramid_depression_repair import (
    DepressionRepairParameters, DepressionRepairResult, _breach,
    _components, _coordinate_keys, _gm_route,
)

VERSION = 'breach-only-separate-physical-hydraulic-1'


def _basin_cells(labels, count):
    ids = np.flatnonzero(labels)
    ids = ids[np.argsort(labels[ids], kind='stable')]
    bounds = np.searchsorted(labels[ids], np.arange(1, count + 2))
    return ids, bounds


def repair_by_breaching(bed_m, mesh, outlet_mask, land_mask=None, *,
                        parameters=None, world_seed=20260903, immutable_mask=None,
                        sea_baselevel_floor_m=None):
    """Excavate R1 shallow basins; retain all residual basins as graph nodes.

    ``lake_id`` denotes geometric residual basins, including small depressions;
    it is not a wet-lake mask. ``basins[*].small_depression`` distinguishes them.
    The hydraulic surface never replaces the physical bed.
    An explicit ``sea_baselevel_floor_m`` floors nonland cells for routing and
    excavation only. Their original bathymetry is returned in the physical bed.
    """
    p = parameters or DepressionRepairParameters()
    source = np.asarray(bed_m, dtype=float)
    if source.ndim != 2 or not np.isfinite(source).all():
        raise ValueError('Finite 2D physical bed required')
    limits = [p.lake_depth_m, p.lake_area_m2, p.breach_max_cut_m]
    if (not np.isfinite(limits).all() or min(limits) < 0
            or p.breach_max_edges < 1 or int(p.breach_max_edges) != p.breach_max_edges):
        raise ValueError('Invalid finite basin or excavation limits')
    shape, n = source.shape, source.size
    land = np.ones(shape, bool) if land_mask is None else np.asarray(land_mask, bool)
    outlets = np.asarray(outlet_mask, bool)
    if land.shape != shape or outlets.shape != shape or not outlets.any():
        raise ValueError('Matching masks and explicit outlets required')
    original_source = source
    if sea_baselevel_floor_m is not None:
        if not np.isfinite(sea_baselevel_floor_m):
            raise ValueError('Finite sea base level required')
        source = source.copy()
        source[~land] = np.maximum(source[~land], sea_baselevel_floor_m)
    immutable = None if immutable_mask is None else np.asarray(immutable_mask, bool).ravel()
    if immutable is not None and immutable.size != n:
        raise ValueError('Matching immutable mask required')
    if sea_baselevel_floor_m is not None:
        # A breach must not lower the effective sea outlet below its base level.
        immutable = ~land.ravel() if immutable is None else immutable | ~land.ravel()
    if (len(mesh.node_x_m) != n or len(mesh.node_z_m) != n
            or len(mesh.indptr) != n + 1 or not np.isfinite(mesh.spacing_m)
            or mesh.spacing_m <= 0):
        raise ValueError('Matching metric mesh required')
    keys = _coordinate_keys(mesh, world_seed)
    filled, _, _, flood_rec = flood_route_arrays(
        source, outlets, mesh.node_x_m, mesh.node_z_m, mesh.indptr, mesh.indices)
    wet = (filled > source.ravel()) & land.ravel() & ~outlets.ravel()
    labels, count = _components(wet, filled, mesh.indptr, mesh.indices)
    ids, bounds = _basin_cells(labels, count)
    physical = source.ravel().copy()
    protected = np.zeros(n, bool)
    initial_records = []
    for ident in range(1, count + 1):
        cells = ids[bounds[ident-1]:bounds[ident]]
        depth = filled[cells] - physical[cells]
        area = cells.size * mesh.spacing_m**2
        pit = int(cells[np.lexsort((keys[cells], physical[cells]))[0]])
        keep = float(depth.max()) >= p.lake_depth_m and area >= p.lake_area_m2
        if keep:
            protected[cells] = True
        initial_records.append(dict(depression_id=ident, pit_node=pit,
            member_count=int(cells.size), area_m2=float(area),
            maximum_depth_m=float(depth.max()), preserved_lake=bool(keep)))
    for record in initial_records:
        if record['preserved_lake']:
            record['action'] = 'preserve_physical_lake_floor'
            continue
        barriers = protected
        if immutable is not None:
            # Locked outlets can be reached without excavation, but never lowered.
            barriers = protected | (immutable & (physical > physical[record['pit_node']]))
        path = _breach(physical, record['pit_node'], mesh, outlets.ravel(),
                       barriers, keys, p, source.ravel())
        if path is None:
            record['action'] = 'retain_unbreached_small_depression'
        else:
            level = physical[record['pit_node']]
            physical[path] = np.minimum(physical[path], level)
            record['action'] = 'breach'
            record['breach_path'] = path
    # Reclassify residual wet components after the cuts; no physical fill here.
    route, _, _, _ = flood_route_arrays(physical.reshape(shape), outlets,
        mesh.node_x_m, mesh.node_z_m, mesh.indptr, mesh.indices)
    wet = (route > physical) & land.ravel() & ~outlets.ravel()
    labels, count = _components(wet, route, mesh.indptr, mesh.indices)
    ids, bounds = _basin_cells(labels, count)
    receiver, toward, _ = _gm_route(route, outlets.ravel(), mesh.indptr,
        mesh.indices, mesh.node_x_m, mesh.node_z_m, keys)
    order = np.lexsort((toward, route)).astype('i4')
    area = accumulate_flow(receiver, order, land.ravel().astype(float)*mesh.spacing_m**2)
    records = []
    collapsed_node = np.arange(n, dtype=np.int32)
    lake_surface = np.full(n, np.nan)
    for ident in range(1, count + 1):
        cells = ids[bounds[ident-1]:bounds[ident]]
        depth = route[cells] - physical[cells]
        basin_area = cells.size * mesh.spacing_m**2
        large = float(depth.max()) >= p.lake_depth_m and basin_area >= p.lake_area_m2
        pit = int(cells[np.lexsort((keys[cells], physical[cells]))[0]])
        crossing = cells[(receiver[cells] >= 0)
                         & (labels[np.maximum(receiver[cells], 0)] != ident)]
        if not crossing.size:
            raise ValueError('Residual depression has no hydraulic spill')
        spill = int(crossing[np.lexsort((keys[crossing], toward[crossing], route[crossing]))[0]])
        collapsed_node[cells] = spill
        lake_surface[cells] = route[cells]
        records.append(dict(depression_id=ident, member_count=int(cells.size),
            area_m2=float(basin_area), maximum_depth_m=float(depth.max()),
            mean_depth_m=float(depth.mean()), pit_node=pit, spill_node=spill,
            spill_receiver=int(receiver[spill]), spill_level_m=float(route[spill]),
            collapsed_node=spill, preserved_lake=True, small_depression=not large,
            action='retain_small_depression' if not large else 'preserve_physical_lake_floor'))
    active = collapsed_node == np.arange(n)
    collapsed_receiver = np.full(n, -2, np.int32)
    for cell in np.flatnonzero(active):
        target = receiver[cell]
        collapsed_receiver[cell] = int(collapsed_node[target]) if target >= 0 else -1
    collapsed_order = order[active[order]]
    local = np.bincount(collapsed_node,
        weights=land.ravel().astype(float)*mesh.spacing_m**2, minlength=n)
    collapsed_area = accumulate_flow(collapsed_receiver, collapsed_order, local)
    if sea_baselevel_floor_m is not None:
        physical[~land.ravel()] = original_source.ravel()[~land.ravel()]
    cut = np.maximum(original_source.ravel() - physical, 0)
    fill = np.maximum(physical - original_source.ravel(), 0)
    report = dict(version=VERSION, original_depressions=len(initial_records),
        depressions=count, lakes=sum(not r['small_depression'] for r in records),
        small_depressions=sum(r['small_depression'] for r in records),
        lake_area_m2=float(sum(r['area_m2'] for r in records if not r['small_depression'])),
        small_depression_area_m2=float(sum(r['area_m2'] for r in records if r['small_depression'])),
        filled_cells=int((fill > 0).sum()), maximum_fill_m=float(fill.max(initial=0)),
        cut_cells=int((cut > 0).sum()), maximum_cut_m=float(cut.max(initial=0)),
        initial_depressions=initial_records, source_talus_repeated=False,
        basin_id_semantics='all residual geometric basins; not actual wet lakes',
        flat_method='unchanged R1 GM metric double distance and global coordinate hash',
        physical_policy='only bounded excavation; hydraulic fill never copied to physical bed')
    if sea_baselevel_floor_m is not None:
        report.update(sea_baselevel_floor_m=float(sea_baselevel_floor_m),
            sea_baselevel_adjusted_cells=int((source[~land] != original_source[~land]).sum()),
            physical_seabed_changed_cells=int((physical[~land.ravel()] != original_source[~land]).sum()),
            sea_policy='effective sea base level only; original physical bathymetry retained')
    return DepressionRepairResult(physical.reshape(shape), route.reshape(shape),
        labels.reshape(shape), lake_surface.reshape(shape), receiver, order,
        area.reshape(shape), fill.reshape(shape), cut.reshape(shape), tuple(records),
        report, collapsed_node, collapsed_receiver, collapsed_order, collapsed_area)
