"""Verified TD page assembly and canonical monthly surface-water publication.

Graph-only diagnostics preserve the old v6 compute contract; production freeze
uses real-bed CSR water stocks and Q from the same core as the world terrain.
"""
from __future__ import annotations
import json
from pathlib import Path
import time
import numpy as np
from terrain_pipeline import world_graph_hydrology as gh
from terrain_pipeline.world_td_pages import file_sha, stats, write_json
from terrain_pipeline.world_relief_source import identity, subseed
from terrain_pipeline.finite_terrain_diagnostics import ocean_mask

SCHEMA = 'td-world-960m-v6'
ALGORITHM = 'terragenesis-td-page-water-2'
TOWN_RIVER_SCHEMA = 'td-town-river-view-v1'
TOWN_RIVER_MAX_NODES = 1_600_000
TOWN_RIVER_MIN_AREA_M2 = 450_000.
TOWN_RIVER_MIN_Q_M3_S = .025
TOWN_MAP_LAKE_AREA_M2 = 100_000.
ROUTING = 'irregular-delaunay (terragenesis drainage)'
MESH_PURPOSE = 'rivers/irregular-mesh'
RIVER_LO_M2 = 100e6
RIVER_HI_M2 = 300e6
SLOPE_SPLIT = .015
SLOPE_SMOOTH_CELLS = 5
SMOOTH_STRENGTH = .25
SMOOTH_MAX_OFFSET_M = 200.
SMOOTH_PASSES = 4
build_graph = gh.build_graph
load_terragenesis = gh.load_terragenesis
terragenesis_root = gh.terragenesis_root
graph_depression_labels = gh.graph_depression_labels
breach_graph = gh.breach_graph
active_rivers = gh.active_rivers
trace_lines = gh.trace_lines
through_lake_lines = gh.through_lake_lines


def hydrology(bed, ocean, mesh, outlets, depth_min_m, area_min_m2, max_passes=16, log=None):
    return gh.hydrology(bed, ocean, mesh, outlets, depth_min_m, area_min_m2, max_passes, log)


def zoned_threshold(elevation, spacing=960., lo=RIVER_LO_M2, hi=RIVER_HI_M2, split=SLOPE_SPLIT, smooth=SLOPE_SMOOTH_CELLS):
    return gh.zoned_threshold(elevation, spacing, lo, hi, split, smooth)


def smooth_centerline(px, pz, receiver, active, strength=SMOOTH_STRENGTH, max_offset_m=SMOOTH_MAX_OFFSET_M, passes=SMOOTH_PASSES):
    return gh.smooth_centerline(px, pz, receiver, active, max_offset_m/gh.SMOOTH_MAX_OFFSET_FRAC, strength, passes)


def standard_lines(lines, px, pz, shape, first, spacing, ocean, wet):
    return gh.standard_lines(lines, px, pz, shape, ocean, wet)


def assemble(directory,return_td=False, *, source=None):
    directory=Path(directory)
    plan=json.loads((directory/'world-plan.json').read_text())
    if identity({k:v for k,v in plan.items() if k!='plan_identity'})!=plan['plan_identity']:
        raise ValueError('plan identity mismatch')
    h=np.load(directory/'world-skeleton-960m.npy').copy()
    weight=np.load(directory/'world-td-weight.npy')
    if plan['algorithm']!='test-only':
        from terrain_pipeline.world_td_resident import world_plan
        source=source or plan.get('source_path')
        if source is None:
            raise ValueError('TD page assembly requires its explicit frozen plate source')
        verified,skeleton,verified_weight=world_plan(source,plan['coast_buffer_m'])
        if verified!=plan or not np.array_equal(h,skeleton) or not np.array_equal(weight,verified_weight):
            raise ValueError('plan or CPU blend inputs differ from verified frozen plate')
        del skeleton,verified_weight
    if h.shape!=tuple(plan['shape_zx']) or weight.shape!=h.shape or not np.isfinite(h).all() or not np.isfinite(weight).all():
        raise ValueError('invalid CPU blend grids')
    skeleton_field=h.copy();td_field=np.full(h.shape,np.nan,np.float32)
    covered=np.zeros(h.shape,bool);records=[];seams=[]
    page_by_grid={tuple(p['grid_zx']):p for p in plan['pages']}
    for page in plan['pages']:
        dest=directory/'world-pages'/page['id']
        receipt=json.loads((dest/'receipt.json').read_text())
        expected={key:plan[key] for key in ('algorithm','plate_identity','world_seed','plan_identity')}
        expected.update({key:page[key] for key in ('id','origin_native_xz','grid_zx','side_native')})
        if any(receipt.get(key)!=value for key,value in expected.items()):
            raise ValueError('page request/plan/source mismatch')
        path=dest/'elevation_960m.npy'
        if file_sha(path)!=receipt['files'][path.name]:
            raise ValueError('page corrupt')
        a=np.load(path,allow_pickle=False)
        if a.shape!=(32,32) or not np.isfinite(a).all():
            raise ValueError('invalid page')
        z,x=page['grid_zx'];nz=min(30,h.shape[0]-z);nx=min(30,h.shape[1]-x)
        w=weight[z:z+nz,x:x+nx]
        h[z:z+nz,x:x+nx]=(a[:nz,:nx]*w+h[z:z+nz,x:x+nx]*(1-w)).astype(np.float32)
        td_field[z:z+nz,x:x+nx]=a[:nz,:nx]
        covered[z:z+nz,x:x+nx]=True
        records.append(receipt)
        for neighbor,axis in (((z,x+30),1),((z+30,x),0)):
            if neighbor not in page_by_grid:
                continue
            other=np.load(directory/'world-pages'/page_by_grid[neighbor]['id']/'elevation_960m.npy')
            s=stats(a[:,-2:] if axis else a[-2:,:],other[:,:2] if axis else other[:2,:])
            seams.append(dict(page=page['id'],neighbor=page_by_grid[neighbor]['id'],axis=axis,**s))
    if not np.all(covered[weight>0]) or not np.isfinite(h).all():
        raise ValueError('incomplete world coverage')
    max_seam=max(s['max_abs_m'] for s in seams) if seams else 0
    if max_seam>.01:
        raise ValueError(f'world overlap mismatch {max_seam}m')
    metrics=dict(pages=len(records),overlap_pairs=len(seams),overlap_max_abs_m=max_seam,
                 overlap_mae_m=float(np.mean([s['mae_m'] for s in seams])) if seams else 0,
                 sum_inference_seconds=sum(r['inference_seconds'] for r in records),
                 peak_child_rss_mib=max(r['peak_child_rss_mib'] for r in records),
                 allocated_peak_mib=max(r['allocated_peak_mib'] for r in records),
                 reserved_peak_mib=max(r['reserved_peak_mib'] for r in records),
                 minimum_resident_available_bytes=min(r['preflight']['available_host_bytes'] for r in records))
    write_json(directory/'world-seams.json',dict(metrics=metrics,pairs=seams))
    if return_td:
        return h,plan,metrics,skeleton_field,weight,td_field
    return h,plan,metrics


def compute_v6(elevation, hydro_bed, ocean, first, spacing=960.0, world_seed=20261020, mesh_seed=None,
               depth_min_m=30.0, area_min_m2=50e6, lo_m2=RIVER_LO_M2, hi_m2=RIVER_HI_M2, smooth=True, max_passes=16,
               log=None):
    """Irregular-graph routing, area, hydrology bed, lakes and river vectors for one grid. ``elevation`` is not modified."""
    elevation = np.asarray(elevation); ocean = np.asarray(ocean, bool)
    shape = elevation.shape
    if mesh_seed is None:
        mesh_seed = subseed(world_seed, MESH_PURPOSE)
    t0 = time.perf_counter()
    mesh = build_graph(shape, first, spacing, mesh_seed)
    t_mesh = time.perf_counter() - t0
    outlets = ocean.copy()
    outlets[0] = True; outlets[-1] = True; outlets[:, 0] = True; outlets[:, -1] = True     # domain rim = explicit outlet
    t0 = time.perf_counter()
    hyd = hydrology(hydro_bed, ocean, mesh, outlets, depth_min_m, area_min_m2, max_passes, log)
    t_hyd = time.perf_counter() - t0
    t0 = time.perf_counter()
    wet = (hyd['lake_id'] > 0) & ~ocean
    lake_id = np.where(wet, hyd['lake_id'], 0).astype(np.int32)
    thr = zoned_threshold(elevation, spacing, lo_m2, hi_m2)
    active = active_rivers(hyd['receiver'], hyd['order'], hyd['area_m2'], ocean, thr)
    lines = trace_lines(hyd['receiver'], hyd['area_m2'], active, shape, first, spacing)
    px = np.asarray(mesh.node_x_m, np.float64); pz = np.asarray(mesh.node_z_m, np.float64)
    if smooth:
        sx, sz, reverted = smooth_centerline(px, pz, hyd['receiver'], active)
    else:
        sx, sz, reverted = px, pz, 0
    raw, rivers0 = standard_lines(lines, sx, sz, shape, first, spacing, ocean, wet)
    rivers, tl_stats = through_lake_lines(rivers0, lake_id, first, spacing)
    t_riv = time.perf_counter() - t0
    return dict(mesh=mesh, mesh_seed=int(mesh_seed), outlets=outlets, hyd=hyd, wet=wet, lake_id=lake_id, active=active,
                raw_lines=raw, rivers=rivers, through_lake=tl_stats, smooth_reverted_nodes=int(reverted),
                timing=dict(mesh_s=t_mesh, hydrology_s=t_hyd, rivers_s=t_riv))


def edge_table(lines, lake_id=None, first=None, spacing=None):
    """(angle_deg in [0,180), length_m, line_index) of every polyline edge that is not a lake chord / not inside a lake."""
    ang = []; ln = []; li = []
    for k, line in enumerate(lines):
        c = np.asarray(line['points_xz_m'], np.float64)
        if len(c) < 2:
            continue
        skip = np.zeros(len(c) - 1, bool)
        for a, b in (line.get('lake_spans') or ()) if line.get('through_lake') else ():
            lo, hi = sorted((int(a), int(b))); skip[lo:max(hi, lo + 1)] = True
        if lake_id is not None:
            nz, nx = lake_id.shape
            ix = np.clip(np.rint((c[:, 0] - first[0]) / spacing).astype(int), 0, nx - 1)
            iz = np.clip(np.rint((c[:, 1] - first[1]) / spacing).astype(int), 0, nz - 1)
            w = lake_id[iz, ix] > 0
            skip |= w[:-1] | w[1:]
        d = np.diff(c, axis=0)
        keep = ~skip
        ang.append(np.degrees(np.arctan2(d[keep, 1], d[keep, 0])) % 180.0)
        ln.append(np.hypot(d[keep, 0], d[keep, 1])); li.append(np.full(int(keep.sum()), k))
    if not ang:
        return np.zeros(0), np.zeros(0), np.zeros(0, int)
    return np.concatenate(ang), np.concatenate(ln), np.concatenate(li)


def octant_fraction(angles, lengths, tol_deg=5.0):
    """Length-weighted and count fractions of edges within ``tol_deg`` of 0/45/90/135 degrees."""
    if angles.size == 0:
        return dict(length=0.0, count=0.0)
    off = np.abs(((angles + 22.5) % 45.0) - 22.5)
    near = off <= tol_deg
    return dict(length=float(lengths[near].sum() / lengths.sum()), count=float(near.mean()))


def straight_runs(points, tol_m=200.0):
    """Greedy maximal runs whose vertices all lie within ``tol_m`` of the chord first->last. Returns [(i, j, length_m)]."""
    p = np.asarray(points, np.float64); n = len(p); runs = []; i = 0
    while i < n - 1:
        j = i + 1
        while j + 1 < n:
            a, b = p[i], p[j + 1]; v = b - a; L = np.hypot(*v)
            if L == 0:
                break
            dev = np.abs(v[0] * (p[i + 1:j + 1, 1] - a[1]) - v[1] * (p[i + 1:j + 1, 0] - a[0])) / L
            if dev.max() > tol_m:
                break
            j += 1
        runs.append((i, j, float(np.hypot(*(p[j] - p[i])))))
        i = j
    return runs


def freeze(directory, *, source=None, out_name='world-960m', water_forcing=None,
           water_params=None, historical=False):
    """Publish assembled TD terrain with TG real-bed rivers and actual lake stocks."""
    if historical:
        from terrain_pipeline.world_td_history import replay
        return replay('td_freeze', 'freeze', directory, historical=True)
    directory = Path(directory)
    product = directory / out_name
    if product.exists():
        raise ValueError('TD surface output already exists')
    started = time.perf_counter()
    elevation, plan, metrics = assemble(directory, source=source)
    td_source = dict(plan_identity=plan['plan_identity'], plate_identity=plan['plate_identity'],
        page_receipt_sha256={page['id']: file_sha(directory / 'world-pages' / page['id'] / 'receipt.json')
                             for page in plan['pages']})
    return _freeze_elevation(product, elevation, plan, td_source, metrics, started,
                             water_forcing=water_forcing, water_params=water_params)


def freeze_saved(directory, output, *, window_zx=None, town_tiles=None,
                 water_forcing=None, water_params=None):
    """Recompute water on existing TD elevations without rerunning model inference."""
    from terrain_pipeline.world_terrain_io import _array, _identity, _json, _shape

    directory = Path(directory)
    started = time.perf_counter()
    if town_tiles is not None:
        if window_zx is not None:
            raise ValueError('choose a saved 960 m crop or saved TD town pages')
        elevation, plan, td_source = _saved_town_elevation(directory, town_tiles)
    else:
        saved = _json((directory / 'manifest.json').read_text(encoding='utf-8'))
        source_id = _identity(saved, {'identity'}, None)
        grid = saved.get('grid', {})
        if (saved.get('schema') != SCHEMA or saved.get('ready') is not True or
                grid.get('spacing_m') != 960 or grid.get('length_unit') != 'm' or
                grid.get('sea_level_m') != 0 or grid.get('axes') != 'X east, Z south; arrays [z,x]' or
                grid.get('semantics') != 'cell-centre' or not saved.get('td_source')):
            raise ValueError('expected a frozen 960 m TD terrain product')
        spec = saved['layers']['elevation_m']
        if spec['unit'] != 'm' or spec.get('nodata') is not None or np.dtype(spec['dtype']).kind != 'f':
            raise ValueError('invalid saved TD elevation layer')
        source_shape = _shape(grid['shape_zx'])
        bed = _array(directory, spec['file'], spec['sha256'], source_shape, spec['dtype'])
        z0, x0, z1, x1 = (0, 0, *source_shape) if window_zx is None else window_zx
        if not (0 <= z0 < z1 <= source_shape[0] and 0 <= x0 < x1 <= source_shape[1]):
            raise ValueError('960 m crop is outside the frozen TD terrain')
        elevation = np.asarray(bed[z0:z1, x0:x1])
        first_x, first_z = grid['first_sample_xz_m']
        plan = dict(first_sample_xz_m=[first_x + x0*960, first_z + z0*960],
                    spacing_m=960, world_seed=saved['world_seed'], source_identity=source_id,
                    plan_identity=saved.get('plan_identity'))
        if window_zx is None and 'requested_domain_bounds_m' in saved:
            plan['extent_bounds_m'] = saved['requested_domain_bounds_m']
        td_source = dict(terrain_product_identity=source_id, terrain_sha256=spec['sha256'],
                         source_algorithm=saved['algorithm_version'], window_zx=[z0, x0, z1, x1],
                         method='verified-frozen-960m-elevation')
    if min(elevation.shape) < 3 or not np.isfinite(elevation).all():
        raise ValueError('TD water requires finite bed with at least three rows and columns')
    x, z = plan['first_sample_xz_m']
    nz, nx = elevation.shape
    plan.setdefault('extent_bounds_m', [x-480, z-480, x+(nx-.5)*960, z+(nz-.5)*960])
    return _freeze_elevation(Path(output), elevation, plan, td_source, None, started,
                             water_forcing=water_forcing, water_params=water_params)


def _saved_town_elevation(directory, town_tiles, *, native=False):
    from terrain_pipeline.world_river_regions import LEVELS, RiverAtlasReader
    from terrain_pipeline.world_td_pages import block_mean

    atlas = RiverAtlasReader(directory)
    if atlas.metadata.get('town_terrain') not in ('td', 'td-anchored'):
        raise ValueError('expected an atlas with saved TD town pages')
    x0, z0, x1, z1 = town_tiles
    if x1 <= x0 or z1 <= z0:
        raise ValueError('expected a nonempty rectangle of town tiles')
    spacing, count = LEVELS['town']
    if native and ((x1 - x0) * count + 1) * ((z1 - z0) * count + 1) > TOWN_RIVER_MAX_NODES:
        raise ValueError('native town water window exceeds the graph budget')
    factor = 960 // spacing
    rows, terrain_ids = [], {}
    previous_south = {}
    for tz in range(z0, z1):
        row = []
        previous_east = None
        for tx in range(x0, x1):
            page = atlas.terrain('town', (tx, tz))
            if page is None:
                raise ValueError(f'missing frozen TD town tile {(tx, tz)}')
            geo = page['metadata']
            if (geo['atlas'] != atlas.identity or geo['level'] != 'town' or
                    geo['tile'] != [tx, tz] or geo['spacing_m'] != spacing):
                raise ValueError(f'frozen TD terrain coordinates differ at town tile {(tx, tz)}')
            bed = page['arrays']['bed_m']
            if ((previous_east is not None and not np.array_equal(previous_east, bed[:, 0])) or
                    (tx in previous_south and not np.array_equal(previous_south[tx], bed[0, :]))):
                raise ValueError(f'frozen TD terrain seam differs at town tile {(tx, tz)}')
            previous_east = bed[:, -1].copy()
            previous_south[tx] = bed[-1, :].copy()
            if native:
                row.append(bed[:count + (tz == z1 - 1), :count + (tx == x1 - 1)])
            else:
                row.append(block_mean(bed[:-1, :-1], factor))
            terrain_ids[f'{tx}_{tz}'] = page['identity_sha256']
        rows.append(np.concatenate(row, axis=1))
    centre_offset = 0 if native else spacing * (factor-1) // 2
    plan = dict(first_sample_xz_m=[x0*count*spacing+centre_offset, z0*count*spacing+centre_offset],
                spacing_m=spacing if native else 960, world_seed=atlas.metadata['world_seed'],
                source_identity=atlas.identity, plan_identity=None)
    td_source = dict(terrain_atlas_identity=atlas.identity, terrain_page_identities=terrain_ids,
                     town_tiles_xzxz=list(town_tiles),
                     method='native-saved-30m-td-atlas-bed' if native else 'area-mean-of-saved-30m-td-atlas-bed',
                     source_terrain=atlas.metadata['town_terrain_source'],
                     includes_saved_town_bed_edits=True)
    return np.concatenate(rows, axis=0), plan, td_source


def _wet_spill_routes(receiver, lake_id, discharge, mesh):
    """Connect tributaries through a wet pool only when it is actually spilling."""
    receiver = np.asarray(receiver).copy()
    lake = np.asarray(lake_id).ravel()
    exits = np.flatnonzero((lake > 0) & (receiver >= 0) & (discharge > 0))
    exits = exits[lake[receiver[exits]] != lake[exits]]
    if exits.size == 0:
        return receiver
    from scipy.sparse import csr_matrix
    from scipy.sparse.csgraph import connected_components

    wet = np.flatnonzero(lake)
    local = np.full(receiver.size, -1, np.int32)
    local[wet] = np.arange(wet.size, dtype=np.int32)
    starts = np.repeat(np.arange(receiver.size, dtype=np.int32), np.diff(mesh.indptr))
    ends = mesh.indices
    same_pool = (lake[starts] > 0) & (lake[starts] == lake[ends])
    links = csr_matrix((np.ones(np.count_nonzero(same_pool), dtype=bool),
                        (local[starts[same_pool]], local[ends[same_pool]])), shape=(wet.size, wet.size))
    count, groups = connected_components(links, directed=False)
    # A spill only connects the physically connected wet component containing
    # its outlet. Never shortcut over dry ridges that share an accounting ID.
    targets = np.full(count, -1, dtype=np.int64)
    for node in exits[np.argsort(discharge[exits], kind='stable')]:
        targets[groups[local[node]]] = node
    discharge_targets = targets[groups]
    interior = (receiver[wet] < 0) & (discharge_targets >= 0)
    receiver[wet[interior]] = discharge_targets[interior]
    return receiver


def _town_expand_pool_paths(receiver, physical, edges, kinds, lake, mesh, heads):
    from collections import deque
    from terrain_pipeline.world_river_regions import MAINSTEM

    drawn = np.full_like(receiver, -1)
    drawn[edges] = receiver[edges]
    virtual = edges[drawn[edges] != physical[edges]]
    targets = drawn[virtual].copy()
    for anchor in np.unique(targets):
        donors = virtual[targets == anchor]
        pending = set(donors.tolist())
        toward = {int(anchor): -1}
        queue = deque([int(anchor)])
        while queue and pending:
            node = queue.popleft()
            for neighbor in mesh.indices[mesh.indptr[node]:mesh.indptr[node+1]]:
                neighbor = int(neighbor)
                if (lake[neighbor] != lake[anchor] or neighbor in toward
                        or abs(heads[neighbor] - heads[anchor]) > gh.WET_TOL):
                    continue
                toward[neighbor] = node
                queue.append(neighbor)
                pending.discard(neighbor)
        if pending:
            raise ValueError('selected wet spill has no connected equal-stage path')
        for donor in donors:
            node = int(donor)
            kind = kinds[donor]
            while node != anchor:
                drawn[node] = toward[node]
                if kind == MAINSTEM or not kinds[node]:
                    kinds[node] = kind
                node = toward[node]
    return drawn


def _town_display_network(bed, mesh, first, ocean, hyd, water):
    from terrain_pipeline.channel_geometry import native_discharge_section
    from terrain_pipeline.drainage import accumulate_graph
    from terrain_pipeline.surface_rivers.metric_domain_closure import graph_terminals
    from terrain_pipeline.world_river_regions import LEVELS, MAINSTEM, NO_CHANNEL, _basin_channel_kinds

    lake = hyd['lake_id'].ravel()
    discharge = water['channel_discharge_m3_s'].ravel()
    physical = hyd['channel_receiver']
    receiver = _wet_spill_routes(physical, lake, discharge, mesh)
    order = gh.receiver_order(receiver)
    terminal = graph_terminals(receiver, order)
    area = accumulate_graph(receiver, order, (~ocean.ravel()).astype(np.float64) * mesh.spacing_m**2)
    candidates = np.unique(terminal[(receiver >= 0) & (lake == 0)
                                     & (area >= TOWN_RIVER_MIN_AREA_M2) & (discharge > 0)])
    heads = hyd['filled'].ravel()
    surface = np.full(bed.shape, np.nan, dtype=np.float64)
    if candidates.size == 0:
        return [], surface, dict(selected_basin_area_m2=0., river_length_m=0., selected_edges=0,
                                 selected_rises=0, outlet=None, visible_lakes=0)
    # Rank wet, connected catchments by their in-window drainage area. Keep
    # one trunk and at most two direct branches.
    end = int(candidates[np.argmax(area[candidates])])
    kinds = _basin_channel_kinds(receiver, ~ocean.ravel(), bed.shape[1], terminals=[end])
    select = (kinds != NO_CHANNEL) & (area >= TOWN_RIVER_MIN_AREA_M2) & ~ocean.ravel()
    from terrain_pipeline.runoff import _close

    active = _close(select, receiver, order[::-1].copy())
    edges = np.flatnonzero(active & (receiver >= 0))
    rise = heads[receiver[edges]] - heads[edges]
    if np.any(rise > gh.WET_TOL):
        raise ValueError('native town river or a selected wet-pool connection rises')

    nx, nz = bed.shape[1], bed.shape[0]
    spacing = mesh.spacing_m
    px, pz = mesh.node_x_m.copy(), mesh.node_z_m.copy()
    # The physical graph has irregular nodes; fix the actual window crossings
    # on the rim rather than leaving a jittered tip inside the next window.
    px[::nx] = first[0]
    px[nx-1::nx] = first[0] + (nx-1)*spacing
    pz[:nx] = first[1]
    pz[-nx:] = first[1] + (nz-1)*spacing
    branch_edges = (kinds[edges] != MAINSTEM) & (kinds[receiver[edges]] == MAINSTEM)
    drawn = _town_expand_pool_paths(receiver, physical, edges, kinds, lake, mesh, heads)
    drawn_active = drawn >= 0
    gh.receiver_order(drawn)
    drawn_nodes = np.flatnonzero(drawn_active)
    if np.any(heads[drawn[drawn_nodes]] > heads[drawn_nodes] + gh.WET_TOL):
        raise ValueError('native town display route rises')
    # Show the stream through micro-pools along their actual wet cells, and
    # display broad pools as surfaces without a centreline across them.
    connected = drawn_active.copy()
    connected[drawn[drawn_active]] = True
    lake_size_m2 = np.bincount(lake) * spacing**2
    visible_lakes = np.unique(lake[connected & (lake > 0)])
    visible_lakes = visible_lakes[(lake_size_m2[visible_lakes] >= TOWN_MAP_LAKE_AREA_M2)
                                  | (visible_lakes == lake[end])]
    visible = np.isin(lake, visible_lakes).reshape(bed.shape)
    surface[visible] = hyd['filled'][visible]
    display_lakes = np.where(visible.ravel(), lake, 0)
    raw = gh.trace_lines(drawn, area, drawn_active, bed.shape, first, spacing)
    rivers, _ = gh.cut_lines_at_lakes(raw, px, pz, area, bed.shape, ocean, display_lakes,
                                     discharge=discharge, hydraulic_head_m=heads)
    by_id = {line['id']: line for line in raw}
    for river in rivers:
        start = by_id[river['id'].split('~', 1)[0]]['nodes'][0]
        river['kind'] = 'mainstem' if kinds[start] == MAINSTEM else 'tributary'
        river['width_m'] = float(native_discharge_section(river['discharge_m3_s'])[0])
        river['spacing_m'] = int(spacing)
        river['status'] = 'recomputed'
    lengths = {kind: sum(float(np.linalg.norm(np.diff(line['points_xz_m'], axis=0), axis=1).sum())
                         for line in rivers if line['kind'] == kind) for kind in ('mainstem', 'tributary')}
    branch_start_count = int(np.count_nonzero(branch_edges))
    physical_edges = drawn_nodes
    upstream_row, upstream_col = np.divmod(physical_edges, nx)
    downstream_row, downstream_col = np.divmod(drawn[physical_edges], nx)
    tile_cells = LEVELS['town'][1]
    # A shared sample is owned by the page on its east/south side in this full
    # rectangle. The outer rim is intentionally excluded from seam counts.
    x_limit, z_limit = (nx-2)//tile_cells, (nz-2)//tile_cells
    crosses = (np.minimum(upstream_col//tile_cells, x_limit) != np.minimum(downstream_col//tile_cells, x_limit))
    crosses |= (np.minimum(upstream_row//tile_cells, z_limit) != np.minimum(downstream_row//tile_cells, z_limit))
    row, col = divmod(end, nx)
    direction = 'window-edge' if row in (0, nz-1) or col in (0, nx-1) else 'interior'
    outlet = dict(point_xz_m=[float(px[end]), float(pz[end])], stage_m=float(heads[end]),
                  discharge_m3_s=float(discharge[end]), kind='ocean' if ocean.flat[end] else
                  'lake' if lake[end] else direction)
    return rivers, surface, dict(selected_basin_area_m2=float(area[end]), river_length_m=sum(lengths.values()),
                                 channel_length_by_kind_m=lengths, direct_tributaries=branch_start_count,
                                 selected_edges=int(edges.size), physical_edges=int(physical_edges.size),
                                 tile_seam_crossings=int(crosses.sum()), selected_rises=0, outlet=outlet,
                                 visible_lakes=int(visible_lakes.size))


def _town_parent_distance(atlas, outlet):
    from terrain_pipeline.world_river_regions import RiverAtlasReader

    if not outlet or outlet['kind'] != 'window-edge':
        return dict(status='local-terminus', reason='selected flow does not end at the window rim')
    x, z = outlet['point_xz_m']
    # Search the fine outlet's actual regional neighbourhood, never move it to
    # a coarse river simply because a segment occupies the same map.
    region = RiverAtlasReader(atlas).query((x-9600, z-9600, x+9600, z+9600), level='country', all_reaches=True)
    best = None
    for river in region['rivers']:
        points = np.asarray(river['points_xz_m'], np.float64)
        starts, steps = points[:-1], np.diff(points, axis=0)
        squared = np.einsum('ij,ij->i', steps, steps)
        clipped = np.clip(np.divide(np.einsum('ij,ij->i', [x, z] - starts, steps), squared,
                                     out=np.zeros_like(squared), where=squared > 0), 0., 1.)
        distance = np.linalg.norm(starts + clipped[:, None]*steps - [x, z], axis=1)
        pos = int(np.argmin(distance))
        if best is None or distance[pos] < best['distance_m']:
            stage = river['stage_m'][pos] + clipped[pos]*(river['stage_m'][pos+1] - river['stage_m'][pos])
            best = dict(reach_id=river['id'], distance_m=float(distance[pos]),
                        parent_minus_local_stage_m=float(stage - outlet['stage_m']))
    return dict(status='open-boundary', checked_country_radius_m=9600,
                nearest_country_segment=best, missing_country_pages=region['missing'])


def freeze_town_rivers(atlas, output, town_tiles):
    """Publish sparse native rivers on an immutable, joined rectangle of TD town pages."""
    from tempfile import TemporaryDirectory
    from terrain_pipeline.common_infra import json_sha256

    started = time.perf_counter()
    target = Path(output)
    if target.exists():
        raise FileExistsError('choose a new native town river output')
    bed, plan, source = _saved_town_elevation(atlas, town_tiles, native=True)
    first, spacing, seed = plan['first_sample_xz_m'], plan['spacing_m'], plan['world_seed']
    ocean = ocean_mask(bed)
    outlets = ocean.copy()
    outlets[[0, -1], :] = True
    outlets[:, [0, -1]] = True
    mesh = gh.build_graph(bed.shape, first, spacing, subseed(seed, MESH_PURPOSE))
    route = gh.prepare_spill_route(bed, mesh, outlets)
    routed_at = time.perf_counter()
    hyd, _, conditioning, result = gh.flow_hydrology(
        bed, dict(original_route=route), mesh, ocean, spacing, np.full(bed.shape, TOWN_RIVER_MIN_AREA_M2),
        world_seed=seed, first_xz_m=first, params={'river_min_mean_q_m3_s': TOWN_RIVER_MIN_Q_M3_S})
    solved_at = time.perf_counter()
    rivers, surface, display = _town_display_network(bed, mesh, first, ocean, hyd, result['arrays'])
    water = result['metadata']
    ledger = water['spinup_ledger'] + water['water_ledger']
    if conditioning['residual_uphill_edges'] or any(
        abs(row['residual_m3']) > 1.e-9 * max(1., row['land_input_m3'] + row['direct_rain_m3'] + row['storage_before_m3'])
        for row in ledger
    ):
        raise ValueError('native town water does not pass slope or water-balance checks')
    parent = _town_parent_distance(atlas, display['outlet'])
    target.parent.mkdir(parents=True, exist_ok=True)
    with TemporaryDirectory(dir=target.parent, prefix='town-rivers-') as temporary:
        stage = Path(temporary) / 'product'
        stage.mkdir()
        np.save(stage / 'water_surface_m.npy', surface, allow_pickle=False)
        write_json(stage / 'rivers.json', rivers)
        write_json(stage / 'monthly-ledger.json', ledger)
        files = {file.name: file_sha(file) for file in stage.iterdir()}
        manifest = dict(schema=TOWN_RIVER_SCHEMA, algorithm=gh.RUNOFF_LAKES_ALGORITHM, world_seed=seed,
                        grid=dict(first_sample_xz_m=first, spacing_m=spacing,
                                  shape_zx=list(bed.shape), semantics='native-sample'),
                        td_source=source, regional_connection=parent, display=display, files=files,
                        forcing=water['forcing'], conditioning=conditioning,
                        display_thresholds=dict(channel_area_m2=TOWN_RIVER_MIN_AREA_M2,
                            diagnostic_active_q_m3_s=TOWN_RIVER_MIN_Q_M3_S,
                            full_lake_area_m2=TOWN_MAP_LAKE_AREA_M2),
                        max_monthly_residual_m3=max(abs(row['residual_m3']) for row in ledger))
        manifest['identity'] = json_sha256(manifest)
        write_json(stage / 'manifest.json', manifest)
        write_json(stage / 'timing.json', dict(read_mesh_and_route_s=routed_at-started,
                   monthly_s=solved_at-routed_at, total_s=time.perf_counter()-started))
        stage.rename(target)
    return target, manifest


def _freeze_elevation(product, elevation, plan, td_source, metrics, started, *,
                      water_forcing, water_params):
    first = plan['first_sample_xz_m']
    spacing = float(plan.get('spacing_m', 960.))
    ocean = ocean_mask(elevation)
    closed = (elevation < 0) & ~ocean
    mesh_seed = subseed(plan['world_seed'], MESH_PURPOSE)
    mesh = gh.build_graph(elevation.shape, first, spacing, mesh_seed)
    outlets = ocean.copy()
    outlets[[0, -1], :] = True
    outlets[:, [0, -1]] = True
    hyd = dict(original_route=gh.prepare_spill_route(elevation, mesh, outlets))
    params = dict(water_params or {})
    threshold = zoned_threshold(elevation, spacing)
    hyd, active, conditioning, water = gh.flow_hydrology(
        elevation, hyd, mesh, ocean, spacing, threshold,
        world_seed=plan['world_seed'], first_xz_m=first, params=params, forcing=water_forcing)
    wet = hyd['lake_id'] > 0
    receiver = hyd['channel_receiver']
    area = hyd['channel_area_m2']
    discharge = water['arrays']['channel_discharge_m3_s']
    lines = gh.trace_lines(receiver, area, active, elevation.shape, first, spacing, discharge=discharge)
    raw, _ = gh.standard_lines(lines, mesh.node_x_m, mesh.node_z_m, elevation.shape, ocean, wet,
                               discharge=discharge)
    rivers, links = gh.cut_lines_at_lakes(lines, mesh.node_x_m, mesh.node_z_m, area,
                                         elevation.shape, ocean, hyd['lake_id'], discharge=discharge)
    surface = np.where(wet, hyd['filled'], np.nan)
    lakes = gh.lake_vectors_labeled(hyd['lake_id'], hyd['filled'], first, spacing)
    for lake in lakes:
        lake['meaning'] = 'Actual final output-month lake extent and surface from stored water'
    arrays = dict(elevation_m=elevation, hydro_bed_m=elevation.copy(),
                  status=np.where(ocean, 3, np.where(closed, 4, 5)).astype(np.uint8),
                  ocean_mask=ocean, inland_depression_mask=closed,
                  water_surface_m=surface, lake_surface_m=surface, lake_id=hyd['lake_id'],
                  drainage_area_m2=np.asarray(area).reshape(elevation.shape),
                  receiver=np.asarray(receiver).reshape(elevation.shape).astype(np.int32),
                  discharge_m3_s=water['arrays']['discharge_m3_s'])
    if conditioning['residual_uphill_edges']:
        raise ValueError('TD water product has uphill visible river edges')
    product.mkdir(parents=True)
    for name, array in arrays.items():
        np.save(product / (name + '.npy'), array, allow_pickle=False)
    (product / 'vectors').mkdir()
    write_json(product / 'rivers.json', dict(schema='coordinate-river-segments-v1', lines=raw))
    write_json(product / 'vectors/rivers.json', dict(schema='rivers-v1', lines=rivers))
    write_json(product / 'vectors/lakes.json', dict(schema='lakes-v1', lakes=lakes))
    water_dir = product / 'water'
    water_dir.mkdir()
    for name, array in water['arrays'].items():
        np.save(water_dir / (name + '.npy'), array, allow_pickle=False)
    write_json(water_dir / 'metadata.json', water['metadata'])
    layers = {}
    for name, unit, meaning in (
        ('elevation_m', 'm', 'assembled TD terrain, unchanged by water accounting'),
        ('status', '1', '3 ocean; 4 closed below sea; 5 land'),
        ('water_surface_m', 'm', 'last output month actual lake surface; NaN dry'),
        ('drainage_area_m2', 'm2', 'potential contributing area on the spill drainage graph'),
        ('discharge_m3_s', 'm3/s', 'time-weighted mean output-month discharge')):
        path = product / (name + '.npy')
        layers[name] = dict(file=path.name, sha256=file_sha(path), dtype=str(arrays[name].dtype),
                            unit=unit, meaning=meaning, nodata=None)
    layers['discharge_m3_s']['scenario'] = 'Time-weighted mean over declared output months after declared spinup'
    water_units = dict(channel_discharge_m3_s='m3/s', channel_receiver='1', monthly_discharge_m3_s='m3/s',
        monthly_runoff_m3='m3', monthly_precipitation_mm='mm/month', monthly_temperature_c='degC',
        monthly_evaporation_mm='mm/month', lake_storage_m3='m3', wet_month_count='month',
        channel_mask='1', first_receiving_channel_node_id='1')
    for name, unit in water_units.items():
        array = water['arrays'][name]
        relative = 'water/' + name + '.npy'
        layers[name] = dict(file=relative, sha256=file_sha(product / relative), dtype=str(array.dtype),
            unit=unit, nodata=None, source='river_water', water_identity=water['metadata']['identity'],
            axes='month,z,x' if array.ndim == 3 else 'z,x', shape=list(array.shape),
            meaning='TG monthly water accounting: ' + name)
    layers['discharge_m3_s'].update(source='river_water', water_identity=water['metadata']['identity'])
    vectors = {name: dict(file='vectors/' + name + '.json', schema=name + '-v1',
                          sha256=file_sha(product / 'vectors' / (name + '.json')))
               for name in ('rivers', 'lakes')}
    root = Path(__file__).resolve().parents[1]
    source_files = dict.fromkeys(gh.TG_FILES + (
        'terrain_pipeline/world_td_surface.py', 'terrain_pipeline/world_td_pages.py',
        'terrain_pipeline/world_td_resident.py', 'terrain_pipeline/world_relief_source.py',
        'terrain_pipeline/finite_terrain_diagnostics.py', 'diffusion/plate_td.py',
        'diffusion/physical_config.py', 'diffusion/world_layout_backend.py',
        'diffusion/geography_physical.py'))
    source_code = {name: file_sha(root / name) for name in source_files}
    saved_metrics = {} if metrics is None else {name: metrics[name] for name in
        ('pages', 'overlap_pairs', 'overlap_max_abs_m', 'overlap_mae_m')}
    source_id = plan.get('source_identity') or plan['plate_identity']
    source_description = 'Verified TD page assembly' if metrics is not None else 'Verified saved TD elevation reuse'
    source_limitations = [
        'Original page receipts retain their recorded provenance; missing model bindings are not reconstructed',
    ]
    if 'terrain_atlas_identity' not in td_source:
        source_limitations.append('TD latent low-frequency surface is not an exact decoded-30m mean')
    if metrics is None:
        source_limitations.append('Finite source edges are open; upstream area outside this window is not inferred')
    manifest = dict(schema=SCHEMA, producer='Terragenesis', algorithm_version=ALGORITHM,
        source_identity=source_id, lineage=[source_id], world_seed=plan['world_seed'],
        ready=True, subseed_method='first 8 bytes big endian of SHA256(world_seed:purpose)',
        subseeds={MESH_PURPOSE: str(mesh_seed)},
        grid=dict(first_sample_xz_m=first, spacing_m=spacing, shape_zx=list(elevation.shape),
                  semantics='cell-centre', axes='X east, Z south; arrays [z,x]', length_unit='m', sea_level_m=0),
        first_sample_xz_m=first, spacing_m=spacing, shape_zx=list(elevation.shape),
        requested_domain_bounds_m=plan['extent_bounds_m'], plan_identity=plan['plan_identity'],
        layers=layers, vectors=vectors,
        hydrology=dict(conditioning=conditioning, lake_links={str(key): value for key, value in links.items()}),
        river_water=water['metadata'],
        td_source=td_source,
        reused_code=dict(terragenesis_sha256=source_code),
        declared_generated=[source_description, 'TG monthly runoff, real-bed channels and fill–spill–merge lake storage'],
        limitations=list(water['metadata']['limitations']) + source_limitations,
        statistics=dict(saved_metrics, river_segments=len(rivers), actual_lakes=len(lakes)),
        files={p.relative_to(product).as_posix(): file_sha(p) for p in sorted(product.rglob('*')) if p.is_file()})
    manifest['identity'] = identity(manifest)
    write_json(product / 'manifest.json', manifest)
    write_json(product / 'runtime-stats.json', dict(total_seconds=time.perf_counter()-started, assembly=metrics))
    return product, manifest


def freeze_v6(*args, historical=False, **kwargs):
    from terrain_pipeline.world_td_history import replay
    return replay('td_freeze_v6', 'freeze_v6', *args, historical=historical, **kwargs)
