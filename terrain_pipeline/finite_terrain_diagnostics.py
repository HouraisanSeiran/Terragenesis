"""Finite-grid diagnostic and pilot terrain operations.

These preserved diagnostics support old saved-map tooling and explicit experiments.
Production world hydrology uses world_graph_hydrology and monthly water budgets;
D8 diagnostics here are not an alternative production routing backend.
"""
from __future__ import annotations
import heapq
from collections import deque
import hashlib
import numpy as np
from scipy import ndimage, sparse
from scipy.sparse.linalg import spsolve_triangular
from scipy.sparse import csgraph
from scipy import sparse
from scipy import ndimage,sparse
from scipy import ndimage
from terrain_pipeline.world_relief_source import spatial_noise, subseed
from terrain_pipeline.world_graph_hydrology import unit_stats, classify, lake_vectors_labeled, _rings

# drainage diagnostics; not the production world-water solver.
NEIGHBORS = ((-1,-1),(-1,0),(-1,1),(0,-1),(0,1),(1,-1),(1,0),(1,1))

def ocean_mask(elevation, candidate=None):
    wet = elevation < 0 if candidate is None else candidate
    seeds = np.zeros(wet.shape,bool)
    seeds[0] = wet[0]; seeds[-1] = wet[-1]; seeds[:,0] = wet[:,0]; seeds[:,-1] = wet[:,-1]
    return ndimage.binary_propagation(seeds,mask=wet,structure=ndimage.generate_binary_structure(2,1))

def route(elevation, ocean, spacing, area_mode='d8'):
    """Priority flood with FIFO depression interiors; outlets are ocean and domain rim.

    Receivers on filled flats follow the flood parent, hence have strictly lower
    flood rank. D8 steeper receivers may replace parents only at lower rank.
    Original bed is never filled: flood surface is routing/water level only.
    """
    nz,nx = elevation.shape; n = elevation.size
    filled = elevation.ravel().copy(); seen = ocean.copy()
    seen[0] = True; seen[-1] = True; seen[:,0] = True; seen[:,-1] = True
    outlets = seen.ravel().copy()
    receiver = np.arange(n,dtype=np.int32)
    ids = np.flatnonzero(seen.ravel())
    heap = [(float(filled[i]),int(i)) for i in ids]; heapq.heapify(heap)
    queue = deque(); order = np.empty(n,np.int32); count = 0
    visited = seen.ravel()
    while heap or queue:
        if queue:
            i = queue.popleft(); h = filled[i]
        else:
            h,i = heapq.heappop(heap)
        order[count] = i; count += 1
        z,x = divmod(i,nx)
        for dz,dx in NEIGHBORS:
            zz,xx = z+dz,x+dx
            if zz < 0 or zz >= nz or xx < 0 or xx >= nx:
                continue
            j = zz*nx+xx
            if visited[j]:
                continue
            visited[j] = True; receiver[j] = i
            if filled[j] <= h:
                filled[j] = h; queue.append(j)
            else:
                heapq.heappush(heap,(float(filled[j]),j))
    rank = np.empty(n,np.int32); rank[order] = np.arange(n,dtype=np.int32)
    f = filled.reshape(nz,nx); r = rank.reshape(nz,nx)
    best = np.zeros((nz,nx))
    rec = receiver.reshape(nz,nx)
    for dz,dx in NEIGHBORS:
        a = (slice(max(0,-dz),min(nz,nz-dz)),slice(max(0,-dx),min(nx,nx-dx)))
        b = (slice(max(0,dz),min(nz,nz+dz)),slice(max(0,dx),min(nx,nx+dx)))
        slope = (f[a]-f[b])/(spacing*np.hypot(dz,dx))
        take = (slope > best[a]) & (r[b] < r[a]) & ~outlets.reshape(nz,nx)[a]
        rz,rx = np.indices(slope.shape)
        neighbor = (rz+max(0,dz))*nx+rx+max(0,dx)
        rec[a][take] = neighbor[take]; best[a][take] = slope[take]
    parent = rank[receiver[order]]
    rows = np.arange(n); valid = parent != rows
    # Matrix in downstream-first flood order: each row points to an earlier receiver.
    transfer = sparse.csr_matrix((np.ones(valid.sum()),(rows[valid],parent[valid])),shape=(n,n))
    unit = sparse.eye(n,format='csr')
    area_sorted = spsolve_triangular((unit-transfer).T.tocsr(),np.full(n,spacing*spacing),lower=False,unit_diagonal=True)
    area = np.empty(n); area[order] = area_sorted
    if area_mode == 'mfd':
        area = mfd_area(f,rank.reshape(nz,nx),receiver,order,outlets,spacing)
    elif area_mode != 'd8':
        raise ValueError('Unknown accumulation mode')
    dist = np.hypot(receiver//nx-np.arange(n)//nx,receiver%nx-np.arange(n)%nx)*spacing
    return dict(area_mode=area_mode,receiver=receiver,order=order,parent=parent,transfer=transfer,area_m2=area.reshape(nz,nx),filled_m=f,closed_mask=(f-elevation>1e-5)&~ocean,distance_m=dist)

def mfd_area(filled,rank,receiver,order,outlets,spacing):
    """Slope^1.1 multiple-flow accumulation; flood-parent fallback on flats."""
    nz,nx=filled.shape;n=filled.size
    sources=[];targets=[];weights=[]
    for dz,dx in NEIGHBORS:
        a=(slice(max(0,-dz),min(nz,nz-dz)),slice(max(0,-dx),min(nx,nx-dx)))
        b=(slice(max(0,dz),min(nz,nz+dz)),slice(max(0,dx),min(nx,nx+dx)))
        slope=(filled[a]-filled[b])/(spacing*np.hypot(dz,dx))
        valid=(slope>1e-12)&(rank[b]<rank[a])&~outlets.reshape(nz,nx)[a]
        sources.append(rank[a][valid]);targets.append(rank[b][valid]);weights.append(slope[valid]**1.1)
    src=np.concatenate(sources);dst=np.concatenate(targets);w=np.concatenate(weights)
    total=np.bincount(src,weights=w,minlength=n)
    rows=np.arange(n);parent=rank.ravel()[receiver[order]]
    flat=(total==0)&(parent!=rows)
    src=np.concatenate((src,rows[flat]));dst=np.concatenate((dst,parent[flat]));w=np.concatenate((w,np.ones(flat.sum())))
    total[flat]=1;w/=total[src]
    transfer=sparse.csr_matrix((w,(src,dst)),shape=(n,n))
    matrix=(sparse.eye(n,format='csr')-transfer).T.tocsr()
    values=spsolve_triangular(matrix,np.full(n,spacing*spacing),lower=False,unit_diagonal=True)
    area=np.empty(n);area[order]=values
    return area

def river_lines(flow, ocean, first, spacing, threshold_m2=300e6):
    rec = flow['receiver']; area = flow['area_m2'].ravel(); nx = ocean.shape[1]
    active = (area >= threshold_m2) & ~ocean.ravel() & (rec != np.arange(rec.size))
    if flow.get('area_mode')=='mfd':
        order=flow['order'];n=rec.size
        matrix=(sparse.eye(n,format='csr')-flow['transfer']).T.tocsr()
        touched=spsolve_triangular(matrix,active[order].astype(float),lower=False,unit_diagonal=True)
        downstream=np.empty(n,bool);downstream[order]=touched>0
        active=downstream&~ocean.ravel()&(rec!=np.arange(n))
    indegree = np.bincount(rec[active],minlength=rec.size)
    starts = np.flatnonzero(active & (indegree != 1))
    def stable(i):
        x = first[0]+(int(i)%nx)*spacing; z = first[1]+(int(i)//nx)*spacing
        return 'r-'+hashlib.sha256(f'{x:.3f},{z:.3f}'.encode()).hexdigest()[:20]
    lines = []
    for start in starts:
        path = [int(start)]; end = int(rec[start]); path.append(end)
        while active[end] and indegree[end] == 1:
            end = int(rec[end]); path.append(end)
        coords = [[first[0]+(i%nx)*spacing,first[1]+(i//nx)*spacing] for i in path]
        lines.append(dict(id=stable(start),downstream_id=stable(end) if active[end] else None,coordinates_xz_m=coords,head_area_km2=float(area[start]/1e6),outlet_area_km2=float(area[end]/1e6)))
    upstream = {line['id']:[] for line in lines}
    for line in lines:
        if line['downstream_id'] in upstream:
            upstream[line['downstream_id']].append(line['id'])
    for line in lines:
        line['upstream_ids'] = sorted(upstream[line['id']])
    return sorted(lines,key=lambda line:line['id'])

# td_flats diagnostics; not the production world-water solver.
def _shifted(a, dz, dx, fill):
    """b[z, x] = a[z + dz, x + dx] (``fill`` outside)."""
    nz, nx = a.shape
    out = np.full(a.shape, fill, a.dtype)
    zs = slice(max(0, dz), nz + min(0, dz)); xs = slice(max(0, dx), nx + min(0, dx))
    zd = slice(max(0, -dz), nz + min(0, -dz)); xd = slice(max(0, -dx), nx + min(0, -dx))
    out[zd, xd] = a[zs, xs]
    return out

MEANDER_OCTAVES = ((14400.0, 0.4), (5760.0, 0.35), (2880.0, 0.25))   # (wavelength m, weight); weights sum to 1 so the noise stays in [-1, 1]

MEANDER_AMP = 0.85                               # relative edge-cost modulation: cost = base * (1 + AMP * noise)

MEANDER_ORTHO_COST = 64                         # integer cost of an orthogonal step before modulation (diagonal: x sqrt 2)

MEANDER_AWAY_WEIGHT = 6                          # weight of the away-from-high-ground term in the perturbed potential

def meander_noise(shape, first_xz, spacing, world_seed, octaves=MEANDER_OCTAVES):
    """Smooth coordinate-addressed noise in [-1, 1] (flat, C order) used to modulate the step cost inside flats.

    Each octave uses its own stable sub-seed ``subseed(world_seed, 'flats/meander/<wavelength>m')`` and absolute coordinates, so
    the value of a cell never depends on the window, the query order or the number of cells evaluated.
    """
    from terrain_pipeline.world_relief_source import subseed, spatial_noise
    total = np.zeros(shape, np.float64)
    for wavelength, weight in octaves:
        seed = subseed(world_seed, 'flats/meander/%dm' % int(wavelength))
        total += weight * spatial_noise(shape, first_xz, spacing, seed, float(wavelength))
    return np.clip(total, -1.0, 1.0).ravel()

def _meander_step_costs(amp=MEANDER_AMP, ortho=MEANDER_ORTHO_COST):
    """Integer lower bounds of the modulated step costs (orthogonal, diagonal)."""
    return int(np.floor(ortho * (1 - amp))), int(np.floor(ortho * np.sqrt(2.0) * (1 - amp)))

def resolve_flats(filled, receiver, rank, terminal, noise=None, amp=MEANDER_AMP, boost=None):
    """Return (receiver', vkey, stats). ``receiver``/``rank`` are flat int arrays from ``route``.

    ``noise`` = flat array in [-1, 1] from :func:`meander_noise`. With it the ``towards`` term is not the 8-neighbour hop count
    but a Dijkstra distance with integer step costs ``round(base * (1 + amp * mean(noise_i, noise_j)))`` and the potential is
    ``D + MEANDER_AWAY_WEIGHT * (maxaway - away)``. Every step cost is at least ``floor(base * (1 - amp))`` which exceeds the
    away weight (checked below), so along the Dijkstra predecessor the potential still falls strictly: no cycle and every flat
    cell reaches an outlet. Without ``noise`` the original ``2 * towards + (maxaway - away)`` potential is used unchanged.

    ``boost`` (optional, only with ``noise``) = ``dict(near=bool flat array, min_cells=int, amp=float, ortho=int)``: flat blocks
    (connected sets) with at least ``min_cells`` cells that contain a ``near`` cell use ``ortho``/``amp`` instead of the global
    values for their step costs (all other blocks are unchanged). The strict-descent bound ``floor(ortho * (1 - amp)) > away weight``
    is checked for the boosted values too.
    """
    f = np.asarray(filled, np.float64)
    nz, nx = f.shape
    n = f.size
    lower = np.zeros(f.shape, bool); higher = np.zeros(f.shape, bool)
    for dz, dx in NEIGHBORS:
        nf = _shifted(f, dz, dx, np.nan)
        nt = _shifted(terminal, dz, dx, False)
        valid = ~np.isnan(nf)
        lower |= valid & ((nf < f) | (nt & (nf <= f)))
        higher |= valid & ~nt & (nf > f)
    candidate = ~terminal & ~lower
    adj_candidate = np.zeros(f.shape, bool)
    for dz, dx in NEIGHBORS:
        nf = _shifted(f, dz, dx, np.nan)
        nc = _shifted(candidate, dz, dx, False)
        adj_candidate |= nc & (nf == f)
    member = candidate | (lower & ~terminal & adj_candidate)
    ids = np.arange(n).reshape(nz, nx)
    src, dst = [], []
    for sa, sb in (((slice(None), slice(0, nx - 1)), (slice(None), slice(1, nx))),
                   ((slice(0, nz - 1), slice(None)), (slice(1, nz), slice(None))),
                   ((slice(0, nz - 1), slice(0, nx - 1)), (slice(1, nz), slice(1, nx))),
                   ((slice(0, nz - 1), slice(1, nx)), (slice(1, nz), slice(0, nx - 1)))):
        both = member[sa] & member[sb] & (f[sa] == f[sb])
        src.append(ids[sa][both]); dst.append(ids[sb][both])
    src = np.concatenate(src); dst = np.concatenate(dst)
    graph = sparse.coo_matrix((np.ones(src.size, np.int8), (src, dst)), shape=(n, n))
    ncomp, comp = csgraph.connected_components(graph, directed=False)
    mem_flat = np.flatnonzero(member.ravel())
    drain_flat = member.ravel() & lower.ravel()
    high_flat = member.ravel() & higher.ravel()
    ff = f.ravel()
    mem_set = member.ravel()

    def neighbours(i):
        z, x = divmod(i, nx)
        for dz, dx in NEIGHBORS:
            zz, xx = z + dz, x + dx
            if 0 <= zz < nz and 0 <= xx < nx:
                j = zz * nx + xx
                if mem_set[j] and ff[j] == ff[i]:
                    yield j

    towards = {}
    queue = deque()
    if noise is None:
        for i in np.flatnonzero(drain_flat).tolist():
            towards[i] = 0; queue.append(i)
        while queue:
            i = queue.popleft(); d = towards[i] + 1
            for j in neighbours(i):
                if j not in towards:
                    towards[j] = d; queue.append(j)
    else:
        lo_orth, lo_diag = _meander_step_costs(amp)
        if min(lo_orth, lo_diag) <= MEANDER_AWAY_WEIGHT:
            raise ValueError('meander step cost must exceed the away weight')
        boosted = None
        if boost is not None:
            if int(np.floor(boost['ortho'] * (1 - boost['amp']))) <= MEANDER_AWAY_WEIGHT:
                raise ValueError('boosted meander step cost must exceed the away weight')
            near = np.asarray(boost['near'], bool).ravel()
            sizes = np.bincount(comp[mem_flat], minlength=ncomp)
            has_near = np.bincount(comp[mem_flat], weights=near[mem_flat].astype(np.float64), minlength=ncomp) > 0
            boosted = (sizes >= int(boost['min_cells'])) & has_near
        heap = []
        for i in np.flatnonzero(drain_flat).tolist():
            towards[i] = 0; heap.append((0, i))
        heapq.heapify(heap)
        done = set()
        while heap:
            d, i = heapq.heappop(heap)
            if i in done:
                continue
            done.add(i)
            zi, xi = divmod(i, nx)
            for j in neighbours(i):
                if j in done:
                    continue
                zj, xj = divmod(j, nx)
                if boosted is not None and boosted[comp[i]]:
                    o_cost, a_cost = boost['ortho'], float(boost['amp'])
                else:
                    o_cost, a_cost = MEANDER_ORTHO_COST, amp
                base = o_cost * (1.4142135623730951 if (zi != zj and xi != xj) else 1.0)
                c = int(round(base * (1.0 + a_cost * 0.5 * (float(noise[i]) + float(noise[j])))))
                nd = d + c
                if nd < towards.get(j, 1 << 60):
                    towards[j] = nd; heapq.heappush(heap, (nd, j))
    away = {}
    for i in np.flatnonzero(high_flat).tolist():
        away[i] = 0; queue.append(i)
    while queue:
        i = queue.popleft(); d = away[i] + 1
        for j in neighbours(i):
            if j not in away:
                away[j] = d; queue.append(j)
    maxaway = {}
    for i, a in away.items():
        c = int(comp[i])
        if a > maxaway.get(c, 0):
            maxaway[c] = a
    v = {}
    for i in mem_flat.tolist():
        if i in towards:
            c = int(comp[i])
            if noise is None:
                v[i] = 2 * towards[i] + (maxaway.get(c, 0) - away.get(i, 0))
            else:
                v[i] = towards[i] + MEANDER_AWAY_WEIGHT * (maxaway.get(c, 0) - away.get(i, 0))
    new = receiver.copy()
    no_lower = 0
    changed = 0
    # draining cells (strictly lower neighbour, or equal-level ocean/rim neighbour) must step straight out of the flat
    term_flat = terminal.ravel()
    for i in np.flatnonzero((lower & ~terminal).ravel()).tolist():
        r = int(new[i])
        if ff[r] != ff[i] or term_flat[r]:
            continue
        z, x = divmod(i, nx)
        best = None; key = None
        for dz, dx in NEIGHBORS:
            zz, xx = z + dz, x + dx
            if 0 <= zz < nz and 0 <= xx < nx:
                j = zz * nx + xx
                if ff[j] < ff[i] or (term_flat[j] and ff[j] <= ff[i]):
                    k = (ff[j], 0 if term_flat[j] else 1, j)
                    if key is None or k < key:
                        best, key = j, k
        if best is not None:
            new[i] = best; changed += 1
    for i in np.flatnonzero(candidate.ravel()).tolist():
        if i not in v:
            continue
        best = None; bv = v[i]
        for j in neighbours(i):
            vj = v.get(j)
            if vj is not None and (vj < bv or (vj == bv and best is not None and j < best and vj < v[i])):
                best, bv = j, vj
        if best is not None and bv < v[i]:
            new[i] = best; changed += 1
        else:
            no_lower += 1
    vkey = np.zeros(n, np.int64)
    for i, val in v.items():
        vkey[i] = val
    stats = dict(flat_cells=int(candidate.sum()), flat_member_cells=int(member.sum()), receivers_changed=int(changed),
                 unresolved_cells=int(sum(1 for i in np.flatnonzero(candidate.ravel()).tolist() if i not in v)),
                 no_lower_neighbour_cells=int(no_lower))
    return new, vkey, stats

def route_flats(elevation, ocean, spacing, area_mode='d8', meander=None):
    """Drop-in for ``route`` returning a single-receiver D8 tree whose flats drain convergently.

    ``area_mode`` is accepted for signature compatibility; the contributing area is always the D8 (receiver-tree) area so it
    is consistent with ``receiver`` and with the river lines extracted from it.

    ``meander`` = ``dict(world_seed=int, first_xz=(x, z)[, octaves=..., amp=...])`` makes the in-flat step costs vary with the
    deterministic coordinate-addressed noise of :func:`meander_noise`; ``None`` reproduces the unperturbed v3 routing exactly.
    """
    flow = route(elevation, ocean, spacing, area_mode='d8')
    nz, nx = flow['filled_m'].shape
    n = nz * nx
    terminal = np.asarray(ocean, bool).copy()
    terminal[0] = True; terminal[-1] = True; terminal[:, 0] = True; terminal[:, -1] = True
    order0 = flow['order']
    rank = np.empty(n, np.int64); rank[order0] = np.arange(n)
    noise = None; amp = MEANDER_AMP; boost = None
    if meander is not None:
        opts = {k: meander[k] for k in ('octaves',) if k in meander}
        amp = float(meander.get('amp', MEANDER_AMP))
        noise = meander_noise((nz, nx), meander['first_xz'], spacing, meander['world_seed'], **opts)
        b = meander.get('boost')
        if b:
            dist_km = ndimage.distance_transform_edt(~np.asarray(ocean, bool)) * float(spacing) / 1000.0
            boost = dict(near=dist_km <= float(b['max_ocean_km']), min_cells=int(b['min_cells']), amp=float(b['amp']), ortho=int(b['ortho']))
    receiver, vkey, stats = resolve_flats(flow['filled_m'], flow['receiver'].astype(np.int64), rank, terminal, noise, amp, boost)
    if noise is not None:
        stats['meander'] = dict(amp=amp, ortho_cost=MEANDER_ORTHO_COST, away_weight=MEANDER_AWAY_WEIGHT,
                                world_seed=int(meander['world_seed']), boost=(dict(meander['boost']) if meander.get('boost') else None))
        if stats['no_lower_neighbour_cells'] or stats['unresolved_cells']:
            raise ValueError('meander potential left flat cells without a lower neighbour')
    order = np.lexsort((rank, vkey, ~terminal.ravel(), flow['filled_m'].ravel()))
    pos = np.empty(n, np.int64); pos[order] = np.arange(n)
    moved = receiver != np.arange(n)
    if not np.all(pos[receiver[moved]] < pos[moved.nonzero()[0]]):
        raise ValueError('flat routing produced a non-descending receiver (cycle)')
    area = np.full(n, float(spacing) ** 2)
    rec_l = receiver.tolist(); area_l = area.tolist()
    for i in order[::-1].tolist():
        r = rec_l[i]
        if r != i:
            area_l[r] += area_l[i]
    area = np.asarray(area_l)
    f = flow['filled_m']
    return dict(area_mode='d8', receiver=receiver.astype(np.int64), order=order, area_m2=area.reshape(nz, nx),
                filled_m=f, closed_mask=(f - np.asarray(elevation)) > 1e-5, flats=stats)

# td_hydro diagnostics; not the production world-water solver.
EPS_DROP = 0.01          # m of fall per breached cell (keeps channels strictly descending)

WET_TOL = 1e-4           # m, filled-minus-bed tolerance for "depression" membership

def depression_units(bed, filled, ocean):
    """Label connected sets of equal filled level above the bed. Returns (labels[z,x] 0=none, wet bool)."""
    nz, nx = bed.shape
    wet = (filled - bed > WET_TOL) & ~ocean
    ids = np.arange(bed.size).reshape(nz, nx)
    src, dst = [], []
    # 8-connected: D8 routing crosses diagonals on a flat, so a diagonal pair at one level is ONE depression
    for sl_a, sl_b in (((slice(None), slice(0, nx - 1)), (slice(None), slice(1, nx))),
                       ((slice(0, nz - 1), slice(None)), (slice(1, nz), slice(None))),
                       ((slice(0, nz - 1), slice(0, nx - 1)), (slice(1, nz), slice(1, nx))),
                       ((slice(0, nz - 1), slice(1, nx)), (slice(1, nz), slice(0, nx - 1)))):
        both = wet[sl_a] & wet[sl_b] & (filled[sl_a] == filled[sl_b])
        src.append(ids[sl_a][both]); dst.append(ids[sl_b][both])
    src = np.concatenate(src); dst = np.concatenate(dst)
    graph = sparse.coo_matrix((np.ones(src.size, np.int8), (src, dst)), shape=(bed.size, bed.size))
    _, comp = csgraph.connected_components(graph, directed=False)
    labels = np.zeros(bed.size, np.int64)
    wet_flat = wet.ravel()
    _, inverse = np.unique(comp[wet_flat], return_inverse=True)
    labels[wet_flat] = inverse + 1
    return labels.reshape(nz, nx), wet

def breach(bed, receiver, pits, ocean):
    """Return a copy of ``bed`` with a descending channel cut from every pit along ``receiver``."""
    base = bed.ravel()
    new = base.copy()
    rec = receiver.ravel()
    ocean_flat = ocean.ravel()
    cut = 0
    for p in pits:
        cur = int(p); prof = float(base[cur]); floor = 0.0 if prof >= 0 else -np.inf
        for _ in range(base.size):
            nxt = int(rec[cur])
            if nxt == cur or ocean_flat[nxt]:
                break
            if base[nxt] < prof - EPS_DROP:
                break
            prof = max(prof - EPS_DROP, floor)
            if new[nxt] > prof:
                new[nxt] = prof; cut += 1
            cur = nxt
    return new.reshape(bed.shape), cut

def breach_and_lakes(elevation, ocean, spacing=960, depth_min_m=30.0, area_min_m2=50e6, max_passes=16, log=None,
                     router=None):
    """Derive the hydrology bed. Returns dict(bed, filled, flow, labels, lake_wet, passes, unresolved_cells...)."""
    router = router or route      # v3 passes td_flats.route_flats (convergent flats, curved breach paths)
    original = np.asarray(elevation, np.float64)
    bed = original.copy()
    passes = []
    for k in range(max_passes):
        flow = router(bed, ocean, spacing, area_mode='d8')
        filled = flow['filled_m']
        labels, wet = depression_units(bed, filled, ocean)
        st = unit_stats(bed, filled, labels)
        keep = classify(st, bed, spacing, depth_min_m, area_min_m2)
        failing = np.flatnonzero(~keep)
        passes.append(dict(pass_index=k, depressions=int(keep.size), failing=int(failing.size), kept=int(keep.sum())))
        if log:
            log(passes[-1])
        if failing.size == 0:
            break
        bed, cut = breach(bed, flow['receiver'], st['pit'][failing], ocean)
        passes[-1]['cells_lowered'] = int(cut)
        if cut == 0:
            break
    flow = router(bed, ocean, spacing, area_mode='mfd')
    filled = flow['filled_m']
    labels, wet = depression_units(bed, filled, ocean)
    st = unit_stats(bed, filled, labels)
    keep = classify(st, bed, spacing, depth_min_m, area_min_m2)
    # contiguous ids 1..K for kept lakes only
    remap = np.zeros(keep.size + 1, np.int64)
    remap[1:][keep] = np.arange(1, int(keep.sum()) + 1)
    lake_id = remap[labels]
    lake_wet = lake_id > 0
    return dict(bed=bed, filled=filled, flow=flow, lake_id=lake_id.astype(np.int32), lake_wet=lake_wet,
                passes=passes, unresolved_depression_cells=int((wet & ~lake_wet).sum()),
                unresolved_depressions=int((~keep).sum()), cells_lowered=int((bed != original).sum()),
                depth_min_m=depth_min_m, area_min_m2=area_min_m2)

# erosion diagnostics; not the production world-water solver.
def evolve(initial,ocean,uplift,spacing,steps=12,dt_years=100000,k=2e-6,diffusivity=.03,progress=None,area_mode='d8'):
    h = initial.astype(float).copy()
    for step in range(steps):
        flow = route(h,ocean,spacing,area_mode)
        order,parent = flow['order'],flow['parent']
        active = ~ocean.ravel()[order] & ~flow['closed_mask'].ravel()[order] & (parent != np.arange(h.size))
        length = np.maximum(flow['distance_m'][order],spacing)
        coefficient = k*np.sqrt(flow['area_m2'].ravel()[order])*dt_years/length
        coefficient *= active
        rhs = h.ravel()[order]+uplift.ravel()[order]*dt_years*(~ocean.ravel()[order])
        # Rivers terminate at sea surface, never erode toward the abyssal bed.
        water = flow['closed_mask'].ravel()[order]
        preserved = rhs[water].copy()
        rhs[water] = flow['filled_m'].ravel()[order][water]
        rhs[ocean.ravel()[order]] = 0
        diagonal = 1+coefficient
        matrix = sparse.diags(diagonal,format='csr')-sparse.diags(coefficient,format='csr')@flow['transfer']
        solved = spsolve_triangular(matrix,rhs,lower=True)
        solved[water] = preserved
        h.ravel()[order] = solved
        # No sediment removal by sink filling: closed depressions remain stored beds.
        alpha = diffusivity*dt_years/(spacing*spacing)
        substeps = max(1,int(np.ceil(alpha/.2)))
        for _ in range(substeps):
            lap = ndimage.laplace(h,mode='nearest')
            h[~ocean] += (alpha/substeps)*lap[~ocean]
        h[ocean] = initial[ocean]
        if progress:
            progress(step+1,h)
    return h,route(h,ocean,spacing,area_mode)

# morphology diagnostics; not the production world-water solver.
PURPOSES = ('v2-warp-x-96km','v2-warp-z-96km','v2-warp-x-32km','v2-warp-z-32km') + tuple(f'v2-relief-{km}km' for km in (64,32,16,8,4,2))

PARAMETERS = dict(skeleton_smoothing_sigma_m=14000,uplift_smoothing_sigma_m=16000,warp_wavelengths_m=[96000,32000],warp_amplitudes_m=[22000,6500],relief_wavelengths_m=[64000,32000,16000,8000,4000,2000],mountain_amplitudes_m=[700,550,450,320,200,100],plain_amplitudes_m=[120,85,55,32,18,9],coastal_fade_m=16000)

def initial_surface(base,uplift,thickness,ocean,first,spacing,seed=20260903):
    shape=base.shape
    seeds={purpose:subseed(seed,purpose) for purpose in PURPOSES}
    dx=np.zeros(shape);dz=np.zeros(shape)
    for km,amplitude in ((96,22000),(32,6500)):
        dx += amplitude*spatial_noise(shape,first,spacing,seeds[f'v2-warp-x-{km}km'],km*1000)
        dz += amplitude*spatial_noise(shape,first,spacing,seeds[f'v2-warp-z-{km}km'],km*1000)
    distance=ndimage.distance_transform_edt(~ocean,sampling=spacing)
    fade=np.clip(distance/16000,0,1)
    fade=fade*fade*(3-2*fade)
    z,x=np.indices(shape,dtype=float)
    coords=[z+dz*fade/spacing,x+dx*fade/spacing]
    def warped(a):
        return ndimage.map_coordinates(a,coords,order=3,mode='nearest')
    smooth=ndimage.gaussian_filter(base,PARAMETERS['skeleton_smoothing_sigma_m']/spacing,mode='nearest')
    curved=warped(smooth)
    # Coastal heights retain their zero contour; warped morphology is inland only.
    surface=base*(1-fade)+curved*fade
    broad=ndimage.gaussian_filter(uplift,16000/spacing,mode='nearest')
    belt=np.maximum(warped(broad),0)
    mountain=np.clip((curved-1000)/3500,0,1)
    mountain=np.maximum(mountain,np.clip(belt/.5,0,1))
    # Thickness can preserve broad plateaux, but does not force peak-filled interiors.
    local_relief=ndimage.maximum_filter(smooth,size=max(3,int(40000/spacing)))-ndimage.minimum_filter(smooth,size=max(3,int(40000/spacing)))
    mountain*=np.clip(local_relief/1200,.2,1)
    detail=np.zeros(shape)
    for km,ma,pa in zip((64,32,16,8,4,2),PARAMETERS['mountain_amplitudes_m'],PARAMETERS['plain_amplitudes_m']):
        noise=spatial_noise(shape,first,spacing,seeds[f'v2-relief-{km}km'],km*1000)
        detail += warped(noise)*(pa+(ma-pa)*mountain)
    # Always preserve known marine beds. Avoid generating negative coastal land
    # during this declared uplift stage; genuinely negative inland basins survive.
    result=surface+fade*(detail+belt*1900)
    positive=(base>=0)&~ocean
    result[positive]=np.maximum(result[positive],np.minimum(base[positive],2))
    result[ocean]=base[ocean]
    return result,belt*.0004,seeds,dict(PARAMETERS)

# tectonic_uplift diagnostics; not the production world-water solver.
def boundary_fields(plate, velocities, spacing, width_m=24000):
    convergence = np.zeros(plate.shape)
    divergence = np.zeros(plate.shape)
    transform = np.zeros(plate.shape)
    for axis in (0,1):
        a = [slice(None),slice(None)]; b = list(a)
        a[axis] = slice(None,-1); b[axis] = slice(1,None)
        a,b = tuple(a),tuple(b)
        pa,pb = plate[a],plate[b]
        dv = velocities[pb]-velocities[pa]
        component = 1 if axis == 0 else 0
        normal = -dv[...,component]
        changed = pa != pb
        for target, strength in ((convergence,np.maximum(normal,0)),(divergence,np.maximum(-normal,0)),(transform,np.abs(dv[...,1-component]))):
            strength = strength*changed
            target[a] = np.maximum(target[a],strength)
            target[b] = np.maximum(target[b],strength)
    if np.any(convergence):
        distance, indices = ndimage.distance_transform_edt(convergence == 0, sampling=spacing, return_indices=True)
        belt = convergence[tuple(indices)] / 4000 * np.exp(-.5*(distance/width_m)**2)
    else:
        belt = np.zeros(plate.shape)
    return belt, dict(convergence=convergence, divergence=divergence, transform=transform)

def uplift_field(plate, velocities, thickness, continental, spacing):
    belt, classes = boundary_fields(plate,velocities,spacing)
    # Thickness modulates convergent belts, but cannot turn rifts/transforms into mountains.
    strength = np.clip((thickness-7000)/35000,.15,1.8)
    return belt*strength*np.clip(continental*2,0,1), classes

# Raster diagnostic vectors.
def lake_vectors(wet,filled,first,spacing):
    labels,n=ndimage.label(wet,structure=ndimage.generate_binary_structure(2,1))
    lakes=[]
    for label,bounds in enumerate(ndimage.find_objects(labels),1):
        if bounds is None:continue
        mask=labels[bounds]==label
        rings=_rings(mask)
        def signed_area(r):
            return sum(a[0]*b[1]-b[0]*a[1] for a,b in zip(r,r[1:]))/2
        outer=[r for r in rings if signed_area(r)>0]
        holes=[r for r in rings if signed_area(r)<0]
        start_id=int(np.flatnonzero(mask)[0]);row,col=divmod(start_id,mask.shape[1])
        def coordinates(r):
            return [[float(first[0]+(x+bounds[1].start-.5)*spacing),
                     float(first[1]+(z+bounds[0].start-.5)*spacing)] for x,z in r]
        surfaces=filled[bounds][mask]
        for k,r in enumerate(outer):
            stable=hashlib.sha256(f'{first}:{spacing}:{bounds[0].start+row}:{bounds[1].start+col}:{k}'.encode()).hexdigest()[:20]
            lakes.append(dict(id='lake-'+stable,ring_xz_m=coordinates(r),holes_xz_m=[coordinates(h) for h in holes],
                surface_m=float(surfaces.max()),surface_range_m=[float(surfaces.min()),float(surfaces.max())],
                area_m2=int(mask.sum())*spacing**2,
                meaning='potential priority-flood inundation, not permanent water or balanced lake'))
    return sorted(lakes,key=lambda v:v['id'])

def standard_rivers(lines,ocean,closed,wet,first,spacing):
    nz,nx=ocean.shape;result=[]
    for line in lines:
        x,z=line['coordinates_xz_m'][-1]
        ix=int(round((x-first[0])/spacing));iz=int(round((z-first[1])/spacing))
        outlet='ocean' if ocean[iz,ix] else 'edge' if ix in (0,nx-1) or iz in (0,nz-1) else 'lake' if wet[iz,ix] else 'closed'
        result.append(dict(id=line['id'],points_xz_m=line['coordinates_xz_m'],downstream_id=line['downstream_id'],
            upstream_ids=line['upstream_ids'],drainage_area_m2=line['outlet_area_km2']*1e6,
            head_drainage_area_m2=line['head_area_km2']*1e6,outlet=outlet))
    by_id={v['id']:v for v in result}
    for item in result:
        current=item;seen=set()
        while current['downstream_id'] is not None:
            if current['id'] in seen:raise ValueError('cyclic river')
            seen.add(current['id']);current=by_id[current['downstream_id']]
        item['outlet']=current['outlet']
    return result


import time
from terrain_pipeline.world_relief_source import load_source, sample, subseed, spatial_noise

def compute_pilot(source, spacing=1000, steps=12, variant='v1'):
    start=time.perf_counter()
    fields,source_manifest=load_source(source)
    config=source_manifest['config']; native=config['cell_size_m']
    if spacing not in (1000,4000):
        raise ValueError('Pilot spacing must be 1000 or 4000 m')
    shape=tuple(int(n*native/spacing) for n in config['shape'])
    first=(config['origin_x_m']+spacing/2,config['origin_z_m']+spacing/2)
    before=sample(fields['elevation_m'],shape,native,spacing)
    cf=sample(fields['continental_fraction'],shape,native,spacing)
    thick=sample(fields['crust_thickness_m'],shape,native,spacing)
    belt,_=uplift_field(fields['plate_id'],fields['velocities_m_per_step'],fields['crust_thickness_m'],fields['continental_fraction'],native)
    uplift=sample(belt,shape,native,spacing)
    # Bilinear zero contour is continuous. Only four-neighbor connected negative
    # elevations attached to the domain rim are ocean; fractional crust modulates
    # generated detail, never overrides the sea-level/elevation contract.
    ocean=ocean_mask(before)
    base=before.copy()
    land=~ocean
    seeds={purpose:subseed(20260903,purpose) for purpose in ('relief-24km','relief-8km','relief-3km')}
    detail=np.zeros(shape)
    for purpose,wavelength,amplitude in (('relief-24km',24000,85),('relief-8km',8000,38),('relief-3km',3000,12)):
        detail += amplitude*spatial_noise(shape,first,spacing,seeds[purpose],wavelength)
    # Ruggedness seeds drainage divides; crust and convergence set its amplitude.
    rugged=np.clip((thick-20000)/35000,.1,1.5)
    initial=base+land*(uplift*2200+detail*rugged*np.clip((cf-.5)*5,0,1))
    rate=uplift*.0005
    morphology_parameters=None
    if variant == 'v2':
        from terrain_pipeline.finite_terrain_diagnostics import initial_surface
        initial,rate,seeds,morphology_parameters=initial_surface(base,uplift,thick,ocean,first,spacing)
    elif variant != 'v1':
        raise ValueError('Unknown morphology variant')
    print(f'Initial surface {shape}; seed 20260903; {variant}',flush=True)
    def progress(i,h):
        print(f'Erosion {i}/{steps}: {time.perf_counter()-start:.1f}s; max {h.max():.1f}m',flush=True)
    h,flow=evolve(initial,ocean,rate,spacing,steps=steps,k=1.2e-6 if variant=='v2' else 2e-6,diffusivity=1.2 if variant=='v2' else .03,progress=progress,area_mode='mfd' if variant=='v2' else 'd8')
    h=h.astype(np.float32)
    ocean=ocean_mask(h)
    # Final routing is calculated from the exact exported float32 bed.
    from terrain_pipeline.finite_terrain_diagnostics import route
    flow=route(h.astype(float),ocean,spacing,'mfd' if variant=='v2' else 'd8')
    closed=flow['closed_mask'] | ((h<0)&~ocean)
    zz,xx=np.meshgrid((np.arange(shape[0])+.5)*spacing/native-.5,(np.arange(shape[1])+.5)*spacing/native-.5,indexing='ij')
    source_ocean=ndimage.map_coordinates(fields['ocean_connected'].astype(np.uint8),[zz,xx],order=0,mode='nearest').astype(bool)
    edge_structure=ndimage.generate_binary_structure(2,1)
    source_coast=source_ocean ^ ndimage.binary_erosion(source_ocean,structure=edge_structure,border_value=1)
    final_coast=ocean ^ ndimage.binary_erosion(ocean,structure=edge_structure,border_value=1)
    distances=ndimage.distance_transform_edt(~source_coast,sampling=spacing)[final_coast]/1000
    offshore=ndimage.distance_transform_edt(~ocean,sampling=spacing)/1000
    shore_land=ndimage.binary_dilation(ocean,structure=edge_structure)&~ocean
    assert not np.any(h[shore_land]<0)
    assert np.all(closed[(h<0)&~ocean])
    coast_stats=dict(source_land_area_km2=float((~source_ocean).sum()*spacing**2/1e6),final_land_area_km2=float((~ocean).sum()*spacing**2/1e6),land_area_change_percent=float(((~ocean).sum()/(~source_ocean).sum()-1)*100),coast_distance_to_source_km_quantiles=dict(zip(('p50','p90','p99'),np.percentile(distances,[50,90,99]).tolist())),negative_adjacent_land_fraction=0.,land_elevation_medians_by_coast_distance_km={str(d):float(np.median(h[(~ocean)&(offshore>=d)&(offshore<d+2)])) for d in (1,3,10,30,60) if np.any((~ocean)&(offshore>=d)&(offshore<d+2))})
    arrays=dict(elevation_m=h,ocean_mask=ocean,inland_depression_mask=closed,lake_surface_m=flow['filled_m'].astype(np.float32),receiver=flow['receiver'].reshape(shape),drainage_area_m2=flow['area_m2'].astype(np.float32),initial_elevation_m=initial.astype(np.float32),uplift_m_per_year=rate.astype(np.float32))
    return dict(fields=fields, source_manifest=source_manifest, config=config, native=native, shape=shape, first=first, before=before, seeds=seeds, morphology_parameters=morphology_parameters, h=h, ocean=ocean, flow=flow, coast_stats=coast_stats, arrays=arrays)

