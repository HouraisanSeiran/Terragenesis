"""Vector ridge network for the world skeleton v3 (``dream-world-skeleton-3``, CPU only).

The mountain structure is fixed in the skeleton layer (docs/terrain-generation-rules.md section 6, last rule):

1. Main ridges follow convergent plate boundaries (``mountains.boundary_convergence``). Each connected boundary cloud is
   reduced to its graph diameter path (plus residual arms); the staircase cell path only gives the trend. The ridge line
   itself is a fractal polyline: irregularly spaced control points (40-110 km, scaled with the world size) with
   perpendicular jitter, then midpoint displacement down to the vertex spacing. Width and crest height vary along strike
   (1-D value noise), runs are broken by random gaps and by straits, a few points per run are lowered into passes.
2. Branches (level 2) leave the main ridge at 38-72 degrees, mostly on the landward side, as correlated random walks with
   midpoint displacement; level-3 spurs leave the branches the same way. Length, width and height shrink per level.
3. ``rasterize`` turns the network into a relief shape: max-union of per-segment tent profiles ``(1 - d/w)**1.5``
   (asymmetric: wide landward flank, steep seaward flank; d measured on domain-warped coordinates so the flanks are
   ragged), multiplied by a ridged multifractal (Musgrave) crest field. No Gaussian cross-section, no Gaussian blur.

All randomness is ``derive_subseed(world_seed, 'ridge-net/<purpose>')``; per-line generators are
``default_rng([subseed, chain_index])``. Noise is coordinate-addressed (fast_relief.noise_xz).
"""
from __future__ import annotations

import hashlib
import math

import numpy as np
from scipy import ndimage, sparse
from scipy.sparse import csgraph

from terrain_pipeline.world_config import derive_subseed

ALGORITHM = 'dream-ridge-network-1'
SEED_PURPOSES = ('ridge-net/main-shape', 'ridge-net/along-strike', 'ridge-net/breaks', 'ridge-net/passes',
                 'ridge-net/branches', 'ridge-net/warp', 'ridge-net/ridged', 'ridge-net/lowland')
ARRAY_NAMES = ('vertex_xz_m', 'vertex_width_wide_m', 'vertex_width_steep_m', 'vertex_amp', 'vertex_side',
               'line_offsets', 'line_level', 'line_parent', 'line_chain', 'pass_xz_m', 'pass_depth', 'pass_line')
# v4 (dream-ridge-network-2, orogen belts): per-line belt index + belt centre lines with half widths, floor and plateau weight
ARRAY_NAMES_V4 = ('line_belt', 'belt_offsets', 'belt_class', 'belt_chain', 'belt_xz_m', 'belt_half_width_m', 'belt_side',
                  'belt_floor_m', 'belt_plateau', 'gap_xz_m', 'gap_tangent', 'gap_half_m', 'gap_belt_half_m', 'gap_depth', 'gap_belt')

DEFAULTS = dict(
    ref_size_km=1600.0,
    main_half_width_wide_km=40.0, main_half_width_steep_km=17.0, landward_offset_km=8.0,
    control_spacing_km=(40.0, 110.0), control_jitter=0.20, mpd_rough=0.17, vertex_spacing_km=2.0,
    min_main_cells=6, residual_cells=5, max_arms=3,
    along_wavelengths_km=(150.0, 55.0), width_var=0.6, amp_var=0.5,
    gap_mean_km=420.0, gap_len_km=(14.0, 36.0), min_run_km=24.0, end_taper_km=30.0,
    pass_spacing_km=260.0, pass_depth=(0.5, 0.8), pass_half_km=(7.0, 15.0),
    branch_spacing_km=(26.0, 60.0), branch_angle_deg=(38.0, 72.0), branch_len_km=(50.0, 150.0), branch_landward=0.72,
    branch_width=(0.42, 0.62), branch_amp=(0.55, 0.8), branch_step_km=3.0, branch_turn_deg=10.0, branch_rough=0.12,
    sub_spacing_km=(12.0, 28.0), sub_len_frac=(0.28, 0.55),
    tip_width=0.3, tip_amp=0.12,
    profile_exp=1.5, warp_amp_km=7.0, warp_wavelengths_km=(46.0, 17.0),
    ridged_wavelengths_km=(56.0, 28.0, 14.0, 7.0), ridged_gain=2.0, ridged_offset=1.0, ridged_h=0.85,
    crest_floor=0.35, crest_gain=0.9,
)


def seeds_for(world_seed):
    return {k: derive_subseed(world_seed, k) for k in SEED_PURPOSES}


def _fr():
    from terrain_pipeline import world_terrain as fr
    return fr


def _smoothstep(x):
    x = np.clip(x, 0.0, 1.0)
    return x * x * (3.0 - 2.0 * x)


def _pdist(d, n):
    return (d + n / 2) % n - n / 2


# ------------------------------------------------------------------ main ridge traces from the boundary cloud
def _graph(cells, shape, *, periodic_z=True):
    nz, nx = shape
    idx = -np.ones(shape, np.int64)
    idx[cells[:, 0], cells[:, 1]] = np.arange(len(cells))
    rows, cols, w = [], [], []
    for dz in (-1, 0, 1):
        for dx in (-1, 0, 1):
            if dz == 0 and dx == 0:
                continue
            z = cells[:, 0] + dz
            nb = idx[z % nz, (cells[:, 1] + dx) % nx]
            ok = nb >= 0
            if not periodic_z:
                ok &= (z >= 0) & (z < nz)
            rows.append(np.flatnonzero(ok)); cols.append(nb[ok]); w.append(np.full(int(ok.sum()), math.hypot(dz, dx)))
    n = len(cells)
    return sparse.csr_matrix((np.concatenate(w), (np.concatenate(rows), np.concatenate(cols))), shape=(n, n))


def _diameter(sub):
    d0 = csgraph.dijkstra(sub, indices=0)
    a = int(np.argmax(np.where(np.isfinite(d0), d0, -1)))
    d1, pred = csgraph.dijkstra(sub, indices=a, return_predecessors=True)
    b = int(np.argmax(np.where(np.isfinite(d1), d1, -1)))
    path = [b]
    while path[-1] != a:
        path.append(int(pred[path[-1]]))
    return np.array(path[::-1])


def trace_paths(sel, p, *, periodic_z=True):
    """Ordered cell paths (k, 2) [z, x] through every boundary cloud (diameter path + up to max_arms residual arms)."""
    cells = np.argwhere(sel)
    if not len(cells):
        return []
    g = _graph(cells, sel.shape, periodic_z=periodic_z)
    out = []

    def handle(nodes, depth):
        sub = g[nodes][:, nodes]
        ncomp, lab = csgraph.connected_components(sub, directed=False)
        for c in range(ncomp):
            comp = nodes[lab == c]
            if len(comp) < int(p['min_main_cells']):
                continue
            cs = g[comp][:, comp]
            path = _diameter(cs)
            out.append(cells[comp[path]])
            if depth >= int(p['max_arms']):
                continue
            dist = csgraph.dijkstra(cs, indices=path, min_only=True, limit=float(p['residual_cells']) + 0.5)
            rest = comp[~np.isfinite(dist)]
            if len(rest) >= int(p['min_main_cells']):
                handle(rest, depth + 1)

    handle(np.arange(len(cells)), 0)
    return out


def _unwrap_cells(path, shape, cell, origin):
    nz, nx = shape
    z = np.concatenate([[path[0, 0]], path[0, 0] + np.cumsum(_pdist(np.diff(path[:, 0]), nz))])
    x = np.concatenate([[path[0, 1]], path[0, 1] + np.cumsum(_pdist(np.diff(path[:, 1]), nx))])
    return np.stack([origin[0] + (x + 0.5) * cell, origin[1] + (z + 0.5) * cell], 1)


def _arclength(pts):
    seg = np.hypot(*np.diff(pts, axis=0).T)
    return np.concatenate([[0.0], np.cumsum(seg)])


def _resample(pts, step):
    s = _arclength(pts)
    if s[-1] <= 0:
        return pts[:1]
    n = max(2, int(math.ceil(s[-1] / step)) + 1)
    t = np.linspace(0, s[-1], n)
    return np.stack([np.interp(t, s, pts[:, 0]), np.interp(t, s, pts[:, 1])], 1)


def _normals(pts):
    t = np.gradient(pts, axis=0)
    t /= np.maximum(np.hypot(t[:, 0], t[:, 1]), 1e-9)[:, None]
    return t, np.stack([-t[:, 1], t[:, 0]], 1)     # tangent, left normal


def _strike_normals(pts, arc_m, span_m):
    """Normal of the regional axis over a metric window, not each digitized vertex."""
    forward = np.stack([np.interp(arc_m + span_m, arc_m, pts[:, k]) for k in (0, 1)], axis=1)
    backward = np.stack([np.interp(arc_m - span_m, arc_m, pts[:, k]) for k in (0, 1)], axis=1)
    d = forward - backward
    return np.stack([-d[:, 1], d[:, 0]], axis=1) / np.maximum(np.hypot(*d.T), 1e-9)[:, None]


def _mpd(pts, rng, rough, max_seg, *, adaptive=False):
    """Midpoint displacement: every segment is halved with a perpendicular offset N(0, rough * length) until <= max_seg."""
    pts = np.asarray(pts, np.float64)
    for _ in range(24):
        d = np.diff(pts, axis=0)
        length = np.hypot(d[:, 0], d[:, 1])
        split = length > max_seg
        if not split.any():
            break
        if adaptive:
            i = np.flatnonzero(split)
            seg = d[i]
            lens = length[i]
            nrm = np.stack([-seg[:, 1], seg[:, 0]], 1) / lens[:, None]
            mid = 0.5 * (pts[i] + pts[i + 1]) + nrm * (rng.standard_normal(len(i)) * rough * lens)[:, None]
            # Leave already resolved segments alone so a long input segment does not overrefine the whole range.
            where = np.arange(len(pts)) + np.r_[0, np.cumsum(split)]
            out = np.empty((len(pts) + len(i), 2))
            out[where] = pts
            out[where[i] + 1] = mid
        else:
            nrm = np.stack([-d[:, 1], d[:, 0]], 1) / np.maximum(length, 1e-9)[:, None]
            mid = 0.5 * (pts[:-1] + pts[1:]) + nrm * (rng.standard_normal(len(length)) * rough * length)[:, None]
            out = np.empty((len(pts) + len(mid), 2))
            out[0::2] = pts
            out[1::2] = mid
        pts = out
    return pts


class _Field:
    """Nearest-cell lookup of a skeleton field at metric coordinates."""

    def __init__(self, a, cell, origin, *, periodic_z=True):
        self.a, self.cell, self.origin = a, cell, origin
        self.periodic_z = periodic_z

    def __call__(self, x, z):
        nz, nx = self.a.shape
        ix = np.floor((np.asarray(x) - self.origin[0]) / self.cell).astype(np.int64) % nx
        iz = np.floor((np.asarray(z) - self.origin[1]) / self.cell).astype(np.int64)
        if self.periodic_z:
            return self.a[iz % nz, ix]
        ok = (iz >= 0) & (iz < nz)
        return np.where(ok, self.a[np.clip(iz, 0, nz - 1), ix], 0)


def _noise1(s, seed, wavelengths):
    fr = _fr()
    s = np.asarray(s, np.float64)
    return fr.fbm_xz(s, np.full_like(s, 7919.0), seed, wavelengths, (0.65, 0.35))


# ------------------------------------------------------------------ network construction
def build_network(plate_id, velocities, land, *, cell_m, origin_xz_m, world_seed, params=None):
    """Return (net, meta). net: dict of arrays (ARRAY_NAMES) in unwrapped metric coordinates (domain is periodic)."""
    p = dict(DEFAULTS); p.update(params or {})
    seeds = seeds_for(world_seed)
    nz, nx = land.shape
    extent_km = max(nz, nx) * cell_m / 1000.0
    sc = math.sqrt(extent_km / float(p['ref_size_km']))
    km = 1000.0 * sc                       # scaled kilometre for widths / lengths / spacings
    vs = float(p['vertex_spacing_km']) * 1000.0
    conv = boundary_convergence(plate_id, velocities)
    strength = conv['strength']
    local_land = ndimage.uniform_filter(land.astype(np.float64), size=7, mode='wrap')
    sel = (strength > 0) & (local_land > 0.05)
    land_at = _Field(land, cell_m, origin_xz_m)
    str_at = _Field(ndimage.maximum_filter(strength, size=5, mode='wrap'), cell_m, origin_xz_m)
    paths = trace_paths(sel, p)
    lines = []          # dict(xz, ww, ws, amp, side, level, parent, chain)
    passes = []
    rng_shape = seeds['ridge-net/main-shape']
    stats = dict(boundary_paths=len(paths), main_runs=0, gaps=0, strait_breaks=0, passes=0, branches=0, spurs=0,
                 dropped_short=0)
    W_wide, W_steep = float(p['main_half_width_wide_km']) * km, float(p['main_half_width_steep_km']) * km
    for chain, path in enumerate(paths):
        rng = np.random.default_rng([rng_shape, chain])
        pts = _unwrap_cells(path, (nz, nx), cell_m, origin_xz_m)
        pts = _resample(pts, cell_m)
        if len(pts) >= 5:                   # remove the cell staircase (vector smoothing of the trend line only)
            pts = np.stack([ndimage.uniform_filter1d(pts[:, k], 5, mode='nearest') for k in (0, 1)], 1)
        _, nrm = _normals(pts)
        probe = W_wide
        lp = sum(land_at(pts[:, 0] + nrm[:, 0] * probe * f, pts[:, 1] + nrm[:, 1] * probe * f).astype(float) for f in (.5, 1, 1.5))
        lm = sum(land_at(pts[:, 0] - nrm[:, 0] * probe * f, pts[:, 1] - nrm[:, 1] * probe * f).astype(float) for f in (.5, 1, 1.5))
        side = np.sign(ndimage.uniform_filter1d(lp - lm, min(len(pts), 15), mode='nearest'))
        side[side == 0] = 1.0
        pts = pts + nrm * (side * float(p['landward_offset_km']) * km)[:, None]
        # fractal polyline: irregular control points + perpendicular jitter + midpoint displacement
        s = _arclength(pts)
        lo, hi = (v * km for v in p['control_spacing_km'])
        cs = [0.0]
        while cs[-1] + lo < s[-1]:
            cs.append(cs[-1] + rng.uniform(lo, hi))
        if s[-1] - cs[-1] < 0.4 * lo and len(cs) > 1:
            cs[-1] = s[-1]
        else:
            cs.append(s[-1])
        cs = np.array(cs)
        ctrl = np.stack([np.interp(cs, s, pts[:, 0]), np.interp(cs, s, pts[:, 1])], 1)
        if len(ctrl) > 2:
            _, cn = _normals(ctrl)
            spacing = np.gradient(cs)
            ctrl[1:-1] += cn[1:-1] * (rng.standard_normal(len(ctrl) - 2) * float(p['control_jitter']) * spacing[1:-1])[:, None]
        poly = _mpd(ctrl, rng, float(p['mpd_rough']), vs)
        sv = _arclength(poly)
        side_v = np.sign(np.interp(sv / max(sv[-1], 1.0) * s[-1], s, side))
        side_v[side_v == 0] = 1.0
        n1 = _noise1(sv + chain * 1.7e7, seeds['ridge-net/along-strike'], [v * km for v in p['along_wavelengths_km']])
        n2 = _noise1(sv + chain * 1.7e7 + 5.3e6, seeds['ridge-net/along-strike'], [v * km for v in p['along_wavelengths_km']])
        wf = np.clip(1 + float(p['width_var']) * n1 * 1.8, 0.4, 1.75)
        st = str_at(poly[:, 0], poly[:, 1])
        amp = (0.6 + 0.4 * st) * np.clip(1 + float(p['amp_var']) * n2 * 1.8, 0.4, 1.5)
        ww, ws = W_wide * wf, W_steep * wf ** 0.7
        # breaks: random gaps + straits (vertices over the sea)
        rb = np.random.default_rng([seeds['ridge-net/breaks'], chain])
        keep = land_at(poly[:, 0], poly[:, 1]).astype(bool)
        stats['strait_breaks'] += int(np.sum(np.diff(keep.astype(int)) == -1))
        g0 = rb.uniform(0.3, 1.0) * float(p['gap_mean_km']) * km
        while g0 < sv[-1] - 40 * km:
            gl = rb.uniform(*p['gap_len_km']) * km
            keep &= ~((sv >= g0) & (sv < g0 + gl))
            stats['gaps'] += 1
            g0 += gl + rb.exponential(float(p['gap_mean_km']) * km)
        runs = _runs(keep)
        for r0, r1 in runs:
            seg = slice(r0, r1)
            if sv[r1 - 1] - sv[r0] < float(p['min_run_km']) * km:
                stats['dropped_short'] += 1
                continue
            line = dict(xz=poly[seg].copy(), ww=ww[seg].copy(), ws=ws[seg].copy(), amp=amp[seg].copy(), side=side_v[seg].copy(),
                        level=1, parent=-1, chain=chain)
            _taper(line, float(p['end_taper_km']) * km)
            lines.append(line)
            stats['main_runs'] += 1
    # passes on main runs
    for li, line in enumerate(list(lines)):
        rp = np.random.default_rng([seeds['ridge-net/passes'], li])
        sv = _arclength(line['xz'])
        total = sv[-1]
        count = int(total // (float(p['pass_spacing_km']) * km)) + int(total > 0.5 * float(p['pass_spacing_km']) * km and rp.random() < 0.6)
        for k in range(count):
            f = (k + rp.uniform(0.25, 0.75)) / max(count, 1)
            s0 = f * total
            hw = rp.uniform(*p['pass_half_km']) * km
            depth = rp.uniform(*p['pass_depth'])
            bump = 0.5 * (1 + np.cos(np.pi * np.clip(np.abs(sv - s0) / hw, 0, 1)))
            line['amp'] = line['amp'] * (1 - depth * bump)
            i = int(np.argmin(np.abs(sv - s0)))
            passes.append((float(line['xz'][i, 0]), float(line['xz'][i, 1]), float(depth), li, float(s0)))
            stats['passes'] += 1
    # branches (level 2) and spurs (level 3)
    mains = len(lines)
    for li in range(mains):
        new = _grow(lines[li], li, seeds['ridge-net/branches'], p, km, vs, land_at, passes, level=2,
                    spacing=p['branch_spacing_km'], length=lambda r, L: r.uniform(*p['branch_len_km']) * km)
        stats['branches'] += len(new)
        for b in new:
            bi = len(lines)
            lines.append(b)
            L2 = _arclength(b['xz'])[-1]
            subs = _grow(b, bi, seeds['ridge-net/branches'] ^ 0x5bd1e995, p, km, vs, land_at, [], level=3,
                         spacing=p['sub_spacing_km'], length=lambda r, L, L2=L2: r.uniform(*p['sub_len_frac']) * L2)
            stats['spurs'] += len(subs)
            lines.extend(subs)
    net = _pack(lines, passes)
    meta = dict(algorithm=ALGORITHM, params={k: (list(v) if isinstance(v, tuple) else v) for k, v in p.items()},
                size_scale=sc, subseeds={k: str(v) for k, v in seeds.items()}, statistics=stats,
                boundary_cells=conv['cells'], plate_pairs=conv['pairs'],
                lines=int(len(net['line_level'])), vertices=int(len(net['vertex_amp'])),
                lines_by_level={str(l): int((net['line_level'] == l).sum()) for l in (1, 2, 3)},
                length_km_by_level={str(l): float(_level_length(net, l) / 1000.0) for l in (1, 2, 3)},
                identity=network_identity(net))
    return net, meta


def _runs(mask):
    m = np.concatenate([[0], mask.astype(np.int8), [0]])
    d = np.diff(m)
    return list(zip(np.flatnonzero(d == 1), np.flatnonzero(d == -1)))


def _taper(line, taper):
    sv = _arclength(line['xz'])
    de = np.minimum(sv, sv[-1] - sv)
    f = _smoothstep(de / max(taper, 1.0))
    line['amp'] = line['amp'] * (0.12 + 0.88 * f)
    line['ww'] = line['ww'] * (0.5 + 0.5 * f)
    line['ws'] = line['ws'] * (0.5 + 0.5 * f)


def _grow(parent, pi, seed, p, km, vs, land_at, passes, *, level, spacing, length):
    """Side ridges leaving `parent` at an angle; correlated random walk + midpoint displacement; stop at the coast."""
    rng = np.random.default_rng([seed, pi])
    xz = parent['xz']
    sv = _arclength(xz)
    tan, nrm = _normals(xz)
    out = []
    lo, hi = (v * km for v in spacing)
    s0 = rng.uniform(0.4, 1.0) * lo
    near_pass = [q[4] for q in passes if q[3] == pi]
    step = float(p['branch_step_km']) * km
    turn = math.radians(float(p['branch_turn_deg']))
    while s0 < sv[-1] - 0.3 * lo:
        i = int(np.argmin(np.abs(sv - s0)))
        if any(abs(s0 - q) < 20 * km for q in near_pass) or parent['amp'][i] < 0.2:
            s0 += rng.uniform(lo, hi)
            continue
        landward = rng.random() < float(p['branch_landward'])
        side = parent.get('bside', parent['side'])[i] * (1 if landward else -1)
        ang = math.radians(rng.uniform(*p['branch_angle_deg'])) * side
        fwd = 1.0 if rng.random() < 0.5 else -1.0
        hx, hz = tan[i] * fwd
        head = math.atan2(hz, hx) + ang * fwd
        L = length(rng, sv[-1])
        if 'branch_reach_scale' in parent:
            L *= parent['branch_reach_scale'][i]
        n = max(2, int(L / step))
        pts = [xz[i].copy()]
        for _ in range(n):
            head += rng.normal(0, turn)
            q = pts[-1] + step * np.array([math.cos(head), math.sin(head)])
            if not bool(land_at(q[0], q[1])):
                break
            pts.append(q)
        if len(pts) >= 3:
            poly = _mpd(np.array(pts), rng, float(p['branch_rough']), vs,
                        adaptive=p.get('orogen_style') in GAME_OROGEN_STYLES)
            t = _arclength(poly)
            t = t / max(t[-1], 1.0)
            wf = rng.uniform(*p['branch_width']) * parent['ww'][i]
            af = rng.uniform(*p['branch_amp']) * parent['amp'][i]
            wcurve = 1 - (1 - float(p['tip_width'])) * t ** 0.8
            acurve = 1 - (1 - float(p['tip_amp'])) * t ** 0.9
            ratio = rng.uniform(0.65, 0.95)
            out.append(dict(xz=poly, ww=wf * wcurve, ws=wf * ratio * wcurve, amp=af * acurve,
                            side=np.full(len(poly), 1.0 if rng.random() < 0.5 else -1.0),
                            level=level, parent=pi, chain=parent['chain']))
        s0 += rng.uniform(lo, hi)
    return out


def _pack(lines, passes):
    offs = np.cumsum([0] + [len(l['xz']) for l in lines]).astype(np.int64)
    cat = lambda k, dt: (np.concatenate([np.asarray(l[k], np.float64) for l in lines]).astype(dt) if lines
                         else np.zeros((0, 2) if k == 'xz' else 0, dt))
    return dict(
        vertex_xz_m=cat('xz', np.float64).reshape(-1, 2), vertex_width_wide_m=cat('ww', np.float32),
        vertex_width_steep_m=cat('ws', np.float32), vertex_amp=cat('amp', np.float32), vertex_side=cat('side', np.int8),
        line_offsets=offs, line_level=np.array([l['level'] for l in lines], np.int8),
        line_parent=np.array([l['parent'] for l in lines], np.int32), line_chain=np.array([l['chain'] for l in lines], np.int32),
        pass_xz_m=np.array([q[:2] for q in passes], np.float64).reshape(-1, 2),
        pass_depth=np.array([q[2] for q in passes], np.float32), pass_line=np.array([q[3] for q in passes], np.int32))


def _level_length(net, level):
    total = 0.0
    o = net['line_offsets']
    for li in np.flatnonzero(net['line_level'] == level):
        v = net['vertex_xz_m'][o[li]:o[li + 1]]
        total += float(np.hypot(*np.diff(v, axis=0).T).sum()) if len(v) > 1 else 0.0
    return total


def _names(net):
    """v3 array names, plus the v4 orogen arrays when present (v3 identities are unchanged)."""
    return ARRAY_NAMES + tuple(k for k in ARRAY_NAMES_V4 + REGIONAL_ARRAYS if k in net)


def network_identity(net):
    h = hashlib.sha256()
    for k in _names(net):
        a = np.ascontiguousarray(net[k])
        h.update(k.encode()); h.update(str(a.dtype).encode()); h.update(str(a.shape).encode()); h.update(a.tobytes())
    return h.hexdigest()


LAYOUT = ('ridges/<name> arrays; line i owns vertices line_offsets[i]:line_offsets[i+1]; vertex_xz_m are metric X east / Z south '
          'on the periodic skeleton plane (unwrapped along a line, wrap with the skeleton extent); widths are half widths in m '
          '(wide = landward flank side given by vertex_side relative to the line direction: +1 left, -1 right); vertex_amp is the '
          'relative crest height (passes and gaps already applied); line_level 1 main ridge, 2 branch, 3 spur; line_parent = parent '
          'line index (-1 for main); pass_* lists the lowered pass points (depth = fractional crest lowering)')


def npz_arrays(net):
    return {'ridges/' + k: np.ascontiguousarray(net[k]) for k in _names(net)}


def load_network(path):
    """Read ridges/* from a v3 skeleton npz. Returns (net, manifest dict). Arrays are hash-checked against the manifest."""
    import json
    with np.load(path, allow_pickle=False) as z:
        m = json.loads(z['manifest_json'].item())
        if 'ridges/line_offsets' not in z.files:
            raise ValueError('skeleton has no ridge network (not dream-world-skeleton-3)')
        net = {k: np.asarray(z['ridges/' + k]) for k in ARRAY_NAMES + ARRAY_NAMES_V4 + REGIONAL_ARRAYS if 'ridges/' + k in z.files}
    for k, a in net.items():
        spec = m['arrays'].get('ridges/' + k)
        if spec is None or hashlib.sha256(np.ascontiguousarray(a).tobytes()).hexdigest() != spec['sha256']:
            raise ValueError('ridge array hash mismatch: ' + k)
    rid = (m.get('ridge_network') or {}).get('identity')
    if rid is not None and rid != network_identity(net):
        raise ValueError('ridge network identity mismatch')
    return net, m


# ------------------------------------------------------------------ raster
def ridged_multifractal(x, z, seed, wavelengths_m, h=0.85, gain=2.0, offset=1.0):
    """Musgrave ridged multifractal on coordinate-addressed value noise; roughly in [0, 1]."""
    fr = _fr()
    total, norm, weight = 0.0, 0.0, 1.0
    for k, wl in enumerate(wavelengths_m):
        n = fr.noise_xz(x, z, (seed + 0x9E3779B97F4A7C15 * (k + 1)) % (1 << 64), wl)
        sig = (offset - np.abs(n)) ** 2 * weight
        weight = np.clip(sig * gain, 0.0, 1.0)
        f = (wavelengths_m[0] / wl) ** (-h)
        total = total + sig * f
        norm += f
    return total / norm


def rasterize(net, shape, first_xz_m, spacing_m, *, world_seed, params=None, width_scale=1.0, return_parts=False):
    """Relief shape (float32, ~0..1.3) of the network on a cell-centre grid; the grid is treated as periodic.

    shape = envelope * (crest_floor + crest_gain * R), envelope = max over segments of amp * (1 - d / w) ** profile_exp.
    """
    fr = _fr()
    p = dict(DEFAULTS); p.update(params or {})
    seeds = seeds_for(world_seed)
    nz, nx = shape
    S = float(spacing_m)
    wamp = float(p['warp_amp_km']) * 1000.0
    wwl = [v * 1000.0 for v in p['warp_wavelengths_km']]
    wx = fr.blocked_grid(shape, first_xz_m, S, lambda x, z: wamp * fr.fbm_xz(x, z, seeds['ridge-net/warp'], wwl, (0.65, 0.35)))
    wz = fr.blocked_grid(shape, first_xz_m, S, lambda x, z: wamp * fr.fbm_xz(x + 51413.0, z - 23071.0, seeds['ridge-net/warp'], wwl, (0.65, 0.35)))
    env, level = _segment_envelope(net, shape, first_xz_m, S, wx, wz, wamp, float(p['profile_exp']), width_scale)
    rwl = [v * 1000.0 for v in p['ridged_wavelengths_km']]
    R = fr.blocked_grid(shape, first_xz_m, S, lambda x, z: ridged_multifractal(x, z, seeds['ridge-net/ridged'], rwl,
                                                                               float(p['ridged_h']), float(p['ridged_gain']),
                                                                               float(p['ridged_offset'])))
    out = (env * (float(p['crest_floor']) + float(p['crest_gain']) * R)).astype(np.float32)
    if return_parts:
        return out, dict(envelope=env, ridged=R, level=level)
    return out


# Multi-process envelope: below this estimated work (window cells, plus a fixed cost per segment for the
# Python loop) the original serial loop runs; above it, row strips run in worker processes.
PARALLEL_MIN_WORK = 40_000_000
SEGMENT_OVERHEAD_CELLS = 4_000
STRIPS_PER_WORKER = 4
STRIP_BYTES_PER_CELL = 64                # window temporaries + inputs + outputs per cell of one row strip
WORKER_BASE_BYTES = 200 * 2 ** 20        # interpreter, numpy and the pickled segment tables of one worker process


def _strip_plan(nz, nx):
    """(workers, strips) for a row-strip pool. The strip count follows the core-based worker count
    (STRIPS_PER_WORKER strips each); the memory cap is then applied to the working set of one actual strip, so a
    tight memory budget lowers the worker count without enlarging strips. Strip boundaries never change a value."""
    from .parallel_workers import recommended_workers
    strips = min(nz, recommended_workers(nz) * STRIPS_PER_WORKER)
    per_worker = STRIP_BYTES_PER_CELL * nx * -(-nz // max(1, strips)) + WORKER_BASE_BYTES
    return recommended_workers(nz, per_worker_bytes=per_worker), strips


def _segment_table(net, shape, first_xz_m, S, wamp, width_scale):
    """Per segment, in the serial loop's order: line level and the wrapped row/column windows it touches."""
    nz, nx = shape
    V = np.asarray(net['vertex_xz_m'], np.float64)
    reach_v = np.maximum(np.asarray(net['vertex_width_wide_m'], np.float64), np.asarray(net['vertex_width_steep_m'], np.float64)) * width_scale
    o = np.asarray(net['line_offsets'])
    line_level = np.asarray(net['line_level'])
    seg, lev = [], []
    for li in range(len(o) - 1):
        seg.extend(range(int(o[li]), int(o[li + 1]) - 1))
        lev.extend([int(line_level[li])] * max(0, int(o[li + 1]) - 1 - int(o[li])))
    seg = np.asarray(seg, np.int64)
    if not seg.size:
        return seg, np.asarray(lev, np.int64), np.zeros(0, np.int64), np.zeros(0, np.int64), np.zeros(0, np.int64)
    a, b = V[seg], V[seg + 1]
    reach = np.maximum(reach_v[seg], reach_v[seg + 1]) + 1.5 * wamp
    x0, z0 = float(first_xz_m[0]), float(first_xz_m[1])
    i0 = np.floor((np.minimum(a[:, 0], b[:, 0]) - reach - x0) / S).astype(np.int64)
    i1 = np.ceil((np.maximum(a[:, 0], b[:, 0]) + reach - x0) / S).astype(np.int64)
    k0 = np.floor((np.minimum(a[:, 1], b[:, 1]) - reach - z0) / S).astype(np.int64)
    k1 = np.ceil((np.maximum(a[:, 1], b[:, 1]) + reach - z0) / S).astype(np.int64)
    rows = np.minimum(k1, k0 + nz - 1) - k0 + 1
    cols = np.minimum(i1, i0 + nx - 1) - i0 + 1
    # Pad one row each side for strip selection only: the worker recomputes the exact window in the
    # serial loop's own dtype, so over-including a boundary segment is harmless and missing one is not.
    return seg, np.asarray(lev, np.int64), k0 - 1, rows + 2, cols


def _strip_segments(k0, rows, nz, r0, r1):
    """Mask of segments whose wrapped row window [k0, k0+rows) mod nz meets strip rows [r0, r1)."""
    start = np.mod(k0, nz)
    end = start + rows                      # exclusive, may exceed nz (wraps)
    direct = (start < r1) & (end > r0)
    wrapped = (end > nz) & (end - nz > r0)  # wrapped part covers [0, end - nz)
    return direct | wrapped | (rows >= nz)


def _row_window(k0, k1, nz, periodic_z):
    if periodic_z:
        return np.arange(k0, min(k1, k0 + nz - 1) + 1)
    return np.arange(max(0, k0), min(k1 + 1, nz))


def _envelope_strip(task):
    """Worker: the serial loop restricted to rows [r0, r1); same segment order, same arithmetic per cell."""
    (V, WW, WS, AM, SD, segs, levs, shape, first_xz_m, S, wx_rows, wz_rows, wamp, pe, r0, r1, periodic_z) = task
    nz, nx = shape
    env = np.zeros((r1 - r0, nx), np.float32)
    level = np.zeros((r1 - r0, nx), np.int8)
    x0, z0 = float(first_xz_m[0]), float(first_xz_m[1])
    for j, lev in zip(segs.tolist(), levs.tolist()):
        ax, az = V[j]; bx, bz = V[j + 1]
        reach = max(WW[j], WW[j + 1], WS[j], WS[j + 1]) + 1.5 * wamp
        i0 = int(math.floor((min(ax, bx) - reach - x0) / S)); i1 = int(math.ceil((max(ax, bx) + reach - x0) / S))
        k0 = int(math.floor((min(az, bz) - reach - z0) / S)); k1 = int(math.ceil((max(az, bz) + reach - z0) / S))
        xi = np.arange(i0, min(i1, i0 + nx - 1) + 1); zi = _row_window(k0, k1, nz, periodic_z)
        ix, iz = xi % nx, zi % nz
        keep = (iz >= r0) & (iz < r1)
        if not keep.any():
            continue
        zi, iz = zi[keep], iz[keep] - r0
        sub = np.ix_(iz, ix)
        px = (x0 + xi * S)[None, :] + wx_rows[sub]
        pz = (z0 + zi * S)[:, None] + wz_rows[sub]
        dx, dz = bx - ax, bz - az
        l2 = max(dx * dx + dz * dz, 1e-9)
        t = np.clip(((px - ax) * dx + (pz - az) * dz) / l2, 0.0, 1.0)
        d = np.hypot(px - (ax + t * dx), pz - (az + t * dz))
        cross = dx * (pz - az) - dz * (px - ax)
        wide = cross * SD[j] >= 0
        w = np.where(wide, WW[j] + (WW[j + 1] - WW[j]) * t, WS[j] + (WS[j + 1] - WS[j]) * t)
        a = AM[j] + (AM[j + 1] - AM[j]) * t
        v = (a * np.clip(1.0 - d / w, 0.0, 1.0) ** pe).astype(np.float32)
        cur = env[sub]
        up = v > cur
        if up.any():
            env[sub] = np.where(up, v, cur)
            lv = level[sub]
            level[sub] = np.where(up & (v > 0.02), lev, lv)
    return r0, r1, env, level


def _segment_envelope_parallel(net, shape, first_xz_m, S, wx, wz, wamp, pe, width_scale, periodic_z=True):
    """(env, level) from row strips in worker processes, or None when serial is the better choice."""
    from concurrent.futures import ProcessPoolExecutor
    nz, nx = shape
    segs, levs, k0, rows, cols = _segment_table(net, shape, first_xz_m, S, wamp, width_scale)
    if not segs.size:
        return None
    work = int(np.sum(rows * cols) + SEGMENT_OVERHEAD_CELLS * segs.size)
    if work < PARALLEL_MIN_WORK:
        return None
    workers, strips = _strip_plan(nz, nx)
    if workers <= 1:
        return None
    bounds = np.linspace(0, nz, strips + 1).astype(int)
    # Exactly the serial loop's arrays and dtypes (V is used as stored, the others as float64).
    V = net['vertex_xz_m']
    WW = net['vertex_width_wide_m'].astype(np.float64) * width_scale
    WS = net['vertex_width_steep_m'].astype(np.float64) * width_scale
    AM = net['vertex_amp'].astype(np.float64); SD = net['vertex_side'].astype(np.float64)
    tasks = []
    for r0, r1 in zip(bounds[:-1].tolist(), bounds[1:].tolist()):
        if r1 <= r0:
            continue
        mask = (_strip_segments(k0, rows, nz, r0, r1) if periodic_z
                else (k0 < r1) & (k0 + rows > r0))
        tasks.append((V, WW, WS, AM, SD, segs[mask], levs[mask], (nz, nx), tuple(first_xz_m), float(S),
                      np.ascontiguousarray(wx[r0:r1]), np.ascontiguousarray(wz[r0:r1]), float(wamp), float(pe), r0, r1, periodic_z))
    env = np.zeros(shape, np.float32)
    level = np.zeros(shape, np.int8)
    with ProcessPoolExecutor(max_workers=workers) as pool:
        for r0, r1, strip_env, strip_level in pool.map(_envelope_strip, tasks):
            env[r0:r1] = strip_env
            level[r0:r1] = strip_level
    return env, level


def _segment_envelope(net, shape, first_xz_m, S, wx, wz, wamp, pe, width_scale=1.0, profile=None, *, periodic_z=True):
    """max-union of per-segment asymmetric tent profiles amp * (1 - d/w)**pe on warped coordinates (grid treated as periodic).
    profile: optional callable g(x), x = clip(1 - d/w, 0, 1), replacing x**pe (v4 flat-topped belt platforms).

    Large grids run as row strips in worker processes (recommended worker count, TG_WORKERS override); every
    cell sees the same segments in the same order, so the result equals the serial loop exactly."""
    if profile is None:
        parallel = _segment_envelope_parallel(net, shape, first_xz_m, S, wx, wz, wamp, pe, width_scale, periodic_z)
        if parallel is not None:
            return parallel
    nz, nx = shape
    env = np.zeros(shape, np.float32)
    level = np.zeros(shape, np.int8)
    V = net['vertex_xz_m']; WW = net['vertex_width_wide_m'].astype(np.float64) * width_scale
    WS = net['vertex_width_steep_m'].astype(np.float64) * width_scale
    AM = net['vertex_amp'].astype(np.float64); SD = net['vertex_side'].astype(np.float64)
    o = net['line_offsets']
    x0, z0 = float(first_xz_m[0]), float(first_xz_m[1])
    for li in range(len(o) - 1):
        lev = int(net['line_level'][li])
        for j in range(int(o[li]), int(o[li + 1]) - 1):
            ax, az = V[j]; bx, bz = V[j + 1]
            reach = max(WW[j], WW[j + 1], WS[j], WS[j + 1]) + 1.5 * wamp
            i0 = int(math.floor((min(ax, bx) - reach - x0) / S)); i1 = int(math.ceil((max(ax, bx) + reach - x0) / S))
            k0 = int(math.floor((min(az, bz) - reach - z0) / S)); k1 = int(math.ceil((max(az, bz) + reach - z0) / S))
            xi = np.arange(i0, min(i1, i0 + nx - 1) + 1); zi = _row_window(k0, k1, nz, periodic_z)
            ix, iz = xi % nx, zi % nz
            sub = np.ix_(iz, ix)
            px = (x0 + xi * S)[None, :] + wx[sub]
            pz = (z0 + zi * S)[:, None] + wz[sub]
            dx, dz = bx - ax, bz - az
            l2 = max(dx * dx + dz * dz, 1e-9)
            t = np.clip(((px - ax) * dx + (pz - az) * dz) / l2, 0.0, 1.0)
            d = np.hypot(px - (ax + t * dx), pz - (az + t * dz))
            cross = dx * (pz - az) - dz * (px - ax)
            wide = cross * SD[j] >= 0
            w = np.where(wide, WW[j] + (WW[j + 1] - WW[j]) * t, WS[j] + (WS[j + 1] - WS[j]) * t)
            a = AM[j] + (AM[j + 1] - AM[j]) * t
            if profile is None:
                v = (a * np.clip(1.0 - d / w, 0.0, 1.0) ** pe).astype(np.float32)
            else:
                v = (a * profile(np.clip(1.0 - d / w, 0.0, 1.0))).astype(np.float32)
            cur = env[sub]
            up = v > cur
            if up.any():
                env[sub] = np.where(up, v, cur)
                lv = level[sub]
                level[sub] = np.where(up & (v > 0.02), lev, lv)
    return env, level


def block_mean(a, k):
    nz, nx = a.shape
    return a.reshape(nz // k, k, nx // k, k).mean(axis=(1, 3))


# ------------------------------------------------------------------ skeleton mountains (v3)
def lowland_base(land, cell_m, world_seed, *, start_m=120.0, rise_m=700.0, plateau_km=350.0, relief_m=90.0, cap_m=1150.0):
    """Land base below the mountain proxy: rises with distance from the coast, plus FFT-filtered plains relief."""
    from terrain_pipeline.world_skeleton import periodic_noise
    pad = 16
    if land.all():
        dist = np.full(land.shape, 1e9)
    else:
        dist = ndimage.distance_transform_edt(np.pad(land, pad, mode='wrap'))[pad:-pad, pad:-pad] * cell_m
    ramp = _smoothstep(dist / (plateau_km * 1000.0))
    noise = periodic_noise(land.shape, derive_subseed(world_seed, 'ridge-net/lowland'), exponent=2.4)
    base = start_m + rise_m * ramp + relief_m * noise * np.clip(ramp * 3, 0, 1)
    return np.where(land, np.clip(base, 1.0, cap_m), 0.0)


def build_skeleton_mountains(elev, plate_id, velocities, *, cell_m, origin_xz_m, world_seed, target_fraction, proxy_m=1500.0,
                             params=None, width_scales=(1.0, 1.3, 1.7, 2.2, 2.8), pref_amp_m=5200.0, cap_amp_m=7500.0,
                             fine_m=2000.0):
    """Land elevation from the ridge network. Ocean cells and the land/sea split are untouched (asserted).

    Returns (elevation, lowland_base, net, meta). The relief shape is evaluated at `fine_m` and block-averaged to the
    skeleton cell (box mean, not a Gaussian); the uplift amplitude is bisected to hit the coverage target.
    """
    e = np.asarray(elev, np.float64)
    land = e > 0
    nz, nx = land.shape
    k = int(round(cell_m / fine_m))
    if abs(k * fine_m - cell_m) > 1e-6:
        raise ValueError('cell size must be a multiple of fine_m')
    net, meta = build_network(plate_id, velocities, land, cell_m=cell_m, origin_xz_m=origin_xz_m, world_seed=world_seed,
                              params=params)
    base = lowland_base(land, cell_m, world_seed)
    first = (origin_xz_m[0] + fine_m / 2, origin_xz_m[1] + fine_m / 2)

    def fraction(shape, amp):
        return float(((base + amp * shape) > proxy_m)[land].mean())

    def solve(shape):
        if fraction(shape, cap_amp_m) < target_fraction:
            return cap_amp_m
        lo, hi = 0.0, cap_amp_m
        for _ in range(40):
            mid = 0.5 * (lo + hi)
            lo, hi = (mid, hi) if fraction(shape, mid) < target_fraction else (lo, mid)
        return hi

    trials, chosen = [], None
    for ws in width_scales:
        fine = rasterize(net, (nz * k, nx * k), first, fine_m, world_seed=world_seed, params=params, width_scale=ws)
        shape = block_mean(fine.astype(np.float64), k)
        amp = solve(shape)
        frac = fraction(shape, amp)
        trial = dict(width_scale=float(ws), amp_m=float(amp), land_fraction=frac, reached=bool(abs(frac - target_fraction) <= 0.0015))
        trials.append(trial)
        if trial['reached'] and amp <= pref_amp_m:
            chosen = (trial, shape)
            break
        trial['_shape'] = shape
    if chosen is None:
        pick = min(trials, key=lambda t: (round(abs(t['land_fraction'] - target_fraction), 4), t['amp_m']))
        chosen = (pick, pick['_shape'])
    trial, shape = chosen
    for t in trials:
        t.pop('_shape', None)
    out = np.where(land, np.maximum(base + trial['amp_m'] * shape, 1.0), e)
    assert ((out > 0) == land).all(), 'ridge mountains changed the land/sea split'
    assert (out[~land] == e[~land]).all()
    meta.update(applied=True, amp_m=trial['amp_m'], width_scale=trial['width_scale'], width_trials=trials, fine_spacing_m=fine_m,
                land_fraction_after=float(((out > proxy_m)[land]).mean()), proxy_m=float(proxy_m),
                target_land_fraction=float(target_fraction),
                raster='max-union of segment tent profiles (1-d/w)^%g on domain-warped coordinates x ridged multifractal; '
                       'evaluated at %g m and box-averaged to the skeleton cell; no Gaussian profile, no Gaussian blur'
                       % (float((params or {}).get('profile_exp', DEFAULTS['profile_exp'])), fine_m),
                lowland='120 m + 700 m * smoothstep(coast distance / 350 km) + 90 m FFT plains relief, capped 1150 m')
    return out, base, net, meta


# ====================================================================== v4: orogen belts (dream-ridge-network-2)
# Skeleton v4 (dream-world-skeleton-4). User 2026-11-05: main orogenic belts 150-400 km wide with 2-4 roughly parallel ranges,
# intermontane basins / longitudinal valleys between them, a ring of foothills outside, plateaus where the crust is thick;
# secondary belts 40-120 km; the whole mountain area (incl. hills, basins, plateaus) 20-30 % of the land. Structure:
#   belt  = smooth centre line along a convergent boundary (landward offset) with a half width W(s), floor height and plateau
#           weight per vertex; raster: flat-topped platform floor * smoothstep(x / floor_edge), x = 1 - d / W (not a Gaussian);
#   range = fractal polyline (control points + midpoint displacement) offset from the belt centre by f_k * W(s) (+ along-strike
#           noise, so ranges converge and diverge); level-1 line of the v3 layout, rasterized with the v3 tent profile x ridged
#           multifractal; water gaps lower all ranges of a belt at the same place (rivers can leave the belt there);
#   branches / spurs (levels 2 / 3) grow from the ranges as in v3; foothills = ridged-noise hill relief on the outer belt ring.
OROGEN_ALGORITHM = 'dream-ridge-network-2'
GAME_OROGEN_STYLE = 'continental-orogens-v1'
REGIONAL_OROGEN_STYLE = 'regional-tectonics-v2'
LONG_OROGEN_STYLE = 'continental-backbones-v3'
ADAPTIVE_OROGEN_STYLE = 'adaptive-orogens-v4'
LONG_OROGEN_STYLES = (LONG_OROGEN_STYLE, ADAPTIVE_OROGEN_STYLE)
REGIONAL_OROGEN_STYLES = (REGIONAL_OROGEN_STYLE, *LONG_OROGEN_STYLES)
GAME_OROGEN_STYLES = (GAME_OROGEN_STYLE, *REGIONAL_OROGEN_STYLES)
FAST_SUBDUCTION_STYLE = 'fast-subduction'
FAST_SUBDUCTION_HALF_WIDTH_M = 175_000.
FAST_SUBDUCTION_RANGE_OFFSET = .62
REGIONAL_ARRAYS = ('rift_depth_m', 'interior_relief_m', 'fast_subduction_belt_ids')
OROGEN_SEED_PURPOSES = ('orogen/belt', 'orogen/ranges', 'orogen/along-strike', 'orogen/breaks', 'orogen/water-gaps',
                        'orogen/branches', 'orogen/warp', 'orogen/belt-warp', 'orogen/ridged', 'orogen/hills')
OROGEN_DEFAULTS = dict(
    ref_size_km=1600.0, vertex_spacing_km=2.0, belt_vertex_km=5.0, min_main_cells=6, residual_cells=5, max_arms=3,
    belt_smooth_cells=9, belt_landward_km=30.0, belt_control_km=(90.0, 170.0), belt_jitter=0.08, belt_rough=0.06,
    min_belt_km=90.0, major_min_km=420.0, major_half_km=(95.0, 175.0), minor_half_km=(25.0, 55.0),
    belt_width_wavelengths_km=(280.0, 120.0), belt_width_var=0.3, belt_end_taper_km=90.0,
    major_range_km=95.0, major_ranges=(2, 4), minor_ranges=(1, 2), minor_two_ranges_km=80.0,
    range_span=0.62, range_offset_jitter=0.06, range_offset_var=0.10, range_offset_wavelengths_km=(240.0, 95.0),
    range_half_frac=0.5, range_steep_ratio=(0.55, 0.8), range_control_km=(40.0, 110.0), control_jitter=0.15, mpd_rough=0.15,
    range_amp_main=(0.88, 1.0), range_amp_other=(0.5, 0.78), minor_amp=0.6,
    along_wavelengths_km=(150.0, 55.0), amp_var=0.45, width_var=0.3,
    gap_mean_km=600.0, gap_len_km=(14.0, 32.0), min_run_km=30.0, end_taper_km=40.0,
    water_gap_spacing_km=320.0, water_gap_depth=(0.8, 0.95), water_gap_half_km=(9.0, 16.0),
    water_gap_corridor=1.4, water_gap_corridor_min_km=14.0, water_gap_cross=1.3, water_gap_meander=1.6, water_gap_floor_share=0.55,
    branch_spacing_km=(38.0, 85.0), branch_angle_deg=(35.0, 70.0), branch_len_frac=(0.3, 0.6), branch_landward=0.5,
    branch_width=(0.4, 0.6), branch_amp=(0.5, 0.75), branch_step_km=3.0, branch_turn_deg=10.0, branch_rough=0.12,
    sub_spacing_km=(14.0, 30.0), sub_len_frac=(0.3, 0.55), tip_width=0.3, tip_amp=0.12,
    floor_major_m=(650.0, 950.0), floor_minor_m=(220.0, 380.0), plateau_m=2000.0, plateau_thick_km=(44.0, 62.0),
    floor_edge=0.32, hills_m=420.0, hills_band=0.34, hills_wavelengths_km=(34.0, 13.0), basin_relief=0.3,
    belt_warp_km=16.0, belt_warp_wavelengths_km=(95.0, 38.0),
    profile_exp=1.5, warp_amp_km=6.0, warp_wavelengths_km=(46.0, 17.0),
    ridged_wavelengths_km=(56.0, 28.0, 14.0, 7.0), ridged_gain=2.0, ridged_offset=1.0, ridged_h=0.85,
    crest_floor=0.35, crest_gain=0.9, amp_m=3600.0, plateau_amp_cut=0.3,
    target_cover=0.25, cover_band=(0.20, 0.30), width_scale_range=(0.62, 1.7), footprint_min=0.02,
)


def orogen_seeds(world_seed):
    return {k: derive_subseed(world_seed, k) for k in OROGEN_SEED_PURPOSES}


NOISE_BLOCK_ROWS = 256                 # world_terrain.blocked_grid's default block; strips start on these blocks
NOISE_PARALLEL_MIN_CELLS = 4_000_000   # smaller grids evaluate serially (process start-up dominates)
NOISE_BYTES_PER_CELL = 192             # float64/uint64 temporaries of one noise block, per cell


def _noise_value(spec, x, z):
    """A picklable noise recipe evaluated at x[1,nx], z[rows,1]; the serial and worker paths both call this."""
    fr = _fr()
    if spec[0] == 'fbm':
        _, scale, dx, dz, seed, wavelengths, weights, ridged = spec
        if dx is not None:
            x, z = x + dx, z + dz
        value = fr.fbm_xz(x, z, seed, wavelengths, weights, ridged=ridged)
        return value if scale is None else scale * value
    _, seed, wavelengths, h, gain, offset = spec
    return ridged_multifractal(x, z, seed, wavelengths, h, gain, offset)


def _noise_rows(task):
    """Rows r0:r1 in the same 256-row blocks (same block shapes and coordinates) as world_terrain.blocked_grid."""
    spec, nx, first, S, r0, r1 = task
    out = np.empty((r1 - r0, nx), np.float32)
    x = (first[0] + np.arange(nx) * S)[None, :]
    for b0 in range(r0, r1, NOISE_BLOCK_ROWS):
        z = (first[1] + np.arange(b0, min(b0 + NOISE_BLOCK_ROWS, r1)) * S)[:, None]
        out[b0 - r0:b0 - r0 + z.shape[0]] = _noise_value(spec, x, z)
    return r0, r1, out


def _noise_grid(spec, shape, first, S):
    """blocked_grid of a noise recipe; large grids as row strips in worker processes (recommended worker count,
    TG_WORKERS override). Every value is computed in the same block as the serial loop, so results are identical."""
    nz, nx = shape
    if nz * nx >= NOISE_PARALLEL_MIN_CELLS:
        from concurrent.futures import ProcessPoolExecutor
        from .parallel_workers import recommended_workers
        blocks = -(-nz // NOISE_BLOCK_ROWS)
        workers = recommended_workers(blocks, per_worker_bytes=NOISE_BYTES_PER_CELL * NOISE_BLOCK_ROWS * nx)
        if workers > 1:
            groups = np.array_split(np.arange(blocks), min(blocks, workers * STRIPS_PER_WORKER))
            tasks = [(spec, nx, tuple(first), float(S), int(g[0]) * NOISE_BLOCK_ROWS,
                      min(nz, (int(g[-1]) + 1) * NOISE_BLOCK_ROWS)) for g in groups if len(g)]
            out = np.empty(shape, np.float32)
            with ProcessPoolExecutor(max_workers=workers) as pool:
                for r0, r1, rows in pool.map(_noise_rows, tasks):
                    out[r0:r1] = rows
            return out
    return _fr().blocked_grid(shape, first, S, lambda x, z: _noise_value(spec, x, z))


def _belt_warp(shape, first, S, p, seeds):
    amp = float(p['belt_warp_km']) * 1000.0
    wl = [v * 1000.0 for v in p['belt_warp_wavelengths_km']]
    sd = seeds['orogen/belt-warp']
    wx = _noise_grid(('fbm', amp, None, None, sd, wl, (0.65, 0.35), False), shape, first, S)
    wz = _noise_grid(('fbm', amp, -37171.0, 12011.0, sd, wl, (0.65, 0.35), False), shape, first, S)
    return wx, wz, amp


def _belt_rows(task):
    """Belt fields for rows r0:r1 only: the serial loop with each segment window cut to those rows. Every cell sees
    the same segments in the same order (strict '>' keeps the first belt on ties), so strips equal the serial result."""
    belts, shape, first, S, wx, wz, wamp, floor_edge, r0, r1, periodic_z = task
    nz, nx = shape
    rows = r1 - r0
    q = np.zeros((rows, nx), np.float32)
    fl = np.zeros((rows, nx), np.float32)
    bid = np.full((rows, nx), -1, np.int16)
    x0, z0 = float(first[0]), float(first[1])
    for bi, b in enumerate(belts):
        V, W, F = b['xz'], b['W'], b['floor']
        for j in range(len(V) - 1):
            ax, az = V[j]; bx, bz = V[j + 1]
            reach = max(W[j], W[j + 1]) + 1.5 * wamp
            i0 = int(math.floor((min(ax, bx) - reach - x0) / S)); i1 = int(math.ceil((max(ax, bx) + reach - x0) / S))
            k0 = int(math.floor((min(az, bz) - reach - z0) / S)); k1 = int(math.ceil((max(az, bz) + reach - z0) / S))
            xi = np.arange(i0, min(i1, i0 + nx - 1) + 1); zi = _row_window(k0, k1, nz, periodic_z)
            zm = zi % nz
            if rows != nz:
                keep = (zm >= r0) & (zm < r1)
                if not keep.any():
                    continue
                zi, zm = zi[keep], zm[keep]
            sub = np.ix_(zm - r0, xi % nx)
            px = (x0 + xi * S)[None, :] + wx[sub]
            pz = (z0 + zi * S)[:, None] + wz[sub]
            dx, dz = bx - ax, bz - az
            l2 = max(dx * dx + dz * dz, 1e-9)
            t = np.clip(((px - ax) * dx + (pz - az) * dz) / l2, 0.0, 1.0)
            d = np.hypot(px - (ax + t * dx), pz - (az + t * dz))
            w = W[j] + (W[j + 1] - W[j]) * t
            x = np.clip(1.0 - d / w, 0.0, 1.0).astype(np.float32)
            f = ((F[j] + (F[j + 1] - F[j]) * t) * _smoothstep(x / floor_edge)).astype(np.float32)
            cq = q[sub]
            up = x > cq
            if up.any():
                q[sub] = np.where(up, x, cq)
                bid[sub] = np.where(up & (x > 0), bi, bid[sub])
            fl[sub] = np.maximum(fl[sub], f)
    return r0, r1, q, fl, bid


def _belt_fields(belts, shape, first, S, wx, wz, wamp, floor_edge, *, periodic_z=True):
    """q = max over belt segments of x = clip(1 - d / W, 0, 1); floor = max of floor_m * smoothstep(x / floor_edge);
    bid = index of the belt giving q (-1 outside). belts: list of dict(xz, W, floor).

    Large grids run as row strips in worker processes (recommended worker count, TG_WORKERS override); the result
    equals the serial loop exactly."""
    nz, nx = shape
    if nz * nx >= NOISE_PARALLEL_MIN_CELLS:
        from concurrent.futures import ProcessPoolExecutor
        workers, strips = _strip_plan(nz, nx)
        if workers > 1:
            bounds = np.linspace(0, nz, strips + 1).astype(int)
            tasks = [(belts, shape, tuple(first), float(S), np.ascontiguousarray(wx[r0:r1]),
                      np.ascontiguousarray(wz[r0:r1]), float(wamp), float(floor_edge), r0, r1, periodic_z)
                     for r0, r1 in zip(bounds[:-1].tolist(), bounds[1:].tolist()) if r1 > r0]
            q = np.zeros(shape, np.float32)
            fl = np.zeros(shape, np.float32)
            bid = np.full(shape, -1, np.int16)
            with ProcessPoolExecutor(max_workers=workers) as pool:
                for r0, r1, sq, sf, sb in pool.map(_belt_rows, tasks):
                    q[r0:r1], fl[r0:r1], bid[r0:r1] = sq, sf, sb
            return q, fl, bid
    _, _, q, fl, bid = _belt_rows((belts, shape, first, S, wx, wz, wamp, floor_edge, 0, nz, periodic_z))
    return q, fl, bid


def _continental_paths(plate_id, velocities, land, cell_m, p, *, plate_contacts=None):
    """Trace per plate pair, retaining oblique segments close to real compression.

    A second, broader estimate of the margin normal follows the bend of the
    plate boundary instead of the orientation of each stair step on the grid.
    Extension stays on that contact and stops at extension or deep water.
    """
    from .plate_relief import contacts, nearest

    if not land.any():
        return [], np.zeros(land.shape, np.float64)
    # Permit a shallow offshore contact; the actual ranges must be on land.
    shelf_cells = min(2, int(120_000 / cell_m))
    coast = (nearest(land)[0] <= shelf_cells if shelf_cells else land)
    extension_cells = max(1., min(9., 600_000 / cell_m))
    strength = np.zeros(land.shape, np.float64)
    paths = []
    if plate_contacts is None:
        plate_contacts = contacts(plate_id, velocities, cell_m)
    for c in plate_contacts:
        contact = c.mask & coast
        local, broad = c.local, c.regional
        speed = c.speed_m_per_step
        closing = contact & (local > -TRANSFORM_RATIO) & (broad > -0.12)
        core = closing & (np.maximum(local, broad) > TRANSFORM_RATIO)
        if not core.any():
            continue
        cells = np.argwhere(closing)
        g = _graph(cells, land.shape, periodic_z=False)
        d = csgraph.dijkstra(g, indices=np.flatnonzero(core[closing]), min_only=True, limit=extension_cells)
        corridor = np.zeros_like(contact)
        corridor[closing] = np.isfinite(d)
        strength[corridor] = np.maximum(strength[corridor], speed * np.maximum(local[corridor], broad[corridor]))
        paths.extend(trace_paths(corridor, p, periodic_z=False))

    positive = strength > 0
    if positive.any():
        strength = np.clip(strength / np.percentile(strength[positive], 90), 0., 1.)
    return paths, strength


def _regional_paths(paths, contacts, plate_id, land, compression, boundary, cell_m, world_seed, p):
    """Add short compression belts and irregular landward offshoots of active belts."""
    from .plate_relief import nearest, regional_scale

    seed = derive_subseed(world_seed, 'plate-relief/secondary-axes')
    nrows, ncols = land.shape
    scale = regional_scale(land.shape, cell_m)
    used = np.zeros(land.shape, bool)
    size_scale = math.sqrt(max(land.shape) * cell_m / (1000. * float(p['ref_size_km'])))
    for path in paths:
        raw = _unwrap_cells(path, land.shape, cell_m, (0., 0.))
        land_length = np.diff(_arclength(raw))[land[tuple(path[:-1].T)]].sum()
        # Do not reserve contact traces that are too short to become a normal belt.
        if land_length >= float(p['min_belt_km']) * 1000. * size_scale:
            used[tuple(path.T)] = True
    active_distance = nearest(used)[0] * cell_m if used.any() else np.full(land.shape, np.inf)
    reserve = active_distance > max(1.5 * cell_m, 150_000. * scale)
    short = dict(p, min_main_cells=max(3, 1 + math.ceil(120_000. * scale / cell_m)), max_arms=0)
    added = []
    for c in contacts:
        eligible = c.mask & land & reserve & (c.regional > .15) & (c.local > -.15) & (compression > .09)
        added.extend((q, 'short-compression') for q in trace_paths(eligible, short, periodic_z=False))

    if not boundary.any() or not land.any():
        return added
    dist, _ = nearest(boundary)
    coast_dist = nearest(~land)[0] if not land.all() else np.full(land.shape, np.inf)
    occupied = used.copy()
    distinct = []
    for q, source in added:
        if not occupied[tuple(q.T)].any():
            occupied[tuple(q.T)] = True
            distinct.append((q, source))
    added = distinct
    # Also admit short compressional structures as sources, so a strong main
    # mountain belt need not already exist before a landward splay can form.
    for idx, path in enumerate(paths + [q for q, _ in added]):
        raw = _unwrap_cells(path, land.shape, cell_m, (0., 0.))
        arc = _arclength(raw)
        length = arc[-1]
        if length < max(360_000. * scale, 4 * cell_m):
            continue
        rng = np.random.default_rng([seed, idx])
        length_m = rng.uniform(.64, .97) * min(length, 1_650_000. * scale)
        start_m = rng.uniform(0., length - length_m)
        stations = np.linspace(start_m, start_m + length_m, max(7, 1 + int(length_m / (.65 * cell_m))))
        axis = np.stack([np.interp(stations, arc, raw[:, j]) for j in (0, 1)], axis=1)
        normal = _strike_normals(axis, stations, max(180_000. * scale, 2.5 * cell_m))
        bend = rng.uniform(-250_000., 250_000.) * np.linspace(-1., 1., len(axis))
        bend += rng.uniform(45_000., 140_000.) * np.sin(np.linspace(0., 3.9, len(axis)) + rng.uniform(0., 6.28))
        blocked = (nearest(occupied)[0] * cell_m < max(2.5 * cell_m, 240_000. * scale)
                   if occupied.any() else occupied)
        candidates = []
        for base in (rng.uniform(880_000., 1_320_000.), rng.uniform(490_000., 790_000.)):
            # Wider search on continental interiors; lower relief still follows the same compression field.
            offset = (base + bend) * scale
            for side in (-1, 1):
                pos = axis + normal * (side * offset)[:, None]
                q = np.floor(pos[:, ::-1] / cell_m).astype(int)
                # Keep each trace on one landward plate and split it at gaps.
                z = q[:, 0].clip(0, nrows - 1)
                x = q[:, 1] % ncols
                valid = ((q[:, 0] == z) & land[z, x] & (coast_dist[z, x] >= 2.) &
                         (dist[z, x] * cell_m >= max(1.7 * cell_m, 175_000. * scale)) &
                         (compression[z, x] > .054) & ~blocked[z, x])
                for plate in np.unique(plate_id[z[valid], x[valid]]):
                    for lo, hi in _runs(valid & (plate_id[z, x] == plate)):
                        cells = np.column_stack([z[lo:hi], x[lo:hi]])
                        cells = cells[np.r_[True, np.any(np.diff(cells, axis=0) != 0, axis=1)]]
                        if len(cells) >= 4 and stations[hi - 1] - stations[lo] >= max(215_000. * scale, 2.6 * cell_m):
                            cells_index = tuple(cells.T)
                            support = float(compression[cells_index].mean())
                            separation = np.minimum(active_distance[cells_index] / (560_000. * scale), 1.7)
                            score = (hi - lo) * np.sqrt(support) * (0.20 + float(separation.mean()))
                            candidates.append((score, cells))
        if candidates:
            cells = max(candidates, key=lambda c: c[0])[1]
            added.append((cells, 'intraplate'))
            occupied[tuple(cells.T)] = True
    return added


def _dry_shoulder_runs(locations, valid, rank, land, cell_m):
    """Find the smoothest reachable offset sequence in each dry run."""
    nz, nx = land.shape
    n = locations.shape[1]
    shift_cost = .16 * abs(np.arange(n)[:, None] - np.arange(n))
    for start, stop in _runs(valid.any(axis=1)):
        first = start
        score = np.where(valid[first], rank[first], -np.inf)
        pred = np.empty((stop - start, n), np.int32)
        for t in range(start + 1, stop + 1):
            if t < stop:
                current = locations[t, :, None]
                previous = locations[t - 1, None, :]
                jump = np.linalg.norm(current - previous, axis=-1)
                mid = np.floor((current + previous) / (2 * cell_m)).astype(int)
                dry = land[mid[..., 1].clip(0, nz - 1), mid[..., 0] % nx]
                track = np.where((jump <= 2.1 * cell_m) & dry, score[None, :] - shift_cost, -np.inf)
                best = np.argmax(track, axis=1)
                next_score = np.where(valid[t], track[np.arange(n), best] + rank[t], -np.inf)
                if np.isfinite(next_score).any():
                    pred[t - start] = best
                    score = next_score
                    continue
            seq = np.empty(t - first, np.int32)
            seq[-1] = int(np.argmax(score))
            for j in range(len(seq) - 1, 0, -1):
                seq[j - 1] = pred[first + j - start, seq[j]]
            yield first, t, seq
            if t < stop:
                first = t
                score = np.where(valid[t], rank[t], -np.inf)


def _rift_shoulders(contacts, active_paths, occupied, land, rift, cell_m, world_seed, p):
    """Find persistent landward backbones on long continental rift margins.

    Follow regional strike stations, optimizing across-strike offset on one side
    of the same contact. A station without a dry shoulder ends the run.
    """
    from .plate_relief import nearest, regional_scale

    scale = regional_scale(land.shape, cell_m)
    nz, nx = land.shape
    if not land.any():
        return []
    coast_m = nearest(~land)[0] * cell_m if not land.all() else np.full(land.shape, np.inf)
    occupied_cells = np.zeros(land.shape, bool)
    for axis in active_paths:
        if len(axis) >= 10:
            occupied_cells[tuple(axis.T)] = True
    major_distance = nearest(occupied_cells)[0] * cell_m if occupied_cells.any() else np.full(land.shape, np.inf)
    for axis, _ in occupied:
        occupied_cells[tuple(axis.T)] = True
    seed = derive_subseed(world_seed, 'plate-relief/long-shoulders')
    minimum = max(1_850_000. * scale, 9 * cell_m)
    candidates = []
    for c in contacts:
        extension = c.mask & (c.regional < -.23) & (c.local < .18)
        traces = trace_paths(extension, dict(p, max_arms=0), periodic_z=False)
        for index, trace in enumerate(traces):
            raw = _unwrap_cells(trace, land.shape, cell_m, (0., 0.))
            raw = _resample(raw, cell_m)
            if len(raw) < 3:
                continue
            arc = _arclength(raw)
            if arc[-1] < minimum:
                continue
            rift_core = (c.regional[tuple(trace.T)] < -.34) & (c.local[tuple(trace.T)] < -.12)
            if rift_core.mean() < .44:
                continue
            smooth = max(1., 160_000. * scale / cell_m)
            axis = ndimage.gaussian_filter1d(raw, smooth, axis=0, mode='nearest')
            normal = _strike_normals(axis, arc, max(260_000. * scale, 3 * cell_m))
            rng = np.random.default_rng([seed, *c.pair, index])
            lo = max(2.5 * cell_m, 230_000. * scale)
            hi = max(lo + 3 * cell_m, 720_000. * scale)
            offsets = np.linspace(lo, hi, 9)
            target = rng.uniform(.28, .74) * (hi - lo) + lo
            target += .19 * (hi - lo) * np.sin(arc / (360_000. * scale) + rng.uniform(0., 6.28))
            for side in (-1, 1):
                locations = axis[:, None] + side * normal[:, None] * offsets[None, :, None]
                rows, cols = np.floor(locations[..., ::-1] / cell_m).astype(int).transpose(2, 0, 1)
                z, x = rows.clip(0, nz - 1), cols % nx
                valid = ((rows == z) & land[z, x] & (coast_m[z, x] >= cell_m) &
                         (rift[z, x] < 140.) & (major_distance[z, x] >= 1.35 * cell_m))
                # The shoulder is favored inland and kept off the rift floor.
                rank = (1. - .70 * abs(offsets - target[:, None]) / (hi - lo)
                        + .20 * np.clip(coast_m[z, x] / (4 * cell_m), 0., 1.)
                        - .27 * rift[z, x] / 140.)
                for first, last, seq in _dry_shoulder_runs(locations, valid, rank, land, cell_m):
                    if arc[last - 1] - arc[first] < minimum:
                        continue
                    stations = np.arange(first, last)
                    cells = np.column_stack([z[stations, seq], x[stations, seq]])
                    cells = cells[np.r_[True, np.any(np.diff(cells, axis=0), axis=1)]]
                    if len(cells) < 8:
                        continue
                    xy = _unwrap_cells(cells, land.shape, cell_m, (0., 0.))
                    length = _arclength(xy)[-1]
                    # Reject loops or hairpins before sculpting the longitudinal ridge.
                    if length >= minimum and np.linalg.norm(xy[-1] - xy[0]) >= .52 * length:
                        candidates.append((length, c.pair, index, cells))
    accepted = []
    traces_used = set()
    for _, pair, index, cells in sorted(candidates, key=lambda item: item[0], reverse=True):
        if (pair, index) in traces_used:
            continue
        if occupied_cells.any():
            separation = nearest(occupied_cells)[0][tuple(cells.T)] * cell_m
            if np.mean(separation < 290_000. * scale) > .37:
                continue
        accepted.append((cells, 'rift-shoulder'))
        traces_used.add((pair, index))
        occupied_cells[tuple(cells.T)] = True
    return accepted


def _sample_flank(support_at, path, step, cell_m):
    # The support grid is coarse; soften its cell steps along the sampled ridge.
    return ndimage.gaussian_filter1d(support_at(*path.T), max(1., .9 * cell_m / step), mode='nearest')


def _belt_lines(plate_id, velocities, land, cell_m, origin_xz_m, world_seed, p, thickness, fast_subduction_prior):
    seeds = orogen_seeds(world_seed)
    nz, nx = land.shape
    extent_km = max(nz, nx) * cell_m / 1000.0
    sc = math.sqrt(extent_km / float(p['ref_size_km']))
    km = 1000.0 * sc
    conv = boundary_convergence(plate_id, velocities)
    style_setting = p.get('orogen_style')
    if style_setting is not None and style_setting not in GAME_OROGEN_STYLES:
        raise ValueError(f'unknown orogen style: {style_setting!r}')
    game = style_setting in GAME_OROGEN_STYLES
    mode = ('nearest', 'wrap') if game else 'wrap'
    rift = None
    support_at = None
    if style_setting in REGIONAL_OROGEN_STYLES:
        from . import plate_relief
        regional_scale = plate_relief.regional_scale(land.shape, cell_m)
        contacts = list(plate_relief.contacts(plate_id, velocities, cell_m))
        paths, strength = _continental_paths(plate_id, velocities, land, cell_m, p, plate_contacts=contacts)
        regional, rift, boundary = plate_relief.regional_fields(
            plate_id, velocities, land, thickness, cell_m, world_seed, contacts)
        added = _regional_paths(paths, contacts, plate_id, land, regional, boundary, cell_m, world_seed, p)
        if style_setting in LONG_OROGEN_STYLES:
            shoulders = _rift_shoulders(contacts, paths, added, land, rift, cell_m, world_seed, p)
            added.extend(shoulders)
            if shoulders and style_setting == ADAPTIVE_OROGEN_STYLE:
                support = plate_relief.rift_flank_support(plate_id, land, cell_m, world_seed, contacts)
                support_at = _Field(support, cell_m, origin_xz_m, periodic_z=False)
        # Regional stress remains weaker than the active compression driving main ridges.
        strength = np.maximum(strength, regional)
    elif game:
        paths, strength = _continental_paths(plate_id, velocities, land, cell_m, p)
    else:
        strength = conv['strength']
        local_land = ndimage.uniform_filter(land.astype(np.float64), size=7, mode='wrap')
        paths = trace_paths((strength > 0) & (local_land > 0.05), p)
    land_at = _Field(land, cell_m, origin_xz_m, periodic_z=not game)
    prior_at = (None if fast_subduction_prior is None else
                _Field(fast_subduction_prior, cell_m, origin_xz_m, periodic_z=not game))
    str_at = _Field(ndimage.maximum_filter(strength, size=5, mode=mode), cell_m, origin_xz_m, periodic_z=not game)
    th_at = _Field(ndimage.maximum_filter(np.asarray(thickness, np.float64), size=3, mode=mode),
                   cell_m, origin_xz_m, periodic_z=not game)
    belts = []
    bv = float(p['belt_vertex_km']) * 1000.0
    specs = [(q, None) for q in paths]
    if rift is not None:
        specs.extend(added)
    for chain, (path, source) in enumerate(specs):
        rng = np.random.default_rng([seeds['orogen/belt'], chain])
        pts = _resample(_unwrap_cells(path, (nz, nx), cell_m, origin_xz_m), cell_m)
        shoulder = source == 'rift-shoulder'
        w = int(p['belt_smooth_cells']) if not shoulder else 5
        if len(pts) >= w:
            pts = np.stack([ndimage.uniform_filter1d(pts[:, k], w, mode='nearest') for k in (0, 1)], 1)
        _, nrm = _normals(pts)
        probe = float(p['major_half_km'][0]) * km
        lp = sum(land_at(pts[:, 0] + nrm[:, 0] * probe * f, pts[:, 1] + nrm[:, 1] * probe * f).astype(float) for f in (.3, .7, 1.1))
        lm = sum(land_at(pts[:, 0] - nrm[:, 0] * probe * f, pts[:, 1] - nrm[:, 1] * probe * f).astype(float) for f in (.3, .7, 1.1))
        sided_land = ndimage.uniform_filter1d(lp - lm, min(len(pts), 21), mode='nearest')
        style = None
        if source:
            side = np.where(sided_land >= 0, 1., -1.)
            offset = 0.
            style = source
        elif game:
            plus = pts + nrm * (0.4 * probe)
            minus = pts - nrm * (0.4 * probe)
            crust_plus = th_at(*plus.T)
            crust_minus = th_at(*minus.T)
            thick_contact = th_at(*pts.T)
            collision = (np.mean(np.minimum(lp, lm)) > 1.75
                         and np.percentile(thick_contact, 75) >= 42_000)
            style = 'collision' if collision else 'cordillera'
            if not collision and prior_at is not None:
                # A traced contact may be offshore by up to two coarse cells.
                # Look only near the contact, before shifting the belt inland.
                contact_normal = _strike_normals(pts, _arclength(pts), max(96_000., 2 * cell_m))
                probes = (cell_m, 2 * cell_m, 3 * cell_m)
                plus_prior = np.maximum.reduce([prior_at(*(pts + contact_normal * d).T) for d in probes])
                minus_prior = np.maximum.reduce([prior_at(*(pts - contact_normal * d).T) for d in probes])
                coverage = np.maximum.reduce((prior_at(*pts.T), plus_prior, minus_prior))
                if np.mean(coverage > 0.) >= .5:
                    style = FAST_SUBDUCTION_STYLE
            # Collision: uplift the thicker side. Cordillera: stay inland,
            # fading the offset where there is no clear coastal flank.
            if collision:
                side = np.full(len(pts), 1. if np.mean(crust_plus - crust_minus) >= 0. else -1.)
                offset = 19. * km
            elif style == FAST_SUBDUCTION_STYLE:
                inland = np.mean(plus_prior - minus_prior)
                if inland == 0.:
                    inland = np.mean(sided_land)
                side = np.full(len(pts), 1. if inland >= 0. else -1.)
                offset = FAST_SUBDUCTION_HALF_WIDTH_M
                nrm = contact_normal
            else:
                side = np.where(sided_land >= 0, 1., -1.)
                offset = 95. * km * np.clip(np.abs(sided_land) / 2., 0., 1.)
        else:
            side = np.sign(sided_land)
            side[side == 0] = 1.0
            offset = float(p['belt_landward_km']) * km
        pts = pts + nrm * (side * offset)[:, None]
        s = _arclength(pts)
        land_len = float(np.sum(land_at(pts[:, 0], pts[:, 1]).astype(float)[:-1] * np.diff(s)))
        min_land_m = max(130_000. * regional_scale, 1.85 * cell_m) if source else float(p['min_belt_km']) * km
        if land_len < min_land_m:
            continue
        lo, hi = (v * km for v in p['belt_control_km'])
        if shoulder:
            lo, hi = (max(2. * cell_m, v * regional_scale) for v in (160_000., 310_000.))
        cs = [0.0]
        while cs[-1] + lo < s[-1]:
            cs.append(cs[-1] + rng.uniform(lo, hi))
        if s[-1] - cs[-1] < 0.4 * lo and len(cs) > 1:
            cs[-1] = s[-1]
        else:
            cs.append(s[-1])
        cs = np.array(cs)
        ctrl = np.stack([np.interp(cs, s, pts[:, 0]), np.interp(cs, s, pts[:, 1])], 1)
        if len(ctrl) > 2:
            _, cn = _normals(ctrl)
            ctrl[1:-1] += cn[1:-1] * (rng.standard_normal(len(ctrl) - 2) * float(p['belt_jitter']) * np.gradient(cs)[1:-1])[:, None]
        poly = _resample(_mpd(ctrl, rng, float(p['belt_rough']), bv, adaptive=shoulder), bv)
        sv = _arclength(poly)
        side_v = np.sign(np.interp(sv / max(sv[-1], 1.0) * s[-1], s, side)); side_v[side_v == 0] = 1.0
        thick = th_at(*poly.T)
        if style == 'collision':
            poly_normal = _strike_normals(poly, sv, max(100_000., 1.5 * cell_m))
            back = poly + poly_normal * (side_v * 0.45 * probe)[:, None]
            thick = np.maximum(thick, th_at(*back.T))
            thick = ndimage.gaussian_filter1d(thick, max(1., 0.8 * cell_m / bv), mode='nearest')
        belts.append(dict(xz=poly, side=side_v, chain=chain, land_len=land_len, rng_state=chain, style=style, source=source,
                          strength=float(np.mean(str_at(poly[:, 0], poly[:, 1]))), thick=thick))
    major_min_km = float(p['major_min_km']) * (0.70 if game else 1.)
    if belts and not any(b['land_len'] >= major_min_km * km for b in belts):
        max(belts, key=lambda b: b['land_len'])['force_major'] = True
    for b in belts:
        rng = np.random.default_rng([seeds['orogen/belt'], b['chain'], 1])
        shoulder = b['source'] == 'rift-shoulder'
        fast_subduction = b['style'] == FAST_SUBDUCTION_STYLE
        major = (shoulder or fast_subduction or
                 (not b['source'] and (b['land_len'] >= major_min_km * km or b.get('force_major', False))))
        b['cls'] = 1 if major else 2
        lo, hi = p['major_half_km'] if major else p['minor_half_km']
        if major:
            f = np.clip((b['land_len'] / km - major_min_km) / 1200.0, 0.0, 1.0)
            base = (lo + (hi - lo) * (0.35 + 0.65 * f) * rng.uniform(0.75, 1.0)) * km
        else:
            base = rng.uniform(lo, hi) * km
            if b['source']:
                base = max(.85 * cell_m, rng.uniform(85_000., 165_000.) * regional_scale)
                base *= np.clip(0.88 + b['strength'], .9, 1.30)
        sv = _arclength(b['xz'])
        n = _noise1(sv + b['chain'] * 2.3e7, seeds['orogen/along-strike'], [v * km for v in p['belt_width_wavelengths_km']])
        wf = np.clip(1 + float(p['belt_width_var']) * n * 1.8, 0.65, 1.35)
        de = np.minimum(sv, sv[-1] - sv)
        taper = 0.5 + 0.5 * _smoothstep(de / (float(p['belt_end_taper_km']) * km))
        if shoulder:
            base = max(2.1 * cell_m, rng.uniform(205_000., 285_000.) * regional_scale)
            wf = .65 + .35 * wf
            if support_at is not None:
                b['flank'] = _sample_flank(support_at, b['xz'], bv, cell_m)
                wf = (.58 + .94 * b['flank']) * (.84 + .22 * wf)
        b['W0'] = base * wf * taper
        t0, t1 = (v * 1000.0 for v in p['plateau_thick_km'])
        b['plateau'] = (_smoothstep((b['thick'] - t0) / (t1 - t0)) * taper * (1.0 if major else 0.0)).astype(np.float64)
        flo, fhi = p['floor_major_m'] if major else p['floor_minor_m']
        b['floor_base'] = rng.uniform(flo, fhi)
        if b['source']:
            b['floor_base'] += 200. + 500. * b['strength']
        if shoulder:
            b['plateau'][:] = 0.
            b['floor_base'] = rng.uniform(520., 780.)
        elif fast_subduction:
            b['W0'][:] = FAST_SUBDUCTION_HALF_WIDTH_M
            b['plateau'] = _smoothstep((b['thick'] - 35_000.) / 11_000.) * taper
        elif game and major:
            if b['style'] == 'collision':
                b['W0'] *= 0.86
                b['floor_base'] += 170.
                b['plateau'] = _smoothstep((b['thick'] - 39_000.) / 11_000.) * taper
            else:
                b['W0'] *= 1.24
                b['floor_base'] *= 0.76
                b['plateau'] *= 0.30
    return belts, dict(seeds=seeds, sc=sc, km=km, conv=conv, land_at=land_at, str_at=str_at, paths=len(paths), rift=rift,
                       regional_scale=regional_scale if rift is not None else 1., support_at=support_at)


def _belt_scale(b, scale):
    """Scale compressional major belts; keep regional ridges at their design widths."""
    return scale if b['cls'] == 1 and b['source'] != 'rift-shoulder' and b['style'] != FAST_SUBDUCTION_STYLE else 1.0


def _choose_width_scale(belts, land, cell_m, origin_xz_m, p, seeds):
    """Bisect the major-belt width scale so the belt footprint (q > footprint_min) covers target_cover of the land
    (evaluated on the skeleton cell grid). Secondary belts are not scaled; if the cover is still above the band at the
    lowest major scale, the shortest secondary belts are dropped first (user: rather few and wide than many and thin).
    Returns (scale, trials, dropped belt indices)."""
    shape = land.shape
    first = (origin_xz_m[0] + cell_m / 2, origin_xz_m[1] + cell_m / 2)
    wx, wz, wamp = _belt_warp(shape, first, cell_m, p, seeds)
    lo, hi = (float(v) for v in p['width_scale_range'])
    trials = []
    dropped = []

    def cover(scale):
        bl = [dict(xz=b['xz'], W=b['W0'] * _belt_scale(b, scale), floor=np.zeros(len(b['xz'])))
              for i, b in enumerate(belts) if i not in dropped]
        q, _, _ = _belt_fields(bl, shape, first, cell_m, wx, wz, wamp, float(p['floor_edge']),
                                periodic_z=p.get('orogen_style') not in GAME_OROGEN_STYLES)
        c = float((q > float(p['footprint_min']))[land].mean())
        trials.append(dict(scale=float(scale), cover=c, dropped=list(dropped)))
        return c
    target = float(p['target_cover'])
    band_hi = float(p['cover_band'][1])
    minors = sorted((i for i, b in enumerate(belts) if b['cls'] != 1), key=lambda i: belts[i]['land_len'])
    while cover(lo) > band_hi and minors:
        dropped.append(minors.pop(0))
    if cover(hi) <= target:
        return hi, trials, dropped
    if cover(lo) >= target:
        return lo, trials, dropped
    for _ in range(12):
        mid = 0.5 * (lo + hi)
        if cover(mid) < target:
            lo = mid
        else:
            hi = mid
    return 0.5 * (lo + hi), trials, dropped


def build_orogen_network(plate_id, velocities, land, thickness, *, cell_m, origin_xz_m, world_seed, params=None,
                         fast_subduction_prior=None):
    """Return (net, meta) of the v4 orogen network, with primary ranges at level 1.

    In game styles, the optional prior marks fast ocean-to-land subduction on
    the same cell-centre grid as land. Values are in [0, 1], with zero outside
    the overriding continental side of those contacts.
    """
    p = dict(OROGEN_DEFAULTS); p.update(params or {})
    if fast_subduction_prior is not None:
        fast_subduction_prior = np.asarray(fast_subduction_prior, dtype=np.float32)
        if (fast_subduction_prior.shape != land.shape or not np.isfinite(fast_subduction_prior).all()
                or np.any((fast_subduction_prior < 0.) | (fast_subduction_prior > 1.))):
            raise ValueError('fast_subduction_prior must match land and contain finite values in [0, 1]')
    belts, ctx = _belt_lines(plate_id, velocities, land, cell_m, origin_xz_m, world_seed, p, thickness,
                             fast_subduction_prior)
    seeds, km, land_at, str_at = ctx['seeds'], ctx['km'], ctx['land_at'], ctx['str_at']
    scale, trials, dropped = _choose_width_scale(belts, land, cell_m, origin_xz_m, p, seeds) if belts else (1.0, [], [])
    dropped_chains = [int(belts[i]['chain']) for i in dropped]
    belts = [b for i, b in enumerate(belts) if i not in dropped]
    game = p.get('orogen_style') in GAME_OROGEN_STYLES
    vs = float(p['vertex_spacing_km']) * 1000.0
    if game:
        # Continental linework is a guide for the finer raster and terrain noise;
        # it does not need subkilometre vertices in a coarse global skeleton.
        vs = max(vs, min(8000., 0.1 * cell_m))
    lines, passes, gaps_out = [], [], []
    stats = dict(boundary_paths=ctx['paths'], belts=len(belts), major_belts=0, minor_belts=0, ranges=0, range_runs=0,
                 gaps=0, strait_breaks=0, water_gaps=0, passes=0, branches=0, spurs=0, dropped_short=0)
    for bi, b in enumerate(belts):
        b['W'] = b['W0'] * _belt_scale(b, scale)
        uplift = 3200. if b['style'] == 'collision' and b['cls'] == 1 else float(p['plateau_m'])
        b['floor'] = b['floor_base'] + uplift * b['plateau']
        major = b['cls'] == 1
        stats['major_belts' if major else 'minor_belts'] += 1
        rng = np.random.default_rng([seeds['orogen/ranges'], b['chain']])
        Wm = float(np.median(b['W']))
        if major:
            n = int(np.clip(round(2 * Wm / (float(p['major_range_km']) * km)), *p['major_ranges']))
        else:
            n = 2 if 2 * Wm >= float(p['minor_two_ranges_km']) * km and rng.random() < 0.7 else 1
        collision = major and b['style'] == 'collision'
        cordillera = major and b['style'] == 'cordillera'
        fast_subduction = b['style'] == FAST_SUBDUCTION_STYLE
        shoulder = b['source'] == 'rift-shoulder'
        if shoulder:
            n = 3
        elif b['source']:
            n = 1
        if collision:
            n = 3
        elif cordillera:
            n = max(n, 3)
        elif fast_subduction:
            n = 2
        span = float(p['range_span'])
        if fast_subduction:
            span = FAST_SUBDUCTION_RANGE_OFFSET
        fk = np.array([-0.22, 0.24, 0.57]) if collision else (
            np.linspace(-span, span, n) if n > 1 else np.zeros(1))
        if shoulder:
            fk = np.array([-.65, 0., .62])
        if not fast_subduction:
            fk = fk + rng.uniform(-1, 1, n) * float(p['range_offset_jitter'])
        main_k = 0 if collision else int(np.argmin(np.abs(fk) + rng.uniform(0, 0.25, n)))
        cxz = b['xz']; csv = _arclength(cxz)
        cn = (_strike_normals(cxz, csv, max(120_000., Wm * 0.40)) if game else _normals(cxz)[1])
        polys = []
        adaptive_shoulder = shoulder and 'flank' in b
        for k in range(n):
            if fast_subduction:
                # Both crests inherit the same irregular strike of the belt.
                # Independent offsets would move a crest through the plateau.
                variation = 0.
            else:
                nk = _noise1(csv + (b['chain'] * 11 + k) * 3.1e7, seeds['orogen/along-strike'],
                             [v * km for v in p['range_offset_wavelengths_km']])
                variation = float(p['range_offset_var']) * nk * (1.0 if game else 1.8)
            off = (fk[k] + variation) * b['W']
            if collision:
                off *= b['side']
            pts = cxz + cn * off[:, None]
            if adaptive_shoulder and k != 1:
                # The outer ridges respond independently on the two sides.
                lobe = _sample_flank(ctx['support_at'], pts, float(p['belt_vertex_km']) * 1000., cell_m)
                off *= .47 + .65 * lobe
                pts = cxz + cn * off[:, None]
            s = _arclength(pts)
            if fast_subduction:
                poly = _resample(pts, vs)
            else:
                lo, hi = (v * km for v in p['range_control_km'])
                if shoulder:
                    lo, hi = (max(1.5 * cell_m, v * ctx['regional_scale']) for v in (115_000., 225_000.))
                cs = [0.0]
                while cs[-1] + lo < s[-1]:
                    cs.append(cs[-1] + rng.uniform(lo, hi))
                if s[-1] - cs[-1] < 0.4 * lo and len(cs) > 1:
                    cs[-1] = s[-1]
                else:
                    cs.append(s[-1])
                cs = np.array(cs)
                ctrl = np.stack([np.interp(cs, s, pts[:, 0]), np.interp(cs, s, pts[:, 1])], 1)
                if len(ctrl) > 2:
                    _, ccn = _normals(ctrl)
                    ctrl[1:-1] += ccn[1:-1] * (rng.standard_normal(len(ctrl) - 2) * float(p['control_jitter']) * np.gradient(cs)[1:-1])[:, None]
                poly = _mpd(ctrl, rng, float(p['mpd_rough']), vs, adaptive=game)
            sv = _arclength(poly)
            u = np.interp(sv / max(sv[-1], 1.0) * s[-1], s, csv)          # belt arclength of each range vertex
            Wv = np.interp(u, csv, b['W']); side_v = np.sign(np.interp(u, csv, b['side'])); side_v[side_v == 0] = 1.0
            plat = np.interp(u, csv, b['plateau'])
            spacing = (2 * span * Wv / (n - 1)) if n > 1 else Wv
            n1 = _noise1(sv + (b['chain'] * 7 + k) * 1.9e7, seeds['orogen/along-strike'], [v * km for v in p['along_wavelengths_km']])
            n2 = _noise1(sv + (b['chain'] * 7 + k) * 1.9e7 + 5.3e6, seeds['orogen/along-strike'], [v * km for v in p['along_wavelengths_km']])
            hw = float(p['range_half_frac']) * spacing * rng.uniform(0.85, 1.1) * np.clip(1 + float(p['width_var']) * n1 * 1.8, 0.6, 1.4)
            hw = np.minimum(hw, Wv * 0.75)
            st = str_at(poly[:, 0], poly[:, 1])
            a_lo, a_hi = p['range_amp_main'] if k == main_k else p['range_amp_other']
            amp = (rng.uniform(a_lo, a_hi) * (0.65 + 0.35 * st) * np.clip(1 + float(p['amp_var']) * n2 * 1.8, 0.45, 1.35)
                   * (1.0 if major else float(p['minor_amp'])) * (1.0 - float(p['plateau_amp_cut']) * plat))
            steep = hw * rng.uniform(*p['range_steep_ratio'])
            if collision:
                if k == main_k:
                    hw *= 1.20
                    steep *= 0.67
                    amp *= 1.35 + 0.30 * plat
                else:
                    amp *= 0.88
            elif cordillera:
                amp *= 1.27 if k == main_k else 1.16
            elif fast_subduction:
                hw *= .68
                steep *= .68
                amp *= 1.22
            elif shoulder:
                # Flank uplift is narrower and lower than a full continental collision.
                # Maintain saddles without dropping the central ridge back to the plain.
                modulation = .88 + .16 * np.clip(.5 + n2, 0., 1.)
                amp = (1.04 if k == 1 else .66) * modulation
                if k == 1:
                    hw *= 1.40
                    steep *= 1.35
                if adaptive_shoulder:
                    if k == 1:
                        amp *= .82 + .38 * np.interp(u, csv, b['flank'])
                    else:
                        support = np.interp(u, csv, lobe)
                        texture = np.clip(.5 + n2, 0., 1.)
                        mass = _smoothstep((.73 * support + .27 * texture - .16) / .48)
                        amp = .08 + .66 * mass
                        hw *= .57 + .56 * mass
                        steep *= .60 + .45 * mass
            elif b['source']:
                amp *= 1.12
            polys.append(dict(xz=poly, ww=hw, ws=steep, amp=amp, side=side_v, u=u, gaps=[]))
            stats['ranges'] += 1
        # water gaps: all ranges of the belt are lowered at the same belt station
        rw = np.random.default_rng([seeds['orogen/water-gaps'], b['chain']])
        sp = float(p['water_gap_spacing_km']) * km * (1.5 if collision else 1.0)
        if shoulder:
            sp = max(6 * cell_m, 890_000. * ctx['regional_scale'])
        count = int(csv[-1] // sp) + int(csv[-1] > 0.45 * sp and rw.random() < 0.7)
        _, ctan = _normals(cxz)
        for g in range(count):
            u0 = (g + rw.uniform(0.25, 0.75)) / max(count, 1) * csv[-1]
            hwg = rw.uniform(*p['water_gap_half_km']) * km
            depth = (rw.uniform(.22, .40) if shoulder else
                     rw.uniform(*(p['water_gap_depth'] if not (collision or cordillera or fast_subduction) else (0.46, 0.72))))
            stats['water_gaps'] += 1
            ig = int(np.argmin(np.abs(csv - u0)))
            if bool(land_at(cxz[ig, 0], cxz[ig, 1])):     # corridor across the whole belt (platform + hills + crests)
                gaps_out.append((float(cxz[ig, 0]), float(cxz[ig, 1]), float(ctan[ig, 0]), float(ctan[ig, 1]),
                                 max(float(p['water_gap_corridor']) * hwg, float(p['water_gap_corridor_min_km']) * km),
                                 float(b['W'][ig]), float(depth), bi))
            for r in polys:
                sv = _arclength(r['xz'])
                station = u0 + (rw.uniform(-.70, .70) * hwg if shoulder else 0.)
                i = int(np.argmin(np.abs(r['u'] - station)))
                bump = 0.5 * (1 + np.cos(np.pi * np.clip(np.abs(sv - sv[i]) / hwg, 0, 1)))
                r['amp'] = r['amp'] * (1 - depth * bump)
                r['gaps'].append((i, depth))
        # breaks + runs
        for k, r in enumerate(polys):
            rb = np.random.default_rng([seeds['orogen/breaks'], b['chain'], k])
            sv = _arclength(r['xz'])
            keep = land_at(r['xz'][:, 0], r['xz'][:, 1]).astype(bool)
            stats['strait_breaks'] += int(np.sum(np.diff(keep.astype(int)) == -1))
            if adaptive_shoulder and k != 1:
                keep &= r['amp'] >= .24
            g0 = rb.uniform(0.3, 1.0) * float(p['gap_mean_km']) * km
            while not (collision or cordillera or fast_subduction or b['source']) and g0 < sv[-1] - 40 * km:
                gl = rb.uniform(*p['gap_len_km']) * km
                keep &= ~((sv >= g0) & (sv < g0 + gl))
                stats['gaps'] += 1
                g0 += gl + rb.exponential(float(p['gap_mean_km']) * km)
            for r0, r1 in _runs(keep):
                if sv[r1 - 1] - sv[r0] < float(p['min_run_km']) * km:
                    stats['dropped_short'] += 1
                    continue
                seg = slice(r0, r1)
                line = dict(xz=r['xz'][seg].copy(), ww=r['ww'][seg].copy(), ws=r['ws'][seg].copy(), amp=r['amp'][seg].copy(),
                            side=r['side'][seg].copy(), level=1, parent=-1, chain=b['chain'], belt=bi, Wm=Wm)
                _taper(line, float(p['end_taper_km']) * km)
                if adaptive_shoulder:
                    line['branch_reach_scale'] = np.interp(r['u'][seg], csv, b['W']) / max(Wm, 1.)
                li = len(lines)
                lines.append(line)
                stats['range_runs'] += 1
                svr = _arclength(line['xz'])
                for i, depth in r['gaps']:
                    if r0 <= i < r1:
                        passes.append((float(r['xz'][i, 0]), float(r['xz'][i, 1]), float(depth), li, float(svr[i - r0])))
                        stats['passes'] += 1
    mains = len(lines)
    for li in range(mains):
        par = lines[li]
        Wm = par['Wm']
        new = _grow(par, li, seeds['orogen/branches'], p, km, vs, land_at, passes, level=2, spacing=p['branch_spacing_km'],
                    length=lambda r, L, Wm=Wm: r.uniform(*p['branch_len_frac']) * Wm)
        stats['branches'] += len(new)
        for nb in new:
            nb['belt'] = par['belt']
            bi = len(lines)
            lines.append(nb)
            L2 = _arclength(nb['xz'])[-1]
            subs = _grow(nb, bi, seeds['orogen/branches'] ^ 0x5bd1e995, p, km, vs, land_at, [], level=3,
                         spacing=p['sub_spacing_km'], length=lambda r, L, L2=L2: r.uniform(*p['sub_len_frac']) * L2)
            for s_ in subs:
                s_['belt'] = par['belt']
            stats['spurs'] += len(subs)
            lines.extend(subs)
    net = _pack(lines, passes)
    net['line_belt'] = np.array([l['belt'] for l in lines], np.int32)
    boffs = np.cumsum([0] + [len(b['xz']) for b in belts]).astype(np.int64)
    cat = lambda key, dt: (np.concatenate([np.asarray(b[key], np.float64) for b in belts]).astype(dt) if belts else np.zeros(0, dt))
    net.update(belt_offsets=boffs, belt_class=np.array([b['cls'] for b in belts], np.int8),
               belt_chain=np.array([b['chain'] for b in belts], np.int32),
               belt_xz_m=(np.concatenate([b['xz'] for b in belts]) if belts else np.zeros((0, 2))).astype(np.float64).reshape(-1, 2),
               belt_half_width_m=cat('W', np.float32), belt_side=cat('side', np.int8), belt_floor_m=cat('floor', np.float32),
               belt_plateau=cat('plateau', np.float32))
    if fast_subduction_prior is not None:
        net['fast_subduction_belt_ids'] = np.array(
            [i for i, b in enumerate(belts) if b['style'] == FAST_SUBDUCTION_STYLE], dtype=np.int32)
    G = np.asarray(gaps_out, np.float64).reshape(-1, 8)
    net.update(gap_xz_m=G[:, 0:2].copy(), gap_tangent=G[:, 2:4].astype(np.float32), gap_half_m=G[:, 4].astype(np.float32),
               gap_belt_half_m=G[:, 5].astype(np.float32), gap_depth=G[:, 6].astype(np.float32), gap_belt=G[:, 7].astype(np.int32))
    stats['water_gap_corridors'] = int(len(G))
    if ctx['rift'] is not None:
        net['rift_depth_m'] = ctx['rift']
        stats.update(intraplate_belts=sum(b['source'] == 'intraplate' for b in belts),
                     short_compression_belts=sum(b['source'] == 'short-compression' for b in belts),
                     rift_cells_over_25_m=int(np.count_nonzero(ctx['rift'] > 25.)),
                     rift_max_potential_depth_m=float(np.max(ctx['rift'])))
    if p.get('orogen_style') in LONG_OROGEN_STYLES:
        stats['rift_shoulder_belts'] = sum(b['source'] == 'rift-shoulder' for b in belts)
    widths = {}
    for bi, b in enumerate(belts):
        on = land_at(b['xz'][:, 0], b['xz'][:, 1]).astype(bool)
        wv = 2 * b['W'][on] / 1000.0 if on.any() else 2 * b['W'] / 1000.0
        widths[str(bi)] = dict(cls='major' if b['cls'] == 1 else 'secondary', chain=int(b['chain']),
                               length_km=float(_arclength(b['xz'])[-1] / 1000.0), land_length_km=float(b['land_len'] / 1000.0),
                               design_width_km=dict(median=float(np.median(wv)), p10=float(np.percentile(wv, 10)),
                                                    p90=float(np.percentile(wv, 90))),
                               ranges=int(sum(1 for l in lines if l['level'] == 1 and l['belt'] == bi)),
                               plateau_max=float(b['plateau'].max()), floor_m_median=float(np.median(b['floor'])))
        if b['style']:
            widths[str(bi)]['style'] = b['style'] if b['cls'] == 1 or b['source'] else 'secondary'
    meta = dict(algorithm=p.get('orogen_style') or OROGEN_ALGORITHM, params={k: (list(v) if isinstance(v, tuple) else v) for k, v in p.items()},
                size_scale=ctx['sc'], subseeds={k: str(v) for k, v in seeds.items()}, statistics=stats,
                boundary_cells=ctx['conv']['cells'], plate_pairs=ctx['conv']['pairs'], width_scale=float(scale),
                width_scale_trials=trials, width_scale_applies_to='major belts only', dropped_secondary_chains=dropped_chains,
                belts=widths,
                lines=int(len(net['line_level'])), vertices=int(len(net['vertex_amp'])),
                lines_by_level={str(l): int((net['line_level'] == l).sum()) for l in (1, 2, 3)},
                length_km_by_level={str(l): float(_level_length(net, l) / 1000.0) for l in (1, 2, 3)},
                identity=network_identity(net))
    return net, meta


def _belts_of(net):
    o = net['belt_offsets']
    return [dict(xz=net['belt_xz_m'][o[i]:o[i + 1]], W=net['belt_half_width_m'][o[i]:o[i + 1]].astype(np.float64),
                 floor=net['belt_floor_m'][o[i]:o[i + 1]].astype(np.float64)) for i in range(len(o) - 1)]


def _gap_factor(net, shape, first_xz_m, S, cross, seed=0, meander=1.6, meander_wl_m=45000.0, *, periodic_z=True):
    """1 - depth * bump(along-strike distance / half) * fade(across-belt distance / (cross * W)) per water gap (min-combined);
    cosine bumps on the belt-aligned frame of the gap station (no Gaussian). The corridor axis meanders: its along-strike
    position is shifted by meander * half * fbm(across distance), so the gap is a winding valley, not a straight trench.
    None when the net has no gap corridors."""
    if 'gap_xz_m' not in net or not len(net['gap_xz_m']):
        return None
    fr = _fr()
    nz, nx = shape
    x0, z0 = float(first_xz_m[0]), float(first_xz_m[1])
    f = np.ones(shape, np.float32)
    for gi, ((cx, cz), (tx, tz), hw, W, dep) in enumerate(zip(net['gap_xz_m'], net['gap_tangent'].astype(np.float64),
                                                              net['gap_half_m'].astype(np.float64),
                                                              net['gap_belt_half_m'].astype(np.float64), net['gap_depth'].astype(np.float64))):
        reach = cross * W + hw * (1.0 + meander)
        i0 = int(math.floor((cx - reach - x0) / S)); i1 = int(math.ceil((cx + reach - x0) / S))
        k0 = int(math.floor((cz - reach - z0) / S)); k1 = int(math.ceil((cz + reach - z0) / S))
        xi = np.arange(i0, min(i1, i0 + nx - 1) + 1); zi = _row_window(k0, k1, nz, periodic_z)
        sub = np.ix_(zi % nz, xi % nx)
        dx = (x0 + xi * S)[None, :] - cx; dz = (z0 + zi * S)[:, None] - cz
        acr = -dx * tz + dz * tx
        shift = meander * hw * fr.fbm_xz(acr, np.full_like(acr, 1.0e7 * (gi + 1)), seed, (meander_wl_m, meander_wl_m / 2.6), (0.7, 0.3))
        along = np.abs(dx * tx + dz * tz - shift); across = np.abs(acr)
        bump = 0.5 * (1 + np.cos(np.pi * np.clip(along / hw, 0, 1)))
        fade = 1.0 - _smoothstep((across - W) / max((cross - 1.0) * W, 1.0))
        g = (1.0 - dep * bump * fade).astype(np.float32)
        f[sub] = np.minimum(f[sub], g)
    return f


def rasterize_orogen(net, shape, first_xz_m, spacing_m, *, world_seed, params=None, envelope_only=False):
    """v4 relief on a cell-centre grid (periodic). Returns dict(relief_m, footprint q, floor_m, hills_m, envelope, ridged,
    level, belt_id). relief_m = floor + hills + amp_m * envelope * (crest_floor + crest_gain * R); add the lowland base."""
    fr = _fr()
    p = dict(OROGEN_DEFAULTS); p.update(params or {})
    seeds = orogen_seeds(world_seed)
    S = float(spacing_m)
    periodic_z = p.get('orogen_style') not in GAME_OROGEN_STYLES
    if not envelope_only:
        bwx, bwz, bwamp = _belt_warp(shape, first_xz_m, S, p, seeds)
        q, floor, bid = _belt_fields(_belts_of(net), shape, first_xz_m, S, bwx, bwz, bwamp, float(p['floor_edge']),
                                     periodic_z=periodic_z)
        del bwx, bwz
    wamp = float(p['warp_amp_km']) * 1000.0
    wwl = [v * 1000.0 for v in p['warp_wavelengths_km']]
    wx = _noise_grid(('fbm', wamp, None, None, seeds['orogen/warp'], wwl, (0.65, 0.35), False), shape, first_xz_m, S)
    wz = _noise_grid(('fbm', wamp, 51413.0, -23071.0, seeds['orogen/warp'], wwl, (0.65, 0.35), False), shape, first_xz_m, S)
    env, level = _segment_envelope(net, shape, first_xz_m, S, wx, wz, wamp, float(p['profile_exp']),
                                   periodic_z=periodic_z)
    del wx, wz
    if envelope_only:
        return dict(envelope=env, level=level)
    rwl = [v * 1000.0 for v in p['ridged_wavelengths_km']]
    R = _noise_grid(('ridged', seeds['orogen/ridged'], rwl, float(p['ridged_h']), float(p['ridged_gain']),
                     float(p['ridged_offset'])), shape, first_xz_m, S)
    hwl = [v * 1000.0 for v in p['hills_wavelengths_km']]
    H = _noise_grid(('fbm', None, None, None, seeds['orogen/hills'], hwl, (0.6, 0.4), True), shape, first_xz_m, S)
    t = np.clip(q / float(p['hills_band']), 0.0, 1.0)
    bump = _smoothstep(t / 0.5) * (1.0 - (1.0 - float(p['basin_relief'])) * _smoothstep((t - 0.5) / 0.5))
    bump = np.where(q > 0, bump, 0.0)
    hills = (float(p['hills_m']) * bump * (0.2 + 0.8 * H)).astype(np.float32)
    del H, t, bump
    crest = (env * (float(p['crest_floor']) + float(p['crest_gain']) * R)).astype(np.float32)
    gapf = _gap_factor(net, shape, first_xz_m, S, float(p['water_gap_cross']), seeds['orogen/water-gaps'],
                       float(p['water_gap_meander']), periodic_z=periodic_z)
    if gapf is not None:                       # water-gap corridors: crests cut to the gap depth, platform/hills partly lowered
        pf = (1.0 - float(p['water_gap_floor_share']) * (1.0 - gapf)).astype(np.float32)
        floor = (floor * pf).astype(np.float32); hills = (hills * pf).astype(np.float32); crest = (crest * gapf).astype(np.float32)
    relief = (floor + hills + float(p['amp_m']) * crest).astype(np.float32)
    return dict(relief_m=relief, footprint=q, floor_m=floor, hills_m=hills, envelope=env, ridged=R, level=level, belt_id=bid,
                crest=crest)


def build_orogen_mountains(elev, plate_id, velocities, thickness, *, cell_m, origin_xz_m, world_seed, params=None,
                           proxy_m=1500.0, fine_m=2000.0):
    """v4 land elevation = lowland base + box mean (to the skeleton cell) of the 2 km orogen relief. Ocean untouched."""
    e = np.asarray(elev, np.float64)
    land = e > 0
    nz, nx = land.shape
    k = int(round(cell_m / fine_m))
    if abs(k * fine_m - cell_m) > 1e-6:
        raise ValueError('cell size must be a multiple of fine_m')
    p = dict(OROGEN_DEFAULTS); p.update(params or {})
    distribution = p.get('mountain_distribution', 'plate-led')
    from . import plate_relief
    if distribution != 'plate-led' and (distribution not in plate_relief.INTERIOR_RELIEF
                                         or p.get('orogen_style') not in REGIONAL_OROGEN_STYLES):
        raise ValueError('interior mountain distribution needs a regional orogen profile')
    net, meta = build_orogen_network(plate_id, velocities, land, thickness, cell_m=cell_m, origin_xz_m=origin_xz_m,
                                     world_seed=world_seed, params=params)
    base = lowland_base(land, cell_m, world_seed)
    first = (origin_xz_m[0] + fine_m / 2, origin_xz_m[1] + fine_m / 2)
    parts = rasterize_orogen(net, (nz * k, nx * k), first, fine_m, world_seed=world_seed, params=params)
    relief = block_mean(parts['relief_m'].astype(np.float64), k)
    foot = block_mean((parts['footprint'] > float(p['footprint_min'])).astype(np.float64), k) > 0.5
    if distribution != 'plate-led':
        inland, record = plate_relief.inland_provinces(
            land, foot, net.get('rift_depth_m'), cell_m, origin_xz_m, world_seed, distribution)
        net['interior_relief_m'] = inland
        meta['identity'] = network_identity(net)
        meta['interior_relief'] = record
        relief += inland
    out = np.where(land, np.maximum(base + relief, 1.0), e)
    if 'rift_depth_m' in net:
        out = plate_relief.incise_rifts(out, net['rift_depth_m'], land, minimum_m=1.)
    assert ((out > 0) == land).all(), 'orogen mountains changed the land/sea split'
    assert (out[~land] == e[~land]).all()
    meta.update(applied=True, amp_m=float(p['amp_m']), fine_spacing_m=fine_m, proxy_m=float(proxy_m),
                mountain_area_land_fraction=float(foot[land].mean()),
                high_mountain_land_fraction=float((out > proxy_m)[land].mean()),
                target_cover=float(p['target_cover']), cover_band=list(p['cover_band']),
                raster='belt platform floor * smoothstep(x/%g) (x = 1 - d/W on domain-warped coordinates, flat-topped, not Gaussian) '
                       '+ foothill ring of ridged-noise hills + ranges: max-union of segment tent profiles (1-d/w)^%g x ridged multifractal; '
                       'evaluated at %g m and box-averaged to the skeleton cell; no Gaussian profile, no Gaussian blur'
                       % (float(p['floor_edge']), float(p['profile_exp']), fine_m),
                lowland='120 m + 700 m * smoothstep(coast distance / 350 km) + 90 m FFT plains relief, capped 1150 m (as v3)')
    return out, base, net, meta


# Skeleton reinforcement shares the same convergence and ridge domain.
from pathlib import Path

PROFILE = 'asymmetric'                 # Terragenesis PROFILES key: (left .155, right .040, ...) half widths
TRANSFORM_RATIO = 0.3                  # |approach rate| <= ratio * |relative speed| -> transform boundary
BASE_SOFT_START_M = 900.0              # land base saturates smoothly towards BASE_SOFT_LIMIT_M (< mountain proxy)
BASE_SOFT_LIMIT_M = 1200.0
PLAINS_RELIEF_M = 60.0
REINFORCEMENT_SEED_PURPOSES = ('mountain-bend', 'mountain-modulation', 'mountain-rugged', 'plains-relief-broad', 'plains-relief-fine')
REINFORCEMENT_REUSED = (
    ('terrain_pipeline/tectonic.py', ('TectonicConfig', 'initialize', 'evolve', 'surface_fields', 'CrustState'),
     'plate evolution; plate_id / velocities and the convergence sign convention of _boundaries'),
    ('terrain_pipeline/tectonic.py', ('plan', 'connected_ocean'), 'resource pre-check; connected ocean flag'),
    ('terrain_pipeline/skeleton_mountains.py', ('_ribbon', 'PROFILES'),
     'curved asymmetric ridge ribbon profile along a bent centre line (private function imported read-only); '
     'soft-union rule copied from _source_uplift'),
)


def _tg():
    from terrain_pipeline import skeleton_mountains as sm
    return sm._ribbon, sm.PROFILES


def reuse_record(terragenesis_root):
    out = []
    for rel, funcs, role in REINFORCEMENT_REUSED:
        p = Path(terragenesis_root) / rel
        out.append(dict(file=rel, sha256=hashlib.sha256(p.read_bytes()).hexdigest(), functions=list(funcs), role=role))
    return out


def _nb4(mask):
    return np.roll(mask, 1, 0) | np.roll(mask, -1, 0) | np.roll(mask, 1, 1) | np.roll(mask, -1, 1)


def boundary_convergence(plate_id, velocities, sigma=2.0, transform_ratio=TRANSFORM_RATIO):
    """Per boundary cell: convergent / divergent / transform class and convergence strength in [0, 1]."""
    pid = np.asarray(plate_id).astype(np.int64)
    vel = np.asarray(velocities, dtype=np.float64)
    pairs = []
    for axis in (0, 1):
        nb = np.roll(pid, -1, axis=axis)
        m = pid != nb
        pairs.append(np.stack([np.minimum(pid[m], nb[m]), np.maximum(pid[m], nb[m])], axis=1))
    pairs = np.unique(np.concatenate(pairs), axis=0) if pairs else np.zeros((0, 2), int)
    rate = np.full(pid.shape, -np.inf)
    relmag = np.zeros(pid.shape)
    has = np.zeros(pid.shape, bool)
    for a, b in pairs:
        ia, ib = pid == a, pid == b
        band = (ia & _nb4(ib)) | (ib & _nb4(ia))
        s = ndimage.gaussian_filter(ib.astype(np.float64) - ia.astype(np.float64), sigma, mode='wrap')
        gx = (np.roll(s, -1, 1) - np.roll(s, 1, 1)) * 0.5
        gz = (np.roll(s, -1, 0) - np.roll(s, 1, 0)) * 0.5
        norm = np.hypot(gx, gz)
        ok = band & (norm > 1e-9)
        vrel = vel[a] - vel[b]
        r = (vrel[0] * gx + vrel[1] * gz) / np.maximum(norm, 1e-12)
        take = ok & (r > rate)
        rate[take] = r[take]
        relmag[take] = float(np.hypot(*vrel))
        has |= ok
    rate = np.where(has, rate, 0.0)
    conv = has & (rate > transform_ratio * relmag)
    div = has & (rate < -transform_ratio * relmag)
    trn = has & ~conv & ~div
    ref = float(np.percentile(rate[conv], 90)) if conv.any() else 1.0
    strength = np.clip(rate / max(ref, 1e-9), 0, 1) * conv
    return dict(strength=strength, convergent=conv, divergent=div, transform=trn,
                cells=dict(boundary=int(has.sum()), convergent=int(conv.sum()), divergent=int(div.sum()),
                           transform=int(trn.sum())),
                pairs=int(len(pairs)))


def build_belt_shape(strength, land_f, width_cells, cell_m, bend_seed, *, bucket=2, radius=4, length_cells=None,
                     offset_frac=0.15):
    """Union of curved ribbons along the convergent boundary; values in [0, 1] (1 = full crest)."""
    ribbon, profiles = _tg()
    left, right = profiles[PROFILE][:2]
    scale_m = width_cells / (left + right) * cell_m
    length = length_cells or max(8.0, 0.7 * width_cells)
    nz, nx = strength.shape
    weights = np.zeros((nz, nx))
    weighted = np.zeros((nz, nx))
    cand = np.argwhere(strength > 0)
    info = dict(width_cells=float(width_cells), length_cells=float(length), segments=0, candidates=int(len(cand)))
    if not len(cand):
        return weights, info
    order = np.argsort(-strength[cand[:, 0], cand[:, 1]], kind='stable')
    key = (cand[order, 0] // bucket) * (nx // bucket + 2) + cand[order, 1] // bucket
    _, first = np.unique(key, return_index=True)
    sel = cand[order[first]]
    sel = sel[np.lexsort((sel[:, 1], sel[:, 0]))]
    reach = int(math.ceil(0.5 * width_cells + 0.5 * length))
    local_land = ndimage.uniform_filter(land_f, size=min(2 * reach + 1, nz, nx), mode='wrap')
    sel = sel[local_land[sel[:, 0], sel[:, 1]] > 0.03]
    d = np.arange(-radius, radius + 1)
    DX, DZ = np.meshgrid(d, d)
    gauss = np.exp(-(DX ** 2 + DZ ** 2) / (2 * (radius / 1.5) ** 2))
    half = min(int(math.ceil(max(0.6 * length, width_cells))) + 2, (min(nz, nx) - 1) // 2)
    dw = np.arange(-half, half + 1)
    WX, WZ = np.meshgrid(dw, dw)
    X, Z = WX * cell_m, WZ * cell_m
    rng = np.random.default_rng(bend_seed)
    probe = max(2.0, 0.5 * width_cells)
    offset = offset_frac * width_cells
    for z0, x0 in sel:
        wm = (strength[np.ix_((z0 + d) % nz, (x0 + d) % nx)] > 0) * gauss
        sw = wm.sum()
        if sw <= 0:
            continue
        mx, mz = (wm * DX).sum() / sw, (wm * DZ).sum() / sw
        cxx, czz = (wm * (DX - mx) ** 2).sum() / sw, (wm * (DZ - mz) ** 2).sum() / sw
        cxz = (wm * (DX - mx) * (DZ - mz)).sum() / sw
        theta = 0.5 * math.atan2(2 * cxz, cxx - czz)
        nxl, nzl = -math.sin(theta), math.cos(theta)          # left normal of the ribbon (wide slope side)
        px, pz = x0 + mx, z0 + mz

        def land_side(sign):
            return sum(land_f[int(round(pz + sign * nzl * probe * k)) % nz, int(round(px + sign * nxl * probe * k)) % nx]
                       for k in (0.5, 1.0, 1.5))
        if land_side(-1) > land_side(1):
            theta += math.pi
            nxl, nzl = -nxl, -nzl
        cx, cz = px + nxl * offset, pz + nzl * offset
        xc, zc = int(round(cx)), int(round(cz))
        curve = dict(start_x_m=(cx - xc - math.cos(theta) * 0.4 * length) * cell_m,
                     start_z_m=(cz - zc - math.sin(theta) * 0.4 * length) * cell_m,
                     angle_rad=theta, length_m=length * cell_m, bend_m=length * cell_m * 0.10 * rng.uniform(-1, 1),
                     width_factor=1.0, level=1, attach_t=0.0)
        s = float(strength[z0, x0])
        u = ribbon(X, Z, curve, PROFILE, scale_m) * (0.55 + 0.45 * s)
        idx = ((zc + WZ) % nz, (xc + WX) % nx)
        np.add.at(weights, idx, u ** 8)
        np.add.at(weighted, idx, u ** 9)
        info['segments'] += 1
    return np.divide(weighted, weights, out=np.zeros_like(weights), where=weights > 1e-300), info


def _smooth_compress(e, land, sigma=1.5):
    num = ndimage.gaussian_filter(np.where(land, e, 0.0), sigma, mode='wrap')
    den = ndimage.gaussian_filter(land.astype(np.float64), sigma, mode='wrap')
    sm = np.where(land, num / np.maximum(den, 1e-9), e)
    span = BASE_SOFT_LIMIT_M - BASE_SOFT_START_M
    sat = BASE_SOFT_START_M + span * (1 - np.exp(-np.maximum(sm - BASE_SOFT_START_M, 0) / span))
    return np.where(land, np.where(sm > BASE_SOFT_START_M, sat, sm), e)


def _plains_relief(land, world_seed, amplitude=PLAINS_RELIEF_M):
    from terrain_pipeline.world_skeleton import periodic_noise
    pad = 8
    dist = ndimage.distance_transform_edt(np.pad(land, pad, mode='wrap'))[pad:-pad, pad:-pad] if not land.all() \
        else np.full(land.shape, 99.0)
    ramp = np.clip((dist - 1) / 4.0, 0, 1)
    noise = (0.65 * periodic_noise(land.shape, derive_subseed(world_seed, 'plains-relief-broad'), exponent=2.6)
             + 0.35 * periodic_noise(land.shape, derive_subseed(world_seed, 'plains-relief-fine'), exponent=1.2))
    return amplitude * noise * ramp


def belt_width_cells(mask):
    """Approximate belt thickness in cells: 2*EDT-1 on medial-axis cells (EDT local maxima)."""
    if not mask.any():
        return dict(median=0.0, mean=0.0)
    pad = 6
    edt = ndimage.distance_transform_edt(np.pad(mask, pad, mode='wrap'))[pad:-pad, pad:-pad]
    medial = mask & (edt >= ndimage.maximum_filter(edt, size=3, mode='wrap') - 1e-9)
    w = 2 * edt[medial] - 1
    return dict(median=float(np.median(w)), mean=float(w.mean()))


def enhance_mountains(elev, plate_id, velocities, *, cell_m, world_seed, target_fraction, proxy_m=1500.0,
                      width_candidates=(7, 9, 11, 14, 18, 24), pref_amp_m=5200.0, cap_amp_m=7500.0, min_width_cells=3.5):
    from terrain_pipeline.world_skeleton import periodic_noise
    e = np.asarray(elev, dtype=np.float64)
    land = e > 0
    seeds = {p: derive_subseed(world_seed, p) for p in REINFORCEMENT_SEED_PURPOSES}
    meta = dict(method='plate-boundary ribbons (convergent only) + smoothed saturated base + plains relief',
                subseeds=seeds, target_land_fraction=float(target_fraction), proxy_m=float(proxy_m))
    if not land.any() or target_fraction <= 0:
        meta['applied'] = False
        return e.copy(), meta
    conv = boundary_convergence(plate_id, velocities)
    meta['boundary_cells'] = conv['cells']
    meta['plate_pairs'] = conv['pairs']
    base = _smooth_compress(e, land)
    relief = _plains_relief(land, world_seed)
    low = np.where(land, np.maximum(base + relief, 1.0), e)
    mod = np.clip(1 + 0.22 * periodic_noise(e.shape, seeds['mountain-modulation'], exponent=3.0), 0.55, 1.35)
    rug = np.clip(periodic_noise(e.shape, seeds['mountain-rugged'], exponent=1.4), -1.5, 1.5)
    land_f = land.astype(np.float64)

    def fraction(shape, amp):
        return float(((low + amp * shape) > proxy_m)[land].mean())

    def solve(shape, hi):
        if fraction(shape, hi) < target_fraction:
            return hi
        lo = 0.0
        for _ in range(40):
            mid = 0.5 * (lo + hi)
            lo, hi = (mid, hi) if fraction(shape, mid) < target_fraction else (lo, mid)
        return hi

    trials, chosen = [], None
    for width in width_candidates:
        belt, info = build_belt_shape(conv['strength'], land_f, width, cell_m, seeds['mountain-bend'])
        shape = belt * mod * (1 + 0.15 * rug)
        amp = solve(shape, cap_amp_m)
        frac = fraction(shape, amp)
        bw = belt_width_cells(((low + amp * shape) > proxy_m) & land)
        trial = dict(info, amp_m=float(amp), land_fraction=frac, belt_width_median_cells=bw['median'],
                     belt_width_mean_cells=bw['mean'], reached=bool(abs(frac - target_fraction) <= 0.0015))
        trials.append(trial)
        if chosen is None and trial['reached'] and amp <= pref_amp_m and bw['median'] >= min_width_cells:
            chosen = (trial, shape, amp)
            break
        trial['_shape'] = shape
    if chosen is None:                    # nothing met every preference: smallest deviation, then thicker belt
        pick = min(trials, key=lambda t: (round(abs(t['land_fraction'] - target_fraction), 4), -t['belt_width_median_cells']))
        chosen = (pick, pick['_shape'], pick['amp_m'])
    trial, shape, amp = chosen
    for t in trials:
        t.pop('_shape', None)
    out = np.where(land, np.maximum(low + amp * shape, 1.0), e)
    assert ((out > 0) == land).all(), 'mountain enhancement changed the land/sea split'
    assert (out[~land] == e[~land]).all()
    meta.update(applied=True, chosen_width_cells=trial['width_cells'], amp_m=float(amp), width_trials=trials,
                segments=trial['segments'], land_fraction_after=float(((out > proxy_m)[land]).mean()),
                belt_width_median_cells=trial['belt_width_median_cells'], plains_relief_m=PLAINS_RELIEF_M,
                base_saturation_m=[BASE_SOFT_START_M, BASE_SOFT_LIMIT_M])
    return out, meta
