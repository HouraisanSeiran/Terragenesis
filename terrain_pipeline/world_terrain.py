"""CPU world generation with the approved mountain-group surface.

The saved orogen geometry supplies the regional input. Frozen islands are composed
first, then complete belts are rebuilt by world_mountain_stage on an immutable
baseline. Coarse erosion and irregular-graph hydrology run once on that result.
Terrain Diffusion remains the optional local 30 m backend. Retired final terrain
modes are archived in legacy-code/mountain-default-switch-20261114/backend.
"""
from __future__ import annotations

import hashlib
import json
import sys
import time
from pathlib import Path

import numpy as np
from numba import njit
from scipy import ndimage as nd

from .world_config import derive_subseed
from . import world_graph_hydrology as gh

SCHEMA = 'terragenesis-fast-relief-v1'
ALGORITHM = 'dream-fast-relief-4-mountain-group'
SPACING_M = 2000.0
MIN_FREE_BYTES = 2 * 2 ** 30
SKELETON_KEYS = ('elevation_m', 'crust_thickness_m', 'continental_fraction', 'ocean_connected', 'plate_id')
SUBSEED_PURPOSES = ('fast-relief/coast', 'fast-relief/ridge', 'fast-relief/warp', 'fast-relief/lowland', 'fast-relief/mesh',
                    'fast-relief-2/gullies')  # Stable existing noise namespace; not a selectable algorithm version.
TG_FILES = gh.TG_FILES + (
    'terrain_pipeline/procedural_mountain_erosion.py',
    'terrain_pipeline/skeleton_mountains.py', 'diffusion/geographic_noise.py',
    'terrain_pipeline/world_skeleton.py', 'terrain_pipeline/world_terrain_io.py',
    'terrain_pipeline/world_tile_state.py', 'terrain_pipeline/world_terrain_processes.py',
)

DEFAULTS = dict(
    spacing_m=SPACING_M,
    water_spinup_years=2, water_output_years=1, river_min_mean_q_m3_s=2.0,
    river_active_q_m3_s=0.001, river_seasonal_months=2,
    coast_noise_amp_m=250.0, coast_wavelengths_km=(90.0, 36.0, 14.0), coast_weights=(0.55, 0.3, 0.15),
    base_m=800.0, uplift_threshold_m=850.0, gain_u=0.24, gain_t=118.0, thickness_ref_m=35000.0, thickness_min_km=-5.0,
    belt_lo_m=1000.0, belt_span_m=900.0,
    ridge_amp=0.30, ridge_wavelengths_km=(46.0, 19.0), ridge_weights=(0.65, 0.35), ridge_centre=0.55,
    warp_wavelength_km=70.0, warp_amp_km=14.0,
    coast_ramp_km=30.0, lowland_amp_m=45.0, lowland_wavelengths_km=(70.0, 28.0),
    land_min_m=2.0, ocean_max_m=-5.0, ocean_speck_nodes=30, land_speck_nodes=3,
    erosion_iterations=20, erosion_k=1.6e-2, erosion_area_exp=0.5, erosion_max_f=None, diffusion=0.0, diffusion_sigma=0.8,
    river_lo_km2=400.0, river_hi_km2=1200.0, slope_split=0.008, depth_min_m=60.0, lake_area_min_km2=300.0, breach_passes=4,
    smooth_rivers=True, hillslope='talus', talus_slope=0.5, talus_rate=0.25, talus_passes=2,
    gully_scale=12.0, gully_gain=7.0, gully_strength=1.0, gully_env_min=0.02,
    lake_forbid_env=0.10, lake_min_catch_km2=3000.0,
    lake_water_depth_min_m=5.0, lake_water_min_cells=6, lake_water_catchment_ratio=2.0,
)


# ------------------------------------------------------------------ small utilities
def canonical(value):
    return json.dumps(value, sort_keys=True, separators=(',', ':'), allow_nan=False)


def identity_of(manifest):
    return hashlib.sha256(canonical({k: v for k, v in manifest.items() if k != 'identity'}).encode()).hexdigest()


def file_sha(path):
    h = hashlib.sha256()
    with open(path, 'rb') as f:
        for block in iter(lambda: f.read(1 << 20), b''):
            h.update(block)
    return h.hexdigest()


def write_json(path, value):
    Path(path).write_text(json.dumps(value, ensure_ascii=False, separators=(',', ':'), allow_nan=False), encoding='utf-8')


def memory_guard(min_free_bytes=MIN_FREE_BYTES):
    from .world_runtime import available_memory_bytes
    avail = available_memory_bytes()
    if avail < min_free_bytes:
        raise MemoryError('only %.2f GiB available, need >= %.2f GiB; nothing was started' % (avail / 2 ** 30, min_free_bytes / 2 ** 30))
    return avail


def peak_memory_mb():
    try:
        import psutil
        mi = psutil.Process().memory_info()
        return float(getattr(mi, 'peak_wset', mi.rss)) / 2 ** 20
    except ImportError:
        return float('nan')


def smoothstep(x):
    x = np.clip(x, 0.0, 1.0)
    return x * x * (3.0 - 2.0 * x)


# ------------------------------------------------------------------ coordinate-addressed noise
def _lattice(a, b, seed):
    with np.errstate(over='ignore'):
        q = a.astype(np.uint64) * np.uint64(0x9e3779b185ebca87) ^ b.astype(np.uint64) * np.uint64(0xc2b2ae3d27d4eb4f) ^ np.uint64(seed)
        q = (q ^ (q >> np.uint64(30))) * np.uint64(0xbf58476d1ce4e5b9)
        q = (q ^ (q >> np.uint64(27))) * np.uint64(0x94d049bb133111eb)
        q ^= q >> np.uint64(31)
    return (q >> np.uint64(11)).astype(np.float64) / 2 ** 53 * 2 - 1


def noise_xz(x_m, z_m, seed, wavelength_m, period_x_m=None):
    """Smooth value noise in [-1, 1] at absolute metric coordinates (arrays broadcast to a common shape).

    With ``period_x_m`` the noise repeats exactly in x: the x wavelength becomes period/round(period/wavelength)
    and lattice columns are taken modulo that count (game track, east-west wrapped worlds)."""
    if period_x_m:
        return _noise_xz_periodic(x_m, z_m, seed, wavelength_m, float(period_x_m))
    xx = np.asarray(x_m, np.float64) / wavelength_m
    zz = np.asarray(z_m, np.float64) / wavelength_m
    ix, iz = np.floor(xx).astype(np.int64), np.floor(zz).astype(np.int64)
    fx, fz = xx - ix, zz - iz
    fx, fz = fx * fx * (3 - 2 * fx), fz * fz * (3 - 2 * fz)
    return ((1 - fz) * ((1 - fx) * _lattice(ix, iz, seed) + fx * _lattice(ix + 1, iz, seed))
            + fz * ((1 - fx) * _lattice(ix, iz + 1, seed) + fx * _lattice(ix + 1, iz + 1, seed)))


def _noise_xz_periodic(x_m, z_m, seed, wavelength_m, period_x_m):
    cols = max(1, int(round(period_x_m / wavelength_m)))
    xx = np.asarray(x_m, np.float64) / (period_x_m / cols)
    zz = np.asarray(z_m, np.float64) / wavelength_m
    ix, iz = np.floor(xx).astype(np.int64), np.floor(zz).astype(np.int64)
    fx, fz = xx - ix, zz - iz
    fx, fz = fx * fx * (3 - 2 * fx), fz * fz * (3 - 2 * fz)
    ia, ib = np.mod(ix, cols), np.mod(ix + 1, cols)
    return ((1 - fz) * ((1 - fx) * _lattice(ia, iz, seed) + fx * _lattice(ib, iz, seed))
            + fz * ((1 - fx) * _lattice(ia, iz + 1, seed) + fx * _lattice(ib, iz + 1, seed)))


def fbm_xz(x_m, z_m, seed, wavelengths_m, weights, ridged=False, period_x_m=None):
    total = 0.0
    for k, (wl, w) in enumerate(zip(wavelengths_m, weights)):
        n = noise_xz(x_m, z_m, (seed + 0x9E3779B97F4A7C15 * (k + 1)) % (1 << 64), wl, period_x_m)
        total = total + w * ((1.0 - np.abs(n)) if ridged else n)
    return total


def blocked_grid(shape, first, spacing, fn, rows=256, dtype=np.float32):
    """Evaluate ``fn(x[1,nx], z[nrows,1])`` over the grid in row blocks (bounds temporaries on large worlds)."""
    out = np.empty(shape, dtype)
    x = (first[0] + np.arange(shape[1]) * spacing)[None, :]
    for r0 in range(0, shape[0], rows):
        z = (first[1] + np.arange(r0, min(r0 + rows, shape[0])) * spacing)[:, None]
        out[r0:r0 + z.shape[0]] = fn(x, z)
    return out


# ------------------------------------------------------------------ skeleton
def load_skeleton(path, expected_identity=None, strict=True):
    """Read the skeleton npz. Identity and per-array hashes are verified when the manifest allows; the result says what was."""
    with np.load(path, allow_pickle=False) as z:
        raw = z['manifest_json']
        if raw.shape != () or raw.dtype.kind != 'U':
            raise ValueError('Invalid manifest_json')
        m = json.loads(raw.item())
        fields = {k: np.asarray(z['final/' + k]) for k in SKELETON_KEYS if 'final/' + k in z.files}
    computed = identity_of(m)
    identity_ok = computed == m.get('identity')
    if expected_identity is not None and m.get('identity') != expected_identity:
        raise ValueError('skeleton identity differs from the expected one')
    if strict and not identity_ok and expected_identity is not None:
        raise ValueError('skeleton manifest identity does not recompute')
    arrays_ok = True
    for k, a in fields.items():
        spec = (m.get('arrays') or {}).get('final/' + k)
        if isinstance(spec, dict) and 'sha256' in spec:
            if hashlib.sha256(np.ascontiguousarray(a).tobytes(order='C')).hexdigest() != spec['sha256']:
                arrays_ok = False
        else:
            arrays_ok = False
    cfg = m['config']
    for need in ('elevation_m', 'crust_thickness_m'):
        if need not in fields:
            raise ValueError('skeleton lacks final/' + need)
    ridges = ridge_meta = None
    if m.get('ridge_network'):                       # dream-world-skeleton-3: vector ridge network (hash-checked)
        from . import mountain_ridges as rn
        ridges, _ = rn.load_network(path)
        ridge_meta = m['ridge_network']
    return dict(fields=fields, identity=str(m['identity']), identity_recomputes=bool(identity_ok), arrays_verified=bool(arrays_ok),
                cell_m=float(cfg['cell_size_m']), origin_xz_m=(float(cfg['origin_x_m']), float(cfg['origin_z_m'])),
                world_seed=int(cfg['world_seed']), shape=tuple(fields['elevation_m'].shape), path=str(path),
                algorithm=m.get('algorithm'), ridges=ridges, ridge_meta=ridge_meta)


def grid_of(sk, spacing=SPACING_M):
    nz, nx = sk['shape']
    cell = sk['cell_m']
    shape = (int(round(nz * cell / spacing)), int(round(nx * cell / spacing)))
    if abs(shape[0] * spacing - nz * cell) > 1e-6 or abs(shape[1] * spacing - nx * cell) > 1e-6:
        raise ValueError('skeleton extent is not a whole number of grid cells')
    first = (sk['origin_xz_m'][0] + spacing / 2, sk['origin_xz_m'][1] + spacing / 2)
    return shape, first


def upsample(a, shape, spacing, cell, order=3, rows=128):
    """Cell-centre aligned spline resample of a periodic skeleton field onto the target grid (wrap padding)."""
    pad = 4
    p = np.pad(np.asarray(a, np.float64), pad, mode='wrap')
    if order > 1:
        p = nd.spline_filter(p, order=order)
    xs = (np.arange(shape[1]) + .5) * spacing / cell - .5 + pad
    out = np.empty(shape, np.float32)
    for r0 in range(0, shape[0], rows):
        zs = (np.arange(r0, min(r0 + rows, shape[0])) + .5) * spacing / cell - .5 + pad
        zz, xx = np.meshgrid(zs, xs, indexing='ij')
        out[r0:r0 + zs.size] = nd.map_coordinates(p, [zz, xx], order=order, mode='nearest', prefilter=False)
    return out


# ------------------------------------------------------------------ terrain
def subseeds_for(world_seed, purposes=SUBSEED_PURPOSES):
    return {name: derive_subseed(world_seed, name) for name in purposes}


def upsample_limited(a, shape, spacing, cell, rows=128):
    """Bicubic upsample clamped to the min/max of the 2x2 skeleton cells around each sample (no spline over/undershoot).

    The plain bicubic spline rings next to sharp skeleton steps (flat plain cell next to a mountain cell): it digs a narrow
    trough of ~100 m parallel to the mountain front, which the v1 hydrology kept as a long thin lake."""
    out = upsample(a, shape, spacing, cell, 3, rows)
    pad = 4
    p = np.pad(np.asarray(a, np.float64), pad, mode='wrap')
    xs = (np.arange(shape[1]) + .5) * spacing / cell - .5 + pad
    zs = (np.arange(shape[0]) + .5) * spacing / cell - .5 + pad
    ix = np.floor(xs).astype(np.int64); iz = np.floor(zs).astype(np.int64)
    for r0 in range(0, shape[0], rows):
        block = out[r0:r0 + rows]
        block_iz = iz[r0:r0 + rows]
        c = [p[np.ix_(block_iz + a0, ix + b0)] for a0 in (0, 1) for b0 in (0, 1)]
        lo = np.minimum(np.minimum(c[0], c[1]), np.minimum(c[2], c[3]))
        hi = np.maximum(np.maximum(c[0], c[1]), np.maximum(c[2], c[3]))
        block[:] = np.clip(block, lo, hi)
    return out


def period_x_of(p, shape):
    """East-west period of a wrapped world (game track ``periodic_x``), else None. The grid spans exactly one period."""
    return float(shape[1]) * float(p['spacing_m']) if p.get('periodic_x') else None


def _label_wrap_x(mask):
    """nd.label with the first and last columns joined (4-neighbour across the east-west seam)."""
    lab, n = nd.label(mask)
    if n == 0:
        return lab, n
    a, b = lab[:, 0], lab[:, -1]
    both = (a > 0) & (b > 0)
    parent = list(range(n + 1))

    def root(i):
        while parent[i] != i:
            parent[i] = parent[parent[i]]
            i = parent[i]
        return i
    for u, v in zip(a[both].tolist(), b[both].tolist()):
        ru, rv = root(u), root(v)
        if ru != rv:
            parent[max(ru, rv)] = min(ru, rv)
    roots = np.array([root(i) for i in range(n + 1)])
    uniq, compact = np.unique(roots, return_inverse=True)      # root 0 (background) stays 0
    return compact.reshape(-1)[lab], int(uniq.size - 1)


def _edt_wrap_x(mask, pad):
    """Euclidean distance transform with the east-west seam joined (exact for distances below ``pad`` cells)."""
    pad = max(1, min(int(pad), mask.shape[1]))
    wide = np.pad(mask, ((0, 0), (pad, pad)), mode='wrap')
    return nd.distance_transform_edt(wide)[:, pad:-pad]


def _speck_node_threshold(spacing_m, anchor_nodes, anchor_spacing_m=SPACING_M):
    """Convert an area cutoff (nodes at the 2 km anchor) into a node count at ``spacing_m``."""
    import math
    area = float(anchor_nodes) * float(anchor_spacing_m) ** 2
    return max(1, int(math.ceil(area / (float(spacing_m) ** 2))))


def _coast(su, oc_up, shape, first, S, p, seeds):
    wl = [v * 1000.0 for v in p['coast_wavelengths_km']]
    period = period_x_of(p, shape)
    label = _label_wrap_x if period else nd.label
    coast = blocked_grid(shape, first, S, lambda x, z: p['coast_noise_amp_m'] * fbm_xz(
        x, z, seeds['fast-relief/coast'], wl, p['coast_weights'], period_x_m=period))
    land = (su + coast) > 0
    land |= (su <= 0) & ~oc_up
    ocean_cut = _speck_node_threshold(S, int(p['ocean_speck_nodes']))
    land_cut = _speck_node_threshold(S, int(p.get('land_speck_nodes', 3)))
    lab, n = label(~land)
    if n:
        sizes = np.bincount(lab.ravel())
        # A wrapped world has no east/west rim: only the north/south edges are open.
        rim = np.unique(np.concatenate([lab[0], lab[-1]] if period else [lab[0], lab[-1], lab[:, 0], lab[:, -1]]))
        small = sizes < ocean_cut; small[0] = False
        small[rim] = False
        land |= small[lab]
    del lab
    lab, n = label(land)
    if n:
        sizes = np.bincount(lab.ravel())
        land &= ~(sizes < land_cut)[lab]
    return land


def gully_detail(h, env, R, shape, first, S, p, seed, period_x_m=None):
    """Terragenesis directional-gullies-v1 on the mountain cells, evaluated in coordinates compressed by gully_scale (its fixed
    1.2/0.6/0.3 km octaves become 14/7/3.6 km at the default scale, above the 4 km Nyquist length of the 2 km grid)."""
    root = str(gh.terragenesis_root())             # path only: importing irregular_drainage would need numba
    if root not in sys.path:
        sys.path.append(root)
    from terrain_pipeline import procedural_mountain_erosion as pme
    k = float(p['gully_scale'])
    if period_x_m:
        wide = np.pad(np.asarray(h, np.float64), ((0, 0), (1, 1)), mode='wrap')
        gz, gx = np.gradient(wide, S)
        gz, gx = gz[:, 1:-1], gx[:, 1:-1]
    else:
        gz, gx = np.gradient(np.asarray(h, np.float64), S)
    mask = env > float(p['gully_env_min'])
    idx = np.flatnonzero(mask.ravel())
    out = np.zeros(h.size, np.float64)
    if idx.size == 0:
        return out.reshape(shape).astype(np.float32), 0
    zi, xi = np.divmod(idx, shape[1])
    x = first[0] + xi * S; z = first[1] + zi * S
    target = np.clip(2.0 * R.ravel()[idx] - 1.0, -1.0, 1.0)
    fade = smoothstep(env.ravel()[idx] / 0.15)
    step = pme.MAX_SAMPLES
    for a in range(0, idx.size, step):
        b = min(a + step, idx.size)
        d = pme.directional_detail(x[a:b] / k, z[a:b] / k, h.ravel()[idx[a:b]], gx.ravel()[idx[a:b]] * k, gz.ravel()[idx[a:b]] * k,
                                   target[a:b], world_seed=int(seed), strength=float(p['gully_strength']))
        out[idx[a:b]] = d * float(p['gully_gain']) * fade[a:b]
    if period_x_m:
        # The gully noise is not periodic: across a band before the seam blend towards the same detail
        # evaluated one period west, which is what the first columns use, so the seam is continuous.
        band = min(shape[1], GULLY_SEAM_BAND_CELLS)
        sel = np.flatnonzero(xi >= shape[1] - band)
        for a in range(0, sel.size, step):
            j = sel[a:a + step]; i = idx[j]
            d = pme.directional_detail((x[j] - period_x_m) / k, z[j] / k, h.ravel()[i], gx.ravel()[i] * k, gz.ravel()[i] * k,
                                       target[j], world_seed=int(seed), strength=float(p['gully_strength']))
            t = smoothstep((xi[j] - (shape[1] - band) + 1) / band)
            out[i] = (1 - t) * out[i] + t * d * float(p['gully_gain']) * fade[j]
    return out.reshape(shape).astype(np.float32), int(idx.size)


GULLY_SEAM_BAND_CELLS = 8


def build_terrain(sk, params=None, log=None):
    """Build the bound orogen INPUT for mountain-group reconstruction, not the final mountain surface."""
    from . import mountain_ridges as rn
    rmeta = sk.get('ridge_meta') or {}
    if not sk.get('ridges') or 'belt_offsets' not in sk['ridges']:
        raise ValueError('skeleton has no orogen belts (needs dream-world-skeleton-4, --ridges orogen)')
    p = dict(DEFAULTS); p.update(params or {})
    for name, low, high in (('water_spinup_years', 1, 5), ('water_output_years', 1, 3), ('river_seasonal_months', 1, 12)):
        value = p[name]
        if isinstance(value, bool) or not isinstance(value, (int, np.integer)) or not low <= value <= high:
            raise ValueError(name + ' must be an integer in [%d,%d]' % (low, high))
    for name in ('river_min_mean_q_m3_s', 'river_active_q_m3_s'):
        if not np.isfinite(p[name]) or p[name] < 0:
            raise ValueError(name + ' must be finite and nonnegative')
    S = float(p['spacing_m'])
    shape, first = grid_of(sk, S)
    seeds = subseeds_for(sk['world_seed'])
    cell = sk['cell_m']
    t0 = time.perf_counter()
    source_bed = sk['fields']['elevation_m']
    inland = sk['ridges'].get('interior_relief_m') if p.get('candidate_landforms', False) else None
    if inland is not None:
        # Interior morphology is applied before erosion, after coast and island composition.
        source_bed = source_bed - inland
    su = upsample_limited(source_bed, shape, S, cell)
    th = upsample(sk['fields']['crust_thickness_m'], shape, S, cell, 1)
    if 'ocean_connected' in sk['fields']:
        oc_up = upsample(sk['fields']['ocean_connected'].astype(np.float32), shape, S, cell, 1) > 0.5
    else:
        oc_up = su <= 0
    land_sk = np.asarray(sk['fields']['elevation_m']) > 0
    base = upsample_limited(rn.lowland_base(land_sk, cell, sk['world_seed']), shape, S, cell)
    t_up = time.perf_counter() - t0
    t0 = time.perf_counter()
    period = period_x_of(p, shape)
    land = _coast(su, oc_up, shape, first, S, p, seeds)
    ocean = ~land
    t_coast = time.perf_counter() - t0
    t0 = time.perf_counter()
    parts = rn.rasterize_orogen(sk['ridges'], shape, first, S, world_seed=sk['world_seed'], params=rmeta.get('params'))
    env, R, q = parts['envelope'], parts['ridged'], parts['footprint']
    t_raster = time.perf_counter() - t0
    t0 = time.perf_counter()
    lmin = float(p['land_min_m'])
    if period:
        dist_m = _edt_wrap_x(land, np.ceil(float(p['coast_ramp_km']) * 1000.0 / S) + 2).astype(np.float32) * S
    else:
        dist_m = nd.distance_transform_edt(land).astype(np.float32) * S
    ramp = smoothstep(dist_m / (float(p['coast_ramp_km']) * 1000.0))
    lwl = [v * 1000.0 for v in p['lowland_wavelengths_km']]
    low = blocked_grid(shape, first, S, lambda x, z: fbm_xz(x, z, seeds['fast-relief/lowland'], lwl, (0.65, 0.35),
                                                           period_x_m=period))
    belt = smoothstep(q / 0.15).astype(np.float32)
    h = lmin + (base - lmin) * ramp + float(p['lowland_amp_m']) * ramp * (1.0 - belt) * low + parts['relief_m']
    del low
    gul, gul_n = gully_detail(h, env, R, shape, first, S, p, seeds['fast-relief-2/gullies'], period_x_m=period)
    h = h + gul
    land_h = np.maximum(h, lmin)
    ocean_h = np.minimum(su, float(p['ocean_max_m']))
    elevation = np.where(land, land_h, ocean_h).astype(np.float32)
    t_relief = time.perf_counter() - t0
    timing = dict(upsample_s=t_up, coast_s=t_coast, raster_s=t_raster, relief_s=t_relief)
    if log:
        log(dict(stage='mountain-base', **timing, gully_nodes=gul_n))
    fp_min = float((rmeta.get('params') or {}).get('footprint_min', 0.02))
    return dict(elevation=elevation, ocean=ocean, belt=belt, envelope=env, footprint=q, mountain_area=(q > fp_min) & land,
                belt_id=parts['belt_id'], level=parts['level'], lake_forbid=(env > float(p['lake_forbid_env'])) & land,
                skeleton_up=su, thickness_up=th, shape=shape, first=first, seeds=seeds, params=p, gully_nodes=gul_n,
                gully_abs_max_m=float(np.abs(gul).max()), timing=timing)


# ------------------------------------------------------------------ coarse erosion on the irregular graph
@njit(cache=True)
def _incise_in_receiver_order(height, fixed, receiver, order, factor):
    for node in order:
        target = receiver[node]
        if target >= 0 and not fixed[node] and height[node] > height[target]:
            height[node] = (height[node] + factor[node] * height[target]) / (1.0 + factor[node])


def erode(elevation, ocean, mesh, outlets, p, log=None):
    """Implicit stream-power incision (n=1) along the graph receivers + gentle hillslope diffusion. Land stays >= land_min_m."""
    h = np.asarray(elevation, np.float64).copy()
    oc = np.asarray(ocean, bool)
    fixed = oc.ravel()
    px = np.asarray(mesh.node_x_m); pz = np.asarray(mesh.node_z_m)
    lmin = float(p['land_min_m']); incised = []
    for it in range(int(p['erosion_iterations'])):
        _, rec, order, area = gh.route_area(h, outlets, mesh)
        valid = rec >= 0
        safe = np.where(valid, rec, 0)
        length = np.maximum(np.hypot(gh.wrap_dx(mesh, px - px[safe]), pz - pz[safe]), 1.0)
        f = np.where(valid, float(p['erosion_k']) * area ** float(p['erosion_area_exp']) / length, 0.0)
        if p.get('erosion_max_f') is not None:          # None = no incision cap
            f = np.minimum(f, float(p['erosion_max_f']))
        height = h.ravel()
        before = height.copy()
        _incise_in_receiver_order(height, fixed, rec, order, f)
        h = height.reshape(h.shape)
        d = float(p['diffusion'])
        if d > 0:
            sm = nd.gaussian_filter(h, float(p['diffusion_sigma']))
            h = np.where(oc, h, h + d * (sm - h))
        if p.get('hillslope') == 'talus':
            for _ in range(int(p['talus_passes'])):
                h = talus_relax(h, oc, float(p['talus_slope']) * float(mesh.spacing_m), float(p['talus_rate']))
        h = np.where(oc, h, np.maximum(h, lmin))
        lowering = (before - h.ravel())[~fixed]
        incised.append(float(lowering.mean()) if lowering.size else 0.0)
        if log:
            log(dict(stage='erosion', iteration=it, mean_lowering_m=incised[-1]))
    return h.astype(np.float32), incised


def talus_relax(h, ocean, max_drop_m, rate):
    """Thermal (talus) relaxation: only height steps above max_drop_m between 4-neighbours are reduced, by `rate` of the
    excess (mass-conserving exchange between the two land cells). A grid of thresholds selects the allowance
    at the higher donor, for exposed strata. Slopes below the threshold stay untouched. Ocean cells neither give nor take."""
    h = np.asarray(h, np.float64)
    land = ~np.asarray(ocean, bool)
    threshold = np.asarray(max_drop_m)
    if threshold.ndim and threshold.shape != h.shape:
        raise ValueError("talus drop grid must match the terrain")
    delta = np.zeros_like(h)
    for axis in (0, 1):
        a = [slice(None)] * 2; b = [slice(None)] * 2
        a[axis] = slice(0, -1); b[axis] = slice(1, None)
        a, b = tuple(a), tuple(b)
        diff = h[a] - h[b]
        both = land[a] & land[b]
        drop_m = np.where(diff > 0, threshold[a], threshold[b]) if threshold.ndim else threshold
        ex = np.where(both, np.sign(diff) * np.maximum(np.abs(diff) - drop_m, 0.0), 0.0) * (rate * 0.25)
        delta[a] -= ex
        delta[b] += ex
    return h + delta


def _apply_mountain_group(sk, terrain, ocean, island_fields, fractions, binding, before_islands, log):
    """Rebuild complete finite belts once, preserving the frozen island feature support."""
    from . import mountain_group as ms, mountain_forms as wm
    shape, first = terrain['shape'], terrain['first']
    S = float(terrain['params']['spacing_m'])
    before = np.asarray(terrain['elevation'], np.float64)
    support = np.zeros(shape, bool)
    if island_fields is not None:
        support |= np.asarray(island_fields['protection_weight']) > 0
        support |= np.asarray(island_fields['lagoon'], bool)
        support |= np.asarray(fractions.protected_fraction) > 0
        support |= np.asarray(fractions.lagoon_fraction) > 0
        support |= before != np.asarray(before_islands)
        # Include subcell features whose conservative support reaches a cell even
        # when the fixed fraction quadrature missed their centre/land strip.
        for feature in fractions.metadata.get('feature_support_cells', []):
            rect = feature.get('support_cells_zx')
            if rect is not None:
                z0, x0, z1, x1 = rect
                support[z0:z1, x0:x1] = True
    status = np.where(ocean, 3, np.where(before < 0, 4, 5)).astype(np.uint8)
    grid = ms.grid_from_index(0, 0, shape[1], shape[0], first, S)
    h = hashlib.sha256()
    baseline = dict(schema='dream-mountain-group-input-1', skeleton_identity=sk['identity'],
                    island_identity=binding.product.identity if binding is not None else None,
                    grid=grid, parameters=terrain['params'])
    h.update(canonical(baseline).encode())
    for a in (before, status, support):
        h.update(np.ascontiguousarray(a).tobytes())
    source = dict(product_identity=h.hexdigest(), source_identity=sk['identity'],
                  source_kind='in-memory-finite-orogen-input', world_seed=sk['world_seed'],
                  shape_zx=list(shape), spacing_m=S, first_sample_xz_m=list(first))
    r = wm.apply_world_mountains(before, status, grid, sk['ridges'], source=source,
                                skeleton=dict(identity=sk['identity'], world_seed=sk['world_seed']),
                                world_seed=sk['world_seed'], params=wm.production_parameters(),
                                island_support=support, erosion=False, log=log,
                                periodic_x=bool(terrain['params'].get('periodic_x')))
    # The checkpoint hash binds all source arrays; do not retain its diagnostic
    # grids while the graph/environment pipeline allocates its working set.
    return dict(bed_m=r['bed_m'], identity=r['identity'], binding=r['binding'], island_support=support,
                metadata=dict(stats=r['metadata']['stats']))


# ------------------------------------------------------------------ whole computation
RELIEF_MODES = ('mountain-group',)


def _open_edges(outlets, period):
    """Map edges drain out of the world; a wrapped world only has its north and south edges."""
    outlets[0] = True; outlets[-1] = True
    if not period:
        outlets[:, 0] = True; outlets[:, -1] = True


def compute(sk, params=None, erosion=True, log=None, relief='mountain-group', *, island_product_path=None,
            expected_island_identity=None, skeleton_run_path=None, mountain_input_path=None, process_config=None, process_out=None, water_forcing=None):
    """Terrain + irregular-graph hydrology for one skeleton. Needs numba (Terragenesis venv).

    The production surface uses the approved mountain-group kernel before erosion and hydrology.
    ``params['candidate_landforms']`` and ``params['candidate_spill_lakes']`` opt into the independent candidates.
    """
    if process_config is not None and water_forcing is not None:
        raise ValueError('water_forcing cannot be combined with process_config')
    if process_config is not None and (params or {}).get('periodic_x'):
        raise ValueError('periodic_x is a game-track playable option; the world-processes chain is finite only')
    if relief not in RELIEF_MODES:
        raise ValueError('unknown relief mode %r' % (relief,))
    binding = None
    # Island stage wall-clock is reported in runtime-stats.json only: it never enters the
    # manifest, an identity or any geometry, and every island step below stays byte-identical.
    island_timing = {}
    if island_product_path is not None:
        from . import world_island_binding as islands
        t_island = time.perf_counter()
        binding = islands.load_binding(sk['path'],island_product_path,expected_island_identity,skeleton_run_path)
        island_timing['island_binding_s'] = time.perf_counter() - t_island
        if binding.product.source.identity != sk['identity']:
            raise ValueError('island product differs from the loaded skeleton')
    elif expected_island_identity is not None or skeleton_run_path is not None:
        raise ValueError('island identity/run binding requires island_product_path')
    T = build_terrain(sk, params, log)
    p = T['params']; S = float(p['spacing_m']); shape = T['shape']; first = T['first']
    ocean = T['ocean']
    mountain_data = None
    if mountain_input_path is not None and binding is None:
        raise ValueError('mountain input requires the frozen island binding')
    before_islands = T['elevation'].copy() if binding is not None else None
    island_fields = fractions = None
    if binding is not None:
        t_island = time.perf_counter()
        island_fields, fractions = islands.compose_world(binding,T['elevation'],first,S,period_x_of(p, shape))
        island_timing['island_compose_s'] = time.perf_counter() - t_island
        if mountain_input_path is not None:
            from .world_island_binding import apply_to_fields
            t_island = time.perf_counter()
            island_fields, mountain_data = apply_to_fields(mountain_input_path,binding,island_fields,first,S)
            island_timing['island_correction_s'] = time.perf_counter() - t_island
        t_island = time.perf_counter()
        T['elevation'], ocean, lagoon = islands.restore_after_erosion(island_fields,island_fields['elevation_m'])
        island_timing['island_restore_s'] = time.perf_counter() - t_island
        T['ocean'] = ocean
    mountain = _apply_mountain_group(sk, T, ocean, island_fields, fractions, binding, before_islands, log)
    T['elevation'] = mountain['bed_m']
    depth = None
    periodic = bool(period_x_of(p, shape))
    if p.get('candidate_landforms', False) and 'rift_depth_m' in sk['ridges']:
        from .plate_relief import sample_rift_depth
        depth = sample_rift_depth(sk['ridges']['rift_depth_m'], shape, S, sk['cell_m'], periodic_x=periodic)
    if p.get('candidate_landforms', False) and 'interior_relief_m' in sk['ridges']:
        from .plate_relief import inland_landforms, inland_relief_record, sample_relief_field
        saved_relief = sk['ridges']['interior_relief_m']
        uplift = sample_relief_field(saved_relief, shape, S, sk['cell_m'], periodic_x=periodic)
        dry = (T['elevation'] > 0.) & ~ocean & ~mountain['island_support']
        T['elevation'] = T['elevation'] + np.where(dry, uplift, 0.)
        distribution = sk['ridge_meta']['params']['mountain_distribution']
        T['interior_relief'] = inland_relief_record(saved_relief, sk['cell_m'], distribution)
        T['interior_relief']['terrain_cells_over_300_m'] = int(np.count_nonzero(dry & (uplift > 300.)))
        landforms, T['inland_landforms'] = inland_landforms(T['elevation'], dry, T['mountain_area'],
            0. if depth is None else depth, S, sk['world_seed'], distribution, periodic_x=periodic)
        T['elevation'] += landforms
        if log:
            log(dict(stage='interior-relief', **T['interior_relief']))
            log(dict(stage='inland-landforms', **T['inland_landforms']))
    if depth is not None:
        from .plate_relief import incise_rifts
        before = T['elevation']
        dry = (before > 0.) & ~ocean & ~mountain['island_support']
        T['elevation'] = incise_rifts(before, depth, dry, minimum_m=float(p['land_min_m']))
        T['rift'] = dict(cells_cut=int(np.count_nonzero(T['elevation'] < before)),
                         max_cut_m=float(np.max(before - T['elevation'])))
        if log:
            log(dict(stage='tectonic-rifts', **T['rift']))
    T['timing']['mountain_group_s'] = mountain['metadata']['stats']['seconds']
    t0 = time.perf_counter()
    mesh_seed = T['seeds']['fast-relief/mesh']
    period = period_x_of(p, shape)
    mesh = gh.build_graph(shape, first, S, mesh_seed, period_x_m=period)
    t_mesh = time.perf_counter() - t0
    outlets = ocean.copy()
    if binding is not None:
        outlets |= lagoon  # registered saltwater lagoon is a local sink, not external ocean
    _open_edges(outlets, period)
    t0 = time.perf_counter()
    elevation, incised = (T['elevation'], [])
    process = None
    if process_config is not None:
        from . import world_terrain_processes as world_process_adapter
        process = world_process_adapter.compute(sk, elevation, ocean, mesh, outlets, first, S,
                    lagoon=lagoon if binding is not None else None, config=process_config, out_dir=process_out)
        elevation = np.asarray(process['arrays']['elevation_m'], np.float64)
        ocean = np.asarray(process['arrays']['ocean_mask'], bool)
    elif erosion and int(p['erosion_iterations']) > 0:
        # The erosion land clamp must preserve every initial negative bed,
        # including closed basins. This is not the hydrology external-ocean mask.
        erosion_fixed_water = ocean if binding is None else ocean | (elevation < 0)
        elevation, incised = erode(elevation, erosion_fixed_water, mesh, outlets, p, log)
    if process is None and 'inland_landforms' in T:
        from .world_valley_relief import shape_valleys
        valley_start = time.perf_counter()
        elevation, valleys = shape_valleys(elevation, ocean, mountain['island_support'], T['mountain_area'],
            mesh, outlets, periodic_x=bool(period), rift_depth=0. if depth is None else depth)
        T['timing']['river_valley_shape_s'] = time.perf_counter() - valley_start
        if valleys is not None:
            T['river_valley_relief'] = valleys
            if log:
                log(dict(stage='river-valley-relief', **valleys))
    if binding is not None and process is None:
        t_island = time.perf_counter()
        elevation, ocean, lagoon = islands.restore_after_erosion(island_fields,elevation)
        island_timing['island_restore_s'] += time.perf_counter() - t_island
        outlets = ocean.copy()
        outlets |= lagoon
        _open_edges(outlets, period)
    t_erode = time.perf_counter() - t0
    t0 = time.perf_counter()
    if process is not None:
        pa = process['arrays']
        hyd = dict(bed=elevation, filled=np.where(np.isfinite(pa['water_surface_m']), pa['water_surface_m'], elevation),
                   receiver=np.asarray(pa['receiver']).ravel(), order=pa['order'],
                   area_m2=np.asarray(pa['drainage_area_m2']).ravel(), lake_id=pa['lake_id'],
                   passes=[], unresolved_depressions=0)
    elif p.get('candidate_spill_lakes', False):
        original_route = gh.prepare_spill_route(elevation, mesh, outlets)
        hyd = dict(original_route=original_route, passes=[], unresolved_depressions=0)
    else:
        forbid = T['lake_forbid'] if binding is None else (T['lake_forbid'] | lagoon)
        hyd = gh.hydrology(elevation, ocean, mesh, outlets, float(p['depth_min_m']), float(p['lake_area_min_km2']) * 1e6,
                           0, log, forbid=forbid, min_catch_m2=0., retain_original_route=True)
    t_hyd = time.perf_counter() - t0
    t0 = time.perf_counter()
    thr = gh.zoned_threshold(elevation, S, float(p['river_lo_km2']) * 1e6, float(p['river_hi_km2']) * 1e6, float(p['slope_split']))
    conditioning = None
    water = None
    if process is None:
        if p.get('candidate_spill_lakes', False):
            flow_hydrology = gh.flow_hydrology
        else:
            from .world_csr_runoff_compat import flow_hydrology
        hyd, active, conditioning, water = flow_hydrology(
            elevation, hyd, mesh, ocean, S, thr, world_seed=sk['world_seed'],
            first_xz_m=first, params=p, forcing=water_forcing,
            protected=mountain['island_support'], lagoon=lagoon if binding is not None else None)
        elevation = hyd['bed']
    wet = (hyd['lake_id'] > 0) & ~ocean
    if process is not None:
        wet &= np.isfinite(process['arrays']['water_surface_m'])
    if binding is not None:
        wet &= ~lagoon
    lake_id = np.where(wet, hyd['lake_id'], 0).astype(np.int32)
    river_water = ocean if binding is None else (ocean | lagoon)
    if process is not None:
        active = gh.active_rivers(hyd['receiver'], hyd['order'], hyd['area_m2'], river_water, thr)
    channel_receiver = hyd.get('channel_receiver', hyd['receiver'])
    channel_area = hyd.get('channel_area_m2', hyd['area_m2'])
    channel_discharge = water['arrays']['channel_discharge_m3_s'] if water is not None else None
    lines = gh.trace_lines(channel_receiver, channel_area, active, shape, first, S, discharge=channel_discharge)
    px = np.asarray(mesh.node_x_m, np.float64); pz = np.asarray(mesh.node_z_m, np.float64)
    if p['smooth_rivers']:
        sx, sz, reverted = gh.smooth_centerline(px, pz, channel_receiver, active, S, period_x_m=period)
    else:
        sx, sz, reverted = px, pz, 0
    if process is None and not lake_id.any():
        _, rivers = gh.standard_lines(lines, sx, sz, shape, river_water, wet, discharge=channel_discharge)
        lake_links = {}
    else:
        rivers, lake_links = gh.cut_lines_at_lakes(lines, sx, sz, channel_area, shape, ocean, lake_id, discharge=channel_discharge,
                                                   period_x_m=period)
    if period:
        gh.unwrap_river_points(rivers, period)
    tl = dict(method=('continuous dry receiver traces; rejected lake candidates do not split channels' if not lake_id.any() else
                     'river lines cut at the lake shore (midpoint between last dry and first lake node); no through-lake chord'),
              through_lake_lines=0, pieces=len(rivers), raw_lines=len(lines))
    t_riv = time.perf_counter() - t0
    if binding is not None:
        t_island = time.perf_counter()
        quota = islands.quota_statistics(binding,before_islands,elevation)
        island_timing['island_quota_s'] = time.perf_counter() - t_island
    result = dict(mountain_group=mountain, terrain=T, elevation=elevation, ocean=ocean, mesh_seed=int(mesh_seed), hyd=hyd, wet=wet, lake_id=lake_id,
                active=active, rivers=rivers, through_lake=tl, lake_links=lake_links, smooth_reverted_nodes=int(reverted), incised=incised,
                timing=dict(**T['timing'], mesh_s=t_mesh, erosion_s=t_erode, hydrology_s=t_hyd, rivers_s=t_riv,
                            **island_timing))
    if process is not None:
        result['world_processes'] = process
    else:
        result['drainage_conditioning'] = conditioning
        result['river_water'] = water
    if binding is not None:
        result['ocean_islands'] = dict(binding=binding,fields=island_fields,fractions=fractions,lagoon=lagoon,quota=quota)
    if mountain_data is not None:
        if process is not None:
            mountain_data['process_peak_reports'] = world_process_adapter.island_peak_reports(
                binding, mountain_data['record'], process)
        result['island_mountains'] = mountain_data
    return result


# ------------------------------------------------------------------ freeze
def freeze(skeleton_path, out_dir, params=None, erosion=True, expected_identity=None, min_free_bytes=MIN_FREE_BYTES, log=print,
           relief='mountain-group', *, island_product_path=None, expected_island_identity=None, skeleton_run_path=None, mountain_input_path=None,
           process_config=None, water_forcing=None):
    if (Path(out_dir)/'manifest.json').exists():
        raise FileExistsError('published world maps are immutable; read the existing product or prepare a new revision')
    started = time.perf_counter()
    avail = memory_guard(min_free_bytes)
    sk = load_skeleton(skeleton_path, expected_identity)
    res = compute(sk, params, erosion, log, relief,island_product_path=island_product_path,
                  expected_island_identity=expected_island_identity,skeleton_run_path=skeleton_run_path,mountain_input_path=mountain_input_path,
                  water_forcing=water_forcing, process_config=process_config, process_out=Path(out_dir)/'world-processes' if process_config is not None else None)
    # The new surface retains the orogen network provenance and shore-cut hydrology.
    T = res['terrain']; p = T['params']; S = float(p['spacing_m']); shape = T['shape']; first = list(T['first'])
    hyd = res['hyd']; ocean = res['ocean']; wet = res['wet']; elevation = res['elevation']
    out = Path(out_dir); out.mkdir(parents=True, exist_ok=True); (out / 'vectors').mkdir(exist_ok=True)
    t_write = time.perf_counter()
    # Keep small positive stored depths: float32 stages can round back to the
    # terrain bed while the published wet mask and water inventory remain wet.
    surface_dtype = np.float64 if 'river_water' in res else np.float32
    filled = hyd['filled'].astype(surface_dtype)
    status = np.where(ocean, 3, 5).astype(np.uint8)
    if 'ocean_islands' in res or 'drainage_conditioning' in res:
        status[(elevation<0)&~ocean] = 4
    arrays = dict(elevation_m=elevation.astype(surface_dtype), hydro_bed_m=hyd['bed'].astype(surface_dtype), status=status,
                  water_surface_m=np.where(wet, filled, np.nan),
                  drainage_area_m2=hyd['area_m2'].reshape(shape).astype(np.float32),
                  receiver=hyd['receiver'].reshape(shape).astype(np.int32), lake_id=res['lake_id'])
    if 'drainage_conditioning' in res:
        arrays.update(candidate_lake_id=hyd['candidate_lake_id'],
                      candidate_water_surface_m=hyd['candidate_water_surface_m'].astype(np.float32))
    if 'ocean_islands' in res:
        island_data = res['ocean_islands']
        fraction = island_data['fractions']
        arrays.update(frozen_island_land_fraction=fraction.land_fraction,protected_fraction=fraction.protected_fraction,
                      frozen_island_lagoon_fraction=fraction.lagoon_fraction,registered_lagoon=island_data['lagoon'])
    water_layers = {}
    water_units = dict(channel_discharge_m3_s='m3/s', channel_receiver='1', discharge_m3_s='m3/s', monthly_discharge_m3_s='m3/s', monthly_runoff_m3='m3',
        monthly_precipitation_mm='mm/month', monthly_temperature_c='degC', monthly_evaporation_mm='mm/month',
        lake_storage_m3='m3', wet_month_count='month', channel_mask='1', first_receiving_channel_node_id='1')
    if 'river_water' in res:
        for name, unit in water_units.items():
            if name in res['river_water']['arrays']:
                array = np.asarray(res['river_water']['arrays'][name])
                monthly_shape = array.ndim == 3 and array.shape[0] >= 12 and array.shape[0] % 12 == 0 and array.shape[1:] == tuple(shape)
                if array.shape != tuple(shape) and not monthly_shape:
                    raise ValueError('unexpected river water array shape for ' + name)
                arrays[name] = array
                water_layers[name] = unit
    process_layers = {}
    if 'world_processes' in res:
        process_arrays = res['world_processes']['arrays']
        from .world_terrain_processes import ENVIRONMENT_LAYERS
        for name, unit in dict(discharge_m3_s='m3/s', temperature_c='degC', precipitation_mm_yr='mm/yr',
                              rock_index='1', bed_hardness='1', permeability_m2='m2', erosion_m='m', deposition_m='m',
                              soil_water_mm='mm', snow_swe_mm='mm', cover_fraction='1', **ENVIRONMENT_LAYERS).items():
            if name in process_arrays and np.asarray(process_arrays[name]).shape == tuple(shape):
                arrays[name] = np.asarray(process_arrays[name])
                process_layers[name] = unit
    for name, a in arrays.items():
        np.save(out / (name + '.npy'), a, allow_pickle=False)
    lakes = gh.lake_vectors_labeled(np.where(wet, hyd['lake_id'], 0), filled, first, S)
    if 'river_water' in res:
        for lake in lakes:
            lake['meaning'] = 'Actual final output-month finite-storage lake extent and stage; water balance recorded in river_water'
    write_json(out / 'vectors/rivers.json', dict(schema='rivers-v1', lines=res['rivers']))
    write_json(out / 'vectors/lakes.json', dict(schema='lakes-v1', lakes=lakes))
    meanings = dict(
        elevation_m='fast procedural terrain surface/bed (skeleton-conditioned belts + light coarse erosion), NOT breached, not water surface',
        hydro_bed_m='derived hydrology bed: elevation plus breach cuts along irregular-graph receivers; routing only',
        status='3 ocean; 5 land (no closed-below-sea cells in this product)',
        water_surface_m='priority-flood surface (irregular graph) of kept lakes (deep and wide) on the breached bed; NaN dry',
        drainage_area_m2='contributing area on the irregular Delaunay routing graph (each node owns one grid cell of area), NOT discharge')
    units = dict(elevation_m='m', hydro_bed_m='m', status='1', water_surface_m='m', drainage_area_m2='m2')
    if 'drainage_conditioning' in res:
        units.update(candidate_lake_id='1', candidate_water_surface_m='m')
        units.update(receiver='1', lake_id='1')
        receiver_meaning = ('Potential spill drainage receiver node index; -1 terminal; actual last-month river routing uses channel_receiver'
                            if p.get('candidate_spill_lakes', False) else
                            'Physical pool-accounting receiver node index; -1 terminal; visible river routing uses channel_receiver')
        meanings.update(receiver=receiver_meaning,
                        lake_id='Final output-month wet pool identifier; 0 dry',
                        candidate_lake_id='Potential depression identifier before dry-channel conditioning; not actual stored lake water',
                        candidate_water_surface_m='Potential priority-flood level before dry-channel conditioning; NaN outside candidate depressions; not actual water')
    units.update(water_layers)
    meanings.update({name: ('Monthly [month,z,x] ' if arrays[name].ndim == 3 else 'Grid [z,x] ') +
                    'rainfall-runoff and finite lake storage: ' + name for name in water_layers})
    if 'channel_discharge_m3_s' in water_layers:
        meanings['channel_discharge_m3_s'] = 'Final output-month discharge on visible channel routing; used by river vectors'
    if 'discharge_m3_s' in water_layers:
        meanings['discharge_m3_s'] = 'Mean physical-pool routed discharge over the output period'
    units.update(process_layers)
    meanings.update({name: 'Terragenesis published world process: ' + name for name in process_layers})
    if 'ocean_islands' in res:
        meanings['status'] = '3 final border-connected ocean; 4 closed below-sea bed including registered lagoon; 5 nonnegative land'
        for name in ('frozen_island_land_fraction','protected_fraction','frozen_island_lagoon_fraction','registered_lagoon'):
            units[name] = '1'
            meanings[name] = ('Frozen island source cell-footprint estimate; not final external-base land area' if name.startswith('frozen_')
                             else 'Registered island protection/lagoon; independent of cell-centre land')
    layers = {n: dict(file=n + '.npy', sha256=file_sha(out / (n + '.npy')), dtype=str(arrays[n].dtype), unit=units[n],
                      meaning=meanings[n], nodata=None) for n in units}
    for name in water_layers:
        layers[name].update(source='river_water', water_identity=res['river_water']['metadata']['identity'],
                            axes='month,z,x' if arrays[name].ndim == 3 else 'z,x', shape=list(arrays[name].shape))
        if name == 'discharge_m3_s':
            layers[name]['scenario'] = 'Time-weighted physical-pool discharge over declared output months after declared spinup'
        elif name == 'channel_discharge_m3_s':
            layers[name]['scenario'] = 'Final output-month mean on the month-end shore graph; source for river vector symbols'
    for name in process_layers:
        layers[name].update(source='world-processes/manifest.json',
                            approximation='2km generated world process; monthly water and climate approximation')
        if name == 'discharge_m3_s':
            layers[name]['scenario'] = 'Mean discharge over one output year after one spinup year; generated monthly climate and lake storage'
    vectors = {k: dict(file='vectors/%s.json' % k, sha256=file_sha(out / ('vectors/%s.json' % k)), schema=k + '-v1') for k in ('rivers', 'lakes')}
    tg_root = gh.terragenesis_root()
    here = Path(__file__).parent
    stats = dict(land_fraction=float((~ocean).mean()), river_segments=len(res['rivers']), kept_lakes=len(lakes),
                 breach_passes=len(hyd['passes']), unresolved_depressions=hyd['unresolved_depressions'],
                 river_nodes=int(res['active'].sum()), through_lake=res['through_lake'],
                 max_drainage_area_m2=float(hyd['area_m2'].max()), elevation_min_m=float(elevation.min()),
                 elevation_max_m=float(elevation.max()), erosion_mean_lowering_m=[round(v, 3) for v in res['incised']])
    if 'ocean_islands' in res:
        stats.update(land_fraction=float((elevation>=0).mean()),closed_below_sea_fraction=float(((elevation<0)&~ocean).mean()),
                     connected_ocean_fraction=float(ocean.mean()),registered_lagoon_fraction=float(res['ocean_islands']['lagoon'].mean()))
    clean_params = {k: (list(v) if isinstance(v, tuple) else v) for k, v in p.items()}
    manifest = dict(
        schema=SCHEMA, producer='Terragenesis', algorithm_version=ALGORITHM,
        lineage=[sk['identity']], source_identity=sk['identity'],
        world_seed=sk['world_seed'],
        subseed_method='derive_subseed(world_seed, purpose) = first 8 bytes (little endian) of sha256("{world_seed}:dream-world-gen:{purpose}"); noise is value noise hashed from absolute metric lattice coordinates; the irregular mesh jitter is SplitMix64 of absolute native cell indices keyed by fast-relief/mesh',
        subseeds={k: str(v) for k, v in T['seeds'].items()}, ready=True,
        routing='irregular-delaunay (terragenesis irregular_drainage)',
        grid=dict(first_sample_xz_m=first, spacing_m=S, shape_zx=list(shape), semantics='cell-centre',
                  axes='X east, Z south; arrays [z,x]', length_unit='m', sea_level_m=0),
        shape_zx=list(shape), first_sample_xz_m=first, spacing_m=S, axes='arrays [z,x]; X east; Z south; metres; cell centres; sea=0',
        boundary='finite; no wrap',
        requested_domain_bounds_m=[sk['origin_xz_m'][0], sk['origin_xz_m'][1], sk['origin_xz_m'][0] + shape[1] * S, sk['origin_xz_m'][1] + shape[0] * S],
        layers=layers, vectors=vectors, parameters=clean_params, erosion_enabled=bool(erosion),
        hydrology=dict(method='irregular-graph breach-then-lake + irregular-graph accumulation + through-lake connections',
                       routing='irregular-delaunay (terragenesis irregular_drainage)', no_d8=True),
        skeleton=dict(identity=sk['identity'], path=str(Path(sk['path']).resolve()), identity_recomputes=sk['identity_recomputes'], arrays_verified=sk['arrays_verified'],
                      cell_m=sk['cell_m'], shape=list(sk['shape'])),
        declared_generated=[
            'Terrain: approved mountain-group reconstruction of complete saved orogen belts; regional body, primary/secondary crests, shoulders, foothills and valleys; immutable-baseline convex blend across overlapping belts',
            'Mountain-group runs after frozen island composition and before the single coarse erosion/hydrology sequence; frozen island feature support is protected',
            'Gullies: Terragenesis directional-gullies-v1 on base mountain cells, coordinates compressed by gully_scale',
            'Coast refinement: skeleton elevation plus fractal value noise decides sea/land; ocean specks removed',
            'Coarse erosion: implicit stream-power incision on the irregular graph and talus relaxation of over-steep steps (when erosion_enabled)',
            'Receivers, contributing area, lakes and river lines from irregular Delaunay graph routing (no D8, no 8-neighbour direction set)',
            'River vectors: metric node positions with constrained centreline smoothing; lines are cut at the lake shore; no through-lake chord'],
        limitations=[
            'World layer is NOT Terrain Diffusion output: valley/ridge detail differs from TD; mountain trends follow the shared skeleton',
            'Local 30 m TD rivers and coasts may not coincide with this 2 km layer; deviations are accepted (rule section 6)',
            'Graph nodes are jittered representative positions of grid cells, not new terrain samples; river geometry is a drawing of the routing graph',
            'area is not discharge; no precipitation-runoff simulation',
            'Lake surface is potential flood level of kept depressions, not permanent water. Boundary-crossing basins drain through the finite rim',
            'Skeleton periodicity is used for upsampling only; the product is a finite domain, edge continuity is not enforced'],
        statistics=stats,
        reused_code=dict(terragenesis_sha256={n: file_sha(tg_root / n) for n in TG_FILES},
                         local_sha256={}, canonical_terrain_sha256={n: file_sha(here / n) for n in ('world_terrain.py', 'world_graph_hydrology.py', 'world_config.py', 'mountain_ridges.py')}),
        files={q.name: file_sha(q) for q in sorted(out.glob('*.npy'))})
    rm = sk['ridge_meta']
    manifest['skeleton'].update(algorithm=sk.get('algorithm'), path=str(Path(skeleton_path).resolve()),
        ridge_network_identity=rm['identity'], ridge_network_algorithm=rm['algorithm'],
        ridge_width_scale=rm['width_scale'], ridge_amp_m=rm['amp_m'], ridge_network_amp_m=float(rm.get('amp_m', 0.0)))
    if 'rift' in T:
        manifest['tectonic_rifts'] = T['rift']
    if 'interior_relief' in T:
        manifest['interior_relief'] = T['interior_relief']
        manifest['declared_generated'].append('Procedural inland hills and massifs applied before erosion and routing')
    if 'inland_landforms' in T:
        from .plate_relief import INLAND_LANDFORMS_PURPOSE
        manifest['inland_landforms'] = T['inland_landforms']
        manifest['algorithm_version'] += '+' + T['inland_landforms']['algorithm']
        manifest['subseeds'][INLAND_LANDFORMS_PURPOSE] = str(T['inland_landforms']['subseed'])
        manifest['reused_code']['canonical_terrain_sha256']['plate_relief.py'] = file_sha(here / 'plate_relief.py')
        manifest['declared_generated'].append('Continental uplands and rolling country added on the playable grid before erosion')
    if 'river_valley_relief' in T:
        manifest['river_valley_relief'] = T['river_valley_relief']
        manifest['algorithm_version'] += '+' + T['river_valley_relief']['algorithm']
        manifest['reused_code']['canonical_terrain_sha256']['world_valley_relief.py'] = file_sha(here / 'world_valley_relief.py')
        manifest['declared_generated'].append('Narrow mountain valleys and wider open lowlands shaped from provisional routing; final water rerouted on the changed bed')
    links = res['lake_links'] or {}
    overlap = gh.river_lake_overlap(res['rivers'], res['lake_id'], first, S)
    manifest['statistics'].update(
        gully_nodes=int(T['gully_nodes']), gully_abs_max_m=float(T['gully_abs_max_m']),
        lake_links={str(k): v for k, v in sorted(links.items())},
        lakes_without_inflow=int(sum(1 for v in links.values() if not v['inflow'])),
        lakes_without_outflow=int(sum(1 for v in links.values() if not v['outflow'])),
        river_length_over_lake_km=overlap['over_lake_km'], river_lines_over_lake=overlap['lines_over_lake'],
        lake_filter=[{k: v for k, v in q.items()} for q in hyd['passes']])
    manifest['hydrology']['method'] = ('irregular-graph breach-then-lake (ridge envelope exclusion, minimum catchment) '
                                      '+ irregular-graph accumulation; river lines cut at the lake shore')
    mountain = res['mountain_group']
    manifest['mountain_identity'] = mountain['identity']
    manifest['mountain_binding'] = mountain['binding']
    manifest['lineage'].append(mountain['identity'])
    manifest['layers']['elevation_m']['meaning'] = 'Mountain-group rebuilt terrain bed, followed by coarse generation erosion; not a water or routing surface'
    manifest['reused_code']['canonical_terrain_sha256'].update({name: file_sha(here / name) for name in ('mountain_forms.py', 'mountain_group.py', 'mountain_group_defaults.json')})
    manifest['limitations'].extend(['Mountain-group calibration uses the complete finite source grid; arbitrary cropped-world and infinite-window equivalence is not established', 'CPU/memory cost scales with full grid times selected belt count'])
    if 'drainage_conditioning' in res:
        manifest['algorithm_version'] += '+' + res['drainage_conditioning']['policy']
        manifest['statistics']['drainage_conditioning'] = res['drainage_conditioning']
        manifest['river_water'] = res['river_water']['metadata']
        manifest['lineage'].append(manifest['river_water']['identity'])
        manifest['layers']['elevation_m']['meaning'] = 'Mountain-group terrain after optional coarse erosion; water routing preserves this bed; identical to hydro_bed_m'
        manifest['layers']['hydro_bed_m']['meaning'] = 'Published terrain bed preserved by rainfall-runoff and finite lake storage routing'
        manifest['layers']['water_surface_m']['meaning'] = 'Final output-month finite-storage lake water level; NaN dry'
        manifest['layers']['status']['meaning'] = '3 ocean; 4 closed below-sea bed including registered lagoon; 5 nonnegative land'
        if p.get('candidate_spill_lakes', False):
            manifest['hydrology']['method'] = 'Terragenesis Delaunay drainage, monthly runoff and fill–spill–merge lake storage; visible rivers use wet heads and actual outlet overflow'
        else:
            manifest['hydrology']['method'] = 'Terragenesis real-bed catchments, monthly rainfall-runoff and finite-conductance CSR lake stocks; visible river vectors use physical bed/head receivers and saddle transfers are separate'
            manifest['reused_code']['canonical_terrain_sha256']['world_csr_runoff_compat.py'] = file_sha(here / 'world_csr_runoff_compat.py')
        manifest['limitations'] = [v for v in manifest['limitations'] if
            'no precipitation-runoff' not in v and not v.startswith('Lake surface is potential flood level')]
        manifest['limitations'].extend([
            'Default synthetic or explicitly supplied monthly forcing is a coarse water scenario; formal world climate is not solved',
            'Finite-domain routing and storage do not establish infinite-window or cropped-window equivalence',
            ('Water routing preserves the terrain bed; transfers across internal saddles are inventory exchanges, not channel travel-time hydraulics'
             if p.get('candidate_spill_lakes', False) else
             'Water routing preserves the terrain bed; dry channels follow bed/head receivers and interbasin saddle transfers are schematic inventory exchanges, not channel travel-time hydraulics')])
        manifest['declared_generated'].append('Monthly runoff, discharge, lake storage and water ledger from source-bound Terragenesis water kernels')
        manifest['reused_code']['terragenesis_sha256'].update({
            'terrain_pipeline/' + name: file_sha(tg_root/'terrain_pipeline'/name)
            for name in ('world_process_hydrology.py', 'drainage.py', 'world_environment.py', 'soil_water.py', 'runoff.py', 'lake.py',
                         'climate_forcing.py', 'common_infra.py')})
    if 'ocean_islands' in res:
        from . import world_island_binding as islands
        data = res['ocean_islands']; binding = data['binding']
        write_json(out/'ocean-island-binding.json',binding.record)
        write_json(out/'vectors/ocean-islands.json',dict(schema='frozen-ocean-island-features-v1',
                   island_identity=binding.product.identity,features=islands.feature_records(binding)))
        manifest['lineage'].append(binding.product.identity)
        manifest['ocean_islands'] = dict(binding=binding.record,quota=data['quota'],area_sampling=data['fractions'].metadata)
        manifest['vectors']['ocean_islands'] = dict(file='vectors/ocean-islands.json',sha256=file_sha(out/'vectors/ocean-islands.json'),schema='frozen-ocean-island-features-v1')
        manifest['declared_generated'].append('Optional frozen Terragenesis island sidecar sampled after coast cleanup; initial mountain calibration precedes generation processes' if 'world_processes' in res else 'Optional frozen Terragenesis island sidecar sampled after coast cleanup; saved targets restored after erosion; final finite ocean topology recomputed')
        manifest['limitations'].extend(['Fraction layers describe frozen island source, not exact external-base combined area',
                                        'Registered lagoons excluded from ocean and ordinary freshwater lake vectors; no lagoon hydrodynamics or TD response verified'])
        manifest['reused_code']['canonical_terrain_sha256']['world_island_binding.py'] = file_sha(Path(__file__).with_name('world_island_binding.py'))
        manifest['ocean_islands']['binding_file'] = dict(file='ocean-island-binding.json',sha256=file_sha(out/'ocean-island-binding.json'))
    if 'island_mountains' in res:
        data = res['island_mountains']
        manifest['island_mountains'] = data
        peak_mode=any(p.get('blend_policy')=='frozen-island-global-raw-area-peak-v3'
                      for p in res['island_mountains']['record']['plans'])
        manifest['algorithm_version'] += '+frozen-island-mountains-v3' if peak_mode else '+frozen-island-mountains-v2'
        manifest['lineage'].append(data['record']['identity'])
        manifest['declared_generated'].append(data['meaning'])
        manifest['limitations'].append('Final world elevation samples native 30m island corrections at the coarse world grid; native detail is referenced separately')
        manifest['reused_code']['canonical_terrain_sha256']['world_island_binding.py'] = file_sha(Path(__file__).with_name('world_island_binding.py'))
    if 'world_processes' in res:
        from . import world_terrain_processes as world_process_adapter
        published_process = world_process_adapter.publish(res['world_processes'], out/'world-processes')
        process_manifest = out/'world-processes'/'manifest.json'
        manifest['world_processes'] = dict(file='world-processes/manifest.json', sha256=file_sha(process_manifest),
                                           metadata=res['world_processes']['metadata'],
                                           environment_status=world_process_adapter.environment_status(res['world_processes']['metadata']))
        for name in world_process_adapter.ENVIRONMENT_LAYERS:
            if name in manifest['layers']:
                manifest['layers'][name].update(source='world-processes/manifest.json',
                    process_identity=published_process['identity'])
        manifest['reused_code']['terragenesis_sha256'].update({
            'terrain_pipeline/' + name: file_sha(tg_root/'terrain_pipeline'/name)
            for name in ('world_processes.py', 'world_process_hydrology.py', 'world_process_detail.py',
                         'world_geology.py', 'world_environment.py', 'world_environment_conditional.py',
                         'world_environment_world.py')})
        manifest['reused_code']['canonical_terrain_sha256']['world_terrain_processes.py'] = file_sha(here/'world_terrain_processes.py')
        manifest['algorithm_version'] += '+world-processes-v1'
        manifest['limitations'] = [v for v in manifest['limitations'] if 'no precipitation-runoff' not in v]
        manifest['declared_generated'] = [v for v in manifest['declared_generated'] if not v.startswith(('Coarse erosion:', 'Light coarse erosion:'))]
        manifest['declared_generated'].append('Terragenesis generation water/sediment shaping replaces old incision; geological materials and monthly environment are source-bound in world-processes')
        manifest['layers']['elevation_m']['meaning'] = 'Final generation bed after conservative coarse water/sediment shaping; initial island peak calibration is not reapplied'
        manifest['layers']['hydro_bed_m']['meaning'] = 'Same final process bed; no additional routing excavation'
        manifest['statistics']['published_height_quantization_max_m'] = float(np.max(np.abs(arrays['elevation_m'].astype(np.float64)-elevation)))
        manifest['layers']['water_surface_m']['meaning'] = 'Actual final output-month stored lake water level; NaN dry, independently budgeted from generation shaping'
        manifest['hydrology']['method'] = 'Terragenesis irregular graph routing, finite lake storage and monthly runoff; river vectors consume the same final receivers'
        manifest['limitations'] = [v for v in manifest['limitations'] if 'Lake surface is potential flood level' not in v]
        manifest['statistics']['geometric_breach_solid_volume_m3'] = float(np.maximum(elevation-hyd['bed'],0).sum()*S*S)
    manifest['identity'] = identity_of(manifest)
    write_json(out / 'manifest.json', manifest)
    write_json(out / 'runtime-stats.json', dict(
        note='run-time fields, deliberately outside manifest/identity', total_seconds=time.perf_counter() - started,
        freeze_write_s=time.perf_counter() - t_write,
        **res['timing'], peak_working_set_mb=peak_memory_mb(), available_gib_at_start=avail / 2 ** 30, python=sys.version.split()[0],
        numpy=np.__version__, scipy=__import__('scipy').__version__, numba=__import__('numba').__version__, nodes=int(np.prod(shape))))
    log('FROZEN ' + manifest['identity'])
    return out, manifest
