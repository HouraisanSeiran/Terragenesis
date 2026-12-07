"""Game-track candidate: ridge-network mountains for the seed-based regional skeleton.

Candidate only (2026-11-25), off by default. It replaces the blob-like
``plate_relief.blended_regional_uplift`` (distance-to-plate-site uplift plus
low-frequency noise, no ridge lines) with the approved B1 orogen machinery:
``mountain_ridges.build_orogen_network`` / ``rasterize_orogen`` in the
``adaptive-orogens-v4`` style. That gives warped belts along convergent
boundaries, a dominant main range plus parallel ranges, branches, spurs,
passes and water gaps.

Inputs come from the same seed as ``world_skeleton.regional_surface``:

* plates are the Voronoi cells of the same jittered macro sites
  (``hydrology_planning.nearest_macro_site_candidates``, 2,400 km span);
* each plate moves in the same hashed direction ``plate_relief.regional_uplift``
  uses (hash purpose 731);
* land is the same ``world_water_layout`` earth layout, so coasts do not move;
* crust thickness is declared: 35 km on land, 7 km at sea. This is a game-track
  proxy, not an evolved thickness.

The plate grid is padded well beyond the area of interest, because the network's
boundary detection is periodic and would otherwise join opposite edges.
"""
from __future__ import annotations

import numpy as np

ALGORITHM_ID = 'regional-orogen-relief-v0'
SPAN_M = 2_400_000.0                 # same macro-site span as world_skeleton.regional_surface
PLATE_SPEED_M_PER_STEP = 1000.0
CONTINENTAL_CRUST_M = 35_000.0
OCEANIC_CRUST_M = 7_000.0
DEFAULT_PARAMS = dict(orogen_style='adaptive-orogens-v4')
# Network-time overrides: no breaks along ranges (passes and water gaps stay), so the main range runs through.
NETWORK_PARAMS = dict(gap_mean_km=1.0e9)
# Window-time overrides and uplift composition (2026-11-25 user review: soft, warped edges; strong relief zoning).
WINDOW_DEFAULTS = dict(
    floor_edge=0.9,                       # platform ramps across most of the belt instead of a 32 % rim
    belt_warp_km=45.0,
    floor_weight=0.15,                    # share of the belt platform in the uplift; ranges dominate
    level_weights=(1.0, 0.55, 0.30),      # main range / branch / spur (raster ``level`` 1..3)
    uplift_cut=None,                      # None: calibrate to target_mountain_share on this window (do it once)
    target_mountain_share=0.22,           # B1 cover band is 20-30 % of land
    basin_uplift_max=0.08,                # enclosed low-uplift components are intermontane basins
    basin_min_km2=1500.0,
    basin_plain_share=0.55,               # by position hash: plain (softer rock) or hills (small uplift)
    basin_hill_uplift=0.22,
    basin_plain_erodibility=3.0,
    coast_su_scale_m=2000.0,              # symmetric elevation proxy fed to the B1 coast rule (2000 * landform)
    coast_extra_octaves=((5000., 0.09),), # one finer octave beyond B1's 90/36/14 km for the ~1 km regional grid
    plains_relief_m=45.0,                 # gentle swells on unuplifted land so plains are not dead flat
    plains_relief_layers=((40_000., 1.0), (15_000., .55), (6_000., .3)),
    floor_ref_m=2000.0,
    uplift_smooth_m=3000.0,
    relief_zones=((420_000., 1.0), (160_000., .5)),
    relief_contrast=0.9,                  # exp(0.9 * fbm): roughly x0.2 to x5 between zones
    erodibility_noise=((24_000., .35), (9_000., .15)),
)


def landform(world_seed, x_m, z_m):
    from terrain_pipeline.world_water_layout import landform_field
    # 35% land on the 12,288 km reference square, held to 25-50% inside the planning core
    # unless a land policy is set (world map page: its own frame and band).
    return landform_field(world_seed, x_m, z_m)


def macro_plates(world_seed, first_xz_m, shape, cell_m, plate_warp=None):
    """Plate id grid, per-plate velocity (x, z), land mask and declared crust thickness.

    ``plate_warp``: ((wavelength_m, amplitude_m), ...) domain warp applied before the
    nearest-site test, so plate boundaries curve and kink instead of being Voronoi segments.
    """
    from terrain_pipeline.hydrology_planning import _hash01, nearest_macro_site_candidates
    from terrain_pipeline.analytic_uplift_relief import value_noise
    nz, nx = shape
    X, Z = np.meshgrid(first_xz_m[0] + np.arange(nx) * cell_m, first_xz_m[1] + np.arange(nz) * cell_m)
    Xw, Zw = X, Z
    if plate_warp:
        Xw, Zw = X.astype(np.float64).copy(), Z.astype(np.float64).copy()
        for i, (wavelength, amplitude) in enumerate(plate_warp):
            Xw += amplitude * value_noise(X, Z, wavelength, world_seed, f'plate-warp-x-{i}')
            Zw += amplitude * value_noise(X, Z, wavelength, world_seed, f'plate-warp-z-{i}')
    _, sx, sz = nearest_macro_site_candidates(int(world_seed), Xw, Zw, SPAN_M, k=2)
    keys = np.stack([sx[0].ravel(), sz[0].ravel()], 1)
    sites, plate = np.unique(keys, axis=0, return_inverse=True)
    angle = np.array([2.0 * np.pi * _hash01(int(world_seed), int(ax), int(az), 731) for ax, az in sites])
    velocities = PLATE_SPEED_M_PER_STEP * np.stack([np.cos(angle), np.sin(angle)], 1)
    land = landform(world_seed, X, Z) > 0.0
    thickness = np.where(land, CONTINENTAL_CRUST_M, OCEANIC_CRUST_M)
    return plate.reshape(shape).astype(np.int32), velocities, land, thickness


def orogen_network(world_seed, extent_m, cell_m, *, pad_m=1_500_000.0, params=None, plate_warp=None):
    """Ridge network (world metres) over ``extent_m = (x0, z0, x1, z1)`` plus padding."""
    from terrain_pipeline.mountain_ridges import build_orogen_network
    x0, z0, x1, z1 = extent_m
    first = (x0 - pad_m, z0 - pad_m)
    shape = (int(np.ceil((z1 - z0 + 2 * pad_m) / cell_m)), int(np.ceil((x1 - x0 + 2 * pad_m) / cell_m)))
    plate, velocities, land, thickness = macro_plates(world_seed, first, shape, cell_m, plate_warp)
    p = dict(DEFAULT_PARAMS, **NETWORK_PARAMS, **(params or {}))
    net, meta = build_orogen_network(plate, velocities, land, thickness, cell_m=cell_m, origin_xz_m=first,
                                     world_seed=int(world_seed), params=p)
    meta = dict(meta, algorithm=ALGORITHM_ID, plate_grid=dict(first_xz_m=list(first), shape_zx=list(shape),
                cell_m=cell_m, plates=int(len(velocities))), params=p)
    return net, meta


def tectonic_orogen_network(world_seed, extent_m, *, params=None, plate_warp=None):
    """Build one fixed 24 km kinematic field and the candidate ridge network."""
    from terrain_pipeline.mountain_ridges import build_orogen_network
    from terrain_pipeline.pyramid_tectonics import ALGORITHM_ID as TECTONIC_FIELD_ID, build_tectonic_field

    cell_m = 24_000.0
    pad_m = 1_500_000.0
    minimum = np.floor((np.asarray(extent_m[:2]) - pad_m) / cell_m) * cell_m
    maximum = np.ceil((np.asarray(extent_m[2:]) + pad_m) / cell_m) * cell_m
    first = tuple(minimum)
    shape = tuple((np.rint((maximum - minimum) / cell_m).astype(int) + 1)[::-1])
    plate, velocities, land, declared_thickness = macro_plates(world_seed, first, shape, cell_m, plate_warp)
    field = build_tectonic_field(world_seed, first, plate, velocities, land, declared_thickness / 1000,
                                 cell_m=cell_m)
    crust = field.sample(first, shape, cell_m)
    p = dict(DEFAULT_PARAMS, **NETWORK_PARAMS, **(params or {}))
    corner = tuple(minimum - cell_m / 2)
    net, meta = build_orogen_network(
        plate, velocities, land, crust.thickness_km * 1000, cell_m=cell_m, origin_xz_m=corner,
        world_seed=int(world_seed), params=p, fast_subduction_prior=crust.fast_subduction,
    )
    meta = dict(meta, algorithm="pyramid-tectonic-orogen-candidate", world_seed=int(world_seed),
                tectonic_field_algorithm=TECTONIC_FIELD_ID,
                plate_grid=dict(first_xz_m=first, shape_zx=shape, cell_m=cell_m, plates=int(len(velocities))))
    return net, meta, field


def orogen_raster(net, first_xz_m, shape, spacing_m, world_seed, params=None):
    """``rasterize_orogen`` on one window: relief_m, footprint, floor_m, hills_m, envelope, ridged, level, belt_id."""
    from terrain_pipeline.mountain_ridges import rasterize_orogen
    p = dict(DEFAULT_PARAMS, **(params or {}))
    return rasterize_orogen(net, tuple(shape), tuple(first_xz_m), float(spacing_m), world_seed=int(world_seed), params=p)


def window_inputs(world_seed, net, first_xz_m, shape, spacing_m, params=None):
    """Base floor, uplift and erodibility on one window for ``analytic_uplift_relief``.

    The base keeps the old surface's land layout and low-frequency swell
    (``23 + 690 * landform + shore * 220 * swell``; sea ``3600 * landform``) but
    not its plate-distance uplift. Uplift is the ridge-network envelope plus a share
    of the belt platform, lightly smoothed, times a log-normal relief-zone field.
    """
    from scipy.ndimage import gaussian_filter
    from diffusion.geographic_noise import field
    from terrain_pipeline.analytic_uplift_relief import fbm
    p = dict(WINDOW_DEFAULTS, **(params or {}))
    raster = orogen_raster(net, first_xz_m, shape, spacing_m, world_seed,
                           dict(floor_edge=p['floor_edge'], belt_warp_km=p['belt_warp_km']))
    nz, nx = shape
    X, Z = np.meshgrid(first_xz_m[0] + np.arange(nx) * spacing_m, first_xz_m[1] + np.arange(nz) * spacing_m)
    lf = landform(world_seed, X, Z)
    land = coast_land(world_seed, lf, first_xz_m, shape, spacing_m, p)
    swell = field(X, Z, int(world_seed), 491, ((620_000., 1.), (185_000., .35), (46_000., .09)))
    lf_land = np.maximum(lf, 0.0)
    shore = np.clip(lf_land * 12., 0., 1.)
    from scipy.ndimage import distance_transform_edt
    off_km = distance_transform_edt(~land, sampling=spacing_m / 1000.0)
    sea = np.minimum(np.minimum(-2.0, 3600. * lf), -2.0 - 6.0 * off_km)   # new bays start shallow
    base = np.where(land, np.maximum(1., 23. + 690. * lf_land + shore * 220. * swell), sea)
    level = np.asarray(raster['level'])
    weight = np.ones(level.shape)
    for lv, w in enumerate(p['level_weights'], start=1):
        weight[level == lv] = w
    uplift = (p['floor_weight'] * np.asarray(raster['floor_m'], np.float64) / p['floor_ref_m']
              + np.asarray(raster['envelope'], np.float64) * weight)
    uplift = gaussian_filter(uplift, p['uplift_smooth_m'] / spacing_m)
    zones = np.exp(p['relief_contrast'] * fbm(X, Z, p['relief_zones'], world_seed, 'relief-zones'))
    if p.get('uplift_cut') is None:
        # Calibrate once (e.g. on the full regional window) so the uplifted share of land hits the target;
        # callers then pass the returned cut to every other window so shares stay consistent.
        p['uplift_cut'] = calibrate_cut(uplift, zones, land, p['target_mountain_share'])
    cut = float(p['uplift_cut'])
    uplift = np.maximum(uplift - cut, 0.0) / (1.0 - cut)
    uplift = np.where(land, uplift * zones, 0.0)
    erodibility = np.exp(fbm(X, Z, p['erodibility_noise'], world_seed, 'erodibility'))
    uplift, erodibility, basins = _basins(uplift, erodibility, land, X, Z, spacing_m, world_seed, p)
    flat = np.clip(1.0 - uplift / 0.15, 0.0, 1.0) * land
    swells = p['plains_relief_m'] * fbm(X, Z, p['plains_relief_layers'], world_seed, 'plains-swells')
    base = np.where(land, np.maximum(1.0, base + swells * flat * np.clip(base / 60.0, 0.0, 1.0)), base)
    return dict(base=base, uplift=uplift, erodibility=erodibility, land=land, X=X, Z=Z,
                zones=zones, raster=raster, basins=basins, params=p)


MOUNTAIN_UPLIFT = 0.05   # uplift above this counts as mountain land


def calibrate_cut(uplift_pre_cut, zones, land, target_share, iterations=40):
    """Bisection on the uplift cut so that ``share(final uplift > MOUNTAIN_UPLIFT)`` on land equals the target."""
    pre = np.asarray(uplift_pre_cut, np.float64)[land]
    zz = np.asarray(zones, np.float64)[land]
    lo, hi = 0.0, 0.95
    for _ in range(iterations):
        cut = 0.5 * (lo + hi)
        share = float(((np.maximum(pre - cut, 0.0) / (1.0 - cut)) * zz > MOUNTAIN_UPLIFT).mean())
        lo, hi = (cut, hi) if share > target_share else (lo, cut)
    return 0.5 * (lo + hi)


def coast_land(world_seed, lf, first_xz_m, shape, spacing_m, params=None):
    """Land mask from the approved B1 coast rule (``world_terrain._coast``), reused as is.

    B1 adds 250 m of absolute-coordinate fBm (90/36/14 km, same seeds) to an elevation proxy,
    keeps ``proxy + noise > 0`` and removes small ocean/land specks. Here the proxy is a
    symmetric ``coast_su_scale_m * landform`` and one finer octave is appended for the regional
    grid. Each point is decided by the same continuous field, so the world and regional
    layers agree; only speck removal depends on the window.
    """
    from terrain_pipeline import world_terrain as wt
    p = dict(WINDOW_DEFAULTS, **(params or {}))
    extra = tuple(p['coast_extra_octaves'])
    q = dict(wt.DEFAULTS, spacing_m=float(spacing_m), periodic_x=False,
             coast_wavelengths_km=tuple(wt.DEFAULTS['coast_wavelengths_km']) + tuple(w / 1000.0 for w, _ in extra),
             coast_weights=tuple(wt.DEFAULTS['coast_weights']) + tuple(a for _, a in extra))
    su = p['coast_su_scale_m'] * np.asarray(lf, np.float64)
    return wt._coast(su, su <= 0.0, tuple(shape), tuple(first_xz_m), float(spacing_m), q, wt.subseeds_for(int(world_seed)))


def _pointwise(function, x, z, *args):
    return function(x, z, *args)


def _strip_evaluator(rows):
    if rows is None:
        return _pointwise

    def evaluate(function, x, z, *args):
        result = np.empty(x.shape, dtype=np.float64)
        for row in range(0, x.shape[0], rows):
            strip = slice(row, row + rows)
            result[strip] = function(x[strip], z[strip], *args)
        return result

    return evaluate


def _basins(uplift, erodibility, land, X, Z, spacing_m, world_seed, p, *, evaluate=_pointwise):
    """Enclosed low-uplift land (not touching sea or window edge) becomes a plain or a hill basin.

    Plain basins get softer rock in and around them, so their outlet gorge cuts deeper and the
    floor sits lower; hill basins get a small textured uplift. The kind is a hash of the
    basin centroid snapped to a 50 km lattice, so overlapping windows agree for whole basins.
    """
    from scipy.ndimage import gaussian_filter, label
    from terrain_pipeline.analytic_uplift_relief import fbm, value_noise
    low = land & (uplift < p['basin_uplift_max'])
    lab, n = label(low)
    coast = np.roll(~land, 1, 0) | np.roll(~land, -1, 0) | np.roll(~land, 1, 1) | np.roll(~land, -1, 1)
    edge = (set(np.unique(np.concatenate([lab[0], lab[-1], lab[:, 0], lab[:, -1]])).tolist())
            | set(np.unique(lab[coast]).tolist()))
    cell_km2 = spacing_m * spacing_m / 1e6
    sizes = np.bincount(lab.ravel(), minlength=n + 1)
    plain = np.zeros(uplift.shape, bool)
    hills = np.zeros(uplift.shape, bool)
    record = []
    for k in range(1, n + 1):
        if k in edge or sizes[k] * cell_km2 < p['basin_min_km2']:
            continue
        m = lab == k
        cx, cz = float(X[m].mean()), float(Z[m].mean())
        u = value_noise(np.array([round(cx / 5e4) + .5]), np.array([round(cz / 5e4) + .5]), 1.0, world_seed, 'basin-kind')
        kind = 'plain' if 0.5 * (float(u[0]) + 1.0) < p['basin_plain_share'] else 'hills'
        (plain if kind == 'plain' else hills)[m] = True
        record.append(dict(km2=round(sizes[k] * cell_km2), kind=kind, centre_xz_m=[round(cx), round(cz)]))
    near_plain = (gaussian_filter(plain.astype(float), 15000. / spacing_m) > 0.02).astype(float)
    ring = gaussian_filter(near_plain, 20000. / spacing_m)
    erodibility = erodibility * (1.0 + (p['basin_plain_erodibility'] - 1.0) * np.clip(ring * 1.5, 0, 1))
    hill_mask = gaussian_filter(hills.astype(float), 6000. / spacing_m)
    texture = np.clip(0.6 + 0.4 * evaluate(fbm, X, Z, ((30000., 1.), (11000., .5)), world_seed, 'basin-hills'), 0.2, 1.2)
    uplift = uplift + p['basin_hill_uplift'] * hill_mask * texture * land
    return uplift, erodibility, record


# ---------------------------------------------------------------- fractal allocation (2026-11-26)
# User review: mountain areas looked like narrow straight strips and plateau edges were too smooth.
# Real mountain regions have random, fractal outlines; mountains may also sit inside plates.
# The ridge network keeps the ridge linework; WHERE mountains are comes from a potential field
# (belt structure + intraplate massifs + full-spectrum fBm) thresholded at one world-wide level.
PLATE_WARP = ((600_000., 300_000.), (200_000., 100_000.), (70_000., 35_000.))
FRACTAL_DEFAULTS = dict(
    belt_potential_sigma_m=35_000.,        # broad belt structure from the ridge envelope
    belt_saturation=0.15,                  # S = 1 - exp(-blurred_envelope / saturation)
    intraplate_layers=((900_000., 1.0), (350_000., .5)),
    intraplate_on=(0.38, 0.70),            # smoothstep window on the intraplate field (round 7: rarer)
    intraplate_weight=0.55,                # round 7: 0.85 merged massifs into one mega-region
    fractal_octaves_km=(800., 400., 200., 100., 50., 25., 12.),
    fractal_h=0.9,                         # round 7: 0.75 / 6 km gave boundary dimension 1.67 (refs 1.25-1.6)
    fractal_amp=0.55,
    edge_width=0.03,                       # smoothstep half width around the threshold
    share_range=(0.15, 0.35),              # world-wide mountain share drawn per world seed
    massif_floor=0.35,                     # uplift everywhere inside the region; linework adds the rest
    linework_sigma_m=3_000., linework_ref=0.6,
    plateau_layers=((700_000., 1.0), (250_000., .5)),
    plateau_threshold=0.50,                # round 7: crisp plateau region, no wide smoothstep ring
    plateau_min_km2=2000.0,
    escarpment_width_m=6000.0,             # rim ramp inside the plateau, measured from its edge
    plateau_uplift=0.06,                   # interior: low, so the top stays fairly level
    plateau_rim_width_m=15000.0,           # hard-rock rim band inside the plateau outline
    plateau_rim_uplift=0.9,                # rim band uplift (times a 0.6-1.4 regional factor)
    plateau_rim_erodibility=0.45,          # hard caprock rim: steeper escarpment
    escarpment_gully=1.0,                  # erosion-filter fade on plateau escarpments (0..1)
)


def _fractal(X, Z, world_seed, purpose, p):
    from terrain_pipeline.analytic_uplift_relief import value_noise
    total = np.zeros(np.shape(X))
    norm = 0.0
    for i, km in enumerate(p['fractal_octaves_km']):
        amp = (km / p['fractal_octaves_km'][0]) ** p['fractal_h']
        total += amp * value_noise(X, Z, km * 1000.0, world_seed, f'{purpose}-{i}')
        norm += amp
    return total / norm


def _historical_plateau_mask(evaluate, x, z, world_seed, p, eligible):
    from terrain_pipeline.analytic_uplift_relief import fbm

    potential = (evaluate(fbm, x, z, p['plateau_layers'], world_seed, 'plateau')
                 + p['fractal_amp'] * evaluate(_fractal, x, z, world_seed, 'plateau-fractal', p))
    return (potential > p['plateau_threshold']) & eligible


def historical_plateau_reference(world_seed, net, origin, shape, spacing_m, threshold):
    """Historical P1 raw plateau and support masks, before the component minimum."""
    p = {**WINDOW_DEFAULTS, **FRACTAL_DEFAULTS}
    evaluate = _strip_evaluator(64)
    raster = orogen_raster(net, origin, shape, spacing_m, world_seed,
                           dict(floor_edge=p['floor_edge'], belt_warp_km=p['belt_warp_km']))
    x, z = np.meshgrid(origin[0] + np.arange(shape[1])*spacing_m,
                       origin[1] + np.arange(shape[0])*spacing_m)
    land = coast_land(world_seed, evaluate(lambda a, b: landform(world_seed, a, b), x, z),
                      origin, shape, spacing_m, p)
    potential, _ = allocation_potential(world_seed, raster, x, z, spacing_m, p, evaluate=evaluate)
    w = p['edge_width']
    t = np.clip((potential - (threshold - w)) / (2*w), 0., 1.)
    eligible = land & (t*t*(3 - 2*t) < .5)
    return _historical_plateau_mask(evaluate, x, z, world_seed, p, eligible), eligible, land


def mountain_share_target(world_seed, p=None):
    """World-wide mountain share drawn once per world seed inside ``share_range``."""
    from terrain_pipeline.analytic_uplift_relief import value_noise
    p = dict(FRACTAL_DEFAULTS, **(p or {}))
    u = 0.5 * (float(value_noise(np.array([0.5]), np.array([0.5]), 1.0, world_seed, 'mountain-share')[0]) + 1.0)
    lo, hi = p['share_range']
    return lo + (hi - lo) * u


def allocation_potential(world_seed, raster, X, Z, spacing_m, p, *, evaluate=_pointwise):
    """(potential, linework) on a window; window-independent except near its edges (35 km blur)."""
    from scipy.ndimage import gaussian_filter
    from terrain_pipeline.analytic_uplift_relief import fbm
    level = np.asarray(raster['level'])
    weight = np.ones(level.shape)
    for lv, w in enumerate(p['level_weights'], start=1):
        weight[level == lv] = w
    env = np.asarray(raster['envelope'], np.float64) * weight
    belt = 1.0 - np.exp(-gaussian_filter(env, p['belt_potential_sigma_m'] / spacing_m) / p['belt_saturation'])
    lo, hi = p['intraplate_on']
    t = np.clip((evaluate(fbm, X, Z, p['intraplate_layers'], world_seed, 'intraplate') - lo) / (hi - lo), 0.0, 1.0)
    intraplate = p['intraplate_weight'] * t * t * (3 - 2 * t)
    potential = np.maximum(belt, intraplate) + p['fractal_amp'] * evaluate(_fractal, X, Z, world_seed, 'mountain-fractal', p)
    linework = np.clip(gaussian_filter(env, p['linework_sigma_m'] / spacing_m) / p['linework_ref'], 0.0, 1.0)
    return potential, linework


def calibrate_threshold(world_seed, net, extent_m, cell_m=24000.0, params=None):
    """Threshold so the world-wide land share above it equals ``mountain_share_target`` (computed once per world)."""
    p = {**WINDOW_DEFAULTS, **FRACTAL_DEFAULTS, **(params or {})}
    x0, z0, x1, z1 = extent_m
    shape = (int(round((z1 - z0) / cell_m)) + 1, int(round((x1 - x0) / cell_m)) + 1)
    raster = orogen_raster(net, (x0, z0), shape, cell_m, world_seed,
                           dict(floor_edge=p['floor_edge'], belt_warp_km=p['belt_warp_km']))
    X, Z = np.meshgrid(x0 + np.arange(shape[1]) * cell_m, z0 + np.arange(shape[0]) * cell_m)
    land = coast_land(world_seed, landform(world_seed, X, Z), (x0, z0), shape, cell_m, p)
    potential, _ = allocation_potential(world_seed, raster, X, Z, cell_m, p)
    share = mountain_share_target(world_seed, p)
    return float(np.quantile(potential[land], 1.0 - share)), share


def window_inputs_fractal(world_seed, net, first_xz_m, shape, spacing_m, threshold, params=None, *,
                          tectonic_field=None, pointwise_rows=None, plateau_outline_fractal=False,
                          plateau_atlas=None, atlas_native_coast=False):
    """Compose a window; an explicit kinematic field supplies physical plateaus."""
    from scipy.ndimage import distance_transform_edt, gaussian_filter
    from diffusion.geographic_noise import field
    from terrain_pipeline.analytic_uplift_relief import fbm
    evaluate = _strip_evaluator(pointwise_rows)

    p = {**WINDOW_DEFAULTS, **FRACTAL_DEFAULTS, **(params or {})}
    raster = orogen_raster(net, first_xz_m, shape, spacing_m, world_seed,
                           dict(floor_edge=p['floor_edge'], belt_warp_km=p['belt_warp_km']))
    nz, nx = shape
    X, Z = np.meshgrid(first_xz_m[0] + np.arange(nx) * spacing_m, first_xz_m[1] + np.arange(nz) * spacing_m)
    lf = evaluate(lambda x, z: landform(world_seed, x, z), X, Z)
    if plateau_atlas is None:
        land = coast_land(world_seed, lf, first_xz_m, shape, spacing_m, p)
    else:
        if tectonic_field is not None or plateau_outline_fractal:
            raise ValueError('A plateau atlas is for the historical P1 elevation outline only')
        atlas_labels, inside_m, land = plateau_atlas.sample(world_seed, first_xz_m, shape, spacing_m)
        if atlas_native_coast:
            land = coast_land(world_seed, lf, first_xz_m, shape, spacing_m, p)
    swell = evaluate(field, X, Z, int(world_seed), 491, ((620_000., 1.), (185_000., .35), (46_000., .09)))
    lf_land = np.maximum(lf, 0.0)
    shore = np.clip(lf_land * 12., 0., 1.)
    off_km = distance_transform_edt(~land, sampling=spacing_m / 1000.0)
    sea = np.minimum(np.minimum(-2.0, 3600. * lf), -2.0 - 6.0 * off_km)
    base = np.where(land, np.maximum(1., 23. + 690. * lf_land + shore * 220. * swell), sea)

    potential, linework = allocation_potential(world_seed, raster, X, Z, spacing_m, p, evaluate=evaluate)
    w = p['edge_width']
    t = np.clip((potential - (threshold - w)) / (2 * w), 0.0, 1.0)
    region = t * t * (3 - 2 * t) * land
    zones = np.exp(p['relief_contrast'] * evaluate(fbm, X, Z, p['relief_zones'], world_seed, 'relief-zones'))
    uplift = region * (p['massif_floor'] + (1.0 - p['massif_floor']) * linework) * zones

    if tectonic_field is not None:
        crust = tectonic_field.sample(first_xz_m, shape, spacing_m)
        rock = np.exp(fbm(X, Z, p['erodibility_noise'], world_seed, 'erodibility'))
        andes_ids = net.get('fast_subduction_belt_ids', ())
        andes = np.isin(raster['belt_id'], andes_ids) & (raster['footprint'] >= .38) & land
        crust_height = crust.isostasy_m + crust.mantle_uplift_m + crust.hotspot_uplift_m
        initial = np.where(land, base + crust_height, base)
        # The Andes platform from the ridge solver is measured relative to the
        # lowland base; combine with isostasy without adding the same rise twice.
        initial = np.where(andes, np.maximum(initial, base + raster['floor_m']), initial)
        outline_delta_m = 180.0 * _fractal(X, Z, world_seed, 'plateau-threshold', p)
        potential_m = initial + outline_delta_m
        plateau = land & ((potential_m >= 1500.0) | andes)
        rim = plateau & (potential_m < 1750.0)
        cap = np.maximum(rim, crust.hard_cap) * land
        uplift, rock, basins = _basins(uplift, rock, land, X, Z, spacing_m, world_seed, p)
        rock *= 1.0 - (1.0 - p['plateau_rim_erodibility']) * cap
        flat = np.clip(1.0 - uplift / 0.15, 0.0, 1.0) * land
        waves = p['plains_relief_m'] * fbm(
            X, Z, ((200_000., 1.0), (90_000., .55), (50_000., .3)), world_seed, 'plains-swells',
        )
        lowland_delta = waves * flat * np.clip(base / 60.0, 0.0, 1.0) + crust.rift_m
        floor = np.where(land, base + lowland_delta, base)
        initial = np.where(land, initial + lowland_delta, base)
        return dict(base=initial, floor=floor, uplift=uplift, erodibility=rock, land=land, X=X, Z=Z, zones=zones,
                    raster=raster, basins=basins, region=region, plateau=plateau, rock_cap=cap,
                    crust=crust, rift=crust.rift_m < 0, andes_plateau=andes, threshold=threshold, params=p)

    # Historical pilot has its own fractal field outside mountain regions.
    # Its rim and independent noise are not used by the kinematic candidate.
    # Height is raised in the base,
    # escarpment band handed to the erosion filter so the rim is dissected, not smooth.
    # Round 7: the plateau region is crisp (fractal outline from the field), and the rise happens in a
    # narrow rim measured by distance inside the region, so there is no wide smooth ring around it.
    from scipy.ndimage import label
    if plateau_atlas is not None:
        core = (atlas_labels > 0) & land
    elif plateau_outline_fractal:
        from .plateau_outline import potential as plateau_potential, screen

        # Evaluate an extra 96 km before screening; a cut component is not a circle test.
        halo = int(np.ceil(96_000. / spacing_m))
        extended_shape = (nz + 2 * halo, nx + 2 * halo)
        extended_origin = tuple(c - halo * spacing_m for c in first_xz_m)
        xx, zz = np.meshgrid(first_xz_m[0] + np.arange(-halo, nx + halo) * spacing_m,
                             first_xz_m[1] + np.arange(-halo, nz + halo) * spacing_m)
        extended_raster = orogen_raster(
            net, extended_origin, extended_shape, spacing_m, world_seed,
            dict(floor_edge=p['floor_edge'], belt_warp_km=p['belt_warp_km']))
        extended_land = coast_land(
            world_seed, evaluate(lambda x, z: landform(world_seed, x, z), xx, zz),
            extended_origin, extended_shape, spacing_m, p)
        extended_mountains, _ = allocation_potential(
            world_seed, extended_raster, xx, zz, spacing_m, p, evaluate=evaluate)
        del extended_raster
        active = evaluate(lambda x, z: plateau_potential(
            x, z, world_seed, p['plateau_layers'],
            lambda xw, zw: p['fractal_amp'] * _fractal(xw, zw, world_seed, 'plateau-fractal', p),
            spacing_m), xx, zz) > p['plateau_threshold']
        active &= extended_land & (extended_mountains < threshold)
        inner = (slice(halo, -halo), slice(halo, -halo))
        active[inner] &= land & (region < .5)
        core = screen(active, spacing_m, p['plateau_min_km2'])[inner].copy()
        del xx, zz, extended_land, extended_mountains, active
    else:
        core = _historical_plateau_mask(evaluate, X, Z, world_seed, p, land & (region < 0.5))
        lab, n = label(core)
        if n:
            sizes = np.bincount(lab.ravel()) * (spacing_m * spacing_m / 1e6)
            core &= ~((sizes < p['plateau_min_km2'])[lab] & (lab > 0))
    # Pad by edge replication so a plateau cut by the window border gets no false rim there.
    if plateau_atlas is None:
        pad = int(np.ceil(1.5 * p['escarpment_width_m'] / spacing_m)) + 1
        inside_m = distance_transform_edt(np.pad(core, pad, mode='edge'), sampling=spacing_m)[pad:-pad, pad:-pad]
    # Round 8 (user chose option A): the plateau is made by the stream-power solution, not by raising the
    # base. A hard-rock rim band gets strong uplift; the interior gets little. Interior heights are set by
    # the outlets through the rim, so the top stays fairly level; big rivers cut gorges through the rim and
    # small catchments dissect the escarpment.
    rim_w = p['plateau_rim_width_m']
    rim_band = core & (inside_m < rim_w)
    tr = np.clip(inside_m / p['escarpment_width_m'], 0.0, 1.0)
    plateau = tr * tr * (3 - 2 * tr) * core
    h_zone = 0.5 * (1.0 + evaluate(fbm, X, Z, ((500_000., 1.),), world_seed, 'plateau-height'))
    rim_gain = p['plateau_rim_uplift'] * (0.6 + 0.8 * h_zone)
    rim_weight = None if plateau_atlas is None else plateau_atlas.rim_weight(
        world_seed, first_xz_m, shape, spacing_m)
    if rim_weight is not None:
        rim_gain *= rim_weight
    uplift = uplift + core * p['plateau_uplift'] + rim_band * rim_gain * np.clip(tr * 3.0, 0.0, 1.0)
    rim = rim_band
    escarpment = rim.astype(float) * p['escarpment_gully']

    erodibility = np.exp(evaluate(fbm, X, Z, p['erodibility_noise'], world_seed, 'erodibility'))
    rim_rock = p['plateau_rim_erodibility'] if rim_weight is None else (
        1.0 - (1.0 - p['plateau_rim_erodibility']) * rim_weight)
    erodibility = erodibility * np.where(rim_band, rim_rock, 1.0)
    uplift, erodibility, basins = _basins(uplift, erodibility, land, X, Z, spacing_m, world_seed, p, evaluate=evaluate)
    flat = np.clip(1.0 - uplift / 0.15, 0.0, 1.0) * land
    swells = p['plains_relief_m'] * evaluate(fbm, X, Z, p['plains_relief_layers'], world_seed, 'plains-swells')
    base = np.where(land, np.maximum(1.0, base + swells * flat * np.clip(base / 60.0, 0.0, 1.0)), base)
    gully_fade = np.maximum(np.clip(uplift / 0.15, 0.0, 1.0), escarpment) * land
    if plateau_atlas is None:
        rim_with_neighbours = rim | np.roll(rim, 1, 0) | np.roll(rim, -1, 0) | np.roll(rim, 1, 1) | np.roll(rim, -1, 1)
    else:
        rim_with_neighbours = plateau_atlas.escarpment(world_seed, first_xz_m, shape, spacing_m, rim_w)
        if atlas_native_coast:
            rim_with_neighbours &= land
    return dict(base=base, uplift=uplift, erodibility=erodibility, land=land, X=X, Z=Z, zones=zones,
                raster=raster, basins=basins, region=region, plateau=plateau, gully_fade=gully_fade,
                escarpment=rim_with_neighbours,
                threshold=threshold, params=p)
