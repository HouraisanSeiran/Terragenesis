"""Game-track candidate: uplift-driven steady-state stream-power relief.

Candidate only (2026-11-25): not wired into ``world_terrain`` or any default
path. Implemented from the steady-state stream-power equation, with no external
code ported.

At steady state, uplift balances fluvial incision: ``U = K A^m S^n``. With
``n = 1`` the channel slope is ``S = U / (K A^m)``. Heights are integrated
upstream from base level along the receiver tree: ``relief = relief[rec] + S * L``.
Rivers and ridges therefore come from the same drainage tree, and divides are
where relief peaks.

* The base surface keeps plains and plateaus at the supplied height. Only
  uplifted ground gains stream-power relief: ``h = base + relief``.
* Uplift and erodibility are modulated by deterministic value noise in absolute
  world coordinates (lattice hash from ``procedural_mountain_erosion``), so
  adjacent windows agree.
* Routing is TG ``drainage.route`` (graph mesh, no D8); area is TG
  ``accumulate_graph``. The tree is re-routed on each new surface for a few
  iterations, because the analytic solution is only steady for a fixed tree.
* No sediment, lakes or transient evolution. Closed basins are filled by the
  router; lakes come from the usual TG water pass on the final bed.
"""
from __future__ import annotations

import hashlib

import numpy as np

ALGORITHM_ID = 'analytic-uplift-spl-v0'
DEFAULTS = dict(
    area_exponent=0.45,          # m (n = 1); concavity m/n within the usual 0.35-0.6 band
    max_slope=0.75,              # hillslope threshold, about 37 degrees
    iterations=3,
    uplift_noise=((90000., .30), (32000., .18)),      # (wavelength m, relative amplitude)
    erodibility_noise=((24000., .35), (9000., .15)),
    initial_perturbation=((14000., 25.), (5000., 10.)),  # metres added to the first routing surface only
)


def _seed(world_seed, purpose):
    data = f'{ALGORITHM_ID}:{world_seed}:{purpose}'.encode('ascii')
    return np.uint64(int.from_bytes(hashlib.sha256(data).digest()[:8], 'little'))


def value_noise(x_m, z_m, wavelength_m, world_seed, purpose):
    """Smooth lattice value noise in [-1, 1] at absolute metre coordinates."""
    from terrain_pipeline.procedural_mountain_erosion import _random
    seed = _seed(world_seed, purpose)
    px, pz = np.asarray(x_m, np.float64) / wavelength_m, np.asarray(z_m, np.float64) / wavelength_m
    ix, iz = np.floor(px).astype(np.int64), np.floor(pz).astype(np.int64)
    fx, fz = px - ix, pz - iz
    ux, uz = fx * fx * (3 - 2 * fx), fz * fz * (3 - 2 * fz)
    corner = lambda ox, oz: _random(ix + ox, iz + oz, seed) * 2.0 - 1.0
    top = corner(0, 0) * (1 - ux) + corner(1, 0) * ux
    bottom = corner(0, 1) * (1 - ux) + corner(1, 1) * ux
    return top * (1 - uz) + bottom * uz


def fbm(x_m, z_m, layers, world_seed, purpose):
    out = np.zeros(np.broadcast(np.asarray(x_m), np.asarray(z_m)).shape)
    for i, (wavelength, amplitude) in enumerate(layers):
        out += amplitude * value_noise(x_m, z_m, wavelength, world_seed, f'{purpose}-{i}')
    return out


def _integrate_py(order, receiver, step_m, nx, slope):
    relief = np.zeros(receiver.size)
    for cell in order:                          # receivers precede donors
        r = receiver[cell]
        if r < 0:
            continue
        dz = cell // nx - r // nx
        dx = cell % nx - r % nx
        relief[cell] = relief[r] + slope[cell] * step_m * np.sqrt(dx * dx + dz * dz)
    return relief


_INTEGRATE = None


def _integrate(order, receiver, step_m, nx, slope):
    global _INTEGRATE
    if _INTEGRATE is None:
        try:
            from numba import njit
            _INTEGRATE = njit(cache=False)(_integrate_py)
        except ImportError:  # pragma: no cover - TG runtime ships numba
            _INTEGRATE = _integrate_py
    return _INTEGRATE(order, receiver, step_m, nx, slope)


def steady_state_relief(base_m, uplift, erodibility, fixed_mask, spacing_m, first_xz_m, *,
                        target_relief_m=None, slope_scale=None, world_seed, params=None, log=None):
    """Return (height_m, info) for one finite window.

    ``base_m``: floor surface (plains/plateaus) in metres; ``uplift``: relative
    uplift >= 0 (only its pattern matters, the scale is calibrated); ``erodibility``:
    relative K > 0; ``fixed_mask``: cells held at ``base_m`` (sea, open window edge);
    Either ``slope_scale`` (fixed world-wide U/K -> slope factor, preferred: relief then
    differs between regions) or ``target_relief_m`` (99th percentile relief above base
    on uplifted land, recalibrated per window) must be given.
    """
    from terrain_pipeline.drainage import accumulate_graph, route
    p = dict(DEFAULTS, **(params or {}))
    base = np.asarray(base_m, np.float64)
    U = np.asarray(uplift, np.float64)
    K = np.asarray(erodibility, np.float64)
    fixed = np.asarray(fixed_mask, bool)
    nz, nx = base.shape
    cell_area = spacing_m * spacing_m
    x = first_xz_m[0] + np.arange(nx) * spacing_m
    z = first_xz_m[1] + np.arange(nz) * spacing_m
    X, Z = np.meshgrid(x, z)
    surface = base + fbm(X, Z, p['initial_perturbation'], world_seed, 'perturb') * (~fixed)
    uplifted = U > 1e-3
    info = dict(algorithm=ALGORITHM_ID, params={k: v for k, v in p.items()}, iterations=[])
    height = surface
    for it in range(int(p['iterations'])):
        routing = route(surface, fixed, spacing_m, origin_world_xz=tuple(first_xz_m), world_seed=world_seed)
        receiver = np.asarray(routing.receiver, np.int64)
        order = np.asarray(routing.order, np.int64)
        area = accumulate_graph(receiver, order, np.full(receiver.size, cell_area))
        raw = (U.ravel() / (K.ravel() * area ** p['area_exponent'])) * (~fixed.ravel())
        unit = _integrate(order, receiver, float(spacing_m), nx, raw)
        if slope_scale is not None:
            scale = float(slope_scale)
        else:
            scale = float(target_relief_m) / max(float(np.percentile(unit.reshape(base.shape)[uplifted], 99)), 1e-12) \
                if uplifted.any() else 0.0
        slope = np.minimum(raw * scale, p['max_slope'])
        relief = _integrate(order, receiver, float(spacing_m), nx, slope).reshape(base.shape)
        height = np.where(fixed, base, base + relief)
        info['iterations'].append(dict(iteration=it, slope_scale=scale,
                                       capped_fraction=float((raw * scale > p['max_slope']).mean()),
                                       relief_p99_m=float(np.percentile(relief[uplifted], 99)) if uplifted.any() else 0.))
        if log:
            log(info['iterations'][-1])
        surface = height
    info['receiver'], info['order'], info['area_m2'] = receiver, order, area.reshape(base.shape)
    return height, info


VALLEY_DEFAULTS = dict(
    min_area_m2=1.0e9,          # rivers draining >= 1,000 km2 get an alluvial floor
    width_m_at_1e9=1500.0,      # floor half-width = 1.5 km * (area / 1e9 m2) ** width_exponent
    width_exponent=0.4,
    max_half_width_m=12000.0,
    rise_m=25.0,                # the floor rises this much from the channel to its edge
    bins=6,
)


def valley_floors(height_m, area_m2, fixed_mask, spacing_m, params=None, protect_mask=None):
    """Flatten alluvial valley floors beside large rivers (game-track declared process).

    Steady-state stream power carves V valleys everywhere; large rivers in reality flow on
    wide, nearly flat floors. For channel cells with drainage area >= ``min_area_m2`` the
    floor half-width grows as ``area ** width_exponent``. Cells within that distance are
    lowered (never raised) to the nearest channel cell's height plus a small quadratic rise.
    Fixed (sea, window edge) cells and channel cells keep their heights, so the river long
    profile is unchanged.
    """
    from scipy.ndimage import distance_transform_edt
    p = dict(VALLEY_DEFAULTS, **(params or {}))
    h = np.asarray(height_m, np.float64)
    area = np.asarray(area_m2, np.float64)
    fixed = np.asarray(fixed_mask, bool)
    if protect_mask is not None:            # e.g. plateau escarpments: no alluvial trough along the cliff foot
        fixed = fixed | np.asarray(protect_mask, bool)
    out = h.copy()
    channel = (area >= p['min_area_m2']) & ~fixed
    if not channel.any():
        return out, 0
    top = max(float(area[channel].max()), p['min_area_m2'] * 1.0001)
    edges = np.geomspace(p['min_area_m2'], top, int(p['bins']) + 1)
    touched = np.zeros(h.shape, bool)
    for lo in edges[:-1]:
        ch = channel & (area >= lo)
        width = min(p['width_m_at_1e9'] * (lo / 1e9) ** p['width_exponent'], p['max_half_width_m'])
        dist, (iz, ix) = distance_transform_edt(~ch, sampling=spacing_m, return_indices=True)
        floor = h[iz, ix] + p['rise_m'] * (dist / width) ** 2
        lower = (dist <= width) & ~fixed & ~ch & (floor < out)
        out[lower] = floor[lower]
        touched |= lower
    return out, int(touched.sum())
