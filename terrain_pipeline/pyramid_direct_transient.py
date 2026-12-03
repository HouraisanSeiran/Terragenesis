"""Explicit experiment: n=1 implicit incision plus finite-difference diffusion.

This is a finite-window cost probe, not the steady solver's front-restoration
option. Time has the same model units as length/(K*A**m); D is in m²/model time.
No default generation entry calls this module.
"""
import time
import numpy as np
from numba import njit, prange
from .drainage import accumulate_flow
from .planning_flow import equivalent_local_area, upstream_runoff_factor
from .pyramid_erosion import _LevelRouting
from .world_terrain import _incise_in_receiver_order


@njit(cache=True, parallel=True)
def _jacobi(rhs, current, fixed, alpha):
    result = current.copy()
    for z in prange(1, rhs.shape[0] - 1):
        for x in range(1, rhs.shape[1] - 1):
            if not fixed[z, x]:
                result[z, x] = (rhs[z, x] + alpha * (
                    current[z-1, x] + current[z+1, x]
                    + current[z, x-1] + current[z, x+1])) / (1 + 4*alpha)
    return result


@njit(cache=True, parallel=True)
def _weighted_jacobi(rhs, current, support, alpha):
    result = current.copy()
    for z in prange(1, rhs.shape[0] - 1):
        for x in range(1, rhs.shape[1] - 1):
            w = support[z, x]
            if w == 0:
                continue
            north = alpha * min(w, support[z-1, x])
            south = alpha * min(w, support[z+1, x])
            west = alpha * min(w, support[z, x-1])
            east = alpha * min(w, support[z, x+1])
            result[z, x] = (rhs[z, x] + north*current[z-1, x] +
                            south*current[z+1, x] + west*current[z, x-1] +
                            east*current[z, x+1]) / (1 + north + south + west + east)
    return result


def integrate(initial, uplift_rate, erodibility, mesh, outlets, *, age, steps,
              diffusion_coefficient, fixed_height=None, area_exponent=.45,
              diffusion_sweeps=12, time_limit_s=1800, progress=None,
              external_area_m2=None, routing_rule=None, world_seed=20260903,
              suppress_submerged_incision=False, routing_observer=None,
              rebound_fraction=0., rebound_cutoff_m=100000., rebound_land=None,
              runoff_mm=None, runoff_reference_mm=None, runoff_exponent=.5,
              lithology_index=None, lithology_ratio=6., runoff_multiplier_bounds=None,
              diffusion_support=None, domain_mask=None, locked_receiver=None,
              annual_runoff_mm=None, reference_runoff_mm=None, external_effective_area_m2=None):
    """Fixed-step backward Euler incision; fixed-sweep implicit diffusion.

    Incision and diffusion are operator-split. Report the discrete diffusion
    residual so a fixed Jacobi iteration count is not presented as exact.
    A positive rebound_fraction adds a land-normalized Gaussian low-pass of
    each step's incision back to the movable land bed. rebound_cutoff_m is
    its half-power wavelength in metres. The default zero keeps the legacy
    update unchanged. Optional diffusion support in [0, 1] uses symmetric edge
    weights; fixed cells and zero-support cells exchange no diffusive flux.

    Basin blocks (hash routing only): ``domain_mask`` limits routing and
    erosion to an irregular block; cells outside keep their height and no water
    crosses the block edge except at outlets. ``locked_receiver`` (-1 = free)
    fixes a channel as in ``HashTieRouting``; its cells keep their initial
    height (the prescribed profile) and carry water to their outlet.

    Flow erosion: with ``annual_runoff_mm`` and ``reference_runoff_mm`` the
    incision coefficient is multiplied by the shared upstream runoff factor.
    ``external_effective_area_m2`` is then the runoff-weighted counterpart of
    ``external_area_m2`` and is required with it. The legacy ``runoff_mm``
    erodibility modifier is a different, unsynced option.
    """
    if runoff_mm is not None or lithology_index is not None:
        from .pyramid_erosion_modifiers import effective_erodibility
        erodibility = effective_erodibility(
            erodibility, runoff_mm=runoff_mm, runoff_reference_mm=runoff_reference_mm,
            runoff_exponent=runoff_exponent, lithology_index=lithology_index,
            lithology_ratio=lithology_ratio, runoff_multiplier_bounds=runoff_multiplier_bounds)
    h = np.array(initial, dtype=np.float64, copy=True)
    fixed = outlets.copy() if fixed_height is None else fixed_height | outlets
    domain = None
    if domain_mask is not None or locked_receiver is not None:
        if routing_rule != 'global-cell-hash':
            raise ValueError('Domain masks and locked channels need global-cell-hash routing')
        if domain_mask is not None:
            domain = np.asarray(domain_mask, dtype=bool)
            if domain.shape != h.shape:
                raise ValueError('Domain mask must match the bed')
            fixed = fixed | ~domain
        if locked_receiver is not None:
            fixed = fixed | (np.asarray(locked_receiver).reshape(h.shape) >= 0)
    if diffusion_support is not None:
        diffusion_support = np.array(diffusion_support, dtype=float, copy=True)
        if (diffusion_support.shape != h.shape or not np.isfinite(diffusion_support).all()
                or np.any((diffusion_support < 0) | (diffusion_support > 1))):
            raise ValueError("Diffusion support must match the bed and lie in [0, 1]")
        diffusion_support[fixed] = 0.
        diffusion_support[[0, -1], :] = 0.
        diffusion_support[:, [0, -1]] = 0.
    pinned = h[fixed].copy()
    if rebound_fraction:
        from scipy.ndimage import gaussian_filter
        if not 0 < rebound_fraction <= 1 or rebound_cutoff_m <= 0:
            raise ValueError("Invalid isostatic rebound parameters")
        rebound_mask = ~fixed if rebound_land is None else np.asarray(rebound_land, bool)
        if rebound_mask.shape != h.shape:
            raise ValueError("Rebound land mask must match the bed")
        sigma_cells = rebound_cutoff_m * np.sqrt(2*np.log(2)) / (2*np.pi*mesh.spacing_m)
        rebound_weight = gaussian_filter(rebound_mask.astype(float), sigma_cells, mode="nearest")
    if routing_rule is None:
        if suppress_submerged_incision or routing_observer is not None:
            raise ValueError('Submerged diagnostics require explicit hash routing')
        routing = _LevelRouting(mesh, outlets, None)
    elif routing_rule == 'global-cell-hash':
        from .pyramid_hash_tie_routing import HashTieRouting
        routing = HashTieRouting(mesh, outlets, world_seed, valid=domain, locked_receiver=locked_receiver)
    else:
        raise ValueError('Unknown transient routing rule')
    dt = age / steps
    alpha = diffusion_coefficient * dt / mesh.spacing_m**2
    records = []
    local_area = np.full(h.size, mesh.spacing_m**2)
    if external_area_m2 is not None:
        external = np.asarray(external_area_m2, dtype=float)
        if external.shape != h.shape or np.any(external < 0) or not np.isfinite(external).all():
            raise ValueError('External area must be finite, nonnegative and match the window')
        local_area += external.ravel()
    stream_local = None
    if annual_runoff_mm is not None:
        if reference_runoff_mm is None:
            raise ValueError('Flow erosion requires a positive reference runoff')
        if external_area_m2 is not None and external_effective_area_m2 is None:
            raise ValueError('External inflow needs its runoff-weighted area under flow erosion')
        runoff = np.asarray(annual_runoff_mm, dtype=np.float64)
        stream_land = ~np.asarray(outlets, bool)
        if domain is not None:
            stream_land &= domain
            runoff = np.where(domain, runoff, 0.)
        extra = None
        if external_effective_area_m2 is not None:
            extra = np.asarray(external_effective_area_m2, dtype=np.float64)
            if extra.shape != h.shape or np.any(extra < 0) or not np.isfinite(extra).all():
                raise ValueError('External effective area must be finite, nonnegative and match the window')
        stream_local = equivalent_local_area(runoff, stream_land, mesh.spacing_m**2, reference_runoff_mm, extra)
    elif external_effective_area_m2 is not None:
        raise ValueError('External effective area applies only with flow erosion')
    started = time.perf_counter()
    completed = 0
    for index in range(steps):
        if time.perf_counter()-started >= time_limit_s:
            break
        tick = time.perf_counter()
        receiver, order = routing.route(h)
        area = accumulate_flow(receiver, order, local_area.copy())
        if routing_observer is not None:
            routing_observer(index, h, routing.filled, receiver, order, area)
        target = np.maximum(receiver, 0)
        length = np.maximum(np.hypot(mesh.node_x_m-mesh.node_x_m[target],
                                     mesh.node_z_m-mesh.node_z_m[target]), 1.)
        factor = dt * erodibility.ravel() * area**area_exponent / length
        if stream_local is not None:
            weighted_area = accumulate_flow(receiver, order, stream_local)
            factor *= upstream_runoff_factor(area, weighted_area, reference_runoff_mm)
        factor[receiver < 0] = 0
        if suppress_submerged_incision:
            factor[routing.filled > h.ravel()] = 0
        h += dt * uplift_rate
        h[fixed] = pinned
        if rebound_fraction:
            before_incision = h.copy()
        _incise_in_receiver_order(h.ravel(), fixed.ravel(), receiver, order, factor)
        if rebound_fraction:
            erosion = np.maximum(before_incision - h, 0.)
            erosion[~rebound_mask] = 0.
            correction = gaussian_filter(erosion, sigma_cells, mode="nearest")
            correction *= rebound_fraction / np.maximum(rebound_weight, 1e-7)
            h[~fixed & rebound_mask] += correction[~fixed & rebound_mask]
            del before_incision, erosion, correction
        del target, length, factor
        error = 0.
        if diffusion_coefficient != 0 and diffusion_support is not None:
            rhs = h.copy()
            for _ in range(diffusion_sweeps):
                h = _weighted_jacobi(rhs, h, diffusion_support, alpha)
            next_sweep = _weighted_jacobi(rhs, h, diffusion_support, alpha)
            error = float(np.max(np.abs(next_sweep-h)) * (1 + 4*abs(alpha)))
            del rhs, next_sweep
        elif diffusion_coefficient != 0:
            rhs = h.copy()
            for _ in range(diffusion_sweeps):
                h = _jacobi(rhs, h, fixed, alpha)
            defect = ((1+4*alpha)*h[1:-1, 1:-1] - alpha*(
                h[:-2, 1:-1]+h[2:, 1:-1]+h[1:-1, :-2]+h[1:-1, 2:]) - rhs[1:-1, 1:-1])
            active = ~fixed[1:-1, 1:-1]
            error = float(np.max(np.abs(defect[active]), initial=0.))
            del rhs, defect
        completed = index+1
        record = dict(step=completed, model_time=completed*dt,
                      seconds=time.perf_counter()-tick,
                      diffusion_discrete_residual_max_m=error)
        records.append(record)
        if progress is not None:
            progress(record, h)
    receiver, order = routing.route(h)
    area = accumulate_flow(receiver, order, local_area.copy())
    if routing_observer is not None:
        routing_observer(completed, h, routing.filled, receiver, order, area)
    report = dict(steps_requested=steps, steps_completed=completed,
                  completed=completed == steps, model_time=completed*dt,
                  seconds=time.perf_counter()-started, timestep=dt,
                  diffusion_coefficient_m2_per_model_time=diffusion_coefficient,
                  diffusion_alpha=alpha, diffusion_sweeps=diffusion_sweeps,
                  fixed_height_cells=int(fixed.sum()),
                  fixed_max_change_m=float(np.max(np.abs(h[fixed]-pinned), initial=0.)),
                  estimated_full_seconds=float(np.mean([r['seconds'] for r in records])*steps) if records else None,
                  iterations=records)
    return h, receiver, order, area.reshape(h.shape), report
