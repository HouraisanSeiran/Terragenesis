"""Explicit experiment: n=1 implicit incision plus finite-difference diffusion.

This is a finite-window cost probe, not the steady solver's front-restoration
option. Time has the same model units as length/(K*A**m); D is in m²/model time.
No default generation entry calls this module.
"""
import time
import numpy as np
from numba import njit, prange
from .drainage import accumulate_flow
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


def integrate(initial, uplift_rate, erodibility, mesh, outlets, *, age, steps,
              diffusion_coefficient, fixed_height=None, area_exponent=.45,
              diffusion_sweeps=12, time_limit_s=1800, progress=None,
              external_area_m2=None, routing_rule=None, world_seed=20260903,
              suppress_submerged_incision=False, routing_observer=None,
              rebound_fraction=0., rebound_cutoff_m=100000., rebound_land=None,
              runoff_mm=None, runoff_reference_mm=None, runoff_exponent=.5,
              lithology_index=None, lithology_ratio=6., runoff_multiplier_bounds=None,
              rebound_filter=None, receiver_accelerator=None):
    """Fixed-step backward Euler incision; fixed-sweep implicit diffusion.

    Incision and diffusion are operator-split. Report the discrete diffusion
    residual so a fixed Jacobi iteration count is not presented as exact.
    A positive rebound_fraction adds a land-normalized Gaussian low-pass of
    each step's incision back to the movable land bed. rebound_cutoff_m is
    its half-power wavelength in metres. The default zero keeps the legacy
    update unchanged.
    """
    if runoff_mm is not None or lithology_index is not None:
        from .pyramid_erosion_modifiers import effective_erodibility
        erodibility = effective_erodibility(
            erodibility, runoff_mm=runoff_mm, runoff_reference_mm=runoff_reference_mm,
            runoff_exponent=runoff_exponent, lithology_index=lithology_index,
            lithology_ratio=lithology_ratio, runoff_multiplier_bounds=runoff_multiplier_bounds)
    h = np.array(initial, dtype=np.float64, copy=True)
    fixed = outlets.copy() if fixed_height is None else fixed_height | outlets
    pinned = h[fixed].copy()
    if rebound_fraction:
        from scipy.ndimage import gaussian_filter
        blur = gaussian_filter if rebound_filter is None else rebound_filter
        if not 0 < rebound_fraction <= 1 or rebound_cutoff_m <= 0:
            raise ValueError("Invalid isostatic rebound parameters")
        rebound_mask = ~fixed if rebound_land is None else np.asarray(rebound_land, bool)
        if rebound_mask.shape != h.shape:
            raise ValueError("Rebound land mask must match the bed")
        sigma_cells = rebound_cutoff_m * np.sqrt(2*np.log(2)) / (2*np.pi*mesh.spacing_m)
        rebound_weight = blur(rebound_mask.astype(float), sigma_cells, mode="nearest")
    if routing_rule is None:
        if suppress_submerged_incision or routing_observer is not None:
            raise ValueError('Submerged diagnostics require explicit hash routing')
        routing = _LevelRouting(mesh, outlets, None)
    elif routing_rule == 'global-cell-hash':
        from .pyramid_hash_tie_routing import HashTieRouting
        routing = HashTieRouting(mesh, outlets, world_seed, accelerator=receiver_accelerator)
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
            correction = blur(erosion, sigma_cells, mode="nearest")
            correction *= rebound_fraction / np.maximum(rebound_weight, 1e-7)
            h[~fixed & rebound_mask] += correction[~fixed & rebound_mask]
            del before_incision, erosion, correction
        del target, length, factor
        error = 0.
        if diffusion_coefficient != 0:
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
