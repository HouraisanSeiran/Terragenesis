"""Optional transverse coupling of steady longitudinal erosion targets.

R29 compares a lowering-only eight-cell slope limit with explicit linear
diffusion. Neither option is selected by default. Grid neighbours are raster
neighbours; slope-limit distances use the mesh's actual metric coordinates.
"""
from __future__ import annotations

from dataclasses import dataclass
import math

import numpy as np
from numba import njit, prange

ALGORITHM_ID = "pyramid-hillslope-coupling-r29"


@dataclass(frozen=True)
class HillslopeCouplingConfig:
    """Parameters per longitudinal iteration, in metres and rise/run.

    Diffusion length is the two-dimensional RMS distance sqrt(4*kappa*dt).
    Fixed cells remain Dirichlet reservoirs. Slope limiting removes material;
    this steady solver does not route a sediment budget.
    """

    mode: str
    critical_slope: float = 0.0
    diffusion_length_m: float = 960.0
    diffusion_substeps: int = 2
    slope_sweeps: int = 32
    slope_tolerance_m: float = 1e-6
    max_iterations: int = 32
    convergence_m: float = 1.0
    convergence_repeats: int = 2

    def __post_init__(self):
        if self.mode not in ("slope_limit", "linear_diffusion"):
            raise ValueError("Hillslope mode must be slope_limit or linear_diffusion")
        for name in ("critical_slope", "diffusion_length_m", "slope_tolerance_m", "convergence_m"):
            value = getattr(self, name)
            if not np.isfinite(value) or value < 0:
                raise ValueError(f"{name} must be finite and nonnegative")
        if self.mode == "slope_limit" and self.critical_slope <= 0:
            raise ValueError("Slope limiting requires a positive critical slope")
        for name, upper in (("diffusion_substeps", 4096), ("slope_sweeps", 4096),
                            ("max_iterations", 64), ("convergence_repeats", 64)):
            value = getattr(self, name)
            if not isinstance(value, (int, np.integer)) or not 1 <= value <= upper:
                raise ValueError(f"{name} must be an integer from 1 to {upper}")


@njit(parallel=True)
def _lower_sweep(source, output, fixed, node_x, node_z, critical_slope):
    rows, cols = source.shape
    for row in prange(rows):
        for col in range(cols):
            height = source[row, col]
            if not fixed[row, col]:
                for dr in range(-1, 2):
                    rr = row + dr
                    if rr < 0 or rr >= rows:
                        continue
                    for dc in range(-1, 2):
                        cc = col + dc
                        if (dr == 0 and dc == 0) or cc < 0 or cc >= cols:
                            continue
                        distance = math.hypot(node_x[row, col] - node_x[rr, cc],
                                              node_z[row, col] - node_z[rr, cc])
                        height = min(height, source[rr, cc] + critical_slope * distance)
            output[row, col] = height


@njit(parallel=True)
def _slope_residual(height, fixed, node_x, node_z, critical_slope):
    maximum_m = 0.0
    maximum_slope = 0.0
    editable_maximum_m = 0.0
    violating_edges = 0
    fixed_high_edges = 0
    rows, cols = height.shape
    # One representative of every undirected eight-neighbour edge.
    for row in prange(rows):
        for col in range(cols):
            for edge in range(4):
                dr = 0 if edge == 0 else 1
                dc = 1 if edge == 0 else edge - 2
                rr, cc = row + dr, col + dc
                if rr < 0 or rr >= rows or cc < 0 or cc >= cols:
                    continue
                distance = math.hypot(node_x[row, col] - node_x[rr, cc],
                                      node_z[row, col] - node_z[rr, cc])
                excess = abs(height[row, col] - height[rr, cc]) - critical_slope * distance
                if excess > 1e-6:
                    violating_edges += 1
                    maximum_m = max(maximum_m, excess)
                    maximum_slope = max(maximum_slope, excess / distance)
                    high_fixed = fixed[row, col] if height[row, col] > height[rr, cc] else fixed[rr, cc]
                    if high_fixed:
                        fixed_high_edges += 1
                    else:
                        editable_maximum_m = max(editable_maximum_m, excess)
    return maximum_m, maximum_slope, editable_maximum_m, violating_edges, fixed_high_edges


@njit(parallel=True)
def _diffusion_sweep(source, output, fixed, alpha):
    rows, cols = source.shape
    for row in prange(rows):
        for col in range(cols):
            value = source[row, col]
            if not fixed[row, col]:
                flux = 0.0
                if row:
                    flux += source[row - 1, col] - value
                if row + 1 < rows:
                    flux += source[row + 1, col] - value
                if col:
                    flux += source[row, col - 1] - value
                if col + 1 < cols:
                    flux += source[row, col + 1] - value
                value += alpha * flux
            output[row, col] = value


def couple_target(target, fixed, node_x_m, node_z_m, spacing_m, config):
    """Edit one float64 target in place and return the transverse-step budget.

    Finite slope sweeps can leave a residual, including unmodifiable fixed
    high sides. The returned residual measures this; no global-cap claim is
    inferred from the sweep count. Diffusion's positive and negative volumes
    sum movements over all substeps, with fixed reservoirs excluded.
    """
    height = np.asarray(target)
    fixed = np.asarray(fixed, dtype=bool)
    if height.ndim != 2 or height.dtype != np.float64 or fixed.shape != height.shape:
        raise ValueError("Coupling requires a float64 2D target and matching fixed mask")
    if not np.isfinite(height).all() or not np.isfinite(spacing_m) or spacing_m <= 0:
        raise ValueError("Coupling requires finite elevations and positive metric spacing")
    node_x = np.asarray(node_x_m).reshape(height.shape)
    node_z = np.asarray(node_z_m).reshape(height.shape)
    if not np.isfinite(node_x).all() or not np.isfinite(node_z).all():
        raise ValueError("Coupling coordinates must be finite")
    work = np.empty_like(height)
    removed_m3 = 0.0
    added_m3 = 0.0
    step_maximum_m = 0.0
    cell_area = spacing_m ** 2
    if config.mode == "slope_limit":
        for sweep in range(config.slope_sweeps):
            _lower_sweep(height, work, fixed, node_x, node_z, config.critical_slope)
            change = height - work
            step_maximum_m = float(np.max(change, initial=0.0))
            removed_m3 += float(np.sum(change)) * cell_area
            height[:] = work
            if step_maximum_m < config.slope_tolerance_m:
                break
        residual = _slope_residual(height, fixed, node_x, node_z, config.critical_slope)
        detail = dict(sweeps=sweep + 1, last_sweep_max_change_m=step_maximum_m,
                      max_excess_height_m=float(residual[0]), max_excess_slope=float(residual[1]),
                      editable_max_excess_height_m=float(residual[2]), violating_edges=int(residual[3]),
                      fixed_high_violating_edges=int(residual[4]))
    else:
        coefficient_dt = config.diffusion_length_m ** 2 / 4.0
        alpha = coefficient_dt / (spacing_m ** 2 * config.diffusion_substeps)
        if alpha > 0.25:
            raise ValueError("Explicit 2D diffusion requires alpha <= 1/4 per substep")
        for _ in range(config.diffusion_substeps):
            _diffusion_sweep(height, work, fixed, alpha)
            change = work - height
            added_m3 += float(np.sum(np.maximum(change, 0.0))) * cell_area
            removed_m3 += float(np.sum(np.maximum(-change, 0.0))) * cell_area
            height[:] = work
        detail = dict(substeps=config.diffusion_substeps, alpha=alpha,
                      coefficient_dt_m2=coefficient_dt, rms_diffusion_length_m=config.diffusion_length_m)
    return dict(algorithm=ALGORITHM_ID, mode=config.mode, removed_m3=removed_m3,
                added_m3=added_m3, net_added_m3=added_m3 - removed_m3, **detail)
