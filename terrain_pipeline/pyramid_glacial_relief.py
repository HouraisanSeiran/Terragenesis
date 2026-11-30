"""Optional coarse glacial landform candidate; no ice dynamics or water stage."""

from dataclasses import dataclass
from math import ceil, radians, tan

import numpy as np
from numba import njit


ALGORITHM_ID = "pyramid-glacial-relief-candidate-v1"
REFERENCE_AREA_M2 = 100e6
CLIMATE_LAPSE_C_PER_M = 0.0065


def modern_snowline_from_climate(monthly_temperature_c, bed_m):
    """Warmest monthly zero-degree height under the declared lapse rate."""
    temperature = np.asarray(monthly_temperature_c)
    bed = np.asarray(bed_m)
    if temperature.shape != (12, *bed.shape) or bed.ndim != 2:
        raise ValueError("Modern snowline needs twelve monthly temperatures on the terrain grid")
    result = temperature.max(axis=0) / CLIMATE_LAPSE_C_PER_M + bed
    if not np.isfinite(result).all():
        raise ValueError("Modern snowline from climate must be finite")
    return result


@dataclass(frozen=True)
class GlacialRelief:
    """Candidate parameters; equivalent ice catchment area is in square metres.

    The longitudinal law uses a dimensionless area normalized to 100 km².
    Its area and slope exponents, and its scale relative to the river law,
    are explicit calibration inputs. A raster snowline is mapped to [z, x].
    """

    modern_snowline_m: float | np.ndarray
    delta_ela_m: float = 1000.0
    incision_area_exponent: float = 1.0 / 3.0
    incision_slope_exponent: float = 1.0
    incision_scale: float = 1.6
    longitudinal_share: float = 0.12
    section_exponent: float = 2.0
    half_width_at_reference_m: float = 1200.0
    half_width_max_m: float = 2400.0
    section_depth_per_width: float = 0.16
    minimum_ice_area_m2: float = 4e6
    ablation_ratio: float = 1.0

    def __post_init__(self):
        params = (self.delta_ela_m, self.incision_area_exponent, self.incision_slope_exponent,
                  self.incision_scale, self.longitudinal_share, self.section_exponent, self.half_width_at_reference_m,
                  self.half_width_max_m, self.section_depth_per_width, self.minimum_ice_area_m2,
                  self.ablation_ratio)
        if (not np.isfinite(params).all() or min(params) <= 0
                or not 800 <= self.delta_ela_m <= 1200 or self.section_exponent < 1
                or not 0 < self.section_depth_per_width <= 1 or not 0 < self.longitudinal_share <= 1):
            raise ValueError("Invalid coarse glacial relief parameters")

    def snowline(self, shape, spacing_m):
        modern = np.asarray(self.modern_snowline_m, dtype=np.float64)
        if (spacing_m < 480 or modern.shape not in ((), shape)
                or not np.isfinite(modern).all()):
            raise ValueError("Coarse glacial relief needs a finite snowline and spacing >= 480 m")
        return np.broadcast_to(modern - self.delta_ela_m, shape).ravel()


@njit(cache=True)
def ice_catchment(receiver, order, bed, ela, cell_area, fixed, ablation_ratio):
    """Route accumulation and an ablation proxy on the existing receiver graph.

    Positive-area source cells are above the glacial ELA. Ablation clips
    surviving supply at zero; accumulation itself is retained for valley width.
    No imported river area is treated as ice area.
    """
    surviving = np.zeros(order.size)
    accumulation = np.zeros(order.size)
    for pos in range(order.size - 1, -1, -1):
        cell = order[pos]
        if not fixed[cell]:
            if bed[cell] >= ela[cell]:
                accumulation[cell] += cell_area
                surviving[cell] += cell_area
            else:
                surviving[cell] = max(0., surviving[cell] - cell_area * ablation_ratio *
                                      (ela[cell] - bed[cell]) / 1000.0)
        dst = receiver[cell]
        if dst >= 0:
            accumulation[dst] += accumulation[cell]
            surviving[dst] += surviving[cell]
    return surviving, accumulation


@njit(cache=True)
def _cut_sections(bed, protected, receiver, x, z, spacing, origin_x, origin_z,
                  surviving, accumulated, area_min, b, width_at_ref, width_max, depth_by_width):
    rows, cols = protected.shape
    cut = bed.copy()
    used = 0
    resolved = 0
    for cell in range(receiver.size):
        dst = receiver[cell]
        area = accumulated[cell]
        active = surviving[cell]
        if dst < 0 or protected.flat[cell] or active <= area_min:
            continue
        # Fade incision continuously at the tongue and as a tributary
        # first attains the drainage-area threshold.
        weight = min(1., (active - area_min) / area_min) * (active / area)
        width = min(width_max, width_at_ref * (area / REFERENCE_AREA_M2) ** 0.5)
        if width < spacing:
            continue
        power = 1. + (b - 1.) * weight
        depth = depth_by_width * width * weight
        x0, x1, z0, z1 = x[cell], x[dst], z[cell], z[dst]
        dx, dz = x1 - x0, z1 - z0
        length2 = dx * dx + dz * dz
        radius = ceil(width / spacing) + 1
        row_lo = max(0, min(cell // cols, dst // cols) - radius)
        row_hi = min(rows, max(cell // cols, dst // cols) + radius + 1)
        col_lo = max(0, min(cell % cols, dst % cols) - radius)
        col_hi = min(cols, max(cell % cols, dst % cols) + radius + 1)
        used += 1
        resolved += width >= 3. * spacing
        for row in range(row_lo, row_hi):
            rz = origin_z + row * spacing - z0
            for col in range(col_lo, col_hi):
                if protected[row, col]:
                    continue
                rx = origin_x + col * spacing - x0
                t = min(1., max(0., (rx * dx + rz * dz) / length2))
                r = np.hypot(rx - t * dx, rz - t * dz) / width
                if r >= 1.:
                    continue
                centre = bed.flat[cell] * (1. - t) + bed.flat[dst] * t
                surface = centre - depth + (depth + 0.4 * width) * r ** power
                # Soften the outer quarter without altering the fitted inner profile.
                blend = min(1., (1. - r) * 4.)
                drop = min(depth, max(0., bed[row, col] - surface))
                cut[row, col] = min(cut[row, col], bed[row, col] - drop * blend)
    return cut, used, resolved


def finish_glacial_relief(bed, receiver, mesh, spacing_m, origin_m, config, *,
                           protected, surviving, accumulated, longitudinal_mask):
    """Cut power-law sections, then run the shared 40° thermal relaxation."""
    from scipy.ndimage import binary_dilation
    from .world_terrain import talus_relax

    cut, used, resolved = _cut_sections(
        bed, protected, receiver, mesh.node_x_m, mesh.node_z_m, spacing_m, *origin_m,
        surviving, accumulated, config.minimum_ice_area_m2, config.section_exponent,
        config.half_width_at_reference_m, config.half_width_max_m, config.section_depth_per_width,
    )
    carved = cut < bed
    threshold = tan(radians(40.0)) * spacing_m
    # The collapse is limited to the glacial footprint and one surrounding cell.
    active = binary_dilation(carved | longitudinal_mask) & ~protected

    def maximum_excess(height):
        excess = 0.
        for axis in (0, 1):
            a, b = [slice(None)] * 2, [slice(None)] * 2
            a[axis], b[axis] = slice(0, -1), slice(1, None)
            a, b = tuple(a), tuple(b)
            pair = active[a] & active[b]
            if pair.any():
                excess = max(excess, float(np.abs(height[a] - height[b])[pair].max()) - threshold)
        return excess

    excess_before = maximum_excess(cut)
    relaxed = cut
    passes = 0
    if active.any():
        # At least one pass after incision, up to the reported convergence cap.
        for passes in range(1, 65):
            relaxed = talus_relax(relaxed, ~active, threshold, 1.)
            if maximum_excess(relaxed) <= .05:
                break
    return relaxed, {
        "eligible_section_edges": used, "resolved_section_edges": resolved,
        "cut_cells": int(carved.sum()), "maximum_transverse_cut_m": float((bed - cut).max()),
        "cut_volume_m3": float((bed - cut).sum() * spacing_m**2),
        "talus_passes": passes, "talus_excess_before_m": excess_before,
        "talus_excess_after_m": maximum_excess(relaxed),
        "talus_net_volume_m3": float((relaxed - cut).sum() * spacing_m**2),
    }
