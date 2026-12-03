"""Optional Freeman-weighted integration of a P2 longitudinal target.

Weights follow the existing working flood surface and its downstream-first
rank. The single-receiver graph remains public; split areas also reach finish.
"""
from dataclasses import dataclass

import numpy as np
from numba import njit, prange

ALGORITHM_ID = "pyramid-freeman-target-r30"


@dataclass(frozen=True)
class MultiflowConfig:
    """Freeman exponent and whether P2 slope areas also use the split flow."""

    split_area: bool = False
    exponent: float = 1.1

    def __post_init__(self):
        if not isinstance(self.split_area, (bool, np.bool_)):
            raise ValueError("split_area must be boolean")
        if not np.isfinite(self.exponent) or self.exponent <= 0:
            raise ValueError("Freeman exponent must be finite and positive")


@njit(parallel=True, cache=True)
def freeman_weights(indptr, indices, lengths, filled, rank, receiver, forced, exponent):
    """CSR weights; all-flat and constrained nodes retain their D8 receiver."""
    weights = np.zeros(indices.size)
    for cell in prange(receiver.size):
        downstream = receiver[cell]
        if downstream < 0:
            continue
        total = 0.0
        if forced.size == 0 or forced[cell] < 0:
            for edge in range(indptr[cell], indptr[cell + 1]):
                neighbor = indices[edge]
                if rank[neighbor] < rank[cell] and filled[neighbor] < filled[cell]:
                    slope = (filled[cell] - filled[neighbor]) / lengths[edge]
                    weights[edge] = slope ** exponent
                    total += weights[edge]
        if total > 0.0:
            for edge in range(indptr[cell], indptr[cell + 1]):
                weights[edge] /= total
        else:
            for edge in range(indptr[cell], indptr[cell + 1]):
                if indices[edge] == downstream:
                    weights[edge] = 1.0
                    break
    return weights


@njit(cache=True)
def accumulate_multiflow(order, indptr, indices, weights, local_area_m2):
    """Accumulate in upstream-first sequence; local/external area enters once."""
    area = local_area_m2.copy()
    for position in range(order.size - 1, -1, -1):
        cell = order[position]
        for edge in range(indptr[cell], indptr[cell + 1]):
            weight = weights[edge]
            if weight > 0:
                area[indices[edge]] += weight * area[cell]
    return area


@njit(cache=True)
def integrate_multiflow(order, receiver, indptr, indices, lengths, weights,
                        uplift, erodibility, area, floor, outlet_base,
                        scale, m, c, h, max_slope, ice_area, ice_source,
                        ice_m, ice_n, ice_scale, ice_area_min, ice_share):
    """Use the original local equilibrium slope in a weighted downstream sum."""
    target = np.empty(order.size)
    capped = 0
    for cell in order:
        if receiver[cell] < 0:
            target[cell] = outlet_base[cell]
            continue
        a = area[cell]
        forcing = scale * uplift[cell]
        denominator = erodibility[cell] * a ** m + c * a ** (-h)
        slope = forcing / denominator
        if ice_area.size and ice_source[cell] and ice_area[cell] >= ice_area_min:
            ice_k = ice_scale * erodibility[cell] * (1e8) ** m
            ice_slope = (forcing / (ice_k * (ice_area[cell] / 1e8) ** ice_m)) ** (1. / ice_n)
            ice_fraction = ice_share * min(1., (ice_area[cell] - ice_area_min) / ice_area_min)
            slope -= ice_fraction * max(0., slope - ice_slope)
        capped += slope > max_slope
        limited_slope = min(max_slope, slope)
        height = 0.0
        for edge in range(indptr[cell], indptr[cell + 1]):
            weight = weights[edge]
            if weight > 0:
                height += weight * (target[indices[edge]] + limited_slope * lengths[edge])
        if floor.size:
            height = max(floor[cell], height)
        target[cell] = height
    return target, capped
