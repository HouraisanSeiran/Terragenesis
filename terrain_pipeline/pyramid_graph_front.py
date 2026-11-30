"""Opt-in propagation on the graph actually supplied to transient composition."""

import numpy as np
from numba import njit
from scipy import ndimage


@njit(cache=True)
def graph_travel(order, receiver, node_x, node_z, rock, area, exponent, support, outlet_time):
    """Original boundary-origin formula; child exits retain parent elapsed time."""
    travel = np.zeros(receiver.size)
    for cell in order:
        downstream = receiver[cell]
        if downstream < 0:
            travel[cell] = outlet_time[cell]
        elif support[cell]:
            if support[downstream]:
                length = np.hypot(node_x[cell]-node_x[downstream], node_z[cell]-node_z[downstream])
                travel[cell] = travel[downstream] + length/(rock[cell]*area[cell]**exponent)
            # Crossing the outer thickening boundary remains time zero.
    return travel


@njit(cache=True)
def propagate_parent_time(order, receiver, parent_time):
    """One donor-first pass: inherited arrival can only propagate downstream."""
    travel = parent_time.copy()
    for index in range(order.size - 1, -1, -1):
        cell = order[index]
        downstream = receiver[cell]
        if downstream >= 0:
            travel[downstream] = min(travel[downstream], travel[cell])
    return travel


def arrival_audit(receiver, unreached, land, support):
    """Audit both all land edges and support-interior edges, without exclusions."""
    receiver = receiver.ravel()
    donors = np.flatnonzero(receiver >= 0)
    targets = receiver[donors]
    bad = ~unreached.ravel()[donors] & unreached.ravel()[targets]
    land_edges = land.ravel()[donors] & land.ravel()[targets]
    support_edges = support.ravel()[donors] & support.ravel()[targets]
    return dict(all_land_edges=int(land_edges.sum()),
                reached_to_unreached_edges=int(np.count_nonzero(bad & land_edges)),
                support_reached_to_unreached_edges=int(np.count_nonzero(bad & support_edges)))


def anchor_exit_correction(height, exits, outlet, spacing_m, scale_m):
    """Extend missing outlet correction into a 4 km band, without filtering bed.

    Nearest fixed-exit deficit times compact C1 smoothstep of distance. The
    extension is exactly the deficit at exits and zero at/beyond scale_m.
    """
    distance, indices = ndimage.distance_transform_edt(~exits, return_indices=True)
    fraction = np.clip(distance*spacing_m/scale_m, 0., 1.)
    deficit = np.zeros_like(height)
    deficit[exits] = outlet[exits]-height[exits]
    correction = deficit[tuple(indices)] * (1.-fraction*fraction*(3.-2.*fraction))
    height += correction
    height[exits] = outlet[exits]
    return dict(scale_m=float(scale_m), correction_cells=int(np.count_nonzero(correction)),
                correction_min_m=float(correction.min()), correction_max_m=float(correction.max()),
                correction_rms_m=float(np.sqrt(np.mean(correction**2))))
