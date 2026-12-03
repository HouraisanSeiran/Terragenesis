"""The one n=1 implicit stream-power update shared by every erosion kernel.

Both the 960 m chain (``world_terrain._incise_in_receiver_order``) and the
12 km planning layer (``pyramid_time_steady.implicit_step``) call this, so the
incision rule exists once. The callers differ only in how they build the
coefficient: the planning layer uses the same K*A**m/L (no hillslope term,
no slope cap); only the old P2 time-steady candidate still adds its
longitudinal hillslope term and cap.
"""
from numba import njit


@njit(cache=True, inline="always")
def incise_toward(height, downstream, coefficient):
    """Backward-Euler n=1 step of ``height`` toward its receiver's height.

    ``height`` already includes this step's uplift. A node at or below its
    receiver (inside a flooded depression) keeps its height: incision only
    lowers, it never fills a depression.
    """
    if height > downstream:
        return (height + coefficient * downstream) / (1.0 + coefficient)
    return height
