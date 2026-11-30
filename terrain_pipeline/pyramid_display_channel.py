"""Display-only channel cue for the explicit pyramid relief candidate."""

import math

import numpy as np

VERSION = 'pyramid-display-channel-v1'
CHANNEL = 'pyramid-relief-preview-v1'


def display_channel_bed(bed, lines, box, *, depth_m=12.):
    """Copy visible elevations and carve directed upstream-to-downstream vectors.

    This is a shading surface, never a repair of the saved hydrological bed.
    Hidden samples stay unknown. P5 centerline order is an input requirement.
    """
    result = bed.copy()
    height, width = bed.shape
    x0, x1, z0, z1 = box
    for line in lines:
        points = np.asarray(line.get('points_xz_m', ()), dtype=float)
        if points.ndim != 2 or points.shape[1] != 2 or len(points) < 2 or not np.isfinite(points).all():
            continue
        xy = (points - (x0, z0)) * (width / (x1 - x0), height / (z1 - z0)) - .5
        downstream = math.inf
        for a, b in zip(xy[:-1], xy[1:]):
            delta = b - a
            first, last = 0., 1.
            for coordinate, step, limit in zip(a, delta, (width - 1, height - 1)):
                if step == 0.:
                    if not 0 <= coordinate <= limit:
                        first, last = 1., 0.
                        break
                else:
                    lo, hi = sorted((-coordinate / step, (limit - coordinate) / step))
                    first, last = max(first, lo), min(last, hi)
            if first > last:
                continue
            start, end = a + first * delta, a + last * delta
            count = max(2, int(np.ceil(np.max(np.abs(end - start)))) + 1)
            cells = np.rint(np.linspace(start, end, count)).astype(int)
            cols, rows = cells[:, 0], cells[:, 1]
            values = bed[rows, cols]
            if not np.isfinite(values[[0, -1]]).all():
                continue
            head = min(float(values[0]) - depth_m, downstream)
            tail = min(float(values[-1]) - depth_m, head)
            channel = np.linspace(head, tail, count)
            finite = np.isfinite(values)
            np.minimum.at(result, (rows[finite], cols[finite]), channel[finite])
            downstream = tail
    return result
