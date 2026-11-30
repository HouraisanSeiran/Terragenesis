"""Explicit P0 amplitude and enclosed lowland measurements for the P1 revision."""
import numpy as np
from scipy.spatial import ConvexHull

from .mountain_measurement import _gradient, _classify, _layout_metrics, _measurement_grid


def land_slopes(elevation_m, land, spacing_m):
    slope = _gradient(elevation_m, spacing_m, 0, land)
    np.hypot(slope, _gradient(elevation_m, spacing_m, 1, land), out=slope)
    np.arctan(slope, out=slope)
    np.degrees(slope, out=slope)
    return slope


def land_slope_p90(elevation_m, land, spacing_m):
    return float(np.percentile(land_slopes(elevation_m, land, spacing_m)[land], 90))


def enclosed_lowland(mountain, plateau, land):
    # Convex outer mountain envelope; use the outermost mountain in each row
    # to construct the hull. A lowland has mountains on >=3 cardinal rays.
    rows = np.flatnonzero(mountain.any(axis=1))
    if not len(rows):
        return None, 0, 0
    left = np.argmax(mountain[rows], axis=1)
    right = mountain.shape[1] - 1 - np.argmax(mountain[rows, ::-1], axis=1)
    points = np.unique(np.concatenate([np.column_stack((left, rows)), np.column_stack((right, rows))]), axis=0)
    if len(points) < 3 or np.linalg.matrix_rank(points - points[0]) < 2:
        return None, 0, 0
    hull = ConvexHull(points)
    z, x = np.ogrid[:mountain.shape[0], :mountain.shape[1]]
    envelope = land.copy()
    for a, b, c in hull.equations:
        envelope &= (a*x + b*z + c <= 1e-7)
    sides = np.zeros(mountain.shape, dtype=np.uint8)
    for axis in (0, 1):
        sides += np.maximum.accumulate(mountain, axis=axis)
        sides += np.flip(np.maximum.accumulate(np.flip(mountain, axis=axis), axis=axis), axis=axis)
    basin = envelope & ~mountain & ~plateau & (sides >= 3)
    n, total = int(basin.sum()), int(envelope.sum())
    return n/total if total else None, n, total


def amplitude_metrics(elevation_m, land_mask, spacing_m, *, include_basin=False):
    bed, land = _measurement_grid(elevation_m, spacing_m, land_mask)
    mountain, plateau, slope = _classify(bed, land, spacing_m)
    p50, p90 = np.percentile(slope[land], (50, 90))
    e50, e95 = np.percentile(bed[land], (50, 95))
    layout = _layout_metrics(bed, land, mountain, spacing_m)
    result = dict(land_slope_p50_deg=float(p50), land_slope_p90_deg=float(p90),
                  land_elevation_p50_m=float(e50), land_elevation_p95_m=float(e95),
                  land_elevation_max_m=float(bed[land].max()),
                  block_relief_median_m=layout["block_relief_median_m"])
    if include_basin:
        share, count, envelope = enclosed_lowland(mountain, plateau, land)
        result.update(intermountain_basin_fraction=share, intermountain_basin_cells=count,
                      mountain_envelope_land_cells=envelope)
    return result
