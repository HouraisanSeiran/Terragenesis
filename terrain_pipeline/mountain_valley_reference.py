"""Read-only valley cross-sections and area-stratified reference statistics.

No terrain generation or correction is performed. Distances are supplied by
the caller; native geographic DEMs must declare their metric approximation.
"""
from __future__ import annotations

import numpy as np
from numba import njit
from scipy.ndimage import map_coordinates

VERSION = 'valley-reference-cross-section-1'
AREA_EDGES_KM2 = (100, 300, 1000, 3000, 10000, 30000, 100000, np.inf)


@njit(cache=True)
def stations(receiver, order, upstream, area_km2, censored, dx_m, dz_m, cols):
    """Maximum-area upstream chain stations at 5 km intervals, A >= 100 km²."""
    n = receiver.size
    distance = np.zeros(n, np.float32)
    branches = np.empty(n, np.int32)
    chosen = np.empty(n, np.int32)
    count = 0
    for p in range(order.size - 1, -1, -1):
        i = order[p]
        up = upstream[i]
        branches[i] = i
        if 0 <= up < n and up != i:
            step = np.hypot((i % cols - up % cols) * dx_m,
                            (i // cols - up // cols) * dz_m)
            distance[i] = distance[up] + step
            branches[i] = branches[up]
            if (area_km2[i] >= 100 and not censored[i]
                    and int(distance[i] // 5000) > int(distance[up] // 5000)):
                chosen[count] = i
                count += 1
    return chosen[:count], distance, branches


def _side_peak(height):
    """First strict rise-to-nonrise peak, away from the channel sample."""
    for i in range(1, len(height) - 1):
        if height[i] > height[i - 1] and height[i] >= height[i + 1]:
            return i, False
    return len(height) - 1, True


def measure_profile(offset_m, elevation_m, slope_deg):
    """Measure one complete, odd-length, symmetric transverse profile."""
    offset = np.asarray(offset_m, float)
    h = np.asarray(elevation_m, float)
    slope = np.asarray(slope_deg, float)
    mid = len(h) // 2
    if (len(h) < 5 or len(h) % 2 != 1 or h.shape != slope.shape
            or h.shape != offset.shape or not np.isfinite(h).all()
            or not np.isfinite(slope).all() or not np.all(np.diff(offset) > 0)):
        raise ValueError('finite odd-length increasing profile required')
    sides = (h[:mid + 1][::-1], h[mid:])
    radii = (abs(offset[:mid + 1][::-1]), offset[mid:])
    peaks = [_side_peak(side) for side in sides]
    depths = [max(0., float(side[p[0]] - h[mid]))
              for side, p in zip(sides, peaks)]
    depth = min(depths)
    valid = (h <= h[mid] + 20) & (slope < 2)
    lo = hi = mid
    if valid[mid]:
        while lo > 0 and valid[lo - 1]:
            lo -= 1
        while hi < len(h) - 1 and valid[hi + 1]:
            hi += 1
        half = (offset[1] - offset[0]) / 2
        width = min(offset[-1], offset[hi] + half) - max(offset[0], offset[lo] - half)
    else:
        width = 0.
    influence = []
    influence_censored = []
    for fraction in (.5, .9):
        widths = []
        flags = []
        for side, radius in zip(sides, radii):
            ids = np.flatnonzero(side - h[mid] >= fraction * depth)
            hit = int(ids[0]) if ids.size and depth > 0 else len(side) - 1
            widths.append(float(radius[hit]))
            flags.append(not ids.size or depth <= 0)
        influence.append(sum(widths))
        influence_censored.append(any(flags))
    angles = []
    curve = []
    side_floor = (mid - lo, hi - mid)
    for side, radius, (peak, _), floor in zip(sides, radii, peaks, side_floor):
        start = min(floor, peak)
        if peak > start:
            gradient = np.diff(side[start:peak + 1]) / np.diff(radius[start:peak + 1])
            angles.extend(np.rad2deg(np.arctan(abs(gradient))).tolist())
            span = side[peak] - side[start]
            if span > 0:
                x = (radius[start:peak + 1] - radius[start]) / (radius[peak] - radius[start])
                y = (side[start:peak + 1] - side[start]) / span
                curve.append(float(np.mean(y - x)))
    curvature = float(np.mean(curve)) if curve else 0.
    wall_form = 'convex' if curvature > .05 else 'concave' if curvature < -.05 else 'straight'
    asymmetry = max(depths) / max(min(depths), 1.)
    wall_mean = float(np.mean(angles)) if angles else 0.
    ratio = width / max(influence[1], 1.)
    if depth < 20:
        form = 'no_valley'
    elif asymmetry >= 2:
        form = 'asymmetric'
    elif depth / max(influence[1], 1.) >= .20:
        form = 'canyon'
    elif ratio >= .25 and wall_mean >= 10:
        form = 'flat_bottom'
    elif ratio >= .15 and wall_form == 'concave':
        form = 'U'
    else:
        form = 'V'
    return dict(depth_m=depth, left_depth_m=depths[0], right_depth_m=depths[1],
                asymmetry_ratio=asymmetry, floor_width_m=float(width),
                floor_censored=bool(valid[mid] and (lo == 0 or hi == len(h) - 1)),
                ridge_censored=any(flag for _, flag in peaks),
                influence50_m=influence[0], influence90_m=influence[1],
                influence50_censored=influence_censored[0], influence90_censored=influence_censored[1],
                wall_mean_deg=wall_mean, wall_max_deg=max(angles, default=0.),
                wall_form=wall_form, wall_curvature=curvature, morphology=form,
                ridge_offset_m=[-float(radii[0][peaks[0][0]]), float(radii[1][peaks[1][0]])])


def transverse(bed, x_cell, z_cell, normal_xz, dx_m, dz_m, *, profile_half_m=15000):
    """Sample physical section, including full 2-D slope, without editing DEM."""
    samples = max(5, int(np.ceil(2 * profile_half_m / min(dx_m, dz_m))) | 1)
    offset = np.linspace(-profile_half_m, profile_half_m, samples)
    xx = x_cell + offset * normal_xz[0] / dx_m
    zz = z_cell + offset * normal_xz[1] / dz_m
    if xx.min() < 1 or zz.min() < 1 or xx.max() > bed.shape[1] - 2 or zz.max() > bed.shape[0] - 2:
        return None
    h = map_coordinates(bed, [zz, xx], order=1, mode='nearest')
    gx = (map_coordinates(bed, [zz, xx + 1], order=1) - map_coordinates(bed, [zz, xx - 1], order=1)) / (2 * dx_m)
    gz = (map_coordinates(bed, [zz + 1, xx], order=1) - map_coordinates(bed, [zz - 1, xx], order=1)) / (2 * dz_m)
    slope = np.rad2deg(np.arctan(np.hypot(gx, gz)))
    if not np.isfinite(h).all() or not np.isfinite(slope).all():
        return None
    result = measure_profile(offset, h, slope)
    result.update(profile_offset_m=offset.tolist(), profile_elevation_m=h.tolist(),
                  channel_elevation_m=float(h[len(h) // 2]))
    return result


def quantiles(values):
    values = np.asarray(values, float)
    values = values[np.isfinite(values)]
    return dict(count=values.size, p10_p50_p90=np.percentile(values, [10, 50, 90]).tolist() if values.size else [])


def summarize(records):
    fields = ['depth_m', 'left_depth_m', 'right_depth_m', 'asymmetry_ratio', 'floor_width_m',
              'influence50_m', 'influence90_m', 'wall_mean_deg', 'wall_max_deg', 'valley_spacing_m']
    groups = []
    fits = []
    for zone in ('mountain', 'plateau', 'lowland', 'mountain_exit'):
        selected = [r for r in records if (r.get('mountain_exit') if zone == 'mountain_exit' else r['zone'] == zone)]
        for lo, hi in zip(AREA_EDGES_KM2[:-1], AREA_EDGES_KM2[1:]):
            rows = [r for r in selected if lo <= r['area_km2'] < hi]
            groups.append(dict(zone=zone, area_km2=[lo, hi if np.isfinite(hi) else None], count=len(rows),
                               measurements={key: quantiles([r[key] for r in rows if r.get(key) is not None]) for key in fields},
                               morphology={name: sum(r['morphology'] == name for r in rows) for name in ('V', 'flat_bottom', 'U', 'asymmetric', 'canyon', 'no_valley')},
                               wall_form={name: sum(r['wall_form'] == name for r in rows)
                                          for name in ('convex', 'straight', 'concave')},
                               censored={key: sum(r[key] for r in rows) for key in ('ridge_censored', 'floor_censored', 'influence90_censored')}))
        for key, flag in [('depth_m', 'ridge_censored'), ('floor_width_m', 'floor_censored'),
                          ('influence50_m', 'influence50_censored'),
                          ('influence90_m', 'influence90_censored')]:
            rows = [r for r in selected if r[key] > 0 and not r[flag]]
            fit = dict(zone=zone, field=key, count=len(rows), status='insufficient')
            if len(rows) >= 30:
                x = np.log([r['area_km2'] for r in rows]); y = np.log([r[key] for r in rows])
                if np.ptp(x) > 0 and np.var(y) > 0:
                    power, intercept = np.polyfit(x, y, 1)
                    r2 = 1 - np.sum((y - intercept - power * x) ** 2) / np.sum((y - y.mean()) ** 2)
                    fit.update(k=float(np.exp(intercept)), power=float(power), r2=float(r2), status='weak' if r2 < .3 else 'usable_reference')
            fits.append(fit)
    return dict(groups=groups, fits=fits)
