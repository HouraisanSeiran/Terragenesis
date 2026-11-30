"""Terrain-only measurements on a regular [z, x] grid in metres.

The caller selects the physical grid (1920 m for tuning, 960 m for acceptance)
and averages finer data before calling. No internal resampling changes the
measurement grid.
"""

import math

import numpy as np
from scipy import fft, ndimage

MODEL = "kapos-mountain-measurement-v1"
_KAPOS_RADIUS_M = 7000.0
_TRANSITION_THRESHOLD_M = 300.0
_TRANSITION_SEARCH_M = 60000.0
_PROFILE_LIMIT = 4096
_SPECTRAL_BAND_KM = (8.0, 400.0)
_EIGHT = np.ones((3, 3), dtype=bool)


def _local_range_m(elev, land, cell_m):
    """Maximum minus minimum of valid land cells in the exact physical disk."""
    radius = _KAPOS_RADIUS_M / cell_m
    if radius < 1:
        return np.zeros_like(elev)
    rz = min(elev.shape[0] - 1, int(radius))
    rx = min(elev.shape[1] - 1, int(radius))
    z, x = np.ogrid[-rz:rz + 1, -rx:rx + 1]
    disk = np.hypot(z, x) <= radius
    high = ndimage.maximum_filter(
        np.where(land, elev, -np.inf), footprint=disk, mode="constant", cval=-np.inf
    )
    low = ndimage.minimum_filter(
        np.where(land, elev, np.inf), footprint=disk, mode="constant", cval=np.inf
    )
    np.subtract(high, low, where=land, out=high)
    return high


def _gradient(elev, cell_m, axis, land=None):
    """Centred differences where possible, otherwise a valid one-sided difference."""
    values = np.moveaxis(elev, axis, 0)
    if len(values) == 1:
        return np.zeros_like(elev)
    if land is None:
        return np.gradient(elev, cell_m, axis=axis)

    valid = np.moveaxis(land, axis, 0)
    increments = np.zeros_like(values[:-1])
    usable = valid[1:] & valid[:-1]
    np.subtract(values[1:], values[:-1], where=usable, out=increments)
    increments /= cell_m
    result = np.zeros_like(values)
    result[:-1] = increments
    result[1:] += increments
    np.multiply(result[1:-1], 0.5, out=result[1:-1], where=usable[1:] & usable[:-1])
    return np.moveaxis(result, 0, axis)


def _patch_metrics(mountain, mountain_cells, land_cells, cell_m):
    metrics = dict.fromkeys((
        "patch_area_km2_p50", "patch_area_km2_p90", "patch_area_km2_max",
        "largest_patch_share", "largest_patch_land_fraction",
        "elongation_p50", "elongation_p90", "elongation_area_weighted",
    ))
    if not mountain_cells:
        metrics["patch_count"] = 0
        if land_cells:
            metrics["largest_patch_land_fraction"] = 0.0
        return metrics
    labels, count = ndimage.label(mountain, structure=_EIGHT)
    sizes = np.bincount(labels[mountain], minlength=count + 1)[1:]
    largest = int(sizes.max())
    areas = sizes * (cell_m / 1000) ** 2
    p50, p90 = np.percentile(areas, (50, 90))
    metrics.update(
        patch_count=count,
        patch_area_km2_p50=float(p50),
        patch_area_km2_p90=float(p90),
        patch_area_km2_max=float(areas.max()),
        largest_patch_share=largest / mountain_cells,
        largest_patch_land_fraction=largest / land_cells,
    )
    if largest < 30:
        return metrics
    ratios = []
    weights = []
    for label, bounds in enumerate(ndimage.find_objects(labels), 1):
        if sizes[label - 1] < 30:
            continue
        z, x = np.nonzero(labels[bounds] == label)
        small, large = np.linalg.eigvalsh(np.cov(z, x))
        if small > 0:
            ratios.append(math.sqrt(large / small))
            weights.append(z.size)
    if ratios:
        p50, p90 = np.percentile(ratios, (50, 90))
        metrics.update(
            elongation_p50=float(p50),
            elongation_p90=float(p90),
            elongation_area_weighted=float(np.average(ratios, weights=weights)),
        )
    return metrics


def _layout_metrics(elev, land, mountain, cell_m):
    """Historical box counts and 100 km block relief, based on the Kapos mask."""
    metrics = dict.fromkeys((
        "mask_fractal_dimension", "mask_fractal_r2", "block_relief_min_m", "block_relief_median_m",
        "block_relief_max_m", "block_relief_cv", "block_relief_max_min_ratio",
    ))
    metrics["block_count"] = 0
    if not mountain.any():
        return metrics
    nz, nx = mountain.shape
    boundary = mountain ^ ndimage.binary_erosion(mountain)
    box_sizes = []
    box_counts = []
    size = 2
    while size <= min(nz, nx) / 4:
        padded = np.pad(boundary, ((0, -nz % size), (0, -nx % size)))
        boxes = padded.reshape(padded.shape[0] // size, size, padded.shape[1] // size, size)
        box_sizes.append(size)
        box_counts.append(np.count_nonzero(boxes.any(axis=(1, 3))))
        size *= 2
    if len(box_sizes) >= 2:
        x = np.log(box_sizes)
        y = np.log(box_counts)
        slope, intercept = np.polyfit(x, y, 1)
        metrics["mask_fractal_dimension"] = float(-slope)
        variance = np.sum((y - y.mean()) ** 2)
        if variance > 0:
            metrics["mask_fractal_r2"] = float(1 - np.sum((y - slope * x - intercept) ** 2) / variance)
    block = max(1, round(100000 / cell_m))
    reliefs = []
    for z in range(0, nz, block):
        for x in range(0, nx, block):
            bounds = (slice(z, z + block), slice(x, x + block))
            block_land = land[bounds]
            if mountain[bounds].any() and np.mean(block_land) >= 0.5:
                low, high = np.percentile(elev[bounds][block_land], (5, 95))
                reliefs.append(high - low)
    if reliefs:
        minimum = float(np.min(reliefs))
        maximum = float(np.max(reliefs))
        mean = float(np.mean(reliefs))
        metrics.update(
            block_count=len(reliefs),
            block_relief_min_m=minimum,
            block_relief_median_m=float(np.median(reliefs)),
            block_relief_max_m=maximum,
            block_relief_cv=float(np.std(reliefs)) / mean if mean > 0 else None,
            block_relief_max_min_ratio=maximum / minimum if minimum > 0 else None,
        )
    return metrics


def _spectrum(elev, land, cell_m, mean_m, *, band_km=None):
    """Fit log(power) to log(frequency), averaging power within each radial ring."""
    metrics = dict.fromkeys(("spectral_slope", "spectral_fit_band_km", "spectral_anisotropy_ratio"))
    nz, nx = elev.shape
    if min(elev.shape) < 6:
        return metrics
    field = np.zeros_like(elev)
    np.subtract(elev, mean_m, where=land, out=field)
    field *= np.hanning(nz)[:, None]
    field *= np.hanning(nx)[None, :]
    fourier = fft.rfft2(field, overwrite_x=True, workers=2)
    del field
    cell_km = cell_m / 1000.0
    kz = fft.fftfreq(nz, cell_km)
    kx = fft.rfftfreq(nx, cell_km)
    dk = 1 / (max(elev.shape) * cell_km)
    nyquist = 0.5 / cell_km
    ring_count = max(elev.shape) // 2 + 1
    counts, power_sum, k_sum, zz, xx, zx = np.zeros((6, ring_count), dtype=np.float64)
    # Restore the conjugate half-plane with multiplicity, except its shared axes.
    multiplicity = np.full(kx.size, 2.0)
    multiplicity[0] = 1.0
    if nx % 2 == 0:
        multiplicity[-1] = 1.0
    for start in range(0, nz, 64):
        end = start + 64
        rows = kz[start:end, None]
        freq = np.hypot(rows, kx)
        rings = np.rint(freq / dk).astype(np.intp)
        # Only rings inside the inscribed circle have complete angular coverage.
        valid = (rings > 0) & (freq < nyquist)
        bins = rings[valid]
        power = np.abs(fourier[start:end]).astype(np.float64)
        np.square(power, out=power)
        power *= multiplicity
        weighted_power = power[valid]
        denom = freq[valid]
        vz = np.broadcast_to(rows, freq.shape)[valid] / denom
        vx = np.broadcast_to(kx, freq.shape)[valid] / denom
        n = np.broadcast_to(multiplicity, freq.shape)[valid]
        for dest, weights in (
            (counts, n), (power_sum, weighted_power), (k_sum, denom * n),
            (zz, weighted_power * vz * vz), (xx, weighted_power * vx * vx),
            (zx, weighted_power * vz * vx),
        ):
            dest += np.bincount(bins, weights=weights, minlength=ring_count)
    usable = (counts > 0) & (power_sum > 0)
    if not np.any(usable):
        return metrics
    k = k_sum[usable] / counts[usable]
    mean_power = power_sum[usable] / counts[usable]
    wavelengths = 1 / k
    lo, hi = _SPECTRAL_BAND_KM
    max_wavelength = float(wavelengths.max())
    # Preserve the historical fallback when the requested band has too few rings.
    bands = ((lo, min(hi, max_wavelength)), (lo, max_wavelength), (2 * cell_km, max_wavelength))
    if band_km is not None:
        bands = (band_km,)
    for band in bands:
        selected = (wavelengths >= band[0]) & (wavelengths <= band[1])
        if np.count_nonzero(selected) >= 3:
            break
    else:
        return metrics
    metrics["spectral_slope"] = float(np.polyfit(np.log(k[selected]), np.log(mean_power[selected]), 1)[0])
    metrics["spectral_fit_band_km"] = list(band)
    # Eigenvalue ratio of the power-weighted unit direction tensor in the fitted band.
    fit_rings = np.flatnonzero(usable)[selected]
    z_energy = float(zz[fit_rings].sum())
    x_energy = float(xx[fit_rings].sum())
    cross = float(zx[fit_rings].sum())
    low, high = np.linalg.eigvalsh(((z_energy, cross), (cross, x_energy)))
    if low > np.finfo(float).eps * high:
        metrics["spectral_anisotropy_ratio"] = float(high / low)
    return metrics


def _legacy_smoothed_relief(elev, cell_m):
    """Legacy relief above the 60 km floor; only used by transition metrics."""
    nz, nx = elev.shape
    factor = 4
    padded = np.pad(elev, ((0, -nz % factor), (0, -nx % factor)), mode="edge")
    coarse = padded.reshape(
        padded.shape[0] // factor, factor, padded.shape[1] // factor, factor
    ).mean(axis=(1, 3))
    del padded
    radius = max(1, round(60000 / (cell_m * factor)))
    z, x = np.ogrid[-radius:radius + 1, -radius:radius + 1]
    disk = z ** 2 + x ** 2 <= radius ** 2
    opened = ndimage.grey_opening(coarse, footprint=disk)
    floor = ndimage.zoom(opened, (nz / coarse.shape[0], nx / coarse.shape[1]), order=1)
    ndimage.gaussian_filter(floor, 10000 / cell_m, output=floor)
    np.subtract(elev, floor, out=floor)
    return ndimage.gaussian_filter(floor, 5000 / cell_m, output=floor)


def _profile_widths(smooth, land, z, x, gz, gx, magnitude, cell_m, p90):
    """Trace uphill normals and interpolate crossings of 10% and 90% of the rise.

    Use the same rise as the legacy estimate (300 m up to the map's p90
    smoothed relief). Reject profiles with either crossing missing, where the
    profile leaves its land domain before both crossings, or where it falls
    below the 300 m boundary again before reaching the upper level.
    """
    steps = min(int(_TRANSITION_SEARCH_M / cell_m), math.ceil(math.hypot(*smooth.shape)))
    if steps < 1:
        return np.empty(0)
    distances = np.arange(-1, steps + 1, dtype=float)[None, :]
    z_coords = z[:, None] + (gz / magnitude)[:, None] * distances
    x_coords = x[:, None] + (gx / magnitude)[:, None] * distances
    coords = (z_coords, x_coords)
    samples = ndimage.map_coordinates(smooth, coords, order=1, mode="constant", cval=np.nan, output=float)
    land_support = ndimage.map_coordinates(land, coords, order=1, mode="constant", cval=0, output=float)
    # A boundary cell can be just inside the 10% level. The one outward sample
    # can bracket that crossing; an invalid outward sample needn't spoil inward ones.
    samples[land_support < 1 - 1e-9] = np.nan
    threshold = _TRANSITION_THRESHOLD_M
    valid_inward = (samples[:, 1:] >= threshold) & np.isfinite(samples[:, 1:])
    samples[:, 1:][~np.logical_and.accumulate(valid_inward, axis=1)] = np.nan
    lower_m = threshold + 0.1 * (p90 - threshold)
    upper_m = threshold + 0.9 * (p90 - threshold)

    def crossing(level):
        rising = (samples[:, :-1] <= level) & (samples[:, 1:] > level)
        row = np.arange(z.size)
        ix = np.argmax(rising, axis=1)
        a = samples[row, ix]
        b = samples[row, ix + 1]
        fraction = np.divide(level - a, b - a, out=np.zeros_like(a), where=rising[row, ix])
        return np.where(rising[row, ix], ix + fraction, np.nan)

    width_cells = crossing(upper_m) - crossing(lower_m)
    return width_cells[width_cells > 0] * (cell_m / 1000)


def _transition(elev, land, cell_m, mean_m):
    metrics = dict.fromkeys((
        "edge_median_gradient_m_per_km", "edge_band_km", "edge_geometric_width_km",
    ))
    metrics["edge_geometric_profile_count"] = 0
    if not np.isfinite(elev).all():
        elev = np.where(np.isfinite(elev), elev, mean_m)
    smooth = _legacy_smoothed_relief(elev, cell_m)
    threshold = _TRANSITION_THRESHOLD_M
    above = smooth > threshold
    inside = land & above
    boundary = inside & ~ndimage.binary_erosion(inside, border_value=1)
    boundary_count = np.count_nonzero(boundary)
    if boundary_count == 0:
        return metrics
    gz = _gradient(smooth, cell_m, 0)
    gx = _gradient(smooth, cell_m, 1)
    median_grad = float(np.median(np.hypot(gz[boundary], gx[boundary]))) * 1000
    metrics["edge_median_gradient_m_per_km"] = median_grad
    p90 = float(np.percentile(smooth[land], 90))
    if p90 <= threshold:
        return metrics
    if median_grad > 0:
        metrics["edge_band_km"] = 0.8 * (p90 - threshold) / median_grad
    # For a geometric profile require a relief edge and not just a coastline.
    indices = np.flatnonzero(boundary & ~ndimage.binary_erosion(above | ~land, border_value=1))
    indices = indices[::max(1, math.ceil(len(indices) / _PROFILE_LIMIT))]
    z, x = np.unravel_index(indices, smooth.shape)
    z_grad, x_grad = gz[z, x], gx[z, x]
    mag = np.hypot(z_grad, x_grad)
    # Keep profile coordinate allocations bounded independently of grid spacing.
    widths = []
    valid = mag > 0
    z, x, z_grad, x_grad, mag = (v[valid] for v in (z, x, z_grad, x_grad, mag))
    for start in range(0, len(z), 64):
        sl = slice(start, start + 64)
        widths.extend(_profile_widths(smooth, land, z[sl], x[sl], z_grad[sl], x_grad[sl], mag[sl], cell_m, p90))
    if widths:
        metrics["edge_geometric_width_km"] = float(np.median(widths))
        metrics["edge_geometric_profile_count"] = len(widths)
    return metrics


def _measurement_grid(elevation_m, cell_m, land_mask):
    elev = np.asarray(elevation_m)
    if elev.ndim != 2 or min(elev.shape) < 1:
        raise ValueError("elevation_m must be a nonempty 2-D grid")
    if elev.dtype.kind not in "fiu":
        raise ValueError("elevation_m must contain real numbers")
    if not math.isfinite(cell_m) or cell_m <= 0:
        raise ValueError("cell_m must be positive and finite")
    elev = elev.astype(np.float32 if elev.dtype == np.float32 else np.float64, copy=False)
    finite = np.isfinite(elev)
    if land_mask is None:
        if not np.all(finite):
            raise ValueError("non-finite elevations require an explicit land_mask")
        land = elev >= 0
    else:
        land = np.asarray(land_mask, dtype=bool)
        if land.shape != elev.shape:
            raise ValueError("land_mask must match the elevation grid")
        if np.any(land & ~finite):
            raise ValueError("land elevations must be finite")
    return elev, land


def _classify(elev, land, cell_m):
    slope = _gradient(elev, cell_m, 0, land)
    np.hypot(slope, _gradient(elev, cell_m, 1, land), out=slope)
    np.arctan(slope, out=slope)
    np.degrees(slope, out=slope)
    relief = _local_range_m(elev, land, cell_m)
    plateau = land & (elev >= 1500) & (slope < 2) & (relief < 300)
    mountain = land & ~plateau & (
        (elev >= 2500)
        | ((elev >= 1500) & (slope >= 2))
        | ((elev >= 1000) & (elev < 1500) & (slope >= 5))
        | ((elev >= 300) & (elev < 1500) & (relief >= 300))
    )
    return mountain, plateau, slope


def classify_terrain(elevation_m, cell_m, *, land_mask=None) -> tuple[np.ndarray, np.ndarray]:
    """Return separate Boolean masks for Kapos K1 mountains and plateaus."""
    elev, land = _measurement_grid(elevation_m, cell_m, land_mask)
    mountain, plateau, _ = _classify(elev, land, cell_m)
    return mountain, plateau


def measure_terrain(elevation_m, cell_m, *, land_mask=None) -> dict:
    """Measure Kapos K1 mountains and separate plateaus on the supplied grid.

    Elevations must be finite on land. By default elevation >= 0 m is land;
    pass a boolean mask for explicit coastline and no-data handling. Slopes are
    measured on the original grid and percentiles are over mountain cells.
    Fractions use land as denominator except for largest_patch_share (mountain
    cells). Undefined metrics are None. No-data cells are excluded from slopes
    and the 7 km relief disk.
    """
    elev, land = _measurement_grid(elevation_m, cell_m, land_mask)
    land_cells = int(np.count_nonzero(land))
    mountain, plateau, slope = _classify(elev, land, cell_m)
    mountain_cells = int(np.count_nonzero(mountain))
    metrics = {
        "effective_spacing_m": float(cell_m),
        "mask_rule": MODEL,
        "land_cells": land_cells,
        "mountain_area_fraction": mountain_cells / land_cells if land_cells else None,
        "plateau_area_fraction": int(np.count_nonzero(plateau)) / land_cells if land_cells else None,
    }
    del plateau
    metrics.update(_patch_metrics(mountain, mountain_cells, land_cells, cell_m))
    metrics.update(_layout_metrics(elev, land, mountain, cell_m))
    percentiles = (50, 90, 99)
    slopes = [None] * len(percentiles)
    if mountain_cells:
        slopes = [float(p) for p in np.percentile(slope[mountain], percentiles)]
    metrics.update({f"slope_p{p}_deg": value for p, value in zip(percentiles, slopes)})
    del slope, mountain
    if land_cells:
        mean_m = float(np.sum(elev, where=land, dtype=np.float64) / land_cells)
        metrics.update(_spectrum(elev, land, cell_m, mean_m))
        metrics.update(_transition(elev, land, cell_m, mean_m))
    else:
        metrics.update(dict.fromkeys((
            "spectral_slope", "spectral_fit_band_km", "spectral_anisotropy_ratio",
            "edge_median_gradient_m_per_km", "edge_band_km", "edge_geometric_width_km",
        )))
        metrics["edge_geometric_profile_count"] = 0
    return metrics
