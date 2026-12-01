"""P1 appearance detail from a solved raster drainage graph."""

import numpy as np
from scipy.ndimage import distance_transform_edt, gaussian_filter

from .procedural_mountain_erosion import MAX_DELTA_M, directional_detail


ALGORITHM_ID = "pyramid-routed-gullies-v1"
_KERNEL_SCALE = 16.0  # 4.8, 9.6 and 19.2 km wavelengths in raster metres
LOCAL_GULLY_SCALE = 1.0
_PEAK_REACH_M = 12_000.0
_VALLEY_START_M2 = 4e6
_VALLEY_FULL_M2 = 100e6
_MAX_RELIEF_M = 24.0
_BATCH_SIZE = 65_536


def _smoothstep(fraction):
    value = np.clip(fraction, 0.0, 1.0)
    return value * value * (3.0 - 2.0 * value)


def enhance_mountain_relief(height_m, land, fixed):
    """Deepen existing valley-and-ridge relief inland before drainage is rebuilt."""
    height = np.asarray(height_m, dtype=float)
    if not np.any(land & ~fixed & (height > 550.)):
        return height_m
    support = np.maximum(gaussian_filter(land.astype(float), 1.15), 1e-6)
    base = gaussian_filter(np.where(land, height, 0.), 1.15) / support
    relief = height - base
    ruggedness = np.sqrt(gaussian_filter(np.where(land, relief**2, 0.), 1.8))
    weight = _smoothstep((height - 550.) / 650.) * _smoothstep((ruggedness - 75.) / 125.)
    if not land.all():
        weight *= _smoothstep((distance_transform_edt(land) - 8.) / 4.)
    change = np.clip(relief * 0.6, -185., 185.) * weight
    return np.where(land & ~fixed, height + change, height).astype(height_m.dtype)


def _mark_edges(edge, selected):
    """Mark both cells at a selected cardinal raster interface."""
    for axis in (0, 1):
        before = [slice(None), slice(None)]
        after = before.copy()
        before[axis] = slice(None, -1)
        after[axis] = slice(1, None)
        before, after = tuple(before), tuple(after)
        mask = selected(before, after)
        edge[before] |= mask
        edge[after] |= mask


def apply_pyramid_erosion_detail(
    height_m, receiver, catchment_area_m2, basin_id, land_mask, protected_mask,
    *, cells_m, origin_x_m=0.0, origin_z_m=0.0, world_seed, strength=1.0,
    node_x_m=None, node_z_m=None, wavelength_scale=_KERNEL_SCALE, workers=1,
):
    """Return raster elevations with bounded appearance detail, in metres.

    Graph fields and masks match the raster or are flat in row-major order.
    A receiver is a flat cell index or -1 for a terminal, and nonnegative
    basin IDs distinguish routed basins. ``protected_mask`` covers fixed
    elevations and inherited channel corridors. Non-land, shore and outlet
    cells are also preserved. ``origin_x_m`` and ``origin_z_m`` locate the
    first raster sample. Optional routed node coordinates in world metres
    give the tangent of each edge; filter phase uses the raster coordinates.
    Strength is in [0, 1]. The routing graph itself is unchanged.
    """
    height = np.asarray(height_m, dtype=np.float64)
    if height.ndim != 2 or height.size == 0 or not np.isfinite(height).all():
        raise ValueError("height_m must be a nonempty finite raster")
    if (not np.isfinite(cells_m) or cells_m <= 0 or not np.isfinite(strength)
            or not 0 <= strength <= 1 or not np.isfinite([origin_x_m, origin_z_m]).all()):
        raise ValueError("invalid spacing, world origin or detail strength")
    if not np.isfinite(wavelength_scale) or wavelength_scale <= 0:
        raise ValueError("Gully wavelength scale must be positive and finite")
    if (node_x_m is None) != (node_z_m is None):
        raise ValueError("both routed node coordinate arrays are required")

    def field(values, dtype):
        array = np.asarray(values, dtype=dtype)
        if array.shape not in (height.shape, (height.size,)):
            raise ValueError("graph fields and masks must match the raster")
        return array.reshape(height.shape)

    receivers = field(receiver, None).ravel()
    area = field(catchment_area_m2, np.float64).ravel()
    basins = field(basin_id, None)
    land = field(land_mask, bool)
    protected = field(protected_mask, bool)
    if (receivers.dtype.kind != "i" or basins.dtype.kind not in "biu"
            or np.any(receivers < -1) or np.any(receivers >= height.size)
            or not np.isfinite(area).all() or np.any(area < 0)):
        raise ValueError("invalid receivers or catchment areas")
    result = height.copy()
    # Fade out at scales where even the widest kernel is not resolved.
    resolution_fade = 1.0 - _smoothstep((cells_m - 1920.0) / (9600.0 - 1920.0))
    gain = strength * resolution_fade * (_MAX_RELIEF_M / MAX_DELTA_M)
    if gain == 0:
        return result

    coast = np.zeros_like(land)
    _mark_edges(coast, lambda a, b: land[a] != land[b])
    editable = land & ~coast & ~protected & (receivers.reshape(height.shape) >= 0)
    active = np.flatnonzero(editable)
    if active.size == 0:
        return result

    divide = np.zeros_like(land)
    assigned = land & (basins >= 0)
    _mark_edges(divide, lambda a, b: assigned[a] & assigned[b] & (basins[a] != basins[b]))
    # Divide seeds are the land samples adjacent to a shared basin boundary.
    # No divide is inferred from the perimeter of a single-basin window.
    divide_m = distance_transform_edt(~divide, sampling=cells_m).ravel() if divide.any() else None

    flat_height = height.ravel()
    flat_result = result.ravel()
    cols = height.shape[1]
    if node_x_m is not None:
        nodes_x = field(node_x_m, np.float64).ravel()
        nodes_z = field(node_z_m, np.float64).ravel()

    def apply_batch(start):
        sample = active[start:start + _BATCH_SIZE]
        target = receivers[sample]
        row, col = np.divmod(sample, cols)
        if node_x_m is None:
            target_row, target_col = np.divmod(target, cols)
            dx = (target_col - col) * cells_m
            dz = (target_row - row) * cells_m
        else:
            dx = nodes_x[target] - nodes_x[sample]
            dz = nodes_z[target] - nodes_z[sample]
        length = np.hypot(dx, dz)
        if not np.isfinite(length).all() or np.any(length == 0):
            raise ValueError("an active routed edge has invalid node coordinates")
        slope = np.minimum(1.0, np.abs(flat_height[sample] - flat_height[target]) / length * wavelength_scale)
        valley = _smoothstep(
            np.log(np.maximum(area[sample], _VALLEY_START_M2) / _VALLEY_START_M2)
            / np.log(_VALLEY_FULL_M2 / _VALLEY_START_M2)
        )
        peak = 0.0 if divide_m is None else 1.0 - _smoothstep(divide_m[sample] / _PEAK_REACH_M)
        position = (1.0 - valley) * peak - valley
        delta = directional_detail(
            (origin_x_m + col * cells_m) / wavelength_scale,
            (origin_z_m + row * cells_m) / wavelength_scale,
            flat_height[sample], dx / length * slope, dz / length * slope, position,
            world_seed=world_seed, strength=gain,
        )
        flat_result[sample] += delta
    batches = range(0, active.size, _BATCH_SIZE)
    if workers <= 1 or len(batches) <= 1:
        for start in batches:
            apply_batch(start)
    else:
        from concurrent.futures import ThreadPoolExecutor

        # Each point uses the original height and writes its own result.
        with ThreadPoolExecutor(max_workers=min(workers, len(batches))) as pool:
            for _ in pool.map(apply_batch, batches):
                pass
    return result
