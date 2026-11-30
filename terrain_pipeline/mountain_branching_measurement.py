"""Same-window drainage branching and ridge-flank spacing diagnostics.

The ridge locator is a fixed geometric diagnostic, not a geological calibration.
It never modifies the supplied bed. A complex range need not have a unique axis;
returned axis and crossings must therefore be checked on the terrain image.
"""
from __future__ import annotations

import math

import numpy as np
from numba import njit
from scipy import ndimage

from terrain_pipeline.drainage import build_mesh, flood_route_arrays
from terrain_pipeline.mountain_drainage_measurement import _supported_adjacency
from terrain_pipeline.mountain_measurement import _spectrum


METHOD = "tg-irregular-strahler-ridge-crossings-v1"
THRESHOLD_KM2 = 10.0
EDGE_CELLS = 5
RIDGE_SMOOTH_M = 8000.0
FLANK_OFFSET_M = 10000.0
MAX_CELLS = 5_000_000


@njit(cache=True)
def _network_arrays(receiver, order, land, boundary):
    """Accumulate area upstream-to-downstream, then order the full network."""
    area = land.astype(np.int64)
    censored = boundary.copy()
    for index in range(order.size - 1, -1, -1):
        cell = order[index]
        target = receiver[cell]
        if target >= 0 and land[target]:
            area[target] += area[cell]
            censored[target] |= censored[cell]
    return area, censored


@njit(cache=True)
def _strahler_arrays(receiver, order, stream):
    """Maximal same-order paths are Horton/Strahler streams, not grid cells."""
    size = receiver.size
    rank = np.zeros(size, dtype=np.int32)
    largest = np.zeros(size, dtype=np.int32)
    largest_count = np.zeros(size, dtype=np.int32)
    for index in range(order.size - 1, -1, -1):
        cell = order[index]
        if not stream[cell]:
            continue
        rank[cell] = 1 if largest[cell] == 0 else largest[cell] + int(largest_count[cell] >= 2)
        target = receiver[cell]
        if target >= 0 and stream[target]:
            if rank[cell] > largest[target]:
                largest[target] = rank[cell]
                largest_count[target] = 1
            elif rank[cell] == largest[target]:
                largest_count[target] += 1
    segments = np.full(size, -1, dtype=np.int32)
    count = 0
    # Downstream nodes are visited first, so a same-order donor inherits its id.
    for cell in order:
        if not stream[cell]:
            continue
        target = receiver[cell]
        if target >= 0 and stream[target] and rank[target] == rank[cell]:
            segments[cell] = segments[target]
        else:
            segments[cell] = count
            count += 1
    return rank, segments, count


def _strahler_summary(receiver, order, stream):
    ranks, segments, segment_count = _strahler_arrays(receiver, order, stream)
    counts = {}
    if segment_count:
        endpoints = np.flatnonzero(stream & ((receiver < 0) | ~stream[np.maximum(receiver, 0)] |
                                           (ranks != ranks[np.maximum(receiver, 0)])))
        values, totals = np.unique(ranks[endpoints], return_counts=True)
        counts = {int(value): int(total) for value, total in zip(values, totals)}
    ratios = [{"order": order_value, "n_order": counts[order_value],
               "n_next": counts[order_value + 1],
               "ratio": counts[order_value] / counts[order_value + 1]}
              for order_value in sorted(counts) if counts.get(order_value + 1, 0)]
    geometric = float(np.exp(np.mean(np.log([r["ratio"] for r in ratios])))) if ratios else None
    regression = r_squared = None
    if len(counts) >= 2:
        x = np.array(sorted(counts), dtype=float)
        y = np.log([counts[int(value)] for value in x])
        slope, intercept = np.polyfit(x, y, 1)
        regression = float(np.exp(-slope))
        variance = float(np.sum((y - y.mean()) ** 2))
        if variance > 0:
            r_squared = float(1 - np.sum((y - slope*x - intercept)**2) / variance)
    return dict(order_counts={str(key): value for key, value in counts.items()},
                segment_count=segment_count, adjacent_order_ratios=ratios,
                bifurcation_ratio_geometric_mean=geometric,
                bifurcation_ratio_regression=regression,
                regression_r_squared=r_squared), ranks, segments


def _ridge_axis(bed, land, interior, spacing_m):
    """PCA of high smooth terrain, then a continuous maximum-elevation path."""
    sigma = RIDGE_SMOOTH_M / spacing_m
    weight = ndimage.gaussian_filter(land.astype(float), sigma, mode="nearest")
    smooth = ndimage.gaussian_filter(np.where(land, bed, 0.0), sigma, mode="nearest")
    np.divide(smooth, weight, out=smooth, where=weight > 1e-12)
    eligible = land & interior
    if np.count_nonzero(eligible) < 30:
        return None, "too few interior land cells"
    threshold = float(np.percentile(smooth[eligible], 75))
    rows, cols = np.nonzero(eligible & (smooth >= threshold))
    points = np.column_stack((cols * spacing_m, rows * spacing_m))
    weights = smooth[rows, cols] - threshold
    if not np.any(weights > 0):
        return None, "no distinct high terrain for ridge orientation"
    weights += np.finfo(float).eps * max(float(smooth[eligible].max()), 1)
    center = np.average(points, weights=weights, axis=0)
    delta = points - center
    covariance = (delta.T * weights) @ delta / weights.sum()
    eigenvalues, vectors = np.linalg.eigh(covariance)
    tangent = vectors[:, -1]
    if tangent[np.argmax(abs(tangent))] < 0:
        tangent = -tangent
    normal = np.array([-tangent[1], tangent[0]])
    rz, rx = np.nonzero(eligible)
    all_points = np.column_stack((rx * spacing_m, rz * spacing_m)) - center
    along = all_points @ tangent
    across = all_points @ normal
    s = np.arange(math.ceil(along.min()/spacing_m), math.floor(along.max()/spacing_m)+1) * spacing_m
    q = np.arange(math.ceil(across.min()/spacing_m), math.floor(across.max()/spacing_m)+1) * spacing_m
    if min(s.size, q.size) < 3:
        return None, "ridge domain too short"
    coords = center[None, None, :] + s[:, None, None]*tangent + q[None, :, None]*normal
    coordinates = [coords[..., 1]/spacing_m, coords[..., 0]/spacing_m]
    heights = ndimage.map_coordinates(smooth, coordinates, order=1, mode="constant", cval=np.nan)
    supported = ndimage.map_coordinates(eligible.astype(float), coordinates, order=1, mode="constant", cval=0) > .999
    heights[~supported] = np.nan
    usable = np.any(supported, axis=1)
    runs, count = ndimage.label(usable)
    if not count:
        return None, "no supported ridge path"
    sizes = np.bincount(runs)[1:]
    ident = int(np.argmax(sizes)) + 1
    positions = np.flatnonzero(runs == ident)
    start, stop = int(positions[0]), int(positions[-1]) + 1
    s, heights, supported = s[start:stop], heights[start:stop], supported[start:stop]
    scale = max(float(np.nanstd(heights)), 1.0)
    reward = (heights - threshold)/scale
    reward[~supported] = -np.inf
    cost = reward[0].copy()
    parents = np.full(reward.shape, -1, dtype=np.int32)
    for index in range(1, len(s)):
        candidates = np.full((5, len(q)), -np.inf)
        for move in range(-2, 3):
            dest = np.arange(len(q))
            prev = dest - move
            valid = (prev >= 0) & (prev < len(q))
            candidates[move+2, valid] = cost[prev[valid]] - .25*move*move
        best = np.argmax(candidates, axis=0)
        previous = np.arange(len(q)) - (best-2)
        parents[index] = previous
        cost = candidates[best, np.arange(len(q))] + reward[index]
    if not np.isfinite(cost).any():
        return None, "no continuous supported ridge path"
    chosen = np.empty(len(s), dtype=np.int32)
    chosen[-1] = int(np.argmax(cost))
    for index in range(len(s)-1, 0, -1):
        chosen[index-1] = parents[index, chosen[index]]
    path = center + s[:, None]*tangent + q[chosen, None]*normal
    local_tangent = np.gradient(path, axis=0)
    local_tangent /= np.linalg.norm(local_tangent, axis=1)[:, None]
    local_normal = np.column_stack((-local_tangent[:, 1], local_tangent[:, 0]))
    arc = np.r_[0., np.cumsum(np.linalg.norm(np.diff(path, axis=0), axis=1))]
    return dict(path=path, normal=local_normal, arc=arc,
                pca_eigenvalue_ratio=float(eigenvalues[-1]/max(eigenvalues[0], 1e-12)),
                threshold_m=threshold), None


def _side_spacing(crossings):
    crossings = sorted(crossings, key=lambda item: item["ridge_arc_km"])
    distances = np.diff([item["ridge_arc_km"] for item in crossings])
    mean = float(distances.mean()) if distances.size else None
    return dict(crossings=crossings, interval_count=int(distances.size),
                intervals_km=distances.tolist(), mean_km=mean,
                std_km=float(distances.std()) if distances.size else None,
                cv=float(distances.std()/mean) if distances.size >= 3 and mean > 0 else None)


def _ridge_spacing(bed, land, interior, spacing_m, origin_m, source_xy, target_xy, segment_ids,
                   upstream_priority):
    ridge, reason = _ridge_axis(bed, land, interior, spacing_m)
    if ridge is None:
        return dict(method="ridge_axis_10km_outward_crossings", undefined_reason=reason,
                    sides={"negative": _side_spacing([]), "positive": _side_spacing([])},
                    combined_cv=None, axis_xz_km=[], flank_lines_xz_km={})
    path, normal, arc = ridge["path"], ridge["normal"], ridge["arc"]
    offset = np.asarray(origin_m)
    sides = {}
    lines = {}
    for sign, name in ((-1, "negative"), (1, "positive")):
        line = path + sign*FLANK_OFFSET_M*normal
        lines[name] = ((line + offset)/1000).tolist()
        # Every pair is a genuine routed channel edge and a flank-line segment.
        # The loop is over axis sections; candidate channel arrays remain bounded.
        found = {}
        direction = target_xy-source_xy
        for index in range(len(line)-1):
            a, b = line[index], line[index+1]
            width = b-a
            denominator = direction[:, 0]*width[1] - direction[:, 1]*width[0]
            difference = a-source_xy
            with np.errstate(divide="ignore", invalid="ignore"):
                t = (difference[:, 0]*width[1] - difference[:, 1]*width[0])/denominator
                u = (difference[:, 0]*direction[:, 1] - difference[:, 1]*direction[:, 0])/denominator
            outward = sign*(direction @ normal[index]) > 0
            selected = np.flatnonzero((abs(denominator) > 1e-9) & (t >= 0) & (t < 1) & (u >= 0) & (u < 1) & outward)
            for edge in selected:
                point = source_xy[edge] + t[edge]*direction[edge]
                grid = np.rint(point[::-1]/spacing_m).astype(int)
                if np.any(grid < 0) or grid[0] >= bed.shape[0] or grid[1] >= bed.shape[1] or not interior[tuple(grid)] or not land[tuple(grid)]:
                    continue
                segment = int(segment_ids[edge])
                item = dict(segment_id=segment, ridge_arc_km=float((arc[index] + u[edge]*(arc[index+1]-arc[index]))/1000),
                            crossing_xz_km=((point+offset)/1000).tolist(),
                            ridge_xz_km=((path[index]+u[edge]*(path[index+1]-path[index])+offset)/1000).tolist())
                # A meandering same-order segment is counted only once per side.
                priority = float(upstream_priority[edge]) - float(t[edge])
                if segment not in found or priority > found[segment][0]:
                    found[segment] = (priority, item)
        sides[name] = _side_spacing([item for _, item in found.values()])
    intervals = [value for side in sides.values() for value in side["intervals_km"]]
    combined = None
    if all(side["interval_count"] >= 3 for side in sides.values()):
        combined = float(np.std(intervals)/np.mean(intervals)) if np.mean(intervals) > 0 else None
    return dict(method="ridge_axis_10km_outward_crossings", undefined_reason=None,
                smooth_sigma_m=RIDGE_SMOOTH_M, offset_m=FLANK_OFFSET_M,
                pca_eigenvalue_ratio=ridge["pca_eigenvalue_ratio"],
                high_terrain_threshold_m=ridge["threshold_m"],
                axis_xz_km=((path+offset)/1000).tolist(),
                flank_lines_xz_km=lines, sides=sides, combined_cv=combined,
                qualification="Fixed geometric locator, not geological calibration; a complex range may have multiple main ridges. Inspect axis and crossings visually.")


def measure_branching(bed, land, spacing_m=960, origin_m=(0., 0.), world_seed=20260903):
    """Measure unchanged native DEM; JSON values include plotting coordinates.

    Channels use contributing land area >=10 km² (11 cells at960 m). The outer
    five cells and their downstream inflow-contaminated paths are excluded.
    Strahler order increases only when at least two *maximum-order* tributaries
    meet. Nω counts maximal same-order streams, including incomplete highest
    orders, so Rb is descriptive and is never forced to a literature range.
    Density is retained channel-edge length / retained interior land area.

    Spectrum uses the same radial-power implementation as mountain_measurement,
    strictly2–20 km, on the inner crop with no fallback. At960 m the Nyquist
    wavelength is1.92 km; the2 km endpoint is close to the resolution limit.
    """
    elevation = np.asarray(bed)
    mask = np.asarray(land)
    if elevation.ndim != 2 or not elevation.size or elevation.dtype.kind not in "fiu":
        raise ValueError("bed must be a nonempty real 2D grid")
    if elevation.size > MAX_CELLS:
        raise ValueError(f"measurement limited to {MAX_CELLS} cells")
    if mask.shape != elevation.shape or mask.dtype != bool:
        raise ValueError("land must be a boolean mask matching bed")
    spacing_m = float(spacing_m)
    if not math.isfinite(spacing_m) or spacing_m <= 0:
        raise ValueError("spacing_m must be positive and finite")
    if len(origin_m) != 2 or not np.isfinite(origin_m).all():
        raise ValueError("origin_m must contain finite X/Z metres")
    native_origin = tuple(int(math.floor(value/spacing_m)) for value in origin_m)
    mesh_offset = np.asarray(origin_m) - np.asarray(native_origin)*spacing_m
    elevation = np.ascontiguousarray(elevation, dtype=float)
    valid = np.isfinite(elevation)
    if np.any(mask & ~valid):
        raise ValueError("land elevations must be finite")
    interior = np.zeros(elevation.shape, dtype=bool)
    if min(elevation.shape) > 2*EDGE_CELLS:
        interior[EDGE_CELLS:-EDGE_CELLS, EDGE_CELLS:-EDGE_CELLS] = True
    fringe = mask & ~interior
    mesh = build_mesh(elevation.shape, native_origin, spacing_m, world_seed)
    indptr, indices = _supported_adjacency(mesh, valid)
    unknown_contact = ndimage.binary_dilation(~valid, structure=np.ones((3, 3)), border_value=1) & mask
    outlets = (valid & ~mask) | unknown_contact
    outlets[[0, -1], :] |= mask[[0, -1], :]
    outlets[:, [0, -1]] |= mask[:, [0, -1]]
    _, order, _, receiver = flood_route_arrays(elevation, outlets, mesh.node_x_m, mesh.node_z_m,
                                               indptr, indices, valid)
    order = order[:int(valid.sum())]
    area, censored = _network_arrays(receiver, order, mask.ravel(), (fringe | unknown_contact).ravel())
    supported = mask.ravel() & interior.ravel() & ~censored
    stream = supported & (area*(spacing_m/1000)**2 >= THRESHOLD_KM2)
    strahler, ranks, segments = _strahler_summary(receiver, order, stream)
    targets = np.maximum(receiver, 0)
    sources = np.flatnonzero(stream & (receiver >= 0) & stream[targets])
    xy = np.column_stack((mesh.node_x_m, mesh.node_z_m)) + mesh_offset - np.asarray(origin_m)
    source_xy, target_xy = xy[sources], xy[receiver[sources]]
    length_km = float(np.linalg.norm(target_xy-source_xy, axis=1).sum()/1000)
    supported_area = int(supported.sum())*(spacing_m/1000)**2
    inner_bed = elevation[EDGE_CELLS:-EDGE_CELLS, EDGE_CELLS:-EDGE_CELLS]
    inner_land = mask[EDGE_CELLS:-EDGE_CELLS, EDGE_CELLS:-EDGE_CELLS]
    spectrum = dict(spectral_slope=None, spectral_fit_band_km=None, spectral_anisotropy_ratio=None)
    if inner_land.any():
        spectrum = _spectrum(inner_bed, inner_land, spacing_m, float(inner_bed[inner_land].mean()), band_km=(2., 20.))
    route_position = np.zeros(receiver.size, dtype=np.int64)
    route_position[order] = np.arange(order.size)
    ridge = _ridge_spacing(elevation, mask, interior, spacing_m, origin_m,
                           source_xy, target_xy, segments[sources], route_position[sources])
    return dict(method=METHOD, world_seed=int(world_seed), shape_zx=list(elevation.shape),
                spacing_m=spacing_m, origin_xz_m=list(origin_m), threshold_km2=THRESHOLD_KM2,
                threshold_cells=int(math.ceil(THRESHOLD_KM2/(spacing_m/1000)**2)),
                excluded_edge_cells=EDGE_CELLS, retained_land_area_km2=supported_area,
                excluded_boundary_affected_land_cells=int((mask.ravel() & censored).sum()),
                channel_cells=int(stream.sum()), channel_edge_count=int(sources.size),
                channel_length_km=length_km,
                drainage_density_km_per_km2=length_km/supported_area if supported_area else None,
                strahler=strahler, spectrum=spectrum, nyquist_wavelength_km=2*spacing_m/1000,
                ridge_spacing=ridge,
                diagnostic_channel_edges_xz_km=np.stack(((source_xy+np.asarray(origin_m))/1000,
                                                        (target_xy+np.asarray(origin_m))/1000), axis=1).tolist())
