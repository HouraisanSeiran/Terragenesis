"""Finite-window Hack and drainage-divide measurements on a square metric DEM."""
from __future__ import annotations

import math

import numpy as np
from numba import njit
from scipy.ndimage import binary_dilation

from terrain_pipeline.drainage import build_mesh, flood_route_arrays, segments_clear


METHOD = "irregular_priority_flood_subcatchments_v1"
MAX_GRID_CELLS = 5_000_000


@njit(cache=True)
def _compact_offsets(indptr, keep):
    offsets = np.zeros_like(indptr)
    count = 0
    for cell in range(indptr.size - 1):
        for edge in range(indptr[cell], indptr[cell + 1]):
            count += int(keep[edge])
        offsets[cell + 1] = count
    return offsets


def _supported_adjacency(mesh, valid):
    """Apply the router's conservative unknown barrier using bounded scratch."""
    if valid.all():
        return mesh.indptr, mesh.indices
    keep = np.empty(mesh.indices.size, dtype=bool)
    for start in range(0, valid.size, 65536):
        stop = min(start + 65536, valid.size)
        offsets = mesh.indptr[start:stop + 1]
        edges = slice(offsets[0], offsets[-1])
        sources = np.repeat(np.arange(start, stop, dtype=np.int32), np.diff(offsets))
        keep[edges] = segments_clear(sources, mesh.indices[edges], valid)
    return _compact_offsets(mesh.indptr, keep), mesh.indices[keep]


@njit(cache=True)
def _boundary_contact(fringe, land, indptr, indices):
    contact = fringe.copy()
    for cell in range(land.size):
        if not land[cell] or contact[cell]:
            continue
        for edge in range(indptr[cell], indptr[cell + 1]):
            if fringe[indices[edge]]:
                contact[cell] = True
                break
    return contact


@njit(cache=True)
def _catchments(order, receiver, land, boundary_contact, x_m, z_m):
    size = receiver.size
    terminal = np.full(size, -1, dtype=np.int32)
    area_cells = land.astype(np.int32)
    longest_m = np.zeros(size, dtype=np.float64)
    censored = boundary_contact.copy()
    for cell in order:
        target = receiver[cell]
        terminal[cell] = cell if target < 0 else terminal[target]
    for position in range(order.size - 1, -1, -1):
        cell = order[position]
        target = receiver[cell]
        if target < 0 or not land[target]:
            continue
        area_cells[target] += area_cells[cell]
        edge_m = np.hypot(x_m[cell] - x_m[target], z_m[cell] - z_m[target])
        longest_m[target] = max(longest_m[target], longest_m[cell] + edge_m)
        censored[target] |= censored[cell]
    return terminal, area_cells, longest_m, censored


@njit(cache=True)
def _hack_bins(area_cells, longest_m, censored, cell_m, min_cells):
    sample_count = np.zeros(32, dtype=np.int64)
    sum_log_area = np.zeros(32, dtype=np.float64)
    sum_log_length = np.zeros(32, dtype=np.float64)
    cell_area_km2 = (cell_m / 1000.0) ** 2
    for cell in range(area_cells.size):
        area = area_cells[cell]
        length_m = longest_m[cell]
        if censored[cell] or area < min_cells or length_m <= 0:
            continue
        index = int(math.log2(area // min_cells))
        sample_count[index] += 1
        sum_log_area[index] += math.log(area * cell_area_km2)
        sum_log_length[index] += math.log(length_m / 1000.0)
    return sample_count, sum_log_area, sum_log_length


@njit(cache=True)
def _divide_counts(height_m, terminal, supported_land, threshold_m):
    rows, cols = height_m.shape
    edges = 0
    cliffs = 0
    for row in range(rows):
        for col in range(cols):
            if not supported_land[row, col]:
                continue
            for target_row, target_col in ((row + 1, col), (row, col + 1)):
                if target_row >= rows or target_col >= cols or not supported_land[target_row, target_col]:
                    continue
                if terminal[row, col] == terminal[target_row, target_col]:
                    continue
                edges += 1
                cliffs += abs(height_m[row, col] - height_m[target_row, target_col]) > threshold_m
    return edges, cliffs


def measure_drainage(elevation_m, cell_m, *, land_mask=None, valid_mask=None,
                     origin_native_xz=(0, 0), world_seed=20260903, min_hack_cells=32,
                     cliff_threshold_m=300.0):
    """Measure both drainage statistics on the input ``[z, x]`` grid.

    Supply ``valid_mask`` for finite nodata sentinels and ``land_mask`` to make
    known water an outlet. Nonfinite elevations are always unknown; absent a
    land mask all valid elevations are land, regardless of height. Window edges
    and land cells touching unknown in eight directions are artificial outlets;
    no flow crosses unknown cells. Routing uses TG's irregular mesh and flood
    kernel; divide heights always come from the unchanged input bed.

    Hack fits log(longest upstream flow path in km) against log(contributing
    land area in km²). Each eligible land cell defines a potentially nested
    upstream catchment. Candidates with a cell in or directly connected by a
    routing mesh edge to the artificial outlet fringe are censored. Each
    populated factor-of-two area band gets equal weight, using
    mean logs; at least three bands are required. These are descriptive samples,
    not independent basins or a basis for confidence intervals.

    A divide is a shared horizontal/vertical face between land cells draining
    to different terminal cells. Faces touching the fringe are excluded. Interior
    divides between catchments with different artificial outlets are included,
    so the result describes this window's partition. A cliff is a face with a
    strict elevation difference above the threshold (m). Undefined ratios or
    fits are returned as None, with counts. The grid cap bounds memory; provide
    a smaller fixed window instead of silently changing the grid resolution.
    """
    elevation = np.asarray(elevation_m)
    if elevation.ndim != 2 or not elevation.size or elevation.dtype.kind not in "fiu":
        raise ValueError("elevation_m must be a nonempty real 2D grid")
    if elevation.size > MAX_GRID_CELLS:
        raise ValueError(f"drainage measurement is limited to {MAX_GRID_CELLS:,} grid cells")
    cell_m = float(cell_m)
    cliff_threshold_m = float(cliff_threshold_m)
    if not math.isfinite(cell_m) or cell_m <= 0:
        raise ValueError("cell_m must be finite and positive")
    if not math.isfinite(cliff_threshold_m) or cliff_threshold_m < 0:
        raise ValueError("cliff_threshold_m must be finite and nonnegative")
    if not isinstance(min_hack_cells, (int, np.integer)) or min_hack_cells < 2:
        raise ValueError("min_hack_cells must be an integer of at least two")

    elevation = np.asarray(elevation, dtype=np.float64, order="C")
    valid = np.isfinite(elevation)
    if valid_mask is not None:
        valid &= _checked_mask(valid_mask, elevation.shape, "valid_mask")
    land = valid if land_mask is None else valid & _checked_mask(land_mask, elevation.shape, "land_mask")
    fringe = binary_dilation(~valid, structure=np.ones((3, 3), dtype=bool), border_value=1) & land
    report = dict(
        drainage_method=METHOD, hack_exponent=None, hack_r_squared=None,
        hack_sample_count=0, hack_fit_bin_count=0, hack_min_area_km2=min_hack_cells * (cell_m / 1000.0) ** 2,
        divide_cliff_fraction=None, divide_edge_count=0, divide_cliff_edge_count=0,
        divide_cliff_threshold_m=cliff_threshold_m, drainage_land_cell_count=int(land.sum()),
        drainage_fringe_land_cell_count=int(fringe.sum()),
    )
    if not (land & ~fringe).any():
        return report

    mesh = build_mesh(elevation.shape, origin_native_xz, cell_m, world_seed)
    indptr, indices = _supported_adjacency(mesh, valid)
    x_m, z_m = mesh.node_x_m, mesh.node_z_m
    del mesh
    outlets = fringe | (valid & ~land)
    filled, order, rank, receiver = flood_route_arrays(elevation, outlets, x_m, z_m, indptr, indices, valid)
    del filled, rank
    boundary_contact = _boundary_contact(fringe.ravel(), land.ravel(), indptr, indices)
    del indptr, indices
    order = order[:int(valid.sum())]
    terminal, area_cells, longest_m, censored = _catchments(
        order, receiver, land.ravel(), boundary_contact, x_m, z_m)
    del receiver, order, x_m, z_m, boundary_contact

    counts, log_area, log_length = _hack_bins(area_cells, longest_m, censored, cell_m, min_hack_cells)
    report["hack_sample_count"] = int(counts.sum())
    populated = counts > 0
    report["hack_fit_bin_count"] = int(populated.sum())
    if report["hack_fit_bin_count"] >= 3:
        x = log_area[populated] / counts[populated]
        y = log_length[populated] / counts[populated]
        x -= x.mean()
        y -= y.mean()
        slope = float(np.dot(x, y) / np.dot(x, x))
        report["hack_exponent"] = slope
        variance = np.dot(y, y)
        if variance > 0:
            residual = y - slope * x
            report["hack_r_squared"] = float(1 - np.dot(residual, residual) / variance)

    edges, cliffs = _divide_counts(elevation, terminal.reshape(elevation.shape), land & ~fringe, cliff_threshold_m)
    report["divide_edge_count"] = int(edges)
    report["divide_cliff_edge_count"] = int(cliffs)
    if edges:
        report["divide_cliff_fraction"] = cliffs / edges
    return report


def _checked_mask(value, shape, name):
    mask = np.asarray(value)
    if mask.shape != shape or mask.dtype != bool:
        raise ValueError(f"{name} must be a boolean mask matching elevation_m")
    return mask
