"""Explicit P4 procedural 30 m candidate, with measured rather than assumed gates.

Inputs are saved 240 m ErosionLevel data in metre coordinates. This module
does not generate its parent, change defaults, start a GPU, or fund new water.
"""
from dataclasses import dataclass, replace
from time import perf_counter

import numpy as np
from scipy.ndimage import binary_dilation

from .pyramid_erosion_detail import apply_pyramid_erosion_detail, LOCAL_GULLY_SCALE
from .pyramid_local_surface import carve_inherited_sections, attribute_local_tributaries
from .pyramid_terrain_levels import refine_level, raster_perimeter, _basin_ids
from .pyramid_tile_grid import GridWindow, intersection_mean

ALGORITHM_ID = "p4-local-30m-erosion-candidate-v1"
SPACING_M = 30
# Complete 240 m footprints: 30.72 by 46.08 km, approximately 31 by 46 km.
CORE_SHAPE = (1536, 1024)


def local_window(tile_x, tile_z, *, overlap_cells=8):
    """Return a fixed global cell-centred window, with a 240 m overlap halo."""
    if any(type(v) is not int for v in (tile_x, tile_z, overlap_cells)) or overlap_cells < 0:
        raise ValueError("Tile indices and nonnegative overlap must be integers")
    rows, cols = CORE_SHAPE
    return GridWindow(30, tile_x * cols - overlap_cells, tile_z * rows - overlap_cells,
                      (tile_x + 1) * cols + overlap_cells, (tile_z + 1) * rows + overlap_cells)


@dataclass(frozen=True)
class LocalErosionResult:
    window: GridWindow
    bed_m: np.ndarray
    level: object
    section_mask: np.ndarray
    tributaries: object
    report: dict


def _check_parent(parent, window):
    if parent.spacing_m != 240 or window.spacing_m != 30:
        raise ValueError("P4 local erosion requires a 240 m parent and 30 m window")
    if min(window.shape) < 8 or any(n % 8 for n in window.shape):
        raise ValueError("Window must contain complete 8 by 8 parent footprints")
    first = np.asarray(window.first_xz_m)
    last = first + 30 * (np.asarray(window.shape[::-1]) - 1)
    parent_first = np.asarray(parent.origin_m)
    parent_last = parent_first + 240 * (np.asarray(parent.bed_m.shape[::-1]) - 1)
    if np.any(first < parent_first) or np.any(last > parent_last):
        raise ValueError("Saved parent lacks interpolation support for the requested window")
    offset = (first - parent_first + 105) / 240
    if not np.allclose(offset, np.rint(offset), rtol=0, atol=1e-9):
        raise ValueError("Local window and parent cell footprints must align")


def solve_local_erosion(parent, window, *, erosion, world_seed,
                        inherited_reaches=(), tributary_water=None, workers=1):
    """Run erosion then routed gullies; root scheduler owns runtime admission.

    Parent main rivers and catchments are inherited before erosion. Optional
    reach sections are immutable parent geometry, not locally rerouted rivers.
    No post-hoc smoothing or mean shifting is applied to force acceptance.
    """
    _check_parent(parent, window)
    if type(workers) is not int or not 1 <= workers <= 4:
        raise ValueError("Use one to four explicitly budgeted mesh workers")
    started = perf_counter()
    profile = {}
    config = replace(erosion, hillslope_diffusion_m=45., parent_anchor_m=260., iterations=5)
    level, report = refine_level(
        parent, window.first_xz_m, 30, window.shape, config=config,
        world_seed=world_seed, detail_strength=0., outer_boundary=True,
        retain_mesh=True, mesh_workers=workers, profile=profile,
        track_main_channel=True, constrain_parent_catchments=True,
    )
    erosion_seconds = perf_counter() - started
    bed, sections, used = carve_inherited_sections(
        level.bed_m, level.land, window.first_xz_m, 30, inherited_reaches)
    protected = (binary_dilation(sections, iterations=1) | raster_perimeter(window.shape)
                 | (level.receiver.reshape(window.shape) < 0))
    if level.tracked_main_channel is not None:
        protected |= level.tracked_main_channel.reshape(window.shape)
    gully_started = perf_counter()
    final = apply_pyramid_erosion_detail(
        bed, level.receiver, level.area_m2, _basin_ids(level.receiver, level.order),
        level.land, protected, cells_m=30, origin_x_m=window.first_xz_m[0],
        origin_z_m=window.first_xz_m[1], world_seed=world_seed, strength=.85,
        node_x_m=level.mesh.node_x_m, node_z_m=level.mesh.node_z_m,
        wavelength_scale=LOCAL_GULLY_SCALE, workers=workers,
    ).astype(np.float32)
    profile["gully"] = perf_counter() - gully_started
    branches = None
    if tributary_water is not None:
        branches, report["local_tributaries"] = attribute_local_tributaries(
            final, level.land, window.first_xz_m, 30, level.mesh,
            inherited_reaches, tributary_water)
    receiver = level.receiver.ravel()
    donors = np.flatnonzero(receiver >= 0)
    drops = final.ravel()[donors] - final.ravel()[receiver[donors]]
    report.update(algorithm_id=ALGORITHM_ID, render_label="程序版", world_seed=world_seed,
                  parent_spacing_m=240, origin_xz_m=list(window.first_xz_m),
                  shape_zx=list(window.shape), inherited_sections=used,
                  erosion_seconds=erosion_seconds, stage_seconds=profile,
                  elapsed_seconds=perf_counter() - started,
                  uphill_edges=int(np.count_nonzero(drops < 0)),
                  flat_edges=int(np.count_nonzero(drops == 0)),
                  protected_gully_max_change_m=float(np.max(np.abs(final[protected] - bed[protected]), initial=0)),
                  acceptance="pending adjacent-window and parent comparison; RSS measured by caller")
    return LocalErosionResult(window, final, replace(level, bed_m=final, mesh=None), sections, branches, report)


def compare_local_windows(first, second):
    """Measure actual overlapping samples; disjoint windows cannot pass a seam gate."""
    overlap = first.window.intersection(second.window)
    if overlap is None:
        raise ValueError("A seam check requires overlapping windows")
    a = first.bed_m[overlap.slices_within(first.window)]
    b = second.bed_m[overlap.slices_within(second.window)]
    return dict(overlap_cells=a.size, identical=bool(np.array_equal(a, b)),
                max_abs_m=float(np.max(np.abs(a.astype(float) - b))))


def compare_parent_means(result, parent, parent_window, *, relief_p90_m=None):
    """Area-average complete child footprints to an explicit saved parent grid."""
    if parent_window.spacing_m != 240 or parent_window.shape != parent.bed_m.shape:
        raise ValueError("Parent comparison grid must describe the complete saved parent")
    if not np.allclose(parent_window.first_xz_m, parent.origin_m, rtol=0, atol=1e-9):
        raise ValueError("Parent comparison grid origin does not match saved data")
    means, coverage = intersection_mean(result.bed_m, result.window, parent_window, return_coverage=True)
    complete = np.isclose(coverage, 1., rtol=0, atol=1e-12)
    if not complete.any():
        raise ValueError("No complete parent footprints in local result")
    delta = means[complete] - parent.bed_m[complete]
    report = dict(complete_parent_cells=int(complete.sum()),
                  max_abs_m=float(np.max(np.abs(delta))), rms_m=float(np.sqrt(np.mean(delta ** 2))))
    if relief_p90_m is not None:
        if not np.isfinite(relief_p90_m) or relief_p90_m <= 0:
            raise ValueError("P1 requires a measured positive parent relief p90 in metres")
        report["rms_over_relief_p90"] = report["rms_m"] / relief_p90_m
        report["p1_rms_gate"] = bool(report["rms_over_relief_p90"] < .08)
        bounds = result.window.cell_bounds_m
        coarse = GridWindow.from_bounds(8000, bounds)
        child_coarse = intersection_mean(result.bed_m, result.window, coarse)
        parent_coarse = intersection_mean(parent.bed_m, parent_window, coarse)
        valid = np.isfinite(child_coarse) & np.isfinite(parent_coarse)
        report["complete_8km_cells"] = int(valid.sum())
        if valid.any():
            rms = float(np.sqrt(np.mean((child_coarse[valid] - parent_coarse[valid]) ** 2)))
            report["8km_rms_m"] = rms
            report["8km_rms_over_relief_p90"] = rms / relief_p90_m
        else:
            report["8km_rms_over_relief_p90"] = None
    return report


def inspect_local_pond(result, seed_rc, world_seed, source_identity, *, crop_radius=32):
    """Reuse bounded pond detection only; P4 does not invent monthly water inputs."""
    from .pyramid_local_ponds import find_pond

    if type(crop_radius) is not int or not 2 <= crop_radius <= 64:
        raise ValueError("Pond crop radius must be 2 to 64 native cells")
    row, col = seed_rc
    r0, c0 = row - crop_radius, col - crop_radius
    r1, c1 = row + crop_radius + 1, col + crop_radius + 1
    if r0 < 0 or c0 < 0 or r1 > result.bed_m.shape[0] or c1 > result.bed_m.shape[1]:
        raise ValueError("Pond crop must fit within the saved local window")
    crop = np.s_[r0:r1, c0:c1]
    origin = np.asarray(result.window.first_xz_m) + 30 * np.array([c0, r0])
    return find_pond(result.bed_m[crop], result.level.land[crop], result.section_mask[crop],
                     origin, (crop_radius, crop_radius), world_seed, source_identity)
