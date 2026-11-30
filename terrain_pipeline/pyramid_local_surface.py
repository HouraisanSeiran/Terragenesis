"""Candidate 30 m terrain and fixed cross-section carving."""
from dataclasses import replace

import numpy as np
from scipy.ndimage import binary_dilation

from .pyramid_terrain_levels import refine_level


def carve_inherited_sections(bed, land, origin, spacing_m, reaches):
    """Rasterize the existing continuous geometry; keep subcell channels in vectors."""
    from .surface_rivers.metric_coast_bounded_delta import carve_section

    final = np.asarray(bed, dtype=np.float32).copy()
    sections = np.zeros(bed.shape, bool)
    origin = np.asarray(origin)
    edge = origin + (np.asarray(bed.shape[::-1]) - 1) * spacing_m
    used = []
    for reach in reaches:
        points = np.asarray(reach["points_xz_m"])
        width = np.asarray(reach["width_m"])
        if not width.size or width.max() <= 0:
            continue
        pad = width.max() * .5 + 2. * spacing_m
        if (points.max(axis=0) + pad < origin).any() or (points.min(axis=0) - pad > edge).any():
            continue
        start = np.maximum(0, np.floor((points.min(axis=0) - pad - origin) / spacing_m).astype(int))
        stop = np.minimum(bed.shape[::-1], np.ceil((points.max(axis=0) + pad - origin) / spacing_m).astype(int) + 1)
        x, z = start
        section = np.s_[z:stop[1], x:stop[0]]
        raw = np.asarray(reach["bed_m"])
        depth = np.asarray(reach["depth_m"])
        s = np.r_[0., np.linalg.norm(np.diff(points, axis=0), axis=1).cumsum()]
        native = np.union1d(s, np.linspace(0., s[-1], max(2, int(np.ceil(s[-1] / (spacing_m / 3.))) + 1)))
        dense = np.column_stack([np.interp(native, s, points[:, i]) for i in (0, 1)])
        profile = np.interp(native, s, raw)
        stage = profile + np.interp(native, s, depth)
        widths = np.maximum(np.interp(native, s, width), np.finfo(float).eps)
        cut = carve_section(final[section], origin + start * spacing_m, spacing_m, dense, profile,
                            stage, widths, ~land[section], irregular=False)
        final[section] = cut["bed_m"]
        sections[section] |= cut["section_mask"]
        if cut["section_mask"].any():
            used.append(reach["reach_id"])
    return final, sections, used


def _inherited_centres(reaches, origin, spacing, shape):
    mask = np.zeros(shape, bool)
    for reach in reaches:
        points = np.asarray(reach["points_xz_m"], np.float64)
        if len(points) < 2 or np.max(reach["width_m"], initial=0.) <= 0:
            continue
        lengths = np.linalg.norm(np.diff(points, axis=0), axis=1)
        stations = np.r_[0., lengths.cumsum()]
        sample = np.linspace(0., stations[-1], max(2, int(np.ceil(stations[-1] / (spacing / 2.))) + 1))
        xy = np.column_stack([np.interp(sample, stations, column) for column in points.T])
        x, z = np.floor((xy - origin) / spacing + .5).astype(np.int32).T
        inside = (x >= 0) & (x < shape[1]) & (z >= 0) & (z < shape[0])
        mask[z[inside], x[inside]] = True
    return mask


def attribute_local_tributaries(bed, land, origin, spacing, mesh, reaches, water):
    """Use the same P5 attribution for either 30 m terrain source."""
    from .pyramid_local_tributaries import build_local_tributaries

    grid, runoff = water
    a, b, _, _ = grid.cell_bounds_m
    x = np.floor((origin[0] + spacing * np.arange(bed.shape[1]) - a) / grid.spacing_m).astype(np.int32)
    z = np.floor((origin[1] + spacing * np.arange(bed.shape[0]) - b) / grid.spacing_m).astype(np.int32)
    if x.min() < 0 or x.max() >= grid.shape[1] or z.min() < 0 or z.max() >= grid.shape[0]:
        raise ValueError("The local frame must lie within its actual 480 m water supply")
    nodes = z[:, None] * grid.shape[1] + x
    centre = _inherited_centres(reaches, origin, spacing, bed.shape)
    branches = build_local_tributaries(bed, mesh, land_mask=land, inherited_centerline=centre,
                                       parent_cell=nodes, monthly_parent_runoff_m3=runoff,
                                       expected_children_per_parent=(grid.spacing_m // spacing) ** 2)
    summary = dict(
        branches=int(branches.entry_cell.size),
        funded_branches=int(np.count_nonzero(branches.monthly_attributed_m3.sum(axis=0))),
        attributed_runoff_m3_by_month=branches.monthly_attributed_m3.sum(axis=1).tolist(),
        reused_parent_discharge=True,
    )
    return branches, summary


def solve_procedural_local(parent, origin, shape, *, seed, erosion, inherited_reaches, tributary_water=None):
    """Solve nested erosion with the same parent area and elevation boundaries."""
    from .pyramid_erosion_detail import apply_pyramid_erosion_detail, LOCAL_GULLY_SCALE
    from .pyramid_terrain_levels import _basin_ids, raster_perimeter
    from .parallel_workers import recommended_workers
    from time import perf_counter

    dx = 30
    start = perf_counter()
    cfg = replace(erosion, hillslope_diffusion_m=45., parent_anchor_m=260., iterations=5)
    workers = min(4, recommended_workers(24, 100_000_000))
    profile = {}
    level, record = refine_level(parent, origin, dx, shape, config=cfg, world_seed=seed,
                                 detail_strength=0., outer_boundary=True, retain_mesh=True, mesh_workers=workers,
                                 profile=profile)
    erosion_s = perf_counter() - start
    start = perf_counter()
    bed, sections, used = carve_inherited_sections(level.bed_m, level.land, origin, dx, inherited_reaches)
    profile["sections"] = perf_counter() - start
    start = perf_counter()
    fixed = binary_dilation(sections, iterations=1) | raster_perimeter(shape) | (level.receiver.reshape(shape) < 0)
    mesh = level.mesh
    detailed = apply_pyramid_erosion_detail(
        bed, level.receiver, level.area_m2, _basin_ids(level.receiver, level.order), level.land, fixed,
        cells_m=dx, origin_x_m=origin[0], origin_z_m=origin[1], world_seed=seed,
        strength=.85, node_x_m=mesh.node_x_m, node_z_m=mesh.node_z_m,
        wavelength_scale=LOCAL_GULLY_SCALE, workers=workers,
    ).astype(np.float32)
    profile["gully"] = perf_counter() - start
    native_branches = None
    if tributary_water is not None:
        start = perf_counter()
        used_set = set(used)
        native_branches, record["local_tributaries"] = attribute_local_tributaries(
            detailed, level.land, origin, dx, mesh,
            [reach for reach in inherited_reaches if reach["reach_id"] in used_set], tributary_water,
        )
        profile["local_tributaries"] = perf_counter() - start
    record.update(render_label="程序版", inherited_sections=used, section_cells=int(sections.sum()),
                  gully_cells=int(np.count_nonzero(detailed != bed)), max_appearance_change_m=float(
                      np.max(np.abs(detailed - bed), initial=0.)),
                  erosion_seconds=erosion_s, mesh_workers=workers, stage_seconds=profile)
    return (detailed, replace(level, mesh=None), sections, native_branches), record
