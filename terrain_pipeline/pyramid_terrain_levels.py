"""Assemble nested candidate erosion levels in one metric frame."""
from dataclasses import dataclass

import numpy as np
from numba import njit

from .pyramid_erosion import solve_erosion_level
from .pyramid_erosion_boundary import _interpolate, inherit_erosion_boundary
from .pyramid_erosion_detail import apply_pyramid_erosion_detail
from .pyramid_erosion_strata import ErosionStrata

MAIN_CHANNEL_AREA_M2 = 1e9


@dataclass(frozen=True)
class ErosionLevel:
    origin_m: tuple
    spacing_m: float
    bed_m: np.ndarray
    floor_m: np.ndarray
    land: np.ndarray
    uplift: np.ndarray
    erodibility: np.ndarray
    receiver: np.ndarray
    area_m2: np.ndarray
    travel_time: np.ndarray | None = None
    plateau_mask: np.ndarray | None = None
    tectonic_bed_m: np.ndarray | None = None
    cap_base_m: np.ndarray | None = None
    order: np.ndarray | None = None
    tracked_main_channel: np.ndarray | None = None
    mesh: object | None = None


@njit(cache=True)
def _basin_ids(receiver, order):
    ids = np.empty(receiver.size, dtype=np.int32)
    for cell in order:
        target = receiver[cell]
        ids[cell] = cell if target < 0 else ids[target]
    return ids


def raster_perimeter(shape):
    mask = np.zeros(shape, dtype=bool)
    mask[[0, -1], :] = True
    mask[:, [0, -1]] = True
    return mask


def sample_level(field, parent_origin_m, parent_dx_m, child_origin_m, child_dx_m, child_shape):
    """Sample a parent field at child centres; retain land by nearest account."""
    x0, z0 = (np.asarray(child_origin_m) - parent_origin_m) / parent_dx_m
    ratio = child_dx_m / parent_dx_m
    z = z0 + np.arange(child_shape[0]) * ratio
    x = x0 + np.arange(child_shape[1]) * ratio
    if field.dtype.kind == "b":
        zi = np.clip(np.floor(z + 0.5).astype(np.intp), 0, field.shape[0] - 1)
        xi = np.clip(np.floor(x + 0.5).astype(np.intp), 0, field.shape[1] - 1)
        return field[zi[:, None], xi]
    return _interpolate(field, x, z)


def solve_level(initial_m, floor_m, land, uplift, erodibility, spacing_m, origin_m, *, config,
                world_seed, boundary=None, outer_boundary=False, detail_strength=1.0, log=None,
                parent_cell_mean_m=None, talus_steps=0, transient_age=None, plateau_mask=None,
                tectonic_bed_m=None, strata=None, inland_base_m=None, parent_ratio=2,
                metric_parent_anchor=None, finish_metric_anchor=None, track_main_channel=False,
                retain_mesh=False, mesh_workers=1, profile=None, catchment_parent=None, glacial_relief=None,
                partition_parent=False, connect_partition_diagonals=False):
    exits = ~land
    elevation = initial_m.copy()
    external_area = None
    constrain_receivers = None
    corridor = np.zeros(land.shape, dtype=bool)
    locked_edges = None
    catchment_report = None
    if boundary is None:
        exits |= raster_perimeter(land.shape)
        elevation[exits] = floor_m[exits]
    else:
        external_area = boundary.inflow_area_m2
        inherited_exits = np.isfinite(boundary.outlet_elevation_m)
        exits |= inherited_exits
        elevation[inherited_exits] = boundary.outlet_elevation_m[inherited_exits]
        corridor = boundary.main_channel_corridor
        if outer_boundary:
            # The finite regional edge extends the coarsest open boundary.
            # Keep inherited channel entries through it active.
            exits |= raster_perimeter(land.shape) & ~corridor & (external_area == 0)

        def constrain_receivers(mesh):
            nonlocal locked_edges, catchment_report
            forced = boundary.constrain_receivers(mesh)
            forced[exits] = -1
            if track_main_channel:
                locked_edges = forced
            if catchment_parent is not None:
                from .pyramid_erosion import _LevelRouting

                baseline = _LevelRouting(mesh, exits, lambda _mesh: forced)
                receiver, order = baseline.route(elevation)
                del baseline
                args = dict(parent=catchment_parent, mesh=mesh, child_origin_m=origin_m, bed_m=elevation,
                            land=land, fixed=exits, forced=forced,
                            baseline_receiver=receiver, baseline_order=order)
                if partition_parent:
                    from .pyramid_parent_partition import bind_parent_partition

                    forced, catchment_report = bind_parent_partition(
                        connect_diagonals=connect_partition_diagonals, **args,
                    )
                else:
                    from .pyramid_catchment_flood import bind_parent_catchments

                    forced, catchment_report = bind_parent_catchments(
                        boundary=boundary, threshold_m2=MAIN_CHANNEL_AREA_M2, **args,
                    )
            return forced

    if not exits.any():
        candidates = np.flatnonzero(raster_perimeter(land.shape))
        best = candidates[np.argmin(elevation.ravel()[candidates])]
        exits.flat[best] = True
    if inland_base_m is not None:
        inland = np.asarray(inland_base_m)
        if inland.shape != land.shape or np.isinf(inland).any() or np.any(np.isfinite(inland) & ~land):
            raise ValueError("Inland base must match the raster and be finite only on selected land cells")
        anchored = np.isfinite(inland)
        exits |= anchored
        elevation[anchored] = inland[anchored]

    protected = exits | corridor
    if transient_age is not None and plateau_mask is None:
        raise ValueError("Transient layers require an explicit plateau mask")

    def finish_bed(height, receiver, order, area, mesh):
        if detail_strength:
            height = apply_pyramid_erosion_detail(
                height, receiver, area, _basin_ids(receiver, order), land, protected,
                cells_m=spacing_m, origin_x_m=origin_m[0], origin_z_m=origin_m[1],
                world_seed=world_seed, strength=detail_strength,
                node_x_m=mesh.node_x_m, node_z_m=mesh.node_z_m,
            )
        if talus_steps:
            from .world_terrain import talus_relax

            # Effective transport threshold for regolith at the coarse grid
            # scale; it is distinct from the channel equilibrium slope cap.
            for _ in range(talus_steps):
                height = talus_relax(height, exits, spacing_m * 0.1, 0.88)
        if strata is not None:
            height = strata.relax(height, protected, floor_m, spacing_m, log=log)
        if finish_metric_anchor is not None:
            finish_metric_anchor(height)
        return height

    bed, info = solve_erosion_level(
        initial_m, uplift, erodibility, exits, elevation, spacing_m, origin_m,
        world_seed=world_seed, config=config, external_area_m2=external_area,
        constrain_receivers=constrain_receivers, floor_m=floor_m,
        finish=finish_bed if detail_strength or talus_steps or strata is not None or finish_metric_anchor else None,
        log=log,
        parent_cell_mean_m=parent_cell_mean_m, parent_ratio=parent_ratio, metric_parent_anchor=metric_parent_anchor,
        transient_age=transient_age, plateau_mask=plateau_mask, plateau_initial_bed_m=tectonic_bed_m,
        outlet_travel_time=None if boundary is None else boundary.outlet_travel_time,
        retain_mesh=retain_mesh, mesh_workers=mesh_workers, profile=profile,
        glacial_relief=glacial_relief, glacial_protected=protected,
    )
    travel_time = info.pop("travel_time", None)
    if transient_age is not None:
        info["unreached_plateau_cells"] = int(np.sum(plateau_mask & ~exits & (travel_time > transient_age)))
    receiver = info.pop("receiver").astype(np.int32, copy=False)
    area_m2 = info.pop("area_m2")
    tracked = None
    if track_main_channel:
        tracked = area_m2 >= MAIN_CHANNEL_AREA_M2
        if locked_edges is not None:
            locked = locked_edges.ravel()
            donors = np.flatnonzero((locked >= 0) & (receiver == locked))
            tracked.flat[donors] = True
            tracked.flat[receiver[donors]] = True
        tracked &= land
    level = ErosionLevel(origin_m, spacing_m, bed.astype(np.float32), floor_m, land, uplift, erodibility,
                         receiver, area_m2,
                         travel_time, plateau_mask, (initial_m if tectonic_bed_m is None else tectonic_bed_m)
                         if transient_age is not None else None, None if strata is None else strata.cap_base_m,
                         info.pop("order").astype(np.int32, copy=False), tracked, info.pop("mesh", None))
    info["talus_steps"] = talus_steps
    if catchment_report is not None:
        info["catchment_constraints"] = catchment_report
    if boundary is not None:
        info.update(inflows=int(np.count_nonzero(external_area)), external_area_m2=float(external_area.sum()),
                    inherited_outlets=int(np.count_nonzero(inherited_exits)),
                    inherited_channel_cells=int(corridor.sum()))
    return level, info


def refine_level(parent, origin_m, spacing_m, shape, *, config, world_seed, outer_boundary=False,
                 detail_strength=1.0, log=None, talus_steps=0, transient_age=None, plateau_mask=None,
                 tectonic_bed_m=None, strata=None, inland_base_m=None, metric_parent_anchor=None,
                 finish_metric_anchor=None, track_main_channel=False, retain_mesh=False, mesh_workers=1,
                 profile=None, constrain_parent_catchments=False, glacial_relief=None, partition_parent=None,
                 connect_partition_diagonals=False, anchor_parent_means=True):
    inherited = inherit_erosion_boundary(
        parent_bed_m=parent.bed_m, parent_area_m2=parent.area_m2, parent_receiver=parent.receiver,
        parent_origin_m=parent.origin_m, parent_dx_m=parent.spacing_m, child_origin_m=origin_m,
        child_dx_m=spacing_m, child_shape=shape, parent_floor_m=parent.floor_m,
        main_channel_min_area_m2=MAIN_CHANNEL_AREA_M2,
        parent_travel_time=parent.travel_time if transient_age is not None else None,
        parent_main_channel=parent.tracked_main_channel if track_main_channel else None,
    )
    args = (parent.origin_m, parent.spacing_m, origin_m, spacing_m, shape)
    if transient_age is not None:
        if plateau_mask is None and parent.plateau_mask is not None:
            plateau_mask = sample_level(parent.plateau_mask, *args)
        if tectonic_bed_m is None and parent.tectonic_bed_m is not None:
            tectonic_bed_m = sample_level(parent.tectonic_bed_m, *args)
        if strata is None and parent.cap_base_m is not None and tectonic_bed_m is not None:
            # Interpolate cap thickness, not the NaN sentinel off caprock.
            thickness = np.where(np.isfinite(parent.cap_base_m),
                                 parent.tectonic_bed_m - parent.cap_base_m, 0)
            thickness = sample_level(thickness, *args)
            strata = ErosionStrata(np.where(thickness > 0, tectonic_bed_m - thickness, np.nan))
    reference = None
    ratio = int(parent.spacing_m // spacing_m)
    if anchor_parent_means and ratio >= 2 and parent.spacing_m == ratio * spacing_m and all(n % ratio == 0 for n in shape):
        offset = (np.asarray(origin_m) - parent.origin_m + (parent.spacing_m - spacing_m) / 2) / parent.spacing_m
        if np.allclose(offset, np.rint(offset), rtol=0, atol=1e-9):
            x, z = np.rint(offset).astype(int)
            reference = parent.bed_m[z:z + shape[0] // ratio, x:x + shape[1] // ratio]
    return solve_level(
        inherited.initial_bed_m, inherited.floor_m, sample_level(parent.land, *args),
        sample_level(parent.uplift, *args), sample_level(parent.erodibility, *args), spacing_m, origin_m,
        config=config, world_seed=world_seed, boundary=inherited, outer_boundary=outer_boundary,
        detail_strength=detail_strength, log=log, parent_cell_mean_m=reference, talus_steps=talus_steps,
        transient_age=transient_age, plateau_mask=plateau_mask, tectonic_bed_m=tectonic_bed_m,
        strata=strata, inland_base_m=inland_base_m, parent_ratio=ratio,
        metric_parent_anchor=metric_parent_anchor, finish_metric_anchor=finish_metric_anchor,
        track_main_channel=track_main_channel, retain_mesh=retain_mesh, mesh_workers=mesh_workers, profile=profile,
        catchment_parent=partition_parent if partition_parent is not None else (
            parent if constrain_parent_catchments else None
        ),
        partition_parent=partition_parent is not None,
        connect_partition_diagonals=connect_partition_diagonals,
        glacial_relief=glacial_relief,
    )
