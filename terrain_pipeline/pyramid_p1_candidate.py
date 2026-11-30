"""P1 candidate: native regional erosion, derived display grid and anchored detail."""

import numpy as np
from numba import njit
from scipy import fft

from .mountain_reference_grids import block_mean_grid
from .pyramid_erosion import _LevelRouting, solve_erosion_level
from .pyramid_erosion_boundary import inherit_erosion_boundary
from .pyramid_erosion_detail import apply_pyramid_erosion_detail
from .pyramid_terrain_levels import MAIN_CHANNEL_AREA_M2, _basin_ids, raster_perimeter, sample_level

REGION_SPACING_M = 960
DETAIL_SPACING_M = 480
CUTOFF_M = 4000


def derived_region(bed, land):
    return block_mean_grid(bed, 2, land_mask=land)


def anchor_wavelengths(bed, parent, spacing_m, cutoff_m):
    """Replace radial wavelengths >= cutoff in the reflected finite window."""
    kz = np.arange(bed.shape[0]) / (2 * bed.shape[0] * spacing_m)
    kx = np.arange(bed.shape[1]) / (2 * bed.shape[1] * spacing_m)
    modes = fft.dctn(parent - bed, norm="ortho", overwrite_x=True, workers=2)
    modes[np.hypot(kz[:, None], kx) > 1 / cutoff_m] = 0
    bed += fft.idctn(modes, norm="ortho", overwrite_x=True, workers=2)


@njit(cache=True)
def _drain_real_bed(bed, receiver, order):
    # Raise only cells that lack a physical downhill path in the constrained route.
    # The next float32 value gives a true slope in the stored bed too.
    for cell in order:
        target = receiver[cell]
        if target < 0:
            continue
        downstream = np.float32(bed[target])
        if np.float32(bed[cell]) <= downstream:
            bed[cell] = np.nextafter(downstream, np.float32(np.inf))


def solve_detail(parent, origin, shape, *, config, seed, talus_steps, profile, mesh_workers=2):
    inherited = inherit_erosion_boundary(
        parent_bed_m=parent.bed_m, parent_floor_m=parent.floor_m, parent_area_m2=parent.area_m2,
        parent_receiver=parent.receiver, parent_origin_m=parent.origin_m, parent_dx_m=REGION_SPACING_M,
        child_origin_m=origin, child_dx_m=DETAIL_SPACING_M, child_shape=shape,
    )
    args = (parent.origin_m, REGION_SPACING_M, origin, DETAIL_SPACING_M, shape)
    parent_bed = sample_level(parent.bed_m, *args)
    land, uplift, rock = (sample_level(grid, *args) for grid in (parent.land, parent.uplift, parent.erodibility))
    exits = ~land | np.isfinite(inherited.outlet_elevation_m)
    outlet_height = np.where(np.isfinite(inherited.outlet_elevation_m), inherited.outlet_elevation_m,
                             inherited.initial_bed_m)
    protected = exits | inherited.main_channel_corridor
    floor = inherited.floor_m
    evidence = {}
    forced_edges = None

    def constrain(mesh):
        nonlocal forced_edges
        forced_edges = inherited.constrain_receivers(mesh)
        forced_edges[exits] = -1
        return forced_edges

    def finish(height, receiver, order, area, mesh):
        from .world_terrain import talus_relax

        height = apply_pyramid_erosion_detail(
            height, receiver, area, _basin_ids(receiver, order), land, protected,
            cells_m=DETAIL_SPACING_M, origin_x_m=origin[0], origin_z_m=origin[1], world_seed=seed,
            strength=1.0, node_x_m=mesh.node_x_m, node_z_m=mesh.node_z_m,
        )
        for _ in range(talus_steps):
            height = talus_relax(height, exits, DETAIL_SPACING_M * 0.1, 0.88)
        evidence["unanchored_bed"] = height.astype(np.float32)
        anchor_wavelengths(height, parent_bed, DETAIL_SPACING_M, CUTOFF_M)
        np.maximum(height, floor, out=height)
        height[exits] = outlet_height[exits]
        evidence["composite_before_drainage"] = height.astype(np.float32)
        routing = _LevelRouting(mesh, exits, lambda _: forced_edges)
        routed, sequence = routing.route(height)
        _drain_real_bed(height.ravel(), routed, sequence)
        return height

    bed, info = solve_erosion_level(
        inherited.initial_bed_m, uplift, rock, exits, outlet_height, DETAIL_SPACING_M, origin,
        world_seed=seed, config=config, floor_m=floor, external_area_m2=inherited.inflow_area_m2,
        constrain_receivers=constrain, finish=finish, mesh_workers=mesh_workers, profile=profile,
    )
    bed = bed.astype(np.float32)
    receiver = info.pop("receiver")
    donors = np.flatnonzero(receiver >= 0)
    lock = forced_edges.ravel() >= 0
    main = (info.pop("area_m2") >= MAIN_CHANNEL_AREA_M2) & land
    before = evidence["composite_before_drainage"]
    correction = bed - before
    report = dict(
        lambda_c_m=CUTOFF_M, sigma_m=config.hillslope_diffusion_m, talus_steps=talus_steps,
        inherited_inflow_cells=int(np.count_nonzero(inherited.inflow_area_m2)),
        inherited_outlets=int(np.count_nonzero(np.isfinite(inherited.outlet_elevation_m))),
        locked_receiver_edges=int(lock.sum()),
        lock_violations=int(np.count_nonzero(receiver[lock] != forced_edges.ravel()[lock])),
        locked_sources_outside_corridor=int(np.count_nonzero(lock & ~inherited.main_channel_corridor.ravel())),
        uphill_or_flat_real_bed_edges=int(np.count_nonzero(bed.ravel()[donors] <= bed.ravel()[receiver[donors]])),
        floor_and_outlet_constraint="applied after spectral partition, before physical drainage repair",
        raised_cells=int(np.count_nonzero(correction > 0)),
        raise_max_m=float(correction.max()), raise_rms_m=float(np.sqrt(np.mean(correction**2))),
        pre_anchor_land_cells=int(land.sum()),
    )
    return bed, land, main, evidence, report
