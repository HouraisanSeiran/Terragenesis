"""P2 detail candidate: existing P1 solve sequence without a spatial bed floor."""
import numpy as np
from .pyramid_p1_candidate import (DETAIL_SPACING_M, REGION_SPACING_M, CUTOFF_M,
    inherit_erosion_boundary, sample_level, MAIN_CHANNEL_AREA_M2, apply_pyramid_erosion_detail,
    _basin_ids, anchor_wavelengths, _LevelRouting, _drain_real_bed, solve_erosion_level)

def solve_detail_unclipped(parent, origin, shape, *, config, seed, talus_steps, profile, mesh_workers=2):
    inherited = inherit_erosion_boundary(
        parent_bed_m=parent.bed_m, parent_floor_m=None, parent_area_m2=parent.area_m2,
        parent_receiver=parent.receiver, parent_origin_m=parent.origin_m, parent_dx_m=REGION_SPACING_M,
        child_origin_m=origin, child_dx_m=DETAIL_SPACING_M, child_shape=shape,
    )
    args = (parent.origin_m, REGION_SPACING_M, origin, DETAIL_SPACING_M, shape)
    parent_bed = sample_level(parent.bed_m, *args)
    land, uplift, rock = (sample_level(grid, *args) for grid in (parent.land, parent.uplift, parent.erodibility))
    exits = ~land | np.isfinite(inherited.outlet_elevation_m)
    outlet_height = np.where(np.isfinite(inherited.outlet_elevation_m), inherited.outlet_elevation_m,
                             parent_bed)
    protected = exits | inherited.main_channel_corridor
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
        height[exits] = outlet_height[exits]
        evidence["composite_before_drainage"] = height.astype(np.float32)
        routing = _LevelRouting(mesh, exits, lambda _: forced_edges)
        routed, sequence = routing.route(height)
        _drain_real_bed(height.ravel(), routed, sequence)
        return height

    bed, info = solve_erosion_level(
        inherited.initial_bed_m, uplift, rock, exits, outlet_height, DETAIL_SPACING_M, origin,
        world_seed=seed, config=config, floor_m=None, external_area_m2=inherited.inflow_area_m2,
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
        floor_and_outlet_constraint="outlet only; no land-bed clipping floor",
        bed_clipped_cells=0, land_bed_floor_enabled=False,
        fixed_outlet_min_m=float(outlet_height[exits].min()),
        fixed_outlets=int(exits.sum()),
        negative_outlets=int(np.count_nonzero(outlet_height[exits] < 0)),
        inherited_negative_outlets=int(np.count_nonzero(np.isfinite(inherited.outlet_elevation_m) & (inherited.outlet_elevation_m < 0))),
        unassigned_sea_outlet_datum="parent interpolated bed, before the inherited 10m channel trench",
        unassigned_sea_datum_changed_cells=int(np.count_nonzero(exits & ~np.isfinite(inherited.outlet_elevation_m) & (parent_bed != inherited.initial_bed_m))),
        raised_cells=int(np.count_nonzero(correction > 0)),
        raise_max_m=float(correction.max()), raise_rms_m=float(np.sqrt(np.mean(correction**2))),
        pre_anchor_land_cells=int(land.sum()),
    )
    return bed, land, main, evidence, report
