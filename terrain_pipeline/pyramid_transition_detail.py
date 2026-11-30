"""Explicit A5 480 m candidate; original inherited boundary/anchor/repair preserved."""
import numpy as np
from .pyramid_front_transition import compose_transition
from .pyramid_talus_candidate import relax_surface
from .pyramid_matched_incision import inherited_front_distance,front_preservation
from .pyramid_p2_broad_orogen import _smoothstep
from .pyramid_terrain_levels import sample_level,_basin_ids
from .pyramid_erosion import _LevelRouting,solve_erosion_level
from .pyramid_p1_candidate import _drain_real_bed,anchor_wavelengths
from .pyramid_erosion_detail import apply_pyramid_erosion_detail
from .drainage import accumulate_flow

def solve_detail(parent, origin, shape, *, config, seed, talus_steps, profile,
                 baseline_residual, weight, unreached_parent, reference_travel, age, transition_fraction, talus_slope, channel_sink_area_km2, mesh_workers=2,
                 graph_front=False, anchor_exit_scale_m=None, stage_sink=None,
                 parent_front=False):
    from .pyramid_erosion_boundary import inherit_erosion_boundary
    inherited = inherit_erosion_boundary(parent_bed_m=parent.bed_m,parent_floor_m=None,
        parent_area_m2=parent.area_m2,parent_receiver=parent.receiver,parent_origin_m=parent.origin_m,
        parent_dx_m=960,child_origin_m=origin,child_dx_m=480,child_shape=shape,
        parent_travel_time=reference_travel if graph_front else None)
    args = (parent.origin_m,960,origin,480,shape)
    parent_bed = sample_level(parent.bed_m,*args)
    land,uplift,rock = (sample_level(a,*args) for a in (parent.land,parent.uplift,parent.erodibility))
    support = sample_level(weight>.05,*args) & land
    unreached = sample_level(unreached_parent,*args) & support
    residual = baseline_residual.copy()
    exits = ~land | np.isfinite(inherited.outlet_elevation_m)
    outlet = np.where(np.isfinite(inherited.outlet_elevation_m),inherited.outlet_elevation_m,parent_bed)
    residual[exits] = outlet[exits]
    protected = exits | inherited.main_channel_corridor
    distance = inherited_front_distance((weight>.05)&parent.land&~unreached_parent, parent.origin_m, origin, shape)
    texture_weight = 1.-_smoothstep(distance/5000.)
    far_unreached = unreached & (distance>5000) & ~exits
    travel = sample_level(reference_travel,*args)
    # Keep the inherited unreached mask exact despite float interpolation at its edge.
    travel[unreached] = np.maximum(travel[unreached], age)
    stages = {}; forced = None
    def snapshot(name, array):
        if stage_sink is not None:
            stage_sink(name, array)
    snapshot('inherited', inherited.initial_bed_m)
    snapshot('residual_in_solver', residual)
    snapshot('parent_sample', parent_bed)
    snapshot('exits', exits)
    snapshot('outlet_map', inherited.outlet_elevation_m)
    def constrain(mesh):
        nonlocal forced
        forced = inherited.constrain_receivers(mesh)
        forced[exits] = -1
        return forced
    def finish(height,receiver,order,area,mesh):
        nonlocal travel, unreached, distance, texture_weight, far_unreached
        from .world_terrain import talus_relax
        if graph_front:
            from .pyramid_graph_front import graph_travel, arrival_audit
            from .pyramid_matched_incision import front_zone
            outlet_time = sample_level(reference_travel,*args)
            inherited_outlets = np.isfinite(inherited.outlet_elevation_m)
            outlet_time[inherited_outlets] = inherited.outlet_travel_time[inherited_outlets]
            if parent_front:
                from .pyramid_graph_front import propagate_parent_time
                travel = propagate_parent_time(order,receiver,
                    sample_level(reference_travel,*args).ravel()).reshape(shape)
            else:
                travel = graph_travel(order,receiver,mesh.node_x_m,mesh.node_z_m,
                    rock.ravel(),area.ravel(),config.area_exponent,support.ravel(),
                    outlet_time.ravel()).reshape(shape)
            unreached = support & (travel > age)
            distance, texture_weight = front_zone(support & ~unreached,480)
            far_unreached = unreached & (distance>5000) & ~exits
            stages['composition_graph_arrival'] = arrival_audit(receiver,unreached,land,support)
            snapshot('composition_receiver',receiver)
            snapshot('outlet_travel',outlet_time)
        snapshot('integrated',height)
        # The residual was repaired on the frozen P2 detail drainage.
        if graph_front:
            from .pyramid_matched_incision import compose
            height = compose(height,residual,support,unreached)
        else:
            height = compose_transition(height,residual,support,travel,age,age*transition_fraction)
        height[exits] = outlet[exits]
        snapshot('composed',height)
        routing = _LevelRouting(mesh,exits,lambda _:forced)
        receiver,order = routing.route(height)
        local = np.full(height.size,480.**2)+inherited.inflow_area_m2.ravel()
        area = accumulate_flow(receiver,order,local).reshape(shape)
        before_texture = height.copy()
        height = apply_pyramid_erosion_detail(height,receiver,area,_basin_ids(receiver,order),land,protected | (texture_weight == 0),
            cells_m=480,origin_x_m=origin[0],origin_z_m=origin[1],world_seed=seed,strength=1.,
            node_x_m=mesh.node_x_m,node_z_m=mesh.node_z_m)
        height = before_texture + texture_weight*(height-before_texture)
        snapshot('after_gully',height)
        transport = {}
        relax_surface(height,exits,texture_weight,480,talus_slope=talus_slope,talus_steps=talus_steps,
                      channel_sink_mask=(area>=channel_sink_area_km2*1e6)&land,transport_report=transport)
        stages['channel_transport'] = transport
        stages['unanchored_bed'] = height.astype(np.float32)
        snapshot('after_talus',height)
        anchor_wavelengths(height,parent_bed,480,4000)
        snapshot('after_anchor_unpinned',height)
        if anchor_exit_scale_m is not None:
            from .pyramid_graph_front import anchor_exit_correction
            stages['anchor_exit_correction'] = anchor_exit_correction(height,exits,outlet,480,anchor_exit_scale_m)
            snapshot('after_anchor_correction',height)
        height[exits] = outlet[exits]
        height[far_unreached] = residual[far_unreached]
        before = height.astype(np.float32)
        receiver,order = routing.route(before.astype(np.float64))
        snapshot('before_drain_float32',before)
        snapshot('forced',forced)
        snapshot('repair_receiver',receiver)
        _drain_real_bed(before.ravel(),receiver,order)
        stages['composite_before_drainage'] = height.astype(np.float32)
        return before
    bed,info = solve_erosion_level(inherited.initial_bed_m,uplift,rock,exits,outlet,480,origin,
        world_seed=seed,config=config,floor_m=None,external_area_m2=inherited.inflow_area_m2,
        constrain_receivers=constrain,finish=finish,mesh_workers=mesh_workers,profile=profile)
    bed = bed.astype(np.float32);receiver=info.pop('receiver')
    snapshot('final_receiver',receiver)
    donors=np.flatnonzero(receiver>=0);lock=forced.ravel()>=0
    delta=bed-stages['composite_before_drainage']
    report=dict(lambda_c_m=4000,sigma_m=config.hillslope_diffusion_m,talus_steps=talus_steps,
        inherited_inflow_cells=int(np.count_nonzero(inherited.inflow_area_m2)),
        inherited_outlets=int(np.count_nonzero(np.isfinite(inherited.outlet_elevation_m))),
        locked_receiver_edges=int(lock.sum()),lock_violations=int(np.count_nonzero(receiver[lock]!=forced.ravel()[lock])),
        locked_sources_outside_corridor=int(np.count_nonzero(lock&~inherited.main_channel_corridor.ravel())),
        uphill_or_flat_real_bed_edges=int(np.count_nonzero(bed.ravel()[donors]<=bed.ravel()[receiver[donors]])),
        bed_clipped_cells=0,fixed_outlet_min_m=float(outlet[exits].min()),
        negative_outlets=int(np.count_nonzero(outlet[exits]<0)),
        inherited_negative_outlets=int(np.count_nonzero(np.isfinite(inherited.outlet_elevation_m)&(inherited.outlet_elevation_m<0))),
        raised_cells=int(np.count_nonzero(delta>0)),raise_max_m=float(delta.max()),
        raise_rms_m=float(np.sqrt(np.mean(delta.astype(np.float64)**2))),
        front=front_preservation(bed,residual,unreached&~exits,distance))
    main=(info.pop('area_m2')>=1e9)&land
    if graph_front:
        from .pyramid_graph_front import arrival_audit
        report['graph_front'] = dict(composition_graph=stages.pop('composition_graph_arrival'),
            final_graph=arrival_audit(receiver,unreached,land,support),
            locked_graph=arrival_audit(forced,unreached,land,support))
    if anchor_exit_scale_m is not None:
        report['anchor_exit_correction'] = stages['anchor_exit_correction']
    stages.update(residual=residual,unreached=unreached,travel_time=travel)
    return bed,land,main,stages,report

