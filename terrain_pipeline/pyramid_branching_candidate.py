"""Explicit 960 m branching experiments on the accepted P3a residual/front."""
import numpy as np
from .pyramid_matched_incision import compose,front_zone,front_preservation
from .drainage import accumulate_flow
from .pyramid_erosion import _LevelRouting,solve_erosion_level
from .pyramid_erosion_detail import apply_pyramid_erosion_detail
from .pyramid_p2_bed_repair import repair_and_measure
from .pyramid_terrain_levels import ErosionLevel,raster_perimeter,_basin_ids
from .analytic_uplift_relief import value_noise
from .pyramid_talus_candidate import relax_surface
ALGORITHM_ID="p1b-960m-branching-experiment-v1"


def perturb(shape, origin, dx, seed, layers, purpose):
    result=np.empty(shape,dtype=np.float32)
    x=origin[0]+np.arange(shape[1])*dx
    for z0 in range(0,shape[0],64):
        z1=min(z0+64,shape[0]);z=origin[1]+np.arange(z0,z1)*dx
        block=np.zeros((z1-z0,shape[1]))
        xx,zz=np.meshgrid(x,z)
        for i,(wavelength,amplitude) in enumerate(layers):
            block+=amplitude*value_noise(xx,zz,wavelength,seed,f"{purpose}-{i}")
        result[z0:z1]=block
    return result


def solve_region(fields, prepared, config, age, origin, dx, seed, *, routing_iterations=None, diagnostic_section=None,
                 talus_slope=0.1, talus_steps=8, stage_sink=None, channel_sink_area_km2=None,
                 front_transition_fraction=None, graph_front=False):
    land = fields['land']
    support = prepared['support']
    unreached = support & (prepared['reference_travel'] > age)
    exits = ~land | raster_perimeter(land.shape)
    distance, texture_weight = front_zone(support & ~unreached, dx)
    stages = {}
    travel = prepared['reference_travel']
    def finish(height, receiver, order, area, mesh):
        nonlocal unreached, distance, texture_weight, travel
        if graph_front:
            from .pyramid_graph_front import graph_travel, arrival_audit
            travel = graph_travel(order, receiver, mesh.node_x_m, mesh.node_z_m,
                fields['rock'].ravel(), area.ravel(), config.area_exponent,
                support.ravel(), np.zeros(height.size)).reshape(height.shape)
            unreached = support & (travel > age)
            distance, texture_weight = front_zone(support & ~unreached, dx)
            stages['composition_graph_arrival'] = arrival_audit(receiver, unreached, land, support)
            if stage_sink is not None:
                stage_sink('steady', height)
                stage_sink('composition_receiver', receiver)
        if front_transition_fraction is None:
            height = compose(height, prepared['residual'], support, unreached)
        else:
            from .pyramid_front_transition import compose_transition
            height = compose_transition(height, prepared['residual'], support,
                                        travel, age, age*front_transition_fraction)
        height[exits] = fields['outlet_base'][exits]
        receiver, order = _LevelRouting(mesh, exits, None).route(height)
        area = accumulate_flow(receiver, order, np.full(height.size, dx**2)).reshape(height.shape)
        # The detail function returns a copy and never edits its height input.
        if diagnostic_section is not None:
            stages['integrated_composite_window'] = height[diagnostic_section].copy()
        if stage_sink is not None:
            stage_sink('integrated', height)
        before_texture = height
        height = apply_pyramid_erosion_detail(height, receiver, area, _basin_ids(receiver,order),land,exits | (texture_weight == 0),
            cells_m=dx,origin_x_m=origin[0],origin_z_m=origin[1],world_seed=seed,strength=1.,
            node_x_m=mesh.node_x_m,node_z_m=mesh.node_z_m)
        height = before_texture + texture_weight * (height - before_texture)
        del before_texture
        if diagnostic_section is not None:
            stages['after_gully_window'] = height[diagnostic_section].copy()
        if stage_sink is not None:
            stage_sink('after_gully', height)
        transport = {}
        channel = None if channel_sink_area_km2 is None else (area >= channel_sink_area_km2*1e6) & land
        relax_surface(height, exits, texture_weight, dx, talus_slope=talus_slope, talus_steps=talus_steps,
                      channel_sink_mask=channel, transport_report=transport)
        if channel is not None:
            stages['channel_transport'] = transport
        if stage_sink is not None:
            stage_sink('after_talus', height)
        if diagnostic_section is not None:
            stages['after_talus_window'] = height[diagnostic_section].copy()
        height[unreached & (distance > 5000)] = prepared['residual'][unreached & (distance > 5000)]
        height, repair, before, delta = repair_and_measure(height,mesh,exits,land,dx,origin)
        stages.update(before_bed_repair=before,bed_raise_m=delta,bed_repair=repair)
        return height
    bed, info = solve_erosion_level(prepared['initial'],fields['uplift'],fields['rock'],exits,
        fields['outlet_base'],dx,origin,world_seed=seed,config=config,floor_m=None,finish=finish,
        routing_iterations=routing_iterations,mesh_workers=2,log=lambda e:print(e,flush=True))
    bed = bed.astype(np.float32)
    receiver = info.pop('receiver'); info.pop('order'); area = info.pop('area_m2')
    donors = np.flatnonzero((receiver>=0)&land.ravel())
    drop = bed.ravel()[donors]-bed.ravel()[receiver[donors]]
    info['algorithm'] = ALGORITHM_ID
    if graph_front:
        from .pyramid_graph_front import arrival_audit
        info['graph_front'] = dict(composition_graph=stages.pop('composition_graph_arrival'),
            final_graph=arrival_audit(receiver, unreached, land, support),
            old_reached_cells=int(np.count_nonzero(support & (prepared['reference_travel'] <= age))))
    info['bed_repair'] = stages.pop('bed_repair')
    info['front'] = dict(age=age,support_cells=int(support.sum()),
        reached_cells=int((support&~unreached).sum()),reached_fraction=float((support&~unreached).sum()/support.sum()),
        **front_preservation(bed,prepared['residual'],unreached,distance))
    info['outlet_datum_audit'] = dict(bed_clipped_cells=0,negative_outlets=int(np.count_nonzero(fields['outlet_base'][exits]<0)),
        fixed_outlet_min_m=float(fields['outlet_base'][exits].min()),final_land_negative_cells=int(np.count_nonzero(land&(bed<0))),
        negative_land_outside_candidate=int(np.count_nonzero(land&~fields['endorheic_candidate']&(bed<0))),
        uphill_edges=int(np.count_nonzero(drop<0)),flat_edges=int(np.count_nonzero(drop==0)),minimum_receiver_drop_m=float(drop.min()))
    stages.update(travel_time=travel,unreached=unreached)
    return ErosionLevel(origin,dx,bed,fields['floor'],land,fields['uplift'],fields['rock'],receiver,area),stages,info

