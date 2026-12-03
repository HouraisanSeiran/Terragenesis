"""P3a matched calibration candidate with bounded transient finish memory."""
import numpy as np
from numba import njit
from scipy import ndimage

from .drainage import accumulate_flow
from .pyramid_erosion import _build_level_mesh, _LevelRouting, solve_erosion_level
from .pyramid_erosion_detail import apply_pyramid_erosion_detail
from .pyramid_p1_candidate import _drain_real_bed, anchor_wavelengths
from .pyramid_p2_broad_orogen import lowpass_land, _smoothstep
from .pyramid_p2_bed_repair import repair_and_measure
from .pyramid_terrain_levels import ErosionLevel, raster_perimeter, _basin_ids, sample_level

ALGORITHM_ID = "p3a-matched-incision-v1"


@njit(cache=True)
def boundary_travel(order, receiver, node_x, node_z, rock, area, exponent, support):
    travel = np.zeros(receiver.size)
    for cell in order:
        downstream = receiver[cell]
        if not support[cell] or downstream < 0 or not support[downstream]:
            continue
        length = np.hypot(node_x[cell] - node_x[downstream], node_z[cell] - node_z[downstream])
        travel[cell] = travel[downstream] + length / (rock[cell] * area[cell] ** exponent)
    return travel


def residual_surface(target_low, baseline, land, weight, dx, fraction):
    raw = target_low + fraction * (baseline - lowpass_land(baseline, land, dx))
    return (baseline + weight * (raw - baseline)).astype(np.float32)


def initial_surface(residual, uplift_rate, age, *, continental_bed_m=None,
                    thick_crust_weight=None, lowland_roughness=False,
                    roughness_land=None, roughness_mountains=None,
                    roughness_fixed=None, spacing_m=960., world_seed=20260903,
                    lowland_roughness_mode="b2"):
    """Back-project the residual; optionally retain the P2 bed in thin crust.

    The optional weight is the existing smooth transition from unthickened
    to thickened crust (0 to 1). With no continental bed the legacy formula
    is unchanged. The caller supplies fixed boundary heights separately.
    ``lowland_roughness`` opts into the R25/R26 b2 initial perturbation;
    ``lowland_roughness_mode="t8"`` selects the R28 near-mountain weight
    adopted as b3. All three reference masks are required. The option stays
    disabled by default, with b2 as its default mode.
    """
    legacy = residual - uplift_rate * age
    if continental_bed_m is None:
        initial = legacy
    else:
        if thick_crust_weight is None:
            raise ValueError("Continental initial surface requires crust weights")
        weight = np.asarray(thick_crust_weight)
        bed = np.asarray(continental_bed_m)
        if weight.shape != legacy.shape or bed.shape != legacy.shape:
            raise ValueError("Continental bed and weights must match the residual")
        initial = weight * legacy + (1 - weight) * bed
    if lowland_roughness:
        if any(mask is None for mask in (roughness_land, roughness_mountains, roughness_fixed)):
            raise ValueError("Lowland roughness requires land, mountain and fixed masks")
        if any(np.shape(mask) != initial.shape for mask in (roughness_land, roughness_mountains, roughness_fixed)):
            raise ValueError("Roughness masks must match the initial surface")
        from .pyramid_lowland_roughness import initial_roughness_m
        initial += initial_roughness_m(roughness_land, roughness_mountains, roughness_fixed,
                                       spacing_m, world_seed, mode=lowland_roughness_mode)
    return initial


def inherited_repair(surface, receiver, order, land, dx, origin):
    repaired = surface.copy()
    _drain_real_bed(repaired.ravel(), receiver.ravel(), order)
    delta = repaired - surface
    labels, count = ndimage.label(land & (delta > 100), structure=np.ones((3, 3)))
    objects = ndimage.find_objects(labels)
    pieces = []
    for ident in range(1, count + 1):
        section = objects[ident - 1]
        mask = labels[section] == ident
        z, x = np.nonzero(mask)
        pieces.append(dict(id=ident, cells=int(mask.sum()), area_km2=float(mask.sum()*(dx/1000)**2),
            max_raise_m=float(delta[section][mask].max()),
            bbox_xz_km=[(origin[0]+(section[1].start+x.min())*dx)/1000,
                        (origin[1]+(section[0].start+z.min())*dx)/1000,
                        (origin[0]+(section[1].start+x.max())*dx)/1000,
                        (origin[1]+(section[0].start+z.max())*dx)/1000]))
    return repaired, dict(raised_cells=int(np.count_nonzero(land & (delta > 0))),
        maximum_raise_m=float(delta.max()), rms_raise_m=float(np.sqrt(np.mean(delta.astype(np.float64)**2))),
        over_100m_components=pieces)


def prepare(fields, target_fields, baseline, config, origin, dx, seed, fraction):
    land = fields['land']
    weight = _smoothstep((target_fields['thickness'] - 35.) / 5.)
    exits = ~land | raster_perimeter(land.shape)
    weight[exits] = 0
    support = land & (weight > .05)
    target_low = lowpass_land(target_fields['target'], land, dx).astype(np.float32)
    residual = residual_surface(target_low, baseline['bed'], land, weight, dx, fraction)
    order = np.argsort(baseline['bed'].ravel(), kind='stable')
    residual, repair = inherited_repair(residual, baseline['receiver'], order, land, dx, origin)
    mesh = _build_level_mesh(land.shape, dx, origin, seed, mesh_workers=2)
    travel = boundary_travel(order, baseline['receiver'].ravel(), mesh.node_x_m, mesh.node_z_m,
        fields['rock'].ravel(), baseline['area'].ravel(), config.area_exponent, support.ravel()).reshape(land.shape)
    depth = ndimage.distance_transform_edt(support) * dx
    main = support & (baseline['area'] >= 1e9)
    cutoff = float(np.percentile(depth[main], 90))
    centre = main & (depth >= cutoff)
    tau = float(np.median(travel[centre]))
    return dict(initial=residual, target=target_low, residual=residual, support=support,
                weight=weight.astype(np.float32), reference_travel=travel), dict(tau=tau,
        f=fraction, centre_main_cells=int(centre.sum()), main_cells=int(main.sum()),
        central_depth_cutoff_m=cutoff, support_cells=int(support.sum()), residual_repair=repair,
        tau_sample_times_percentiles=np.percentile(travel[centre],[0,50,100]).tolist())


def preservation(bed, residual, unreached):
    error = np.abs(bed.astype(np.float64) - residual)
    count = int(unreached.sum())
    over = int(np.count_nonzero(unreached & (error > 50)))
    return dict(unreached_cells=count, deviation_over_50m_cells=over,
        deviation_over_50m_fraction=over/max(count,1),
        maximum_error_m=float(np.max(error[unreached], initial=0)),
        rms_error_m=float(np.sqrt(np.mean(error[unreached]**2))) if count else 0.)


def compose(steady, residual, support, unreached):
    bed = steady.copy()
    bed[support] = np.minimum(steady[support], residual[support])
    bed[unreached] = residual[unreached]
    return bed


def solve_region(fields, prepared, config, age, origin, dx, seed):
    land = fields['land']
    support = prepared['support']
    unreached = support & (prepared['reference_travel'] > age)
    exits = ~land | raster_perimeter(land.shape)
    distance, texture_weight = front_zone(support & ~unreached, dx)
    stages = {}
    def finish(height, receiver, order, area, mesh):
        from .world_terrain import talus_relax
        height = compose(height, prepared['residual'], support, unreached)
        height[exits] = fields['outlet_base'][exits]
        receiver, order = _LevelRouting(mesh, exits, None).route(height)
        area = accumulate_flow(receiver, order, np.full(height.size, dx**2)).reshape(height.shape)
        # The detail function returns a copy and never edits its height input.
        before_texture = height
        height = apply_pyramid_erosion_detail(height, receiver, area, _basin_ids(receiver,order),land,exits | (texture_weight == 0),
            cells_m=dx,origin_x_m=origin[0],origin_z_m=origin[1],world_seed=seed,strength=1.,
            node_x_m=mesh.node_x_m,node_z_m=mesh.node_z_m)
        height = before_texture + texture_weight * (height - before_texture)
        del before_texture
        for _ in range(8):
            relaxed = talus_relax(height,exits | (texture_weight == 0),dx*.1,.88)
            height += texture_weight * (relaxed-height)
            del relaxed
        height[unreached & (distance > 5000)] = prepared['residual'][unreached & (distance > 5000)]
        height, repair, before, delta = repair_and_measure(height,mesh,exits,land,dx,origin)
        stages.update(before_bed_repair=before,bed_raise_m=delta,bed_repair=repair)
        return height
    bed, info = solve_erosion_level(prepared['initial'],fields['uplift'],fields['rock'],exits,
        fields['outlet_base'],dx,origin,world_seed=seed,config=config,floor_m=None,finish=finish,
        mesh_workers=2,log=lambda e:print(e,flush=True))
    bed = bed.astype(np.float32)
    receiver = info.pop('receiver'); info.pop('order'); area = info.pop('area_m2')
    donors = np.flatnonzero((receiver>=0)&land.ravel())
    drop = bed.ravel()[donors]-bed.ravel()[receiver[donors]]
    info['algorithm'] = ALGORITHM_ID
    info['bed_repair'] = stages.pop('bed_repair')
    info['front'] = dict(age=age,support_cells=int(support.sum()),
        reached_cells=int((support&~unreached).sum()),reached_fraction=float((support&~unreached).sum()/support.sum()),
        **front_preservation(bed,prepared['residual'],unreached,distance))
    info['outlet_datum_audit'] = dict(bed_clipped_cells=0,negative_outlets=int(np.count_nonzero(fields['outlet_base'][exits]<0)),
        fixed_outlet_min_m=float(fields['outlet_base'][exits].min()),final_land_negative_cells=int(np.count_nonzero(land&(bed<0))),
        negative_land_outside_candidate=int(np.count_nonzero(land&~fields['endorheic_candidate']&(bed<0))),
        uphill_edges=int(np.count_nonzero(drop<0)),flat_edges=int(np.count_nonzero(drop==0)),minimum_receiver_drop_m=float(drop.min()))
    stages.update(travel_time=prepared['reference_travel'],unreached=unreached)
    return ErosionLevel(origin,dx,bed,fields['floor'],land,fields['uplift'],fields['rock'],receiver,area),stages,info


def prepare_detail_residual(parent, baseline_bed, target_low, weight, origin, shape, seed, fraction, baseline_low, parent_residual):
    from .pyramid_erosion_boundary import inherit_erosion_boundary
    inherited = inherit_erosion_boundary(parent_bed_m=parent.bed_m,parent_floor_m=None,
        parent_area_m2=parent.area_m2,parent_receiver=parent.receiver,parent_origin_m=parent.origin_m,
        parent_dx_m=960,child_origin_m=origin,child_dx_m=480,child_shape=shape)
    args = (parent.origin_m,960,origin,480,shape)
    land = sample_level(parent.land,*args)
    raw = sample_level(target_low,*args) + fraction * (baseline_bed-sample_level(baseline_low,*args))
    residual = (baseline_bed + sample_level(weight,*args)*(raw-baseline_bed)).astype(np.float32)
    exits = ~land | np.isfinite(inherited.outlet_elevation_m)
    # The internal residual and its fixed outlets must share the same datum.
    residual[exits] = sample_level(parent_residual,*args)[exits]
    mesh = _build_level_mesh(shape,480,origin,seed,mesh_workers=2)
    forced = inherited.constrain_receivers(mesh)
    forced[exits] = -1
    receiver,order = _LevelRouting(mesh,exits,lambda _:forced).route(baseline_bed.astype(np.float64))
    residual,report = inherited_repair(residual,receiver,order,land,480,origin)
    # Report every >100m fill component which actually touches the window edge.
    raw = sample_level(target_low,*args) + fraction * (baseline_bed-sample_level(baseline_low,*args))
    before = (baseline_bed + sample_level(weight,*args)*(raw-baseline_bed)).astype(np.float32)
    before[exits] = sample_level(parent_residual,*args)[exits]
    delta = residual-before
    labels,_ = ndimage.label(land & (delta>100),np.ones((3,3)))
    ids = np.unique(labels[raster_perimeter(shape)])
    pieces = [p for p in report['over_100m_components'] if p['id'] in ids and p['id']>0]
    report['boundary_touch_over100_components'] = pieces
    report['boundary_touch_max_raise_m'] = max((p['max_raise_m'] for p in pieces),default=0.)
    return residual,report


def solve_detail(parent, origin, shape, *, config, seed, talus_steps, profile,
                 baseline_residual, weight, unreached_parent, mesh_workers=2):
    from .pyramid_erosion_boundary import inherit_erosion_boundary
    inherited = inherit_erosion_boundary(parent_bed_m=parent.bed_m,parent_floor_m=None,
        parent_area_m2=parent.area_m2,parent_receiver=parent.receiver,parent_origin_m=parent.origin_m,
        parent_dx_m=960,child_origin_m=origin,child_dx_m=480,child_shape=shape)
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
    stages = {}; forced = None
    def constrain(mesh):
        nonlocal forced
        forced = inherited.constrain_receivers(mesh)
        forced[exits] = -1
        return forced
    def finish(height,receiver,order,area,mesh):
        from .world_terrain import talus_relax
        # The residual was repaired on the frozen P2 detail drainage.
        height = compose(height,residual,support,unreached)
        height[exits] = outlet[exits]
        routing = _LevelRouting(mesh,exits,lambda _:forced)
        receiver,order = routing.route(height)
        local = np.full(height.size,480.**2)+inherited.inflow_area_m2.ravel()
        area = accumulate_flow(receiver,order,local).reshape(shape)
        before_texture = height.copy()
        height = apply_pyramid_erosion_detail(height,receiver,area,_basin_ids(receiver,order),land,protected | (texture_weight == 0),
            cells_m=480,origin_x_m=origin[0],origin_z_m=origin[1],world_seed=seed,strength=1.,
            node_x_m=mesh.node_x_m,node_z_m=mesh.node_z_m)
        height = before_texture + texture_weight*(height-before_texture)
        for _ in range(talus_steps):
            relaxed = talus_relax(height,exits | (texture_weight == 0),48.,.88)
            height += texture_weight*(relaxed-height)
        stages['unanchored_bed'] = height.astype(np.float32)
        anchor_wavelengths(height,parent_bed,480,4000)
        height[exits] = outlet[exits]
        height[far_unreached] = residual[far_unreached]
        before = height.astype(np.float32)
        receiver,order = routing.route(before.astype(np.float64))
        _drain_real_bed(before.ravel(),receiver,order)
        stages['composite_before_drainage'] = height.astype(np.float32)
        return before
    bed,info = solve_erosion_level(inherited.initial_bed_m,uplift,rock,exits,outlet,480,origin,
        world_seed=seed,config=config,floor_m=None,external_area_m2=inherited.inflow_area_m2,
        constrain_receivers=constrain,finish=finish,mesh_workers=mesh_workers,profile=profile)
    bed = bed.astype(np.float32);receiver=info.pop('receiver')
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
    stages.update(residual=residual,unreached=unreached)
    return bed,land,main,stages,report


def front_zone(reached, spacing_m):
    distance = ndimage.distance_transform_edt(~reached)*spacing_m
    return distance, 1.-_smoothstep(distance/5000.)


def inherited_front_distance(reached, parent_origin, origin, shape):
    # Preserve the child's quarter-parent-cell offset and include off-window
    # reached cells. A 12 km halo covers the <=5 km gate and <=10 km bins.
    halo = 25
    expanded_origin = (origin[0]-halo*480, origin[1]-halo*480)
    expanded_shape = (shape[0]+2*halo, shape[1]+2*halo)
    expanded = sample_level(reached,parent_origin,960,expanded_origin,480,expanded_shape)
    distance = ndimage.distance_transform_edt(~expanded)*480
    return distance[halo:halo+shape[0],halo:halo+shape[1]]


def front_preservation(bed, residual, unreached, distance):
    report = preservation(bed,residual,unreached & (distance>5000))
    report['scope'] = 'unreached land more than 5km from nearest reached cell'
    report['all_unreached'] = preservation(bed,residual,unreached)
    report['transition_0_5km'] = preservation(bed,residual,unreached & (distance<=5000))
    return report
