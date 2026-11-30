"""P3a candidate: inherited P2 isostasy and existing transient incision front."""
import numpy as np
from scipy import ndimage
from .pyramid_erosion import (solve_erosion_level, _build_level_mesh, _front_travel_time,
                             _LevelRouting)
from .pyramid_p2_broad_orogen import lowpass_land, _smoothstep
from .pyramid_p2_bed_repair import repair_and_measure
from .pyramid_terrain_levels import ErosionLevel, raster_perimeter, _basin_ids
from .pyramid_erosion_detail import apply_pyramid_erosion_detail
from .drainage import accumulate_flow


def prepare_time(fields, target_fields, parent, config, origin, dx, seed):
    land = fields["land"]
    support = land & (_smoothstep((target_fields["thickness"] - 35.0) / 5.0) > .05)
    exits = ~land | raster_perimeter(land.shape)
    support &= ~exits
    target = lowpass_land(target_fields["target"], land, dx).astype(np.float32)
    initial = np.where(support, target, parent["bed"]).astype(np.float32)
    mesh = _build_level_mesh(land.shape, dx, origin, seed, mesh_workers=2)
    receiver = parent["receiver"].ravel()
    # P2 real-bed audit established strict downhill order on its stored bed.
    order = np.argsort(parent["bed"].ravel(), kind="stable")
    travel = np.empty(receiver.size, dtype=np.float64)
    _front_travel_time(order, receiver, mesh.node_x_m, mesh.node_z_m,
                       fields["rock"].ravel(), parent["area"].ravel(),
                       config.area_exponent, np.empty(0), travel)
    distance = ndimage.distance_transform_edt(support) * dx
    main = support & (parent["area"] >= 1e9)
    cutoff = float(np.percentile(distance[main], 90))
    centre = main & (distance >= cutoff)
    tau = float(np.median(travel.reshape(land.shape)[centre]))
    return dict(initial=initial, target=target, support=support, reference_travel=travel.reshape(land.shape)), dict(
        tau=tau, centre_main_cells=int(centre.sum()), main_cells=int(main.sum()),
        central_depth_cutoff_m=cutoff, support_cells=int(support.sum()),
        tau_sample_times_percentiles=np.percentile(travel.reshape(land.shape)[centre], [0,50,100]).tolist(),
        centre_bbox_xz_km=[(origin[0]+np.nonzero(centre)[1].min()*dx)/1000,
                            (origin[1]+np.nonzero(centre)[0].min()*dx)/1000,
                            (origin[0]+np.nonzero(centre)[1].max()*dx)/1000,
                            (origin[1]+np.nonzero(centre)[0].max()*dx)/1000],
    )


def solve_transient(fields, prepared, config, age, origin, dx, seed):
    land=fields["land"];support=prepared["support"]
    exits=~land | raster_perimeter(land.shape)
    def finish(height, receiver, order, area, mesh):
        from .world_terrain import talus_relax
        height=apply_pyramid_erosion_detail(height,receiver,area,_basin_ids(receiver,order),land,exits,
            cells_m=dx,origin_x_m=origin[0],origin_z_m=origin[1],world_seed=seed,strength=1.,
            node_x_m=mesh.node_x_m,node_z_m=mesh.node_z_m)
        for _ in range(8):height=talus_relax(height,exits,dx*.1,.88)
        return height
    bed,info=solve_erosion_level(prepared["initial"],fields["uplift"],fields["rock"],exits,
        fields["outlet_base"],dx,origin,world_seed=seed,config=config,floor_m=None,finish=finish,
        transient_age=age,plateau_mask=support,plateau_initial_bed_m=prepared["target"],
        retain_mesh=True,mesh_workers=2,log=lambda e:print(e,flush=True))
    mesh=info.pop("mesh");info.pop("receiver");info.pop("order");info.pop("area_m2")
    travel_before=info.pop("travel_time")
    unreached_before=support & (travel_before>age)
    before_repair=bed.astype(np.float32)
    bed,repair,before,delta=repair_and_measure(bed,mesh,exits,land,dx,origin)
    receiver,order=_LevelRouting(mesh,exits,None).route(bed.astype(np.float64))
    area=accumulate_flow(receiver,order,np.full(bed.size,dx**2))
    travel=np.empty(bed.size)
    _front_travel_time(order,receiver,mesh.node_x_m,mesh.node_z_m,fields["rock"].ravel(),area,
                      config.area_exponent,np.empty(0),travel)
    travel=travel.reshape(bed.shape);unreached=support & (travel>age)
    donors=np.flatnonzero((receiver>=0)&land.ravel());drop=bed.ravel()[donors]-bed.ravel()[receiver[donors]]
    candidate=fields["endorheic_candidate"]
    info["outlet_datum_audit"]=dict(bed_clipped_cells=0,land_bed_floor_enabled=False,
        fixed_outlets=int(exits.sum()),fixed_outlet_min_m=float(fields["outlet_base"][exits].min()),
        negative_outlets=int(np.count_nonzero(fields["outlet_base"][exits]<0)),
        final_land_negative_cells=int(np.count_nonzero(land&(bed<0))),
        negative_land_outside_candidate=int(np.count_nonzero(land&~candidate&(bed<0))),
        uphill_edges=int(np.count_nonzero(drop<0)),flat_edges=int(np.count_nonzero(drop==0)),
        minimum_receiver_drop_m=float(drop.min()))
    info["bed_repair"]=repair
    err=bed-prepared["target"]
    info["front"]=dict(age=age,support_cells=int(support.sum()),reached_cells=int((support&~unreached).sum()),
        unreached_cells=int(unreached.sum()),reached_fraction=float((support&~unreached).sum()/support.sum()),
        solver_unreached_cells=int(unreached_before.sum()),
        solver_unreached_initial_max_error_m=float(np.max(np.abs(before_repair[unreached_before]-prepared["target"][unreached_before]),initial=0)),
        final_unreached_initial_max_error_m=float(np.max(np.abs(err[unreached]),initial=0)),
        final_unreached_initial_rms_error_m=float(np.sqrt(np.mean(err[unreached].astype(np.float64)**2))) if unreached.any() else 0.,
        final_unreached_raise_over_1m_cells=int(np.count_nonzero(unreached&(np.abs(err)>1))),
        final_travel_percentiles_support=np.percentile(travel[support],[0,10,50,90,100]).tolist())
    level=ErosionLevel(origin,dx,bed,fields["floor"],land,fields["uplift"],fields["rock"],receiver,area.reshape(bed.shape))
    return level,dict(before_bed_repair=before,bed_raise_m=delta,travel_time=travel,unreached=unreached),info
