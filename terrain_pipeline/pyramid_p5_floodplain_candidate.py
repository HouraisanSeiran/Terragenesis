"""Explicit fill-only floodplain target and conservative sediment redistribution."""
from __future__ import annotations

import numpy as np
from numba import njit
from scipy import ndimage as ndi
from .world_process_hydrology import shape_round


@njit
def equilibrium_surface(rec, order, link_km, slope, coast, spill_m):
    """Integrate from actual sea/known spill, never from an arbitrary land edge."""
    z=np.full(len(rec),np.nan)
    for i in order:
        if np.isfinite(spill_m[i]):
            z[i]=spill_m[i]
        elif coast[i]:
            z[i]=0.
        elif rec[i]>=0 and np.isfinite(z[rec[i]]):
            z[i]=z[rec[i]]+slope[i]*link_km[i]
    return z


def target(bed, q, rec, order, link_km, coast, spill_m, zone, foreland, supply, blocked, owner, spacing):
    low=(zone==3)&~blocked
    raw=q.reshape(bed.shape)
    frontier=(zone==1)|(zone==2)
    dm=ndi.distance_transform_edt(~frontier)*spacing
    channel=low&(raw>=5.)
    sediment_cut=np.median(supply[channel.ravel()])
    build=(foreland>=.05)&(dm<250000)&(supply.reshape(bed.shape)>=sediment_cut)
    channel_kind=np.where(channel,np.where(build,1,2),0).astype("u1")
    slope=np.clip(1.2*np.maximum(q,.5)**-.28,.03,1.5)
    dcoast=ndi.distance_transform_edt(~coast.reshape(bed.shape))*spacing
    margin=dcoast.ravel()<=50000
    slope[margin]=np.clip(slope[margin],.3,.8)
    base=equilibrium_surface(rec,order,link_km,slope,coast,spill_m).reshape(bed.shape)
    seed=channel&np.isfinite(base)
    d,loc=ndi.distance_transform_edt(~seed,return_indices=True)
    d*=spacing
    node=loc[0]*bed.shape[1]+loc[1]
    kinds=channel_kind.ravel()[node]
    Q=q[node]
    width=np.where(kinds==1,np.clip(400*Q**.35,3000,10000),np.minimum(8000,180*Q**.45))
    area=low&(d<=width)&(owner.reshape(bed.shape)==owner[node])&(kinds>0)
    # The lower envelope is a target for sediment accommodation, not a cut.
    # Where the channel is associated with an elevated river floor, the
    # actual profile remains the lower bound and supports a positive crossfall.
    h=np.maximum(bed,base)
    level=h.ravel()[node]+.0003*d
    goal=np.where(area,np.maximum(bed,level),bed)
    return node,goal,np.where(area,kinds,0).astype("u1"),base,channel_kind,sediment_cut


def deposit(bed, base_bed, initial_loose, loose, rock, mobile, exterior_sediment,
            rec, order, discharge, mesh, ocean, protected, goal, node, kinds, config):
    """TG rate/transport, with fill-only materials and volume-preserving widening."""
    p=config["porosity"]
    volume=mesh.spacing_m**2*(1-p)
    active=(kinds>0)&~protected
    bed_delta=np.maximum(goal-bed,0)
    capacity=np.where(active,np.minimum(2.,bed_delta),0.)
    # Transit is unmodified; R21 leaves the erodible bed intact. Zero
    # erodibility suppresses rock and loose erosion without altering capacity.
    _, _, _, moving, detail, _=shape_round(
        bed,base_bed,initial_loose,loose,rock,mobile+exterior_sediment,
        rec,order,discharge,mesh,ocean,np.zeros_like(ocean),np.zeros(ocean.shape,"i4"),~active,
        dict(porosity=p,erodibility=0.),config,max_deposition_height_m=capacity)
    deposited=detail["deposited_solid_m3"].ravel()
    assert not np.any(detail["eroded_loose_solid_m3"]) and not np.any(detail["eroded_rock_m3"])
    ids=node.ravel()
    storage=np.bincount(ids,weights=deposited,minlength=bed.size)
    weights=capacity.ravel()*volume
    demand=np.bincount(ids,weights=weights,minlength=bed.size)
    assert np.all(storage<=demand+1e-6)
    use=np.divide(storage,demand,out=np.zeros_like(storage),where=demand>0)
    spread=weights*use[ids]
    new_loose=loose+spread
    # Use the same inventory conversion used by world_processes' solid budget.
    from .surface_rivers.metric_bed_update import bed_from_inventory
    result=bed_from_inventory(base_bed.ravel(),initial_loose,new_loose,rock,
                              mesh.spacing_m**2,p).reshape(bed.shape)
    balance=float(mobile.sum()+exterior_sediment.sum()-spread.sum()-moving.sum()
                  -detail["marine_solid_m3"].sum()-detail["external_solid_m3"].sum())
    return result,new_loose,moving,dict(deposited_solid_m3=float(spread.sum()),balance_m3=balance,
                                      exterior_solid_m3=float(exterior_sediment.sum()),
                                      marine_solid_m3=float(detail["marine_solid_m3"].sum()),
                                      exported_solid_m3=float(detail["external_solid_m3"].sum()))

