"""Opt-in Q-based equilibrium lowland profiles and bounded floodplain fans."""
from dataclasses import dataclass
import numpy as np
from numba import njit
from scipy.ndimage import distance_transform_edt

VERSION='q-equilibrium-lowland-r13'
@dataclass(frozen=True)
class EquilibriumPlainParameters:
    slope_min_m_per_km: float=.02
    slope_max_m_per_km: float=2.
    slope_at_q1_m_per_km: float=2.
    slope_q_exponent: float=-.3
    floodplain_half_width_coefficient_m: float=100.
    floodplain_max_half_width_m: float=10000.
    fan_radius_coefficient_m: float=500.
    fan_max_radius_m: float=15000.
    fan_slope: float=.02
    channel_q_m3_s: float=5.

@njit(cache=True)
def _profile(bed,land,low,lake,receiver,order,q,x,z,slopes):
    distance=np.full(bed.size,np.nan)
    equilibrium=np.full(bed.size,np.nan)
    for i in order:
        target=receiver[i]
        if not land[i]:distance[i]=0.;equilibrium[i]=0.;continue
        if target<0 or lake[i] or not low[i]:continue
        length=np.hypot(x[i]-x[target],z[i]-z[target])
        if np.isfinite(distance[target]):
            distance[i]=distance[target]+length
            equilibrium[i]=equilibrium[target]+slopes[i]*length/1000
    return distance,equilibrium

@njit(cache=True)
def _clip(original,proposal,allowed,receiver,order,deposition):
    output=original.copy()
    caps=np.full(original.size,np.inf)
    if deposition:
        for i in range(original.size):
            if not allowed[i]:caps[i]=original[i]
        for i in order[::-1]:
            target=receiver[i]
            if target>=0:caps[target]=min(caps[target],caps[i])
    for i in order:
        if not allowed[i]:continue
        target=receiver[i]
        floor=output[target] if target>=0 else -np.inf
        if deposition:output[i]=max(original[i],min(max(proposal[i],floor),caps[i]))
        else:output[i]=min(original[i],max(proposal[i],floor))
    return output


def equilibrium_plain(bed_m,land,lowland,lake_mask,receiver,order,discharge,mesh,*,mode,parameters=None,routing_bed_m=None):
    p=parameters or EquilibriumPlainParameters()
    if mode not in ('deposition','incision'):raise ValueError('Unknown equilibrium plain mode')
    bed=np.asarray(bed_m)
    if bed.dtype not in (np.dtype('float32'),np.dtype('float64')):raise ValueError('Floating source required')
    land=np.asarray(land,bool);low=np.asarray(lowland,bool);lake=np.asarray(lake_mask,bool)
    q=np.asarray(discharge,float);r=np.asarray(receiver).ravel();order=np.asarray(order)
    if q.shape!=bed.shape or not np.isfinite(q).all() or np.any(q<0) or not np.isfinite(bed).all():raise ValueError('Finite bed and actual nonnegative Q required')
    if not .01<=p.fan_slope<=.05:raise ValueError('Fan slope outside1–5 percent')
    hydraulic=bed.copy() if routing_bed_m is None else np.asarray(routing_bed_m,dtype=bed.dtype).copy()
    slopes=np.clip(p.slope_at_q1_m_per_km*np.maximum(q,1.)**p.slope_q_exponent,p.slope_min_m_per_km,p.slope_max_m_per_km)
    distance,equilibrium=_profile(hydraulic.ravel(),land.ravel(),low.ravel(),lake.ravel(),r,order,q.ravel(),mesh.node_x_m,mesh.node_z_m,slopes.ravel())
    equilibrium=equilibrium.reshape(bed.shape)
    boundary=np.zeros(bed.shape,bool);boundary[[0,-1],:]=True;boundary[:,[0,-1]]=True
    protected=~land|~low|lake|boundary
    channels=land&low&~lake&(q>=p.channel_q_m3_s)&np.isfinite(equilibrium)
    proposal=hydraulic.copy();corridor=np.zeros(bed.shape,bool)
    if channels.any():
        dist,near=distance_transform_edt(~channels,sampling=mesh.spacing_m,return_indices=True);near=tuple(near)
        width=np.minimum(p.floodplain_max_half_width_m,p.floodplain_half_width_coefficient_m*np.sqrt(q[near]))
        active=(dist<=width)&~protected
        target=equilibrium[near]+p.slope_min_m_per_km*dist/1000
        proposal[active]=np.maximum(proposal[active],target[active]) if mode=='deposition' else np.minimum(proposal[active],target[active])
        corridor|=active
    # Mountain-to-lowland receiver entries define fan apex locations.
    exits=np.zeros(bed.size,bool)
    for i in np.flatnonzero(land.ravel()&~low.ravel()&(r>=0)):
        target=r[i]
        if low.ravel()[target] and not lake.ravel()[target] and q.ravel()[target]>=p.channel_q_m3_s:exits[target]=True
    if exits.any() and mode=='deposition':
        dist,near=distance_transform_edt(~exits.reshape(bed.shape),sampling=mesh.spacing_m,return_indices=True);near=tuple(near)
        radius=np.minimum(p.fan_max_radius_m,p.fan_radius_coefficient_m*np.sqrt(q[near]))
        fan=hydraulic[near]-p.fan_slope*dist
        active=(dist<=radius)&~protected
        proposal[active]=np.maximum(proposal[active],fan[active]);corridor|=active
    output=_clip(hydraulic.ravel(),proposal.ravel(),corridor.ravel(),r,order,mode=='deposition').reshape(bed.shape)
    final_hydraulic=output.copy();output[lake]=bed[lake]
    donors=np.flatnonzero((r>=0)&land.ravel()&~lake.ravel())
    initial_drop=hydraulic.ravel()[donors]-hydraulic.ravel()[r[donors]]
    drops=final_hydraulic.ravel()[donors]-final_hydraulic.ravel()[r[donors]]
    delta=output.astype(float)-bed.astype(float)
    return dict(bed=output,equilibrium_m=equilibrium,distance_to_sea_m=distance.reshape(bed.shape),mask=corridor,report=dict(version=VERSION,mode=mode,maximum_raise_m=float(delta.max(initial=0)),maximum_cut_m=float((-delta).max(initial=0)),raised_cells=int((delta>0).sum()),cut_cells=int((delta<0).sum()),lake_unchanged=bool(np.array_equal(output[lake],bed[lake])),protected_changed_cells=int(np.sum((output!=bed)&protected)),uphill_edges=int((drops<0).sum()),source_uphill_edges=int((initial_drop<0).sum()),flat_edges=int((drops==0).sum()),new_flat_edges=int(((drops==0)&(initial_drop>0)).sum()),unconnected_lowland_cells=int(np.sum(low&land&~lake&~np.isfinite(equilibrium))),channel_cells=int(channels.sum()),fan_apex_cells=int(exits.sum()),solid_mass_conserving=False))
