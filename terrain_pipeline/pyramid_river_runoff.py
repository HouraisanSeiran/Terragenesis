"""Opt-in monthly, bounded-memory adapters for the raster candidate river graph."""
from pathlib import Path
import numpy as np
from .pyramid_runoff_downscale import SmithBarstadParameters, orographic_anomaly_mm_h
from .drainage import accumulate_flow

VERSION='raster-monthly-snow-bucket-boundary-1'
SB_PARAMETERS=SmithBarstadParameters(.003,2000.,.006,240.,420.)


def grouped_orographic_precipitation(bed, precipitation_mm, land, spacing_m, origin_xz_m,
                                    parent_origin_xz_m, parent_spacing_m, wind_x, wind_z, month_hours):
    """Use mature SB FFT and conserve sampled parent-cell precipitation groups.

    Nearest parent sample groups, including clipped boundary groups, conserve
    their own sampled regional P. This does not claim complete parent-cell
    conservative downscale_month equivalence on a clipped native-centre grid.
    Wind is the monthly domain land mean, not a spatial FFT wind field.
    """
    p=np.asarray(precipitation_mm,dtype=float)
    if p.shape!=bed.shape or land.shape!=bed.shape or (p<0).any() or not np.isfinite(p).all():
        raise ValueError('Finite nonnegative precipitation on terrain grid required')
    anomaly=orographic_anomaly_mm_h(bed,spacing_m,wind_u_m_s=float(wind_x),wind_v_m_s=float(wind_z),parameters=SB_PARAMETERS,boundary='reflect',halo_cells=24)
    weight=np.maximum(p+anomaly*month_hours,p*.01)
    weight[~land]=0.
    z=np.floor((origin_xz_m[1]+np.arange(bed.shape[0])*spacing_m-parent_origin_xz_m[1])/parent_spacing_m+.5).astype(int)
    x=np.floor((origin_xz_m[0]+np.arange(bed.shape[1])*spacing_m-parent_origin_xz_m[0])/parent_spacing_m+.5).astype(int)
    groups=((z-z.min())[:,None]*(x.max()-x.min()+1)+(x-x.min())[None,:]).ravel()
    wanted=np.bincount(groups,weights=np.where(land,p,0).ravel())
    support=np.bincount(groups,weights=weight.ravel(),minlength=wanted.size)
    if np.any((wanted>0)&(support<=0)):
        raise ValueError('Positive parent group precipitation lacks support')
    scale=np.divide(wanted,support,out=np.zeros_like(wanted),where=support>0)
    result=weight*scale[groups].reshape(bed.shape)
    after=np.bincount(groups,weights=result.ravel(),minlength=wanted.size)
    return result,dict(wind_x_m_s=float(wind_x),wind_z_m_s=float(wind_z),maximum_group_residual_mm=float(np.max(abs(after-wanted))),total_precip_mm=float(wanted.sum()),method='SB FFT, nearest parent sample group conservation; clipped groups explicit')


def world_boundary_inflow(world_receiver, world_order, world_runoff_mm, world_shape,
                          world_origin_xz_m, world_spacing_m, region_shape, region_origin_xz_m, region_spacing_m,
                          *, world_node_x_m=None, world_node_z_m=None):
    """First true entry into the open regional rectangle; grazing is not entry.

    Clip complete source edges, including crossings whose endpoints are both
    outside. Stop exterior accumulation at each first entering donor edge so
    that a through-flow cannot be counted again on a later reentry. Source
    nodes strictly inside the region have zero local exterior contribution.
    The source projection is declared when original mesh nodes are unavailable.
    """
    rec=np.asarray(world_receiver).ravel().copy()
    nz,nx=world_shape
    z,x=np.indices(world_shape)
    wx=world_origin_xz_m[0]+x.ravel()*world_spacing_m
    wz=world_origin_xz_m[1]+z.ravel()*world_spacing_m
    geometry='saved native sample index projection'
    if world_node_x_m is not None and world_node_z_m is not None:
        wx=np.asarray(world_node_x_m).ravel();wz=np.asarray(world_node_z_m).ravel();geometry='saved source physical mesh coordinates'
        if wx.size!=rec.size or wz.size!=rec.size:raise ValueError('Source world coordinates mismatch')
    x0,z0=region_origin_xz_m
    x1=x0+(region_shape[1]-1)*region_spacing_m
    z1=z0+(region_shape[0]-1)*region_spacing_m
    inside=(wx>x0)&(wx<x1)&(wz>z0)&(wz<z1)
    original=rec.copy()
    ids=np.flatnonzero((original>=0)&~inside)
    targets=original[ids]
    lower=np.zeros(ids.size);upper=np.ones(ids.size);possible=np.ones(ids.size,bool)
    for coordinate,lo,hi in ((wx,x0,x1),(wz,z0,z1)):
        start=coordinate[ids];delta=coordinate[targets]-start
        moving=delta!=0.
        possible&=moving|((start>lo)&(start<hi))
        first=np.divide(lo-start,delta,out=np.full(ids.size,-np.inf),where=moving)
        second=np.divide(hi-start,delta,out=np.full(ids.size,np.inf),where=moving)
        lower=np.maximum(lower,np.minimum(first,second));upper=np.minimum(upper,np.maximum(first,second))
    # A strict positive interior interval excludes touching a corner, ending
    # at a boundary from outside, and travelling along any rectangle edge.
    selected=possible&(upper>lower)
    entry_ids=ids[selected];entry_targets=targets[selected];entry_t=lower[selected]
    rec[inside]=-1
    rec[entry_ids]=-1
    local=np.asarray(world_runoff_mm,dtype=float).ravel().copy()*world_spacing_m**2/1000.
    if local.size!=rec.size or not np.isfinite(local).all() or np.any(local<0):raise ValueError('Finite nonnegative source world runoff required')
    local[inside]=0.
    flow=accumulate_flow(rec,np.asarray(world_order),local)
    boundary=np.zeros(region_shape);crossings=[]
    for i,j,t in zip(entry_ids,entry_targets,entry_t):
        px=wx[i]+t*(wx[j]-wx[i]);pz=wz[i]+t*(wz[j]-wz[i])
        xx=int(np.clip(round((px-x0)/region_spacing_m),0,region_shape[1]-1))
        zz=int(np.clip(round((pz-z0)/region_spacing_m),0,region_shape[0]-1))
        boundary[zz,xx]+=flow[i]
        crossings.append(dict(world_donor=int(i),world_receiver=int(j),regional_cell_zx=[zz,xx],entry_xz_m=[float(px),float(pz)],edge_entry_fraction=float(t),inflow_m3=float(flow[i])))
    total=float(local.sum());first=float(boundary.sum());all_terminals=float(flow[rec<0].sum())
    return boundary,dict(exterior_local_m3=total,first_entry_m3=first,exterior_terminal_without_entry_m3=all_terminals-first,exterior_account_residual_m3=total-all_terminals,source_edge_geometry=geometry,crossings=crossings,semantics='open-rectangle positive interior interval; original receiver topology retained, exterior flow cut at first entering donor edge; grazing excluded; no regional source duplication')


def write_month(path, month, value, shape):
    """Close each monthly mapping to keep resident pages bounded on Windows."""
    path=Path(path)
    mode='r+' if path.exists() else 'w+'
    target=np.lib.format.open_memmap(path,mode=mode,dtype='f8',shape=(12,*shape))
    target[month]=value
    target.flush()
    target._mmap.close()

class MonthlyField:
    """Read a copied month/stripe and close its mmap immediately on Windows."""
    def __init__(self,path):
        self.path=Path(path)
    def __getitem__(self,selection):
        source=np.load(self.path,mmap_mode='r')
        try:
            return np.array(source[selection],copy=True)
        finally:
            source._mmap.close()
    def annual(self,shape):
        total=np.zeros(shape)
        for month in range(12):total+=self[month]
        return total
