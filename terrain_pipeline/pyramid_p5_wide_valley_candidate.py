"""Optional P5 shaping on a fixed physical receiver graph."""
from __future__ import annotations

from numba import njit
import numpy as np
from scipy import ndimage as ndi


def _smooth(t):
    t=np.clip(t,0,1)
    return t*t*(3-2*t)


@njit
def _target(bed, rec, order, channel, cap, gravel, length, fan):
    result=bed.copy()
    for i in order:
        if not channel[i]:
            continue
        j=rec[i]
        base=result[j]+gravel[i]*length[i]/1000 if j>=0 else bed[i]
        if fan[i]>0:
            base=max(base, bed[i]+fan[i])
        result[i]=max(bed[i],min(bed[i]+cap[i],base))
    return result


@njit
def _branches(rec,order,upstream,main):
    labels=np.full(rec.size,-1,dtype=np.int32)
    # Walk from sources: main stems follow the highest-area upstream edge.
    for k in range(order.size-1,-1,-1):
        n=order[k]
        previous=upstream[n]
        if main[n]:
            labels[n]=labels[previous] if previous>=0 and main[previous] else n
    # All tributaries inherit the first mapped main stem they enter.
    for n in order:
        if not main[n] and rec[n]>=0:
            labels[n]=labels[rec[n]]
    return labels


def _edge_distance(labels, spacing):
    border=np.zeros(labels.shape,bool)
    x=labels[:,:-1]!=labels[:,1:]
    z=labels[:-1]!=labels[1:]
    border[:,:-1]|=x
    border[:,1:]|=x
    border[:-1]|=z
    border[1:]|=z
    return ndi.distance_transform_edt(~border)*spacing


def _fan_cones(bed, rec, owner, regions, q, cap, movable, spacing):
    fan=np.zeros_like(bed)
    apex=np.zeros(bed.size)
    rows,cols=bed.shape
    down=np.maximum(rec,0)
    mouths=np.flatnonzero((rec>=0)&movable.ravel()&(regions.ravel()==1)&
                          (regions.ravel()[down]==3)&(q>=10)&(cap>0))
    for n in mouths:
        r,c=divmod(n,cols)
        nr,nc=divmod(rec[n],cols)
        rise=min(90.,cap[n])
        apex[n]=rise
        radius=rise/4*1000.
        ncell=int(np.ceil(radius/spacing))
        rr,cc=np.ogrid[max(0,r-ncell):min(rows,r+ncell+1),max(0,c-ncell):min(cols,c+ncell+1)]
        dy,dx=(rr-r)*spacing,(cc-c)*spacing
        off=np.hypot(dy,dx)
        cos=((nc-c)*dx+(nr-r)*dy)/np.maximum(np.hypot(nr-r,nc-c)*off,1)
        sl=np.s_[rr.min():rr.max()+1,cc.min():cc.max()+1]
        wedge=_smooth((cos-2**-.5)/(1-2**-.5))
        include=(regions[sl]==3)&movable[sl]&(owner[sl]==owner[r,c])
        share=np.maximum(0.,np.minimum(rise-off*.004,bed[r,c]+rise-off*.004-bed[sl]))
        np.maximum(fan[sl],np.where(include,share*wedge,0),out=fan[sl])
    return fan,apex,len(mouths)


def shape_valley(bed, rec, order, area, q, edge_length, regions, land, fixed, terminal, upstream,
                 spacing):
    """Lay bounded alluvial floors and valley-wall cuts, excluding catchment divides."""
    source=np.asarray(bed,dtype="f8")
    shape=source.shape
    mov=land&~fixed
    major=area>=300e6
    channel=major&mov.ravel()&np.isin(regions.ravel(),(1,2))
    span=np.clip(np.log(np.maximum(area,300e6)/300e6)/np.log(1e10/300e6),0,1)
    cap=np.where(major,20+120*_smooth(span),0.)
    width=np.minimum(5000.,120*np.maximum(q,0.)**.48)
    gravel=np.clip(12*np.maximum(q,1e-30)**-.35,.8,10.)
    term=terminal.reshape(shape)
    fan,apex,mouths = _fan_cones(source,rec,term,regions,q,np.where(channel,cap,0),mov,spacing)
    elevations=_target(source.ravel(),rec,order,channel,cap,gravel,edge_length,apex)
    branch=_branches(rec,order,upstream,channel).reshape(shape)
    distance,at=ndi.distance_transform_edt(~channel.reshape(shape),return_indices=True)
    distance*=spacing
    index=at[0].astype(np.int32)*shape[1]+at[1]
    same=(term==term.ravel()[index])&(branch==branch.ravel()[index])&(branch>=0)
    allowed=same&mov&np.isin(regions,(1,2))
    fade=_smooth(_edge_distance(branch,spacing)/2880.)
    fade=np.where(channel.reshape(shape),1.,fade)
    center=elevations[index]
    W=width[index]
    floor=center+.0003*distance
    floor_raise=np.minimum(np.maximum(floor-source,0),cap[index])
    floor_effect=np.where(allowed&(distance<=W),floor_raise*fade*_smooth((W-distance)/spacing),0.)
    th=channel.reshape(shape)
    floor_effect[th]=elevations[channel]-source[th]
    shape_h=source+np.maximum(fan,floor_effect)
    x=np.maximum(distance-W,0.)
    slope=np.tan(np.deg2rad(np.where(regions==2,1.4,4.5)))
    wall=center+.0003*W+slope*x+2e-6*x*x
    transition=allowed&(distance>W)&(x<6000)&~th
    # Wall is locked to the target floor at the toe and fades outwards.
    factor=_smooth((6000-x)/3000)*fade
    cut=np.where(transition,np.maximum(0.,shape_h-wall)*factor,0.)
    shape_h-=cut
    # Two restricted curvature passes; no neighbor from another owner can
    # lower this cell, and lowering stays inside the original allowed band.
    same_up=(branch[1:]==branch[:-1])&(term[1:]==term[:-1])
    same_left=(branch[:,1:]==branch[:,:-1])&(term[:,1:]==term[:,:-1])
    smooth_ok=(cut>0)&transition
    for _ in range(2):
        summed=np.zeros(shape)
        n=np.zeros(shape,np.int8)
        for tar,neighbor,eq in ((np.s_[1:,:],np.s_[:-1,:],same_up),(np.s_[:-1,:],np.s_[1:,:],same_up),
                                (np.s_[:,1:],np.s_[:,:-1],same_left),(np.s_[:,:-1],np.s_[:,1:],same_left)):
            summed[tar]+=np.where(eq,shape_h[neighbor],0)
            n[tar]+=eq
        avg=np.divide(summed,n,out=shape_h.copy(),where=n>0)
        shape_h[smooth_ok]=np.minimum((source+np.maximum(fan,floor_effect))[smooth_ok],
              (.5*shape_h+.5*avg)[smooth_ok])
    shape_h[th]=elevations[channel]
    shape_h[~mov]=source[~mov]
    bound=np.maximum(np.where(allowed&(distance<=W),cap[index],0),fan)
    bound[th]=cap[channel]
    return shape_h,dict(channel_cells=int(channel.sum()),fan_mouths=mouths,
       fan_cells=int((fan>0).sum()),floor_filled_cells=int((floor_effect>0).sum()),
       wall_lowered_cells=int((cut>0).sum()),locked_channel_changed_in_wall=0,
       fan=fan.astype("f4"),stage_bound_m=bound.ravel(),allowed_cut=transition.ravel())

