"""Explicit finite anticline geometry in a frozen front frame."""
from __future__ import annotations

import hashlib
from functools import lru_cache

import numpy as np
from scipy.special import ndtri
from scipy.spatial import cKDTree


@lru_cache(maxsize=16384)
def _random(seed, ix, iz, purpose):
    digest = hashlib.sha256(f"{seed}|B3b|{ix}|{iz}|{purpose}".encode()).digest()
    return (int.from_bytes(digest[:8], "little") >> 11) / 2**53


def anticlines(front, origin, spacing, shape, *, seed):
    """Return globally keyed axes; priority exclusion uses the two local ellipses."""
    tree = cKDTree(front)
    arc = np.r_[0., np.cumsum(np.linalg.norm(np.diff(front, axis=0), axis=1))]
    def at(s):
        return np.stack([np.interp(s, arc, front[:, i]) for i in (0, 1)], axis=-1)
    tangent = at(arc+3000)-at(arc-3000)
    tangent /= np.maximum(np.linalg.norm(tangent, axis=1)[:, None], 1e-9)
    origin = np.asarray(origin)
    end = origin + np.asarray(shape[::-1])*spacing
    lo = np.floor((origin-140000)/8000).astype(int)
    hi = np.ceil((end+140000)/8000).astype(int)
    ids = [(x,z) for z in range(lo[1],hi[1]+1) for x in range(lo[0],hi[0]+1)]
    points = np.array([[(x+_random(seed,x,z,0))*8000, (z+_random(seed,x,z,1))*8000] for x,z in ids])
    dp, index = tree.query(points)
    directions = tangent[index]
    neighbors = cKDTree(points).query_ball_tree(cKDTree(points),25000.)
    priorities = [_random(seed,x,z,2) for x,z in ids]
    result = []
    for i,(ix,iz) in enumerate(ids):
        center = points[i]
        if dp[i]>85000 or not np.all((center>=origin-100000)&(center<=end+100000)):
            continue
        exclude = False
        for j in neighbors[i]:
            if priorities[j]<=priorities[i]:
                continue
            shift = points[j]-center
            for t in (directions[i], directions[j]):
                if (np.dot(t,shift)/25000)**2+((t[0]*shift[1]-t[1]*shift[0])/12000)**2<1:
                    exclude = True
                    break
            if exclude:
                break
        if exclude:
            continue
        u = np.clip(_random(seed,ix,iz,3),1e-9,1-1e-9)
        length = np.clip(50000*np.exp(.57*ndtri(u)),15000.,150000.)
        width = float(np.clip(length/16,3000.,8000.))
        angle = np.deg2rad(7.5*(1 if _random(seed,ix,iz,4)>.5 else -1))
        rot = np.array([[np.cos(angle),-np.sin(angle)],[np.sin(angle),np.cos(angle)]])
        def velocity(pos):
            return rot @ tangent[tree.query(pos)[1]]
        halves = []
        steps = int(np.ceil(length/3000))
        for direction in (-1,1):
            point = center.copy()
            track = [point]
            step = direction*(length/2)/steps
            for _ in range(steps):
                point = point+step*velocity(point+.5*step*velocity(point))
                track.append(point)
            halves.append(track)
        axis = np.asarray(halves[0][:0:-1]+halves[1])
        result.append(dict(id=f"{ix}:{iz}",center=center,axis=axis,length=float(length),width=width,
                           along=float(arc[index[i]]),tangent=directions[i]))
    return result


def profile_field(axes, origin, spacing, support, signed_distance, slip, faults):
    """Raster profiles by maximum; the fixed cross faults offset contour coordinates."""
    origin=np.asarray(origin)
    yy,xx=np.indices(support.shape,dtype="f8")
    xx=xx*spacing+origin[0]
    yy=yy*spacing+origin[1]
    dy,dx=np.gradient(signed_distance,spacing)
    norm=np.maximum(np.hypot(dx,dy),1e-6)
    xx=xx+slip*dx/norm
    yy=yy+slip*dy/norm
    surface=np.zeros(support.shape,dtype="f4")
    object_id=np.zeros(support.shape,dtype="i4")
    for i,obj in enumerate(axes,1):
        axis=obj["axis"]
        width=obj["width"]
        for j,(a,b) in enumerate(zip(axis[:-1],axis[1:])):
            lo=np.floor((np.minimum(a,b)-width-8000-origin)/spacing).astype(int)
            hi=np.ceil((np.maximum(a,b)+width+8000-origin)/spacing).astype(int)
            s=np.s_[max(0,lo[1]):min(support.shape[0],hi[1]+1),
                     max(0,lo[0]):min(support.shape[1],hi[0]+1)]
            delta=b-a
            x,z=xx[s]-a[0],yy[s]-a[1]
            projection=(x*delta[0]+z*delta[1])/np.dot(delta,delta)
            bounded=np.clip(projection,0,1)
            phase=np.sin(np.pi*(j+bounded)/(len(axis)-1))
            local_width=width*np.maximum(phase,0.)**.6
            d=np.hypot(x-bounded*delta[0],z-bounded*delta[1])
            q=np.divide(d,local_width,out=np.full_like(d,2.),where=local_width>1e-6)
            value=np.maximum(0,1-q*q)**2*np.maximum(phase,0.)**.7*(1-faults[s])
            value=np.where(support[s]>0,value,0)
            changed=value>surface[s]
            surface[s][changed]=value[changed]
            object_id[s][changed]=i
    return surface,object_id

