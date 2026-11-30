"""Opt-in raster river graph: intrinsic tie keys, metric flats, MFD discharge.

Arrays use [z,x], with +z following increasing row. Input bed is immutable.
Only actual depressions are filled on a separate routing surface; report this
before accepting that surface as terrain. No default pipeline imports this file.
"""
from dataclasses import dataclass
import heapq
import numpy as np
from numba import njit

VERSION = 'raster-intrinsic-flats-mfd-1'
PARAMETERS = dict(world_seed=20260903, mfd_exponent=1.1, min_area_m2=1e7,
                  min_discharge_m3_s=5., width_coefficient=5.3,
                  depth_coefficient=.38, valley_width_factor=7.)


@njit(cache=True)
def _mix(value):
    value = (value ^ (value >> np.uint64(30))) * np.uint64(0xbf58476d1ce4e5b9)
    value = (value ^ (value >> np.uint64(27))) * np.uint64(0x94d049bb133111eb)
    return value ^ (value >> np.uint64(31))


@njit(cache=True)
def _route(bed, outlets, key):
    nz,nx=bed.shape
    n=bed.size
    raw=bed.ravel()
    filled=np.full(n,np.inf)
    distance=np.full(n,np.inf)
    done=np.zeros(n,np.bool_)
    order=np.empty(n,np.int32)
    heap=[(np.inf,np.inf,np.uint64(0),-1)]
    heap.pop()
    for i in range(n):
        if outlets.ravel()[i]:
            filled[i]=raw[i]
            distance[i]=0.
            heapq.heappush(heap,(raw[i],0.,key[i],i))
    count=0
    while heap:
        level,dist,_,i=heapq.heappop(heap)
        if done[i] or level!=filled[i] or dist!=distance[i]:
            continue
        done[i]=True
        order[count]=i
        count+=1
        z,x=divmod(i,nx)
        for dz in range(-1,2):
            for dx in range(-1,2):
                zz,xx=z+dz,x+dx
                if (dz==0 and dx==0) or zz<0 or xx<0 or zz>=nz or xx>=nx:
                    continue
                j=zz*nx+xx
                if done[j]:
                    continue
                h=max(level,raw[j])
                d=dist+np.hypot(dx,dz) if h==level else 0.
                if h<filled[j] or (h==filled[j] and d<distance[j]):
                    filled[j]=h
                    distance[j]=d
                    heapq.heappush(heap,(h,d,key[j],j))
    receiver=np.full(n,-1,np.int32)
    for i in range(n):
        if outlets.ravel()[i]:
            continue
        z,x=divmod(i,nx)
        best=-np.inf
        bestkey=np.uint64(0)
        bestfallback=np.uint64(0)
        for dz in range(-1,2):
            for dx in range(-1,2):
                zz,xx=z+dz,x+dx
                if (dz==0 and dx==0) or zz<0 or xx<0 or zz>=nz or xx>=nx:
                    continue
                j=zz*nx+xx
                slope=(filled[i]-filled[j])/np.hypot(dx,dz)
                if slope<0 or (slope==0 and distance[j]>=distance[i]):
                    continue
                score=slope if slope>0 else -1.+(distance[i]-distance[j])/(10.*np.hypot(dx,dz))
                # intrinsic target key rotates with terrain; only exact symmetric
                # degeneracies use a coordinate hash, never neighbor iteration order.
                tie=_mix(key[j])
                fallback=_mix(np.uint64(j)^np.uint64(20260903))
                if score>best or (score==best and (tie>bestkey or (tie==bestkey and fallback>bestfallback))):
                    best,bestkey,bestfallback=score,tie,fallback
                    receiver[i]=j
    return filled,distance,receiver,order[:count]


@njit(cache=True)
def _mfd(filled,distance,receiver,order,local,shape,exponent):
    nz,nx=shape
    flow=local.copy()
    for p in range(order.size-1,-1,-1):
        i=order[p]
        if receiver[i]<0:
            continue
        z,x=divmod(i,nx)
        total=0.
        for dz in range(-1,2):
            for dx in range(-1,2):
                zz,xx=z+dz,x+dx
                if (dz==0 and dx==0) or zz<0 or xx<0 or zz>=nz or xx>=nx:
                    continue
                j=zz*nx+xx
                slope=(filled[i]-filled[j])/np.hypot(dx,dz)
                if slope>0:
                    total+=slope**exponent
        if total==0:
            flow[receiver[i]]+=flow[i]
        else:
            for dz in range(-1,2):
                for dx in range(-1,2):
                    zz,xx=z+dz,x+dx
                    if (dz==0 and dx==0) or zz<0 or xx<0 or zz>=nz or xx>=nx:
                        continue
                    j=zz*nx+xx
                    slope=(filled[i]-filled[j])/np.hypot(dx,dz)
                    if slope>0:
                        flow[j]+=flow[i]*slope**exponent/total
    return flow


@dataclass(frozen=True)
class RiverGraph:
    shape: tuple
    spacing_m: float
    receiver: np.ndarray
    order: np.ndarray
    routing_bed_m: np.ndarray
    flat_distance_cells: np.ndarray
    area_m2: np.ndarray
    mfd_area_m2: np.ndarray
    outlets: np.ndarray
    report: dict
    mesh: object | None = None


def build_river_graph(bed_m, spacing_m, *, outlet_mask=None, land_mask=None):
    from scipy.ndimage import convolve
    from .drainage import accumulate_flow
    bed=np.ascontiguousarray(bed_m,dtype=np.float64)
    if bed.ndim!=2 or min(bed.shape)<3 or not np.isfinite(bed).all() or not np.isfinite(spacing_m) or spacing_m<=0:
        raise ValueError('Finite 2D bed >=3x3 and positive metric spacing required')
    land=np.ones(bed.shape,bool) if land_mask is None else np.asarray(land_mask,bool)
    if land.shape!=bed.shape:
        raise ValueError('Land mask shape mismatch')
    outlets=np.zeros(bed.shape,bool) if outlet_mask is None else np.array(outlet_mask,bool,copy=True)
    if outlets.shape!=bed.shape:
        raise ValueError('Outlet mask shape mismatch')
    if outlet_mask is None:
        outlets[[0,-1],:]=True
        outlets[:,[0,-1]]=True
        outlets|=~land
    if not outlets.any():
        raise ValueError('At least one explicit outlet required')
    # Integer invariant neighborhood sum avoids float reduction order depending
    # on rotation. The 1 mm quantization is only a tie key, never bed geometry.
    quant=np.rint(bed*1000).astype(np.int64)
    near=convolve(quant,np.ones((3,3),np.int64),mode='nearest')
    key=quant.ravel().view(np.uint64)^near.ravel().view(np.uint64)*np.uint64(0x9e3779b97f4a7c15)
    filled,distance,rec,order=_route(bed,outlets,key)
    local=land.ravel().astype(float)*spacing_m**2
    area=accumulate_flow(rec,order,local)
    mfd=_mfd(filled,distance,rec,order,local,bed.shape,PARAMETERS['mfd_exponent'])
    ids=np.flatnonzero(rec>=0)
    delta=filled-bed.ravel()
    report=dict(version=VERSION,filled_cells=int((delta>0).sum()),max_fill_m=float(delta.max()),
                fill_volume_m3=float(delta.sum()*spacing_m**2),
                raw_uphill_edges=int((bed.ravel()[ids]<bed.ravel()[rec[ids]]).sum()),
                routing_uphill_edges=int((filled[ids]<filled[rec[ids]]).sum()),
                unresolved_nonoutlets=int(((rec<0)&~outlets.ravel()).sum()),
                local_area_m2=float(local.sum()),single_outlet_area_m2=float(area[rec<0].sum()),
                mfd_outlet_area_m2=float(mfd[rec<0].sum()))
    return RiverGraph(bed.shape,float(spacing_m),rec,order,filled.reshape(bed.shape),distance.reshape(bed.shape),area.reshape(bed.shape),mfd.reshape(bed.shape),outlets,report)


def accumulate_discharge(graph, runoff_m3_s, *, multiple_flow=True):
    """Route explicit local runoff, preserving leading monthly dimension.

    No synthetic climate or runoff coefficient is inserted. Main line uses
    SFD area while discharge can use MFD; both are exported with clear names.
    """
    from .drainage import accumulate_flow
    local=np.asarray(runoff_m3_s,dtype=float)
    if local.shape[-2:]!=graph.shape or not np.isfinite(local).all() or (local<0).any():
        raise ValueError('Nonnegative finite local runoff on graph grid required')
    result=np.empty_like(local)
    for source,target in zip(local.reshape((-1,np.prod(graph.shape))),result.reshape((-1,np.prod(graph.shape)))):
        if multiple_flow and getattr(graph,'mesh',None) is not None:
            mesh=graph.mesh
            target[:]=_metric_mfd(graph.routing_bed_m.ravel(),graph.outlets.ravel(),graph.order,source,mesh.indptr,mesh.indices,mesh.node_x_m,mesh.node_z_m,PARAMETERS['mfd_exponent'],graph.flat_distance_cells.ravel())
        elif multiple_flow:
            target[:]=_mfd(graph.routing_bed_m.ravel(),graph.flat_distance_cells.ravel(),graph.receiver,graph.order,source,graph.shape,PARAMETERS['mfd_exponent'])
        else:
            target[:]=accumulate_flow(graph.receiver,graph.order,source)
    return result


def river_edges(graph, *, origin_xz_m=(0.,0.), discharge_m3_s=None, min_area_m2=1e7):
    """Exact valley-cell edge export, [x,z]; no transpose or smoothing escape.

    Smoothing/curvature is intentionally deferred to a valley-constrained
    geometry stage; these endpoints preserve topology and junctions exactly.
    """
    rec=graph.receiver
    keep=(rec>=0)&(graph.area_m2.ravel()>=min_area_m2)
    if discharge_m3_s is not None:
        keep&=np.asarray(discharge_m3_s).ravel()>=PARAMETERS['min_discharge_m3_s']
    ids=np.flatnonzero(keep)
    ends=np.stack((ids,rec[ids]),axis=1)
    if getattr(graph,'mesh',None) is not None:
        return ids,np.stack((graph.mesh.node_x_m[ends],graph.mesh.node_z_m[ends]),axis=-1)
    z,x=np.divmod(ends,graph.shape[1])
    return ids,np.stack((origin_xz_m[0]+x*graph.spacing_m,origin_xz_m[1]+z*graph.spacing_m),axis=-1)


def direction_histogram(graph, *, bins=16, min_area_m2=1e7, land_mask=None):
    ids,edges=river_edges(graph,min_area_m2=min_area_m2)
    if land_mask is not None:
        edges=edges[np.asarray(land_mask).ravel()[ids]]
    vectors=edges[:,1]-edges[:,0]
    length=np.linalg.norm(vectors,axis=1)
    angle=np.mod(np.arctan2(vectors[:,1],vectors[:,0])+np.pi/bins,2*np.pi)
    hist=np.histogram(angle,bins=bins,range=(0,2*np.pi),weights=length)[0]
    return hist/hist.sum() if hist.sum() else hist

@njit(cache=True)
def _longest_path(receiver,order,cols,spacing):
    length=np.zeros(receiver.size)
    boundary=np.zeros(receiver.size,np.bool_)
    rows=receiver.size//cols
    for i in range(receiver.size):
        z,x=divmod(i,cols)
        boundary[i]=z==0 or x==0 or z==rows-1 or x==cols-1
    for p in range(order.size-1,-1,-1):
        i=order[p];j=receiver[i]
        if j>=0:
            step=np.hypot(i%cols-j%cols,i//cols-j//cols)*spacing
            length[j]=max(length[j],length[i]+step)
            boundary[j]|=boundary[i]
    return length,boundary


def hack_diagnostic(graph):
    """Bin complete subcatchments; boundary contaminated samples are excluded."""
    if getattr(graph,'mesh',None) is not None:
        length,censored=_metric_longest(graph.receiver,graph.order,graph.mesh.node_x_m,graph.mesh.node_z_m,graph.shape)
    else:
        length,censored=_longest_path(graph.receiver,graph.order,graph.shape[1],graph.spacing_m)
    area=graph.area_m2.ravel()
    use=(area>=32*graph.spacing_m**2)&(length>0)&~censored
    points=[]
    for power in range(24):
        chosen=use&(area>=32*graph.spacing_m**2*2**power)&(area<32*graph.spacing_m**2*2**(power+1))
        if chosen.sum()>=8:
            points.append((float(np.mean(np.log(area[chosen]/1e6))),float(np.mean(np.log(length[chosen]/1000))),int(chosen.sum())))
    exponent=float(np.polyfit(np.array(points)[:,0],np.array(points)[:,1],1)[0]) if len(points)>=3 else None
    return dict(exponent=exponent,target_rough_range=[.5,.65],complete_samples=int(use.sum()),log_area_log_length_bins=points,method='longest upstream SFD path versus SFD area; geometric bins; boundary catchments excluded')


def monthly_channel_water(graph, monthly_local_runoff_m3_s, *, multiple_flow=True):
    """Annual section and seasonal class using existing candidate conventions.

    Pass climate-derived per-cell runoff in m3/s; external boundary flow must
    already be included by the caller. Lake storage and transmission loss need
    their explicit P5 solvers and are not represented by this accumulation.
    """
    from .world_climate_hydrology import MONTH_DAYS
    runoff=np.asarray(monthly_local_runoff_m3_s)
    if runoff.shape!=(12,*graph.shape):
        raise ValueError('Exactly 12 calendar months on the graph grid required')
    q=accumulate_discharge(graph,runoff,multiple_flow=multiple_flow)
    mean=np.average(q,axis=0,weights=MONTH_DAYS)
    ratio=np.divide(q.min(axis=0),mean,out=np.zeros(graph.shape),where=mean>0)
    active=(mean>=PARAMETERS['min_discharge_m3_s'])&~graph.outlets
    width=np.where(active,PARAMETERS['width_coefficient']*np.sqrt(mean),0.)
    depth=np.where(active,PARAMETERS['depth_coefficient']*mean**.4,0.)
    return dict(monthly_q_m3_s=q,mean_q_m3_s=mean,low_month_ratio=ratio,
                channel_class=np.where(active,np.where(ratio>=.1,1,2),0).astype('u1'),
                width_m=width,depth_m=depth,valley_width_m=PARAMETERS['valley_width_factor']*width,
                metadata=dict(version=VERSION,parameters=PARAMETERS,multiple_flow=multiple_flow,
                              lake_storage=False,transmission_loss=False,external_flow='caller supplied'))

@njit(cache=True)
def _metric_receivers(bed,outlets,indptr,indices,x,z):
    rec=np.full(bed.size,-1,np.int32)
    for i in range(bed.size):
        if outlets[i]:continue
        best=0.;bestkey=np.uint64(0);bestfallback=np.uint64(0)
        for edge in range(indptr[i],indptr[i+1]):
            j=indices[edge]
            slope=(bed[i]-bed[j])/np.hypot(x[i]-x[j],z[i]-z[j])
            # A strict physical drop is mandatory; no flood-rank surrogate.
            fingerprint=np.uint64(int(abs(bed[j])*1000.))
            for k in range(indptr[j],indptr[j+1]):
                fingerprint+=_mix(np.uint64(int(abs(bed[indices[k]])*1000.)))
            tie=_mix(fingerprint^np.uint64(20260903))
            fallback=_mix(np.uint64(j)^np.uint64(20260903))
            if slope>best or (slope==best and slope>0 and (tie>bestkey or (tie==bestkey and fallback>bestfallback))):
                best,bestkey,bestfallback=slope,tie,fallback;rec[i]=j
    return rec


@njit(cache=True)
def _metric_mfd(bed,outlets,order,local,indptr,indices,x,z,exponent,flat_distance=None):
    flow=local.copy()
    for p in range(order.size-1,-1,-1):
        i=order[p]
        if outlets[i]:continue
        total=0.
        for e in range(indptr[i],indptr[i+1]):
            j=indices[e];s=(bed[i]-bed[j])/np.hypot(x[i]-x[j],z[i]-z[j])
            if s>0:total+=s**exponent
        if total>0:
            for e in range(indptr[i],indptr[i+1]):
                j=indices[e];s=(bed[i]-bed[j])/np.hypot(x[i]-x[j],z[i]-z[j])
                if s>0:flow[j]+=flow[i]*s**exponent/total
        elif flat_distance is not None:
            flat_total=0.
            for e in range(indptr[i],indptr[i+1]):
                j=indices[e]
                if bed[j]==bed[i] and flat_distance[j]<flat_distance[i]:flat_total+=((flat_distance[i]-flat_distance[j])/np.hypot(x[i]-x[j],z[i]-z[j]))**exponent
            if flat_total>0:
                for e in range(indptr[i],indptr[i+1]):
                    j=indices[e]
                    if bed[j]==bed[i] and flat_distance[j]<flat_distance[i]:flow[j]+=flow[i]*((flat_distance[i]-flat_distance[j])/np.hypot(x[i]-x[j],z[i]-z[j]))**exponent/flat_total
    return flow


def build_metric_river_graph(bed_m,spacing_m,mesh,*,land_mask=None,outlet_mask=None):
    """Reroute every physical mesh edge, never reuse historical receivers.

    This candidate requires downhill paths or equal-height connected paths to
    a lower neighbor or legal terminal; closed flat basins reject without filling.
    The original mesh is part of the bed's geometric contract, not a tunable
    river direction. Rotate nodes and bed together for metric rotation tests.
    """
    from .drainage import accumulate_flow
    bed=np.asarray(bed_m,dtype=float)
    if bed.ndim!=2 or not np.isfinite(bed).all() or spacing_m<=0:raise ValueError('Finite metric bed required')
    land=np.ones(bed.shape,bool) if land_mask is None else np.asarray(land_mask,bool)
    outlets=np.zeros(bed.shape,bool) if outlet_mask is None else np.array(outlet_mask,bool)
    if outlet_mask is None:outlets[[0,-1],:]=True;outlets[:,[0,-1]]=True;outlets|=~land
    x,z=np.asarray(mesh.node_x_m),np.asarray(mesh.node_z_m)
    if x.size!=bed.size or z.size!=bed.size:raise ValueError('Metric mesh and bed mismatch')
    rec=_metric_receivers(bed.ravel(),outlets.ravel(),mesh.indptr,mesh.indices,x,z)
    flat_candidates=int(np.sum((rec<0)&~outlets.ravel()))
    distance=_metric_flat_distance(bed.ravel(),outlets.ravel(),rec,mesh.indptr,mesh.indices,x,z)
    missing=np.flatnonzero((rec<0)&~outlets.ravel())
    if missing.size:raise ValueError(f'{missing.size} nonoutlet mesh nodes have no descending or equal-height outlet path; first cells {missing[:20].tolist()}')
    order=np.lexsort((distance,bed.ravel())).astype('i4')
    distance/=spacing_m
    local=land.ravel().astype(float)*spacing_m**2
    area=accumulate_flow(rec,order,local)
    mfd=_metric_mfd(bed.ravel(),outlets.ravel(),order,local,mesh.indptr,mesh.indices,x,z,PARAMETERS['mfd_exponent'],distance)
    report=dict(version='metric-intrinsic-steepest-flat-distance-mfd-1',filled_cells=0,max_fill_m=0.,fill_volume_m3=0.,raw_uphill_edges=0,routing_uphill_edges=0,unresolved_nonoutlets=0,local_area_m2=float(local.sum()),single_outlet_area_m2=float(area[rec<0].sum()),mfd_outlet_area_m2=float(mfd[rec<0].sum()),geometry='complete original jittered Delaunay adjacency; all receivers newly selected from real bed',neighbor_edges=int(mesh.indices.size),flat_routed_cells=flat_candidates,flat_edges=int(np.sum(bed.ravel()[np.flatnonzero(rec>=0)]==bed.ravel()[rec[rec>=0]])),flat_semantics='equal-height outlet distance without filling; real flat beds remain flat')
    graph=RiverGraph(bed.shape,float(spacing_m),rec,order,bed,distance.reshape(bed.shape),area.reshape(bed.shape),mfd.reshape(bed.shape),outlets,report,mesh=mesh)
    return graph

@njit(cache=True)
def _metric_longest(receiver,order,x,z,shape):
    length=np.zeros(receiver.size)
    censored=np.zeros(receiver.size,np.bool_)
    rows,cols=shape
    for i in range(receiver.size):
        zz,xx=divmod(i,cols);censored[i]=zz==0 or xx==0 or zz==rows-1 or xx==cols-1
    for p in range(order.size-1,-1,-1):
        i=order[p];j=receiver[i]
        if j>=0:
            length[j]=max(length[j],length[i]+np.hypot(x[i]-x[j],z[i]-z[j]))
            censored[j]|=censored[i]
    return length,censored

@njit(cache=True)
def _metric_mfd_loss(bed,outlets,order,local,indptr,indices,x,z,exponent,aridity,loss_per_km,flat_distance=None):
    flow=local.copy();lost=np.zeros(local.size)
    for p in range(order.size-1,-1,-1):
        i=order[p]
        if outlets[i]:continue
        total=0.
        dryness=max(0.,1.-aridity[i]/.5)
        rate=loss_per_km*dryness*dryness
        for e in range(indptr[i],indptr[i+1]):
            j=indices[e];s=(bed[i]-bed[j])/np.hypot(x[i]-x[j],z[i]-z[j])
            if s>0:total+=s**exponent
        if total>0:
            for e in range(indptr[i],indptr[i+1]):
                j=indices[e];length=np.hypot(x[i]-x[j],z[i]-z[j]);s=(bed[i]-bed[j])/length
                if s>0:
                    amount=flow[i]*s**exponent/total
                    retention=np.exp(np.log1p(-rate)*length/1000.)
                    flow[j]+=amount*retention
                    lost[i]+=amount*(1.-retention)
        elif flat_distance is not None:
            flat_total=0.
            for e in range(indptr[i],indptr[i+1]):
                j=indices[e]
                if bed[j]==bed[i] and flat_distance[j]<flat_distance[i]:flat_total+=((flat_distance[i]-flat_distance[j])/np.hypot(x[i]-x[j],z[i]-z[j]))**exponent
            if flat_total>0:
                for e in range(indptr[i],indptr[i+1]):
                    j=indices[e]
                    if bed[j]==bed[i] and flat_distance[j]<flat_distance[i]:
                        length=np.hypot(x[i]-x[j],z[i]-z[j]);amount=flow[i]*((flat_distance[i]-flat_distance[j])/length)**exponent/flat_total;retention=np.exp(np.log1p(-rate)*length/1000.)
                        flow[j]+=amount*retention;lost[i]+=amount*(1.-retention)
    return flow,lost


def discharge_with_arid_loss(graph,local_runoff_m3_s,aridity,*,loss_per_km=.002):
    """MFD edge transport; lost water remains an explicit separate account.

    Retention per km = 1 - .002 * max(0,1-AI/.5)^2, matching the existing
    candidate law, now evaluated on each new physical mesh edge.
    """
    if graph.mesh is None:raise ValueError('Arid MFD requires complete physical mesh')
    source=np.asarray(local_runoff_m3_s,dtype=float)
    ai=np.asarray(aridity,dtype=float)
    if source.shape!=graph.shape or ai.shape!=graph.shape or not np.isfinite(source).all() or (source<0).any() or not np.isfinite(ai).all() or (ai<0).any() or not 0<=loss_per_km<1:raise ValueError('Invalid explicit runoff/aridity/loss parameters')
    mesh=graph.mesh
    flow,lost=_metric_mfd_loss(graph.routing_bed_m.ravel(),graph.outlets.ravel(),graph.order,source.ravel(),mesh.indptr,mesh.indices,mesh.node_x_m,mesh.node_z_m,PARAMETERS['mfd_exponent'],ai.ravel(),float(loss_per_km),graph.flat_distance_cells.ravel())
    return flow.reshape(graph.shape),lost.reshape(graph.shape)


def density_by_aridity(graph,mean_q,aridity,land):
    """Length-weighted physical SFD segments, Q>=5, divided by known land area."""
    from .mountain_river_reference import CLASSES,P_OVER_PET_BOUNDARIES
    ai=np.asarray(aridity).ravel();land=np.asarray(land).ravel();q=np.asarray(mean_q).ravel()
    classes=np.searchsorted(P_OVER_PET_BOUNDARIES,ai,side='right')
    ids,edges=river_edges(graph,min_area_m2=0,discharge_m3_s=mean_q)
    length=np.linalg.norm(edges[:,1]-edges[:,0],axis=1)/1000.
    result=[]
    for k,name in enumerate(CLASSES):
        cells=land&(classes==k)
        area=float(cells.sum()*graph.spacing_m**2/1e6)
        total=float(length[cells[ids]].sum())
        result.append(dict(climate_class=name,classified_land_area_km2=area,river_length_km=total,drainage_density_km_per_km2=total/area if area else None))
    return result

@njit(cache=True)
def _metric_flat_distance(bed,outlets,receiver,ptr,adj,x,z):
    """Dijkstra only on unresolved equal-height nodes, no terrain conditioning."""
    n=bed.size;distance=np.full(n,np.inf)
    for i in range(n):
        if outlets[i] or receiver[i]>=0:distance[i]=0.
    heap=[(np.inf,np.uint64(0),np.int64(-1))];heap.pop()
    for i in range(n):
        if outlets[i] or receiver[i]>=0:continue
        for e in range(ptr[i],ptr[i+1]):
            j=adj[e]
            if bed[j]==bed[i] and distance[j]==0.:
                candidate=np.hypot(x[i]-x[j],z[i]-z[j])
                if candidate<distance[i]:distance[i]=candidate
        if np.isfinite(distance[i]):heapq.heappush(heap,(distance[i],_mix(np.uint64(i)^np.uint64(20260903)),np.int64(i)))
    while heap:
        d,_,i=heapq.heappop(heap)
        if d!=distance[i]:continue
        for e in range(ptr[i],ptr[i+1]):
            j=adj[e]
            if bed[j]!=bed[i] or outlets[j] or receiver[j]>=0:continue
            candidate=d+np.hypot(x[i]-x[j],z[i]-z[j])
            if candidate<distance[j]:distance[j]=candidate;heapq.heappush(heap,(candidate,_mix(np.uint64(j)^np.uint64(20260903)),np.int64(j)))
    for i in range(n):
        if outlets[i] or receiver[i]>=0 or not np.isfinite(distance[i]):continue
        best=0.;bestkey=np.uint64(0);bestfallback=np.uint64(0)
        for e in range(ptr[i],ptr[i+1]):
            j=adj[e]
            if bed[j]!=bed[i] or distance[j]>=distance[i]:continue
            slope=(distance[i]-distance[j])/np.hypot(x[i]-x[j],z[i]-z[j])
            fingerprint=np.uint64(int(abs(bed[j])*1000.))
            for k in range(ptr[j],ptr[j+1]):fingerprint+=_mix(np.uint64(int(abs(bed[adj[k]])*1000.)))
            key=_mix(fingerprint^np.uint64(20260903));fallback=_mix(np.uint64(j)^np.uint64(20260903))
            if slope>best or (slope==best and (key>bestkey or (key==bestkey and fallback>bestfallback))):best=slope;bestkey=key;bestfallback=fallback;receiver[i]=j
    return distance
