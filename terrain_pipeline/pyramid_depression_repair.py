"""Opt-in basin-preserving depression repair on the original physical mesh.

Input is the post-talus, pre-repair nodal bed. No erosion or talus is repeated.
Physical lake floors and hydraulic lake surfaces remain separate arrays.
"""
from dataclasses import dataclass
import heapq
import numpy as np
from numba import njit
from .drainage import flood_route_arrays,accumulate_flow

VERSION='preserve-lakes-bounded-breach-gm-1'

@dataclass(frozen=True)
class DepressionRepairParameters:
    lake_depth_m: float=10.
    lake_area_m2: float=5e6
    breach_max_cut_m: float=50.
    breach_max_edges: int=20

@dataclass(frozen=True)
class DepressionRepairResult:
    physical_bed_m: np.ndarray
    routing_bed_m: np.ndarray
    lake_id: np.ndarray
    lake_surface_m: np.ndarray
    receiver: np.ndarray
    order: np.ndarray
    area_m2: np.ndarray
    fill_m: np.ndarray
    cut_m: np.ndarray
    basins: tuple
    report: dict
    collapsed_node: np.ndarray
    collapsed_receiver: np.ndarray
    collapsed_order: np.ndarray
    collapsed_area_m2: np.ndarray

@njit(cache=True)
def _components(wet,filled,ptr,adj):
    labels=np.zeros(wet.size,np.int32);queue=np.empty(wet.size,np.int32);count=0
    for i in range(wet.size):
        if not wet[i] or labels[i]:continue
        count+=1;head=0;tail=1;queue[0]=i;labels[i]=count
        while head<tail:
            j=queue[head];head+=1
            for e in range(ptr[j],ptr[j+1]):
                k=adj[e]
                if wet[k] and not labels[k] and filled[k]==filled[i]:labels[k]=count;queue[tail]=k;tail+=1
    return labels,count

def _coordinate_keys(mesh,seed):
    from .drainage import _mix64
    # Global native cell coordinates, never local flattened indices.
    x=np.rint(np.asarray(mesh.node_x_m)/mesh.spacing_m).astype('i8')
    z=np.rint(np.asarray(mesh.node_z_m)/mesh.spacing_m).astype('i8')
    return _mix64(x.view('u8')^_mix64(z.view('u8'))^np.uint64(seed))

@njit(cache=True)
def _gm_route(h,outlets,ptr,adj,x,z,keys):
    n=h.size;rec=np.full(n,-1,np.int32);toward=np.full(n,np.inf);away=np.full(n,np.inf)
    lower=np.zeros(n,np.bool_);higher=np.zeros(n,np.bool_)
    for i in range(n):
        if outlets[i]:lower[i]=True
        best=0.;tie=np.uint64(0)
        for e in range(ptr[i],ptr[i+1]):
            j=adj[e];s=(h[i]-h[j])/np.hypot(x[i]-x[j],z[i]-z[j])
            if s>0:
                lower[i]=True
                if s>best or (s==best and keys[j]>tie):best=s;tie=keys[j];rec[i]=j
            elif s<0:higher[i]=True
        if outlets[i]:rec[i]=-1
    # Both GM distances are metric shortest paths within equal-height flats.
    for phase in range(2):
        distance=toward if phase==0 else away
        heap=[(np.inf,np.uint64(0),np.int64(-1))];heap.pop()
        for i in range(n):
            if (lower[i] if phase==0 else higher[i]):distance[i]=0.;heapq.heappush(heap,(0.,keys[i],np.int64(i)))
        while heap:
            d,_,i=heapq.heappop(heap)
            if distance[i]!=d:continue
            for e in range(ptr[i],ptr[i+1]):
                j=adj[e]
                if h[j]!=h[i]:continue
                candidate=d+np.hypot(x[i]-x[j],z[i]-z[j])
                if candidate<distance[j]:distance[j]=candidate;heapq.heappush(heap,(candidate,keys[j],np.int64(j)))
    for i in range(n):
        if outlets[i] or rec[i]>=0:continue
        if not np.isfinite(toward[i]):raise ValueError('Equal-height component has no lower neighbor or legal terminal')
        best=-np.inf;bestaway=-np.inf;tie=np.uint64(0)
        for e in range(ptr[i],ptr[i+1]):
            j=adj[e]
            if h[j]!=h[i] or toward[j]>=toward[i]:continue
            length=np.hypot(x[i]-x[j],z[i]-z[j]);a=(toward[i]-toward[j])/length
            b=(away[j]-away[i])/length if np.isfinite(away[j]) and np.isfinite(away[i]) else 0.
            if a>best or (a==best and (b>bestaway or (b==bestaway and keys[j]>tie))):best=a;bestaway=b;tie=keys[j];rec[i]=j
    return rec,toward,away

def _breach(bed,pit,mesh,outlets,protected,keys,params,source):
    """Layered Dijkstra minimizing excavated volume proxy at fixed pit level.

    Each state is (node, edge count), so a cheaper longer route cannot wrongly
    suppress a feasible short route. Nonnegative volume cost; no per-hop fill.
    """
    level=float(bed[pit]);heap=[(0.,0,int(keys[pit]),pit)];cost={(pit,0):0.};parents={}
    end=None
    while heap:
        value,steps,_,i=heapq.heappop(heap)
        if value!=cost.get((i,steps)):continue
        if i!=pit and (bed[i]<level or outlets[i]):end=(i,steps);break
        if steps>=params.breach_max_edges:continue
        for e in range(mesh.indptr[i],mesh.indptr[i+1]):
            j=int(mesh.indices[e])
            if protected[j]:continue
            cut=max(float(bed[j])-level,0.)
            if max(float(source[j])-level,0.)>params.breach_max_cut_m:continue
            length=float(np.hypot(mesh.node_x_m[i]-mesh.node_x_m[j],mesh.node_z_m[i]-mesh.node_z_m[j]))
            candidate=value+cut*length*mesh.spacing_m
            state=(j,steps+1)
            if candidate<cost.get(state,np.inf):cost[state]=candidate;parents[state]=(i,steps);heapq.heappush(heap,(candidate,steps+1,int(keys[j]),j))
    if end is None:return None
    path=[]
    while end!=(pit,0):path.append(end[0]);end=parents[end]
    path.append(pit);path.reverse();return path

def repair_depressions(bed_m,mesh,outlet_mask,land_mask=None,*,parameters=None,world_seed=20260903):
    p=parameters or DepressionRepairParameters();source=np.asarray(bed_m,dtype=float)
    if source.ndim!=2 or not np.isfinite(source).all():raise ValueError('Finite2D source nodal bed required')
    if min(p.lake_depth_m,p.lake_area_m2,p.breach_max_cut_m)<0 or p.breach_max_edges<1:raise ValueError('Invalid repair limits')
    if not np.isfinite([p.lake_depth_m,p.lake_area_m2,p.breach_max_cut_m]).all() or int(p.breach_max_edges)!=p.breach_max_edges:raise ValueError('Finite repair limits and integral edge count required')
    shape=source.shape;n=source.size;land=np.ones(shape,bool) if land_mask is None else np.asarray(land_mask,bool)
    outlets=np.asarray(outlet_mask,bool)
    if outlets.shape!=shape or land.shape!=shape or not outlets.any():raise ValueError('Matching masks and explicit outlets required')
    if len(mesh.node_x_m)!=n or len(mesh.node_z_m)!=n or len(mesh.indptr)!=n+1:raise ValueError('Mesh and bed sizes differ')
    if not np.isfinite(mesh.spacing_m) or mesh.spacing_m<=0:raise ValueError('Positive finite mesh spacing required')
    keys=_coordinate_keys(mesh,world_seed)
    filled,_,_,flood_rec=flood_route_arrays(source,outlets,mesh.node_x_m,mesh.node_z_m,mesh.indptr,mesh.indices)
    wet=(filled>source.ravel())&land.ravel()&~outlets.ravel();labels,count=_components(wet,filled,mesh.indptr,mesh.indices)
    ids=np.flatnonzero(labels);sorting=np.argsort(labels[ids],kind='stable');ids=ids[sorting];bounds=np.searchsorted(labels[ids],np.arange(1,count+2))
    records=[];lake=np.zeros(n,np.int32);physical=source.ravel().copy();protected=np.zeros(n,bool)
    for label in range(1,count+1):
        cells=ids[bounds[label-1]:bounds[label]];depth=filled[cells]-physical[cells];area=cells.size*mesh.spacing_m**2
        pit=int(cells[np.lexsort((keys[cells],physical[cells]))[0]])
        crossing=cells[labels[np.maximum(flood_rec[cells],0)]!=label]
        if not crossing.size:raise ValueError('Depression lacks flood spill boundary')
        spill=int(crossing[np.lexsort((keys[crossing],filled[crossing]))[0]]);target=int(flood_rec[spill]);keep=float(depth.max())>=p.lake_depth_m and area>=p.lake_area_m2
        record=dict(depression_id=label,member_count=int(cells.size),area_m2=float(area),maximum_depth_m=float(depth.max()),pit_node=pit,spill_node=spill,spill_receiver=target,spill_level_m=float(filled[spill]),preserved_lake=bool(keep))
        if keep:lake[cells]=label;protected[cells]=True
        records.append(record)
    for record in records:
        if record['preserved_lake']:record['action']='preserve_physical_lake_floor';continue
        label=record['depression_id'];cells=ids[bounds[label-1]:bounds[label]]
        path=_breach(physical,record['pit_node'],mesh,outlets.ravel(),protected,keys,p,source.ravel())
        if path is None:physical[cells]=np.maximum(physical[cells],filled[cells]);record['action']='fill_after_bounded_breach_failure'
        else:
            level=physical[record['pit_node']];physical[path]=np.minimum(physical[path],level);record['action']='breach';record['breach_path']=path
    # Recompute hydraulic flood after excavation. This surface is separate from
    # terrain: deep lake floors are never overwritten by their water surfaces.
    route,_,_,_=flood_route_arrays(physical.reshape(shape),outlets,mesh.node_x_m,mesh.node_z_m,mesh.indptr,mesh.indices)
    remaining=(route>physical)&(lake==0)&land.ravel();physical[remaining]=route[remaining]
    lake_surface=np.full(n,np.nan);lake_surface[lake>0]=route[lake>0]
    receiver,toward,away=_gm_route(route,outlets.ravel(),mesh.indptr,mesh.indices,mesh.node_x_m,mesh.node_z_m,keys)
    order=np.lexsort((toward,route)).astype('i4');area=accumulate_flow(receiver,order,land.ravel().astype(float)*mesh.spacing_m**2)
    # Collapse each hydraulic lake to one explicit graph node. Inactive member
    # slots have receiver -2; all external inflows target the lake anchor.
    collapsed_node=np.arange(n,dtype=np.int32)
    for record in records:
        if not record['preserved_lake']:continue
        cells=ids[bounds[record['depression_id']-1]:bounds[record['depression_id']]]
        crossing=cells[(receiver[cells]>=0)&(lake[np.maximum(receiver[cells],0)]!=record['depression_id'])]
        if not crossing.size:raise ValueError('Preserved lake has no hydraulic spill')
        spill=int(crossing[np.lexsort((keys[crossing],toward[crossing],route[crossing]))[0]])
        anchor=spill
        collapsed_node[cells]=anchor
        record['spill_node']=spill
        record['spill_receiver']=int(receiver[spill])
        record['spill_level_m']=float(route[spill])
        record['collapsed_node']=anchor
    active=collapsed_node==np.arange(n)
    collapsed_receiver=np.full(n,-2,np.int32)
    for i in np.flatnonzero(active):
        target=receiver[i]
        collapsed_receiver[i]=int(collapsed_node[target]) if target>=0 else -1
    collapsed_order=order[active[order]]
    local=np.bincount(collapsed_node,weights=land.ravel().astype(float)*mesh.spacing_m**2,minlength=n)
    collapsed_area=accumulate_flow(collapsed_receiver,collapsed_order,local)
    cut=np.maximum(source.ravel()-physical,0);fill=np.maximum(physical-source.ravel(),0)
    report=dict(version=VERSION,depressions=count,lakes=int(sum(r['preserved_lake'] for r in records)),lake_area_m2=float((lake>0).sum()*mesh.spacing_m**2),filled_cells=int((fill>0).sum()),maximum_fill_m=float(fill.max(initial=0)),cut_cells=int((cut>0).sum()),maximum_cut_m=float(cut.max(initial=0)),remaining_filled_cells=int(remaining.sum()),source_talus_repeated=False,flat_method='GM metric toward lower/terminal and away from higher, global native coordinate hash ties',breach_cost='sum(max(node_bed-pit_level,0)*edge_length*spacing), layered Dijkstra <=20 edges',lake_id_semantics='original depression id, gaps allowed')
    return DepressionRepairResult(physical.reshape(shape),route.reshape(shape),lake.reshape(shape),lake_surface.reshape(shape),receiver,order,area.reshape(shape),fill.reshape(shape),cut.reshape(shape),tuple(records),report,collapsed_node,collapsed_receiver,collapsed_order,collapsed_area)
