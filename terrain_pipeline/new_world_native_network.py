"""Build control cells, connect pools and reconcile stages for a saved native network."""
import hashlib
import heapq
import json
import os
import shutil
import time
from collections import deque
from pathlib import Path

import numpy as np
from scipy.ndimage import map_coordinates
from terrain_pipeline.new_world_game_hydrology import ROOT, IDENTITY
from terrain_pipeline.channel_geometry import native_discharge_section as section


def refine_world_reach(start, end, stages_m, discharge_m3_s, spacing_m, sample_bed, *, max_cut_m):
    """Resolve one parent segment against the finer bed, keeping both endpoints fixed."""
    start, end = np.asarray(start, float), np.asarray(end, float)
    delta = end-start
    length = np.linalg.norm(delta)
    if not length or stages_m[0] < stages_m[1]:
        return None
    count = max(2, int(np.ceil(length/spacing_m)))
    t = np.linspace(0., 1., count+1)
    line = start + t[:, None]*delta
    width, depth = section(float(discharge_m3_s))
    normal = np.array([-delta[1], delta[0]])/length
    envelope = np.sin(np.pi*t)**2
    side_shift = min(2.5*spacing_m, .14*length)
    slope = (stages_m[0] - stages_m[1])/length
    # Low-gradient reaches can wind across the terrain, while steep reaches
    # are kept close to the shortest descent. Endpoints and tangents are fixed.
    sinuosity = np.clip(1. - slope/.015, 0., 1.)
    bend = side_shift*sinuosity*np.sin(2.*np.pi*t)
    offsets = np.column_stack((np.zeros_like(t), np.full_like(t, -side_shift),
                               np.full_like(t, side_shift), bend, -bend))
    candidates = line[:, None, :] + (envelope[:, None]*offsets)[:, :, None]*normal
    candidates[0] = start
    candidates[-1] = end
    raw = sample_bed(candidates[..., 0], candidates[..., 1])
    # A straight grade can cut a valley's natural shoulders even when every
    # sampled point already admits a descending channel. Fit the lowest
    # non-rising profile that follows the bed, subject to the shared heads.
    depth_profile = depth * np.sin(np.pi*t)
    desired = np.clip(raw + depth_profile[:, None], stages_m[1], stages_m[0])
    profile = np.maximum.accumulate(desired[::-1], axis=0)[::-1]
    profile[0], profile[-1] = stages_m
    # Choose one smooth path per parent segment; independent pages never pick
    # different sides of the valley at a shared endpoint.
    goal = profile - depth_profile[:, None]
    cut = np.maximum(raw-goal, 0.)
    rise = np.max(profile[1:-1] - raw[1:-1], axis=0)
    peak_cut = np.max(cut, axis=0)
    cost = peak_cut + np.mean(abs(raw-goal), axis=0)*.2
    admissible = (peak_cut <= max_cut_m) & (rise <= depth + max_cut_m)
    if not admissible.any():
        return None
    # Prefer a gentle bend in a broad valley when it costs essentially the same.
    cost[-2:] -= min(max_cut_m*.04, .2)*sinuosity
    cost[~admissible] = np.inf
    k = int(np.argmin(cost))
    return dict(points_xz_m=candidates[:, k].tolist(), stage_m=profile[:, k].tolist(),
                width_m=float(width), bed_m=np.minimum(raw[:, k], goal[:, k]).tolist())


def regional_tributaries(height, points, rivers, origin_xz, spacing_m, bounds, guard, seed):
    """Admit closed side branches that deliver an allocated share of their parent rainfall."""
    from terrain_pipeline.climate_forcing import MONTH_DAYS
    from terrain_pipeline.common_infra import json_sha256, receiver_first_order
    from terrain_pipeline.drainage import accumulate_graph, build_mesh, strict_receivers
    from terrain_pipeline.surface_rivers.metric_domain_closure import graph_terminals

    width = height.shape[1]
    outlets = np.zeros(height.shape, bool)
    anchors = {}
    # The stable ordering chooses one account for a coincident confluence.
    for river in sorted(rivers, key=lambda value: value['id']):
        if river.get('status') != 'resolved':
            continue
        xy = np.asarray(river['points_xz_m'])
        grid = np.floor((xy-origin_xz)/spacing_m + .5).astype(int)
        for pos, (x, z) in enumerate(grid):
            if (x, z) in points and height[z, x] > 0.:
                node = z*width+x
                outlets[z, x] = True
                anchors.setdefault(node, (river, xy[pos].tolist(), river['stage_m'][pos]))
    if not outlets.any():
        return []
    mesh = build_mesh(height.shape, tuple(n//spacing_m for n in origin_xz), spacing_m, seed)
    # Sample the cut bed at the graph's representatives, not at the storage
    # grid centres; inlet cells still use the shared parent water level.
    xy = np.column_stack((mesh.node_x_m, mesh.node_z_m))
    grid = (xy - origin_xz) / spacing_m
    routing_bed = map_coordinates(height, grid[:, ::-1].T, order=1, mode='nearest').reshape(height.shape)
    valid = (routing_bed > 0.) | outlets
    for node, (_, _, stage) in anchors.items():
        routing_bed.flat[node] = stage
    receiver, _, _ = strict_receivers(routing_bed, mesh, valid_mask=valid, outlet_mask=outlets)
    order = receiver_first_order(receiver, cycle_message='local tributary graph contains a cycle')
    terminal = graph_terminals(receiver, order)
    cols, rows = np.meshgrid(np.arange(width), np.arange(height.shape[0]))
    xs, zs = origin_xz[0]+spacing_m*cols.ravel(), origin_xz[1]+spacing_m*rows.ravel()
    source_x, source_z = (xs+12_000)//24_000, (zs+12_000)//24_000
    owned = np.zeros(receiver.size, bool)
    authorized = np.zeros(receiver.size, bool)
    for node, (river, _, _) in anchors.items():
        donor = river.get('allocation_cell_xz')
        if donor is not None and [source_x[node], source_z[node]] == donor:
            authorized[node] = True
    owned[:] = authorized[terminal] & (source_x == source_x[terminal]) & (source_z == source_z[terminal])
    border = ((rows.ravel() < guard) | (cols.ravel() < guard) |
              (rows.ravel() >= height.shape[0]-guard) | (cols.ravel() >= width-guard))
    denied = np.zeros(receiver.size, bool)
    denied[terminal[border | (~owned & authorized[terminal])]] = True
    owned &= ~denied[terminal]
    # Each source denotes a share of the coarse local volume already routed
    # into the parent. It never increases the inherited outflow.
    count = accumulate_graph(receiver, order, owned.astype(float))
    support_cells = (24_000//spacing_m)**2
    eligible = (owned & (receiver >= 0) & (count >= (9 if spacing_m == 960 else 36)) &
                (xs >= bounds[0]) & (zs >= bounds[1]) & (xs <= bounds[2]) & (zs <= bounds[3]))
    lines = []
    for a in np.flatnonzero(eligible):
        b = receiver[a]
        river, inlet_xy, inlet_stage = anchors[terminal[a]]
        downstream = inlet_xy if b == terminal[a] else xy[b].tolist()
        stages = [float(routing_bed.flat[a]), inlet_stage if b == terminal[a] else float(routing_bed.flat[b])]
        if stages[0] <= stages[1]:
            continue
        local = np.asarray(river['monthly_local_m3'])
        q = local * (count[a]/support_cells) / (MONTH_DAYS*86400.)
        q[np.asarray(river['monthly_q_m3_s']) <= 0.] = 0.
        if q.max() <= 0.:
            continue
        upstream = xy[a].tolist()
        identity = json_sha256([seed, spacing_m, int(xs[a]), int(zs[a]), int(xs[b]), int(zs[b]), river['reach_id']])
        lines.append(dict(id=identity, reach_id=identity, downstream_reach_id=river['reach_id'],
            terminal_cell_xz=river['terminal_cell_xz'], allocation_cell_xz=river['allocation_cell_xz'],
            bounds_m=[min(upstream[0], downstream[0]), min(upstream[1], downstream[1]),
                      max(upstream[0], downstream[0]), max(upstream[1], downstream[1])],
            points_xz_m=[upstream, downstream], stage_m=stages, spacing_m=spacing_m,
            monthly_q_m3_s=q.tolist(), monthly_local_m3=river['monthly_local_m3'],
            drainage_area_m2=float(count[a]*spacing_m**2), kind='tributary', status='inherited_budget'))
    return lines


def solve_nodes(raw, q, target, rank, kind, lake_level, max_cut=4., max_raise=6.):
    """Downstream-first shared stages. kind: 0 river, 1 lake, 2 sea."""
    width, depth = section(q)
    depth = np.maximum(depth, .05)
    stage = raw.copy()
    stage[kind == 1] = lake_level[kind == 1]
    stage[kind == 2] = 0.
    status = np.zeros(len(raw), dtype=np.uint8)
    for i in np.argsort(rank):
        j = target[i]
        if kind[i] == 0 and j >= 0:
            stage[i] = max(stage[i], stage[j])
        if kind[i] == 1 and not np.isfinite(stage[i]):
            status[i] = 2
    bed = np.minimum(raw, stage-depth)
    cut = raw-bed
    bad = (cut > max_cut + 1e-9) | (stage-raw > max_raise + 1e-9) | ~np.isfinite(stage)
    status[bad] = 1
    bed[bad] = np.maximum(raw[bad]-max_cut, np.minimum(raw[bad], bed[bad]))
    return stage, bed, width, status


def prepare(root=ROOT, output=None):
    start=time.monotonic(); root=Path(root); terrain=root/'terrain-v3'; event=root/'native-event-v1'; low=root/'native-lowland-v1'; route=root/'native-final-routing-v1'; d=route/'derived'; out=Path(output or root/'native-network-v1')
    manifests=[json.loads((p/'manifest.json').read_text(encoding='utf8')) for p in (terrain,event,low)]
    if any(m['source_identity'] != IDENTITY for m in manifests[1:]) or manifests[0]['identity'] != IDENTITY: raise ValueError('source mismatch')
    out.mkdir(exist_ok=False)
    load=lambda p:np.load(p,mmap_mode='r',allow_pickle=False)
    bed=load(terrain/'bed_m.npy'); ocean=load(terrain/'ocean_mask.npy').ravel(); unknown=load(terrain/'unknown_mask.npy').ravel()
    ch=load(low/'channel_mask.npy'); rec=load(route/'routing/receiver.npy'); rank=load(route/'routing/rank.npy'); labels=load(d/'pool_index.npy'); anchors=load(d/'pool_anchor.npy'); levels=load(event/'pool_level_m.npy')[2]; flow=load(event/'node_water_m3.npy')[1]
    z0,z1,x0,x1=1382,3049,1176,2843
    zz,xx=np.nonzero(ch[z0:z1,x0:x1]); starts=(zz+z0)*4096+xx+x0
    ends=rec[starts]; good=ends>=0; starts=starts[good]; ends=ends[good]
    ids=np.unique(np.concatenate((starts,ends)))
    src=np.searchsorted(ids,starts); dst=np.searchsorted(ids,ends)
    target=np.full(ids.size,-1,dtype=np.int64); target[src]=dst
    raw=bed.ravel()[ids].astype('f8'); q=np.asarray(flow[ids],dtype='f8')/1296000
    label=labels[ids]; kind=np.zeros(ids.size,dtype='u1'); kind[ocean[ids]]=2
    lp=label>=0; kind[lp]=1
    lakelevel=np.full(ids.size,np.nan); lakelevel[lp]=levels[label[lp]]
    # Active overflow anchors keep their true pool surface and are checked as lake nodes.
    stage,nodebed,width,status=solve_nodes(raw,q,target,rank[ids],kind,lakelevel)
    stage[status==2]=np.nan
    depth=stage-nodebed
    x=ids%4096; z=ids//4096; coords=np.column_stack((x*30-61440,z*30-61440)).astype('f8')
    mx=(x[src]+x[dst])/2; mz=(z[src]+z[dst])/2
    midraw=map_coordinates(bed,[mz,mx],order=1,mode='nearest').astype('f8')
    midst=(stage[src]+stage[dst])*.5
    middepth=(depth[src]+depth[dst])*.5
    midbed=np.minimum(midraw,midst-middepth)
    midcut=midraw-midbed
    edge_status=np.zeros(len(src),dtype='u1')
    edge_status[(status[src]!=0)|(status[dst]!=0)|~np.isfinite(midbed)]=1
    edge_status[(midcut>4.) | (midst-midraw>6.) | (stage[src]+1e-8<stage[dst])]=1
    # Pool edges require actual wetness, not precollapse river flow.
    wet=(label>=0)&np.isfinite(lakelevel)&(raw<lakelevel)
    pool_target=(kind[dst]==1)
    edge_status[pool_target | (kind[src]==1)]=2
    velocity=q / np.maximum(width * depth * .6, 1e-12)
    edge_status[(velocity[src]>5.) | (velocity[dst]>5.)]=1
    # Sea edge is accepted only with a positive bounded section; not a raw 37-micrometre depth.
    edge_status[(kind[dst]==2)&((depth[dst]<.05)|(raw[dst]-nodebed[dst]>4))]=3
    arrays=dict(node_id=ids,node_xz_m=coords,node_raw_bed_m=raw,node_bed_m=nodebed,node_stage_m=stage,node_depth_m=depth,node_width_m=width,node_velocity_m_s=velocity,node_q_m3_s=q,node_kind=kind,node_status=status,node_pool_index=label,edge_nodes=np.column_stack((src,dst)),edge_midpoint_xz_m=np.column_stack((mx*30-61440,mz*30-61440)),edge_midpoint_raw_m=midraw,edge_midpoint_bed_m=midbed,edge_status=edge_status)
    for name,array in arrays.items(): np.save(out/(name+'.npy'),array)
    dist=np.linalg.norm(coords[src]-coords[dst],axis=1)
    qsum=float(q[src].sum())
    metadata=dict(schema='native-network-v1',source_identity=IDENTITY, source_paths=dict(terrain=str(terrain),event=str(event),lowland=str(low),routing=str(route)),input_manifest_sha256={name:hashlib.sha256((path/'manifest.json').read_bytes()).hexdigest() for name,path in [('terrain',terrain),('event',event),('lowland',low)]},node_count=len(ids),edge_count=len(src),edge_status_counts={str(i):int(np.count_nonzero(edge_status==i)) for i in range(4)},verified_length_m=float(dist[edge_status==0].sum()),total_length_m=float(dist.sum()),verified_source_q_sum_fraction=float(q[src][edge_status==0].sum()/qsum) if qsum else 0,edge_status_meanings={'0':'bounded prescribed section check only','1':'bounded section or stage check failed','2':'pool connection or overflow sill not yet resolved','3':'marine section failed'},node_kind_meanings={'0':'river','1':'potential pool','2':'ocean'},max_cut_m=4,max_stage_above_raw_m=6,interval=1,stage_model='downstream non-rising prescribed approximation; lake fixed saved level and sea fixed zero; no dynamic backwater',limitations='Pool ingress local paths and positive-overflow sill are not solved; no complete river-lake connectivity claim. Edges with status 0 are not yet a certified full network.',runtime_seconds=time.monotonic()-start)
    tmp=out/'manifest.tmp';tmp.write_text(json.dumps(metadata,indent=2),encoding='utf8');os.replace(tmp,out/'manifest.json')
    return metadata


def wet_path(start, pool, level, labels, bed, shape, max_visits=4096):
    """Shortest 8-neighbour same-pool path to actual wet bed, bounded cut."""
    rows,cols=shape; heap=[(0.,start)]; best={int(start):0.}; parent={}
    while heap and len(best)<=max_visits:
        cost,i=heapq.heappop(heap)
        if cost != best[i]: continue
        z,x=divmod(i,cols)
        if bed[z,x] < level:
            path=[i]
            while path[-1]!=start: path.append(parent[path[-1]])
            return path[::-1]
        for dz in (-1,0,1):
            for dx in (-1,0,1):
                if dx==dz==0: continue
                zz=z+dz; xx=x+dx
                if not (0<=zz<rows and 0<=xx<cols): continue
                j=zz*cols+xx
                if labels[j]!=pool: continue
                midpoint=(float(bed[z,x])+float(bed[zz,xx]))*.5 if dx==0 or dz==0 else (float(bed[z,x])+float(bed[zz,xx])+float(bed[z,xx])+float(bed[zz,x]))*.25
                if max(float(bed[zz,xx]),midpoint)>level+3.95: continue
                nc=cost+(1.41421356237 if dx and dz else 1.)+max(0.,float(bed[zz,xx])-level)*.1
                if nc<best.get(j,float('inf')):
                    best[j]=nc; parent[j]=i; heapq.heappush(heap,(nc,j))
    return None


def build_wet_paths(root=ROOT, output=None):
    root=Path(root); v1=root/'native-network-v1'; out=Path(output or root/'native-network-v2'); out.mkdir(exist_ok=False)
    event=root/'native-event-v1'; d=root/'native-final-routing-v1/derived'; terrain=root/'terrain-v3'; start=time.monotonic()
    load=lambda p:np.load(p,mmap_mode='r',allow_pickle=False)
    m=json.loads((v1/'manifest.json').read_text(encoding='utf8'))
    ids=load(v1/'node_id.npy'); edges=load(v1/'edge_nodes.npy'); kind=load(v1/'node_kind.npy'); q=load(v1/'node_q_m3_s.npy'); stage=load(v1/'node_stage_m.npy'); nodebed=load(v1/'node_bed_m.npy'); width=load(v1/'node_width_m.npy'); status=np.array(load(v1/'edge_status.npy'))
    labels=load(d/'pool_index.npy'); anchors=load(d/'pool_anchor.npy'); capacity=load(d/'pool_capacity_m3.npy'); levels=load(event/'pool_level_m.npy')[2]; storage=load(event/'pool_storage_m3.npy')[2]; bed=load(terrain/'bed_m.npy'); ocean=load(terrain/'ocean_mask.npy').ravel()
    offsets=[0]; points=[]; path_edges=[]; path_pools=[]; path_q=[]; path_kind=[]; notch_volume=[]; notch_depth=[]
    midraw=load(v1/'edge_midpoint_raw_m.npy'); midbed=np.array(load(v1/'edge_midpoint_bed_m.npy'))
    for k in np.flatnonzero(status==2):
        a,b=edges[k]; a=int(a); b=int(b); ia=int(ids[a]); ib=int(ids[b]); pa=int(labels[ia]); pb=int(labels[ib])
        if pb>=0:
            level=float(levels[pb])
            if not np.isfinite(level) or not np.isfinite(stage[a]) or stage[a]+1e-7<level: continue
            path=wet_path(ib,pb,level,labels,bed,bed.shape)
            if not path: continue
            # Entry edge and entire local path use a positive-depth section with <=4 m incision.
            if midraw[k]-(min(midraw[k],(float(stage[a])+level)*.5-.05))>4: continue
            if float(bed.ravel()[ib])-level>3.95: continue
            midbed[k]=min(midraw[k],(float(stage[a])+level)*.5-.05)
            status[k]=4
            points.extend(path); offsets.append(len(points)); path_edges.append(int(k)); path_pools.append(pb); path_q.append(float(q[a])); path_kind.append(1); notch_depth.append(0.); notch_volume.append(0.)
        elif pa>=0 and ia==anchors[pa] and np.isfinite(levels[pa]) and storage[pa]>=capacity[pa]-1e-5 and q[a]>0:
            level=float(levels[pa]); downstream=float(stage[b])
            if not np.isfinite(downstream) or downstream>level+1e-6: continue
            # Cut a finite sill below the unchanged lake surface. Estimate the
            # additional subgrid storage with a triangular 30 m long notch.
            w=float(width[a]); dep=max(.05,float(q[a])/(max(w*.6,1e-6)*5.))
            sill=min(level,downstream)-dep
            cut=float(midraw[k])-sill
            if cut>4 or dep>4 or w<=0: continue
            midbed[k]=min(float(midraw[k]),sill)
            additional=.5*30*w*min(max(cut,0.),dep)
            status[k]=6 if additional>capacity[pa]*.01 else 5
            points.extend([ia,ib]); offsets.append(len(points)); path_edges.append(int(k)); path_pools.append(pa); path_q.append(float(q[a])); path_kind.append(2); notch_depth.append(dep); notch_volume.append(additional)
    # Preserve the original network tables; only statuses and midpoint geometry differ.
    import shutil
    for path in v1.glob('*.npy'):
        if path.name not in ('edge_status.npy','edge_midpoint_bed_m.npy'): shutil.copyfile(path,out/path.name)
    np.save(out/'edge_status.npy',status); np.save(out/'edge_midpoint_bed_m.npy',midbed)
    for name,value,dtype in [('lake_path_offsets',offsets,'i8'),('lake_path_node_id',points,'i8'),('lake_path_edge_index',path_edges,'i8'),('lake_path_pool_index',path_pools,'i8'),('lake_path_q_m3_s',path_q,'f8'),('lake_path_kind',path_kind,'u1'),('sill_depth_m',notch_depth,'f8'),('sill_extra_storage_bound_m3',notch_volume,'f8')]: np.save(out/(name+'.npy'),np.array(value,dtype=dtype))
    # A wet lake raster at day 30 in fixed display window; no inferred flood wetness.
    z0,z1,x0,x1=1382,3049,1176,2843; pool=labels.reshape(bed.shape)[z0:z1,x0:x1]; heights=bed[z0:z1,x0:x1]; wet=np.zeros(pool.shape,bool); present=pool>=0; wet[present]=np.isfinite(levels[pool[present]]) & (heights[present]<levels[pool[present]]); wet &= ~ocean.reshape(bed.shape)[z0:z1,x0:x1]
    np.save(out/'lake_wet_mask.npy',wet)
    stats={str(i):int(np.count_nonzero(status==i)) for i in range(7)}
    m.update(schema='native-network-v2',edge_status_counts=stats,edge_status_meanings={'0':'v1 bounded river section','1':'bounded or velocity failure','2':'unresolved pool contact','3':'unresolved marine section','4':'bounded inlet path to wet pool','5':'finite sill, estimated storage impact <=1% of pool capacity','6':'finite sill storage impact >1% of pool capacity, correction required'},lake_paths=len(path_edges),lake_inlets=int(np.count_nonzero(np.array(path_kind)==1)),lake_sills=int(np.count_nonzero(np.array(path_kind)==2)),sill_extra_storage_bound_sum_m3=float(sum(notch_volume)),wet_mask_window_zx=[z0,z1,x0,x1],runtime_seconds=time.monotonic()-start,limitations='Sill notch storage bound is reported but event storage/flows are unchanged; no dynamic backwater. Pool support paths use same-pool eight-neighbour control cells; geometric sections are subgrid proposals.')
    m.pop('verified_source_q_sum_fraction',None); m.pop('verified_length_m',None)
    tmp=out/'manifest.tmp';tmp.write_text(json.dumps(m,indent=2),encoding='utf8');os.replace(tmp,out/'manifest.json')
    return m


def local_path(start, pool, level, labels, bed, goal=None, wet_only=False, limit=12000):
    rows,cols=bed.shape; costs={int(start):0.}; parent={}; heap=[(0.,int(start))]
    while heap and len(costs)<=limit:
        cost,i=heapq.heappop(heap)
        if cost!=costs[i]: continue
        z,x=divmod(i,cols)
        if (goal is not None and i==goal) or (goal is None and bed[z,x]<level):
            path=[i]
            while path[-1]!=start: path.append(parent[path[-1]])
            return path[::-1]
        for dz in (-1,0,1):
            for dx in (-1,0,1):
                if not (dx or dz): continue
                zz,xx=z+dz,x+dx
                if not (0<=zz<rows and 0<=xx<cols): continue
                j=zz*cols+xx
                if labels[j]!=pool: continue
                high=float(bed[zz,xx]); mid=(float(bed[z,x])+high)*.5 if not dx or not dz else (float(bed[z,x])+high+float(bed[z,xx])+float(bed[zz,x]))*.25
                if wet_only and (high>=level or mid>=level): continue
                if not wet_only and high-float(bed[z,x])>3.8: continue
                nc=cost+(1.4142 if dx and dz else 1.)+max(0.,high-float(bed[z,x]))
                if nc<costs.get(j,float('inf')): costs[j]=nc;parent[j]=i;heapq.heappush(heap,(nc,j))
    return None


def profile(path, level, bed, cols):
    z=np.asarray(path)//cols; x=np.asarray(path)%cols; raw=bed[z,x].astype('f8'); stage=np.empty(len(path)); stage[-1]=level
    for i in range(len(path)-2,-1,-1): stage[i]=max(raw[i]-.5,stage[i+1])
    if np.any(stage-raw>6) or np.any(raw-(stage-.05)>4): return None
    for i in range(len(path)-1):
        mid=(raw[i]+raw[i+1])*.5 if x[i]==x[i+1] or z[i]==z[i+1] else (raw[i]+raw[i+1]+bed[z[i],x[i+1]]+bed[z[i+1],x[i]])*.25
        if mid-(stage[i]+stage[i+1])*.5+.05>4: return None
    return stage


def build_pool_profiles(root=ROOT):
    root=Path(root); base=root/'native-network-v1'; prev=root/'native-network-v2'; ev=root/'native-event-v2'; ter=root/'terrain-v3'; d=root/'native-final-routing-v1/derived'; out=root/'native-network-v3'; out.mkdir(exist_ok=False); started=time.monotonic()
    load=lambda p:np.load(p,mmap_mode='r',allow_pickle=False)
    m=json.loads((prev/'manifest.json').read_text(encoding='utf8')); ids=load(base/'node_id.npy'); edges=load(base/'edge_nodes.npy'); oldstatus=load(base/'edge_status.npy'); status=np.array(oldstatus); raw=load(base/'node_raw_bed_m.npy'); stage=load(base/'node_stage_m.npy'); midraw=load(base/'edge_midpoint_raw_m.npy'); labels=load(d/'pool_index.npy'); anchors=load(d/'pool_anchor.npy'); bed=load(ter/'bed_m.npy'); ocean=load(ter/'ocean_mask.npy').ravel(); levels=load(ev/'pool_level_m.npy')[2]; flow=load(ev/'node_water_m3.npy')[1]; q=np.asarray(flow[ids])/1296000
    # Inlets are selected by pool membership, never by a legacy status.
    entry=(labels[ids[edges[:,1]]] >= 0) & (labels[ids[edges[:,0]]] < 0)
    offsets=[0]; points=[]; stages=[]; path_edge=[]; pool_ids=[]; link_status=[]; wet_offsets=[0]; wet_points=[]
    failed=[]
    for k in np.flatnonzero(entry):
        a,b=edges[k]; pool=int(labels[ids[b]]); lv=float(levels[pool]); start=int(ids[b])
        if not np.isfinite(lv): status[k]=2; failed.append(int(k)); continue
        path=local_path(start,pool,lv,labels,bed)
        if path is None: status[k]=2;failed.append(int(k));continue
        ps=profile(path,lv,bed,bed.shape[1])
        if ps is None or raw[a]-(max(raw[a]-.5,ps[0])-.05)>4: status[k]=2;failed.append(int(k));continue
        # Check source-to-entry physical midpoint against interpolated stage.
        source_stage=max(float(raw[a]),float(ps[0])); midstage=(source_stage+ps[0])*.5
        if midraw[k]-midstage+.05>4: status[k]=2;failed.append(int(k));continue
        anchor=int(anchors[pool]); ap=(bed.ravel()[anchor]<lv)
        wet=local_path(path[-1],pool,lv,labels,bed,goal=anchor,wet_only=True) if ap else None
        status[k]=4 if wet else 7
        points.extend(path);stages.extend(ps.tolist());offsets.append(len(points));path_edge.append(int(k));pool_ids.append(pool);link_status.append(1 if wet else 0)
        if wet: wet_points.extend(wet)
        wet_offsets.append(len(wet_points))
    # Sills retain v2 physical sections; water has been rerouted for all declared added capacities.
    v2status=load(prev/'edge_status.npy'); sill=(v2status==5)|(v2status==6); status[sill]=5
    for k in np.flatnonzero(sill):
        if q[edges[k,0]]<=0: status[k]=9
    # Repair diagonal saddle with either physical orthogonal control cell.
    detour_edges=[]; detour_cells=[]; detour_stages=[]
    for k in np.flatnonzero(status==1):
        a,b=edges[k]; za,xa=divmod(int(ids[a]),4096); zb,xb=divmod(int(ids[b]),4096)
        if abs(za-zb)!=1 or abs(xa-xb)!=1: continue
        for z,x in ((za,xb),(zb,xa)):
            cell=z*4096+x
            if ocean[cell] or labels[cell]>=0: continue
            h=float(bed[z,x]); cs=max(float(stage[b]),h-.5)
            if cs>stage[a] or cs-h>6 or h-(cs-.05)>4: continue
            m1=(float(raw[a])+h)*.5; m2=(h+float(raw[b]))*.5
            if m1-(float(stage[a])+cs)*.5+.05>4 or m2-(cs+float(stage[b]))*.5+.05>4: continue
            status[k]=8;detour_edges.append(int(k));detour_cells.append(cell);detour_stages.append(cs);break
    for name,value,dtype in [('detour_edge_index',detour_edges,'i8'),('detour_node_id',detour_cells,'i8'),('detour_stage_m',detour_stages,'f8')]: np.save(out/(name+'.npy'),np.asarray(value,dtype=dtype))
    # Continue each coastal receiver through genuinely wet ocean cells, requiring
    # the bilinear midpoint to remain below sea level.
    marine_offsets=[0]; marine_nodes=[]; marine_edge=[]
    for k in np.flatnonzero(ocean[ids[edges[:,1]]]):
        target=int(ids[edges[k,1]]); seen={target}; parent={}; queue=deque([target]); goal=None
        while queue and len(seen)<10000:
            cell=queue.popleft(); z,x=divmod(cell,4096)
            if bed[z,x]<=-.05: goal=cell;break
            for dz,dx in ((-1,0),(1,0),(0,-1),(0,1)):
                zz,xx=z+dz,x+dx
                if not (0<=zz<4096 and 0<=xx<4096):continue
                j=zz*4096+xx
                if j in seen or not ocean[j] or bed[zz,xx]>=0:continue
                seen.add(j);parent[j]=cell;queue.append(j)
        if goal is None: status[k]=3;continue
        path=[goal]
        while path[-1]!=target:path.append(parent[path[-1]])
        marine_nodes.extend(path[::-1]);marine_offsets.append(len(marine_nodes));marine_edge.append(int(k))
    for name,value in [('marine_offsets',marine_offsets),('marine_node_id',marine_nodes),('marine_edge_index',marine_edge)]: np.save(out/(name+'.npy'),np.asarray(value,dtype='i8'))
    for f in base.glob('*.npy'):
        if f.name not in ('edge_status.npy','node_q_m3_s.npy','edge_midpoint_bed_m.npy'): shutil.copyfile(f,out/f.name)
    np.save(out/'edge_status.npy',status);np.save(out/'node_q_m3_s.npy',q);np.save(out/'edge_midpoint_bed_m.npy',load(prev/'edge_midpoint_bed_m.npy'))
    for name,value,dtype in [('inlet_offsets',offsets,'i8'),('inlet_node_id',points,'i8'),('inlet_stage_m',stages,'f8'),('inlet_edge_index',path_edge,'i8'),('inlet_pool_index',pool_ids,'i8'),('wet_link_offsets',wet_offsets,'i8'),('wet_link_node_id',wet_points,'i8'),('wet_link_connected',link_status,'?')]: np.save(out/(name+'.npy'),np.asarray(value,dtype=dtype))
    for name in ('lake_path_offsets','lake_path_node_id','lake_path_edge_index','lake_path_pool_index','lake_path_kind','sill_depth_m','sill_extra_storage_bound_m3'): shutil.copyfile(prev/(name+'.npy'),out/(name+'.npy'))
    z0,z1,x0,x1=1382,3049,1176,2843; pool=labels.reshape(bed.shape)[z0:z1,x0:x1]; heights=bed[z0:z1,x0:x1]; wet=np.zeros(pool.shape,bool);present=pool>=0;wet[present]=np.isfinite(levels[pool[present]])&(heights[present]<levels[pool[present]]);wet &= ~ocean.reshape(bed.shape)[z0:z1,x0:x1];np.save(out/'lake_wet_mask.npy',wet)
    m.update(schema='native-network-v3',event_product=str(ev),edge_status_counts={str(i):int(np.count_nonzero(status==i)) for i in range(10)},edge_status_meanings={'0':'bounded river section','1':'unresolved prior bound','2':'unresolved inlet','3':'marine unresolved','4':'inlet and wet link to anchor','5':'sill with corrected storage','7':'inlet wet but anchor wet path unresolved','8':'bounded orthogonal detour','9':'dry overflow after event correction'},inlet_count=len(path_edge),wet_links=int(sum(link_status)),detour_count=len(detour_edges),marine_continuations=len(marine_edge),runtime_seconds=time.monotonic()-started,limitations='Wet paths require wet bilinear midpoint; no assumed subgrid excavation. Legacy nonpool failures and marine continuation remain unresolved pending checks.')
    tmp=out/'manifest.tmp';tmp.write_text(json.dumps(m,indent=2),encoding='utf8');os.replace(tmp,out/'manifest.json');return m


def corridor(start, end, pool, level, labels, bed, *, max_cut=4., halo=3, limit=60000):
    rows,cols=bed.shape; z0,x0=divmod(start,cols); z1,x1=divmod(end,cols)
    zlo=max(0,min(z0,z1)-halo); zhi=min(rows,max(z0,z1)+halo+1); xlo=max(0,min(x0,x1)-halo); xhi=min(cols,max(x0,x1)+halo+1)
    heap=[(0.,start)]; dist={start:0.}; parent={}
    while heap and len(dist)<limit:
        cost,i=heapq.heappop(heap)
        if cost!=dist[i]:continue
        if i==end:
            result=[i]
            while result[-1]!=start:result.append(parent[result[-1]])
            return result[::-1]
        z,x=divmod(i,cols)
        for dz in (-1,0,1):
            for dx in (-1,0,1):
                if not (dx or dz):continue
                zz,xx=z+dz,x+dx
                if not(zlo<=zz<zhi and xlo<=xx<xhi):continue
                j=zz*cols+xx; lp=int(labels[j])
                if lp not in (-1,pool):continue
                h=float(bed[zz,xx]); mid=(float(bed[z,x])+h)*.5 if not dz or not dx else (float(bed[z,x])+h+float(bed[z,xx])+float(bed[zz,x]))*.25
                cut=max(0.,h-level+.05,mid-level+.05)
                if cut>max_cut:continue
                nc=cost+(1.4142 if dz and dx else 1.)*(1+cut*cut*4)
                if nc<dist.get(j,float('inf')):dist[j]=nc;parent[j]=i;heapq.heappush(heap,(nc,j))
    return None


def prepare_corridors(root=ROOT):
    root=Path(root); net=root/'native-network-v3'; ev=root/'native-event-v2'; d=root/'native-final-routing-v1/derived'; bed=np.load(root/'terrain-v3/bed_m.npy',mmap_mode='r'); load=lambda p:np.load(p,mmap_mode='r'); labels=load(d/'pool_index.npy'); anchors=load(d/'pool_anchor.npy'); levels=load(ev/'pool_level_m.npy')[2]; flow=load(ev/'node_water_m3.npy')[1]; ids=load(net/'node_id.npy'); edges=load(net/'edge_nodes.npy'); status=load(net/'edge_status.npy'); edge_ids=load(net/'inlet_edge_index.npy'); pools=load(net/'inlet_pool_index.npy'); offsets=load(net/'inlet_offsets.npy'); points=load(net/'inlet_node_id.npy')
    out=root/'native-network-v4-work';out.mkdir(exist_ok=False); paths=[]; positions=[0]; edge_out=[]; pool_out=[]; cuts=[]; capacities=[]; rare=[]; failures=[]; stored=[]
    for i,k in enumerate(edge_ids):
        if status[k]!=7:continue
        pool=int(pools[i]); anchor=int(anchors[pool]); q=float(flow[anchor]/1296000)
        if q<=0:stored.append(int(k));continue
        start=int(points[offsets[i+1]-1]); level=float(levels[pool]); found=corridor(start,anchor,pool,level,labels,bed,max_cut=4.)
        cap=4.
        if found is None:found=corridor(start,anchor,pool,level,labels,bed,max_cut=6.);cap=6.
        if found is None:failures.append(int(k));continue
        zz=np.asarray(found)//bed.shape[1];xx=np.asarray(found)%bed.shape[1]; heights=np.asarray(bed[zz,xx],dtype='f8');maxcut=max(0.,float(np.max(heights-level+.05)))
        length=0.; peak=maxcut
        for a in range(len(found)-1):
            dz=abs(int(zz[a+1]-zz[a])); dx=abs(int(xx[a+1]-xx[a])); length+=30*(2**.5 if dz and dx else 1.)
            mid=(heights[a]+heights[a+1])*.5 if not dz or not dx else (heights[a]+heights[a+1]+bed[zz[a],xx[a+1]]+bed[zz[a+1],xx[a]])*.25
            peak=max(peak,float(mid-level+.05))
        width=float(section(np.array([q]))[0][0]); volume=max(0.,peak)*width*length
        paths.extend(found);positions.append(len(paths));edge_out.append(int(k));pool_out.append(pool);cuts.append(peak);capacities.append(volume);rare.append(cap>4)
    for name,v,dtype in [('corridor_offsets',positions,'i8'),('corridor_node_id',paths,'i8'),('corridor_edge_index',edge_out,'i8'),('corridor_pool_index',pool_out,'i8'),('corridor_cut_bound_m',cuts,'f8'),('corridor_capacity_bound_m3',capacities,'f8'),('corridor_rare_6m',rare,'?'),('corridor_failure_edges',failures,'i8'),('storage_terminal_edges',stored,'i8')]:np.save(out/(name+'.npy'),np.asarray(v,dtype=dtype))
    print(json.dumps(dict(corridors=len(edge_out),stored=len(stored),failures=len(failures),maxcut=max(cuts,default=0),rare=sum(rare),capacity_bound=sum(capacities)),indent=2),flush=True)
    return out


def reconcile(raw, q, kind, pools, levels, targets, rank, inlet_target, inlet_stage, *, section_override=None):
    """Produce one stage per physical node, anchored to corrected pool levels."""
    stages=np.asarray(raw,dtype='f8').copy(); wet_pool=(pools>=0)&np.isfinite(levels[np.maximum(pools,0)])
    stages[wet_pool]=levels[pools[wet_pool]]
    stages[kind==2]=0.
    for i,s in zip(inlet_target,inlet_stage):stages[i]=max(stages[i],s) if raw[i]>=levels[pools[i]] else levels[pools[i]]
    for i in np.argsort(rank):
        j=targets[i]
        if kind[i]==0 and j>=0 and np.isfinite(stages[j]):stages[i]=max(stages[i],stages[j])
    width,design=section(q) if section_override is None else section_override
    design=np.maximum(design,.05)
    beds=np.minimum(raw,stages-design); cut=raw-beds
    status=(~np.isfinite(stages)) | (cut>4.) | ((stages-raw)>6.)
    beds=np.maximum(beds,raw-4.)
    return stages,beds,width,status


def finish(root=ROOT):
    root=Path(root); prev=root/'native-network-v3';work=root/'native-network-v4-work';ev=root/'native-event-v3';d=root/'native-final-routing-v1/derived';terrain=root/'terrain-v3';out=root/'native-network-v4';out.mkdir(exist_ok=False);started=time.monotonic();load=lambda p:np.load(p,mmap_mode='r')
    ids=load(prev/'node_id.npy');edges=load(prev/'edge_nodes.npy');kind=load(prev/'node_kind.npy');raw=load(prev/'node_raw_bed_m.npy');pools=load(prev/'node_pool_index.npy');level=load(ev/'pool_level_m.npy')[2];q=np.asarray(load(ev/'node_water_m3.npy')[1][ids])/1296000;rank=load(root/'native-final-routing-v1/routing/rank.npy')[ids];bed=load(terrain/'bed_m.npy');status=np.array(load(prev/'edge_status.npy'));offsets=load(prev/'inlet_offsets.npy');points=load(prev/'inlet_node_id.npy');entry_edges=load(prev/'inlet_edge_index.npy');entry_pools=load(prev/'inlet_pool_index.npy')
    inlet_stage=[]; starts=[]; flatstages=[]; invalid=[]
    for i,k in enumerate(entry_edges):
        path=points[offsets[i]:offsets[i+1]]; ps=profile(path,float(level[entry_pools[i]]),bed,4096)
        if ps is None: invalid.append(int(k));ps=np.full(len(path),np.nan)
        starts.append(int(edges[k,1]));inlet_stage.append(float(ps[0]));flatstages.extend(ps)
    targets=np.full(len(ids),-1,dtype='i8');targets[edges[:,0]]=edges[:,1]
    # Sea terminal discharge is the sum at the saved ocean receiver.
    stage,nodebed,width,bad=reconcile(raw,q,kind,pools,level,targets,rank,starts,inlet_stage)
    for k in invalid:status[k]=2
    for k in load(work/'storage_terminal_edges.npy'):status[k]=10
    for k in load(work/'corridor_edge_index.npy'):status[k]=11
    # A previously known overflow cannot be shown if its corrected flow vanished.
    for k in np.flatnonzero(status==5):
        if q[edges[k,0]]<=0:status[k]=9
    # Recheck all original unmodified nonpool edge sections at midpoint.
    midraw=load(prev/'edge_midpoint_raw_m.npy'); midstage=(stage[edges[:,0]]+stage[edges[:,1]])*.5; depths=stage-nodebed;middepth=(depths[edges[:,0]]+depths[edges[:,1]])*.5;midbed=np.minimum(midraw,midstage-middepth)
    regular=(status==0);fail=regular & ((midraw-midbed>4)|(stage[edges[:,0]]+1e-8<stage[edges[:,1]])|bad[edges[:,0]]|bad[edges[:,1]])
    status[fail]=1
    for f in prev.glob('*.npy'):
        if f.name not in ('edge_status.npy','node_q_m3_s.npy','node_stage_m.npy','node_bed_m.npy','node_depth_m.npy','node_width_m.npy','node_status.npy','node_velocity_m_s.npy','inlet_stage_m.npy','edge_midpoint_bed_m.npy','lake_wet_mask.npy'):shutil.copyfile(f,out/f.name)
    for f in work.glob('*.npy'):shutil.copyfile(f,out/f.name)
    for name,value in [('edge_status',status),('node_q_m3_s',q),('node_stage_m',stage),('node_bed_m',nodebed),('node_depth_m',stage-nodebed),('node_width_m',width),('node_status',bad),('inlet_stage_m',np.asarray(flatstages)),('edge_midpoint_bed_m',midbed)]:np.save(out/(name+'.npy'),value)
    ocean=load(terrain/'ocean_mask.npy');labels=load(d/'pool_index.npy').reshape(bed.shape);z0,z1,x0,x1=1382,3049,1176,2843; lp=labels[z0:z1,x0:x1]; h=bed[z0:z1,x0:x1];wet=np.zeros(lp.shape,bool);valid=lp>=0;wet[valid]=np.isfinite(level[lp[valid]])&(h[valid]<level[lp[valid]]);wet &= ~ocean[z0:z1,x0:x1];np.save(out/'lake_wet_mask.npy',wet)
    m=json.loads((prev/'manifest.json').read_text(encoding='utf8'));m.update(schema='native-network-v4',event_product=str(ev),edge_status_counts={str(i):int(np.count_nonzero(status==i)) for i in range(12)},edge_status_meanings={'0':'bounded river','1':'section bound failure','2':'inlet failure','3':'marine continuation failure','4':'wet pool link','5':'corrected sill','7':'unresolved pool link','8':'bounded detour','9':'inactive overflow','10':'stored water termination','11':'bounded pool connecting corridor'},bad_shared_nodes=int(bad.sum()),recomputed_regular_failures=int(fail.sum()),runtime_seconds=time.monotonic()-started,limitations='Geometry approximation; candidate corridors require reconciliation audit after corrected levels.')
    tmp=out/'manifest.tmp';tmp.write_text(json.dumps(m,indent=2),encoding='utf8');os.replace(tmp,out/'manifest.json');print(json.dumps(m,indent=2),flush=True);return m
