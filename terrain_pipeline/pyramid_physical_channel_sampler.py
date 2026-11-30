"""Bounded physical-node sampling for opt-in channel geometry.

Reuses the production mesh's 256-cell / 8-cell halo Delaunay contract.
At most eight local triangulations are cached; no whole-region Qhull allocation.
"""
from collections import OrderedDict
import hashlib
import json
import pickle
from pathlib import Path
import numpy as np
from scipy.spatial import Delaunay,cKDTree

class PhysicalNodeSampler:
    def __init__(self,shape,node_x_m,node_z_m,origin_m,spacing_m,*,cache_dir=None):
        self.shape=tuple(shape);self.x=np.asarray(node_x_m).reshape(shape);self.z=np.asarray(node_z_m).reshape(shape)
        self.origin=np.asarray(origin_m);self.spacing=float(spacing_m);self.cache=OrderedDict()
        self.cache_dir=None
        if cache_dir is not None:
            digest=hashlib.sha256()
            digest.update(np.ascontiguousarray(self.x).tobytes());digest.update(np.ascontiguousarray(self.z).tobytes())
            identity=dict(node_coordinates_sha256=digest.hexdigest(),shape=list(self.shape),origin=self.origin.tolist(),spacing_m=self.spacing,contract='Delaunay-256core-8halo-circumradius2cell; scipy-pickle-transform-initialized')
            key=hashlib.sha256(json.dumps(identity,sort_keys=True).encode()).hexdigest()
            self.cache_dir=Path(cache_dir)/key;self.cache_dir.mkdir(parents=True,exist_ok=True)
            (self.cache_dir/'identity.json').write_text(json.dumps(identity,indent=2)+'\n',encoding='utf8')
    def _tile(self,tz,tx):
        key=(int(tz),int(tx))
        if key in self.cache:
            self.cache.move_to_end(key);return self.cache[key]
        path=None if self.cache_dir is None else self.cache_dir/f'tile-{key[0]}-{key[1]}.pkl'
        if path is not None and path.exists():
            with path.open('rb') as stream:value=pickle.load(stream)
            self.cache[key]=value
            while len(self.cache)>8:self.cache.popitem(last=False)
            return value
        z0=max(0,key[0]*256-8);z1=min(self.shape[0],(key[0]+1)*256+8)
        x0=max(0,key[1]*256-8);x1=min(self.shape[1],(key[1]+1)*256+8)
        xx=self.x[z0:z1,x0:x1];zz=self.z[z0:z1,x0:x1];offset=np.array([xx.flat[0],zz.flat[0]])
        points=np.column_stack((xx.ravel(),zz.ravel()))-offset
        ids=(np.arange(z0,z1)[:,None]*self.shape[1]+np.arange(x0,x1)[None,:]).ravel()
        triangulation=Delaunay(points)
        # Persist the fully initialized transform, avoiding lazy small-matrix
        # inversion on every restored tile or first query.
        _=triangulation.transform
        value=(triangulation,cKDTree(points),ids,offset)
        if path is not None:
            temporary=path.with_suffix('.partial')
            with temporary.open('wb') as stream:pickle.dump(value,stream,protocol=5)
            temporary.replace(path)
        self.cache[key]=value
        while len(self.cache)>8:self.cache.popitem(last=False)
        return value
    def __call__(self,field,points,*,nearest=False):
        points=np.asarray(points,dtype=float);native=np.rint((points-self.origin)/self.spacing).astype(int)
        tz=np.clip(native[:,1],0,self.shape[0]-1)//256;tx=np.clip(native[:,0],0,self.shape[1]-1)//256
        keys=tz*((self.shape[1]+255)//256)+tx;result=np.empty(len(points),dtype=np.asarray(field).dtype if nearest else float)
        flat=np.asarray(field).ravel()
        for key in np.unique(keys):
            use=np.flatnonzero(keys==key);tri,tree,ids,offset=self._tile(tz[use[0]],tx[use[0]])
            query=points[use]-offset;distance,node=tree.query(query)
            if nearest:result[use]=flat[ids[node]];continue
            simplex=tri.find_simplex(query);exact=distance<1e-7
            if np.any((simplex<0)&~exact):raise ValueError('Physical sample outside source mesh convex hull')
            safe=np.maximum(simplex,0);transform=tri.transform[safe];first=np.einsum('nij,nj->ni',transform[:,:2],query-transform[:,2]);weights=np.column_stack((first,1-first.sum(axis=1)))
            vertices=tri.simplices[safe]
            # Same circumradius bound as original production adjacency.
            triangle=tri.points[vertices];a=triangle[:,1]-triangle[:,0];b=triangle[:,2]-triangle[:,0];cross=abs(a[:,0]*b[:,1]-a[:,1]*b[:,0]);product=np.linalg.norm(a,axis=1)*np.linalg.norm(b,axis=1)*np.linalg.norm(a-b,axis=1)
            if np.any((product>4*self.spacing*cross)&~exact):raise ValueError('Physical sample lies outside bounded production triangles')
            result[use]=np.sum(flat[ids[vertices]]*weights,axis=1);result[use[exact]]=flat[ids[node[exact]]]
        return result
