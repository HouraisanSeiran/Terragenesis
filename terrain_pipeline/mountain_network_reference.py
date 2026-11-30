"""Read-only P0 river direction and cross-valley measurements on saved DEMs."""
import numpy as np
from numba import njit
from scipy.ndimage import map_coordinates


@njit(cache=True)
def boundary_censor(receiver, order, shape, valid=None):
    rows,cols=shape;bad=np.zeros(receiver.size,np.bool_)
    for i in range(receiver.size):
        z,x=divmod(i,cols);bad[i]=z==0 or x==0 or z==rows-1 or x==cols-1
        if valid is not None:
            for dz in range(-1,2):
                for dxx in range(-1,2):
                    zz=z+dz;xx=x+dxx
                    if 0<=zz<rows and 0<=xx<cols and not valid[zz,xx]:bad[i]=True
    for p in range(order.size-1,-1,-1):
        i=order[p];r=receiver[i]
        if 0<=r<receiver.size and r!=i:bad[r]|=bad[i]
    return bad


def quantiles(values):
    values=np.asarray(values);values=values[np.isfinite(values)]
    return dict(count=int(values.size),p10_p50_p90=np.percentile(values,[10,50,90]).tolist() if values.size else [])


def regularity(receiver, area_km2, main_upstream, shape, dx_m, dy_m, *, censored=None):
    """Length weighted directed circular variance in complete 20 km blocks.

    At confluences compare the two greatest-area channel donors, with incoming
    tangents measured up to 5 km upstream. No DEM or receiver is modified.
    """
    r=np.asarray(receiver).ravel();area=np.asarray(area_km2).ravel();cols=shape[1]
    bad=np.zeros(r.size,bool) if censored is None else censored
    ids=np.flatnonzero((r>=0)&(r<r.size)&(r!=np.arange(r.size))&(area>=1)&~bad)
    z,x=np.divmod(ids,cols);tz,tx=np.divmod(r[ids],cols);vx=(tx-x)*dx_m;vz=(tz-z)*dy_m;length=np.hypot(vx,vz)
    bx=np.floor(x*dx_m/20000).astype(int);bz=np.floor(z*dy_m/20000).astype(int);blocks=[]
    # Exclude incomplete outer blocks, identically for model and reference.
    nx=int(shape[1]*dx_m//20000);nz=int(shape[0]*dy_m//20000)
    for iz in range(nz):
        for ix in range(nx):
            use=(bx==ix)&(bz==iz)
            if not use.any():continue
            total=float(length[use].sum());vector=np.array([vx[use].sum(),vz[use].sum()])
            blocks.append(dict(block_xz=[ix,iz],channel_edges=int(use.sum()),length_m=total,circular_variance=float(1-np.linalg.norm(vector)/total)))
    incoming={}
    for i in ids:incoming.setdefault(int(r[i]),[]).append(int(i))
    angles=[];locations=[]
    for join,donors in incoming.items():
        if len(donors)<2:continue
        selected=sorted(donors,key=lambda i:area[i],reverse=True)[:2];vectors=[]
        for head in selected:
            i=head;distance=0.;seen=0
            while 0<=i<r.size and seen<10000:
                j=int(main_upstream[i])
                if j<0 or j>=r.size or j==i:break
                step=np.hypot((j%cols-i%cols)*dx_m,(j//cols-i//cols)*dy_m)
                if distance+step>5000:break
                distance+=step;i=j;seen+=1
            v=np.array([(join%cols-i%cols)*dx_m,(join//cols-i//cols)*dy_m]);vectors.append(v/max(np.linalg.norm(v),1e-9))
        angle=float(np.rad2deg(np.arccos(np.clip(np.dot(*vectors),-1,1))))
        angles.append(angle);locations.append(dict(join_cell=join,angle_deg=angle,donor_area_km2=[float(area[i]) for i in selected]))
    return dict(definition='D8, A>=1 km2, length-weighted directed circular variance in complete 20km blocks; two largest donor tangents traced <=5km upstream; boundary-contaminated paths removed',circular_variance=quantiles([v['circular_variance'] for v in blocks]),junction_angle_deg=quantiles(angles),blocks=blocks,junctions=locations)


@njit(cache=True)
def profile_sites(receiver, order, main_upstream, area_km2, censored, dx_m,dy_m,cols):
    distance=np.zeros(receiver.size,np.float32);sites=np.empty(receiver.size,np.int32);count=0
    for p in range(order.size-1,-1,-1):
        i=order[p];up=main_upstream[i]
        if 0<=up<receiver.size and up!=i:
            step=np.hypot((i%cols-up%cols)*dx_m,(i//cols-up//cols)*dy_m)
            distance[i]=distance[up]+step
            if area_km2[i]>=1000 and not censored[i] and int(distance[i]//5000)>int(distance[up]//5000):
                sites[count]=i;count+=1
    return sites[:count]


def cross_profiles(bed, receiver, main_upstream, area_km2, sites, dx_m,dy_m):
    """Identical metric cross-section rules on native SRTM and model grids."""
    rows,cols=bed.shape;records=[];samples=max(3,int(np.ceil(10000/min(dx_m,dy_m)))|1);offset=np.linspace(-5000,5000,samples);middle=samples//2
    for node in sites:
        z,x=divmod(int(node),cols);up=int(main_upstream[node]);down=int(receiver[node])
        if min(up,down)<0 or max(up,down)>=bed.size:continue
        tangent=np.array([(down%cols-up%cols)*dx_m,(down//cols-up//cols)*dy_m]);length=np.linalg.norm(tangent)
        if not length:continue
        normal=np.array([-tangent[1],tangent[0]])/length;xx=x+offset*normal[0]/dx_m;zz=z+offset*normal[1]/dy_m
        if xx.min()<1 or xx.max()>cols-2 or zz.min()<1 or zz.max()>rows-2:continue
        coords=np.array([zz,xx]);h=map_coordinates(bed,coords,order=1,mode='nearest');channel=float(bed[z,x])
        if not np.isfinite(h).all():continue
        gx=(map_coordinates(bed,[zz,xx+1],order=1)-map_coordinates(bed,[zz,xx-1],order=1))/(2*dx_m)
        gz=(map_coordinates(bed,[zz+1,xx],order=1)-map_coordinates(bed,[zz-1,xx],order=1))/(2*dy_m)
        slope=np.rad2deg(np.arctan(np.hypot(gx,gz)))
        if not np.isfinite(slope).all():continue
        valid=(h<=channel+20)&(slope<2)
        lo=hi=middle
        if valid[middle]:
            while lo>0 and valid[lo-1]:lo-=1
            while hi<samples-1 and valid[hi+1]:hi+=1
            half_step=(offset[1]-offset[0])/2
            width=float(min(5000.,offset[hi]+half_step)-max(-5000.,offset[lo]-half_step))
        else:width=0.
        censored=bool(valid[middle] and (lo==0 or hi==samples-1))
        walls=np.r_[slope[:lo],slope[hi+1:]]
        records.append(dict(cell=int(node),x_m=x*dx_m,z_m=z*dy_m,area_km2=float(area_km2[node]),floor_width_m=width,floor_width_censored=censored,depth_left_m=float(h[:middle+1].max()-channel),depth_right_m=float(h[middle:].max()-channel),depth_m=float(h.max()-channel),wall_slope_deg=quantiles(walls),valley_class='wide_floor' if width>=1000 else 'canyon',profile_offset_m=offset.tolist(),profile_elevation_m=h.tolist(),channel_elevation_m=channel))
    return records


def summarize_profiles(records):
    result={};edges=[1000,3000,10000,30000,100000,float('inf')]
    for name in ('wide_floor','canyon'):
        selected=[r for r in records if r['valley_class']==name];fit=[r for r in selected if r['floor_width_m']>0 and not r.get('floor_width_censored',False)]
        coeff=None
        if len(fit)>=3 and np.ptp(np.log([r['area_km2'] for r in fit]))>0:
            b,a=np.polyfit(np.log([r['area_km2'] for r in fit]),np.log([r['floor_width_m'] for r in fit]),1);coeff=dict(k_m_per_km2_power=float(np.exp(a)),b=float(b),count=len(fit))
        result[name]=dict(count=len(selected),zero_width_count=sum(r['floor_width_m']==0 for r in selected),censored_width_count=sum(r.get('floor_width_censored',False) for r in selected),width_m=quantiles([r['floor_width_m'] for r in selected]),depth_m=quantiles([r['depth_m'] for r in selected]),fit=coeff,bins=[dict(area_km2=[lo,hi if np.isfinite(hi) else None],width_m=quantiles([r['floor_width_m'] for r in selected if lo<=r['area_km2']<hi]),depth_m=quantiles([r['depth_m'] for r in selected if lo<=r['area_km2']<hi])) for lo,hi in zip(edges[:-1],edges[1:])])
    return result
