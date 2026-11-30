"""Opt-in bounded local S3b-L2 detail; no block FFT or priority flood."""
from dataclasses import dataclass
import numpy as np
from numba import njit
from scipy.ndimage import convolve1d, distance_transform_edt
from .drainage import _mix64
from .pyramid_parent_path_locks import _raster_locks

VERSION = 'global-hash-local-cut-s3bl2-r13'

@dataclass(frozen=True)
class LocalDetailParameters:
    spacing_m: float = 480.
    seed: int = 20260903
    noise_rms_m: float = 30.
    lowpass_width_m: float = 4000.
    breach_radius_m: float = 14000.
    channel_area_m2: float = 1e7


def global_noise(shape, origin, parameters):
    """Smooth value-noise octaves, evaluated solely at global metre positions."""
    p = parameters
    z, x = np.indices(shape, dtype=float)
    x = x*p.spacing_m + origin[0]
    z = z*p.spacing_m + origin[1]
    result = np.zeros(shape)
    weights = np.array([1., .5, .25])
    for octave, weight in enumerate(weights):
        wavelength = p.spacing_m * (8 / 2**octave)
        gx, gz = x/wavelength, z/wavelength
        ix, iz = np.floor(gx).astype('i8'), np.floor(gz).astype('i8')
        tx, tz = gx-ix, gz-iz
        tx, tz = tx*tx*(3-2*tx), tz*tz*(3-2*tz)
        value = np.zeros(shape)
        for dz in (0, 1):
            for dx in (0, 1):
                key = _mix64((ix+dx).view('u8') ^ _mix64((iz+dz).view('u8')) ^ np.uint64(p.seed+octave))
                noise = (key >> np.uint64(11)).astype(float)/2**53*2-1
                value += noise*(tx if dx else 1-tx)*(tz if dz else 1-tz)
        result += weight*value
    # Fixed analytic normalization; no block statistics affect amplitude.
    return result * p.noise_rms_m*np.sqrt(3/np.sum(weights**2))


def inherit_locks(parent, child_shape, child_origin, parameters):
    """Allow zero-drop hydraulic parent links; lakes inherit water surfaces."""
    from .drainage import accumulate_flow
    p = parameters
    hydraulic = np.asarray(parent.get('routing_bed_m', parent.get('routing_bed', parent['bed'])))
    area = accumulate_flow(parent['receiver'], parent['order'],
                           np.asarray(parent['land'], float).ravel()*parent['spacing_m']**2)
    pins, links, terminal = _raster_locks(hydraulic, parent['receiver'], area,
        parent['land'], np.asarray(parent['origin']), parent['spacing_m'],
        child_shape, np.asarray(child_origin), p.spacing_m, p.channel_area_m2)
    mask = np.isfinite(pins)
    ids = np.flatnonzero(mask.ravel() & ~terminal.ravel())
    bad = ids[(links[ids] < 0) | (pins.ravel()[ids] < pins.ravel()[np.maximum(links[ids], 0)])]
    if bad.size:
        raise ValueError(f'Hydraulic parent locks contain {bad.size} uphill or missing links')
    links[terminal.ravel() & mask.ravel()] = -1
    return pins, mask, links, terminal

@njit(cache=True)
def _local_cut(initial, locked, pins, nearest, distance, radius):
    rows, cols = initial.shape
    bed = initial.copy()
    failed = 0
    attempted = 0
    # Independent snapshot minima; min-composition of cuts is order independent.
    for z in range(rows):
        for x in range(cols):
            if locked[z,x]:continue
            level = initial[z,x]
            minimum = True
            for dz in range(-1,2):
                for dx in range(-1,2):
                    nz,nx=z+dz,x+dx
                    if 0<=nz<rows and 0<=nx<cols and initial[nz,nx]<level:minimum=False
            if not minimum:continue
            attempted += 1
            tz,tx=nearest[0,z,x],nearest[1,z,x]
            if distance[z,x]>radius or pins[tz,tx]>level:
                failed += 1
                continue
            steps=max(abs(tz-z),abs(tx-x))
            feasible=True
            for k in range(1,steps+1):
                zz=int(np.floor(z+(tz-z)*k/steps+.5));xx=int(np.floor(x+(tx-x)*k/steps+.5))
                target=level+(pins[tz,tx]-level)*k/steps
                if locked[zz,xx] and pins[zz,xx]>target:feasible=False
            if not feasible:
                failed+=1
                continue
            for k in range(1,steps):
                zz=int(np.floor(z+(tz-z)*k/steps+.5));xx=int(np.floor(x+(tx-x)*k/steps+.5))
                target=level+(pins[tz,tx]-level)*k/steps
                if not locked[zz,xx]:bed[zz,xx]=min(bed[zz,xx],target)
    return bed,attempted,failed

@njit(cache=True)
def _downhill(bed,locked,links):
    rows,cols=bed.shape
    receiver=np.full(bed.size,-1,np.int64)
    for z in range(rows):
        for x in range(cols):
            i=z*cols+x
            if locked[z,x]:receiver[i]=links[i];continue
            best=0.
            for dz in range(-1,2):
                for dx in range(-1,2):
                    zz,xx=z+dz,x+dx
                    if (dz or dx) and 0<=zz<rows and 0<=xx<cols:
                        slope=(bed[z,x]-bed[zz,xx])/np.sqrt(dx*dx+dz*dz)
                        if slope>best:best=slope;receiver[i]=zz*cols+xx
    return receiver


@njit(cache=True)
def _topological_order(receiver):
    n=receiver.size
    donors=np.zeros(n,np.int32)
    for i in range(n):
        if receiver[i]>=0:donors[receiver[i]]+=1
    queue=np.empty(n,np.int64)
    count=0
    for i in range(n):
        if donors[i]==0:queue[count]=i;count+=1
    head=0
    while head<count:
        i=queue[head];head+=1
        target=receiver[i]
        if target>=0:
            donors[target]-=1
            if donors[target]==0:queue[count]=target;count+=1
    return queue[:count][::-1].copy(),n-count


def build_local_detail(upsampled, origin, pins, locked, links, *, parameters):
    p=parameters
    up=np.asarray(upsampled,float)
    locked=np.asarray(locked,bool)
    if up.ndim!=2 or up.shape!=locked.shape or not np.isfinite(up).all():
        raise ValueError('Matching finite parent bed and locks required')
    width=max(1,int(round(p.lowpass_width_m/p.spacing_m)))
    if width%2==0:width+=1
    support=(width//2)*p.spacing_m+p.breach_radius_m
    if min(p.spacing_m,p.breach_radius_m)<=0 or support>=20000:
        raise ValueError('Combined local support must be below 20 km')
    initial=up+global_noise(up.shape,origin,p)
    initial[locked]=pins[locked]
    kernel=np.full(width,1./width)
    lowpass=convolve1d(convolve1d(initial,kernel,axis=0,mode='nearest'),kernel,axis=1,mode='nearest')
    correction=lowpass-up
    initial[~locked]-=correction[~locked]
    initial[locked]=pins[locked]
    if locked.any():
        distance,nearest=distance_transform_edt(~locked,sampling=p.spacing_m,return_indices=True)
        bed,attempted,failed=_local_cut(initial,locked,pins,nearest,distance,p.breach_radius_m)
    else:
        bed=initial.copy();attempted=0;failed=0
    receiver=_downhill(bed,locked,np.asarray(links))
    order,cyclic_cells=_topological_order(receiver)
    donors=np.flatnonzero(receiver>=0)
    report=dict(version=VERSION,local_support_m=support,attempted_minima=int(attempted),
        unconnected_minima=int(failed),unrouted_cells=int((receiver<0).sum()),
        uphill_edges=int((bed.ravel()[donors]<bed.ravel()[receiver[donors]]).sum()),
        maximum_cut_m=float(np.maximum(initial-bed,0).max()),maximum_fill_m=0.,
        cut_cells=int((bed<initial).sum()),locked_bitwise=np.array_equal(bed[locked],pins[locked]),
        whole_block_flood=False,flat_parent_edges_allowed=True,cyclic_cells=int(cyclic_cells))
    return dict(bed=bed,receiver=receiver,order=order,initial=initial,correction=correction,report=report)
