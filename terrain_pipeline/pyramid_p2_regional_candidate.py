"""Regional P2 tectonic strips and long-wavelength isostatic feedback."""
from dataclasses import dataclass
import numpy as np
from scipy.ndimage import gaussian_filter

from .pyramid_orogen_network import tectonic_orogen_network, PLATE_WARP
from .analytic_uplift_relief import value_noise

CUTOFF_M = 100_000.
# Gaussian half-amplitude point at a 100 km wavelength.
SIGMA_M = CUTOFF_M * np.sqrt(2*np.log(2))/(2*np.pi)
MIN_STRIP_LEN_M = 50_000.
MAX_STRIP_LEN_M = 400_000.
BASIN_UPLIFT_SHARE = 0.15
FEEDBACK_H0_M = 500.
FEEDBACK_DAMPING = 0.5
FEEDBACK_LOG_MIN = float(np.log(0.5))
FEEDBACK_LOG_MAX = float(np.log(2.0))


@dataclass(frozen=True)
class Strip:
    points: np.ndarray
    width_m: float
    spacing_m: float
    length_m: float
    belt: int
    row: int
    fast_subduction: bool


def _subdivide_polyline(points, max_length_m, gap_m):
    """Split an offset polyline whose actual arc length exceeds max_length_m."""
    arc = np.r_[0., np.cumsum(np.linalg.norm(np.diff(points, axis=0), axis=1))]
    total = float(arc[-1])
    if total <= max_length_m:
        return [(points, total)]
    count = int(np.ceil(total / max_length_m))
    use_gap = min(gap_m, 0.05 * total / count)
    piece = (total - (count - 1) * use_gap) / count
    out = []
    for k in range(count):
        a = k * (piece + use_gap)
        b = min(a + piece, total)
        q = np.linspace(a, b, max(3, int((b - a) / 8_000) + 1))
        sub = np.column_stack([np.interp(q, arc, points[:, j]) for j in range(2)])
        sub_len = float(np.linalg.norm(np.diff(sub, axis=0), axis=1).sum())
        out.append((sub, sub_len))
    return out


def strips_from_network(net, seed):
    """Parallel thrust-sheet segments follow the metric strike of each belt.

    Short residual segments (<50 km) are merged into an adjacent segment when
    that keeps length <=400 km, or dropped; offset curves longer than 400 km
    are re-segmented along actual arc length.
    """
    fast = set(net.get("fast_subduction_belt_ids", []))
    offsets = net["belt_offsets"]
    for belt, (a, b) in enumerate(zip(offsets[:-1], offsets[1:])):
        xy = net["belt_xz_m"][a:b]
        if len(xy) < 2:
            continue
        s = np.r_[0., np.cumsum(np.linalg.norm(np.diff(xy, axis=0), axis=1))]
        if s[-1] < 100_000:
            continue
        rng = np.random.default_rng([seed, belt, 581])
        width = float(np.median(net["belt_half_width_m"][a:b]))
        # The collision thickening zone determines available row count.
        gap = float(rng.uniform(75_000, 125_000))
        rows = 2 if belt in fast else int(np.clip(round(2 * width / gap), 2, 10))
        row_offsets = (np.arange(rows) - (rows - 1) / 2) * gap

        def sample(q):
            return np.column_stack([np.interp(q, s, xy[:, j]) for j in range(2)])

        for i, cross in enumerate(row_offsets):
            raw = []
            along = -float(rng.uniform(0, 170_000))
            while along < s[-1]:
                length = float(rng.uniform(100_000, 400_000))
                stop = min(along + length, s[-1])
                start = max(along, 0.)
                if stop > start:
                    raw.append([start, stop])
                along += length + float(rng.uniform(8_000, 28_000))
            cleaned = []
            for idx, (start, stop) in enumerate(raw):
                if (stop - start) < MIN_STRIP_LEN_M:
                    if cleaned and (stop - cleaned[-1][0]) <= MAX_STRIP_LEN_M:
                        cleaned[-1][1] = stop
                    elif (not cleaned and idx + 1 < len(raw)
                          and (raw[idx + 1][1] - start) <= MAX_STRIP_LEN_M):
                        raw[idx + 1][0] = start
                else:
                    cleaned.append([start, stop])
            for start, stop in cleaned:
                ss = np.linspace(start, stop, max(3, int((stop - start) / 8_000) + 1))
                tangent = sample(np.minimum(ss + 45_000, s[-1])) - sample(np.maximum(ss - 45_000, 0.))
                norm = np.linalg.norm(tangent, axis=1)
                tangent /= np.maximum(norm[:, None], 1.)
                normal = np.column_stack((-tangent[:, 1], tangent[:, 0]))
                stagger = float(rng.uniform(-12_000, 12_000))
                centre = sample(ss) + normal * (cross + stagger)
                actual = float(rng.uniform(20_000, 60_000))
                split_gap = float(rng.uniform(8_000, 24_000))
                for sub_pts, sub_len in _subdivide_polyline(centre, MAX_STRIP_LEN_M, split_gap):
                    if sub_len < MIN_STRIP_LEN_M:
                        continue
                    yield Strip(sub_pts, actual, gap, sub_len, belt, i, belt in fast)


def raster_strips(strips, origin, shape, dx, land, crust):
    """Rasterize each finite metric polyline and feather only its margins."""
    result=np.zeros(shape,dtype=np.float32)
    records=[]
    x=origin[0]+np.arange(shape[1])*dx
    z=origin[1]+np.arange(shape[0])*dx
    for stripe in strips:
        radius=stripe.width_m/2
        points=stripe.points
        lo=points.min(axis=0)-radius
        hi=points.max(axis=0)+radius
        if hi[0]<x[0] or lo[0]>x[-1] or hi[1]<z[0] or lo[1]>z[-1]:
            continue
        xs=slice(*x.searchsorted([lo[0],hi[0]],side="left"))
        zs=slice(*z.searchsorted([lo[1],hi[1]],side="left"))
        if xs.start==xs.stop or zs.start==zs.stop:
            continue
        xx=x[xs][None,:]
        zz=z[zs][:,None]
        dist=np.full((zz.size,xx.size),np.inf,dtype=np.float32)
        # Exact perpendicular distance to polyline, evaluated in local bounding rectangles.
        for a,b in zip(points[:-1],points[1:]):
            v=b-a
            norm=float(v@v)
            if not norm:
                continue
            t=np.clip(((xx-a[0])*v[0]+(zz-a[1])*v[1])/norm,0,1)
            np.minimum(dist,np.hypot(xx-a[0]-v[0]*t,zz-a[1]-v[1]*t),out=dist)
        band=np.clip((1-dist/radius)/.25,0,1)
        band*=land[zs,xs] & (crust[zs,xs]>35.1)
        if not band.any():
            continue
        np.maximum(result[zs,xs],band,out=result[zs,xs])
        records.append(dict(belt=stripe.belt,row=stripe.row,fast_subduction=stripe.fast_subduction,
                            width_km=stripe.width_m/1000,center_spacing_km=stripe.spacing_m/1000,
                            sampled_span_km=float(np.linalg.norm(np.diff(points,axis=0),axis=1).sum()/1000),
                            designed_length_km=stripe.length_m/1000,
                            covered_land_cells=int(np.count_nonzero(band))))
    return result,records


def build_region(seed, origin, shape, dx, historical, *, basin_uplift_share=BASIN_UPLIFT_SHARE):
    if not (0.10 <= basin_uplift_share <= 0.20):
        raise ValueError("Rule 9 requires intermontane basin uplift share in [0.10, 0.20]")
    end=tuple(o+(n-1)*dx for o,n in zip(origin,shape[::-1]))
    net,meta,field=tectonic_orogen_network(seed,(*origin,*end),plate_warp=PLATE_WARP)
    crust=field.sample(origin,shape,dx)
    land=historical["land"]
    strips,records=raster_strips(strips_from_network(net,seed),origin,shape,dx,land,crust.thickness_km)
    base=historical["floor"].copy()
    rift=crust.rift_m
    floor=np.where(land,base+rift,base).astype(np.float32)
    target=np.where(land,base+crust.isostasy_m+crust.mantle_uplift_m+crust.hotspot_uplift_m+rift,base).astype(np.float32)
    # The initial long-wave surface follows crustal buoyancy; the valley floor
    # remains free to erode below that surface.
    initial=target.copy()
    # Keep absolute coordinate bedrock variation; do not inherit the previous
    # broad noise-driven uplift or the old plateau noise.
    rock=np.empty(shape,np.float32)
    x=np.asarray(origin[0]+np.arange(shape[1])*dx)
    for row in range(0,shape[0],64):
        z=np.asarray(origin[1]+np.arange(row,min(row+64,shape[0]))*dx)
        xx,zz=np.meshgrid(x,z)
        rock[row:row+len(z)]=np.exp(.35*value_noise(xx,zz,24_000,seed,"p2-rock-1")
                                    +.15*value_noise(xx,zz,9_000,seed,"p2-rock-2"))
    rock*=1-.55*crust.hard_cap
    # Thrust strips carry peak compressional uplift; intermontane basins inside
    # the thickened zone retain 10-20% (Rule 9) so basins are neither flat nor
    # unreachable by multiplicative isostatic feedback.
    thick_drive=np.clip((crust.thickness_km-35.)/10.,0.,1.8)
    compressional=(basin_uplift_share+(1.-basin_uplift_share)*strips)*thick_drive
    uplift=(compressional
            + .2*crust.mantle_uplift_m/1200 + .35*crust.hotspot_uplift_m/1550)*land
    out=dict(floor=floor,initial=initial,land=land,uplift=uplift.astype(np.float32),rock=rock,target=target,
             strips=strips,thickness=crust.thickness_km,isostasy=crust.isostasy_m,
             mantle=crust.mantle_uplift_m,hotspot=crust.hotspot_uplift_m,rift=rift)
    summary=dict(network_identity=meta["identity"],plate_grid=dict(meta["plate_grid"], shape_zx=list(map(int,meta["plate_grid"]["shape_zx"]))),belt_count=len(net["belt_class"]),
                 fast_subduction_ids=list(map(int,net.get("fast_subduction_belt_ids",[]))),
                 basin_uplift_share=float(basin_uplift_share),
                 strip_records=records,land_strip_fraction=float(np.mean(strips[land]>0)),
                 thickened_land_fraction=float(np.mean(crust.thickness_km[land]>35.1)),
                 crust_thickness_percentiles_km=np.percentile(crust.thickness_km[land],[50,90,99]).tolist(),
                 crust_isostasy_p95_m=float(np.percentile(crust.isostasy_m[land],95)),
                 interior_mantle_max_m=float(crust.mantle_uplift_m[land].max()),
                 interior_hotspot_max_m=float(crust.hotspot_uplift_m[land].max()),
                 region_rift_min_m=float(rift[land].min()))
    return out,summary


def lowpass_land(values, land, dx):
    weight=gaussian_filter(land.astype(np.float32),SIGMA_M/dx,mode="nearest")
    numerator=gaussian_filter(np.where(land,values,0).astype(np.float32),SIGMA_M/dx,mode="nearest")
    return numerator/np.maximum(weight,1e-7)


def isostatic_feedback(uplift,target,bed,land,dx,*,h0_m=FEEDBACK_H0_M,damping=FEEDBACK_DAMPING):
    low_target=lowpass_land(target,land,dx)
    low_bed=lowpass_land(bed,land,dx)
    residual=low_bed[land]-low_target[land]
    # Rule 8 (2026-11-27): damped log-space ratio; clip BEFORE low-pass, then exp.
    log_ratio=np.zeros(bed.shape,np.float32)
    num=np.maximum(low_target[land]+h0_m,1.)
    den=np.maximum(low_bed[land]+h0_m,1.)
    log_ratio[land]=damping*np.log(num/den)
    np.clip(log_ratio,FEEDBACK_LOG_MIN,FEEDBACK_LOG_MAX,out=log_ratio)
    log_ratio_low=lowpass_land(log_ratio,land,dx)
    multiplier=np.where(land,np.exp(log_ratio_low),1.).astype(np.float32)
    corrected=(uplift*multiplier).astype(np.float32)
    metrics=dict(rms_m=float(np.sqrt(np.mean(residual**2))),median_error_m=float(np.median(residual)),
                 p90_absolute_error_m=float(np.percentile(abs(residual),90)),
                 relative_rms=float(np.sqrt(np.mean(residual**2))/np.sqrt(np.mean(low_target[land]**2))),
                 multiplier_p10_p50_p90=np.percentile(multiplier[land],[10,50,90]).tolist(),
                 multiplier_min_max=[float(multiplier[land].min()),float(multiplier[land].max())],
                 h0_m=float(h0_m),damping=float(damping),
                 log_clip_bounds=[FEEDBACK_LOG_MIN,FEEDBACK_LOG_MAX])
    return corrected,metrics
