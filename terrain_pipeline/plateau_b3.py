"""Optional conservative plateau outline and along-rim variation on the b4 atlas."""
from heapq import heappop, heappush
from hashlib import sha256
from pathlib import Path

import numpy as np
from scipy import ndimage as ndi

from .analytic_uplift_relief import value_noise
from .plateau_atlas import ALGORITHM, PlateauAtlas, edge_distance

CATEGORY = "A"
VERSION = "b3-plateau-v1"
WAVELENGTH_M = (96_000., 48_000., 24_000., 12_000., 6_000., 3_000.)
AMPLITUDE_M = tuple(6500. * 2 ** (-.755*i) for i in range(len(WAVELENGTH_M)))
RIM_WAVELENGTH_M = (150_000., 85_000., 48_000., 30_000.)


def _select(own, valid, score):
    wanted = int(np.count_nonzero(own))
    cells = np.flatnonzero(valid)
    rank = cells[np.lexsort((cells, -score.ravel()[cells]))]
    selected = np.zeros_like(own)
    selected.ravel()[rank[:wanted]] = True
    if ndi.label(selected)[1] == 1:
        return selected
    # Maximum-priority growth from a retained original cell. Since the
    # original 4-connected area is valid, at least 'wanted' cells are reachable.
    start = int(rank[np.flatnonzero(own.ravel()[rank])[0]])
    frontier = [(-float(score.flat[start]), start)]
    seen = ~valid.copy()
    seen.flat[start] = True
    nr, nc = own.shape
    selected.fill(False)
    for _ in range(wanted):
        _, i = heappop(frontier)
        selected.flat[i] = True
        r,c = divmod(i,nc)
        for j in (i-nc if r else -1, i+nc if r+1<nr else -1, i-1 if c else -1, i+1 if c+1<nc else -1):
            if j >= 0 and not seen.flat[j]:
                seen.flat[j] = True
                heappush(frontier, (-float(score.flat[j]), j))
    return selected


def _expand(a):
    return a.repeat(3, axis=0).repeat(3, axis=1)


def _shape_atlas(atlas, progress):
    dx = atlas.spacing_m / 3
    if dx != 960.:
        raise ValueError("B3 atlas requires a 2880 m b4 source raster")
    origin = tuple(v - dx for v in atlas.origin_m)
    labels = _expand(atlas.labels)
    land = _expand(atlas.land)
    boxes = ndi.find_objects(atlas.labels)
    altered, clipped = [], []
    # The score includes all wavelengths; the outer band lies beyond twice
    # their maximum summed displacement and is fixed for complete components.
    margin = int(np.ceil(2*sum(AMPLITUDE_M)/dx))+4
    for key, coarse in enumerate(boxes, 1):
        if coarse is None:
            continue
        if any(sl.start == 0 or sl.stop == n for sl,n in zip(coarse, atlas.labels.shape)):
            clipped.append(key)
        crop = tuple(slice(max(0,3*q.start-margin),min(n,3*q.stop+margin))
                     for q,n in zip(coarse,labels.shape))
        dest = labels[crop]
        own = dest == key
        occupied = (dest > 0) & ~own
        # The not-yet-processed original identities are still present in dest,
        # and moved earlier identities reserve their new occupied cells.
        valid = (land[crop] & ~ndi.binary_dilation(occupied)) | own
        pinned = np.zeros(own.shape,bool)
        for axis, q in enumerate(crop):
            for stop in (False, True):
                if (q.stop == labels.shape[axis]) if stop else (q.start == 0):
                    idx = [slice(None),slice(None)]
                    idx[axis] = -1 if stop else 0
                    pinned[tuple(idx)] = True
        score = ndi.distance_transform_edt(own).astype("f4")
        score -= ndi.distance_transform_edt(~own).astype("f4")
        # Remove the 2880 m staircase before displacing the fine contour.
        score = ndi.gaussian_filter(score, .9)
        x = origin[0] + np.arange(crop[1].start,crop[1].stop)*dx
        z = origin[1] + np.arange(crop[0].start,crop[0].stop)*dx
        for r in range(0,score.shape[0],128):
            xx,zz = np.meshgrid(x,z[r:r+128])
            for i,(wave,amp) in enumerate(zip(WAVELENGTH_M,AMPLITUDE_M)):
                score[r:r+128] += (amp/dx * value_noise(xx,zz,wave,atlas.world_seed,
                                                        f"b3-plateau-edge-{i}")).astype("f4")
        valid[pinned] = own[pinned]
        score[pinned & own] = np.finfo("f4").max
        selected = _select(own, valid, score)
        if not np.array_equal(selected[pinned], own[pinned]):
            selected = own
        if not np.array_equal(selected, own):
            altered.append(key)
        dest[own] = 0
        dest[selected] = key
        if progress:
            progress(f"B3a ID {key}/{len(boxes)}")
    return labels, land, dx, origin, altered, clipped


def _rims(labels, dx, seed, origin):
    import contourpy
    profile = np.full(labels.shape, 255, dtype=np.uint8)
    report = []
    for key, box in enumerate(ndi.find_objects(labels), 1):
        if box is None:
            continue
        own = labels[box] == key
        paths = contourpy.contour_generator(z=np.pad(own,1).astype("f4")).lines(.5)
        edge_weights = np.full(own.shape, -1., dtype="f4")
        for i, path in enumerate(paths):
            cells = path[:-1]-1.
            arc_vectors = np.diff(path, axis=0)*dx
            segment = np.hypot(*arc_vectors.T)
            length = float(segment.sum())
            if length < 2*dx:
                continue
            s = np.r_[0.,np.cumsum(segment[:-1])]
            # Stable arc origin for a given fixed world atlas. Periodic
            # harmonics are snapped to whole cycles for a continuous seam.
            base = sha256(repr((seed, key, i, origin, box)).encode()).digest()
            noise = np.zeros(len(s))
            for k,(wave,amp) in enumerate(zip(RIM_WAVELENGTH_M,(1.,.65,.40,.24))):
                phase = int.from_bytes(base[4*k:4*k+4],"little") / 2**32
                noise += amp*np.cos(2*np.pi*(max(1, round(length/wave))*s/length + phase))
            median, low, high = np.quantile(noise,[.45,.13,.87])
            weight = np.clip(.5 + .5*(noise-median)/max(high-median,median-low,1e-10), 0., 1.)
            # Contour mid-edges touch one interior lattice centre. Keep the
            # strongest contribution at concave and convex shared corners.
            a,b = np.floor(cells).astype(int).T
            a,b = b,a
            for rr,cc in ((a,b),(a+1,b),(a,b+1)):
                ok = (rr>=0)&(rr<own.shape[0])&(cc>=0)&(cc<own.shape[1])
                use = np.flatnonzero(ok)
                use = use[own[rr[use],cc[use]] & (np.hypot(rr[use]-cells[use,1],cc[use]-cells[use,0]) <= .51)]
                np.maximum.at(edge_weights,(rr[use],cc[use]),weight[use])
            active = weight >= .5
            report.append(dict(plateau_id=key, contour=i, length_m=length,
                               strong_fraction=float(segment[active].sum()/length)))
        if np.any(edge_weights>=0):
            indices = ndi.distance_transform_edt(edge_weights<0,return_distances=False,return_indices=True)
            weight = edge_weights[tuple(indices)]
            view = profile[box]
            view[own] = np.rint(weight[own]*255).astype(np.uint8)
    return profile, report


def _distance(labels, dx):
    out = np.empty(labels.shape,np.uint16)
    tile, halo = 768, int(np.ceil(15_000./dx))+1
    for r in range(0,labels.shape[0],tile):
        for c in range(0,labels.shape[1],tile):
            r1,c1 = min(r+tile,labels.shape[0]), min(c+tile,labels.shape[1])
            rb,cb = max(0,r-halo),max(0,c-halo)
            re,ce = min(labels.shape[0],r1+halo),min(labels.shape[1],c1+halo)
            dist = edge_distance(labels[rb:re,cb:ce],dx)
            out[r:r1,c:c1] = np.rint(dist[r-rb:r1-rb,c-cb:c1-cb]).astype("u2")
    return out


def prepare_b3_atlas(b4_path, *, rim_variation=False, progress=None):
    """Build/cache a fine atlas derived from one exact b4 atlas."""
    from .planning_construction import _atomic_npz
    import json

    b4_path=Path(b4_path)
    with b4_path.open("rb") as src:
        source_sha = __import__("hashlib").file_digest(src,"sha256").hexdigest()
    path=b4_path.with_name(f"{VERSION}-{source_sha[:20]}-{'ab' if rim_variation else 'a'}.npz")
    if path.is_file():
        return path
    if rim_variation:
        a_path = prepare_b3_atlas(b4_path, progress=progress)
        atlas = PlateauAtlas.load(a_path)
        labels, land, dx, origin = atlas.labels, atlas.land, atlas.spacing_m, atlas.origin_m
        distance = atlas.inside_m
        rim_profile, audit = _rims(labels,dx,atlas.world_seed,origin)
        extra = dict(rim_profile=rim_profile, rim_audit_json=json.dumps(audit))
    else:
        atlas = PlateauAtlas.load(b4_path)
        labels, land, dx, origin, altered, clipped = _shape_atlas(atlas,progress)
        distance = _distance(labels,dx)
        extra = dict(changed=np.asarray(altered,dtype="i4"), clipped=np.asarray(clipped,dtype="i4"))
    _atomic_npz(path,algorithm=ALGORITHM,world_seed=atlas.world_seed,origin_m=origin,spacing_m=dx,
                labels=labels,land=land,inside_m=distance,b4_sha256=source_sha,b3_version=VERSION,**extra)
    return path

