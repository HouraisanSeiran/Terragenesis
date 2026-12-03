"""Optional P5 lateral grading over the fixed R3 drainage graph."""
import numpy as np
from numba import njit
from scipy import ndimage
from scipy.spatial import cKDTree


@njit(cache=True)
def preserve_drainage(base, candidate, receiver, order, dry):
    """Revert conflicting cuts/fills using one upstream and one downstream pass."""
    for i in order[::-1]:
        j = receiver[i]
        if j >= 0 and dry[i] and dry[j] and candidate[i] < candidate[j]:
            if candidate[j] > base[j]:
                candidate[j] = base[j]
    for i in order:
        j = receiver[i]
        if j >= 0 and dry[i] and dry[j] and candidate[i] < candidate[j]:
            if candidate[i] < base[i]:
                candidate[i] = base[i]


@njit(cache=True)
def drains_through_upland(receiver, order, upland):
    out = np.zeros(len(receiver), dtype=np.bool_)
    for i in order:
        j = receiver[i]
        if j >= 0:
            out[i] = upland[j] or out[j]
    return out


def nearest_in_catchment(seed, candidates, owner, spacing):
    cols = seed.shape[1]
    seeds = np.flatnonzero(seed)
    cells = np.flatnonzero(candidates)
    distance = np.full(seed.size, np.inf)
    node = np.zeros(seed.size, dtype=np.int32)
    seeds = seeds[np.argsort(owner[seeds], kind='stable')]
    cells = cells[np.argsort(owner[cells], kind='stable')]
    keys = np.unique(owner[seeds])
    seed_bnds = np.searchsorted(owner[seeds], np.r_[keys, owner[seeds[-1]] + 1]) if seeds.size else [0]
    cell_owner = owner[cells]
    for key, a, b in zip(keys, seed_bnds, seed_bnds[1:]):
        left, right = np.searchsorted(cell_owner, [key, key+1])
        indices = cells[left:right]
        if not indices.size:
            continue
        targets = seeds[a:b]
        points = np.column_stack(np.divmod(targets, cols))
        queries = np.column_stack(np.divmod(indices, cols))
        dist, position = cKDTree(points).query(queries)
        node[indices] = targets[position]
        distance[indices] = dist*spacing
    return distance.reshape(seed.shape), node.reshape(seed.shape)


def grade(bed, land, lake, fixed, low, area, flow, kind, receiver, order,
          owner, spacing, upland):
    dry = land & ~lake
    shape = bed.shape
    main = (area >= 1e9).reshape(shape)
    rec = receiver.reshape(shape)
    downstream = np.maximum(receiver, 0)
    downstream_live = dry.ravel()[downstream].reshape(shape)
    downstream_bed = bed.ravel()[downstream].reshape(shape)
    downstream_of_front = ~drains_through_upland(receiver, order, upland.ravel()).reshape(shape)
    eligible = low & dry & ~fixed & downstream_of_front
    seed = (main & eligible & (flow >= 5).reshape(shape) &
            (rec >= 0) & downstream_live & (bed > downstream_bed))
    distance, node = nearest_in_catchment(seed, eligible, owner, spacing)
    kind_near = kind[node]
    log_q = np.log(np.maximum(flow[node], 1.e-6))
    width = np.interp(log_q, np.log([10, 30, 100, 300, 1000]),
                      [8.44, 8.44, 10.31, 11, 11])
    width[kind_near == 1] = 30.
    half = width * 500.
    corridor = eligible & (distance < half)
    target = bed.ravel()[node] + np.where(kind_near == 1, 1., 2.) + .0003 * np.where(corridor, distance, 0.)
    delta = target - bed
    refused = corridor & ~main & (np.abs(delta) > 50)
    allowed = corridor & ~refused
    taper = np.clip((half - distance) / (2 * spacing), 0., 1.)
    # A land/owner/eligibility boundary also tapers inward, including area holes.
    taper = np.minimum(taper, np.clip(
        (ndimage.distance_transform_edt(allowed) - .5) / 2., 0., 1.))
    proposed = (bed + np.where(allowed & ~main, delta*taper**2*(3-2*taper), 0.)).astype(bed.dtype)
    candidate = proposed.copy()
    preserve_drainage(bed.ravel(), candidate.ravel(), receiver, order, dry.ravel())
    return (candidate, corridor, np.where(corridor, kind_near, 0).astype('u1'),
            refused, proposed, seed)
