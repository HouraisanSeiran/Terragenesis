"""Explicit S3b-L parent-edge locks and raise-only epsilon priority flood.

No default entry point imports this experiment. Parent graph, not child flow
accumulation, determines the immutable river path and its elevations.
"""
from heapq import heappop, heappush

import numpy as np
from numba import njit

VERSION = "parent-edge-locks-s3bl-r12"


@njit(cache=True)
def _raster_locks(parent_bed, parent_receiver, parent_area, parent_land,
                  parent_origin, parent_dx, child_shape, child_origin, child_dx,
                  threshold):
    rows, cols = child_shape
    heights = np.full(rows*cols, np.inf, np.float64)
    links = np.full(rows*cols, -2, np.int64)
    terminals = np.zeros(rows*cols, np.bool_)
    parent_cols = parent_bed.shape[1]
    # First rasterize every edge and resolve shared cells by the required min.
    for p in range(parent_bed.size):
        r = parent_receiver[p]
        if not parent_land.ravel()[p] or parent_area[p] < threshold or r < 0:
            continue
        z0 = int(np.floor((parent_origin[1]+(p//parent_cols)*parent_dx-child_origin[1])/child_dx+.5))
        x0 = int(np.floor((parent_origin[0]+(p%parent_cols)*parent_dx-child_origin[0])/child_dx+.5))
        z1 = int(np.floor((parent_origin[1]+(r//parent_cols)*parent_dx-child_origin[1])/child_dx+.5))
        x1 = int(np.floor((parent_origin[0]+(r%parent_cols)*parent_dx-child_origin[0])/child_dx+.5))
        dx, dz = abs(x1-x0), abs(z1-z0)
        count = max(dx, dz)
        if count == 0:
            continue
        sx, sz = (1 if x1>x0 else -1), (1 if z1>z0 else -1)
        err = dx-dz
        x, z = x0, z0
        for step in range(count+1):
            if 0 <= x < cols and 0 <= z < rows:
                i = z*cols+x
                # A+t*(B-A) can erase a subnormal endpoint B when A is large.
                # Convex weights retain the exact parent endpoints as required.
                t = step/count
                value = (1-t)*np.float64(parent_bed.ravel()[p])+t*np.float64(parent_bed.ravel()[r])
                heights[i] = min(heights[i], value)
                if x in (0, cols-1) or z in (0, rows-1):
                    terminals[i] = True
                if step == count and parent_receiver[r] < 0:
                    terminals[i] = True
            e2 = 2*err
            if e2 > -dz:
                err -= dz
                x += sx
            if e2 < dx:
                err += dx
                z += sz
    # Repeat directed edges, choosing the lowest prescribed successor at joins.
    for p in range(parent_bed.size):
        r = parent_receiver[p]
        if not parent_land.ravel()[p] or parent_area[p] < threshold or r < 0:
            continue
        z0 = int(np.floor((parent_origin[1]+(p//parent_cols)*parent_dx-child_origin[1])/child_dx+.5))
        x0 = int(np.floor((parent_origin[0]+(p%parent_cols)*parent_dx-child_origin[0])/child_dx+.5))
        z1 = int(np.floor((parent_origin[1]+(r//parent_cols)*parent_dx-child_origin[1])/child_dx+.5))
        x1 = int(np.floor((parent_origin[0]+(r%parent_cols)*parent_dx-child_origin[0])/child_dx+.5))
        dx, dz = abs(x1-x0), abs(z1-z0)
        sx, sz = (1 if x1>x0 else -1), (1 if z1>z0 else -1)
        err = dx-dz
        x, z = x0, z0
        for _ in range(max(dx, dz)):
            px, pz = x, z
            e2 = 2*err
            if e2 > -dz:
                err -= dz
                x += sx
            if e2 < dx:
                err += dx
                z += sz
            if 0 <= px < cols and 0 <= pz < rows:
                i = pz*cols+px
                if 0 <= x < cols and 0 <= z < rows:
                    j = z*cols+x
                    if links[i] < 0 or heights[j] < heights[links[i]]:
                        links[i] = j
                else:
                    terminals[i] = True
    return heights.reshape(child_shape), links, terminals.reshape(child_shape)


def inherit_parent_paths(parent, *, child_shape, child_origin, child_spacing,
                         threshold_m2=1e7):
    """Bresenham paths, nearest centres, float64 pins and a pre-solve audit.

    Parent float32 one-ULP drops need float64 to retain inserted midpoints.
    """
    from .drainage import accumulate_flow
    bed = np.asarray(parent['bed'])
    r, order = np.asarray(parent['receiver']), np.asarray(parent['order'])
    # The saved r11 area is the last integration graph, so recompute on final r.
    area = accumulate_flow(r, order, np.full(bed.size, float(parent['spacing_m'])**2))
    h, links, terminal = _raster_locks(
        bed, r, area, np.asarray(parent['land']), np.asarray(parent['origin']),
        float(parent['spacing_m']), child_shape, np.asarray(child_origin),
        float(child_spacing), threshold_m2)
    mask = np.isfinite(h)
    terminal |= mask & ~np.asarray(parent.get('child_land', np.ones(child_shape, bool)))
    ids = np.flatnonzero(mask.ravel() & ~terminal.ravel())
    valid = links[ids] >= 0
    valid[valid] &= h.ravel()[ids[valid]] > h.ravel()[links[ids[valid]]]
    bad = ids[~valid]
    links[terminal.ravel() & mask.ravel()] = -1
    report = dict(locked_cells=int(mask.sum()), invalid_locked_cells=int(bad.size),
                  invalid_sample_ids=bad[:100].tolist(), threshold_m2=threshold_m2,
                  area_source='recomputed from final parent receiver and order',
                  preflight_passed=not bad.size)
    return h, mask, links, terminal, report


@njit(cache=True)
def _epsilon_flood(height, fixed, forced):
    rows, cols = height.shape
    bed = height.ravel().copy()
    seen = fixed.ravel().copy()
    receiver = forced.copy()
    heap = [(0., np.int64(-1))]
    heap.pop()
    for i in range(bed.size):
        if seen[i]:
            heappush(heap, (np.float64(bed[i]), np.int64(i)))
    while heap:
        _, i = heappop(heap)
        z, x = i//cols, i%cols
        for dz in range(-1, 2):
            for dx in range(-1, 2):
                nz, nx = z+dz, x+dx
                if (dz == 0 and dx == 0) or nz < 0 or nz >= rows or nx < 0 or nx >= cols:
                    continue
                j = nz*cols+nx
                if seen[j]:
                    continue
                seen[j] = True
                if bed[j] <= bed[i]:
                    bed[j] = np.nextafter(bed[i], np.float64(np.inf))
                receiver[j] = i
                heappush(heap, (np.float64(bed[j]), np.int64(j)))
    return bed.reshape(height.shape), receiver


def epsilon_priority_flood(height, fixed, forced_receiver):
    """Barnes-style multi-source flood; only unpinned cells can be raised.

    Locked rivers are seed outlets for hillslopes but retain their prescribed
    lower locked successor. Sea and block boundaries have terminal receiver -1.
    """
    raw = np.asarray(height, dtype=np.float64)
    fixed = np.asarray(fixed, dtype=bool)
    forced = np.asarray(forced_receiver, dtype=np.int64)
    if raw.shape != fixed.shape or forced.shape != (raw.size,) or not fixed.any():
        raise ValueError('Flood needs matching bed, seeds and forced receivers')
    if not np.isfinite(raw).all():
        raise ValueError('Finite heights required')
    ids = np.flatnonzero(fixed.ravel() & (forced >= 0))
    if np.any(raw.ravel()[ids] <= raw.ravel()[forced[ids]]):
        raise ValueError('Locked successor is not strictly lower')
    bed, receiver = _epsilon_flood(raw, fixed, forced)
    order = np.argsort(bed.ravel(), kind='stable').astype(np.int64)
    active = np.flatnonzero(receiver >= 0)
    drops = bed.ravel()[active]-bed.ravel()[receiver[active]]
    change = bed.astype(float)-raw
    return bed, receiver, order, dict(
        raised_cells=int((change > 0).sum()), lowered_cells=int((change < 0).sum()),
        maximum_raise_m=float(change.max(initial=0)),
        rms_raise_m=float(np.sqrt(np.mean(change**2))),
        uphill_edges=int((drops < 0).sum()), flat_edges=int((drops == 0).sum()),
        locked_bitwise=bed[fixed].tobytes() == raw[fixed].tobytes())
