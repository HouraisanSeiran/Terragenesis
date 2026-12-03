"""Area-balanced fractal warping of a fixed, world-coordinate P1 plateau atlas."""
from dataclasses import dataclass
from heapq import heappop, heappush

import numpy as np
from scipy import ndimage as ndi

from .analytic_uplift_relief import value_noise
from .plateau_outline import warp_coordinates

ALGORITHM = 'p1-conservative-plateau-atlas-1'
CATEGORY = 'A'
WARP = ((128_000., 36_000.), (64_000., 18_000.), (32_000., 8_000.),
        (16_000., 4_000.), (8_000., 2_000.), (4_000., 1_000.))
STRENGTHS = (1., 1.5, 2., 3.)


@dataclass(frozen=True)
class PlateauAtlas:
    """Prepared plateau identity and edge distance on an authoritative support grid.

    The grid is independent of the later query window. Off-grid queries sample
    its nearest cell. A request outside the saved support is undefined.
    """

    world_seed: int
    origin_m: tuple
    spacing_m: float
    labels: np.ndarray
    inside_m: np.ndarray
    land: np.ndarray
    rim_profile: np.ndarray | None = None

    @classmethod
    def load(cls, path):
        with np.load(path, allow_pickle=False) as saved:
            if str(saved['algorithm']) != ALGORITHM:
                raise ValueError('Unknown plateau atlas format')
            atlas = cls(int(saved['world_seed']), tuple(saved['origin_m']), float(saved['spacing_m']),
                        saved['labels'], saved['inside_m'], saved['land'],
                        saved['rim_profile'] if 'rim_profile' in saved.files else None)
        if (atlas.spacing_m <= 0 or atlas.labels.ndim != 2 or atlas.labels.shape != atlas.inside_m.shape
                or atlas.labels.shape != atlas.land.shape or np.any((atlas.labels > 0) & ~atlas.land)):
            raise ValueError('Invalid plateau atlas fields')
        if atlas.rim_profile is not None and (atlas.rim_profile.shape != atlas.labels.shape or atlas.rim_profile.dtype != np.uint8):
            raise ValueError('Invalid along-rim profile')
        return atlas

    def _indices(self, world_seed, origin_m, shape, spacing_m):
        if int(world_seed) != self.world_seed:
            raise ValueError('Plateau atlas uses a different world seed')
        x = origin_m[0] + np.arange(shape[1]) * spacing_m
        z = origin_m[1] + np.arange(shape[0]) * spacing_m
        cols = np.floor((x - self.origin_m[0]) / self.spacing_m + .5).astype(np.intp)
        rows = np.floor((z - self.origin_m[1]) / self.spacing_m + .5).astype(np.intp)
        if (cols.min() < 0 or cols.max() >= self.labels.shape[1]
                or rows.min() < 0 or rows.max() >= self.labels.shape[0]):
            raise ValueError('Plateau atlas does not cover this window')
        return rows, cols

    def sample(self, world_seed, origin_m, shape, spacing_m):
        idx = np.ix_(*self._indices(world_seed, origin_m, shape, spacing_m))
        return self.labels[idx], self.inside_m[idx], self.land[idx]

    def rim_weight(self, world_seed, origin_m, shape, spacing_m):
        if self.rim_profile is None:
            return None
        idx = np.ix_(*self._indices(world_seed, origin_m, shape, spacing_m))
        return self.rim_profile[idx].astype("f4") / 255.

    def escarpment(self, world_seed, origin_m, shape, spacing_m, rim_m):
        rows, cols = self._indices(world_seed, origin_m, shape, spacing_m)
        out = np.zeros(shape, dtype=bool)
        for dr, dc in ((0, 0), (1, 0), (0, 1), (-1, 0), (0, -1)):
            ir = np.clip(rows+dr, 0, self.labels.shape[0]-1)
            ic = np.clip(cols+dc, 0, self.labels.shape[1]-1)
            idx = np.ix_(ir, ic)
            out |= (self.labels[idx] > 0) & (self.inside_m[idx] < rim_m)
        return out


def edge_distance(labels, spacing_m, rim_m=15_000.):
    """Distance needed for the ramp/rim, with no false edge at atlas limits."""
    pad = int(np.ceil(rim_m / spacing_m)) + 1
    core = np.pad(labels > 0, pad, mode='edge')
    distance = ndi.distance_transform_edt(core, sampling=spacing_m)[pad:-pad, pad:-pad]
    return np.minimum(distance, rim_m).astype(np.float32)


def warp_labels(labels, eligible, world_seed, origin_m, spacing_m, strength):
    """Warp each existing component, preserving its cells and 4-connectivity.

    The warped signed distance ranks the allowed cells. Select as many as in
    the source component, within the original land and mountain exclusion. If
    the ranked shape is disconnected, grow an area of the same size from
    the highest-ranked original cell. In a fully constrained patch the
    original geometry remains a valid result, and still counts in the audit.
    """
    if labels.shape != eligible.shape or not np.all(eligible[labels > 0]):
        raise ValueError('Reference plateaus must be inside the land eligibility mask')
    output = labels.copy()
    sizes = np.bincount(labels.ravel())
    nx = labels.shape[1]
    layers = tuple((wave, amp * strength) for wave, amp in WARP if wave >= 3 * spacing_m)
    max_shift = int(np.ceil(sum(amp for _, amp in layers) / spacing_m))
    clipped, adjusted, unchanged = [], [], []
    for key, bounds in enumerate(ndi.find_objects(labels), 1):
        r, c = bounds
        if r.start == 0 or c.start == 0 or r.stop == labels.shape[0] or c.stop == nx:
            clipped.append(key)
            continue
        # Shear is centered at the original plateau; edge rank adds shorter waves.
        halo = max_shift + int(np.ceil(strength * max(r.stop-r.start, c.stop-c.start) * .45)) + 3
        box = (slice(max(0, r.start-halo), min(labels.shape[0], r.stop+halo)),
               slice(max(0, c.start-halo), min(nx, c.stop+halo)))
        reference, dest = labels[box], output[box]
        own = reference == key
        other = ((reference > 0) & ~own) | ((dest > 0) & (dest != key))
        valid = eligible[box] & ~ndi.binary_dilation(other)
        valid[[0, -1], :] = False
        valid[:, [0, -1]] = False
        valid |= own
        sign = ndi.distance_transform_edt(own) - ndi.distance_transform_edt(~own)
        cx = origin_m[0] + .5 * (c.start+c.stop-1) * spacing_m
        cz = origin_m[1] + .5 * (r.start+r.stop-1) * spacing_m
        xx, zz = np.meshgrid(origin_m[0] + np.arange(box[1].start, box[1].stop)*spacing_m,
                             origin_m[1] + np.arange(box[0].start, box[0].stop)*spacing_m)
        flip = 1 if value_noise(cx, cz, 750_000., world_seed, 'plateau-shear-direction') >= 0 else -1
        phase, purpose = .67 * strength * flip, 'plateau-atlas-fractal'
        xp = xx + phase * (zz-cz)
        xw, zw = warp_coordinates(xp, zz, world_seed, layers, purpose)
        score = ndi.map_coordinates(sign, ((zw-zz[0,0])/spacing_m, (xw-xx[0,0])/spacing_m),
                                    order=1, mode='constant', cval=-max(sign.shape))
        # Stable ties by signed distance to the original, then flat index.
        score += sign * 1e-7
        valid_flat = np.flatnonzero(valid)
        rank = valid_flat[np.lexsort((valid_flat, -score.ravel()[valid_flat]))]
        wanted = int(sizes[key])
        mapped = np.zeros_like(own)
        mapped.ravel()[rank[:wanted]] = True
        if ndi.label(mapped)[1] != 1:
            adjusted.append(key)
            # Keep the top area connected to its original land. Connectivity is
            # monotone as the threshold lowers; find the first sufficient set.
            anchor = int(rank[np.argmax(own.ravel()[rank])])
            lo, hi = wanted, len(rank)
            work = np.zeros_like(own)
            while lo < hi:
                mid = (lo + hi) // 2
                work.fill(False)
                work.ravel()[rank[:mid]] = True
                parts, _ = ndi.label(work)
                group = parts.ravel()[anchor]
                if group and np.count_nonzero(parts == group) >= wanted:
                    hi = mid
                else:
                    lo = mid+1
            work.fill(False)
            work.ravel()[rank[:lo]] = True
            parts, _ = ndi.label(work)
            component = parts == parts.ravel()[anchor]
            assert parts.ravel()[anchor] and component.sum() >= wanted
            # Every removal preserves connection; the lowest-priority cells
            # from the first sufficient set go last in the growth traversal.
            rows, cols = own.shape
            visited = np.zeros_like(own).ravel()
            priority = score.ravel()
            allowed = component.ravel()
            frontier = [(-priority[anchor], anchor)]
            visited[anchor] = True
            mapped.fill(False)
            for _ in range(wanted):
                _, i = heappop(frontier)
                mapped.flat[i] = True
                rr, cc = divmod(i, cols)
                for q in (i-cols if rr else -1, i+cols if rr+1<rows else -1,
                          i-1 if cc else -1, i+1 if cc+1<cols else -1):
                    if q >= 0 and allowed[q] and not visited[q]:
                        visited[q] = True
                        heappush(frontier, (-priority[q], q))
        if np.array_equal(mapped, own):
            unchanged.append(key)
        dest[dest == key] = 0
        dest[mapped] = key
    if not np.array_equal(np.bincount(output.ravel())[1:], sizes[1:]):
        raise AssertionError('Plateau warp failed to preserve component areas')
    return output, dict(clipped=clipped, adjusted=adjusted, unchanged=unchanged)
