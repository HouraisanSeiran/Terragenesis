"""Explicit P1b front collapse and interfluve appearance experiments."""
from concurrent.futures import ThreadPoolExecutor

import numpy as np
from scipy import ndimage

from .procedural_mountain_erosion import directional_detail, MAX_DELTA_M
from .world_terrain import talus_relax


def front_band(support, unreached, land, exits, spacing_m, width_m=3000.):
    """Opposite-side centre distance minus half a cell locates the front.

    Distances approximate distance to the shared raster faces; only supported
    reached/unreached land belongs to the two-sided front, not the coast.
    """
    reached = support & ~unreached
    if not reached.any() or not unreached.any():
        return np.zeros_like(land)
    to_reached = ndimage.distance_transform_edt(~reached)*spacing_m - .5*spacing_m
    to_unreached = ndimage.distance_transform_edt(~unreached)*spacing_m - .5*spacing_m
    return land & ~exits & support & ((unreached & (to_reached <= width_m)) |
                                     (reached & (to_unreached <= width_m)))


def band_edges(height, band, max_drop_m):
    count = 0
    maximum = 0.
    for axis in (0, 1):
        a = (slice(None, -1), slice(None)) if axis == 0 else (slice(None), slice(None, -1))
        b = (slice(1, None), slice(None)) if axis == 0 else (slice(None), slice(1, None))
        eligible = band[a] & band[b]
        differences = np.abs(height[a]-height[b])[eligible]
        if differences.size:
            count += int(np.count_nonzero(differences > max_drop_m))
            maximum = max(maximum, float(differences.max()))
    return dict(edges_above_threshold=count, maximum_drop_m=maximum,
                maximum_excess_m=max(0., maximum-max_drop_m))


def collapse_front(height, band, spacing_m, *, slope, max_passes=50):
    """Existing conservative exchange, unweighted inside the band only.

    Stop at the strict edge criterion or the requested cap. No relaxed
    tolerance or post-cap clipping is substituted for an unmet criterion.
    """
    h = np.asarray(height, dtype=np.float64).copy()
    before = h[band].copy()
    threshold = slope*spacing_m
    history = [dict(iteration=0, **band_edges(h, band, threshold))]
    cumulative_m3 = 0.
    cumulative_cell_net_m3 = 0.
    for iteration in range(1, max_passes+1):
        if history[-1]['edges_above_threshold'] == 0:
            break
        # Sum actual pairwise exchange before opposite neighbour fluxes cancel
        # in the net change of a cell. This diagnostic does not edit h.
        for axis in (0, 1):
            a = (slice(None, -1), slice(None)) if axis == 0 else (slice(None), slice(None, -1))
            b = (slice(1, None), slice(None)) if axis == 0 else (slice(None), slice(1, None))
            excess = np.maximum(np.abs(h[a]-h[b])-threshold,0.)
            cumulative_m3 += float(excess[band[a]&band[b]].sum())*(.88*.25)*spacing_m**2
        updated = talus_relax(h, ~band, threshold, .88)
        delta = updated[band]-h[band]
        cumulative_cell_net_m3 += float(np.maximum(delta, 0).sum())*spacing_m**2
        h = updated
        history.append(dict(iteration=iteration, **band_edges(h, band, threshold)))
    net = h[band]-before
    return h, dict(passes=len(history)-1, band_cells=int(band.sum()),
        edge_rule='cardinal land faces with both endpoints in the 3km band; outside cells fixed',
        threshold_m=threshold, strict_criterion_passed=history[-1]['edges_above_threshold']==0,
        cumulative_transferred_m3=cumulative_m3,
        cumulative_positive_cell_net_m3=cumulative_cell_net_m3,
        net_deposition_m3=float(np.maximum(net,0).sum())*spacing_m**2,
        net_erosion_m3=float(np.maximum(-net,0).sum())*spacing_m**2,
        balance_error_m3=float(net.sum())*spacing_m**2,
        maximum_abs_change_m=float(np.max(abs(net))) if net.size else 0.,history=history)


def interfluve_pattern(height, land, area_m2, band, distance_to_reached_m, exits,
                       origin_m, spacing_m, seed, *, workers=2):
    """Return a fixed 2/4/8km pattern and 10km diameter local relief.

    Reuse TG's runevision-inspired point kernel, not a physical sediment model.
    Kernel coordinates/slopes scale together by 8000/1200, yielding actual
    8/4/2km lattice periods. No result-dependent amplitude normalization.
    """
    h = np.asarray(height, dtype=np.float64)
    channel = land & (area_m2 >= 10e6)
    protected = ndimage.binary_dilation(channel, structure=np.ones((3,3)))
    protected |= ndimage.binary_dilation(~land, structure=np.ones((3,3)))
    active = land & ~exits & ~protected & ~band & (distance_to_reached_m <= 5000)
    gz, gx = np.gradient(h, spacing_m)
    active &= np.hypot(gx,gz) > 0
    radius = int(np.ceil(5000/spacing_m))
    zz, xx = np.mgrid[-radius:radius+1,-radius:radius+1]
    footprint = (xx*spacing_m)**2+(zz*spacing_m)**2 <= 5000**2
    high = ndimage.maximum_filter(np.where(land,h,-np.inf), footprint=footprint, mode='nearest')
    low = ndimage.minimum_filter(np.where(land,h,np.inf), footprint=footprint, mode='nearest')
    relief = np.where(land, np.maximum(high-low,0),0).astype(np.float32)
    del high,low
    points = np.flatnonzero(active)
    pattern = np.zeros(h.shape,dtype=np.float32)
    scale = 8000/1200
    def batch(start):
        ids = points[start:start+32768]
        z,x = np.divmod(ids,h.shape[1])
        values = directional_detail((origin_m[0]+x*spacing_m)/scale,
            (origin_m[1]+z*spacing_m)/scale,h[z,x],gx[z,x]*scale,gz[z,x]*scale,
            np.zeros(ids.size),world_seed=seed,strength=1.)
        pattern.ravel()[ids] = values/MAX_DELTA_M
    with ThreadPoolExecutor(max_workers=workers) as pool:
        for _ in pool.map(batch,range(0,len(points),32768)):
            pass
    return pattern,relief,active
