"""Cut-only P5 valley candidates driven by measured width bands and actual Q.

No blur, fitted area power law, drainage repair outside valleys, or default hook.
"""
import numpy as np
from numba import njit
from scipy.ndimage import distance_transform_edt

VERSION = 'lake-safe-depth-capped-valleys-r13'
REFERENCE_REGIONS = ('落基山', '安第斯', '阿尔卑斯', '喜马拉雅藏南')
AREA_BANDS_KM2 = (100, 300, 1000, 3000, 10000, 30000, 100000, np.inf)


def reference_table(document, *, include_depth=True):
    """Median of actual four-region 960m quantiles, keeping zone/area strata."""
    table = []
    for zone in ('mountain', 'plateau'):
        for lo, hi in zip(AREA_BANDS_KM2[:-1], AREA_BANDS_KM2[1:]):
            groups = []
            for region in REFERENCE_REGIONS:
                for group in document['regions'][region]['960m']['groups']:
                    if group['zone'] == zone and group['area_km2'][0] == lo and group['count']:
                        groups.append(group)
            if not groups:
                continue
            def statistic(name, index, reject_censored=False):
                values = [g['measurements'][name]['p10_p50_p90'][index] for g in groups
                    if g['measurements'][name]['count']]
                values = [v for v in values if v is not None and np.isfinite(v)
                    and (not reject_censored or 0 < v < 30000)]
                return float(np.median(values)) if values else None
            radius = statistic('influence50_m', 1, True)
            slope = statistic('wall_mean_deg', 1)
            floor50 = statistic('floor_width_m', 1)
            floor90 = statistic('floor_width_m', 2)
            if radius is None or slope is None or slope <= 0 or floor90 is None:
                continue
            row = dict(zone=zone, area_min_km2=lo,
                       area_max_km2=None if np.isinf(hi) else hi,
                       radius_m=radius/2, wall_slope_deg=slope)
            if include_depth:
                row['depth_p90_m'] = statistic('depth_m', 2)
            row.update(floor_width_p50_m=floor50 or 0., floor_width_p90_m=floor90,
                       reference_region_count=len(groups))
            table.append(row)
    return table


@njit(cache=True)
def _downstream_cut(original, proposal, allowed, receiver, order):
    output = original.copy()
    for cell in order:
        if not allowed[cell]:
            continue
        target = receiver[cell]
        floor = np.float32(-np.inf)
        if target >= 0:
            floor = np.nextafter(np.float32(output[target]), np.float32(np.inf)) if original.itemsize == 4 else np.nextafter(output[target], np.inf)
        output[cell] = min(original[cell], max(proposal[cell], floor))
    return output


@njit(cache=True)
def _terminal_ids(receiver, order):
    owner = np.empty(receiver.size, np.int64)
    for cell in order:
        target = receiver[cell]
        owner[cell] = cell if target < 0 else owner[target]
    return owner


def widen_valleys(bed_m, land, receiver, order, area_m2, mean_q_m3_s,
                  mountain, plateau, spacing_m, table, *, mode, lake_mask=None, routing_bed_m=None):
    return _widen_valleys(bed_m, land, receiver, order, area_m2, mean_q_m3_s,
                         mountain, plateau, spacing_m, table, mode=mode,
                         lake_mask=lake_mask, routing_bed_m=routing_bed_m)


def _widen_valleys(bed_m, land, receiver, order, area_m2, mean_q_m3_s,
                   mountain, plateau, spacing_m, table, *, mode, lake_mask=None,
                   routing_bed_m=None, legacy_version=None):
    """A retreats walls; B adds reference upper-tail wide floors then walls.

    Q ranks select width within each measured area/zone stratum, avoiding an
    unsupported global width-vs-area fit. Channel and exterior elevations stay
    unchanged; receiver-order cut limits preserve the supplied downhill graph.
    """
    if mode not in ('wall-retreat', 'wide-floor-tail'):
        raise ValueError('Unknown valley candidate')
    bed = np.asarray(bed_m, np.float32) if legacy_version else np.asarray(bed_m)
    if bed.dtype not in (np.dtype('float32'),np.dtype('float64')):raise ValueError('Floating bed dtype required')
    lakes = np.zeros(bed.shape,bool) if lake_mask is None else np.asarray(lake_mask,bool)
    hydraulic = bed if routing_bed_m is None else np.asarray(routing_bed_m)
    if lakes.shape!=bed.shape or hydraulic.shape!=bed.shape:raise ValueError('Matching lake/hydraulic shapes required')
    land = np.asarray(land, bool)
    area = np.asarray(area_m2).reshape(bed.shape)
    q = np.asarray(mean_q_m3_s)
    receiver = np.asarray(receiver).ravel()
    order = np.asarray(order)
    if q.shape != bed.shape or not np.isfinite(q).all() or np.any(q < 0):
        raise ValueError('Actual finite nonnegative mean discharge on the terrain grid required')
    if not np.isfinite(bed).all() or receiver.size != bed.size or order.size != bed.size:
        raise ValueError('Finite bed and complete matching graph required')
    donors = np.flatnonzero((receiver >= 0) & land.ravel() & ~lakes.ravel())
    initial_drop = hydraulic.ravel()[donors] - hydraulic.ravel()[receiver[donors]]
    if np.any(initial_drop < 0):
        raise ValueError('Input graph must have no physically uphill edges before valley cutting')
    channels = land & (q >= 5.)
    fixed = channels | ~land | lakes
    fixed[[0,-1],:] = True
    fixed[:,[0,-1]] = True
    proposal = bed.copy()
    corridor = np.zeros(bed.shape, bool)
    basin = _terminal_ids(receiver, order).reshape(bed.shape)
    groups = []
    zones = {'mountain': np.asarray(mountain, bool) & ~np.asarray(plateau, bool),
             'plateau': np.asarray(plateau, bool)}
    for row in table:
        zone = zones[row['zone']]
        depth_cap=row.get('depth_p90_m')
        if not legacy_version and (depth_cap is None or not np.isfinite(depth_cap) or depth_cap < 0):
            continue
        lo = row['area_min_km2']*1e6
        hi = np.inf if row['area_max_km2'] is None else row['area_max_km2']*1e6
        seeds = channels & zone & (area >= lo) & (area < hi)
        if not seeds.any():
            continue
        values = np.sort(q[seeds])
        # Midrank ties, so constant Q does not arbitrarily select a spatial tail.
        ranks = (np.searchsorted(values, q[seeds], side='left')+
                 np.searchsorted(values, q[seeds], side='right'))/(2*len(values))
        fraction = np.clip((ranks-.5)/.4, 0., 1.)
        half_width = np.zeros(bed.shape)
        radius = np.zeros(bed.shape)
        radius[seeds] = row['radius_m']*(.5+.5*fraction)
        half_width[seeds] = .5*(row['floor_width_p50_m']+
            fraction*(row['floor_width_p90_m']-row['floor_width_p50_m']))
        if mode == 'wide-floor-tail':
            selected = np.zeros(bed.shape, bool)
            selected[seeds] = ranks >= .9
            seeds = selected
            if not seeds.any():
                continue
        distance, indices = distance_transform_edt(~seeds, sampling=spacing_m, return_indices=True)
        near = tuple(indices)
        width = np.minimum(half_width[near], radius[near])
        slope = np.tan(np.deg2rad(row['wall_slope_deg']))
        if mode == 'wall-retreat':
            envelope = bed[near]+slope*distance
        else:
            # At most 20m rise across the floor: matches V0b floor definition.
            floor_rise = 20*np.minimum(distance/np.maximum(width, spacing_m/2), 1.)**2
            envelope = bed[near]+floor_rise+slope*np.maximum(distance-width, 0.)
        active = (distance <= radius[near]) & (basin == basin[near]) & zone & land & ~fixed
        cut = envelope[active]
        if not legacy_version:
            cap_floor64 = bed[active].astype(np.float64) - depth_cap
            cap_floor = cap_floor64.astype(bed.dtype)
            rounded_below = cap_floor.astype(np.float64) < cap_floor64
            cap_floor[rounded_below] = np.nextafter(cap_floor[rounded_below], np.full_like(cap_floor[rounded_below], np.inf))
            cut = np.maximum(cut, cap_floor)
        proposal[active] = np.minimum(proposal[active], cut)
        corridor |= active
        groups.append(dict(**row, channel_cells=int(seeds.sum()), candidate_cells=int(active.sum())))
    allowed = corridor & ~fixed
    routing_original=bed.copy()
    routing_original[lakes]=hydraulic[lakes]
    output = _downstream_cut(routing_original.ravel(), proposal.ravel(), allowed.ravel(), receiver, order).reshape(bed.shape)
    final_hydraulic=output.copy()
    output[lakes]=bed[lakes]
    final_hydraulic[lakes]=hydraulic[lakes]
    delta = bed-output
    report = dict(version=legacy_version or VERSION, mode=mode,output_dtype=str(output.dtype),lake_unchanged=bool(np.array_equal(output[lakes],bed[lakes])), channel_cells=int(channels.sum()),
        corridor_cells=int(corridor.sum()), changed_cells=int((delta > 0).sum()),
        maximum_cut_m=float(delta.max(initial=0)), raised_cells=int((output > bed).sum()),
        channel_raised_cells=int(np.sum(channels & (output > bed))),
        nonvalley_changed_cells=int(np.sum(~corridor & (output != bed))),
        groups=groups, whole_graph_uphill_edges=int(np.sum(final_hydraulic.ravel()[donors]<final_hydraulic.ravel()[receiver[donors]])),
        whole_graph_flat_edges=int(np.sum(final_hydraulic.ravel()[donors]==final_hydraulic.ravel()[receiver[donors]])),
        inherited_flat_edges=int(np.sum(initial_drop == 0)),
        new_flat_edges=int(np.sum((initial_drop > 0) &
            (final_hydraulic.ravel()[donors] == final_hydraulic.ravel()[receiver[donors]]))))
    if legacy_version:
        del report["output_dtype"], report["lake_unchanged"]
    return output, corridor, report
