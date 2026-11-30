"""Explicit R3 river landforms on physical beds, separate from routing fill."""
import numpy as np
from numba import njit
from scipy.ndimage import distance_transform_edt
from .pyramid_equilibrium_plains import EquilibriumPlainParameters, _clip
from .pyramid_lake_valleys import _terminal_ids

VERSION = 'physical-river-landforms-local-basin-base-1'


@njit(cache=True)
def basin_profile(bed, land, lake, stage, receiver, order, x, z, slopes):
    """Integrate upstream from sea, basin stage, or actual exterior land bed."""
    distance = np.full(bed.size, np.nan)
    profile = np.full(bed.size, np.nan)
    for i in order:
        j = receiver[i]
        if not land[i]:
            distance[i], profile[i] = 0., 0.
        elif lake[i]:
            distance[i], profile[i] = 0., stage[i]
        elif j < 0:
            distance[i], profile[i] = 0., bed[i]
        elif np.isfinite(profile[j]):
            length = np.hypot(x[i]-x[j], z[i]-z[j])
            distance[i] = distance[j]+length
            profile[i] = profile[j]+slopes[i]*length/1000.
    return distance, profile


def equilibrium_landform(bed, land, low, lake, stage, receiver, order, q,
                         mesh, *, mode, lateral_slope_m_per_km=.5):
    p = EquilibriumPlainParameters()
    r = np.asarray(receiver).ravel()
    slopes = np.clip(p.slope_at_q1_m_per_km*np.maximum(q, 1.)**p.slope_q_exponent,
                     p.slope_min_m_per_km, p.slope_max_m_per_km)
    distance, profile = basin_profile(bed.ravel(), land.ravel(), lake.ravel(),
        stage.ravel(), r, order, mesh.node_x_m, mesh.node_z_m, slopes.ravel())
    profile = profile.reshape(bed.shape)
    fixed = ~land | ~low | lake
    fixed[[0, -1], :] = True
    fixed[:, [0, -1]] = True
    channels = low & land & ~lake & (q >= p.channel_q_m3_s) & np.isfinite(profile)
    proposal = bed.copy()
    corridor = np.zeros(bed.shape, bool)
    if channels.any():
        dist, near = distance_transform_edt(~channels, sampling=mesh.spacing_m,
                                          return_indices=True)
        near = tuple(near)
        width = np.minimum(p.floodplain_max_half_width_m,
                          p.floodplain_half_width_coefficient_m*np.sqrt(q[near]))
        owner = _terminal_ids(r, order).reshape(bed.shape)
        corridor = (dist <= width) & ~fixed & (owner == owner[near])
        target = profile[near]+lateral_slope_m_per_km*dist/1000.
        if mode == 'deposition':
            proposal[corridor] = np.maximum(bed[corridor], target[corridor])
        elif mode == 'incision':
            proposal[corridor] = np.minimum(bed[corridor], target[corridor])
        else:
            raise ValueError('Unknown plain mode')
    exits = np.zeros(bed.size, bool)
    donors = np.flatnonzero(land.ravel() & ~low.ravel() & (r >= 0))
    targets = r[donors]
    valid = low.ravel()[targets] & ~lake.ravel()[targets] & (q.ravel()[targets] >= 5.)
    exits[targets[valid]] = True
    if exits.any() and mode == 'deposition':
        dist, near = distance_transform_edt(~exits.reshape(bed.shape),
            sampling=mesh.spacing_m, return_indices=True)
        near = tuple(near)
        radius = np.minimum(p.fan_max_radius_m, p.fan_radius_coefficient_m*np.sqrt(q[near]))
        active = (dist <= radius) & ~fixed
        proposal[active] = np.maximum(proposal[active], (bed[near]-p.fan_slope*dist)[active])
        corridor |= active
    # Pool stage is a boundary condition, never an initial physical surface.
    routing_original = bed.copy()
    routing_original[lake] = stage[lake]
    output = _clip(routing_original.ravel(), proposal.ravel(), corridor.ravel(),
                   r, order, mode == 'deposition').reshape(bed.shape)
    output[lake] = bed[lake]
    return output, corridor, profile, distance.reshape(bed.shape)


def fill_valley_floors(bed, land, lake, receiver, order, area, q, mountain,
                       plateau, profile, table, spacing_m):
    """Raise floors toward equilibrium, with zone/area reference depth p50."""
    owner = _terminal_ids(receiver, order).reshape(bed.shape)
    proposal = bed.copy()
    allowed = np.zeros(bed.shape, bool)
    groups = []
    fixed = ~land | lake
    fixed[[0, -1], :] = True
    fixed[:, [0, -1]] = True
    for row in table:
        depth = row.get('depth_p50_m')
        if depth is None or depth < 0:
            continue
        zone = plateau if row['zone'] == 'plateau' else mountain & ~plateau
        hi = np.inf if row['area_max_km2'] is None else row['area_max_km2']*1e6
        seeds = zone & land & ~lake & (q >= 5.) & (area >= row['area_min_km2']*1e6) & (area < hi)
        if not seeds.any():
            continue
        dist, near = distance_transform_edt(~seeds, sampling=spacing_m, return_indices=True)
        near = tuple(near)
        active = (dist <= row['radius_m']) & zone & ~fixed & (owner == owner[near])
        # Valley rim is measured on the same finite reference radius, not blurred.
        from scipy.ndimage import maximum_filter
        width = 2*int(np.ceil(row['radius_m']/spacing_m))+1
        rim = maximum_filter(bed, size=width, mode='nearest')
        required = rim[near]-depth
        target = np.maximum(profile[near], required)
        floor_rise = .5*dist/1000.
        proposal[active] = np.maximum(proposal[active], (target+floor_rise)[active])
        allowed |= active
        groups.append(dict(**row, candidate_cells=int(active.sum()),
                           equilibrium_below_depth_target_cells=int(np.sum(active & (profile[near] < required)))))
    output = _clip(bed.ravel(), proposal.ravel(), allowed.ravel(), receiver,
                   order, True).reshape(bed.shape)
    return output, allowed, groups
