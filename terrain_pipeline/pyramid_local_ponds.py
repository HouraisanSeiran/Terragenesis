"""Bounded 30 m pond candidates on a saved bed; no parent routing changes."""

import numpy as np

from .drainage import grid_mesh, route_graph, strict_receivers
from .lake import LakeStorage, depression_component
from .pyramid_terrain_levels import raster_perimeter


SPACING_M = 30
CELL_AREA_M2 = SPACING_M ** 2


def find_pond(bed, land, channel, origin_xz_m, seed_rc, world_seed, source_identity):
    """Find a supported pool and conservative strict-draining local catchment."""
    if bed.ndim != 2 or min(bed.shape) < 5 or max(bed.shape) > 129:
        raise ValueError('Pond requires a bounded native crop of 5–129 cells per side')
    if bed.shape != land.shape or bed.shape != channel.shape or not land.all():
        raise ValueError('Pond requires a fully terrestrial native crop')
    mesh = grid_mesh(bed.shape, x0_m=origin_xz_m[0], z0_m=origin_xz_m[1],
                     dx_m=SPACING_M, world_seed=world_seed)
    rim = raster_perimeter(bed.shape)
    sinks = rim | channel
    route = route_graph(bed, sinks, mesh)
    filled = route.filled.reshape(bed.shape)
    depth = filled - bed
    pool = depression_component(np.where(depth > 1.e-7, depth, 0.), seed_rc, mesh=mesh)
    if pool is None or not 2 <= pool.sum() <= 100 or depth[pool].max() < .2:
        raise ValueError('No small multi-cell depression at the nominated seed')
    members = np.flatnonzero(pool)
    stage = float(filled.ravel()[members[0]])
    if not np.all(filled[pool] == stage):
        raise ValueError('Candidate has multiple distinct spill stages')
    receiver = np.asarray(route.receiver)
    exits = [(int(i), int(receiver[i])) for i in members if receiver[i] >= 0 and not pool.ravel()[receiver[i]]]
    if len(exits) != 1 or bed.ravel()[exits[0][1]] > stage:
        raise ValueError('Candidate requires one measured spill face')
    spill_path = [exits[0][0], exits[0][1]]
    while receiver[spill_path[-1]] >= 0:
        spill_path.append(int(receiver[spill_path[-1]]))
    strict = strict_receivers(bed, mesh, valid_mask=land, outlet_mask=sinks)[0].ravel()
    catchment = pool.ravel().copy()
    # Strict receiver chains decrease in bed elevation; visit targets first.
    for donor in np.argsort(bed.ravel(), kind='stable'):
        target = strict[donor]
        if target >= 0 and catchment[target]:
            catchment[donor] = True
    catchment = catchment.reshape(bed.shape)
    if np.any(catchment & (sinks | np.roll(rim, 1, axis=0) | np.roll(rim, -1, axis=0)
                            | np.roll(rim, 1, axis=1) | np.roll(rim, -1, axis=1))):
        raise ValueError('Catchment reaches the crop safety margin; use a larger crop')
    geometry = LakeStorage(members.astype(np.int64), bed.ravel()[members].astype(float),
                           np.full(members.size, float(CELL_AREA_M2)), int(members[np.argmin(bed[pool])]),
                           stage, source_identity, 'native priority flood; inherited sections and crop perimeter drain')
    return geometry, catchment, np.asarray(spill_path), bool(channel.ravel()[spill_path[-1]])


def monthly_pond_balance(geometry, catchment, runoff, rain, pet):
    """Use an empty initial pool, start-month wet area, and free spill at the sill."""
    shape = (12, *catchment.shape)
    if any(a.shape != shape or not np.isfinite(a).all() or np.any(a < 0.) for a in (runoff, rain, pet)):
        raise ValueError('Expected 12 finite nonnegative native runoff, precipitation and PET fields')
    stocks, ledger = np.zeros(12), []
    wet = np.zeros(catchment.size, bool)
    surface = np.full(shape, np.nan, dtype=np.float32)
    for month in range(12):
        before = float(stocks[month - 1]) if month else 0.
        wet[geometry.cell_ids] = geometry.wet_mask_at_stage(geometry.stage_at_volume(before))
        gross = float(runoff[month][catchment].sum())
        replaced = float(runoff[month].ravel()[wet].sum())
        direct_rain = float(rain[month].ravel()[wet].sum()) * CELL_AREA_M2 / 1000.
        demand = float(pet[month].ravel()[wet].sum()) * CELL_AREA_M2 / 1000.
        available = before + gross - replaced + direct_rain
        evaporation = min(available, demand)
        retained = min(available - evaporation, geometry.capacity_m3)
        spill = available - evaporation - retained
        stocks[month] = retained
        stage = geometry.stage_at_volume(retained)
        surface[month].ravel()[geometry.cell_ids[geometry.wet_mask_at_stage(stage)]] = stage
        residual = before + gross + direct_rain - (replaced + evaporation + retained + spill)
        ledger.append(dict(parent_share_m3=gross, wet_ground_runoff_replaced_m3=replaced,
                           lake_precipitation_m3=direct_rain, evaporation_m3=evaporation,
                           storage_before_m3=before, storage_after_m3=retained, spill_m3=spill,
                           residual_m3=residual, stage_m=stage if retained > 0. else None))
    return surface, ledger
