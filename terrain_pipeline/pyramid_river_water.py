"""Flow-based water and channel attributes for the independent pyramid candidate."""
from dataclasses import dataclass

import numpy as np

from .mountain_river_reference import DISCHARGE_THRESHOLD_M3_S
from .pyramid_closed_basins import _fu_runoff_mm
from .pyramid_terrain_levels import MAIN_CHANNEL_AREA_M2, raster_perimeter
from .world_climate_hydrology import MONTH_DAYS
from .world_graph_hydrology import prepare_spill_route
from .world_process_hydrology import SpillPoolRouter

NO_CHANNEL, PERENNIAL, SEASONAL, DRY_VALLEY = range(4)
MIN_PERENNIAL_RATIO = .1
# A common candidate fit to the high/moderate-flow Óbidos sections (4.93
# and 5.61 m / sqrt(m³/s)); field width is almost unchanged at lower flow.
# The power law is an annual section proxy, not a monthly hydraulic solver.
WIDTH_COEFFICIENT = 5.3
DEPTH_COEFFICIENT = .38


@dataclass(frozen=True)
class CandidateWaterYear:
    monthly_q_m3_s: np.ndarray
    mean_q_m3_s: np.ndarray
    low_month_ratio: np.ndarray
    channel_class: np.ndarray
    width_m: np.ndarray
    depth_m: np.ndarray
    valley_width_m: np.ndarray
    aridity: np.ndarray
    edge_retention: np.ndarray
    receiver: np.ndarray
    order: np.ndarray
    wet_months: np.ndarray
    open_lake_surface_m: np.ndarray
    ledger: tuple
    bed_receiver: np.ndarray | None = None
    monthly_bed_transfer_m3: np.ndarray | None = None
    monthly_receiver_transfer_m3: np.ndarray | None = None
    pool_member: np.ndarray | None = None
    channel_excluded: np.ndarray | None = None
    closed_basin_mask: np.ndarray | None = None


def retain_arid_runoff(monthly_native_mm, monthly_precip_mm, monthly_pet_mm):
    """Limit arid surface yield using the same annual Fu-Budyko curve as P4.

    Retain the monthly soil/snow bucket's seasonality and never release more
    surface runoff than it supplied. The reduction is a separate infiltrated
    or locally retained volume, not river transmission loss.
    """
    native = np.asarray(monthly_native_mm)
    p = np.sum(monthly_precip_mm, axis=0, dtype=np.float64)
    pet = np.sum(monthly_pet_mm, axis=0, dtype=np.float64)
    available = np.sum(native, axis=0, dtype=np.float64)
    ai = np.divide(p, pet, out=np.full_like(p, np.inf), where=pet > 0.)
    weight = np.clip((.65 - ai) / (.65 - .20), 0., 1.)
    weight = weight * weight * (3. - 2. * weight)
    yield_mm = available - weight * np.maximum(available - _fu_runoff_mm(p, pet), 0.)
    ratio = np.divide(yield_mm, available, out=np.zeros_like(available), where=available > 0.)
    runoff = native * ratio
    return runoff, float((available - yield_mm).sum())


def channel_attributes(monthly_q, area, aridity, inland_or_marine, *, min_flow_m3_s=DISCHARGE_THRESHOLD_M3_S):
    seconds = MONTH_DAYS * 86400.
    mean = np.einsum("m,mij->ij", seconds, monthly_q, dtype=np.float64) / seconds.sum()
    ratio = np.divide(monthly_q.min(axis=0), mean, out=np.zeros_like(mean), where=mean > 0)
    flowing = (mean >= min_flow_m3_s) & ~inland_or_marine
    dry = ~flowing & ~inland_or_marine & (aridity < .20) & (area >= MAIN_CHANNEL_AREA_M2) & (ratio < .1)
    kind = np.where(flowing, np.where(ratio >= MIN_PERENNIAL_RATIO, PERENNIAL, SEASONAL),
                    np.where(dry, DRY_VALLEY, NO_CHANNEL)).astype(np.uint8)
    width = WIDTH_COEFFICIENT * np.sqrt(np.where(flowing, mean, 0.))
    depth = DEPTH_COEFFICIENT * np.where(flowing, mean, 0.) ** .4
    valley_width = 7. * width
    return mean, ratio, kind, width, depth, valley_width


def _channel_retention(router, mesh, aridity, max_loss_per_km):
    # Spill pool links route over the real dry floor before reaching the
    # store. Measure those edges on the same jittered mesh.
    rec = np.where(router.labels >= 0, router.bed_receiver, router.receiver)
    target = np.maximum(rec, 0)
    length_km = np.hypot(mesh.node_x_m - mesh.node_x_m[target],
                         mesh.node_z_m - mesh.node_z_m[target]) / 1000.
    dryness = np.clip(1. - aridity.ravel() / .5, 0., 1.)
    loss = dryness * dryness * max_loss_per_km
    retain = np.exp(np.log1p(-loss) * length_km)
    retain[rec < 0] = 1.
    return retain.reshape(aridity.shape)


def route_pyramid_water(level, mesh, monthly_runoff_m3, monthly_precip_mm, monthly_pet_mm, *,
                        inland_base_m=None, closed_water_mask=None, boundary_runoff_m3=None,
                        outlet_mask=None, spinup_years=2, arid_loss_per_km=.002, retain_edge_transfers=False,
                        inherited_receiver=None):
    """Route known local input on the candidate bed using the existing spill-pool engine.

    Fixed P4 basin terminals are reported separately as inflow to closed
    basins; their annual stages remain owned by the P4 water balance. Open
    depressions fill and spill in the common monthly pool solver.
    """
    shape = level.bed_m.shape
    runoff, precip, pet = (np.asarray(v) for v in (monthly_runoff_m3, monthly_precip_mm, monthly_pet_mm))
    if any(v.shape != (12, *shape) or not np.isfinite(v).all() or np.any(v < 0.) for v in (runoff, precip, pet)):
        raise ValueError("Monthly runoff, precipitation and PET need nonnegative data on the terrain grid")
    if not 0. <= arid_loss_per_km < 1. or not isinstance(spinup_years, int) or not 0 <= spinup_years <= 5:
        raise ValueError("Invalid transmission loss or spin-up years")
    ocean = ~level.land
    if boundary_runoff_m3 is not None:
        boundary = np.asarray(boundary_runoff_m3)
        if (boundary.shape != runoff.shape or not np.isfinite(boundary).all() or np.any(boundary < 0)
                or np.any(boundary[:, ocean] > 0)):
            raise ValueError("Boundary inflow must match the local input")
    else:
        boundary = None
    fixed = np.zeros(shape, bool) if inland_base_m is None else np.isfinite(inland_base_m)
    if fixed.shape != shape or (fixed & ocean).any():
        raise ValueError("Inland anchors must be on land and match the terrain grid")
    closed = fixed if closed_water_mask is None else (fixed | np.asarray(closed_water_mask, bool))
    open_edge = raster_perimeter(shape) if outlet_mask is None else np.asarray(outlet_mask, bool)
    outlets = ocean | open_edge | fixed
    constrained = False
    if inherited_receiver is None:
        original = prepare_spill_route(level.bed_m, mesh, outlets)
    else:
        from .pyramid_erosion import _LevelRouting
        from .world_graph_hydrology import graph_depression_labels

        inherited = np.asarray(inherited_receiver)
        if inherited.shape != shape or inherited.dtype.kind != "i" or np.any(inherited < -2) or np.any(inherited >= level.bed_m.size):
            raise ValueError("Inherited water receivers must be signed native nodes or -2 for unspecified")
        forced = np.where(outlets, -1, inherited)
        if np.any(forced >= 0):
            constrained = True
            router = _LevelRouting(mesh, outlets, lambda _: forced)
            graph_receiver, graph_order = router.route(level.bed_m.astype(np.float64))
            labels, _ = graph_depression_labels(mesh, level.bed_m.ravel(), router.filled, outlets.ravel())
            original = dict(filled=router.filled.reshape(shape), lake_id=labels.reshape(shape),
                            receiver=graph_receiver, order=graph_order)
        else:
            original = prepare_spill_route(level.bed_m, mesh, outlets)
    router = SpillPoolRouter(level.bed_m, original, ocean, level.spacing_m ** 2, mesh,
                             separate_adjacent_pools=constrained)
    annual_p, annual_pet = precip.sum(axis=0, dtype=np.float64), pet.sum(axis=0, dtype=np.float64)
    aridity = np.divide(annual_p, annual_pet, out=np.full(shape, np.inf), where=annual_pet > 0.)
    retention = _channel_retention(router, mesh, aridity, arid_loss_per_km)

    monthly_q = np.empty_like(runoff, dtype=np.float32)
    surface = np.full(shape, np.nan, dtype=np.float32)
    water_months = np.zeros(shape, np.uint8)
    bed_transfer = np.empty((12, *shape), np.float64) if retain_edge_transfers else None
    receiver_transfer = np.empty_like(bed_transfer) if retain_edge_transfers else None
    stock, ledger = None, []
    for year in range(spinup_years + 1):
        for month, days in enumerate(MONTH_DAYS):
            seconds = days * 86400.
            saved_year = year == spinup_years
            r = router.interval(np.where(ocean, 0., runoff[month]), precip[month], pet[month], seconds,
                                initial_storage_m3=stock, channel_retention=retention,
                                retain_edge_transfers=retain_edge_transfers and saved_year,
                                boundary_inflow_m3=None if boundary is None else boundary[month])
            a = r["arrays"]
            stock = a["lake_storage_m3"]
            if not saved_year:
                continue
            if retain_edge_transfers:
                bed_transfer[month] = a["bed_transfer_m3"].reshape(shape)
                receiver_transfer[month] = a["receiver_transfer_m3"].reshape(shape)
            q = a["monthly_discharge_m3_s"][0]
            monthly_q[month] = q
            wet = a["wet_mask"]
            water_months += wet
            np.fmax(surface, a["water_surface_m"], out=surface, casting="unsafe")
            row = r["metadata"]["monthly_ledger"][0]
            closed_m3 = float(q[fixed].sum() * seconds)
            marine_m3 = float(q[ocean].sum() * seconds)
            row.update(closed_sink_m3=closed_m3, marine_sink_m3=marine_m3,
                       other_boundary_m3=row["export_m3"] - closed_m3 - marine_m3)
            scale = row["storage_before_m3"] + row["land_input_m3"] + row["direct_rain_m3"]
            if abs(row["residual_m3"]) > 1e-8 * max(scale, 1.):
                raise ValueError("Candidate water balance does not close")
            ledger.append(row)

    excluded = ocean | closed | (water_months >= 6)
    attrs = channel_attributes(monthly_q, level.area_m2, aridity, excluded)
    # Closed-lake stage and salinity belong to the P4 equilibrium product.
    surface[closed] = np.nan
    return CandidateWaterYear(monthly_q, *attrs, aridity, retention, original["receiver"], original["order"],
                              water_months, surface, tuple(ledger),
                              router.bed_receiver.reshape(shape) if retain_edge_transfers else None,
                              bed_transfer, receiver_transfer,
                              (router.labels >= 0).reshape(shape) if retain_edge_transfers else None,
                              excluded, closed)
