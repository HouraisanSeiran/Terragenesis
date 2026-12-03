"""Annual closed basin classification on the pre-erosion uplifted surface."""

from dataclasses import dataclass

import numpy as np
from numba import njit

from terrain_pipeline.drainage import flood_route_arrays, pool_labels

VERSION = "pyramid-closed-basins-fu2-v2"  # 2: upstream spill cascades; optional runoff field
NO_WATER = 0
FRESH_TAIL_LAKE = 1
SALINE_LAKE = 2
SALT_FLAT = 3
SALT_FLAT_PRECIP_PET_RATIO = 0.10
FRESH_TAIL_LAKE_SPILL_AREA_FRACTION = 0.80


@dataclass(frozen=True)
class BasinRecord:
    basin_id: int
    floor_cell_rc: tuple[int, int]
    spill_cell_rc: tuple[int, int]
    spill_elevation_m: float
    catchment_area_m2: float
    spill_lake_area_m2: float
    catchment_precip_mm_year: float
    catchment_pet_mm_year: float
    lake_precip_mm_year: float
    lake_pet_mm_year: float
    runoff_m3_year: float
    equilibrium_lake_area_m2: float | None
    lake_stage_m: float | None
    water_class: int
    endorheic: bool
    upstream_inflow_m3_year: float = 0.
    outflow_m3_year: float = 0.
    downstream_basin_id: int = -1
    marine: bool = False


@dataclass(frozen=True)
class ClosedBasinsResult:
    records: tuple[BasinRecord, ...]
    lake_stage_m: np.ndarray
    water_class: np.ndarray
    inland_anchor_mask: np.ndarray
    inland_base_m: np.ndarray
    network: "DepressionNetwork"


@dataclass(frozen=True)
class DepressionNetwork:
    filled: np.ndarray
    order: np.ndarray
    receiver: np.ndarray
    labels: np.ndarray
    owner: np.ndarray
    spill_cells: np.ndarray
    downstream: np.ndarray
    cascade: np.ndarray


@dataclass(frozen=True)
class ClosedBasinForcing:
    cell_area_m2: np.ndarray | None = None
    outlet_mask: np.ndarray | None = None
    monthly_runoff_mm: np.ndarray | None = None
    exclude_marine: bool = False


@njit(cache=True)
def _first_entry(labels, receiver, order, rank, count):
    """Assign each donor to the first flood depression along its flow path."""
    owner = labels.copy()
    spill = np.full(count, -1, np.int64)
    for cell in order:
        target = receiver[cell]
        label = labels[cell]
        if target < 0:
            continue
        if label < 0:
            owner[cell] = owner[target]
        elif labels[target] != label:
            previous = spill[label]
            if previous < 0 or rank[target] < rank[previous]:
                spill[label] = target
    return owner, spill


def _annual_depth(values, shape, name):
    values = np.asarray(values)
    if values.shape != (12, *shape):
        raise ValueError(f"{name} must have shape (12, rows, columns)")
    if not np.isfinite(values).all() or np.any(values < 0.):
        raise ValueError(f"{name} must be finite and nonnegative")
    return values.sum(axis=0, dtype=np.float64).ravel()


def _fu_runoff_mm(precip, pet):
    # Fu's Budyko curve with omega=2: runoff = hypot(P, PET) - PET.
    # Rationalization avoids cancellation in arid cells.
    denominator = np.hypot(precip, pet) + pet
    fraction = np.divide(precip, denominator, out=np.zeros_like(precip), where=denominator > 0.)
    return precip * fraction


def _downstream_basins(owner, spill_cells, count):
    """Receiving depression of each group's spill (-1 when it reaches an outlet).

    Returns the receivers and an upstream-first processing order. Flow on the
    filled surface only descends, so the spill graph is a forest; a cycle
    means the labelling is inconsistent and is an error.
    """
    downstream = np.full(count, -1, np.int64)
    has_spill = spill_cells >= 0
    downstream[has_spill] = owner[spill_cells[has_spill]]
    if np.any(downstream == np.arange(count)):
        raise ValueError("A depression spills into itself")
    pending = np.bincount(downstream[downstream >= 0], minlength=count)
    ready = list(np.flatnonzero(pending == 0)[::-1])
    order = []
    while ready:
        label = ready.pop()
        order.append(label)
        target = downstream[label]
        if target >= 0:
            pending[target] -= 1
            if pending[target] == 0:
                ready.append(target)
    if len(order) != count:
        raise ValueError("Depression spill graph contains a cycle")
    return downstream, np.asarray(order, np.int64)


def _equilibrium_stage(bed, area, equilibrium_area, spill):
    """Invert the sampled area curve, smoothing its steps for base elevation."""
    levels, group = np.unique(bed, return_inverse=True)
    cumulative_area = np.bincount(group, weights=area).cumsum()
    return float(np.interp(equilibrium_area, np.r_[0., cumulative_area], np.r_[levels, spill]))


def solve_closed_basins(bed_m, land_mask, mesh, monthly_precip_mm, monthly_pet_mm, *,
                        cell_area_m2=None, outlet_mask=None, monthly_runoff_mm=None):
    """Classify equal-spill depression groups using (month, row, col) climate.

    Nonland cells and open grid edges are flood outlets by default. Supply
    outlet_mask to replace the open edge assumption; nonland remains open.
    The catchment is all land reaching the group first on the filled surface.
    A spill-connected group can include several raw sinks: P4 approximates
    them with a shared annual stage; individual subpool transfers are P5.
    Lake forcing is averaged over the potential lake footprint at spill.
    Water classes and stages only describe endorheic depressions. A salt
    flat records its bed as the base level, with no positive water depth.

    A depression that overflows passes its surplus (inflow minus net lake
    evaporation at spill) to the depression its spill reaches, so a basin's
    water balance uses its own runoff plus every upstream overflow.
    ``monthly_runoff_mm`` replaces the annual Fu-Budyko land yield with the
    caller's runoff field, so classification and routed flow share one runoff.
    """
    forcing = ClosedBasinForcing(cell_area_m2, outlet_mask, monthly_runoff_mm)
    return classify_closed_basins(bed_m, land_mask, mesh, monthly_precip_mm, monthly_pet_mm, forcing)


def classify_closed_basins(bed_m, land_mask, mesh, monthly_precip_mm, monthly_pet_mm, forcing):
    """Use the same water balance with the planning layer's marine boundary."""
    cell_area_m2 = forcing.cell_area_m2
    outlet_mask = forcing.outlet_mask
    monthly_runoff_mm = forcing.monthly_runoff_mm
    bed = np.ascontiguousarray(bed_m, dtype=np.float64)
    land = np.asarray(land_mask, dtype=bool)
    shape = bed.shape
    if bed.ndim != 2 or not bed.size or bed.shape != land.shape or bed.shape != mesh.shape:
        raise ValueError("bed, land and mesh must share a nonempty 2D shape")
    if not np.isfinite(bed).all():
        raise ValueError("bed elevations must be finite")
    area = np.asarray(mesh.spacing_m ** 2 if cell_area_m2 is None else cell_area_m2, dtype=np.float64)
    if area.ndim == 0:
        area = np.full(bed.size, area)
    elif area.shape == shape:
        area = area.ravel()
    else:
        raise ValueError("cell_area_m2 must be a scalar or match the bed shape")
    if not np.isfinite(area).all() or np.any(area <= 0.):
        raise ValueError("cell_area_m2 must be finite and positive")
    precip = _annual_depth(monthly_precip_mm, shape, "monthly_precip_mm")
    pet = _annual_depth(monthly_pet_mm, shape, "monthly_pet_mm")
    yield_mm = (None if monthly_runoff_mm is None
                else _annual_depth(monthly_runoff_mm, shape, "monthly_runoff_mm"))
    outlets = ~land
    if outlet_mask is None:
        outlets[[0, -1], :] = True
        outlets[:, [0, -1]] = True
    else:
        explicit_outlets = np.asarray(outlet_mask, dtype=bool)
        if explicit_outlets.shape != shape:
            raise ValueError("outlet_mask must match the bed shape")
        outlets |= explicit_outlets
    bed = bed.ravel()
    filled, order, rank, receiver = flood_route_arrays(
        bed, outlets, mesh.node_x_m, mesh.node_z_m, mesh.indptr, mesh.indices)
    labels, count = pool_labels(bed, filled, mesh.indptr, mesh.indices)
    owner, spill_cells = _first_entry(labels, receiver, order, rank, count)
    donors = np.flatnonzero(owner >= 0)
    donor_area = area[donors]

    def donor_totals(values):
        return np.bincount(owner[donors], weights=values, minlength=count)

    catchment_area = donor_totals(donor_area)
    catchment_precip = donor_totals(precip[donors] * donor_area)
    catchment_pet = donor_totals(pet[donors] * donor_area)
    donor_yield = _fu_runoff_mm(precip[donors], pet[donors]) if yield_mm is None else yield_mm[donors]
    runoff_m3 = donor_totals(donor_yield * donor_area) * 0.001
    downstream, cascade = _downstream_basins(owner, spill_cells, count)

    pool_cells = np.flatnonzero(labels >= 0)
    pool_cells = pool_cells[np.argsort(labels[pool_cells], kind="stable")]
    offsets = np.r_[0, np.bincount(labels[pool_cells], minlength=count).cumsum()]
    lake_stage = np.full(bed.size, np.nan)
    inland_base = np.full(bed.size, np.nan)
    water_class = np.full(bed.size, NO_WATER, dtype=np.uint8)

    def rc(cell):
        return divmod(int(cell), shape[1])

    inflow = np.zeros(count)
    outflow = np.zeros(count)
    by_label = {}
    for label in cascade:
        cells = pool_cells[offsets[label]:offsets[label + 1]]
        pool_area = area[cells]
        pool_bed = bed[cells]
        floor_cell = cells[np.argmin(pool_bed)]
        spill = float(filled[floor_cell])
        spill_area = float(pool_area.sum())
        lake_precip = float(np.dot(precip[cells], pool_area) / spill_area)
        lake_pet = float(np.dot(pet[cells], pool_area) / spill_area)
        deficit = lake_pet - lake_precip
        supply_m3 = runoff_m3[label] + inflow[label]
        equilibrium_area = None
        if deficit > 0.:
            equilibrium_area = float(supply_m3 * 1000. / deficit)
        elif supply_m3 == 0. and lake_precip == 0.:
            equilibrium_area = 0.
        spill_cell = spill_cells[label]
        marine = False
        if forcing.exclude_marine and spill <= 0. and spill_cell >= 0:
            neighbors = mesh.indices[mesh.indptr[spill_cell]:mesh.indptr[spill_cell + 1]]
            marine = not land.ravel()[spill_cell] or np.any(~land.ravel()[neighbors] & (bed[neighbors] <= 0.))
        endorheic = not marine and equilibrium_area is not None and equilibrium_area < spill_area
        stage = None
        kind = NO_WATER
        if endorheic:
            if lake_precip < SALT_FLAT_PRECIP_PET_RATIO * lake_pet or equilibrium_area == 0.:
                kind = SALT_FLAT
                stage = float(bed[floor_cell])
                footprint = cells[pool_bed == stage]
            else:
                fraction = equilibrium_area / spill_area
                kind = FRESH_TAIL_LAKE if fraction >= FRESH_TAIL_LAKE_SPILL_AREA_FRACTION else SALINE_LAKE
                stage = _equilibrium_stage(pool_bed, pool_area, equilibrium_area, spill)
                footprint = cells[pool_bed < stage]
            lake_stage[footprint] = stage
            water_class[footprint] = kind
            lake_stage[floor_cell] = stage
            water_class[floor_cell] = kind
            inland_base[floor_cell] = stage
        else:
            # Surplus over the spill-level lake's net evaporation leaves at the spill.
            outflow[label] = float(supply_m3) if marine else max(float(supply_m3 - deficit * spill_area * 0.001), 0.)
            if not marine and downstream[label] >= 0:
                inflow[downstream[label]] += outflow[label]
        by_label[int(label)] = BasinRecord(
            int(label), rc(floor_cell), rc(spill_cells[label]), spill, float(catchment_area[label]), spill_area,
            float(catchment_precip[label] / catchment_area[label]),
            float(catchment_pet[label] / catchment_area[label]),
            lake_precip, lake_pet, float(runoff_m3[label]), equilibrium_area, stage, kind, endorheic,
            float(inflow[label]), float(outflow[label]), int(downstream[label]), marine)
    records = [by_label[label] for label in range(count)]

    network = DepressionNetwork(filled, order, receiver, labels, owner, spill_cells, downstream, cascade)
    return ClosedBasinsResult(tuple(records), lake_stage.reshape(shape), water_class.reshape(shape),
                              np.isfinite(inland_base).reshape(shape), inland_base.reshape(shape), network)
