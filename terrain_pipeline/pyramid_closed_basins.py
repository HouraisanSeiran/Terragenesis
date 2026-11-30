"""Annual closed basin classification on the pre-erosion uplifted surface."""

from dataclasses import dataclass

import numpy as np
from numba import njit

from terrain_pipeline.drainage import flood_route_arrays, pool_labels

VERSION = "pyramid-closed-basins-fu2-v1"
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


@dataclass(frozen=True)
class ClosedBasinsResult:
    records: tuple[BasinRecord, ...]
    lake_stage_m: np.ndarray
    water_class: np.ndarray
    inland_anchor_mask: np.ndarray
    inland_base_m: np.ndarray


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


def _equilibrium_stage(bed, area, equilibrium_area, spill):
    """Invert the sampled area curve, smoothing its steps for base elevation."""
    levels, group = np.unique(bed, return_inverse=True)
    cumulative_area = np.bincount(group, weights=area).cumsum()
    return float(np.interp(equilibrium_area, np.r_[0., cumulative_area], np.r_[levels, spill]))


def solve_closed_basins(bed_m, land_mask, mesh, monthly_precip_mm, monthly_pet_mm, *,
                        cell_area_m2=None, outlet_mask=None):
    """Classify equal-spill depression groups using (month, row, col) climate.

    Nonland cells and open grid edges are flood outlets by default. Supply
    outlet_mask to replace the open edge assumption; nonland remains open.
    The catchment is all land reaching the group first on the filled surface.
    A spill-connected group can include several raw sinks: P4 approximates
    them with a shared annual stage; individual subpool transfers are P5.
    Lake forcing is averaged over the potential lake footprint at spill.
    Water classes and stages only describe endorheic depressions. A salt
    flat records its bed as the base level, with no positive water depth.
    """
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
    runoff_m3 = donor_totals(_fu_runoff_mm(precip[donors], pet[donors]) * donor_area) * 0.001

    pool_cells = np.flatnonzero(labels >= 0)
    pool_cells = pool_cells[np.argsort(labels[pool_cells], kind="stable")]
    offsets = np.r_[0, np.bincount(labels[pool_cells], minlength=count).cumsum()]
    lake_stage = np.full(bed.size, np.nan)
    inland_base = np.full(bed.size, np.nan)
    water_class = np.full(bed.size, NO_WATER, dtype=np.uint8)
    records = []

    def rc(cell):
        return divmod(int(cell), shape[1])

    for label in range(count):
        cells = pool_cells[offsets[label]:offsets[label + 1]]
        pool_area = area[cells]
        pool_bed = bed[cells]
        floor_cell = cells[np.argmin(pool_bed)]
        spill = float(filled[floor_cell])
        spill_area = float(pool_area.sum())
        lake_precip = float(np.dot(precip[cells], pool_area) / spill_area)
        lake_pet = float(np.dot(pet[cells], pool_area) / spill_area)
        deficit = lake_pet - lake_precip
        equilibrium_area = None
        if deficit > 0.:
            equilibrium_area = float(runoff_m3[label] * 1000. / deficit)
        elif runoff_m3[label] == 0. and lake_precip == 0.:
            equilibrium_area = 0.
        endorheic = equilibrium_area is not None and equilibrium_area < spill_area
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
        records.append(BasinRecord(
            label, rc(floor_cell), rc(spill_cells[label]), spill, float(catchment_area[label]), spill_area,
            float(catchment_precip[label] / catchment_area[label]),
            float(catchment_pet[label] / catchment_area[label]),
            lake_precip, lake_pet, float(runoff_m3[label]), equilibrium_area, stage, kind, endorheic))

    return ClosedBasinsResult(tuple(records), lake_stage.reshape(shape), water_class.reshape(shape),
                              np.isfinite(inland_base).reshape(shape), inland_base.reshape(shape))
