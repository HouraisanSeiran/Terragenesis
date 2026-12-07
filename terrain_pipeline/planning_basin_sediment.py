"""Open and deposit in planning basins in spill order."""
import heapq
from dataclasses import dataclass
from itertools import pairwise

import numpy as np
from numba import njit
from scipy.spatial import cKDTree

from .planning_basin_fans import FanSurface, InletSources, settle_fan
from .planning_flow import SECONDS_PER_YEAR, runoff_factor
from .pyramid_closed_basins import SALT_FLAT, _equilibrium_stage

CATEGORY = "A"
VERSION = "planning-basin-sediment-2"
ROCK_TO_SEDIMENT = 2650. / 2100.
ISOSTATIC_LIFT = 1. - 2100. / 3300.


@dataclass(frozen=True)
class BasinForcing:
    age_myr: float
    denudation_m_per_myr: float = 50.
    wetland_depth_m: float = 2.
    area_exponent: float = .45


@dataclass(frozen=True)
class FanForcing(BasinForcing):
    bury_m: float = 0.
    runoff_volume: np.ndarray | None = None


@njit(cache=True)
def land_slope(bed, land, mesh_offsets, neighbors, lengths):
    slope = np.zeros(bed.size)
    for cell in np.flatnonzero(land):
        for edge in range(mesh_offsets[cell], mesh_offsets[cell + 1]):
            target = neighbors[edge]
            if land[target]:
                slope[cell] = max(slope[cell], (bed[cell] - bed[target]) / lengths[edge])
    return slope


def _positions(mesh):
    return np.column_stack((mesh.node_x_m, mesh.node_z_m))


def _group_cells(groups):
    cells = np.flatnonzero(groups >= 0)
    cells = cells[np.argsort(groups[cells], kind="stable")]
    limits = np.r_[0, np.bincount(groups[cells]).cumsum()]
    return [cells[begin:end] for begin, end in pairwise(limits)]


def _terminal(cell, receiver, work):
    while receiver[cell] >= 0:
        cell = receiver[cell]
    if not work.cover[cell]:
        return "marine"
    return "frame" if work.frame[cell] else "inland"


@dataclass
class BasinWork:
    bed: np.ndarray
    cut: np.ndarray
    deposit: np.ndarray
    stage: np.ndarray
    mesh: object
    positions: np.ndarray
    fixed: np.ndarray
    frame: np.ndarray
    cover: np.ndarray
    network: object
    fill_ceiling: np.ndarray
    water_kind: np.ndarray
    bay: np.ndarray
    original: np.ndarray
    breach: np.ndarray | None = None


def _least_cost_path(work, basin_id, spill, minimum_level):
    """Search below the original spill level, through its chosen saddle only."""
    bed, network, mesh = work.bed, work.network, work.mesh
    downstream = network.downstream[basin_id]
    ceiling = network.filled[spill]
    queue = [(0., 0., spill)]
    costs = {spill: (0., 0.)}
    parent = {}
    exit_cell = None
    while queue:
        cost, distance, cell = heapq.heappop(queue)
        if costs[cell] != (cost, distance):
            continue
        datum = bed[cell] if work.cover[cell] else max(bed[cell], 0.)
        if np.isfinite(work.stage[cell]):
            datum = max(datum, work.stage[cell])
        if cell != spill and (work.fixed[cell] or network.filled[cell] < ceiling or
                              (network.labels[cell] >= 0 and network.labels[cell] == downstream)):
            if datum < ceiling:
                exit_cell = cell
                break
            continue
        if work.fixed[cell] or np.isfinite(work.stage[cell]):
            continue
        for edge in range(mesh.indptr[cell], mesh.indptr[cell + 1]):
            target = int(mesh.indices[edge])
            if network.labels[target] == basin_id or network.owner[target] != downstream:
                continue
            if network.filled[target] > ceiling or (
                network.labels[target] >= 0 and network.labels[target] != downstream
            ):
                continue
            length = mesh.edge_length_m[edge]
            excavation = 0. if work.fixed[target] else max(bed[target] - minimum_level, 0.)
            candidate = (cost + excavation * length, distance + length)
            if candidate < costs.get(target, (np.inf, np.inf)):
                costs[target] = candidate
                parent[target] = cell
                heapq.heappush(queue, (*candidate, target))
    if exit_cell is None:
        return np.empty(0, dtype=np.int64)
    path = [exit_cell]
    while path[-1] != spill:
        path.append(parent[path[-1]])
    return np.array(path[::-1])


def _open(work, record, minimum_level, reach_m):
    spill = int(work.network.spill_cells[record.basin_id])
    height = record.spill_elevation_m
    if (record.endorheic or record.marine or reach_m <= 0. or spill < 0 or work.fixed[spill]
            or np.isfinite(work.stage[spill]) or minimum_level >= height):
        return height, 0., 0., 0., []
    path = _least_cost_path(work, record.basin_id, spill, minimum_level)
    if path.size < 2:
        return height, 0., 0., 0., []
    prior = work.bed[path]
    endpoint = prior[-1] if work.cover[path[-1]] else max(prior[-1], 0.)
    if np.isfinite(work.stage[path[-1]]):
        endpoint = max(endpoint, work.stage[path[-1]])
    lower = max(minimum_level, np.nextafter(endpoint, np.inf))
    if lower >= height:
        return height, 0., 0., 0., []
    lengths = np.linalg.norm(np.diff(work.positions[path], axis=0), axis=1)
    # A segment consumes retreat length if its upstream sample needs digging.
    high = height
    for _ in range(48):
        level = (lower + high) * .5
        length = lengths[prior[:-1] > level].sum()
        if length <= reach_m:
            high = level
        else:
            lower = level
    if not lengths[prior[:-1] > high].size or high >= height:
        return height, 0., 0., 0., []
    changed = np.flatnonzero(prior[:-1] > high)
    last = changed[-1]
    # Only the contiguous excavated reach. Stop before low bed or an immutable endpoint.
    first_low = np.flatnonzero(prior[:last + 1] <= high)
    if first_low.size:
        last = first_low[0] - 1
    if last < 0:
        return height, 0., 0., 0., []
    nodes = path[:last + 1]
    cut_level = np.empty(nodes.size)
    cut_level[0] = high
    for index in range(1, nodes.size):
        cut_level[index] = np.nextafter(cut_level[index - 1], -np.inf)
    downstream_cell = path[last + 1]
    if cut_level[-1] <= np.fmax(work.bed[downstream_cell], work.stage[downstream_cell]):
        return height, 0., 0., 0., []
    difference = work.bed[nodes] - cut_level
    work.bed[nodes] = cut_level
    work.cut[nodes] += difference
    return high, float(difference.sum() * work.mesh.spacing_m**2), float(difference.max()), float(lengths[:last + 1].sum()), nodes.tolist()


def _pool_paths(mesh, cells, anchor):
    """Metric distance and predecessor inside the pool, plus its outlet anchor."""
    members = set(cells)
    distance = {anchor: 0.}
    predecessor = {}
    visit_order = []
    queue = [(0., anchor)]
    while queue:
        length, cell = heapq.heappop(queue)
        if distance[cell] != length:
            continue
        visit_order.append(cell)
        for edge in range(mesh.indptr[cell], mesh.indptr[cell + 1]):
            target = int(mesh.indices[edge])
            if target not in members:
                continue
            candidate = length + mesh.edge_length_m[edge]
            if candidate < distance.get(target, np.inf):
                distance[target] = candidate
                predecessor[target] = cell
                heapq.heappush(queue, (candidate, target))
    if not members.issubset(distance):
        raise ValueError("A depression member is disconnected from its outlet anchor")
    return distance, predecessor, visit_order


def _path_rise(mesh, cells, anchor, grade):
    distance, predecessor, visit_order = _pool_paths(mesh, cells, anchor)
    grades = dict(zip(cells, grade, strict=True))
    rise = {anchor: 0.}
    for cell in visit_order[1:]:
        parent = predecessor[cell]
        # Integrate the fan slope along the path so crossing the fan edge
        # cannot reverse the grade along a predecessor link.
        rise[cell] = rise[parent] + (distance[cell] - distance[parent]) * grades[cell]
    return np.array([rise[cell] for cell in cells])


def _deposit_basin(bed, rise, anchor_limit, spill, volume, cell_area):
    """Raise the intercept at the anchor, clipping the surface at the original sill."""
    ceiling = np.minimum(spill, anchor_limit + rise)
    full = np.maximum(ceiling, bed)
    capacity = (full - bed).sum() * cell_area
    if volume >= capacity:
        return full, True
    if volume <= 0.:
        return bed.copy(), False
    low, high = (bed - rise).min(), anchor_limit
    for _ in range(60):
        middle = (low + high) * .5
        used = np.maximum(np.minimum(spill, middle + rise) - bed, 0.).sum() * cell_area
        if used <= volume:
            low = middle
        else:
            high = middle
    return np.maximum(bed, np.minimum(spill, low + rise)), False


@dataclass(frozen=True)
class BasinDeposit:
    outlet: float
    discharge: float
    budget: float
    record: object


def _deposit_and_stage(work, cells, donors, slope, job, sources, forcing):
    outlet, discharge, budget, record = job.outlet, job.discharge, job.budget, job.record
    floor = int(np.ravel_multi_index(record.floor_cell_rc, work.mesh.shape))
    anchor = floor if record.endorheic else int(work.network.spill_cells[record.basin_id])
    grade = np.clip(1.2e-3 * max(discharge, 1e-30)**-.30, 2e-5, 2e-3)
    cell_area = work.mesh.spacing_m**2
    prior = work.bed[cells]
    spill = record.spill_elevation_m
    details = {}
    selected = sources.select(cells, budget) if sources is not None else ()
    if len(selected):
        fan = FanSurface.build(work.mesh, cells, prior, (anchor, spill, grade, forcing.bury_m), sources, selected)
        anchor_level = float(prior.min()) if record.endorheic else outlet
        updated, filled, details = settle_fan(
            fan, record.endorheic, anchor_level, budget * ISOSTATIC_LIFT / cell_area,
            budget, forcing.wetland_depth_m)
        details["trap_lift_m3"] = details.pop("trap_lift_cell_m") * cell_area / ISOSTATIC_LIFT
    else:
        grades = np.full(cells.size, grade)
        steep = donors[slope[donors] > 2e-3]
        if steep.size:
            near, _ = cKDTree(work.positions[steep]).query(work.positions[cells], distance_upper_bound=40_000.)
            grades[np.isfinite(near)] *= 2.5
        rise = _path_rise(work.mesh, cells, anchor, grades)
        updated, filled = _deposit_basin(prior, rise, outlet, spill, budget * ISOSTATIC_LIFT, cell_area)
        if sources is not None:
            details["inlets"] = []
    change = updated - prior
    work.deposit[cells] += change
    work.fill_ceiling[cells[change > 0.]] = spill
    work.bed[cells] = updated
    used = float(change.sum() * cell_area / ISOSTATIC_LIFT)
    equilibrium = record.equilibrium_lake_area_m2
    stage = outlet
    if record.endorheic:
        if equilibrium == 0. or record.water_class == SALT_FLAT:
            stage = float(updated.min())
        else:
            stage = _equilibrium_stage(updated, np.full(cells.size, cell_area), equilibrium, outlet)
    wet = (updated < stage) & (record.endorheic or not filled)
    work.stage[cells] = np.nan
    work.stage[cells[wet]] = stage
    work.water_kind[cells] = record.water_class if record.endorheic else 0
    work.bay[cells] = record.marine
    return used, filled, float(stage), details


def start_sediment(initial, land, outlets, mesh, forcing):
    bed = initial.ravel().copy()
    cover = land.ravel()
    work = BasinWork(bed, np.zeros_like(bed), np.zeros_like(bed), np.full_like(bed, np.nan),
                     mesh, _positions(mesh), outlets.ravel(), outlets.ravel(), cover, None,
                     np.full_like(bed, np.nan), np.zeros(bed.size, np.uint8), np.zeros(bed.size, bool),
                     initial.ravel())
    slope = land_slope(bed, cover, mesh.indptr, mesh.indices, mesh.edge_length_m)
    mean_slope = slope[cover].mean()
    relative_slope = slope / mean_slope if mean_slope > 0. else np.zeros_like(slope)
    local = relative_slope * (forcing.denudation_m_per_myr * forcing.age_myr * mesh.spacing_m**2 * ROCK_TO_SEDIMENT)
    return work, local, slope


def process_basins(work, rock, classification, forcing, local, slope):
    """Conserve each pass and retain the locations of its untrapped sediment."""
    work.network = network = classification.network
    bed, cover = work.bed, work.cover
    owned = cover & (network.owner >= 0)
    count = len(classification.records)
    supplied = np.bincount(network.owner[owned], weights=local[owned], minlength=count)
    incoming, upstream_area = np.zeros(count), np.zeros(count)
    pools = _group_cells(network.labels)
    donors = _group_cells(network.owner)
    sinks = np.zeros(bed.size, dtype=bool)
    export = {"marine": 0., "frame": 0., "inland": 0.}
    carried = np.where(owned, 0., local)
    rows = [None] * count
    sources = (InletSources.trace(network, local, forcing.runoff_volume, work.mesh.spacing_m**2, work.original)
               if isinstance(forcing, FanForcing) else None)
    for basin_id in network.cascade:
        record = classification.records[basin_id]
        cells = pools[basin_id]
        destination = -1 if record.marine else int(network.downstream[basin_id])
        floor = int(np.ravel_multi_index(record.floor_cell_rc, work.mesh.shape))
        runoff_m3 = record.runoff_m3_year + record.upstream_inflow_m3_year
        contributing_area = record.catchment_area_m2 + upstream_area[basin_id]
        q = runoff_m3 / SECONDS_PER_YEAR if record.endorheic else record.outflow_m3_year / SECONDS_PER_YEAR
        rim = int(network.spill_cells[basin_id])
        mean_runoff = q * SECONDS_PER_YEAR * 1000. / contributing_area
        reach = rock.ravel()[max(rim, 0)] * runoff_factor(mean_runoff) * contributing_area**forcing.area_exponent * forcing.age_myr
        lower = float(bed[cells].min())
        if destination >= 0:
            lower = max(lower, classification.records[destination].spill_elevation_m)
        else:
            lower = max(lower, 0.)
        outlet, opening_rock, max_cut, rock_length, path = _open(work, record, lower, reach)
        opening = opening_rock * ROCK_TO_SEDIMENT
        supply = supplied[basin_id] + incoming[basin_id]
        job = BasinDeposit(outlet, q, supply, record)
        deposited, filled, stage, details = _deposit_and_stage(work, cells, donors[basin_id], slope, job, sources, forcing)
        remainder = max(float(supply - deposited), 0.)
        outgoing = 0. if record.endorheic else remainder
        stored = remainder if record.endorheic else 0.
        terminal = "inland" if record.endorheic else "none"
        if record.endorheic:
            sink = int(cells[np.argmin(bed[cells])])
            sinks[sink] = True
        elif destination >= 0:
            incoming[destination] += outgoing + opening
            upstream_area[destination] += contributing_area
            if sources is not None:
                upstream_cell = cells[network.receiver[cells] == rim]
                upstream_cell = upstream_cell[np.argmax(work.original[upstream_cell])]
                sources.spill(rim, upstream_cell, outgoing + opening, contributing_area, record.outflow_m3_year)
        else:
            release = floor if rim < 0 else rim
            terminal = _terminal(release, network.receiver, work)
            export[terminal] += outgoing + opening
            carried[release] += outgoing + opening
        rows[basin_id] = {
            "basin_id": int(basin_id), "endorheic": record.endorheic, "floor_cell_rc": record.floor_cell_rc,
            "spill_cell_rc": record.spill_cell_rc, "downstream_basin_id": destination, "outlet_m": outlet,
            "original_spill_m": record.spill_elevation_m,
            "local_m3": float(supplied[basin_id]), "incoming_m3": float(incoming[basin_id]),
            "deposited_m3": deposited, "stored_m3": stored, "outgoing_m3": outgoing,
            "opening_m3": opening, "opening_rock_m3": opening_rock, "opening_to_basin_id": destination,
            "residual_m3": float(supply - deposited - stored - outgoing), "filled": bool(filled),
            "q_m3_s": q, "max_cut_m": max_cut, "retreat_budget_m": float(reach), "opening_path": path,
            "rock_sill_length_m": rock_length,
            "equilibrium_lake_area_m2": record.equilibrium_lake_area_m2, "stage_m": stage,
            "terminal_kind": terminal, "opening_terminal_kind": terminal if opening else "none",
            **details,
        }
    # Direct coastal and frame catchments never encounter a depression.
    terminal_nodes = terminal_index(network.receiver, network.order)
    direct = ~owned
    marine = ~cover[terminal_nodes]
    inland = cover[terminal_nodes] & ~work.frame[terminal_nodes]
    direct_marine = direct & marine
    export["marine"] += float(local[direct_marine].sum())
    export["frame"] += float(local[direct & ~marine & ~inland].sum())
    export["inland"] += float(local[direct & inland].sum())
    carried[inland] = 0.
    totals = {key: sum(row[key] for row in rows) for key in
              ("local_m3", "deposited_m3", "stored_m3", "opening_m3", "opening_rock_m3")}
    totals["basin_local_m3"] = totals["local_m3"]
    totals["local_m3"] = float(local.sum())
    totals["marine_m3"], totals["frame_m3"] = export["marine"], export["frame"]
    totals["existing_inland_m3"] = export["inland"]
    totals["residual_m3"] = sum(totals[key] for key in ("local_m3", "opening_m3")) - sum(
        totals[key] for key in ("deposited_m3", "stored_m3", "marine_m3", "frame_m3", "existing_inland_m3")
    )
    return sinks, {"records": rows, "summary": totals}, carried


@njit(cache=True)
def terminal_index(receiver, order):
    terminal = np.empty(receiver.size, np.int64)
    for cell in order:
        terminal[cell] = cell if receiver[cell] < 0 else terminal[receiver[cell]]
    return terminal
