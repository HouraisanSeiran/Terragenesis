"""Candidate inlet fans and budget-limited deposition for planning pools."""

from dataclasses import dataclass
from heapq import heappop, heappush
from itertools import pairwise

import numpy as np
from numba import njit
from scipy.ndimage import gaussian_filter
from scipy.sparse import csr_matrix
from scipy.sparse.csgraph import dijkstra

MIN_GRADE = 2e-5


@njit(cache=True)
def _inlet_loads(network_labels, receiver, order, local, runoff, area, original):
    """Trace each outside donor to its first entry, including its last upstream cell."""
    size = local.size
    entry = np.full(size, -1, np.int64)
    predecessor = np.full(size, -1, np.int64)
    loads = np.zeros((size, 3))
    upstream = np.full(size, -np.inf)
    for cell in order:
        target = receiver[cell]
        if network_labels[cell] >= 0:
            entry[cell] = cell
        elif target >= 0 and entry[target] >= 0:
            entry[cell] = inlet = entry[target]
            predecessor[cell] = cell if network_labels[target] >= 0 else predecessor[target]
            loads[inlet, 0] += local[cell]
            loads[inlet, 1] += area
            loads[inlet, 2] += runoff[cell]
            upstream[inlet] = max(upstream[inlet], original[predecessor[cell]])
    return entry, predecessor, loads, upstream


@dataclass
class InletSources:
    entry: np.ndarray
    predecessor: np.ndarray
    loads: np.ndarray
    upstream: np.ndarray
    original: np.ndarray

    @classmethod
    def trace(cls, network, local, runoff, area, original):
        return cls(*_inlet_loads(network.labels, network.receiver, network.order, local,
                                 runoff, area, original), original)

    def spill(self, rim, source, sediment, area, water):
        inlet = self.entry[rim]
        if inlet < 0:
            raise ValueError("Upstream spill has no receiving inlet")
        predecessor = self.predecessor[rim]
        if predecessor < 0:
            predecessor = source
        self.loads[inlet] += sediment, area, water
        self.upstream[inlet] = max(self.upstream[inlet], self.original[predecessor])

    def select(self, cells, supply):
        candidates = np.flatnonzero(self.loads[cells, 1] > 0.)
        if cells.size < 10 or not candidates.size:
            return np.empty(0, dtype=np.int64)
        sediment = self.loads[cells[candidates], 0]
        ranked = np.lexsort((cells[candidates], -sediment))
        selected = ranked[sediment[ranked] >= .05 * supply][:8]
        return candidates[selected if selected.size else ranked[:1]]


def _pool_graph(mesh, nodes):
    local = {node: index for index, node in enumerate(nodes)}
    offsets, neighbors, lengths = [0], [], []
    for cell in nodes:
        for edge in range(mesh.indptr[cell], mesh.indptr[cell + 1]):
            target = local.get(mesh.indices[edge])
            if target is not None:
                neighbors.append(target)
                lengths.append(mesh.edge_length_m[edge])
        offsets.append(len(neighbors))
    return csr_matrix((lengths, neighbors, offsets), shape=(nodes.size, nodes.size))


def _bed_residual(bed, cells, shape):
    rows, columns = np.unravel_index(cells, shape)
    rows, columns = rows - rows.min(), columns - columns.min()
    tile_shape = (rows.max() + 1, columns.max() + 1)
    values, mask = np.zeros(tile_shape), np.zeros(tile_shape)
    values[rows, columns] = bed
    mask[rows, columns] = 1.
    lowpass = gaussian_filter(values, 2., mode="constant")[rows, columns]
    weight = gaussian_filter(mask, 2., mode="constant")[rows, columns]
    return bed - lowpass / weight


@njit(cache=True)
def _naturally_drained(target, anchor, offsets, neighbors):
    """Identify cells that already reach the anchor on the unraised surface."""
    natural = np.zeros(target.size, np.bool_)
    natural[anchor] = True
    for cell in np.argsort(target):
        if natural[cell]:
            continue
        for edge in range(offsets[cell], offsets[cell + 1]):
            downhill = neighbors[edge]
            if natural[downhill] and target[downhill] < target[cell]:
                natural[cell] = True
                break
    return natural


@njit(cache=True)
def _raise_traps(target, anchor, spill, offsets, neighbors, lengths):
    """Find the least capped surface with epsilon fall along a path to the anchor."""
    raised = np.full(target.size, np.inf)
    raised[anchor] = target[anchor]
    queue = [(raised[anchor], np.int64(anchor))]
    while queue:
        level, cell = heappop(queue)
        if raised[cell] != level:
            continue
        for edge in range(offsets[cell], offsets[cell + 1]):
            neighbor = neighbors[edge]
            candidate = max(target[neighbor], min(spill, level + MIN_GRADE * lengths[edge]))
            if candidate < raised[neighbor]:
                raised[neighbor] = candidate
                heappush(queue, (candidate, np.int64(neighbor)))
    return raised


@dataclass
class FanSurface:
    cells: np.ndarray
    bed: np.ndarray
    graph: csr_matrix
    anchor: int
    distance_m: np.ndarray
    spill: float
    grade: float
    residual: np.ndarray
    bury_m: float
    inlets: np.ndarray
    inlet_distance_m: np.ndarray
    loads: np.ndarray
    radii_m: np.ndarray
    height_m: np.ndarray
    upstream_m: np.ndarray

    @classmethod
    def build(cls, mesh, cells, bed, geometry, sources, selected):
        anchor_cell, spill, grade, bury_m = geometry
        internal = np.searchsorted(cells, anchor_cell)
        if internal < cells.size and cells[internal] == anchor_cell:
            nodes, anchor = cells, int(internal)
        else:
            nodes, anchor = np.r_[cells, anchor_cell], cells.size
        graph = _pool_graph(mesh, nodes)
        distance = dijkstra(graph, directed=True, indices=anchor)[:cells.size]
        inlet_distances = dijkstra(graph[:cells.size, :cells.size], directed=True, indices=selected)
        if not (np.isfinite(distance).all() and np.isfinite(inlet_distances).all()):
            raise ValueError("A pool member is disconnected from its anchor or an inlet")
        loads = sources.loads[cells[selected]]
        area_km2 = loads[:, 1] / 1e6
        radius_km = np.clip(1.2 * area_km2**.48, 12., .65 * distance.max() / 1000.)
        grade_m_per_km = 3. - 2.5 * np.clip((np.log10(area_km2) - 3.) / 2., 0., 1.)
        residual = _bed_residual(bed, cells, mesh.shape) if bury_m else np.zeros_like(bed)
        return cls(cells, bed, graph, anchor, distance, spill, grade, residual, bury_m, selected,
                   inlet_distances, loads, radius_km * 1000., radius_km * grade_m_per_km,
                   sources.upstream[cells[selected]])

    def heights(self, intercept):
        axial_at_inlets = intercept + self.grade * self.distance_m[self.inlets]
        return np.clip(self.upstream_m - axial_at_inlets, 0., self.height_m)

    def target(self, intercept):
        heights = self.heights(intercept)
        fan = np.max(heights[:, None] * np.exp(-self.inlet_distance_m / self.radii_m[:, None]), axis=0)
        target = intercept + self.grade * self.distance_m + fan
        if self.bury_m:
            # Cap only positive residuals so burial cannot reverse the rise of the target.
            target += np.exp(-np.maximum(target - self.bed, 0.) / self.bury_m) * np.minimum(
                self.residual, self.bury_m)
        target = np.maximum(self.bed, np.minimum(self.spill, target))
        external = self.anchor == self.cells.size
        with_anchor = np.r_[target, intercept] if external else target
        raised = _raise_traps(with_anchor, self.anchor, self.spill, self.graph.indptr,
                              self.graph.indices, self.graph.data)[:self.cells.size]
        return raised, target

    def weights(self):
        sediment = self.loads[:, 0]
        return sediment / sediment.sum() if sediment.sum() else np.full(sediment.size, 1. / sediment.size)

    def diagnostics(self, intercept, supply):
        return [
            {"cell": int(self.cells[index]), "selected_weight": float(weight),
             "supply_share": float(load[0] / supply) if supply else 0.,
             "sediment_m3": float(load[0]), "area_km2": float(load[1] / 1e6),
             "water_m3_year": float(load[2]), "radius_m": float(radius), "height_m": float(height)}
            for index, weight, load, radius, height in zip(
                self.inlets, self.weights(), self.loads, self.radii_m, self.heights(intercept), strict=True)
        ]


def advance(thickness, priority, depth_budget):
    """Spend the remaining budget on just the last reached cell."""
    ordered = np.argsort(priority, kind="stable")
    capacity = thickness[ordered]
    previous = np.r_[0., np.cumsum(capacity[:-1])]
    change = np.zeros_like(thickness)
    change[ordered] = np.clip(depth_budget - previous, 0., capacity)
    return change


def _inland_target(fan, floor, depth_budget):
    def evaluate(intercept):
        updated, raw = fan.target(intercept)
        return (updated - fan.bed).sum(), updated, raw

    intercepts = np.linspace(floor, fan.spill, 129)
    capacities = np.array([evaluate(level)[0] for level in intercepts])
    tolerance = 1e-10 * max(1., np.max(capacities))
    for index, (earlier, later) in enumerate(pairwise(capacities)):
        if later < earlier - tolerance:
            raise ValueError(
                f"Non-monotone inland fan volume at cells starting {fan.cells[0]}: "
                f"intercepts {intercepts[index]:.6f}, {intercepts[index + 1]:.6f} m; "
                f"volumes {earlier:.9g}, {later:.9g} cell-metres")
    if depth_budget >= capacities[-1]:
        _, raised, raw = evaluate(fan.spill)
        return raised, raw, raised, fan.spill, True
    if depth_budget <= capacities[0]:
        capacity, raised, raw = evaluate(floor)
        fraction = depth_budget / capacity if capacity else 0.
        return fan.bed + (raised - fan.bed) * fraction, raw, raised, floor, False
    upper_index = np.searchsorted(capacities, depth_budget, side="right")
    low, high = intercepts[upper_index - 1:upper_index + 1]
    low_value, high_value = capacities[upper_index - 1:upper_index + 1]
    for _ in range(50):
        middle = (low + high) * .5
        volume, _, _ = evaluate(middle)
        if not low_value - tolerance <= volume <= high_value + tolerance:
            raise ValueError(f"Non-monotone inland fan volume during bisection at {fan.cells[0]}")
        if volume <= depth_budget:
            low, low_value = middle, volume
        else:
            high, high_value = middle, volume
    _, raised, raw = evaluate(low)
    return raised, raw, raised, low, False


def settle_fan(fan, endorheic, anchor_level, bed_volume, supply, wetland_depth):
    if endorheic:
        updated, raw, raised, anchor_level, filled = _inland_target(fan, anchor_level, bed_volume)
    else:
        raised, raw = fan.target(anchor_level)
        thickness = raised - fan.bed
        filled = bed_volume >= thickness.sum()
        priority = np.min(fan.inlet_distance_m / np.sqrt(fan.weights()[:, None]), axis=0)
        updated = raised if filled else fan.bed + advance(thickness, priority, bed_volume)
    open_water = (anchor_level - updated >= wetland_depth) if not (endorheic or filled) else np.zeros_like(updated, bool)
    with_anchor = np.r_[raw, anchor_level] if fan.anchor == fan.cells.size else raw
    natural = _naturally_drained(with_anchor, fan.anchor, fan.graph.indptr, fan.graph.indices)[:fan.cells.size]
    grade_lift = np.maximum(updated - raw, 0.)
    applied = natural & (grade_lift > 0.)
    diagnostics = {
        "inlets": fan.diagnostics(anchor_level, supply),
        "trap_lift_cell_m": float(np.maximum(updated - raw, 0.).sum()),
        "water_cells": int(open_water.sum()),
        "outlet_distance_median_m": float(np.median(fan.distance_m[open_water])) if open_water.any() else None,
        "main_inlet_distance_median_m": float(np.median(fan.inlet_distance_m[0, open_water])) if open_water.any() else None,
        "epsilon_grade_target_cells": fan.cells[natural & (raised > raw)].tolist(),
        "epsilon_grade_lift": [
            (int(cell), float(lift))
            for cell, lift in zip(fan.cells[applied], grade_lift[applied], strict=True)
        ],
    }
    if fan.bury_m:
        clipped = fan.residual > fan.bury_m
        diagnostics["residual_clipped"] = [
            (int(cell), float(residual))
            for cell, residual in zip(fan.cells[clipped], fan.residual[clipped], strict=True)
        ]
    return updated, filled, diagnostics
