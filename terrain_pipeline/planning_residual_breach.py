"""Excavate residual planning pits after the existing sediment passes."""

from heapq import heappop, heappush

import numpy as np

from .drainage import flood_route_arrays
from .planning_basin_fans import MIN_GRADE
from .pyramid_closed_basins import pool_labels


def _least_excavation(work, surface, protected, drains, start):
    """Find the cheapest excavated channel, tracking cost and remaining head."""
    mesh = work.mesh
    states = [(start, surface[start], -1)]
    queue = [(0., 0)]
    visited = {}
    while queue:
        cost, state = heappop(queue)
        cell, level, parent = states[state]
        if parent >= 0 and drains[cell] and level == surface[cell]:
            path, levels = [], []
            while state >= 0:
                cell, level, state = states[state]
                path.append(cell)
                levels.append(level)
            return np.array(path[::-1]), np.array(levels[::-1]), cost
        labels = visited.setdefault(cell, [])
        if any(old_cost <= cost and old_level >= level for old_cost, old_level in labels):
            continue
        labels.append((cost, level))
        for edge in range(mesh.indptr[cell], mesh.indptr[cell + 1]):
            target = int(mesh.indices[edge])
            limit = level - MIN_GRADE * mesh.edge_length_m[edge]
            target_level = min(surface[target], limit)
            if protected[target] and (target_level < surface[target] or not drains[target]):
                continue
            excavation = surface[target] - target_level
            states.append((target, target_level, state))
            heappush(queue, (cost + excavation, len(states) - 1))
    return None


def _flood(mesh, surface, terminal):
    filled, _, _, receiver = flood_route_arrays(
        surface, terminal, mesh.node_x_m, mesh.node_z_m, mesh.indptr, mesh.indices)
    return filled, receiver


def breach_residual(work, terminal, surface_at):
    """Return the excavation inventory and its downstream release cells."""
    mesh = work.mesh
    protected = terminal | ~work.cover | np.isfinite(work.stage)
    rows = []
    skipped = set()
    while True:
        surface = surface_at(work)
        filled, receiver = _flood(mesh, surface, terminal)
        labels, count = pool_labels(surface, filled, mesh.indptr, mesh.indices)
        if not count:
            break
        floors = {}
        for cell in np.flatnonzero(labels >= 0):
            label = labels[cell]
            if label not in floors or surface[cell] < surface[floors[label]]:
                floors[label] = int(cell)
        eligible = (cell for cell in floors.values() if cell not in skipped)
        start = min(eligible, key=lambda cell: (surface[cell], cell), default=None)
        if start is None:
            break
        result = _least_excavation(work, surface, protected, filled == surface, start)
        if result is None:
            skipped.add(start)
            continue
        path, levels, amount = result
        cut = surface[path] - levels
        changed = cut > 0.
        if not changed.any():
            raise ValueError("Residual breach did not excavate any bed")
        work.bed[path[changed]] = levels[changed]
        work.cut[path[changed]] += cut[changed]
        distance = np.linalg.norm(np.diff(work.positions[path], axis=0), axis=1)
        rows.append({"path": path.tolist(), "length_m": float(distance.sum()),
                     "rock_m3": float(amount * mesh.spacing_m**2), "maximum_cut_m": float(cut.max())})
        skipped.clear()

    for row in rows:
        cell = row["path"][-1]
        while receiver[cell] >= 0:
            cell = receiver[cell]
        row["terminal_cell"] = int(cell)
        row["export"] = "marine" if not work.cover[cell] else "frame" if work.frame[cell] else "inland"
    return rows
