"""Planning-only initial drainage and the evolving inland base and sediment ledger."""

import heapq

import numpy as np
from numba import njit

from .drainage import flood_route_arrays, pool_labels


@njit(cache=True)
def _initial_priority_fill(bed, land, fixed, mesh_offsets, neighbors, rise):
    filled = np.empty_like(bed)
    filled[:] = np.inf
    queue = [(0.0, 0)]
    queue.pop()
    for cell in np.flatnonzero(fixed):
        level = max(bed[cell], 0.0) if land[cell] else bed[cell]
        filled[cell] = level
        heapq.heappush(queue, (level, cell))
    while queue:
        level, cell = heapq.heappop(queue)
        for edge in range(mesh_offsets[cell], mesh_offsets[cell + 1]):
            neighbor = neighbors[edge]
            if filled[neighbor] == np.inf:
                next_level = max(bed[neighbor], level + rise, 0.0)
                filled[neighbor] = next_level
                heapq.heappush(queue, (next_level, np.int64(neighbor)))
    return filled


def fill_initial_bed(bed, land, fixed, mesh, slope):
    """Fill from the sea and open edges with a rise per nominal mesh spacing."""
    outlets = fixed | ~land
    filled = _initial_priority_fill(
        bed.ravel(),
        land.ravel(),
        outlets.ravel(),
        mesh.indptr,
        mesh.indices,
        slope * mesh.spacing_m,
    ).reshape(bed.shape)
    if not np.isfinite(filled).all():
        raise ValueError("Initial planning bed has a component without an outlet")
    return filled


def initial_fill_statistics(initial, filled, land, cell_area_m2):
    rise = filled[land] - initial[land]
    raised = rise[rise > 0.0]
    return {
        "raised_cells": int(raised.size),
        "raised_area_m2": raised.size * cell_area_m2,
        "maximum_m": float(rise.max(initial=0.0)),
        "p99_land_m": float(np.percentile(rise, 99)),
        "p99_raised_m": float(np.percentile(raised, 99)) if raised.size else 0.0,
        "original_below_zero_m2": np.count_nonzero(land & (initial < 0.0))
        * cell_area_m2,
        "filled_below_zero_m2": np.count_nonzero(land & (filled < 0.0)) * cell_area_m2,
    }


@njit(cache=True)
def _collect_sediment(order, receiver, previous, uplift, bed, owner, ledger, area):
    """Receiver first: each descending land cell contributes to its actual terminal."""
    for cell in order:
        downstream = receiver[cell]
        if downstream >= 0:
            owner[cell] = owner[downstream]
            basin = owner[cell]
            if basin >= 0:
                eroded = (previous[cell] + uplift[cell]) - bed[cell]
                if eroded > 0.0:
                    ledger[basin] += eroded * area


def _deposit(bed, cells, spill, volume, area):
    """Raise the bottom to a common plane; return measured volume, export and opening."""
    old = bed[cells]
    capacity = float(np.sum(spill - old)) * area
    if volume >= capacity:
        bed[cells] = spill
        return capacity, volume - capacity, True
    if volume <= 0.0:
        return 0.0, 0.0, False
    levels = np.sort(old)
    required = np.cumsum(np.diff(levels) * np.arange(1, levels.size))
    depth = volume / area
    count = int(np.searchsorted(required, depth, side="right")) + 1
    spent = required[count - 2] if count > 1 else 0.0
    stage = min(spill, levels[count - 1] + (depth - spent) / count)
    while True:
        new = np.maximum(old, stage)
        deposited = float(np.sum(new - old)) * area
        if deposited <= volume:
            break
        # Quantize the common plane toward the floor if rounding would place
        # more sediment than is available. The remainder stays in storage.
        cells_raised = np.count_nonzero(old < stage)
        stage = np.nextafter(
            stage - (deposited - volume) / (area * cells_raised), -np.inf
        )
    bed[cells] = new
    return deposited, 0.0, False


class InlandEpoch:
    """State for one climate cycle; lake stage is independent of the physical floor."""

    def __init__(self, mesh, fixed, mask, stages, settle_every, saved=None):
        self.mesh = mesh
        self.fixed = fixed
        self.cells = np.flatnonzero(mask)
        self.area = mesh.spacing_m**2
        self.settle_every = settle_every
        self.stage = np.array(stages, dtype=np.float64)
        self.opened = np.zeros(self.cells.size, dtype=bool)
        self.pending = np.zeros(self.cells.size)
        self.ledger = np.zeros((3, self.cells.size))  # eroded, deposited, exported (m³)
        if saved is not None:
            for key in ("stage", "opened", "pending", "ledger"):
                getattr(self, key)[...] = saved[key]
        self.owner = np.full(fixed.size, -1, dtype=np.int64)

    def snapshot(self):
        return {
            key: getattr(self, key).tolist()
            for key in ("stage", "opened", "pending", "ledger")
        }

    def totals(self):
        eroded, deposited, exported = self.ledger.sum(axis=1).tolist()
        pending = float(self.pending.sum())
        residual = eroded - deposited - exported - pending
        per_basin = np.abs(
            self.ledger[0] - self.ledger[1] - self.ledger[2] - self.pending
        )
        relative = np.divide(
            per_basin,
            self.ledger[0],
            out=np.zeros_like(per_basin),
            where=self.ledger[0] > 0.0,
        )
        return {
            "eroded_m3": eroded,
            "deposited_m3": deposited,
            "exported_m3": exported,
            "pending_m3": pending,
            "residual_m3": residual,
            "max_basin_relative_error": float(relative.max(initial=0.0)),
            "accepted": int(self.cells.size),
            "opened": int(np.count_nonzero(self.opened)),
        }

    def live(self):
        return self.cells[~self.opened]

    def lift_stage(self, outlet_relief, uplift, foundation):
        live = ~self.opened
        cells = self.cells[live]
        self.stage[live] += uplift[cells]
        outlet_relief[cells] = self.stage[live] - foundation[cells]

    def finish_step(self, previous, bed, uplift, route, settle):
        receiver, order = route
        live = self.live()
        if not live.size:
            return
        # The stage is supplied to donors during incision but is not solid rock.
        bed[live] = previous[live] + uplift[live]
        self.owner[live] = np.flatnonzero(~self.opened)
        captured = np.zeros_like(self.pending)
        _collect_sediment(
            order, receiver, previous, uplift, bed, self.owner, captured, self.area
        )
        self.pending += captured
        self.ledger[0] += captured
        if settle:
            self._settle(bed)

    def _settle(self, bed):
        mesh = self.mesh
        flooded, _, _, _ = flood_route_arrays(
            bed, self.fixed, mesh.node_x_m, mesh.node_z_m, mesh.indptr, mesh.indices
        )
        labels, count = pool_labels(bed, flooded, mesh.indptr, mesh.indices)
        pool_cells = np.flatnonzero(labels >= 0)
        pool_cells = pool_cells[np.argsort(labels[pool_cells], kind="stable")]
        offsets = np.r_[0, np.bincount(labels[pool_cells], minlength=count).cumsum()]

        groups = {}
        for index in np.flatnonzero(~self.opened):
            label = labels[self.cells[index]]
            if label < 0:
                self.ledger[2, index] += self.pending[index]
                self.pending[index] = 0.0
                self.opened[index] = True
            else:
                groups.setdefault(label, []).append(index)
        for label, basins in groups.items():
            cells = pool_cells[offsets[label] : offsets[label + 1]]
            volume = float(self.pending[basins].sum())
            deposited, exported, opened = _deposit(
                bed, cells, flooded[cells[0]], volume, self.area
            )
            if volume:
                share = self.pending[basins] / volume
                self.ledger[1, basins] += deposited * share
                self.ledger[2, basins] += exported * share
                self.pending[basins] = 0.0 if opened else (volume - deposited) * share
            self.opened[basins] = opened
            self.stage[basins] = np.maximum(self.stage[basins], bed[self.cells[basins]])

    def stored_at_cycle_end(self):
        """Volumes below the smallest representable rise along the final filled plane."""
        kept = self.pending > 0.0
        return list(
            zip(self.cells[kept].tolist(), self.pending[kept].tolist(), strict=True)
        )


class PlanningStepObserver:
    """Planning's step observer supplies optional inland evolution to the P2 kernel."""

    def __init__(self, inland, checkpoint):
        self.inland = inland
        self.checkpoint = checkpoint

    def __call__(self, record, bed, state):
        self.checkpoint(record, bed, state)
