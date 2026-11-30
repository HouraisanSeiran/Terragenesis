"""Local tributary candidates funded by runoff already assigned to the parent grid."""
from dataclasses import dataclass

import numpy as np
from numba import njit

from terrain_pipeline.drainage import strict_receivers
from terrain_pipeline.pyramid_terrain_levels import raster_perimeter


@dataclass(frozen=True)
class LocalTributaries:
    # Local and parent cell indices are zero-based row-major indices.
    cell: np.ndarray
    receiver: np.ndarray
    branch_index: np.ndarray
    entry_cell: np.ndarray
    confluence_cell: np.ndarray
    parent_cell: np.ndarray
    source_cell_count: np.ndarray
    # Attribution only: this runoff is already part of the inherited flow.
    monthly_attributed_m3: np.ndarray


@njit(cache=True)
def _branch_entries(receiver, parent, eligible, inherited):
    """Memoize the last non-channel cell on same-parent strict downhill paths."""
    unseen = -2
    entries = np.full(receiver.size, unseen, np.int32)
    for cell in range(receiver.size):
        if entries[cell] != unseen:
            continue
        node = cell
        entry = -1
        while entries[node] == unseen:
            target = receiver[node]
            if not eligible[node] or inherited[node] or target < 0 or parent[target] != parent[node]:
                break
            if inherited[target]:
                if eligible[target]:
                    entry = node
                break
            node = target
        if entries[node] != unseen:
            entry = entries[node]
        # Rewalk only the unresolved prefix; strict downhill guarantees no cycles.
        node = cell
        while entries[node] == unseen:
            entries[node] = entry
            target = receiver[node]
            if not eligible[node] or inherited[node] or target < 0 or parent[target] != parent[node]:
                break
            if inherited[target]:
                break
            node = target
    return entries


def build_local_tributaries(
    bed_m, mesh, *, land_mask, inherited_centerline, parent_cell, monthly_parent_runoff_m3,
    expected_children_per_parent=256,
):
    """Attribute existing monthly runoff to local branches entering frozen centerlines.

    Supply is the parent's local runoff volume before it joins the parent river.
    Each native cell accounts for one equal share of a complete parent cell's
    volume. Only land with a strict downhill path wholly within the same parent
    cell and away from the local perimeter can deliver a share. We neither
    redistribute unused shares nor add attributed water to the inherited flow.
    """
    bed = np.asarray(bed_m)
    land = np.asarray(land_mask)
    inherited = np.asarray(inherited_centerline)
    parents = np.asarray(parent_cell)
    monthly = np.asarray(monthly_parent_runoff_m3, dtype=np.float64)
    if (bed.ndim != 2 or not all(bed.shape) or bed.size > np.iinfo(np.int32).max
            or bed.shape != mesh.shape or land.shape != bed.shape
            or inherited.shape != bed.shape or parents.shape != bed.shape
            or land.dtype != bool or inherited.dtype != bool or parents.dtype.kind not in "iu"):
        raise ValueError("Bed, land, frozen centerline, and integer parent indices must share the local mesh shape")
    if monthly.ndim not in (2, 3) or monthly.shape[0] != 12:
        raise ValueError("Expected 12 monthly parent runoff volume grids")
    monthly = monthly.reshape(12, -1)
    if (not np.isfinite(monthly).all() or (monthly < 0).any() or (parents < -1).any()
            or (parents >= monthly.shape[1]).any()):
        raise ValueError("Parent volumes and parent cell indices must be valid")
    if type(expected_children_per_parent) is not int or expected_children_per_parent <= 0:
        raise ValueError("Expected a positive native cell count for each complete parent cell")
    perimeter = raster_perimeter(bed.shape)
    mapped = parents >= 0
    counts = np.bincount(parents[mapped].astype(np.intp), minlength=monthly.shape[1])
    if (counts > expected_children_per_parent).any():
        raise ValueError("A parent cell includes too many native cells")
    # A parent is eligible only with its full footprint present. Land and the
    # local perimeter then determine which shares actually reach a confluence.
    complete = np.zeros(bed.shape, bool)
    complete[mapped] = counts[parents[mapped]] == expected_children_per_parent
    eligible = land & complete & ~perimeter
    receiver = strict_receivers(bed, mesh, valid_mask=land, outlet_mask=inherited | perimeter)[0]
    entries = _branch_entries(receiver, parents.ravel(), eligible.ravel(), inherited.ravel())
    cell = np.flatnonzero(entries >= 0)
    entry = cell[entries[cell] == cell]
    branch_by_entry = np.full(entries.size, -1, np.int32)
    branch_by_entry[entry] = np.arange(entry.size, dtype=np.int32)
    branch_index = branch_by_entry[entries[cell]]
    count = np.bincount(branch_index, minlength=entry.size)
    source_parent = parents.ravel()[entry]
    attributed = monthly[:, source_parent] * (count / expected_children_per_parent)
    return LocalTributaries(cell, receiver[cell], branch_index, entry, receiver[entry], source_parent,
                            count, attributed)
