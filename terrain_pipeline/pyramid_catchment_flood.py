"""Optional P4 pre-solve catchment constraints for independently matched locks."""
from heapq import heappop, heappush

import numpy as np
from numba import njit

ID = "parent-catchment-lock-flood-v1"


@njit(cache=True)
def _parent_labels(receiver, order, labels):
    for node in order:
        if labels[node] == -1 and receiver[node] >= 0:
            labels[node] = labels[receiver[node]]
    return labels


@njit(cache=True)
def _ownership_flood(bed, expected, anchors, protected, indptr, neighbors):
    """Grow one deterministic spill-level tree from each actual inherited anchor."""
    tree = np.full(bed.size, -2, np.int32)
    heap = [(0.0, np.int32(-1))]
    heap.pop()
    for node in range(bed.size):
        if anchors[node] >= 0:
            tree[node] = -1
            heappush(heap, (bed[node], np.int32(node)))
    while heap:
        level, current = heappop(heap)
        label = anchors[current] if anchors[current] >= 0 else expected[current]
        for edge in range(indptr[current], indptr[current + 1]):
            node = neighbors[edge]
            if tree[node] != -2 or protected[node] or expected[node] != label:
                continue
            tree[node] = current
            heappush(heap, (max(level, bed[node]), np.int32(node)))
    return tree


def bind_parent_catchments(*, parent, mesh, child_origin_m, bed_m, land, fixed, boundary,
                           forced, baseline_receiver, baseline_order, threshold_m2):
    """Pin only evidenced same-parent routes; all other cells retain normal flood routing."""
    parent_receiver = parent.receiver.ravel()
    target = np.flatnonzero(parent.land.ravel() & (parent.area_m2.ravel() >= threshold_m2)
                            & (parent_receiver >= 0))
    pz, px = np.divmod(target, parent.land.shape[1])
    rows, cols = mesh.shape
    dx = mesh.spacing_m
    nx = np.floor((parent.origin_m[0] + px * parent.spacing_m - child_origin_m[0]) / dx + .5).astype(int)
    nz = np.floor((parent.origin_m[1] + pz * parent.spacing_m - child_origin_m[1]) / dx + .5).astype(int)
    inside = (nx >= 0) & (nx < cols) & (nz >= 0) & (nz < rows)
    child_nodes = nz[inside] * cols + nx[inside]
    parent_nodes = target[inside]
    direct = boundary.forced_receiver.ravel()[child_nodes]
    original = forced.ravel()
    confirmed = ((np.bincount(child_nodes, minlength=land.size)[child_nodes] == 1)
                 & (direct >= 0) & (direct == original[child_nodes]) & land.ravel()[child_nodes])
    anchors = np.full(land.size, -1, np.int32)
    anchors[child_nodes[confirmed]] = parent_nodes[confirmed]
    labels = np.full(parent.land.size, -1, np.int32)
    labels[target] = -2
    labels[parent_nodes[confirmed]] = parent_nodes[confirmed]
    labels = _parent_labels(parent_receiver, parent.order.ravel(), labels)
    ix = np.floor((child_origin_m[0] + np.arange(cols) * dx - parent.origin_m[0])
                  / parent.spacing_m + .5).astype(int)
    iz = np.floor((child_origin_m[1] + np.arange(rows) * dx - parent.origin_m[1])
                  / parent.spacing_m + .5).astype(int)
    covered = ((iz[:, None] >= 0) & (iz[:, None] < parent.land.shape[0])
               & (ix[None, :] >= 0) & (ix[None, :] < parent.land.shape[1]) & land)
    expected = np.full(mesh.shape, -1, np.int32)
    indices = iz[:, None] * parent.land.shape[1] + ix[None, :]
    expected[covered] = labels[indices[covered]]
    protected = (fixed | ~land | boundary.main_channel_corridor).ravel()
    protected |= original != -2
    # Freeze the entire baseline escape path of each inherited lock, so adding
    # a tributary upstream cannot route a downstream lock back to its own anchor.
    protected = _protect_lock_escapes(protected, baseline_receiver.ravel(), baseline_order.ravel())
    tree = _ownership_flood(np.asarray(bed_m, np.float64).ravel(), expected.ravel(), anchors, protected,
                           mesh.indptr, mesh.indices)
    additions = tree >= 0
    constrained = original.copy()
    constrained[additions] = tree[additions]
    return constrained.reshape(mesh.shape), {
        "confirmed_anchors": int(confirmed.sum()),
        "catchment_pins": int(additions.sum()),
        "unresolved_labelled_unlocked_cells": int(((expected.ravel() >= 0) & ~protected & ~additions).sum()),
    }


@njit(cache=True)
def _protect_lock_escapes(protected, receiver, order):
    for index in range(order.size - 1, -1, -1):
        node = order[index]
        target = receiver[node]
        if protected[node] and target >= 0:
            protected[target] = True
    return protected
