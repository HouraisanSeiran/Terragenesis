"""Route child areas through actual downstream neighbours of the parent grid."""

from heapq import heappop, heappush

import numpy as np
from numba import njit

from .pyramid_catchment_flood import _protect_lock_escapes


ALGORITHM_ID = "pyramid-parent-parcel-route-v3"
DIAGONAL_ALGORITHM_ID = "pyramid-parent-parcel-route-diagonal-v1"


@njit(cache=True)
def _route_parcels(bed, owner, fixed, parent_receiver, parent_order, baseline, baseline_order,
                   protected, forced, indptr, neighbors):
    """Use a single real crossing for an unseeded parcel; no imported area."""
    parent_count = parent_receiver.size
    heads = np.full(parent_count, -1, dtype=np.int32)
    links = np.full(owner.size, -1, dtype=np.int32)
    for node in range(owner.size - 1, -1, -1):
        parcel = owner[node]
        if parcel >= 0:
            links[node] = heads[parcel]
            heads[parcel] = node

    # Keep all inherited paths and their terminal escape. Remember the
    # first parent cell their actual path enters after leaving this parcel.
    escape = np.full(owner.size, -2, dtype=np.int32)
    result = forced.copy()
    for cell in baseline_order:
        dst = baseline[cell]
        if dst < 0:
            escape[cell] = owner[cell]
        elif protected[cell]:
            result[cell] = dst
            escape[cell] = escape[dst] if owner[cell] == owner[dst] else owner[dst]

    connected = np.zeros(owner.size, dtype=np.bool_)
    queue = [(0.0, np.int32(-1))]
    queue.pop()
    routed = 0
    missing_crossings = 0
    for parcel in parent_order:
        parent_dst = parent_receiver[parcel]
        head = heads[parcel]
        node = head
        while node >= 0:
            if (fixed[node] and parent_dst < 0) or (protected[node] and not fixed[node]
                                                  and escape[node] == parent_dst):
                connected[node] = True
                heappush(queue, (bed[node], np.int32(node)))
            node = links[node]

        had_outlet = bool(queue)
        while True:
            while queue:
                level, node = heappop(queue)
                for index in range(indptr[node], indptr[node + 1]):
                    neighbor = neighbors[index]
                    if (owner[neighbor] != parcel or connected[neighbor]
                            or fixed[neighbor] or protected[neighbor]):
                        continue
                    connected[neighbor] = True
                    result[neighbor] = node
                    routed += 1
                    heappush(queue, (max(level, bed[neighbor]), np.int32(neighbor)))
            if parent_dst < 0:
                break
            # Protected channels, water and the window edge can split a
            # parcel. Find a real crossing for each unattached component
            # that touches the already routed downstream parcel.
            best_level = np.inf
            donor = np.int32(-1)
            downstream = np.int32(-1)
            node = head
            while node >= 0:
                if not (fixed[node] or protected[node] or connected[node]):
                    for index in range(indptr[node], indptr[node + 1]):
                        dst = neighbors[index]
                        if owner[dst] != parent_dst or not (connected[dst] or fixed[dst]):
                            continue
                        level = max(bed[node], bed[dst])
                        if level < best_level:
                            best_level = level
                            donor, downstream = np.int32(node), np.int32(dst)
                node = links[node]
            if donor < 0:
                if not had_outlet and head >= 0:
                    missing_crossings += 1
                break
            connected[donor] = True
            result[donor] = downstream
            routed += 1
            had_outlet = True
            heappush(queue, (best_level, donor))
    return result, routed, missing_crossings


@njit(cache=True)
def _connect_diagonal_parcels(owner, parent_receiver, parent_cols, indptr, neighbors,
                              offset_x, offset_z, parent_ratio, fixed, protected):
    """Supply a real mesh crossing at a coarse drainage corner if none exists."""
    rows, cols = owner.shape
    labels = owner.ravel()
    bridged = 0
    unconnected = 0
    for source in range(parent_receiver.size):
        target = parent_receiver[source]
        if target < 0:
            continue
        sz, sx = divmod(source, parent_cols)
        tz, tx = divmod(target, parent_cols)
        if abs(tx - sx) != 1 or abs(tz - sz) != 1:
            continue
        x = (sx + tx) * parent_ratio / 2 + offset_x
        z = (sz + tz) * parent_ratio / 2 + offset_z
        if x < 1 or x > cols - 2 or z < 1 or z > rows - 2:
            continue
        other_a, other_b = sz * parent_cols + tx, tz * parent_cols + sx
        # Keep both original ownerships at corners with competing diagonals.
        if parent_receiver[other_a] == other_b or parent_receiver[other_b] == other_a:
            continue
        crossing = False
        best = -1
        best_distance = np.inf
        for row in range(max(0, int(z) - 2), min(rows, int(z) + 4)):
            for col in range(max(0, int(x) - 2), min(cols, int(x) + 4)):
                node = row * cols + col
                label = labels[node]
                if label < 0:
                    continue
                touches_source, touches_target = False, False
                for edge in range(indptr[node], indptr[node + 1]):
                    other = labels[neighbors[edge]]
                    touches_source |= other == source
                    touches_target |= other == target
                if (label == source and touches_target) or (label == target and touches_source):
                    crossing = True
                if (label != other_a and label != other_b) or fixed[node] or protected[node]:
                    continue
                if touches_source and touches_target:
                    distance = (col - x) ** 2 + (row - z) ** 2
                    if distance < best_distance:
                        best, best_distance = node, distance
        if not crossing:
            if best >= 0:
                # Move membership, never area weights or existing fixed/locked paths.
                labels[best] = source
                bridged += 1
            else:
                unconnected += 1
    return bridged, unconnected


def bind_parent_partition(*, parent, mesh, child_origin_m, bed_m, land, fixed, forced,
                          baseline_receiver, baseline_order, connect_diagonals=False):
    """Fit each seeded parcel on the child Delaunay graph before erosion.

    Snap ownership by the native cell centre. An unresolved parcel retains
    ordinary terrain-driven routing. Existing channel escapes are immutable.
    """
    rows, cols = mesh.shape
    dx = mesh.spacing_m
    x = np.floor((child_origin_m[0] + np.arange(cols) * dx - parent.origin_m[0])
                 / parent.spacing_m + .5).astype(np.int32)
    z = np.floor((child_origin_m[1] + np.arange(rows) * dx - parent.origin_m[1])
                 / parent.spacing_m + .5).astype(np.int32)
    ph, pw = parent.land.shape
    owner = z[:, None] * pw + x
    covered = (z[:, None] >= 0) & (z[:, None] < ph) & (x >= 0) & (x < pw)
    owner[~(covered & (land | fixed))] = -1
    source = np.asarray(forced).ravel()
    baseline = baseline_receiver.ravel()
    order = baseline_order.ravel()
    protected = _protect_lock_escapes(source >= 0, baseline, order)
    stats = {"protected_channel_escape_cells": int(protected.sum())}
    if connect_diagonals:
        x_offset = (parent.origin_m[0] - child_origin_m[0]) / dx
        z_offset = (parent.origin_m[1] - child_origin_m[1]) / dx
        bridged, missing = _connect_diagonal_parcels(
            owner, parent.receiver.ravel(), pw, mesh.indptr, mesh.indices, x_offset, z_offset,
            parent.spacing_m / dx, fixed.ravel(), protected,
        )
        stats.update(diagonal_parcel_contacts=bridged, diagonal_parcel_contacts_unresolved=missing)
    result, pinned, unresolved = _route_parcels(
        np.asarray(bed_m, dtype=np.float64).ravel(), owner.ravel(), fixed.ravel(), parent.receiver.ravel(),
        parent.order.ravel(), baseline, order, protected, source, mesh.indptr, mesh.indices,
    )
    stats.update(partition_pins=pinned, missing_parent_crossings=unresolved)
    return result.reshape(mesh.shape), stats
