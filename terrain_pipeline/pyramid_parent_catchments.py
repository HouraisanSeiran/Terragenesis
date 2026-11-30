"""Optional P4 receiver proposal for proven parent catchment disagreements."""
from dataclasses import dataclass

import numpy as np
from numba import njit

from terrain_pipeline.drainage import accumulate_graph


@dataclass(frozen=True)
class CatchmentProposal:
    receiver: np.ndarray
    contributing_area_m2: np.ndarray
    changed_cells: np.ndarray
    unresolved_cells: np.ndarray
    unresolved_reason: np.ndarray
    cycle_blocked: bool = False


# Unresolved reason codes. Unknown outlets cannot be proved to drain to the
# wrong parent branch. The other cases are observed conflicts without a repair.
UNKNOWN_ATTACHMENT = 1
PROTECTED_RECEIVER = 2
WOULD_DIVERT_CORRECT_UPSTREAM = 3
NO_DOWNHILL_MESH_LINK = 4


@njit(cache=True)
def _attachments(receiver, order, anchors):
    result = anchors.copy()
    for node in order:
        target = receiver[node]
        if result[node] < 0 and target >= 0:
            result[node] = result[target]
    return result


@njit(cache=True)
def _propose(receiver, order, rank, surface, expected, anchors, protected, local,
             indptr, neighbors, lengths):
    original = _attachments(receiver, order, anchors)
    # Never repair one donor by sending a correctly attached upstream area to
    # the wrong branch. A matched anchor terminates the attachment inquiry.
    accounted = (local > 0) & (expected >= 0) & (expected == original)
    for index in range(order.size - 1, -1, -1):
        node = order[index]
        target = receiver[node]
        if accounted[node] and target >= 0 and anchors[node] < 0:
            accounted[target] = True

    proposed = receiver.copy()
    attached = anchors.copy()
    reason = np.zeros(receiver.size, np.uint8)
    for node in order:
        target = receiver[node]
        if anchors[node] < 0 and target >= 0:
            attached[node] = attached[target]
        label = expected[node]
        if label < 0 or attached[node] == label or (local[node] == 0 and not accounted[node]):
            continue
        if attached[node] < 0:
            reason[node] = UNKNOWN_ATTACHMENT
            continue
        if protected[node] or anchors[node] >= 0 or target < 0:
            reason[node] = PROTECTED_RECEIVER
            continue
        if accounted[node]:
            reason[node] = WOULD_DIVERT_CORRECT_UPSTREAM
            continue
        best = -1
        best_grade = 0.0
        for edge in range(indptr[node], indptr[node + 1]):
            alternative = neighbors[edge]
            if rank[alternative] >= rank[node] or attached[alternative] != label:
                continue
            grade = (surface[node] - surface[alternative]) / lengths[edge]
            if grade > best_grade or (grade == best_grade and grade > 0 and alternative < best):
                best, best_grade = alternative, grade
        if best < 0:
            reason[node] = NO_DOWNHILL_MESH_LINK
        else:
            proposed[node] = best
            attached[node] = label
    return proposed, reason


@njit(cache=True)
def _downstream_first(receiver):
    """A fresh order for arbitrary mesh edges; a short order proves a cycle."""
    donors = np.zeros(receiver.size, np.int32)
    for target in receiver:
        if target >= 0:
            donors[target] += 1
    queue = np.empty(receiver.size, np.int32)
    length = 0
    for node in range(receiver.size):
        if donors[node] == 0:
            queue[length] = node
            length += 1
    head = 0
    while head < length:
        target = receiver[queue[head]]
        head += 1
        if target >= 0:
            donors[target] -= 1
            if donors[target] == 0:
                queue[length] = target
                length += 1
    return queue[:length][::-1].copy()


@njit(cache=True)
def _propose_downhill(receiver, order, elevation_order, surface, expected, anchors, protected,
                      local, indptr, neighbors, lengths):
    original = _attachments(receiver, order, anchors)
    accounted = (local > 0) & (expected >= 0) & (expected == original)
    for index in range(order.size - 1, -1, -1):
        node = order[index]
        target = receiver[node]
        if accounted[node] and target >= 0 and anchors[node] < 0:
            accounted[target] = True

    # A stable same-label anchor or correctly attached flow is sufficient to
    # seed a new path. Work uphill from these seeds irrespective of old rank.
    reached = anchors.copy()
    proposed = receiver.copy()
    reason = np.zeros(receiver.size, np.uint8)
    for node in elevation_order:
        label = expected[node]
        if label < 0:
            continue
        if original[node] == label:
            reached[node] = label
            continue
        if original[node] < 0:
            reason[node] = UNKNOWN_ATTACHMENT
            continue
        if protected[node] or anchors[node] >= 0 or receiver[node] < 0:
            reason[node] = PROTECTED_RECEIVER
            continue
        if accounted[node]:
            reason[node] = WOULD_DIVERT_CORRECT_UPSTREAM
            continue
        best = -1
        best_grade = 0.0
        for edge in range(indptr[node], indptr[node + 1]):
            alternative = neighbors[edge]
            if reached[alternative] != label:
                continue
            grade = (surface[node] - surface[alternative]) / lengths[edge]
            if grade > best_grade or (grade == best_grade and grade > 0 and alternative < best):
                best, best_grade = alternative, grade
        if best < 0:
            reason[node] = NO_DOWNHILL_MESH_LINK
        else:
            proposed[node] = best
            reached[node] = label
    return proposed, reason


def propose_parent_catchment_receivers(
    *, receiver, order, mesh, routing_elevation_m, expected_attachment, inherited_attachment,
    protected_receiver, local_area_m2, allow_new_order=False,
):
    """Try to repair wrong connections without changing land area or locked paths.

    Inputs except `order` align with the native mesh in row-major order.
    `expected_attachment` gives an independently established parent catchment
    label for each fine donor, or -1 if unknown. `inherited_attachment` gives
    the same labels only on actual matched points of the frozen inherited river.
    `protected_receiver` marks all locked donors and fixed outlets. Native land
    area and exterior inflow belong in `local_area_m2` exactly once. The
    proposal uses the original downstream-first order and a strictly downhill
    link on the actual mesh; a required change with no eligible link stays
    unresolved. The diagnostic-only `allow_new_order` permits multi-edge,
    strict-downhill paths outside the old order. Existing edges, including
    forced edges that need not be downhill, remain subject to a global cycle
    check on the combined graph. A cycle discards the whole proposal. Cached
    input arrays are read only.
    """
    count = mesh.shape[0] * mesh.shape[1]

    def aligned(values, name):
        array = np.asarray(values)
        if array.shape not in (mesh.shape, (count,)):
            raise ValueError(f"{name} must align with the mesh")
        return array.ravel()

    original = aligned(receiver, "receiver")
    expected = aligned(expected_attachment, "expected_attachment")
    anchors = aligned(inherited_attachment, "inherited_attachment")
    protected = aligned(protected_receiver, "protected_receiver")
    surface = aligned(routing_elevation_m, "routing_elevation_m")
    local = aligned(local_area_m2, "local_area_m2").astype(np.float64, copy=False)
    order = np.asarray(order)
    if (order.shape != (count,) or any(a.dtype.kind != "i" for a in (original, order, expected, anchors))
            or protected.dtype != bool or (expected < -1).any() or (anchors < -1).any()
            or not np.isfinite(surface).all()):
        raise ValueError("Expected signed graph indices and labels, boolean locks, and finite elevations")
    # Shared accumulation validates weights, receiver range, and order.
    initial_area = accumulate_graph(original, order, local)
    topology = order
    if allow_new_order:
        candidate, reasons = _propose_downhill(
            original, order, np.argsort(surface, kind="stable"), surface, expected, anchors, protected, local,
            mesh.indptr, mesh.indices, mesh.edge_length_m,
        )
        topology = _downstream_first(candidate)
        if topology.size != count:
            unresolved = np.flatnonzero(reasons)
            return CatchmentProposal(original.copy().reshape(mesh.shape), initial_area.reshape(mesh.shape),
                                     np.empty(0, np.intp), unresolved, reasons[unresolved], cycle_blocked=True)
    else:
        rank = np.empty(count, np.int64)
        rank[order] = np.arange(count)
        candidate, reasons = _propose(
            original, order, rank, surface, expected, anchors, protected, local,
            mesh.indptr, mesh.indices, mesh.edge_length_m,
        )
    changed = np.flatnonzero(candidate != original)
    unresolved = np.flatnonzero(reasons)
    area = accumulate_graph(candidate, topology, local) if changed.size else initial_area
    return CatchmentProposal(candidate.reshape(mesh.shape), area.reshape(mesh.shape),
                             changed, unresolved, reasons[unresolved])
