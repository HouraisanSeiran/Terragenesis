"""Explicit hash tie ordering for transient integration; original drainage unchanged."""
import numpy as np
from numba import njit
from .drainage import _edge_lengths, _mix64

VERSION = 'global-cell-hash-flood-ties-1'

@njit(cache=True)
def _key_lt(a, b, keys):
    return keys[a] < keys[b] or (keys[a] == keys[b] and a < b)

@njit(cache=True)
def _key_le(a, b, keys):
    return keys[a] < keys[b] or (keys[a] == keys[b] and a <= b)

@njit(cache=True)
def _hash_flood_order(bed, outlets, valid, indptr, indices, filled, order, rank, discovered, heap_level, heap_node,
                keys):
    n = bed.size
    size = 0
    for node in range(n):
        filled[node] = bed[node]
        discovered[node] = outlets[node] or not valid[node]
        rank[node] = -1
        order[node] = -1
        if outlets[node]:
            pos = size
            size += 1
            while pos:
                parent = (pos - 1) // 2
                if (heap_level[parent] < bed[node] or
                    (heap_level[parent] == bed[node] and _key_le(heap_node[parent], node, keys))):
                    break
                heap_level[pos] = heap_level[parent]
                heap_node[pos] = heap_node[parent]
                pos = parent
            heap_level[pos] = bed[node]
            heap_node[pos] = node
    visited = 0
    while size:
        level = heap_level[0]
        current = heap_node[0]
        size -= 1
        if size:
            last_level = heap_level[size]
            last_node = heap_node[size]
            pos = 0
            while 2 * pos + 1 < size:
                child = 2 * pos + 1
                if child + 1 < size and (heap_level[child + 1] < heap_level[child] or
                    (heap_level[child + 1] == heap_level[child] and _key_lt(heap_node[child + 1], heap_node[child], keys))):
                    child += 1
                if (last_level < heap_level[child] or
                    (last_level == heap_level[child] and _key_le(last_node, heap_node[child], keys))):
                    break
                heap_level[pos] = heap_level[child]
                heap_node[pos] = heap_node[child]
                pos = child
            heap_level[pos] = last_level
            heap_node[pos] = last_node
        rank[current] = visited
        order[visited] = current
        visited += 1
        for edge in range(indptr[current], indptr[current + 1]):
            neighbor = indices[edge]
            if discovered[neighbor]:
                continue
            discovered[neighbor] = True
            new_level = max(bed[neighbor], level)
            filled[neighbor] = new_level
            pos = size
            size += 1
            while pos:
                parent = (pos - 1) // 2
                if (heap_level[parent] < new_level or
                    (heap_level[parent] == new_level and _key_le(heap_node[parent], neighbor, keys))):
                    break
                heap_level[pos] = heap_level[parent]
                heap_node[pos] = heap_node[parent]
                pos = parent
            heap_level[pos] = new_level
            heap_node[pos] = neighbor
    if visited != np.count_nonzero(valid):
        raise ValueError('Graph has a component without an explicit outlet')

# --- terrain_pipeline/drainage_kernels.py:114 ---
@njit(cache=True)
def _hash_select_receivers(outlets, valid, lengths, indptr, indices, filled, order, rank, receiver, keys):
    n = valid.size
    receiver[:] = -1
    for k in range(n):
        current = order[k]
        if current < 0:
            continue
        if outlets[current]:
            continue
        best_slope = -1.0
        best_node = -1
        for edge in range(indptr[current], indptr[current + 1]):
            neighbor = indices[edge]
            if not valid[neighbor] or rank[neighbor] >= rank[current] or filled[neighbor] > filled[current]:
                continue
            slope = (filled[current] - filled[neighbor]) / lengths[edge]
            if slope > best_slope or (slope == best_slope and (best_node < 0 or _key_lt(neighbor, best_node, keys))):
                receiver[current] = neighbor
                best_slope = slope
                best_node = neighbor
        if receiver[current] < 0:
            raise ValueError('Non-outlet node has no downstream neighbor')


class HashTieRouting:
    """Reusable working arrays, keyed by absolute native grid coordinates."""
    def __init__(self, mesh, outlets, world_seed, *, accelerator=None):
        self.mesh = mesh
        self.outlets = np.asarray(outlets, bool).ravel()
        n = self.outlets.size
        self.valid = np.ones(n, bool)
        x = np.rint(np.asarray(mesh.node_x_m) / mesh.spacing_m).astype('i8')
        z = np.rint(np.asarray(mesh.node_z_m) / mesh.spacing_m).astype('i8')
        self.keys = _mix64(x.view('u8') ^ _mix64(z.view('u8')) ^ np.uint64(world_seed))
        self.filled = np.empty(n)
        self.order = np.empty(n, dtype='i8')
        self.rank = np.empty(n, dtype='i8')
        self.receiver = np.empty(n, dtype='i8')
        self.discovered = np.empty(n, bool)
        self.heap_level = np.empty(n)
        self.heap_node = np.empty(n, dtype='i8')
        self.accelerator = accelerator
        self.lengths = None
        self.select = None if accelerator is None else accelerator.prepare_receivers(
            mesh, self.outlets, self.keys, _edge_lengths)

    def route(self, bed):
        m = self.mesh
        _hash_flood_order(np.asarray(bed).ravel(), self.outlets, self.valid,
                         m.indptr, m.indices, self.filled, self.order, self.rank,
                         self.discovered, self.heap_level, self.heap_node, self.keys)
        def on_cpu():
            if self.lengths is None:
                self.lengths = _edge_lengths(m.node_x_m, m.node_z_m, m.indptr, m.indices)
            _hash_select_receivers(self.outlets, self.valid, self.lengths,
                                   m.indptr, m.indices, self.filled, self.order, self.rank,
                                   self.receiver, self.keys)

        if self.accelerator is None:
            on_cpu()
        else:
            self.accelerator.select_receivers(self.select, self.filled, self.rank, self.receiver, on_cpu)
        return self.receiver, self.order
