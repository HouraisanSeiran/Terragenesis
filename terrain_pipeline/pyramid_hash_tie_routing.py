"""Explicit hash tie ordering for transient integration; original drainage unchanged."""
import numpy as np
from numba import njit
from .drainage import _mix64

VERSION = 'global-cell-hash-flood-ties-2'  # 2: keys from native lattice indices; domain mask; locked channels

@njit(cache=True)
def _key_lt(a, b, keys):
    return keys[a] < keys[b] or (keys[a] == keys[b] and a < b)

@njit(cache=True)
def _key_le(a, b, keys):
    return keys[a] < keys[b] or (keys[a] == keys[b] and a <= b)

@njit(cache=True)
def _hash_flood_order(bed, outlets, valid, indptr, indices, filled, order, rank, discovered, heap_level, heap_node,
                keys, locked):
    n = bed.size
    size = 0
    for node in range(n):
        filled[node] = bed[node]
        discovered[node] = outlets[node] or locked[node] or not valid[node]
        rank[node] = -1
        order[node] = -1
        # A locked channel cell is a seed at its own (pinned) height, like an outlet.
        if outlets[node] or locked[node]:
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
def _hash_select_receivers(outlets, valid, x, z, indptr, indices, filled, order, rank, receiver, keys,
                           locked_receiver):
    n = valid.size
    receiver[:] = -1
    for k in range(n):
        current = order[k]
        if current < 0:
            continue
        if outlets[current]:
            continue
        if locked_receiver[current] >= 0:
            if rank[locked_receiver[current]] >= rank[current]:
                raise ValueError('A locked channel must descend strictly toward its terminal')
            receiver[current] = locked_receiver[current]
            continue
        best_slope = -1.0
        best_node = -1
        for edge in range(indptr[current], indptr[current + 1]):
            neighbor = indices[edge]
            if not valid[neighbor] or rank[neighbor] >= rank[current] or filled[neighbor] > filled[current]:
                continue
            distance = np.hypot(x[current] - x[neighbor], z[current] - z[neighbor])
            slope = (filled[current] - filled[neighbor]) / distance
            if slope > best_slope or (slope == best_slope and (best_node < 0 or _key_lt(neighbor, best_node, keys))):
                receiver[current] = neighbor
                best_slope = slope
                best_node = neighbor
        if receiver[current] < 0:
            raise ValueError('Non-outlet node has no downstream neighbor')


def _native_indices(mesh, n):
    """Native lattice index of every node.

    A lattice mesh (``shape`` and ``origin_native_xz``) gives them exactly. Any
    other node set (e.g. a renumbered copy) must sit on an aligned frame, where
    rounding the position recovers the index; otherwise this raises.
    """
    if hasattr(mesh, 'shape') and hasattr(mesh, 'origin_native_xz'):
        rows, cols = mesh.shape
        if rows * cols != n:
            raise ValueError('Mesh shape does not match the outlets')
        x = np.tile(np.arange(cols, dtype='i8'), rows) + int(mesh.origin_native_xz[0])
        z = np.repeat(np.arange(rows, dtype='i8'), cols) + int(mesh.origin_native_xz[1])
        return x, z
    fx = np.asarray(mesh.node_x_m) / mesh.spacing_m
    fz = np.asarray(mesh.node_z_m) / mesh.spacing_m
    if max(np.max(np.abs(fx - np.rint(fx)), initial=0.), np.max(np.abs(fz - np.rint(fz)), initial=0.)) > .4:
        raise ValueError('Nodes off an aligned lattice need a mesh with origin_native_xz')
    return np.rint(fx).astype('i8'), np.rint(fz).astype('i8')


class HashTieRouting:
    """Reusable working arrays, keyed by absolute native grid coordinates.

    Tie keys come from each node's native lattice index (``mesh.origin_native_xz``
    plus its row/column), so every window on the same lattice shares them even
    when its metric origin is not a multiple of the spacing.

    ``valid`` (optional) restricts routing to an irregular domain: invalid cells
    get no receiver, never enter ``order``, and no water crosses into them.
    ``route`` then returns an ``order`` holding only the valid cells.

    ``locked_receiver`` (optional, -1 = free) fixes a channel: a locked cell
    always drains to its locked receiver, which must be a mesh neighbour and
    either an outlet or another locked cell, so the channel carries its water
    to an outlet. Locked cells are flood seeds at their own height; their
    heights must descend strictly along the channel. Callers pin their heights.
    """
    def __init__(self, mesh, outlets, world_seed, *, valid=None, locked_receiver=None):
        self.mesh = mesh
        self.outlets = np.asarray(outlets, bool).ravel()
        n = self.outlets.size
        self.valid = np.ones(n, bool) if valid is None else np.array(valid, bool).ravel()
        if self.valid.size != n:
            raise ValueError('Domain mask must match the mesh')
        if np.any(self.outlets & ~self.valid):
            raise ValueError('Outlets must lie inside the routing domain')
        self.locked_receiver = np.full(n, -1, dtype='i8')
        if locked_receiver is not None:
            locked = np.array(locked_receiver, dtype='i8').ravel()
            if locked.size != n or np.any(locked < -1) or np.any(locked >= n):
                raise ValueError('Locked receivers must be -1 or node indices of the mesh')
            cells = np.flatnonzero(locked >= 0)
            targets = locked[cells]
            if np.any(self.outlets[cells]) or not (self.valid[cells].all() and self.valid[targets].all()):
                raise ValueError('Locked channel cells must be valid non-outlet cells with valid receivers')
            if not np.all(self.outlets[targets] | (locked[targets] >= 0)):
                raise ValueError('A locked channel must end at an outlet')
            for cell, target in zip(cells, targets):
                if target not in mesh.indices[mesh.indptr[cell]:mesh.indptr[cell + 1]]:
                    raise ValueError('A locked receiver must be a mesh neighbour')
            self.locked_receiver = locked
        self.locked = self.locked_receiver >= 0
        self.count = int(np.count_nonzero(self.valid))
        x, z = _native_indices(mesh, n)
        self.keys = _mix64(x.view('u8') ^ _mix64(z.view('u8')) ^ np.uint64(world_seed))
        self.filled = np.empty(n)
        self.order = np.empty(n, dtype='i8')
        self.rank = np.empty(n, dtype='i8')
        self.receiver = np.empty(n, dtype='i8')
        self.discovered = np.empty(n, bool)
        self.heap_level = np.empty(n)
        self.heap_node = np.empty(n, dtype='i8')

    def route(self, bed):
        m = self.mesh
        _hash_flood_order(np.asarray(bed).ravel(), self.outlets, self.valid,
                         m.indptr, m.indices, self.filled, self.order, self.rank,
                         self.discovered, self.heap_level, self.heap_node, self.keys, self.locked)
        _hash_select_receivers(self.outlets, self.valid, m.node_x_m, m.node_z_m,
                               m.indptr, m.indices, self.filled, self.order, self.rank,
                               self.receiver, self.keys, self.locked_receiver)
        # Only valid cells are ordered; with no domain mask this is the whole array.
        return self.receiver, self.order[:self.count]
