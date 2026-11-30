"""Transfer elevation and drainage boundary data between erosion grids."""

from dataclasses import dataclass
from heapq import heappop, heappush
from math import ceil, floor

import numpy as np
from numba import njit

from .drainage import IrregularMesh


@dataclass(frozen=True)
class ErosionBoundary:
    """Child-grid arrays in row (z), column (x) order with flat receiver IDs."""

    initial_bed_m: np.ndarray
    floor_m: np.ndarray | None
    inflow_area_m2: np.ndarray
    outlet_elevation_m: np.ndarray
    main_channel_centerline: np.ndarray
    main_channel_corridor: np.ndarray
    forced_receiver: np.ndarray
    outlet_travel_time: np.ndarray | None = None

    def constrain_receivers(self, mesh: IrregularMesh) -> np.ndarray:
        """Connect the inherited path on the solver's jittered Delaunay mesh."""
        if mesh.shape != self.forced_receiver.shape:
            raise ValueError("mesh and inherited boundary shapes differ")

        planned = self.forced_receiver.ravel()
        constrained = planned.copy()
        corridor = self.main_channel_corridor.ravel()
        cols = mesh.shape[1]
        needs_repair = False
        for source in np.flatnonzero(planned >= 0):
            target = int(planned[source])
            neighbors = mesh.indices[mesh.indptr[source]:mesh.indptr[source + 1]]
            if target in neighbors:
                continue

            # Some raster diagonals are absent from the jittered mesh. Use
            # available unclaimed corridor nodes without changing a confluence.
            queue = [int(source)]
            predecessor = {int(source): -1}
            destination = target
            merge = None
            shortcut = None
            source_z, source_x = divmod(source, cols)
            target_z, target_x = divmod(target, cols)
            min_x, max_x = min(source_x, target_x) - 2, max(source_x, target_x) + 2
            min_z, max_z = min(source_z, target_z) - 2, max(source_z, target_z) + 2
            for node in queue:
                for neighbor in mesh.indices[mesh.indptr[node]:mesh.indptr[node + 1]]:
                    neighbor = int(neighbor)
                    if neighbor in predecessor:
                        continue
                    z, x = divmod(neighbor, cols)
                    if not (min_x <= x <= max_x and min_z <= z <= max_z):
                        continue
                    if neighbor != target and not corridor[neighbor]:
                        continue
                    if neighbor != target and constrained[neighbor] != -2:
                        # An adjacent branch can stand in for the missing
                        # diagonal if it already joins the intended target.
                        downstream = neighbor
                        seen = set()
                        while downstream >= 0 and downstream not in (source, target) and downstream not in seen:
                            seen.add(downstream)
                            downstream = int(constrained[downstream])
                        if downstream == target and merge is None:
                            merge = (neighbor, node)
                        if neighbor == planned[target] and shortcut is None:
                            shortcut = (neighbor, node)
                        continue
                    predecessor[neighbor] = node
                    if neighbor == target:
                        break
                    queue.append(neighbor)
                if target in predecessor:
                    break
            if target not in predecessor:
                if merge is None:
                    merge = shortcut
                if merge is None:
                    needs_repair = True
                    continue
                destination, upstream = merge
                predecessor[destination] = upstream
            node = destination
            while node != source:
                upstream = predecessor[node]
                constrained[upstream] = node
                node = upstream
        if needs_repair:
            return _connect_corridor(mesh, planned, constrained, corridor,
                                     self.main_channel_centerline.ravel())
        return constrained.reshape(mesh.shape)


def _connect_corridor(mesh, planned, preferred, corridor, centerline):
    """Resolve overlapping tracks together, routing from their downstream ends."""
    terminal = np.zeros_like(corridor)
    targets = planned[planned >= 0]
    terminal[targets[planned[targets] < 0]] = True
    terminal |= centerline & (planned < 0)
    # A connected component of projected river cells is allowed to merge where
    # tracks overlap. Only intended endpoints can seed the downstream search.
    result = np.full_like(planned, -2)
    result[planned == -1] = -1
    distance = np.full(planned.size, np.inf)
    queue = [(0.0, int(node)) for node in np.flatnonzero(terminal)]
    distance[terminal] = 0.0
    while queue:
        cost, node = heappop(queue)
        if cost != distance[node]:
            continue
        for upstream in mesh.indices[mesh.indptr[node]:mesh.indptr[node + 1]]:
            if not corridor[upstream] or planned[upstream] == -1:
                continue
            # Already connected preferred routes keep distance zero. Repair
            # missing links without rerouting the rest of the river network.
            weight = 0.0
            if preferred[upstream] != node:
                weight = 1.0 if centerline[upstream] else 2.0
            candidate = cost + weight
            if candidate < distance[upstream]:
                result[upstream] = node
                distance[upstream] = candidate
                heappush(queue, (candidate, int(upstream)))
    if np.any((planned >= 0) & ~np.isfinite(distance)):
        raise ValueError("inherited channel corridor lacks a path to its downstream end")

    # Keep only pathways followed by the inherited centerline. Hillslope
    # routing is still free to use other cells within the corridor.
    keep = terminal.copy()
    keep[planned == -1] = True
    for source in np.flatnonzero(planned >= 0):
        while not keep[source]:
            keep[source] = True
            source = result[source]
    result[~keep] = -2
    return result.reshape(mesh.shape)


def _interpolate(values, child_x, child_z):
    rows, cols = values.shape
    child_x = np.clip(child_x, 0, cols - 1)
    child_z = np.clip(child_z, 0, rows - 1)
    left = child_x.astype(np.intp)
    top = child_z.astype(np.intp)
    right = np.minimum(left + 1, cols - 1)
    bottom = np.minimum(top + 1, rows - 1)
    x_weight = child_x - left
    z_weight = child_z - top
    dtype = np.result_type(values.dtype, np.float32)
    result = np.empty((child_z.size, child_x.size), dtype=dtype)
    for row in range(0, child_z.size, 128):
        section = slice(row, row + 128)
        weight = z_weight[section, None]
        upper = values[top[section, None], left] * (1 - x_weight) + values[top[section, None], right] * x_weight
        lower = values[bottom[section, None], left] * (1 - x_weight) + values[bottom[section, None], right] * x_weight
        result[section] = upper * (1 - weight) + lower * weight
    if not np.all(np.isfinite(result)):
        raise ValueError("parent elevation samples must be finite")
    return result


@njit(cache=True)
def _clip_segment(x, z, end_x, end_z, cols, rows):
    start_fraction, end_fraction = 0.0, 1.0
    for start, end, size in ((x, end_x, cols), (z, end_z, rows)):
        delta = end - start
        if delta == 0:
            if start < -0.5 or start >= size - 0.5:
                return 1.0, 0.0
            continue
        first = (-0.5 - start) / delta
        last = (size - 0.5 - start) / delta
        start_fraction = max(start_fraction, min(first, last))
        end_fraction = min(end_fraction, max(first, last))
    return start_fraction, end_fraction


@njit(cache=True)
def _child_index(position, size):
    return min(size - 1, max(0, int(floor(position + 0.5))))


@njit(cache=True)
def _inside(x, z, cols, rows):
    return -0.5 <= x < cols - 0.5 and -0.5 <= z < rows - 0.5


@njit(cache=True)
def _transfer_graph(receiver, area, inherited_main, x_shift, z_shift, ratio, threshold, bounds, initial,
                    inflow, outlet, centerline, forced, edge_area, parent_time, outlet_time, exit_area):
    rows, cols = initial.shape
    parent_rows, parent_cols = receiver.shape
    parent_count = parent_rows * parent_cols
    z0, z1, x0, x1 = bounds
    for row in range(z0, z1):
        z = z_shift + row * ratio
        for col in range(x0, x1):
            x = x_shift + col * ratio
            target = receiver[row, col]
            if target == -1:
                continue
            if target < 0 or target >= parent_count or target == row * parent_cols + col:
                raise ValueError("parent receiver must point to a different cell or be -1")
            target_row, target_col = divmod(target, parent_cols)
            if abs(target_row - row) > 4 or abs(target_col - col) > 4:
                raise ValueError("parent receiver exceeds the local drainage mesh radius")
            end_x = x_shift + target_col * ratio
            end_z = z_shift + target_row * ratio
            first, last = _clip_segment(x, z, end_x, end_z, cols, rows)
            if last <= first:
                continue
            source_area = area[row, col]
            if not np.isfinite(source_area) or source_area < 0:
                raise ValueError("parent upstream area must be finite and nonnegative")
            dx, dz = end_x - x, end_z - z
            entry_x, entry_z = _child_index(x + first * dx, cols), _child_index(z + first * dz, rows)
            exit_x, exit_z = _child_index(x + last * dx, cols), _child_index(z + last * dz, rows)
            enters = not _inside(x, z, cols, rows)
            exits = not _inside(end_x, end_z, cols, rows)
            if enters:
                inflow[entry_z, entry_x] += source_area
            if exits:
                outlet[exit_z, exit_x] = initial[exit_z, exit_x]
                if parent_time.size and source_area >= exit_area[exit_z, exit_x]:
                    # Interpolate along the projected parent river edge. At a
                    # merged raster crossing use the dominant incoming river.
                    delta_sq = dx * dx + dz * dz
                    projection = ((exit_x - x) * dx + (exit_z - z) * dz) / delta_sq
                    fraction = min(1.0, max(0.0, projection))
                    outlet_time[exit_z, exit_x] = ((1 - fraction) * parent_time[row, col]
                                                  + fraction * parent_time[target_row, target_col])
                    exit_area[exit_z, exit_x] = source_area
                # If a previous exit reaches another entry through the coarse
                # exterior, its represented drainage was already counted.
                # Debit it at the first crossing back into the window.
                outside = target
                for _ in range(parent_count):
                    outside_row, outside_col = divmod(outside, parent_cols)
                    downstream = receiver[outside_row, outside_col]
                    if downstream == -1:
                        break
                    if downstream < 0 or downstream >= parent_count:
                        raise ValueError("parent receiver is out of range")
                    down_row, down_col = divmod(downstream, parent_cols)
                    ox = x_shift + outside_col * ratio
                    oz = z_shift + outside_row * ratio
                    nx = x_shift + down_col * ratio
                    nz = z_shift + down_row * ratio
                    back_start, back_end = _clip_segment(ox, oz, nx, nz, cols, rows)
                    if back_end > back_start:
                        back_x = _child_index(ox + back_start * (nx - ox), cols)
                        back_z = _child_index(oz + back_start * (nz - oz), rows)
                        inflow[back_z, back_x] -= source_area
                        break
                    outside = downstream
                else:
                    raise ValueError("parent receivers contain an exterior cycle")

            if source_area >= threshold or (inherited_main.size and inherited_main[row, col]):
                # A digital segment between the clipped cells. Endpoints are
                # shared by all links of the same parent confluence.
                step_x, step_z = exit_x - entry_x, exit_z - entry_z
                steps = max(abs(step_x), abs(step_z))
                prev_x, prev_z = entry_x, entry_z
                centerline[prev_z, prev_x] = True
                for step in range(1, steps + 1):
                    next_x = int(floor(entry_x + step * step_x / steps + 0.5))
                    next_z = int(floor(entry_z + step * step_z / steps + 0.5))
                    centerline[next_z, next_x] = True
                    if source_area > edge_area[prev_z, prev_x]:
                        edge_area[prev_z, prev_x] = source_area
                        forced[prev_z, prev_x] = next_z * cols + next_x
                    prev_x, prev_z = next_x, next_z

    for row in range(rows):
        for col in range(cols):
            if np.isfinite(outlet[row, col]):
                forced[row, col] = -1


def inherit_erosion_boundary(
    *, parent_bed_m, parent_area_m2, parent_receiver, parent_origin_m, parent_dx_m,
    child_origin_m, child_dx_m, child_shape, parent_floor_m=None,
    main_channel_min_area_m2=1e9, trench_depth_m=10.0, parent_travel_time=None,
    parent_main_channel=None,
) -> ErosionBoundary:
    """Inherit a nested window using cell-center origins in world (x, z) meters.

    Parent single-flow receivers use row-major flat IDs and -1 for sinks. Their
    upstream area includes the source cell. The exterior donor's accumulated
    area supplies a crossing; interior cells supply area on the child grid.
    Outlets are pinned to the parent's interpolated elevation at the child
    outlet cell center. Bilinear samples beyond the parent's outermost centers
    hold the nearest outer sample up to the physical edge of its cells.
    """
    bed = np.asarray(parent_bed_m)
    area = np.asarray(parent_area_m2)
    receiver = np.asarray(parent_receiver)
    if bed.ndim != 2 or not bed.size or area.shape != bed.shape:
        raise ValueError("parent bed and area must share a nonempty two-dimensional shape")
    if receiver.shape not in (bed.shape, (bed.size,)) or receiver.dtype.kind != "i":
        raise ValueError("parent receiver must be a signed integer grid or flat array")
    receiver = receiver.reshape(bed.shape)
    inherited_main = np.empty((0, 0), dtype=np.bool_) if parent_main_channel is None else np.asarray(parent_main_channel)
    if inherited_main.size and (inherited_main.shape != bed.shape or inherited_main.dtype.kind != "b"):
        raise ValueError("Tracked parent channels must be a boolean grid matching the parent bed")
    if len(child_shape) != 2 or any(not isinstance(n, (int, np.integer)) or n < 1 for n in child_shape):
        raise ValueError("child shape must contain two positive integers")
    if len(parent_origin_m) != 2 or len(child_origin_m) != 2:
        raise ValueError("grid origins must contain x and z")
    if not np.all(np.isfinite((*parent_origin_m, *child_origin_m, parent_dx_m, child_dx_m,
                              main_channel_min_area_m2, trench_depth_m))):
        raise ValueError("grid and trench parameters must be finite")
    if child_dx_m <= 0 or parent_dx_m <= child_dx_m:
        raise ValueError("parent spacing must exceed positive child spacing")
    if main_channel_min_area_m2 <= 0 or trench_depth_m < 0:
        raise ValueError("channel threshold must be positive and trench depth nonnegative")

    rows, cols = child_shape
    ratio = parent_dx_m / child_dx_m
    child_x0, child_z0 = (np.asarray(child_origin_m) - parent_origin_m) / parent_dx_m
    child_x = child_x0 + np.arange(cols) / ratio
    child_z = child_z0 + np.arange(rows) / ratio
    inverse = 0.5 / ratio
    for coordinates, size in ((child_x, bed.shape[1]), (child_z, bed.shape[0])):
        if coordinates[0] - inverse < -0.5 - 1e-8 or coordinates[-1] + inverse > size - 0.5 + 1e-8:
            raise ValueError("child cell footprint must lie within parent grid")

    initial = _interpolate(bed, child_x, child_z)
    floor_m = None
    if parent_floor_m is not None:
        parent_floor = np.asarray(parent_floor_m)
        if parent_floor.shape != bed.shape:
            raise ValueError("parent floor and bed shapes differ")
        floor_m = _interpolate(parent_floor, child_x, child_z)

    # The mesh only admits triangles with circumradius <= 2 parent cells.
    # Therefore a donor over four parent cells away cannot cross the window.
    bounds = (max(0, floor(child_z[0] - inverse) - 4),
              min(bed.shape[0], ceil(child_z[-1] + inverse) + 5),
              max(0, floor(child_x[0] - inverse) - 4),
              min(bed.shape[1], ceil(child_x[-1] + inverse) + 5))
    inflow = np.zeros(child_shape, dtype=np.float64)
    outlet = np.full(child_shape, np.nan, dtype=initial.dtype)
    centerline = np.zeros(child_shape, dtype=bool)
    forced = np.full(child_shape, -2, dtype=np.int32)
    edge_area = np.full(child_shape, -1.0, dtype=np.float64)
    parent_time = np.empty((0, 0), dtype=np.float64)
    outlet_time = np.empty((0, 0), dtype=np.float64)
    exit_area = np.empty((0, 0), dtype=np.float64)
    if parent_travel_time is not None:
        parent_time = np.asarray(parent_travel_time)
        if (parent_time.shape != bed.shape or not np.isfinite(parent_time).all()
                or np.any(parent_time < 0)):
            raise ValueError("Parent travel times must match the parent and be finite and nonnegative")
        outlet_time = np.zeros(child_shape, dtype=np.float64)
        exit_area = np.full(child_shape, -1.0, dtype=np.float64)
    _transfer_graph(receiver, area, inherited_main, -child_x0 * ratio, -child_z0 * ratio, ratio,
                    main_channel_min_area_m2, bounds, initial, inflow, outlet,
                    centerline, forced, edge_area, parent_time, outlet_time, exit_area)
    # Small cancellation differences in sums are immaterial at this scale.
    if np.any(inflow < -1e-6):
        raise ValueError("parent upstream areas do not balance at boundary reentry")
    np.maximum(inflow, 0, out=inflow)
    corridor = centerline.copy()
    for dz in (-1, 0, 1):
        for dx in (-1, 0, 1):
            source = np.s_[max(0, -dz):min(rows, rows - dz), max(0, -dx):min(cols, cols - dx)]
            target = np.s_[max(0, dz):min(rows, rows + dz), max(0, dx):min(cols, cols + dx)]
            corridor[target] |= centerline[source]
    trench = centerline & ~np.isfinite(outlet)
    initial[trench] -= trench_depth_m
    if floor_m is not None:
        initial[trench] = np.maximum(initial[trench], floor_m[trench])
    return ErosionBoundary(initial, floor_m, inflow, outlet, centerline, corridor, forced,
                           outlet_time if outlet_time.size else None)
