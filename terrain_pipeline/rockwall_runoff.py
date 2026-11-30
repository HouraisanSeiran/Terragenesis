"""Steady source-labelled runoff on an explicit local rock/air grid."""

from collections import deque
from dataclasses import dataclass
from functools import lru_cache
import heapq
import math

import numpy as np

from terrain_pipeline.common_infra import readonly

CATEGORY = "C"
ALGORITHM_VERSION = "rockwall-runoff-1"
_HORIZONTAL = ((-1, 0), (1, 0), (0, -1), (0, 1))


@dataclass(frozen=True)
class WaterFeed:
    """An independent steady input at an air cell, in world metres and m³/s."""

    point_xyz_m: tuple[float, float, float]
    discharge_m3_s: float


@dataclass(frozen=True)
class RockContact:
    """Flux over an exposed rock face, directed tangentially when supported.

    The face's outward normal is the stated axis times its sign. Incoming
    free fall contributes a separate discharge-weighted fall height (m⁴/s).
    """

    rock_index: tuple[int, int, int]
    air_index: tuple[int, int, int]
    normal_axis: int
    normal_sign: int
    discharge_m3_s: float
    fall_height_flux_m4_s: float
    slope: float
    direction_xyz: tuple[float, float, float]


def trace_runoff(solid_xyz, *, origin_xyz_m, spacing_m, feeds=(), open_faces=()):
    """Route independent tracers over solid faces, steps, and free falls.

    A directed edge descends one Y level or crosses a flat terrace towards
    its nearest drop or declared outlet. A closed hollow retains inflow.
    At a ledge two similarly supported downhill routes may split the flux;
    fluxes mix only at the same XYZ cell. This is an explicit steady-film
    approximation, with no backwater, splashing, or pressurized flow.
    """
    solid = np.asarray(solid_xyz)
    origin = np.asarray(origin_xyz_m, dtype=float)
    if (solid.ndim != 3 or solid.dtype != np.bool_ or not min(solid.shape)
            or origin.shape != (3,) or not np.isfinite(origin).all()
            or not math.isfinite(spacing_m) or spacing_m <= 0):
        raise ValueError("valid XYZ occupancy, origin and positive spacing are required")
    nx, ny, nz = solid.shape
    shape = solid.shape
    outlets = frozenset(tuple(face) for face in open_faces)
    if any(len(face) != 2 or face[0] not in (0, 1, 2) or face[1] not in (-1, 1) for face in outlets):
        raise ValueError("open faces are pairs of axis 0..2 and side +/-1")
    feeds = tuple(feeds)
    feed_indices = []
    rates = []

    def air(cell):
        return all(0 <= value < length for value, length in zip(cell, shape)) and not solid[cell]

    def exit_cell(cell):
        return any(cell[axis] == (0 if side < 0 else shape[axis] - 1) for axis, side in outlets)

    @lru_cache(None)
    def touching(cell):
        x, y, z = cell
        if y > 0 and solid[x, y - 1, z]:
            return (((x, y - 1, z), 1, 1),)
        result = []
        for dx, dz in _HORIZONTAL:
            xx, zz = x + dx, z + dz
            if 0 <= xx < nx and 0 <= zz < nz and solid[xx, y, zz]:
                result.append(((xx, y, zz), 0 if dx else 2, -dx if dx else -dz))
        return tuple(result)

    @lru_cache(None)
    def downward(cell):
        x, y, z = cell
        below = (x, y - 1, z)
        surface = touching(cell)
        if not surface:
            return ((below, None, 1.),) if air(below) else ()
        choices = []
        if air(below):
            choices.append((below, None, 3.2 if touching(below) else 1.45))
        floor = surface[0][1] == 1
        for dx, dz in _HORIZONTAL:
            neighbor = (x + dx, y, z + dz)
            lower = (x + dx, y - 1, z + dz)
            if not air(neighbor) or not air(lower):
                continue
            contact = touching(lower)
            if not contact and not floor:
                continue
            score = 1.
            if contact:
                score = 3.4 if contact[0][1] == 1 else 2.
            choices.append((lower, neighbor, score))
        if not choices:
            return ()
        choices.sort(key=lambda item: (-item[2], item[1] is not None, item[0]))
        strongest = choices[:2]
        if len(strongest) == 2 and strongest[1][2] < .6 * strongest[0][2]:
            strongest.pop()
        total = sum(score**2 for _, _, score in strongest)
        return tuple((node, turn, score**2 / total) for node, turn, score in strongest)

    @lru_cache(None)
    def terrace_distance(y):
        plane = ~solid[:, y, :]
        if y == 0:
            drop = np.zeros_like(plane)
        else:
            drop = plane & ~solid[:, y - 1, :]
        # A supported stair step can descend sideways even when directly
        # below the contact there is rock. Seed those ledges as well.
        if y > 0:
            drop[1:] |= plane[1:] & plane[:-1] & ~solid[:-1, y - 1, :]
            drop[:-1] |= plane[:-1] & plane[1:] & ~solid[1:, y - 1, :]
            drop[:, 1:] |= plane[:, 1:] & plane[:, :-1] & ~solid[:, y - 1, :-1]
            drop[:, :-1] |= plane[:, :-1] & plane[:, 1:] & ~solid[:, y - 1, 1:]
        if (0, -1) in outlets:
            drop[0] |= plane[0]
        if (0, 1) in outlets:
            drop[-1] |= plane[-1]
        if (2, -1) in outlets:
            drop[:, 0] |= plane[:, 0]
        if (2, 1) in outlets:
            drop[:, -1] |= plane[:, -1]
        distance = np.full((nx, nz), nx * nz + 1, dtype=np.int64)
        seeds = [(int(x), int(z)) for x, z in np.argwhere(drop)
                 if exit_cell((int(x), y, int(z))) or downward((int(x), y, int(z)))]
        queue = deque(seeds)
        for seed in seeds:
            distance[seed] = 0
        while queue:
            x, z = queue.popleft()
            next_distance = distance[x, z] + 1
            for dx, dz in _HORIZONTAL:
                xx, zz = x + dx, z + dz
                if (0 <= xx < nx and 0 <= zz < nz and plane[xx, zz]
                        and distance[xx, zz] > next_distance and touching((xx, y, zz))):
                    distance[xx, zz] = next_distance
                    queue.append((xx, zz))
        return distance

    def ranked(cell):
        # The heap processes higher cells and longer terrace paths first.
        # Every receiver has a later priority, so all its inputs can mix.
        x, y, z = cell
        if exit_cell(cell) or downward(cell):
            return -y, 0
        return -y, -int(terrace_distance(y)[x, z])

    for item in feeds:
        if not isinstance(item, WaterFeed):
            raise ValueError("feeds must contain WaterFeed values")
        point = np.asarray(item.point_xyz_m, dtype=float)
        rate = item.discharge_m3_s
        if (point.shape != (3,) or not np.isfinite(point).all()
                or not math.isfinite(rate) or rate < 0):
            raise ValueError("feeds need finite coordinates and nonnegative discharge")
        local = (point - origin) / spacing_m
        if np.any(local < 0) or np.any(local >= shape):
            raise ValueError("feed must enter inside the work domain")
        index = tuple(int(value) for value in np.floor(local))
        if not air(index):
            raise ValueError("feed must enter an air cell")
        feed_indices.append(index)
        rates.append(float(rate))
    if not math.isfinite(sum(rates)):
        raise ValueError("total requested discharge is not finite")

    def recipients(cell):
        drop = downward(cell)
        if drop:
            return drop
        x, y, z = cell
        priority = ranked(cell)[1]
        if not touching(cell):
            return ()
        neighbors = []
        for dx, dz in _HORIZONTAL:
            other = (x + dx, y, z + dz)
            if air(other) and ranked(other)[1] > priority:
                neighbors.append(other)
        return tuple((node, None, 1. / len(neighbors)) for node in neighbors)

    queue = []
    flux, falling, contacts, edges = {}, {}, [], []
    exported = np.zeros(len(rates))
    retained = np.zeros(len(rates))

    def accumulate(cell, tracer, head_flux):
        if cell not in flux:
            heapq.heappush(queue, (ranked(cell), cell))
            flux[cell] = np.zeros(len(rates))
            falling[cell] = 0.
        flux[cell] += tracer
        falling[cell] += head_flux

    for i, (node, rate) in enumerate(zip(feed_indices, rates)):
        if rate:
            tracer = np.zeros(len(rates))
            tracer[i] = rate
            accumulate(node, tracer, 0.)
    order = []
    while queue:
        ranking, cell = heapq.heappop(queue)
        order.append(cell)
        water = flux[cell]
        amount = float(water.sum())
        if exit_cell(cell):
            exported += water
            continue
        outgoing = recipients(cell)
        surface = touching(cell)
        if surface:
            impact = falling[cell] if surface[0][1] == 1 else 0.
            if not outgoing:
                outgoing_faces = [(None, None, 1.)]
            else:
                outgoing_faces = outgoing
            for target, turn, weight in outgoing_faces:
                if target is None:
                    slope, direction = 0., (0., 0., 0.)
                else:
                    difference = np.subtract(target, cell).astype(float)
                    length = np.linalg.norm(difference)
                    slope = float(-difference[1] / length)
                    direction = tuple((difference / length).tolist())
                for rock, axis, sign in surface:
                    fraction = weight / len(surface)
                    contacts.append(RockContact(rock, cell, axis, sign, amount * fraction,
                                                impact * fraction, slope, direction))
        if not outgoing:
            retained += water
        for target, turn, weight in outgoing:
            if ranked(target) <= ranking:
                raise RuntimeError("runoff edge did not advance the drainage potential")
            drop = target[1] < cell[1]
            airborne = not surface or not touching(target)
            head_flux = falling[cell] if not surface else 0.
            if drop and airborne:
                head_flux += amount * spacing_m
            accumulate(target, water * weight, head_flux * weight)
            edges.append((cell, target, turn, airborne, readonly(water * weight), weight))
    error = np.asarray(rates) - (exported + retained)
    if not np.allclose(error, 0., atol=1e-13, rtol=0) and not np.allclose(exported + retained, rates, atol=0, rtol=2e-12):
        raise RuntimeError("source-labelled water budget failed")
    return {
        "input_m3_s": readonly(np.asarray(rates)), "exported_m3_s": readonly(exported),
        "retained_m3_s": readonly(retained), "residual_m3_s": readonly(error),
        "contacts": tuple(contacts), "edges": tuple(edges), "order": tuple(order),
        "tracer_m3_s": {cell: readonly(q) for cell, q in flux.items()},
        "outlets": tuple(cell for cell in order if exit_cell(cell)),
    }
