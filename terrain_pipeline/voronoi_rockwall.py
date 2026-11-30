"""Bounded experimental face-graph runoff and gravity failure on a 3D Voronoi wall."""

from collections import defaultdict, deque
from dataclasses import dataclass
import heapq

import numpy as np
from scipy.spatial import Voronoi, cKDTree

from terrain_pipeline.rockwall_geology import MAX_POINTS, ROCK_ORDER, response_table

ALGORITHM_VERSION = "voronoi-rockwall-flow-1"
CATEGORY = "C"
_GRAVITY = 9.81


@dataclass(frozen=True)
class FaceGraph:
    sites: np.ndarray
    offsets: np.ndarray
    neighbors: np.ndarray
    areas_m2: np.ndarray
    face_centres_m: np.ndarray
    normals: np.ndarray
    lengths_m: np.ndarray
    fixed: np.ndarray
    outlet: np.ndarray

    def faces(self, cell):
        return slice(self.offsets[cell], self.offsets[cell + 1])


def face_graph(sites, ridges, areas, *, face_centres=None, fixed=None, outlet=None):
    """Build the same immutable directed-face indexing for both processes."""
    n = len(sites)
    pairs = np.concatenate((ridges, ridges[:, ::-1]))
    order = np.lexsort((pairs[:, 1], pairs[:, 0]))
    src, dst = pairs[order].T
    delta = sites[dst] - sites[src]
    lengths = np.linalg.norm(delta, axis=1)
    centres = (sites[src] + sites[dst]) * .5 if face_centres is None else np.tile(face_centres, (2, 1))[order]
    return FaceGraph(sites, np.r_[0, np.cumsum(np.bincount(src, minlength=n))], dst,
                     np.tile(areas, 2)[order], centres, delta / lengths[:, None], lengths,
                     np.zeros(n, dtype=bool) if fixed is None else fixed,
                     np.zeros(n, dtype=bool) if outlet is None else outlet)


def build_graph(origin_xyz_m, size_m, cells_per_axis, seed, *, frame_m, outlet_sides):
    """Construct finite Voronoi contact polygons with a two-site ghost shell."""
    if type(cells_per_axis) is not int or not 4 <= cells_per_axis <= 40:
        raise ValueError("this experiment supports 4 to 40 sites per axis")
    if not np.isfinite(frame_m) or not 0 < 2 * frame_m < size_m:
        raise ValueError("invalid protection frame")
    origin = np.asarray(origin_xyz_m, dtype=float)
    spacing = size_m / cells_per_axis
    i = np.arange(-2, cells_per_axis + 2)
    grid = np.column_stack([axis.ravel() for axis in np.meshgrid(i, i, i, indexing="ij")])
    interior = ((grid >= 0) & (grid < cells_per_axis)).all(axis=1)
    rng = np.random.default_rng(seed)
    jitter = np.zeros(grid.shape)
    jitter[interior] = rng.uniform(-.43, .43, (int(interior.sum()), 3))
    jitter[~interior] = rng.uniform(-.43, .43, (int((~interior).sum()), 3))
    points = origin + (grid + .5 + jitter) * spacing
    # Use local coordinates to avoid losing precision at large world offsets.
    tessellation = Voronoi(points - origin)
    pairs = tessellation.ridge_points
    outside = np.zeros(len(points), dtype=bool)
    index = np.cumsum(interior) - 1
    kind = interior[pairs]
    boundary = pairs[kind[:, 0] ^ kind[:, 1]]
    real = boundary[interior[boundary]]
    ghost = boundary[~interior[boundary]]
    for axis, side in outlet_sides:
        selected = grid[ghost, axis] < 0 if side < 0 else grid[ghost, axis] >= cells_per_axis
        outside[real[selected]] = True
    groups = defaultdict(list)
    for row in np.flatnonzero(kind.all(axis=1)):
        corners = tessellation.ridge_vertices[row]
        if len(corners) < 3 or -1 in corners:
            raise RuntimeError("ghost shell failed to bound an interior Voronoi face")
        groups[len(corners)].append(row)
    all_ridges, all_areas, all_centres = [], [], []
    for group in groups.values():
        for start in range(0, len(group), 16384):
            batch = group[start:start + 16384]
            a, b = pairs[batch].T
            vertices = tessellation.vertices[np.array([tessellation.ridge_vertices[i] for i in batch])]
            centres = vertices.mean(axis=1)
            centred = vertices - centres[:, None]
            normal = points[b] - points[a]
            normal /= np.linalg.norm(normal, axis=1, keepdims=True)
            u = centred[np.arange(len(a)), np.argmax(np.sum(centred**2, axis=2), axis=1)]
            u /= np.linalg.norm(u, axis=1, keepdims=True)
            v = np.cross(normal, u)
            x = np.einsum("nvc,nc->nv", centred, u)
            y = np.einsum("nvc,nc->nv", centred, v)
            order = np.argsort(np.arctan2(y, x), axis=1)
            x, y = np.take_along_axis(x, order, axis=1), np.take_along_axis(y, order, axis=1)
            area = np.abs(np.sum(x * np.roll(y, -1, axis=1) - y * np.roll(x, -1, axis=1), axis=1)) * .5
            valid = area > 1e-10 * spacing**2
            all_ridges.append(np.column_stack((index[a[valid]], index[b[valid]])))
            all_areas.append(area[valid])
            all_centres.append(centres[valid] + origin)
    local = points[interior] - origin
    fixed = (np.minimum(local, size_m - local) <= frame_m).any(axis=1)
    return face_graph(points[interior], np.concatenate(all_ridges), np.concatenate(all_areas),
                      face_centres=np.concatenate(all_centres), fixed=fixed, outlet=outside[interior])


def sampled_rock_stock(graph, phi_nodes, origin_xyz_m, spacing_m):
    """Measure initial rock volume per Voronoi region from common subcell samples."""
    corners = [phi_nodes[x:x + len(phi_nodes) - 1, y:y + len(phi_nodes) - 1, z:z + len(phi_nodes) - 1]
               for x in range(2) for y in range(2) for z in range(2)]
    rock = np.argwhere(sum(corners) <= 0.)
    tree = cKDTree(graph.sites)
    result = np.zeros(len(graph.sites))
    for batch in np.array_split(rock, max(1, (len(rock) + 65535) // 65536)):
        _, owner = tree.query(np.asarray(origin_xyz_m) + (batch + .5) * spacing_m, workers=4)
        result += np.bincount(owner, minlength=len(result))
    return result * spacing_m**3


def route_water(graph, solid, feeds):
    """Route source tracers across real faces, taking only downhill steps.

    Air/rock faces receive flow; a vertical descent without rock contact
    carries gravitational head to the first supporting face. Depressions
    with no downhill face retain water in the diagnostic ledger.
    """
    n = len(solid)
    source_count = len(feeds)
    table = {}
    fall = defaultdict(float)
    queue = []
    outlet = np.zeros(source_count)
    retained = np.zeros(source_count)
    edges, contacts = [], []
    processed = set()
    levels = graph.sites[:, 1]

    def add(cell, tracer, head):
        if cell not in table:
            table[cell] = np.zeros(source_count)
            heapq.heappush(queue, (-levels[cell], cell))
        if cell in processed:
            raise RuntimeError("noncausal downhill routing")
        table[cell] += tracer
        fall[cell] += head

    def wall_faces(cell):
        face = graph.faces(cell)
        wall = solid[graph.neighbors[face]]
        return np.flatnonzero(wall) + face.start

    for i, (cell, flow) in enumerate(feeds):
        if not 0 <= cell < n or solid[cell] or not np.isfinite(flow) or flow < 0:
            raise ValueError("feed must be on an air site and carry nonnegative finite discharge")
        if flow:
            tracer = np.zeros(source_count)
            tracer[i] = flow
            add(cell, tracer, 0.)
    while queue:
        _, cell = heapq.heappop(queue)
        processed.add(cell)
        tracer = table[cell]
        flow = float(tracer.sum())
        if graph.outlet[cell]:
            outlet += tracer
            continue
        faces = graph.faces(cell)
        neighbors = graph.neighbors[faces]
        grade = -graph.normals[faces, 1]
        downhill = np.flatnonzero((~solid[neighbors]) & (grade > .08)) + faces.start
        wet = wall_faces(cell)
        if len(downhill):
            targets = graph.neighbors[downhill]
            next_wet = np.array([len(wall_faces(other)) > 0 for other in targets])
            slope = -graph.normals[downhill, 1]
            score = np.sqrt(graph.areas_m2[downhill]) * slope**2
            if len(wet):
                score *= np.where(next_wet, 2.8, 1.)
            ranked = np.lexsort((targets, -score))[:2]
            if len(ranked) > 1 and score[ranked[1]] < .6 * score[ranked[0]]:
                ranked = ranked[:1]
            chosen = downhill[ranked]
            fraction = score[ranked] / score[ranked].sum()
            direction = np.sum(fraction[:, None] * graph.normals[chosen], axis=0)
        else:
            chosen, fraction = (), ()
            direction = np.zeros(3)
            retained += tracer
        if len(wet):
            # Favor the rock faces under the water and those along its route.
            support = np.maximum(-graph.normals[wet, 1], 0.)
            exposure = graph.areas_m2[wet] * (.12 + support + np.maximum(graph.normals[wet] @ direction, 0.))
            weights = exposure / exposure.sum()
            impact_area = graph.areas_m2[wet] * support
            impact_weights = impact_area / impact_area.sum() if impact_area.sum() else np.zeros(len(wet))
            for face, share, impact in zip(wet, weights, impact_weights):
                contacts.append((face, flow * share, fall[cell] * impact, direction))
            if impact_area.sum():
                fall[cell] = 0.
        for face, share in zip(chosen, fraction):
            dst = int(graph.neighbors[face])
            drop = levels[cell] - levels[dst]
            head = fall[cell] + (flow * drop if not len(wet) else 0.)
            add(dst, tracer * share, head * share)
            edges.append((cell, dst, tracer * share))
    incoming = np.asarray([flow for _, flow in feeds], dtype=float)
    np.testing.assert_allclose(outlet + retained, incoming, rtol=5e-12, atol=1e-13)
    return {"edges": edges, "contacts": contacts, "tracers": table,
            "input": incoming, "out": outlet, "retained": retained}


def _wear(graph, water, rock, threshold, erodibility, weakening, fabric):
    change = np.zeros(len(rock))
    for face, discharge, head_flux, direction in water["contacts"]:
        area = graph.areas_m2[face]
        target = graph.neighbors[face]
        normal = graph.normals[face]
        tangent = direction - np.dot(direction, normal) * normal
        norm = np.linalg.norm(tangent)
        shear = 0.
        if norm > 1e-9:
            unit = tangent / norm
            slope = max(-unit[1], 0.)
            if slope:
                depth = (.04 * discharge / np.sqrt(area * slope))**.6
                shear = 1000. * _GRAVITY * depth * slope
                shear *= 1. + weakening[target] * (1. - np.clip(np.dot(unit, fabric), -1., 1.)**2)
        impact = 1000. * np.sqrt(2. * _GRAVITY * head_flux * discharge) / area
        change[target] += max(0., shear + impact - threshold[target]) * erodibility[target] * area
    return change


def _near_wall(graph, solid, steps):
    src = np.repeat(np.arange(len(solid)), np.diff(graph.offsets))
    shell = ~solid
    for _ in range(steps):
        reached = np.bincount(src, weights=shell[graph.neighbors], minlength=len(solid)) > 0
        shell |= reached
    return np.flatnonzero(shell & solid)


def detach(graph, old_solid, solid, stock_before, stock, initial, changed, ids, keys, damage, density, cohesion,
           *, thresholds=None):
    """Detach only components that lose support and cross the gravity threshold."""
    shell = {int(site): tuple(map(int, key)) for site, key in zip(ids, keys)}
    affected = set()
    for cell in changed:
        if solid[cell] and cell in shell:
            affected.add(int(cell))
        affected.update(int(i) for i in graph.neighbors[graph.faces(cell)] if solid[i] and i in shell)
    used = set()
    events = []
    for seed in sorted(affected):
        if seed in used:
            continue
        key = shell[seed]
        component = {seed}
        pending = deque([seed])
        while pending:
            node = pending.popleft()
            for neighbor in graph.neighbors[graph.faces(node)]:
                if solid[neighbor] and neighbor not in component and shell.get(neighbor) == key:
                    component.add(neighbor)
                    pending.append(neighbor)
        used.update(component)
        cells = np.array(sorted(component))
        if graph.fixed[cells].any():
            continue
        complete = True
        old_capacity = new_capacity = 0.
        for cell in cells:
            face = graph.faces(cell)
            adjacent = graph.neighbors[face]
            outside = np.array([other not in component for other in adjacent])
            if any(other not in shell for other in adjacent[outside & solid[adjacent]]):
                complete = False
                break
            # Effective vertical resistance of each external face: inclined
            # bearing below plus cohesion along the face. No stress solver.
            normal_y = graph.normals[face, 1]
            support = np.sqrt(np.maximum(0., 1. - normal_y**2)) + 6. * np.maximum(-normal_y, 0.)
            face_capacity = graph.areas_m2[face] * support * np.minimum(cohesion[adjacent], cohesion[cell])
            face_capacity *= 1. - .85 * damage[cell]
            for occupied, volume, is_old in ((old_solid, stock_before, True), (solid, stock, False)):
                connected = outside & occupied[adjacent]
                ids_out = adjacent[connected]
                fraction = np.minimum(volume[cell] / initial[cell], volume[ids_out] / initial[ids_out])
                support_n = float(np.dot(face_capacity[connected], fraction))
                if is_old:
                    old_capacity += support_n
                else:
                    new_capacity += support_n
        old_weight = _GRAVITY * float(np.dot(density[cells], stock_before[cells]))
        weight = _GRAVITY * float(np.dot(density[cells], stock[cells]))
        if complete and thresholds is not None and old_capacity > 0.:
            keep = old_weight / old_capacity
            lose = weight / new_capacity if new_capacity else np.inf
            if lose > keep:
                thresholds.append((float(keep), None if not np.isfinite(lose) else float(lose), len(cells)))
        if complete and old_capacity >= old_weight and weight > new_capacity:
            events.append({"key": key, "cells": cells, "support_before_n": old_capacity,
                           "support_after_n": new_capacity, "weight_n": weight})
    return events


def evolve(graph, solid_sites, rock_stock_m3, section, *, feeds, dt_s, steps, responses, shell_steps=4,
           joint_width_m=.45, collapse=True, thresholds=None):
    """Run conservative weathering then joint failure on the same face graph."""
    rock_solid = np.array(solid_sites, dtype=bool, copy=True)
    stock = np.where(rock_solid, rock_stock_m3, 0.).astype(float)
    rock_solid &= stock > 0.
    initial_stock = stock.copy()
    rock = np.full(len(stock), -1, dtype=int)
    initial_nodes = np.flatnonzero(rock_solid)
    for batch in np.array_split(initial_nodes, max(1, (len(initial_nodes) + MAX_POINTS - 1) // MAX_POINTS)):
        rock[batch] = section.geology_at(graph.sites[batch])["rock_index"]
    if (rock[initial_nodes] < 0).any():
        raise ValueError("undeclared lithology at rock site")
    table = response_table(responses)
    arrays = [np.array([getattr(entry, field) for entry in table])[rock] for field in
              ("water_threshold_pa", "water_erodibility_m_pa_s", "parallel_weakening", "density_kg_m3", "joint_cohesion_pa")]
    threshold, erodibility, weakening, density, cohesion = arrays
    fabric = section.fabric_normal
    totals = np.zeros((2, len(ROCK_ORDER)))
    timing = []
    trace = []
    eroded_sites = []
    failed_sites = []
    for _ in range(steps):
        water = route_water(graph, rock_solid, feeds)
        wet_loss = _wear(graph, water, rock, threshold, erodibility, weakening, fabric) * dt_s
        wet_loss[graph.fixed] = 0.
        shell = _near_wall(graph, rock_solid, shell_steps)
        keys, weakness = section.blocks_at(graph.sites[shell], damage_width_m=joint_width_m)
        damage = np.zeros(len(stock))
        damage[shell] = weakness
        wet_loss *= 1. + .65 * damage
        before = stock.copy()
        taken = np.minimum(stock, wet_loss)
        stock -= taken
        opened = np.flatnonzero(rock_solid & (stock <= 0.))
        old_solid = rock_solid.copy()
        rock_solid[opened] = False
        touched = taken > 0.
        np.add.at(totals[0], rock[touched], taken[touched])
        eroded_sites.extend(opened.tolist())
        changed = np.flatnonzero(touched)
        events = detach(graph, old_solid, rock_solid, before, stock, initial_stock, changed,
                        shell, keys, damage, density, cohesion,
                        thresholds=thresholds) if (collapse or thresholds is not None) and len(changed) else ()
        if not collapse:
            events = ()
        for event in events:
            cells = event["cells"]
            event["cell_rock_m3"] = stock[cells]
            event["cell_rock_index"] = rock[cells]
            material = np.bincount(event["cell_rock_index"], weights=event["cell_rock_m3"], minlength=len(ROCK_ORDER))
            stage = {ROCK_ORDER[i]: float(material[i]) for i in np.flatnonzero(material)}
            event["rock_m3"] = stage
            totals[1] += material
            rock_solid[cells] = False
            stock[cells] = 0.
            failed_sites.extend(cells.tolist())
        timing.append({"opened": opened, "failures": events, "water": water})
        trace.extend((int(cell), int(target)) for cell, target, _ in water["edges"])
    delta = np.bincount(rock[initial_nodes], weights=(initial_stock - stock)[initial_nodes], minlength=len(ROCK_ORDER))
    np.testing.assert_allclose(delta, totals.sum(axis=0), atol=1e-9, rtol=2e-12)
    assert not (graph.fixed & (stock != initial_stock)).any()
    return {"steps": timing, "initial_stock": initial_stock, "stock": stock, "solid": rock_solid,
            "eroded_sites": np.array(eroded_sites, dtype=int), "failed_sites": np.array(failed_sites, dtype=int),
            "removed_rock_m3": totals, "rock_residual_m3": float(np.abs(delta - totals.sum(axis=0)).max()),
            "edges_seen": len(set(trace)), "final_water": route_water(graph, rock_solid, feeds)}
