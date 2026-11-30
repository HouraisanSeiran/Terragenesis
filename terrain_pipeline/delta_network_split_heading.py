"""Bounded, deterministic split departure repair in local metric coordinates.

This is construction geometry, not a flow-direction solver. A failed repair
returns ``None`` and diagnostics; the caller must not publish the input as a
successful constrained product. Terrain acceptance belongs to the callback.
"""
from __future__ import annotations

import copy
from dataclasses import asdict, dataclass

import numpy as np
from scipy.interpolate import CubicSpline


ALGORITHM_VERSION = 'parent-local-split-heading-v1'


@dataclass(frozen=True)
class SplitTurnPolicy:
    preferred_departure_deg: float = 15.0
    hard_departure_deg: float = 30.0
    hold_widths: float = 1.0
    release_widths: float = 4.0
    mature_heading_deg: float = 180.0
    initial_turn_deg_per_width: float = 15.0
    mature_turn_deg_per_width: float = 90.0
    minimum_sibling_separation_deg: float = 3.0
    sample_width_fraction: float = 0.1

    def __post_init__(self):
        values = np.asarray(list(asdict(self).values()), float)
        if (not np.isfinite(values).all() or np.any(values <= 0)
                or not self.preferred_departure_deg <= self.hard_departure_deg < self.mature_heading_deg <= 180
                or self.initial_turn_deg_per_width > self.mature_turn_deg_per_width
                or self.minimum_sibling_separation_deg > 2 * self.preferred_departure_deg
                or self.sample_width_fraction > .25):
            raise ValueError('invalid split turn policy')


def split_turn_limits(distance_m, parent_width_m, policy=SplitTurnPolicy()):
    """Return heading degrees and curvature degrees/metre at child arc distance.

Both limits increase smoothly after the width-scaled hold, reaching the
declared mature limits after the release. Scaling all lengths and widths by
the same factor preserves heading and inversely scales curvature.
"""
    distance = np.asarray(distance_m, float)
    if (not np.isfinite(distance).all() or np.any(distance < 0)
            or not np.isfinite(parent_width_m) or parent_width_m <= 0):
        raise ValueError('finite nonnegative distance and positive parent width required')
    fraction = np.clip((distance / parent_width_m - policy.hold_widths) / policy.release_widths, 0., 1.)
    blend = fraction * fraction * (3. - 2. * fraction)
    heading = policy.hard_departure_deg + blend * (policy.mature_heading_deg - policy.hard_departure_deg)
    curvature = (policy.initial_turn_deg_per_width
                 + blend * (policy.mature_turn_deg_per_width - policy.initial_turn_deg_per_width)) / parent_width_m
    return heading, curvature


def _paths(graph):
    paths = [np.array(graph.pts_uv[graph.pt_off[i]:graph.pt_off[i + 1]], float, copy=True)
             for i in range(len(graph.edge_from))]
    if (len(graph.edge_w) != len(paths) or not np.isfinite(graph.edge_w).all()
            or np.any(np.asarray(graph.edge_w) <= 0)):
        raise ValueError('positive finite edge widths required')
    for i, path in enumerate(paths):
        if (path.ndim != 2 or path.shape[1] != 2 or len(path) < 2
                or not np.isfinite(path).all()
                or np.any(np.linalg.norm(np.diff(path, axis=0), axis=1) <= 0)
                or not np.array_equal(path[0], graph.node_uv[graph.edge_from[i]])
                or not np.array_equal(path[-1], graph.node_uv[graph.edge_to[i]])):
            raise ValueError('finite nonzero paths with exact graph endpoints required')
    return paths


def _unit(vector):
    return vector / np.linalg.norm(vector)


def _angles(directions, parent):
    return np.degrees(np.arctan2(parent[0] * directions[:, 1] - parent[1] * directions[:, 0],
                                directions @ parent))


def _parent(graph, paths, incoming):
    weights = np.maximum(np.asarray(graph.edge_q)[incoming], 0.)
    if weights.sum() <= 0:
        weights = np.ones(len(incoming))
    tangents = np.asarray([_unit(paths[i][-1] - paths[i][-2]) for i in incoming])
    vector = (tangents * weights[:, None]).sum(axis=0)
    if np.linalg.norm(vector) <= 1e-12 * weights.sum():
        raise ValueError('incoming weighted parent tangent cancels')
    return _unit(vector), float(np.average(np.asarray(graph.edge_w)[incoming], weights=weights))


def _measure(path, parent, width, policy):
    directions = np.diff(path, axis=0)
    lengths = np.linalg.norm(directions, axis=1)
    distance = np.r_[0., np.cumsum(lengths)]
    heading = _angles(directions, parent)
    heading_limits, _ = split_turn_limits(distance[:-1], width, policy)
    signed_turns = np.degrees(np.arctan2(
        directions[:-1, 0] * directions[1:, 1] - directions[:-1, 1] * directions[1:, 0],
        np.sum(directions[:-1] * directions[1:], axis=1)))
    turns = np.abs(signed_turns)
    # A width-long physical window measures total (not net) turning. Collinear
    # subdivision contributes no turning mass and cannot change the window.
    # The maximum excess occurs when a corner enters the translating window:
    # between entries its sum is constant/decreasing and allowance increases.
    corners = distance[1:-1][turns > 1e-8]
    masses = turns[turns > 1e-8]
    centers = np.unique(np.maximum(0., corners-width*.5))
    curvature = np.array([masses[(corners >= s-width*.5-1e-8*width)
                                 & (corners <= s+width*.5+1e-8*width)].sum()/width
                          for s in centers])
    _, rate_limits = split_turn_limits(centers, width, policy)
    heading_excess = float(np.max(np.maximum(np.abs(heading) - heading_limits, 0.)))
    curvature_excess = float(np.max(np.maximum(curvature - rate_limits, 0.))) if len(curvature) else 0.
    ordinary_turn_violations = int(np.count_nonzero(turns >= 90.-1e-7))
    return dict(ok=bool(heading_excess <= 1e-7 and curvature_excess <= 1e-9 and ordinary_turn_violations == 0),
                departure_deg=float(heading[0]), preferred=bool(abs(heading[0]) <= policy.preferred_departure_deg + 1e-7),
                max_heading_excess_deg=heading_excess,
                max_curvature_excess_deg_per_m=curvature_excess,
                max_curvature_deg_per_m=float(curvature.max()) if len(curvature) else 0.,
                turns_ge_90deg=ordinary_turn_violations,
                length_m=float(distance[-1]))


def _junctions(graph):
    count = len(graph.node_uv)
    incoming = [[] for _ in range(count)]
    outgoing = [[] for _ in range(count)]
    for i, (a, b) in enumerate(zip(graph.edge_from, graph.edge_to)):
        incoming[int(b)].append(i)
        outgoing[int(a)].append(i)
    # Kahn order is independent of stored topo conventions and rejects cycles.
    degree = np.array([len(x) for x in incoming])
    ready = sorted(np.flatnonzero(degree == 0).tolist())
    order = []
    while ready:
        node = ready.pop(0)
        order.append(node)
        for edge in outgoing[node]:
            target = int(graph.edge_to[edge])
            degree[target] -= 1
            if degree[target] == 0:
                ready.append(target)
                ready.sort()
    if len(order) != count:
        raise ValueError('split geometry requires an acyclic graph')
    return incoming, outgoing, order


def measure_split_headings(graph, policy=SplitTurnPolicy()):
    """Audit every actual outgoing polyline at splits, including mixed nodes.

    Multiple incoming terminal unit tangents and parent widths are Q-weighted.
    Pure confluences have one outgoing edge and are not split events.
    """
    paths = _paths(graph)
    incoming, outgoing, order = _junctions(graph)
    rows, sibling_violations = [], []
    for node in order:
        if not incoming[node] or len(outgoing[node]) < 2:
            continue
        parent, width = _parent(graph, paths, incoming[node])
        for edge in outgoing[node]:
            rows.append(dict(node_id=int(node), edge_id=int(edge), incoming_edges=incoming[node],
                             parent_tangent_uv=parent.tolist(), parent_width_m=width,
                             **_measure(paths[edge], parent, width, policy)))
        for k, edge in enumerate(outgoing[node]):
            for other in outgoing[node][:k]:
                a = _angles((paths[edge][1]-paths[edge][0])[None], parent)[0]
                b = _angles((paths[other][1]-paths[other][0])[None], parent)[0]
                if (abs(a-b) < policy.minimum_sibling_separation_deg-1e-7
                        or _crosses(paths[edge], paths[other])):
                    sibling_violations.append(dict(node_id=int(node), edges=[int(other), int(edge)],
                                                   reason='siblings_overlap_cross_or_lack_departure_separation'))
    return dict(ok=all(row['ok'] for row in rows) and not sibling_violations,
                split_count=len({r['node_id'] for r in rows}),
                branch_count=len(rows), branches=rows, sibling_violations=sibling_violations)


def _crosses(first, second, same=False):
    """Strict/touching intersections, allowing only a shared graph endpoint."""
    def cross(a, b):
        return a[..., 0] * b[..., 1] - a[..., 1] * b[..., 0]
    for i, (a, b) in enumerate(zip(first[:-1], first[1:])):
        start = i + 2 if same else 0
        c, d = second[start:-1], second[start + 1:]
        if not len(c):
            continue
        boxes = np.all(np.maximum(a, b) >= np.minimum(c, d), axis=1) & np.all(np.maximum(c, d) >= np.minimum(a, b), axis=1)
        for j in np.flatnonzero(boxes):
            cc, dd = c[j], d[j]
            x, y = b - a, dd - cc
            eps = 1e-10 * max(np.linalg.norm(x) * np.linalg.norm(y), 1.)
            if cross(x, cc-a) * cross(x, dd-a) > eps * eps or cross(y, a-cc) * cross(y, b-cc) > eps * eps:
                continue
            shared = [p for p in (a, b) if any(np.array_equal(p, q) for q in (cc, dd))
                      and any(np.array_equal(p, q) for q in (first[0], first[-1]))
                      and any(np.array_equal(p, q) for q in (second[0], second[-1]))]
            if shared and not same:
                p = shared[0]
                ray1 = b-p if np.array_equal(a, p) else a-p
                ray2 = dd-p if np.array_equal(cc, p) else cc-p
                if abs(cross(ray1, ray2)) > eps or ray1 @ ray2 < 0:
                    continue
            return True
    return False


def _crossing_pairs(paths):
    pairs = []
    for edge, path in enumerate(paths):
        if _crosses(path, path, same=True):
            pairs.append((edge, edge))
        for other in range(edge):
            if _crosses(path, paths[other]):
                pairs.append((other, edge))
    return pairs


def _candidates(path, parent, width, angle, policy):
    """Try bounded cubic entry repairs, retaining all geometry after the join."""
    length = np.linalg.norm(np.diff(path, axis=0), axis=1).sum()
    distances = np.r_[0., np.cumsum(np.linalg.norm(np.diff(path, axis=0), axis=1))]
    radians = np.radians(angle)
    launch = np.array([parent[0]*np.cos(radians)-parent[1]*np.sin(radians),
                       parent[0]*np.sin(radians)+parent[1]*np.cos(radians)])
    step = width * policy.sample_width_fraction
    # Hold constrains heading and physical-window turning, not displacement
    # along an unbendable straight ray. Gentle bending is legal from s=0.
    # One short tangent anchor represents the declared departure exactly in
    # the exported polyline. It is not the hold: all following bends inside
    # that physical window remain subject to the same cumulative-turn limit.
    entry = path[0] + launch * min(step*.25, length*.01)
    joins = np.unique(np.minimum(length, [length*f for f in (.25, .5, .75, 1.)]
                                + [width*f for f in (1., 2., 4., 6.)]))
    for join in joins:
        end = np.array([np.interp(join, distances, path[:, axis]) for axis in (0, 1)])
        j = min(np.searchsorted(distances, join, side='right')-1, len(path)-2)
        terminal = _unit(path[j+1]-path[j])
        chord = np.linalg.norm(end-entry)
        if chord < step:
            continue
        terminals = [terminal]
        if abs(join-length) < 1e-8:
            # Fixed node, optional new arrival tangent. The topological caller
            # then constrains this node's children to the final actual arrival.
            chord_direction = _unit(end-entry)
            terminals.append(chord_direction)
            if np.linalg.norm(terminal+chord_direction) > 1e-8:
                terminals.append(_unit(terminal+chord_direction))
            terminals.append(launch)
        for arrival in terminals:
            for first_handle in (.25, .5, .75, 1., 1.5):
                for last_handle in (.25, .5, .75):
                    controls = np.array([entry, entry+launch*chord*first_handle,
                                         end-arrival*chord*last_handle, end])
                    count = max(12, int(np.ceil(chord*(1+first_handle+last_handle)/step)))
                    t = np.linspace(0., 1., count+1)[:, None]
                    curve = ((1-t)**3*controls[0] + 3*(1-t)**2*t*controls[1]
                             + 3*(1-t)*t*t*controls[2] + t**3*controls[3])
                    suffix = path[distances > join + 1e-8]
                    result = np.vstack([path[:1], curve, suffix])
                    result[0], result[-1] = path[0], path[-1]
                    if np.all(np.linalg.norm(np.diff(result, axis=0), axis=1) > 1e-10):
                        yield result
    # Original-guide family. Full-reach cubic chords can cut a high island
    # which the saved valley route avoided. Keep physical guide stations,
    # fair them with clamped launch/arrival directions, and try only bounded
    # width-scaled expansions of that same side of the route. Acceptance still
    # measures every exported segment and calls the unchanged terrain policy.
    normal = np.array([-parent[1], parent[0]])
    guide_s = np.linspace(0., length, 7)
    original = np.column_stack([np.interp(guide_s, distances, path[:, axis]) for axis in (0, 1)])
    guide_side = float(np.sign(np.median((original[1:-1]-path[0])@normal)) or 1.)
    terminal = _unit(path[-1]-path[-2])
    chord_direction = _unit(path[-1]-path[0])
    for stretch in (1., 1.5, 2., 3.):
        for bulge in (0., .5, 1., 2.):
            guide = original.copy()
            fraction = guide_s/length
            envelope = np.sin(np.pi*fraction)
            local = guide-path[0]
            guide += parent[None] * ((local@parent)*(stretch-1.)*envelope)[:, None]
            guide += normal[None] * (guide_side*width*bulge*envelope)[:, None]
            guide[0], guide[-1] = path[0], path[-1]
            knots = np.r_[0., np.cumsum(np.linalg.norm(np.diff(guide, axis=0), axis=1))]
            if np.any(np.diff(knots) <= 1e-8):
                continue
            for arrival in (terminal, chord_direction, launch):
                spline = CubicSpline(knots, guide, bc_type=((1, launch), (1, arrival)))
                samples = np.linspace(0., knots[-1], max(16, int(np.ceil(knots[-1]/step)))+1)
                curve = spline(samples)
                curve[0], curve[-1] = path[0], path[-1]
                # An actual short tangent segment fixes the output departure;
                # the complete physical-window turning still includes its join.
                curve = np.vstack([path[:1], entry, curve[1:]])
                if np.all(np.linalg.norm(np.diff(curve, axis=0), axis=1) > 1e-10):
                    yield curve


def constrain_split_headings(graph, *, policy=SplitTurnPolicy(), candidate_is_safe=None):
    """Return independent constrained graph and report, or None on infeasibility.

    The optional callback receives ``(edge_id, path_uv_m)`` and must return a
    boolean. It owns protected-terrain, corridor and whole-network checks.
    Candidate sampling and search are bounded in width-relative metre space.
    No input graph arrays are mutated, including on rejection.
    """
    paths = _paths(graph)
    incoming, outgoing, order = _junctions(graph)
    initial_crossings = set(_crossing_pairs(paths))
    report = dict(algorithm_version=ALGORITHM_VERSION, policy=asdict(policy), ok=False,
                  changed_edges=[], accepted=[], rejected=[], attempts=0, before=measure_split_headings(graph, policy),
                  curvature_metric='total absolute turning in a parent-width-long physical window',
                  initial_crossing_pairs=[list(p) for p in sorted(initial_crossings)])
    for node in order:
        if not incoming[node] or len(outgoing[node]) < 2:
            continue
        parent, width = _parent(graph, paths, incoming[node])
        edges = outgoing[node]
        angles = np.array([_angles((paths[e][1]-paths[e][0])[None], parent)[0] for e in edges])
        ranked = sorted(range(len(edges)), key=lambda k: (angles[k], edges[k]))
        targets = np.clip(angles, -policy.preferred_departure_deg, policy.preferred_departure_deg)
        if any(targets[b]-targets[a] < policy.minimum_sibling_separation_deg for a, b in zip(ranked[:-1], ranked[1:])):
            # Coincident inherited rays have no left/right ordering. Use their
            # downstream destinations only to order siblings, never as parent
            # flow direction or as the departure angle itself.
            if np.ptp(angles) < policy.minimum_sibling_separation_deg:
                ranked = sorted(range(len(edges)), key=lambda k: (
                    _angles((paths[edges[k]][-1]-paths[edges[k]][0])[None], parent)[0], edges[k]))
            if (len(edges)-1)*policy.minimum_sibling_separation_deg > 2*policy.preferred_departure_deg:
                report['rejected'].append(dict(node_id=int(node), reason='too_many_siblings_for_separation'))
                return None, report
            # Project onto an ordered, separated interval. Two branches on the
            # same side remain on that side when the preferred cone permits it;
            # spreading them across the entire cone would invent a reverse turn.
            ordered = targets[ranked] - np.arange(len(edges))*policy.minimum_sibling_separation_deg
            blocks = []
            for i, value in enumerate(ordered):
                blocks.append([i, i+1, float(value), 1])
                while len(blocks) > 1 and blocks[-2][2] > blocks[-1][2]:
                    right, left = blocks.pop(), blocks.pop()
                    count = left[3]+right[3]
                    blocks.append([left[0],right[1],(left[2]*left[3]+right[2]*right[3])/count,count])
            for start, end, value, _ in blocks:
                ordered[start:end] = np.clip(value, -policy.preferred_departure_deg,
                    policy.preferred_departure_deg-(len(edges)-1)*policy.minimum_sibling_separation_deg)
            targets[ranked] = ordered + np.arange(len(edges))*policy.minimum_sibling_separation_deg
        accepted_siblings = []
        for k in sorted(range(len(edges)), key=lambda i: (-float(graph.edge_q[edges[i]]), edges[i])):
            edge = edges[k]
            original = paths[edge]
            diagnostic = _measure(original, parent, width, policy)
            candidates = []
            if diagnostic['ok'] and abs(angles[k]-targets[k]) < 1e-7:
                candidates.append(original)
            # Prefer normal departures; hard-band alternatives require explicit report.
            trial_angles = [float(targets[k])]
            for extra in (float(np.sign(targets[k] or 1.)*policy.preferred_departure_deg),
                          float(np.clip(angles[k], -policy.hard_departure_deg, policy.hard_departure_deg)),
                          -float(np.sign(targets[k] or 1.)*policy.preferred_departure_deg),
                          float(np.sign(targets[k] or 1.)*policy.hard_departure_deg),
                          -float(np.sign(targets[k] or 1.)*policy.hard_departure_deg)):
                if all(abs(extra-a) >= policy.minimum_sibling_separation_deg for a in trial_angles):
                    trial_angles.append(extra)
            accepted = None
            search = []
            def network_safe(candidate):
                departure = float(_angles((candidate[1]-candidate[0])[None], parent)[0])
                for sibling in accepted_siblings:
                    other_departure = float(_angles((paths[sibling][1]-paths[sibling][0])[None], parent)[0])
                    ordered_delta = (departure-other_departure
                                     if ranked.index(k) > ranked.index(edges.index(sibling))
                                     else other_departure-departure)
                    if ordered_delta < policy.minimum_sibling_separation_deg-1e-7:
                        return False
                # Siblings being repaired together are checked as each commits
                # and again globally at the end. Other paths remain obstacles.
                for other, other_path in enumerate(paths):
                    if other == edge or (other in edges and other not in accepted_siblings):
                        continue
                    pair = tuple(sorted((edge, other)))
                    if pair not in initial_crossings and _crosses(candidate, other_path):
                        return False
                return not _crosses(candidate, candidate, same=True)
            for candidate in candidates:
                if network_safe(candidate) and (candidate_is_safe is None or bool(candidate_is_safe(edge, candidate.copy()))):
                    if not any(_crosses(candidate, paths[s]) for s in accepted_siblings):
                        accepted = candidate
                        break
            for target in trial_angles if accepted is None else []:
                if any(abs(target-_angles((paths[s][1]-paths[s][0])[None], parent)[0]) < policy.minimum_sibling_separation_deg for s in accepted_siblings):
                    continue
                statistics = dict(departure_deg=float(target), tested=0, geometry_pass=0,
                                  network_pass=0, terrain_rejected=0,
                                  nearest_angular_excess=None)
                search.append(statistics)
                for candidate in _candidates(original, parent, width, target, policy):
                    report['attempts'] += 1
                    statistics['tested'] += 1
                    measured = _measure(candidate, parent, width, policy)
                    excess = measured['max_heading_excess_deg'] + width*measured['max_curvature_excess_deg_per_m']
                    if statistics['nearest_angular_excess'] is None or excess < statistics['nearest_angular_excess']:
                        statistics['nearest_angular_excess'] = float(excess)
                    if not measured['ok']:
                        continue
                    statistics['geometry_pass'] += 1
                    if not network_safe(candidate):
                        continue
                    statistics['network_pass'] += 1
                    if any(_crosses(candidate, paths[s]) for s in accepted_siblings):
                        continue
                    if candidate_is_safe is not None and not bool(candidate_is_safe(edge, candidate.copy())):
                        statistics['terrain_rejected'] += 1
                        continue
                    accepted = candidate
                    break
                if accepted is not None:
                    break
            if accepted is None:
                report['rejected'].append(dict(node_id=int(node), edge_id=int(edge),
                                               reason=('short_edge_has_no_feasible_hold_constrained_curve'
                                                       if diagnostic['length_m'] <= width*policy.hold_widths
                                                       else 'no_safe_heading_and_curvature_candidate'),
                                               hold_length_m=width*policy.hold_widths, original=diagnostic))
                report['rejected'][-1]['search'] = search
                return None, report
            if not np.array_equal(accepted, original):
                report['changed_edges'].append(int(edge))
            final_diagnostic = _measure(accepted, parent, width, policy)
            old_arrival = _unit(original[-1]-original[-2])
            new_arrival = _unit(accepted[-1]-accepted[-2])
            report['accepted'].append(dict(edge_id=int(edge), node_id=int(node),
                                           departure_deg=final_diagnostic['departure_deg'],
                                           preferred=final_diagnostic['preferred'],
                                           arrival_tangent_change_deg=float(_angles(new_arrival[None], old_arrival)[0])))
            paths[edge] = accepted
            accepted_siblings.append(edge)
    result = copy.deepcopy(graph)
    result.pt_off = np.r_[0, np.cumsum([len(p) for p in paths])].astype(np.int64)
    result.pts_uv = np.vstack(paths)
    result.edge_len = np.array([np.linalg.norm(np.diff(p, axis=0), axis=1).sum() for p in paths])
    report['after'] = measure_split_headings(result, policy)
    final_crossings = set(_crossing_pairs(paths))
    report['final_crossing_pairs'] = [list(p) for p in sorted(final_crossings)]
    report['new_crossing_pairs'] = [list(p) for p in sorted(final_crossings-initial_crossings)]
    report['ok'] = report['after']['ok'] and not report['new_crossing_pairs']
    if not report['ok']:
        report['rejected'].append(dict(reason='final_audit_failed'))
        return None, report
    return result, report
