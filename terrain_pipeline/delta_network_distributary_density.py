"""Add bounded, terrain-approved sea branches to an existing metric DAG.

Coast goals are caller-supplied sea-connected shoreline samples. This module
does not infer a coast, regrow the plain, or rasterize the saved river graph.
All distances and widths are in the graph's local metric coordinate frame.
"""
from __future__ import annotations

import copy
from dataclasses import asdict, dataclass

import numpy as np

from .delta_network_skeleton import (
    EDGE_KINDS, NODE_KINDS, depth_of, solve_flow, validate_graph, width_of,
)
from .delta_network_split_heading import (
    SplitTurnPolicy, _angles, _crosses, _crossing_pairs, _junctions, _measure,
    _paths, _unit, measure_split_headings,
)


ALGORITHM_VERSION = 'saved-graph-seaward-distributaries-v3'
DEFAULT_SPLIT_POLICY = SplitTurnPolicy(
    hold_widths=.5, release_widths=2., initial_turn_deg_per_width=60.,
    mature_heading_deg=90.,
)


@dataclass(frozen=True)
class DistributaryDensityPolicy:
    maximum_new_mouths: int = 8
    maximum_total_mouths: int = 24
    maximum_branch_level: int = 8
    minimum_child_discharge: float = 40.
    minimum_child_width_m: float = 30.
    diversion_fraction: float = .25
    minimum_branch_length_m: float = 800.
    maximum_branch_length_m: float = 6000.
    minimum_mouth_spacing_m: float = 400.
    minimum_station_distance_m: float = 250.
    maximum_stations_per_edge: int = 8
    maximum_coast_candidates_per_station: int = 8
    maximum_candidates_per_round: int = 192
    # Opt-in ranking only: spacing tiers can retreat to half, then zero,
    # without changing any hydraulic, geometric or terrain acceptance rule.
    distributed_layout: bool = False
    minimum_split_spacing_m: float = 1200.
    preferred_branch_length_m: float = 3500.
    interior_preference: float = 1.

    def __post_init__(self):
        counts = (self.maximum_new_mouths, self.maximum_total_mouths,
                  self.maximum_branch_level, self.maximum_stations_per_edge,
                  self.maximum_coast_candidates_per_station, self.maximum_candidates_per_round)
        if any(isinstance(v, bool) or not isinstance(v, (int, np.integer)) or v < 0 for v in counts):
            raise ValueError('density limits must be nonnegative integers')
        positive = np.array([
            self.minimum_child_discharge, self.minimum_child_width_m,
            self.minimum_branch_length_m, self.maximum_branch_length_m,
            self.minimum_mouth_spacing_m, self.minimum_station_distance_m,
            self.minimum_split_spacing_m, self.preferred_branch_length_m,
        ])
        if (not np.isfinite(positive).all() or np.any(positive <= 0)
                or not isinstance(self.distributed_layout, bool)
                or not np.isfinite(self.interior_preference) or self.interior_preference < 0
                or not np.isfinite(self.diversion_fraction)
                or not 0 < self.diversion_fraction <= .5
                or self.minimum_branch_length_m > self.maximum_branch_length_m
                or min(counts[3:]) < 1):
            raise ValueError('invalid discharge, width, length, spacing or candidate policy')


def _pack_paths(graph, paths):
    graph.pt_off = np.r_[0, np.cumsum([len(path) for path in paths])].astype(np.int64)
    graph.pts_uv = np.vstack(paths)
    graph.edge_len = np.array([np.linalg.norm(np.diff(path, axis=0), axis=1).sum() for path in paths])


def _subdivide(path, station):
    distances = np.r_[0., np.cumsum(np.linalg.norm(np.diff(path, axis=0), axis=1))]
    index = min(int(np.searchsorted(distances, station, side='right'))-1, len(path)-2)
    fraction = (station-distances[index])/(distances[index+1]-distances[index])
    point = path[index] + fraction*(path[index+1]-path[index])
    # Keep every saved vertex, avoiding duplicated points at exact stations.
    upstream = np.vstack([path[distances < station], point])
    continuation = np.vstack([point, path[distances > station]])
    return upstream, continuation, _unit(path[index+1]-path[index])


def _split_nodes(graph):
    count = np.bincount(graph.edge_from, minlength=len(graph.node_uv))
    return np.flatnonzero(count > 1)


def _layout_measure(point, coast, split_points, policy):
    coast_distance = float(np.min(np.linalg.norm(coast-point, axis=1)))
    clearance = float(np.min(np.linalg.norm(split_points-point, axis=1))) if len(split_points) else None
    tier = 0
    if clearance is not None and clearance < policy.minimum_split_spacing_m:
        tier = 1 if clearance >= policy.minimum_split_spacing_m*.5 else 2
    return dict(coast_distance_m=coast_distance, nearest_split_distance_m=clearance,
                spacing_tier=tier)


def _distributed_candidates(pairs, budget):
    """Reserve finite attempts for all populated spacing tiers.

    Better-spaced candidates get twice the share of either fallback tier.
    Unused shares return to the strongest remaining candidates. Search order
    remains full spacing, half spacing, then below half spacing.
    """
    tiers = [[row for row in pairs if row[-1]['spacing_tier'] == tier] for tier in range(3)]
    chosen = [[], [], []]
    for tier, share in enumerate((.5, .25, .25)):
        take = min(len(tiers[tier]), int(budget*share))
        chosen[tier] = tiers[tier][:take]
    remaining = budget-sum(map(len, chosen))
    for tier in range(3):
        start = len(chosen[tier])
        extra = tiers[tier][start:start+remaining]
        chosen[tier].extend(extra)
        remaining -= len(extra)
    return [row for tier in chosen for row in tier]


def _candidate_stations(graph, paths, goals, policy, report):
    coast = goals
    split_points = graph.node_uv[_split_nodes(graph)]
    mouths = graph.node_uv[graph.mouth_nodes]
    if len(mouths):
        # Avoid a shoreline x all-mouth x coordinate temporary on large coasts.
        coast_clearance = np.full(len(goals), np.inf)
        for mouth in mouths:
            coast_clearance = np.minimum(coast_clearance, np.linalg.norm(goals-mouth, axis=1))
        goals = goals[coast_clearance >= policy.minimum_mouth_spacing_m]
    pairs = []
    fraction = policy.diversion_fraction
    for edge, path in enumerate(paths):
        discharge = float(graph.edge_q[edge])
        if (int(graph.edge_level[edge]) >= policy.maximum_branch_level
                or discharge*fraction < policy.minimum_child_discharge
                or discharge*(1-fraction) < policy.minimum_child_discharge
                or float(width_of(discharge*fraction, graph.params)) < policy.minimum_child_width_m):
            continue
        length = float(graph.edge_len[edge])
        margin = policy.minimum_station_distance_m
        if length <= 2*margin:
            continue
        stations = np.linspace(margin, length-margin, policy.maximum_stations_per_edge)
        for station in stations:
            upstream, continuation, parent = _subdivide(path, float(station))
            delta = goals-upstream[-1]
            chords = np.linalg.norm(delta, axis=1)
            eligible = np.flatnonzero((chords >= policy.minimum_branch_length_m)
                                     & (chords <= policy.maximum_branch_length_m)
                                     & (delta@parent > 0))
            if not len(eligible):
                continue
            angles = np.abs(_angles(delta[eligible], parent))
            layout = _layout_measure(upstream[-1], coast, split_points, policy)
            # Short seaward routes reduce corridor disruption. Canonical coast
            # ordering breaks ties independently of caller's shoreline order.
            ranked = sorted(range(len(eligible)), key=lambda k: (
                float(angles[k]), float(chords[eligible[k]]), int(eligible[k])))
            for k in ranked[:policy.maximum_coast_candidates_per_station]:
                goal_id = int(eligible[k])
                metrics = dict(layout, mouth_chord_m=float(chords[goal_id]))
                target = policy.preferred_branch_length_m
                metrics['layout_score'] = float(
                    abs(chords[goal_id]-target)/target
                    + policy.interior_preference*max(0., 1-layout['coast_distance_m']/target))
                pairs.append((float(chords[goal_id]), float(angles[k]), edge,
                              float(station), goals[goal_id].copy(), upstream, continuation, parent, metrics))
    if policy.distributed_layout:
        pairs.sort(key=lambda row: (row[-1]['spacing_tier'], row[-1]['layout_score'],
                                    row[1], row[0], row[2], row[3], *row[4]))
        candidates = _distributed_candidates(pairs, policy.maximum_candidates_per_round)
    else:
        pairs.sort(key=lambda row: (row[0], row[1], row[2], row[3], *row[4]))
        candidates = pairs[:policy.maximum_candidates_per_round]
    report['eligible_station_goal_pairs'] += len(pairs)
    report['bounded_candidate_pairs'] += len(candidates)
    report['layout_rounds'].append(dict(
        available_by_spacing_tier=[sum(row[-1]['spacing_tier'] == tier for row in pairs) for tier in range(3)],
        selected_by_spacing_tier=[sum(row[-1]['spacing_tier'] == tier for row in candidates) for tier in range(3)]))
    return candidates


def _branch_curves(start, goal, parent, width, split_policy):
    delta = goal-start
    chord = float(np.linalg.norm(delta))
    side = float(np.sign(parent[0]*delta[1]-parent[1]*delta[0]) or 1.)
    arrival = _unit(delta)
    step = width*split_policy.sample_width_fraction
    # Three preferred departures, then the hard band, form a finite search.
    for angle in (side*split_policy.preferred_departure_deg*.5,
                  side*split_policy.preferred_departure_deg,
                  side*split_policy.hard_departure_deg):
        radians = np.radians(angle)
        launch = np.array([parent[0]*np.cos(radians)-parent[1]*np.sin(radians),
                           parent[0]*np.sin(radians)+parent[1]*np.cos(radians)])
        entry = start + launch*min(step*.25, chord*.01)
        for handle in (.25, .5, 1.):
            controls = np.array([entry, entry+launch*chord*handle,
                                 goal-arrival*chord*.25, goal])
            count = max(16, int(np.ceil(chord*(1.25+handle)/step)))
            time = np.linspace(0., 1., count+1)[:, None]
            curve = ((1-time)**3*controls[0] + 3*(1-time)**2*time*controls[1]
                     + 3*(1-time)*time**2*controls[2] + time**3*controls[3])
            curve = np.vstack([start, curve])
            curve[0], curve[-1] = start, goal
            if np.all(np.linalg.norm(np.diff(curve, axis=0), axis=1) > 1e-10):
                yield curve


def _divert(graph, paths, edge, upstream, continuation, branch, policy):
    result = copy.deepcopy(graph)
    split_node, mouth_node = len(graph.node_uv), len(graph.node_uv)+1
    old_target = int(graph.edge_to[edge])
    result.node_uv = np.vstack([graph.node_uv, upstream[-1], branch[-1]])
    result.node_kind = np.r_[graph.node_kind, NODE_KINDS.index('bifurcation'), NODE_KINDS.index('mouth')].astype(np.int8)
    result.edge_from = np.r_[graph.edge_from, split_node, split_node].astype(np.int64)
    result.edge_to = np.r_[graph.edge_to, old_target, mouth_node].astype(np.int64)
    result.edge_to[edge] = split_node
    result.edge_frac = np.r_[graph.edge_frac, 1-policy.diversion_fraction, policy.diversion_fraction]
    result.edge_level = np.r_[graph.edge_level, graph.edge_level[edge]+1, graph.edge_level[edge]+1].astype(np.int16)
    result.edge_lobe = np.r_[graph.edge_lobe, graph.edge_lobe[edge], graph.edge_lobe[edge]].astype(np.int16)
    result.edge_kind = np.r_[graph.edge_kind, graph.edge_kind[edge], EDGE_KINDS.index('distributary')].astype(np.int8)
    result.node_q, result.edge_q, result.edge_frac, order = solve_flow(
        len(result.node_uv), result.edge_from, result.edge_to, result.edge_frac,
        result.params.q_total, 0)
    result.topo = np.asarray(order, np.int64)
    # Subdividing upstream of an existing split also increases its actual
    # downstream branching depth. Keep inherited larger levels, and propagate
    # the new depth through confluences rather than only labelling the new arm.
    incoming, outgoing, _ = _junctions(result)
    for node in order:
        if not incoming[node]:
            continue
        depth = max(int(result.edge_level[i]) for i in incoming[node])
        depth += int(len(outgoing[node]) > 1)
        for child in outgoing[node]:
            result.edge_level[child] = max(int(result.edge_level[child]), depth)
    result.edge_w = width_of(result.edge_q, result.params)
    result.edge_h = depth_of(result.edge_q, result.params)
    result.mouth_nodes = np.r_[graph.mouth_nodes, mouth_node].astype(np.int64)
    updated_paths = paths.copy()
    updated_paths[edge] = upstream
    updated_paths.extend([continuation, branch])
    _pack_paths(result, updated_paths)
    return result, updated_paths


def _audit(graph, split_policy, initial_crossings, *, check_crossings=True):
    paths = _paths(graph)
    _junctions(graph)  # validate_graph's legacy dag flag does not test cycles.
    physical = validate_graph(graph)
    heading = measure_split_headings(graph, split_policy)
    crossing_pairs = set(_crossing_pairs(paths)) if check_crossings else set(initial_crossings)
    new_crossings = crossing_pairs-set(initial_crossings)
    return dict(ok=bool(physical['ok'] and heading['ok'] and not new_crossings),
                flow=physical, splits=heading,
                new_crossing_pairs=[list(pair) for pair in sorted(new_crossings)])


def add_seaward_distributaries(graph, *, coast_points_uv_m,
                              policy=DistributaryDensityPolicy(),
                              split_policy=DEFAULT_SPLIT_POLICY, candidate_is_safe=None):
    """Return an independent graph and JSON report of actual new sea mouths.

    ``candidate_is_safe(path_uv_m, width_m)`` approves physical river corridors.
    It is called for both new branch and continuation with their recomputed
    hydraulic widths. Goals must already represent actual sea-connected coast.
    Search bounds never relax heading, turning, discharge or mouth spacing.
    Opt-in distributed layout ranks starts by spacing from actual existing
    and newly added splits, distance from the supplied coast, and preferred
    branch length. Split spacing is a reported preference with two bounded
    fallback tiers; all physical acceptance rules remain unchanged.
    A rejected search returns an unchanged copy with ``added_mouths == 0``.
    """
    goals = np.asarray(coast_points_uv_m, float)
    if goals.ndim != 2 or goals.shape[1] != 2 or not np.isfinite(goals).all():
        raise ValueError('coast goals must be finite local metric coordinate pairs')
    goals = np.unique(goals, axis=0)
    paths = _paths(graph)
    _junctions(graph)
    if (len(graph.node_kind) != len(graph.node_uv)
            or not np.isfinite(graph.node_uv).all()
            or not np.isfinite(graph.edge_q).all() or np.any(graph.edge_q <= 0)
            or not np.isfinite(graph.edge_frac).all() or np.any(graph.edge_frac <= 0)):
        raise ValueError('finite positive graph hydraulics and valid nodes required')
    initial_crossings = set(_crossing_pairs(paths))
    baseline = _audit(graph, split_policy, initial_crossings, check_crossings=False)
    if not baseline['flow']['ok']:
        raise ValueError('input graph violates saved flow or geometric constraints')
    result = copy.deepcopy(graph)
    capacity = min(policy.maximum_new_mouths, max(0, policy.maximum_total_mouths-len(graph.mouth_nodes)))
    report = dict(algorithm_version=ALGORITHM_VERSION, policy=asdict(policy),
                  split_policy=asdict(split_policy), ok=False,
                  original_mouths=len(graph.mouth_nodes), added_mouths=0,
                  bounded_possible_branches=int(capacity), coast_goal_count=len(goals),
                  eligible_station_goal_pairs=0, bounded_candidate_pairs=0,
                  candidate_pairs_tested=0, curve_candidates_tested=0,
                  hydraulic_donors_tested=0, hydraulic_donors_rejected=0,
                  hydraulic_pairs_rejected=0,
                  continuation_rejected=0, geometry_rejected=0, crossing_rejected=0,
                  terrain_rejected=0, hydraulic_rejected=0, final_audit_rejected=0,
                  accepted=[], layout_rounds=[], before=baseline,
                  initial_crossing_pairs=[list(pair) for pair in sorted(initial_crossings)])
    for _ in range(capacity):
        pairs = _candidate_stations(result, paths, goals, policy, report)
        hydraulic_donors = {}
        accepted = False
        for _, _, edge, station, goal, upstream, continuation, parent, layout in pairs:
            report['candidate_pairs_tested'] += 1
            if edge not in hydraulic_donors:
                # Topology, fractions and levels depend only on the donor in
                # this fixed round. The two-point path is never geometrically
                # validated or accepted; every real candidate still follows
                # the unchanged curve, crossing and terrain checks below.
                preview, _ = _divert(result, paths, edge, upstream, continuation,
                                     np.vstack([upstream[-1], goal]), policy)
                hydraulic_donors[edge] = bool(
                    np.max(preview.edge_level) <= policy.maximum_branch_level
                    and np.min(preview.edge_w) >= policy.minimum_child_width_m-1e-9
                    and np.min(preview.edge_q) >= policy.minimum_child_discharge-1e-9)
                report['hydraulic_donors_tested'] += 1
                report['hydraulic_donors_rejected'] += int(not hydraulic_donors[edge])
            if not hydraulic_donors[edge]:
                report['hydraulic_pairs_rejected'] += 1
                continue
            parent_width = float(result.edge_w[edge])
            if not _measure(continuation, parent, parent_width, split_policy)['ok']:
                report['continuation_rejected'] += 1
                continue
            for branch in _branch_curves(upstream[-1], goal, parent, parent_width, split_policy):
                report['curve_candidates_tested'] += 1
                length = float(np.linalg.norm(np.diff(branch, axis=0), axis=1).sum())
                departure = float(_angles((branch[1]-branch[0])[None], parent)[0])
                continued_departure = float(_angles((continuation[1]-continuation[0])[None], parent)[0])
                if (not policy.minimum_branch_length_m <= length <= policy.maximum_branch_length_m
                        or abs(departure-continued_departure) < split_policy.minimum_sibling_separation_deg
                        or not _measure(branch, parent, parent_width, split_policy)['ok']):
                    report['geometry_rejected'] += 1
                    continue
                obstacles = [p for i, p in enumerate(paths) if i != edge] + [upstream, continuation]
                if _crosses(branch, branch, same=True) or any(_crosses(branch, other) for other in obstacles):
                    report['crossing_rejected'] += 1
                    continue
                trial, trial_paths = _divert(result, paths, edge, upstream, continuation, branch, policy)
                if (np.max(trial.edge_level) > policy.maximum_branch_level
                        or np.min(trial.edge_w) < policy.minimum_child_width_m-1e-9
                        or np.min(trial.edge_q) < policy.minimum_child_discharge-1e-9):
                    report['hydraulic_rejected'] += 1
                    continue
                branch_id, continuation_id = len(trial.edge_from)-1, len(trial.edge_from)-2
                if candidate_is_safe is not None:
                    branch_safe = bool(candidate_is_safe(branch.copy(), float(trial.edge_w[branch_id])))
                    continuation_safe = bool(candidate_is_safe(continuation.copy(), float(trial.edge_w[continuation_id])))
                    if not branch_safe or not continuation_safe:
                        report['terrain_rejected'] += 1
                        continue
                audit = _audit(trial, split_policy, initial_crossings, check_crossings=False)
                if not audit['ok']:
                    report['final_audit_rejected'] += 1
                    continue
                report['accepted'].append(dict(
                    parent_edge_id=int(edge), station_m=float(station),
                    split_node_id=len(result.node_uv), mouth_node_id=len(result.node_uv)+1,
                    continuation_edge_id=continuation_id, branch_edge_id=branch_id,
                    split_uv_m=upstream[-1].tolist(), mouth_uv_m=goal.tolist(),
                    length_m=length, departure_deg=departure, **layout,
                    discharge_m3s=float(trial.edge_q[branch_id]), width_m=float(trial.edge_w[branch_id]),
                    preferred=bool(abs(departure) <= split_policy.preferred_departure_deg+1e-7)))
                result, paths = trial, trial_paths
                report['added_mouths'] += 1
                accepted = True
                break
            if accepted:
                break
        if not accepted:
            break
    report['after'] = _audit(result, split_policy, initial_crossings)
    split_nodes = _split_nodes(result)
    for row in report['accepted']:
        others = split_nodes[split_nodes != row['split_node_id']]
        row['final_nearest_split_distance_m'] = (
            float(np.min(np.linalg.norm(result.node_uv[others]-row['split_uv_m'], axis=1)))
            if len(others) else None)
    distances = [row['final_nearest_split_distance_m'] for row in report['accepted']
                 if row['final_nearest_split_distance_m'] is not None]
    lengths = [row['length_m'] for row in report['accepted']]
    coast_distances = [row['coast_distance_m'] for row in report['accepted']]
    report['layout_metrics'] = dict(
        initial_split_count=len(_split_nodes(graph)), final_split_count=len(split_nodes),
        minimum_new_split_spacing_m=min(distances) if distances else None,
        mean_new_split_spacing_m=float(np.mean(distances)) if distances else None,
        mean_branch_length_m=float(np.mean(lengths)) if lengths else None,
        minimum_start_coast_distance_m=min(coast_distances) if coast_distances else None,
        mean_start_coast_distance_m=float(np.mean(coast_distances)) if coast_distances else None,
        accepted_by_spacing_tier=[sum(row['spacing_tier'] == tier for row in report['accepted'])
                                  for tier in range(3)])
    report['ok'] = report['after']['ok']
    report['final_mouths'] = len(result.mouth_nodes)
    report['diagnosis'] = ('added_safe_seaward_distributaries' if report['added_mouths'] else
                           'mouth_limit_reached' if capacity == 0 else 'no_safe_candidate')
    return result, report
