"""Construct downstream-aligned merge approaches over frozen metric paths.

Distances and widths use the graph's local metric coordinates. This is a
finite geometric repair; terrain/corridor acceptance belongs to the caller.
An infeasible repair returns ``None`` without modifying the supplied graph.
"""
from __future__ import annotations

import copy
from dataclasses import asdict, dataclass

import numpy as np

from .delta_network_split_heading import (
    SplitTurnPolicy, _angles, _candidates, _crosses, _crossing_pairs,
    _junctions, _measure, _paths, _unit, measure_split_headings,
)

ALGORITHM_VERSION = 'local-downstream-confluence-heading-v1'


@dataclass(frozen=True)
class ConfluenceTurnPolicy:
    preferred_arrival_deg: float = 30.
    hard_arrival_deg: float = 45.
    maximum_incoming_spread_deg: float = 60.
    hold_widths: float = .5
    release_widths: float = 2.
    initial_turn_deg_per_width: float = 60.
    mature_turn_deg_per_width: float = 90.

    def __post_init__(self):
        values = np.asarray(list(asdict(self).values()), float)
        if (not np.isfinite(values).all() or np.any(values <= 0)
                or not self.preferred_arrival_deg <= self.hard_arrival_deg < 90.
                or not self.hard_arrival_deg <= self.maximum_incoming_spread_deg < 90.):
            raise ValueError('invalid acute confluence policy')
        self.approach_policy()

    def approach_policy(self):
        return SplitTurnPolicy(preferred_departure_deg=self.preferred_arrival_deg,
            hard_departure_deg=self.hard_arrival_deg, hold_widths=self.hold_widths,
            release_widths=self.release_widths,
            initial_turn_deg_per_width=self.initial_turn_deg_per_width,
            mature_turn_deg_per_width=self.mature_turn_deg_per_width)


def _receiving(graph, paths, edges):
    edge = max(edges, key=lambda e: (float(graph.edge_q[e]), -e))
    return edge, _unit(paths[edge][1]-paths[edge][0]), float(graph.edge_w[edge])


def _dominant(graph, edges):
    return max(edges, key=lambda edge: (float(graph.edge_q[edge]), -edge))


def _validate_discharge(graph, paths):
    discharge = np.asarray(graph.edge_q, float)
    if (discharge.shape != (len(paths),) or not np.isfinite(discharge).all()
            or np.any(discharge < 0)):
        raise ValueError('finite nonnegative edge discharges required')


def _arrival(path):
    return _unit(path[-1]-path[-2])


def _within_outlets(arrival, paths, outlets, policy):
    return all(abs(_angles(arrival[None], _unit(paths[edge][1]-paths[edge][0]))[0])
               <= policy.hard_arrival_deg+1e-7 for edge in outlets)


def _within_spread(arrival, paths, peers, policy):
    return all(abs(_angles(arrival[None], _arrival(paths[edge]))[0])
               <= policy.maximum_incoming_spread_deg+1e-7 for edge in peers)


def _replace_paths(graph, paths):
    result = copy.deepcopy(graph)
    result.pt_off = np.r_[0, np.cumsum([len(p) for p in paths])].astype(np.int64)
    result.pts_uv = np.vstack(paths)
    result.edge_len = np.array([np.linalg.norm(np.diff(p, axis=0), axis=1).sum() for p in paths])
    return result


def _approach_candidates(path, parent, width, angle, policy):
    """Reuse partial split repairs before relaxing a whole reach's far tangent.

    A short sideways connector may need to turn farther upstream than its old
    tangent permits. The same bounded cubic construction can approximate a
    smooth arc by reflecting its launch around the endpoint chord. The caller
    remeasures upstream junctions against the resulting actual tangent.
    """
    yield from _candidates(path, parent, width, angle, policy)
    length = np.linalg.norm(np.diff(path, axis=0), axis=1).sum()
    step = width*policy.sample_width_fraction

    def rotate(degrees):
        radians = np.radians(degrees)
        return np.array([parent[0]*np.cos(radians)-parent[1]*np.sin(radians),
                         parent[0]*np.sin(radians)+parent[1]*np.cos(radians)])

    launch = rotate(angle)
    entry = path[0]+launch*min(step*.25, length*.01)
    end = path[-1]
    chord = np.linalg.norm(end-entry)
    if chord < step:
        return
    chord_angle = float(_angles((end-entry)[None], parent)[0])
    reflected = 2.*chord_angle-angle
    side = float(np.sign(chord_angle-angle) or 1.)
    terminal_angles = (reflected, reflected-15., reflected+15.,
                       side*90., side*120., side*150., side*180.)
    for terminal_angle in terminal_angles:
        arrival = rotate(terminal_angle)
        for first_handle in (.25, .5, .75, 1., 1.5):
            for last_handle in (.25, .5, .75):
                controls = np.array([entry, entry+launch*chord*first_handle,
                                     end-arrival*chord*last_handle, end])
                count = max(12, int(np.ceil(chord*(1+first_handle+last_handle)/step)))
                fraction = np.linspace(0., 1., count+1)[:, None]
                curve = ((1-fraction)**3*controls[0]
                    + 3*(1-fraction)**2*fraction*controls[1]
                    + 3*(1-fraction)*fraction*fraction*controls[2]
                    + fraction**3*controls[3])
                candidate = np.vstack([path[:1], curve])
                candidate[0], candidate[-1] = path[0], path[-1]
                if np.all(np.linalg.norm(np.diff(candidate, axis=0), axis=1) > 1e-10):
                    yield candidate


def measure_confluence_headings(graph, policy=ConfluenceTurnPolicy()):
    """Measure actual incoming tangents against actual receiving outflow(s).

    Mixed merge/split nodes use the dominant actual outlet as the approach
    reference and additionally check every incoming-to-outgoing turn.
    Distance and width-long turn windows run upstream from the merge.
    """
    paths = _paths(graph)
    _validate_discharge(graph, paths)
    incoming, outgoing, order = _junctions(graph)
    rows, nodes = [], []
    approach = policy.approach_policy()
    for node in order:
        if len(incoming[node]) < 2 or not outgoing[node]:
            continue
        receiver, tangent, width = _receiving(graph, paths, outgoing[node])
        main = _dominant(graph, incoming[node])
        arrivals = [_unit(paths[e][-1]-paths[e][-2]) for e in incoming[node]]
        pairwise = [float(abs(_angles(a[None], b)[0]))
                    for i, a in enumerate(arrivals) for b in arrivals[:i]]
        spread = max(pairwise, default=0.)
        spread_ok = spread <= policy.maximum_incoming_spread_deg + 1e-7
        node_rows = []
        for edge, arrival in zip(incoming[node], arrivals):
            diagnostic = _measure(paths[edge][::-1], -tangent, width, approach)
            arrival_angle = float(_angles(arrival[None], tangent)[0])
            outlet_angles = {str(e): float(_angles(arrival[None],
                _unit(paths[e][1]-paths[e][0]))[0]) for e in outgoing[node]}
            ok = bool(diagnostic['ok'] and spread_ok
                and all(abs(a) <= policy.hard_arrival_deg+1e-7 for a in outlet_angles.values()))
            node_rows.append(dict(node_id=int(node), edge_id=int(edge), receiver_edge_id=int(receiver),
                main_incoming_edge_id=int(main), dominant_main_flow=edge == main,
                receiver_tangent_uv=tangent.tolist(), receiver_width_m=width,
                arrival_deg=arrival_angle, preferred=abs(arrival_angle) <= policy.preferred_arrival_deg+1e-7,
                outgoing_arrival_deg=outlet_angles, approach=diagnostic, ok=ok))
        rows.extend(node_rows)
        nodes.append(dict(node_id=int(node), incoming_edges=incoming[node], outgoing_edges=outgoing[node],
            receiver_edge_id=int(receiver), main_incoming_edge_id=int(main),
            maximum_incoming_spread_deg=spread, mixed=len(outgoing[node]) > 1,
            spread_ok=bool(spread_ok), ok=all(row['ok'] for row in node_rows)))
    return dict(ok=all(r['ok'] for r in rows), confluence_count=len(nodes),
        approach_count=len(rows), approaches=rows, nodes=nodes)


def constrain_confluence_headings(graph, *, policy=ConfluenceTurnPolicy(),
                                 split_policy=SplitTurnPolicy(), candidate_is_safe=None):
    """Repair terminal approaches without moving nodes or changing topology/Q.

    Candidate terrain safety is supplied as (edge_id, path_uv_m) -> bool.
    Every accepted curve must preserve the whole graph's split policy.
    Failure returns None and diagnostics without mutating the input.
    """
    paths = _paths(graph)
    _validate_discharge(graph, paths)
    incoming, outgoing, order = _junctions(graph)
    initial_crossings = set(_crossing_pairs(paths))
    report = dict(algorithm_version=ALGORITHM_VERSION, policy=asdict(policy), ok=False,
        before=measure_confluence_headings(graph, policy), changed_edges=[], attempts=0,
        split_before=measure_split_headings(graph, split_policy),
        curvature_metric='total absolute turning in a receiver-width-long physical window upstream from merge',
        rejected=[], accepted=[], initial_crossing_pairs=[list(p) for p in sorted(initial_crossings)])
    approach = policy.approach_policy()
    for node in reversed(order):
        if len(incoming[node]) < 2 or not outgoing[node]:
            continue
        receiver, tangent, width = _receiving(graph, paths, outgoing[node])
        main = _dominant(graph, incoming[node])
        accepted_incoming = []
        for edge in sorted(incoming[node], key=lambda e: (-float(graph.edge_q[e]), e)):
            original = paths[edge]
            angle = float(_angles(_unit(original[-1]-original[-2])[None], tangent)[0])
            diagnostic = _measure(original[::-1], -tangent, width, approach)
            # Keep a smooth dominant channel in the hard cone. Tributaries
            # adapt to its actual tangent; no symmetric spread is imposed.
            original_ok = (diagnostic['ok']
                and _within_outlets(_arrival(original), paths, outgoing[node], policy)
                and _within_spread(_arrival(original), paths, accepted_incoming, policy))
            if original_ok and (edge == main or abs(angle) <= policy.preferred_arrival_deg+1e-7):
                accepted_incoming.append(edge)
                report['accepted'].append(dict(node_id=int(node), edge_id=int(edge),
                    receiver_edge_id=int(receiver), main_incoming_edge_id=int(main),
                    changed=False, before_arrival_deg=angle, after_arrival_deg=angle,
                    preferred=bool(abs(angle) <= policy.preferred_arrival_deg+1e-7)))
                continue
            targets = [float(np.clip(angle, -policy.preferred_arrival_deg, policy.preferred_arrival_deg))]
            for target in (np.sign(angle or 1.)*policy.preferred_arrival_deg,
                           np.sign(angle or 1.)*policy.hard_arrival_deg,
                           np.sign(angle or 1.)*15., -np.sign(angle or 1.)*15., 0.,
                           -np.sign(angle or 1.)*policy.preferred_arrival_deg,
                           -np.sign(angle or 1.)*policy.hard_arrival_deg):
                if all(abs(target-old) > 1e-7 for old in targets):
                    targets.append(float(target))
            accepted = None
            counts = dict(approach_rejected=0, crossing_rejected=0, split_rejected=0, terrain_rejected=0)
            search = []
            for target in targets:
                statistics = dict(arrival_deg=target, tested=0, geometry_pass=0,
                    network_pass=0, split_pass=0, terrain_rejected=0,
                    nearest_approach_excess_deg=None, nearest_approach=None)
                search.append(statistics)
                for reverse in _approach_candidates(original[::-1], -tangent, width, target, approach):
                    report['attempts'] += 1
                    statistics['tested'] += 1
                    candidate = reverse[::-1].copy()
                    measured = _measure(reverse, -tangent, width, approach)
                    excess = (measured['max_heading_excess_deg']
                              + width*measured['max_curvature_excess_deg_per_m']
                              + 90.*measured['turns_ge_90deg'])
                    if (statistics['nearest_approach_excess_deg'] is None
                            or excess < statistics['nearest_approach_excess_deg']):
                        statistics['nearest_approach_excess_deg'] = float(excess)
                        statistics['nearest_approach'] = measured
                    if not measured['ok']:
                        counts['approach_rejected'] += 1
                        continue
                    arrival = _unit(candidate[-1]-candidate[-2])
                    if not _within_outlets(arrival, paths, outgoing[node], policy):
                        counts['approach_rejected'] += 1
                        continue
                    if not _within_spread(arrival, paths, accepted_incoming, policy):
                        counts['approach_rejected'] += 1
                        continue
                    statistics['geometry_pass'] += 1
                    if (_crosses(candidate, candidate, same=True)
                            or any(_crosses(candidate, path) and tuple(sorted((edge, e))) not in initial_crossings
                                   for e, path in enumerate(paths) if e != edge
                                   and (e not in incoming[node] or e in accepted_incoming))):
                        counts['crossing_rejected'] += 1
                        continue
                    statistics['network_pass'] += 1
                    trial_paths = paths.copy()
                    trial_paths[edge] = candidate
                    trial = _replace_paths(graph, trial_paths)
                    if not measure_split_headings(trial, split_policy)['ok']:
                        counts['split_rejected'] += 1
                        continue
                    statistics['split_pass'] += 1
                    if candidate_is_safe is not None and not candidate_is_safe(edge, candidate.copy()):
                        counts['terrain_rejected'] += 1
                        statistics['terrain_rejected'] += 1
                        continue
                    accepted = candidate
                    break
                if accepted is not None:
                    break
            if accepted is None:
                report['rejected'].append(dict(node_id=int(node), edge_id=int(edge),
                    reason='no_safe_acute_approach_preserving_split_policy',
                    original=diagnostic, counts=counts, search=search))
                return None, report
            paths[edge] = accepted
            accepted_incoming.append(edge)
            report['changed_edges'].append(int(edge))
            report['accepted'].append(dict(node_id=int(node), edge_id=int(edge),
                receiver_edge_id=int(receiver), main_incoming_edge_id=int(main), changed=True,
                preferred=bool(abs(_angles(_arrival(accepted)[None], tangent)[0])
                               <= policy.preferred_arrival_deg+1e-7),
                before_arrival_deg=angle, after_arrival_deg=float(_angles(
                    _unit(accepted[-1]-accepted[-2])[None], tangent)[0]), counts=counts, search=search))
    result = _replace_paths(graph, paths)
    report['after'] = measure_confluence_headings(result, policy)
    report['split_after'] = measure_split_headings(result, split_policy)
    final = set(_crossing_pairs(paths))
    report['final_crossing_pairs'] = [list(p) for p in sorted(final)]
    report['new_crossing_pairs'] = [list(p) for p in sorted(final-initial_crossings)]
    report['ok'] = bool(report['after']['ok'] and report['split_after']['ok'] and not report['new_crossing_pairs'])
    if not report['ok']:
        report['rejected'].append(dict(reason='final_confluence_split_or_crossing_audit_failed'))
    return (result if report['ok'] else None), report
