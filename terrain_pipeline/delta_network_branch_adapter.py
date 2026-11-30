"""Explicit source-polyline binding for finite complex-DAG branch transactions.

No solver, routing or inventory implementation lives here. Coordinates are model
[X=v,Z=u] metres. Callables are supplied anew and never saved in checkpoints.
"""
from copy import deepcopy
from dataclasses import asdict
import hashlib
import json

import numpy as np

CATEGORY = 'B1'
SCHEMA = 'source-polyline-branch-binding-v1'


def _digest(value):
    return hashlib.sha256(json.dumps(value, sort_keys=True, allow_nan=False).encode()).hexdigest()


def _project(point, raw, tolerance):
    vectors = np.diff(raw, axis=0)
    lengths = np.linalg.norm(vectors, axis=1)
    if np.any(lengths <= 1e-9):
        raise ValueError('source polyline has duplicate vertices')
    cumulative = np.r_[0., np.cumsum(lengths)]
    t = np.clip(np.sum((point-raw[:-1])*vectors, axis=1)/lengths**2, 0., 1.)
    feet = raw[:-1]+t[:, None]*vectors
    errors = np.linalg.norm(feet-point, axis=1)
    error = float(errors.min())
    if error > tolerance:
        return None
    best = np.flatnonzero(errors <= error+1e-8)
    distances = cumulative[best]+t[best]*lengths[best]
    if np.ptp(distances) > 1e-6:
        raise ValueError('ambiguous source polyline projection')
    i = int(best[0])
    return float(cumulative[i]+t[i]*lengths[i]), feet[i], error


def _slice(raw, start, end):
    cumulative = np.r_[0., np.cumsum(np.linalg.norm(np.diff(raw, axis=0), axis=1))]
    first = np.array([np.interp(start, cumulative, raw[:, d]) for d in range(2)])
    last = np.array([np.interp(end, cumulative, raw[:, d]) for d in range(2)])
    return np.vstack((first, raw[(cumulative > start+1e-8) & (cumulative < end-1e-8)], last))


def build_existing_topology(graph, state, progress, *, source_identity, safety_identity,
                            projection_tolerance_m=1e-6, split_policy=None, confluence_policy=None):
    """Bind each actual account edge uniquely to a forward source polyline slice.

    Displaced controls are recorded, not moved. Tolerance is explicit, bounded by
    the adapter's declared original geometric tolerance, and part of the identity.
    Ambiguous/cross-edge mappings are rejected rather than choosing nearest IDs.
    """
    tolerance = float(projection_tolerance_m)
    if (not isinstance(source_identity, str) or not source_identity or not safety_identity
            or not np.isfinite(tolerance) or tolerance < 0):
        raise ValueError('explicit source/safety identity and finite projection tolerance required')
    declared = progress.get('complex_network', {}).get('geometry_tolerance_m', tolerance)
    if tolerance > max(float(declared), 1e-6)+1e-8:
        raise ValueError('projection tolerance exceeds declared source geometry tolerance')
    positions = {tuple(row[:2]): np.array(row[2:], float) for row in progress['route_geometry']['nodes']}
    nodes = {int(row['id']): np.array([row['v_m'], row['u_m']], float) for row in graph['nodes']}
    # Canonical source junctions disambiguate nearby distinct source arms.
    # This is actual graph connectivity, not a nearest-polyline heuristic.
    canonical = {}
    for key, point in nodes.items():
        matches = [cell for cell, position in positions.items() if np.linalg.norm(position-point) <= 1e-6]
        if len(matches) != 1:
            raise ValueError('canonical source junction has no unique account')
        canonical[matches[0]] = key
    incoming, outgoing = {}, {}
    for row in progress['route_geometry']['edges']:
        a,b = tuple(row[:2]),tuple(row[2:])
        incoming.setdefault(b,[]).append(a)
        outgoing.setdefault(a,[]).append(b)
    def boundary(cell, adjacency):
        seen = set()
        while cell not in canonical:
            if cell in seen or len(adjacency.get(cell,[])) != 1:
                raise ValueError('account chain crosses an undeclared source junction')
            seen.add(cell)
            cell = adjacency[cell][0]
        return canonical[cell]
    def chain(first, last):
        prefix = [first]
        while prefix[-1] not in canonical:
            prefix.append(incoming[prefix[-1]][0])
        suffix = [last]
        while suffix[-1] not in canonical:
            suffix.append(outgoing[suffix[-1]][0])
        return prefix[::-1]+suffix
    chain_sources = {}
    sources = []
    for ordinal, edge in enumerate(graph['edges']):
        raw = np.asarray(edge['path_uv_m'], float)[:, ::-1]
        if (raw.ndim != 2 or raw.shape[1:] != (2,) or len(raw) < 2 or not np.isfinite(raw).all()
                or not np.allclose(raw[0], nodes[int(edge['from'])], rtol=0, atol=1e-6)
                or not np.allclose(raw[-1], nodes[int(edge['to'])], rtol=0, atol=1e-6)):
            raise ValueError('invalid source polyline endpoints')
        if np.any(np.linalg.norm(np.diff(raw, axis=0), axis=1) <= 1e-9):
            raise ValueError('source polyline has duplicate vertices')
        sources.append((str(edge.get('id', ordinal)), raw, (int(edge['from']),int(edge['to']))))
    if len({key for key, _, _ in sources}) != len(sources):
        raise ValueError('source edge IDs are not unique')
    mappings = []
    for row in progress['route_geometry']['edges']:
        a, b = tuple(row[:2]), tuple(row[2:])
        matches = []
        endpoints = (boundary(a,incoming), boundary(b,outgoing))
        whole_chain = tuple(chain(a,b))
        if whole_chain not in chain_sources:
            compatible = []
            for key, raw, pair in sources:
                if pair != endpoints:
                    continue
                projected = [_project(positions[c],raw,tolerance) for c in whole_chain]
                if any(item is None for item in projected):
                    continue
                distances = [item[0] for item in projected]
                if np.all(np.diff(distances)>1e-8):
                    compatible.append(key)
            chain_sources[whole_chain] = compatible
        for key, raw, source_pair in sources:
            if source_pair != endpoints or key not in chain_sources[whole_chain]:
                continue
            pa = _project(positions[a], raw, tolerance)
            pb = _project(positions[b], raw, tolerance)
            if pa is not None and pb is not None and pb[0] > pa[0]+1e-8:
                matches.append({'edge_zx': list(row), 'source_edge_id': key,
                    'source_interval_m': [pa[0], pb[0]], 'source_path_xz_m': _slice(raw, pa[0], pb[0]).tolist(),
                    'actual_endpoints_xz_m': [positions[a].tolist(), positions[b].tolist()],
                    'projection_errors_m': [pa[2], pb[2]]})
        if len(matches) != 1:
            raise ValueError(f'account edge source mapping not unique: {row}; matches={len(matches)}')
        mappings.append(matches[0])
    graph_sha = _digest(graph)
    expected = progress.get('complex_network', {}).get('graph_sha256')
    if expected and expected != graph_sha:
        raise ValueError('source graph differs from initialized complex network')
    from .delta_network_split_heading import SplitTurnPolicy
    from .delta_network_confluence_heading import ConfluenceTurnPolicy
    split_config = asdict(SplitTurnPolicy() if split_policy is None else split_policy)
    confluence_config = asdict(ConfluenceTurnPolicy() if confluence_policy is None else confluence_policy)
    if (split_config['preferred_departure_deg'] > 15. or split_config['hard_departure_deg'] > 30.
            or confluence_config['preferred_arrival_deg'] > 30. or confluence_config['hard_arrival_deg'] > 45.
            or confluence_config['maximum_incoming_spread_deg'] > 60.):
        raise ValueError('source branch heading policy would relax established angular limits')
    for name, value in [('split_policy', split_config), ('confluence_policy', confluence_config)]:
        if name in graph and graph[name] != value:
            raise ValueError('explicit heading policy differs from declared source policy')
    return {'schema': SCHEMA, 'source_identity': source_identity, 'source_graph_sha256': graph_sha,
        'source_polylines': [{'source_edge_id': k, 'points_xz_m': p.tolist(), 'source_nodes':list(pair)} for k, p, pair in sources],
        'account_edges': mappings, 'initial_routes': deepcopy(progress['routes']),
        'initial_route_geometry': deepcopy(progress['route_geometry']),
        'initial_mouth_count': len({tuple(r[-1]) for r in progress['routes']}),
        'safety_identity': safety_identity, 'projection_tolerance_m': tolerance,
        'split_policy': split_config,
        'confluence_policy': confluence_config,
        'maximum_new_mouths': 1}


def enroll_source_topology(graph, state, progress, *, source_identity, config, hydraulic_config,
                           input_id, candidate_is_safe, safety_identity, sea_level_m=0.,
                           projection_tolerance_m=1e-6, split_policy=None, confluence_policy=None):
    """Transactional explicit registration; never reads a global source path."""
    from .coastal_delta_network_plan import enroll_dynamic_plan
    if not callable(candidate_is_safe):
        return state, progress, {'enrolled': False, 'reason': 'pure candidate safety callback required'}
    try:
        topology = progress.get('dynamic_plan', {}).get('existing_topology')
        if topology is not None:
            if (topology['source_graph_sha256'] != _digest(graph) or topology['source_identity'] != source_identity
                    or topology['safety_identity'] != safety_identity
                    or topology['projection_tolerance_m'] != projection_tolerance_m):
                raise ValueError('saved explicit source binding differs')
            if ((split_policy is not None and topology['split_policy'] != asdict(split_policy))
                    or (confluence_policy is not None and topology['confluence_policy'] != asdict(confluence_policy))):
                raise ValueError('saved heading policy differs')
        else:
            topology = build_existing_topology(graph, state, progress, source_identity=source_identity,
                safety_identity=safety_identity, projection_tolerance_m=projection_tolerance_m,
                split_policy=split_policy, confluence_policy=confluence_policy)
        return enroll_dynamic_plan(state, progress, config=config, hydraulic_config=hydraulic_config,
            sea_level_m=sea_level_m, input_id=input_id, existing_topology=topology)
    except (ValueError, KeyError, TypeError, IndexError) as exc:
        return state, progress, {'enrolled': False, 'reason': str(exc)}


def edge_paths(progress):
    """Read original source slices plus append-only new actual mesh edges."""
    binding = progress['dynamic_plan']['existing_topology']
    paths = {tuple(row['edge_zx']): np.asarray(row['source_path_xz_m'], float)
             for row in binding['account_edges']}
    positions = {tuple(row[:2]): np.asarray(row[2:], float) for row in progress['route_geometry']['nodes']}
    for row in progress['route_geometry']['edges']:
        paths.setdefault(tuple(row), np.array([positions[tuple(row[:2])], positions[tuple(row[2:])]]))
    return paths


def source_arm(progress, parent_index, fork_index):
    """Unique actual continuation until the next split/merge, not a cover suffix."""
    route = [tuple(c) for c in progress['routes'][parent_index]]
    edges = {tuple(row) for row in progress['route_geometry']['edges']}
    incoming, outgoing = {}, {}
    for row in edges:
        incoming.setdefault(row[2:], []).append(row[:2])
        outgoing.setdefault(row[:2], []).append(row[2:])
    arm = [route[fork_index]]
    for node in route[fork_index+1:]:
        arm.append(node)
        if len(incoming.get(node, [])) != 1 or len(outgoing.get(node, [])) != 1:
            break
    return arm


def trigger_evidence(progress, parent_index, fork_index):
    """Owned-section rise before the next junction; shared merge stock excluded."""
    support = source_arm(progress, parent_index, fork_index)[1:]
    indegree = {}
    for row in progress['route_geometry']['edges']:
        key = tuple(row[2:])
        indegree[key] = indegree.get(key,0)+1
    if support and indegree.get(support[-1],0)>1:
        support = support[:-1]
    baseline = {tuple(row[:2]):row[2] for row in progress['avulsion_baseline_sections']}
    beds = {tuple(row[:2]):row[2] for row in progress['hydraulic_sections']['nodes']}
    changes = [(beds[c]-baseline[c],c) for c in support if c in baseline]
    rise,cell = max(changes,default=(0.,None))
    return {'rise_m':float(max(0.,rise)), 'raised_account_zx':list(cell) if cell is not None else None,
            'support_zx':[list(c) for c in support]}


def incoming_tangent(progress, node, hydraulic):
    from .delta_network_split_heading import _unit
    paths = edge_paths(progress)
    q = {tuple(row[:4]): row[4] for row in hydraulic['edge_q_m3_s']}
    arms = [(key, path) for key, path in paths.items() if key[2:] == tuple(node)]
    if not arms:
        raise ValueError('fork requires a real incoming source tangent')
    weights = np.array([max(q.get(key, 0.), 0.) for key, _ in arms])
    if not weights.sum():
        raise ValueError('fork has no positive incoming flow')
    tangent = sum(w*_unit(path[-1]-path[-2]) for w, (_, path) in zip(weights, arms))
    if np.linalg.norm(tangent) < 1e-10:
        raise ValueError('source incoming tangents cancel')
    return _unit(tangent)


def heading_report(progress, *, parent_index, fork_index, path_zx, path_xz_m,
                   hydraulic, rejoin_index=None):
    """Reuse policy measurement kernels on real polylines; no angle formulas."""
    from .delta_network_split_heading import SplitTurnPolicy, _measure, _angles, _unit
    from .delta_network_confluence_heading import ConfluenceTurnPolicy
    binding = progress['dynamic_plan']['existing_topology']
    split = SplitTurnPolicy(**binding['split_policy'])
    merge = ConfluenceTurnPolicy(**binding['confluence_policy'])
    route = [tuple(c) for c in progress['routes'][parent_index]]
    fork = route[fork_index]
    parent = incoming_tangent(progress, fork, hydraulic)
    widths = {tuple(row[:2]): row[3] for row in progress['hydraulic_sections']['nodes']}
    paths = edge_paths(progress)
    retained_nodes = source_arm(progress, parent_index, fork_index)
    retained = np.vstack([paths[(*a, *b)][:-1] for a, b in zip(retained_nodes, retained_nodes[1:])]
                         + [paths[(*retained_nodes[-2], *retained_nodes[-1])][-1:]])
    new = np.asarray(path_xz_m, float)
    checks = [_measure(new, parent, widths[fork], split), _measure(retained, parent, widths[fork], split)]
    departures = [float(_angles(np.diff(p[:2], axis=0), parent)[0]) for p in (new, retained)]
    separated = abs(departures[0]-departures[1]) >= split.minimum_sibling_separation_deg-1e-7
    approaches = []
    if rejoin_index is not None:
        end = route[rejoin_index]
        receivers = [p for key, p in paths.items() if key[:2] == end]
        peers = [p for key, p in paths.items() if key[2:] == end]
        if not receivers:
            raise ValueError('rejoin has no actual downstream receiving arm')
        for receiver in receivers:
            tangent = _unit(receiver[1]-receiver[0])
            report = _measure(new[::-1], -tangent, widths[end], merge.approach_policy())
            spread = [abs(float(_angles(_unit(new[-1]-new[-2])[None], _unit(p[-1]-p[-2]))[0])) for p in peers]
            report['incoming_spread_ok'] = all(a <= merge.maximum_incoming_spread_deg+1e-7 for a in spread)
            approaches.append(report)
    return {'ok': all(row['ok'] for row in checks) and separated
                and all(row['ok'] and row['incoming_spread_ok'] for row in approaches),
            'split_arms': checks, 'sibling_separation_ok': separated, 'confluences': approaches}


def _same(first, second):
    if isinstance(first, np.ndarray) or isinstance(second, np.ndarray):
        return isinstance(first, np.ndarray) and isinstance(second, np.ndarray) and np.array_equal(first, second)
    if isinstance(first, dict) and isinstance(second, dict):
        return first.keys() == second.keys() and all(_same(first[k], second[k]) for k in first)
    if isinstance(first, (tuple, list)) and isinstance(second, (tuple, list)):
        return type(first) is type(second) and len(first) == len(second) and all(_same(a,b) for a,b in zip(first,second))
    return type(first) is type(second) and first == second


def check_candidate_safety(state, progress, candidate, callback):
    """Run a pure callback on isolated objects; mutations and exceptions reject."""
    isolated_state, isolated_progress, isolated_candidate = deepcopy((state, progress, candidate))
    before_progress = deepcopy(isolated_progress)
    before_candidate = deepcopy(isolated_candidate)
    before_state = deepcopy(vars(isolated_state))
    try:
        accepted = callback(isolated_state, isolated_progress, isolated_candidate)
        if not _same(isolated_progress, before_progress) or not _same(isolated_candidate, before_candidate):
            return False
        if not _same(vars(isolated_state), before_state):
            return False
        return accepted is True
    except Exception:
        return False


def activate_source_branch(state, progress, *, hydraulic_config, input_id,
                           candidate_is_safe, safety_identity, sea_level_m=0.):
    """One finite avulsion trial at a complete event boundary; successful IDs replay."""
    from .coastal_delta_multicell_avulsion import activate_multicell_candidate
    from .coastal_delta_branching import _record
    binding = progress.get('dynamic_plan', {}).get('existing_topology')
    if (not binding or binding['safety_identity'] != safety_identity or not callable(candidate_is_safe) or not input_id):
        return state, progress, {'activated': False, 'trigger': 'source_safety_identity_required'}
    from .coastal_delta_network_plan import _dynamic_policy_identity
    dynamic = progress['dynamic_plan']
    if dynamic['policy_identity'] != _dynamic_policy_identity(state,progress,dynamic['config'],hydraulic_config,sea_level_m):
        return state, progress, {'activated':False, 'trigger':'dynamic_policy_identity_mismatch'}
    saved = progress.get('source_branch_events', {})
    if input_id in saved:
        return state, progress, deepcopy(saved[input_id])
    if len(progress['dynamic_plan']['lineage']) >= 1:
        return state, progress, {'activated': False, 'trigger': 'new_branch_budget_exhausted'}
    out, p, report = activate_multicell_candidate(state, progress, hydraulic_config=hydraulic_config,
        sea_level_m=sea_level_m, candidate_is_safe=candidate_is_safe)
    if report['activated']:
        p.setdefault('source_branch_events', {})[input_id] = deepcopy(report)
        p['source_topology_epoch'] = p.get('source_topology_epoch', 0)+1
        old_q = {tuple(row[:4]): row[4] for row in progress['river_hydraulics']['edge_q_m3_s']}
        new_q = {tuple(row[:4]): row[4] for row in p['river_hydraulics']['edge_q_m3_s']}
        before_sections = {tuple(row[:2]): row for row in progress['hydraulic_sections']['nodes']}
        after_sections = {tuple(row[:2]): row for row in p['hydraulic_sections']['nodes']}
        before_stages = {tuple(row[:2]): row[2] for row in progress['river_hydraulics']['nodes']}
        after_stages = {tuple(row[:2]): row[2] for row in p['river_hydraulics']['nodes']}
        p['old_channel_activity'] = [{'edge_zx': list(key), 'before_q_m3_s': value,
            'after_q_m3_s': new_q[key], 'observed_time_s': state.time_s,
            'before_section_bed_width_m': [before_sections[key[:2]][2:4],before_sections[key[2:]][2:4]],
            'after_section_bed_width_m': [after_sections[key[:2]][2:4],after_sections[key[2:]][2:4]],
            'before_stages_m':[before_stages[key[:2]],before_stages[key[2:]]],
            'after_stages_m':[after_stages[key[:2]],after_stages[key[2:]]],
            'state': 'inactive_at_observation' if new_q[key] <= 1e-8 else 'low_flow' if new_q[key] < 40. else 'flowing',
            'semantics': 'instantaneous hydraulic observation; not proof of abandonment'} for key, value in sorted(old_q.items())]
        return _record(out, p), p, report
    return state, progress, report
