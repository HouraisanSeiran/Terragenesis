"""Deterministic low-frequency bending of frozen metric river paths.

Nodes, topology and design hydraulics are immutable. This is alternative
construction geometry, not a simulated physical migration event. Terrain
approval remains the caller's responsibility for the actual river width.
"""
from __future__ import annotations

import copy
import hashlib
import json
from dataclasses import asdict, dataclass

import numpy as np

from .delta_network_confluence_heading import ConfluenceTurnPolicy, measure_confluence_headings
from .delta_network_skeleton import EDGE_KINDS, validate_graph
from .delta_network_split_heading import (
    SplitTurnPolicy, _crosses, _junctions, _measure, _parent, _paths, _unit,
    measure_split_headings,
)


ALGORITHM_VERSION = 'frozen-river-correlated-bending-v3'
WAVE_IDENTITY_VERSION = 'frozen-distributary-correlated-bending-v1'
DEFAULT_SPLIT_POLICY = SplitTurnPolicy(
    hold_widths=.5, release_widths=2., initial_turn_deg_per_width=60.)


@dataclass(frozen=True)
class PathNaturalizationPolicy:
    strength: float = 1.
    maximum_amplitude_m: float = 280.
    amplitude_widths: float = 4.
    wavelength_m: float = 1400.
    wavelength_variation_fraction: float = .2
    maximum_changed_edges: int = 128
    minimum_length_m: float = 600.
    maximum_straightness_ratio: float = 1.035
    minimum_endpoint_hold_m: float = 80.
    sample_step_m: float = 30.
    minimum_actual_displacement_m: float = 5.
    amplitude_fallbacks: tuple = (1., .75, .5, .25, .125)
    edge_ids: tuple | None = None
    world_seed: int | None = None
    bend_irregularity: float = .8
    bend_correlation_length_m: float = 900.
    edge_kinds: tuple = EDGE_KINDS

    def __post_init__(self):
        positive = np.array([self.maximum_amplitude_m, self.amplitude_widths,
            self.wavelength_m, self.minimum_length_m, self.minimum_endpoint_hold_m,
            self.sample_step_m, self.minimum_actual_displacement_m, self.bend_correlation_length_m], float)
        fallbacks = np.asarray(self.amplitude_fallbacks, float)
        if (not np.isfinite(positive).all() or np.any(positive <= 0)
                or not np.isfinite(self.strength) or self.strength < 0
                or not np.isfinite(self.bend_irregularity) or not 0 <= self.bend_irregularity <= 1
                or not np.isfinite(self.wavelength_variation_fraction)
                or not 0 <= self.wavelength_variation_fraction < .5
                or not np.isfinite(self.maximum_straightness_ratio) or self.maximum_straightness_ratio < 1
                or isinstance(self.maximum_changed_edges, bool)
                or not isinstance(self.maximum_changed_edges, int) or self.maximum_changed_edges < 0
                or fallbacks.ndim != 1 or len(fallbacks) == 0
                or not np.isfinite(fallbacks).all() or np.any(fallbacks <= 0)
                or np.any(fallbacks > 1) or np.any(np.diff(fallbacks) >= 0)):
            raise ValueError('invalid metric path naturalization policy')
        if self.edge_ids is not None and any(isinstance(e, bool) or not isinstance(e, int) or e < 0 for e in self.edge_ids):
            raise ValueError('edge IDs must be nonnegative integers')
        if self.world_seed is not None and (isinstance(self.world_seed, bool) or not isinstance(self.world_seed, int)):
            raise ValueError('world seed must be an integer matching the frozen source')
        if (not isinstance(self.edge_kinds,(tuple,list)) or not self.edge_kinds
                or any(kind not in EDGE_KINDS for kind in self.edge_kinds)):
            raise ValueError('edge_kinds must contain valid nonempty river kinds')


def _replace(graph, paths):
    result = copy.deepcopy(graph)
    result.pt_off = np.r_[0, np.cumsum([len(p) for p in paths])].astype(np.int64)
    result.pts_uv = np.vstack(paths)
    result.edge_len = np.array([np.linalg.norm(np.diff(p, axis=0), axis=1).sum() for p in paths])
    return result


def _crossing_pairs(paths):
    # Identical exact intersection predicate; whole-path boxes only skip
    # disjoint pairs before its segment-level boxes are evaluated.
    boxes = [(p.min(axis=0), p.max(axis=0)) for p in paths]
    pairs = []
    for edge, path in enumerate(paths):
        if _crosses(path, path, same=True):
            pairs.append([edge, edge])
        for other in range(edge):
            if (np.all(boxes[edge][1] >= boxes[other][0])
                    and np.all(boxes[other][1] >= boxes[edge][0])
                    and _crosses(path, paths[other])):
                pairs.append([other, edge])
    return pairs


def _path_metrics(path):
    directions = np.diff(path, axis=0)
    lengths = np.linalg.norm(directions, axis=1)
    chord = float(np.linalg.norm(path[-1]-path[0]))
    angles = np.arctan2(directions[:-1, 0]*directions[1:, 1]-directions[:-1, 1]*directions[1:, 0],
                        np.sum(directions[:-1]*directions[1:], axis=1))
    return dict(length_m=float(lengths.sum()), chord_m=chord,
                straightness_ratio=float(lengths.sum()/chord) if chord > 0 else None,
                absolute_turn_deg=float(np.degrees(np.abs(angles)).sum()))


def _source_seed(graph, policy):
    seed = getattr(graph.params, 'algorithm_world_seed', None)
    if seed is None or isinstance(seed, bool) or not isinstance(seed, (int, np.integer)):
        raise ValueError('frozen graph must record its algorithm_world_seed')
    if policy.world_seed is not None and policy.world_seed != int(seed):
        raise ValueError('naturalization cannot replace the frozen world seed')
    return int(seed)


def _wave_parameters(path, edge, seed, policy):
    # Retain legacy phases byte-for-byte when the opt-in field is zero.
    identity = json.dumps([WAVE_IDENTITY_VERSION, seed, edge, path[[0, -1]].tolist()], separators=(',', ':'))
    digest = hashlib.sha256(identity.encode('utf8')).digest()
    uniform = [int.from_bytes(digest[i:i+8], 'little')/2**64 for i in (0, 8, 16)]
    return dict(derived_seed_sha256=digest.hex(),
        wavelength_m=policy.wavelength_m*(1+policy.wavelength_variation_fraction*(2*uniform[0]-1)),
        phase_radians=[2*np.pi*uniform[1], 2*np.pi*uniform[2]],
        secondary_wavelength_ratio=1.618033988749895, secondary_weight=.35)


def _interp(path, distances, samples):
    return np.column_stack([np.interp(samples, distances, path[:, axis]) for axis in (0, 1)])


def _smoothstep(fraction):
    value = np.clip(fraction, 0., 1.)
    return value**3*(value*(value*6-15)+10)


def _correlated_field(samples, correlation_m, identity):
    """C2 hash-lattice field with an explicit metre correlation interval."""
    indices = np.floor(samples/correlation_m).astype(int)
    knots = []
    for index in range(int(indices.max())+2):
        digest = hashlib.sha256((identity+'/'+str(index)).encode('utf8')).digest()
        knots.append(2*int.from_bytes(digest[:8], 'little')/2**64-1)
    knots = np.asarray(knots)
    blend = _smoothstep(samples/correlation_m-indices)
    return knots[indices]*(1-blend)+knots[indices+1]*blend


def _perturbation(graph, paths, edge, incoming, outgoing, seed, policy, split_policy, confluence_policy):
    path = paths[edge]
    distances = np.r_[0., np.cumsum(np.linalg.norm(np.diff(path, axis=0), axis=1))]
    length = float(distances[-1])
    wave = _wave_parameters(path, edge, seed, policy)
    wavelength = wave['wavelength_m']
    samples = np.linspace(0., length, int(np.ceil(length/policy.sample_step_m))+1)
    # Preserve the exact first and final source segments, including their
    # coordinate endpoints. Only interior segments may gain new samples.
    samples = np.unique(np.r_[distances, samples[(samples > distances[1]) & (samples < distances[-2])]])
    base = _interp(path, distances, samples)
    start, end = int(graph.edge_from[edge]), int(graph.edge_to[edge])
    start_width, end_width = float(graph.edge_w[edge]), float(graph.edge_w[edge])
    if incoming[start] and len(outgoing[start]) > 1:
        _, start_width = _parent(graph, paths, incoming[start])
    if len(incoming[end]) > 1 and outgoing[end]:
        receiver = max(outgoing[end], key=lambda e: (float(graph.edge_q[e]), -e))
        end_width = float(graph.edge_w[receiver])
    hold_start = max(policy.minimum_endpoint_hold_m, distances[1], start_width*split_policy.hold_widths)
    hold_end = max(policy.minimum_endpoint_hold_m, length-distances[-2], end_width*confluence_policy.hold_widths)
    release_start = max(start_width*split_policy.release_widths, wavelength*.25)
    release_end = max(end_width*confluence_policy.release_widths, wavelength*.25)
    envelope = (_smoothstep((samples-hold_start)/release_start)
                * _smoothstep((length-samples-hold_end)/release_end))
    phase = wave['phase_radians']
    irregular_metadata = dict(bend_irregularity=policy.bend_irregularity,
                             bend_correlation_length_m=policy.bend_correlation_length_m)
    if policy.bend_irregularity == 0:
        signal = (np.sin(2*np.pi*samples/wavelength+phase[0])
                  + wave['secondary_weight']*np.sin(2*np.pi*samples/(wavelength*wave['secondary_wavelength_ratio'])+phase[1]))
    else:
        identity = wave['derived_seed_sha256']+'/bend-irregularity-v1'
        speed = 1+.55*policy.bend_irregularity*_correlated_field(
            samples, policy.bend_correlation_length_m, identity+'/pitch')
        gain = 1+.4*policy.bend_irregularity*_correlated_field(
            samples, policy.bend_correlation_length_m, identity+'/amplitude')
        advance = np.r_[0., np.cumsum(.5*(speed[:-1]+speed[1:])*np.diff(samples))]*2*np.pi/wavelength
        signal = (np.sin(advance+phase[0])
                  + wave['secondary_weight']*np.sin(advance/wave['secondary_wavelength_ratio']+phase[1]))*gain
        irregular_metadata.update(correlated_field_identity=identity,
            phase_speed_range=[float(speed.min()),float(speed.max())],
            local_amplitude_gain_range=[float(gain.min()),float(gain.max())])
    signal *= envelope
    peak = float(np.max(np.abs(signal)))
    if peak <= 1e-12:
        return None, None, None
    signal /= peak
    window = wavelength*.1
    tangent = (_interp(path, distances, np.minimum(length, samples+window))
               - _interp(path, distances, np.maximum(0., samples-window)))
    normal = np.column_stack([-tangent[:, 1], tangent[:, 0]])
    normal /= np.linalg.norm(normal, axis=1)[:, None]
    amplitude = policy.strength*min(policy.maximum_amplitude_m, policy.amplitude_widths*graph.edge_w[edge])
    displacement = signal[:, None]*normal*amplitude
    protected = (samples <= hold_start) | (samples >= length-hold_end)
    displacement[protected] = 0.
    metadata = dict(wave, **irregular_metadata, requested_amplitude_m=float(amplitude), hold_start_m=float(hold_start),
        hold_end_m=float(hold_end), release_start_m=float(release_start), release_end_m=float(release_end),
        normal_smoothing_window_m=float(window), source_path_sha256=hashlib.sha256(path.astype('<f8').tobytes()).hexdigest(),
        normal_semantics='left normal of source positions interpolated at s +/- 0.1 wavelength',
        waveform=('normalized quintic endpoint envelope times sin(primary) + 0.35 sin(primary/phi + phase2)'
                  if policy.bend_irregularity == 0 else
                  'C2 correlated pitch integrated by arc length, C2 amplitude gain, legacy endpoint envelope'))
    return base, displacement, metadata


def naturalize_distributary_paths(graph, *, policy=PathNaturalizationPolicy(),
                                 split_policy=DEFAULT_SPLIT_POLICY,
                                 confluence_policy=ConfluenceTurnPolicy(), candidate_is_safe=None,
                                 candidate_graph_is_safe=None):
    """Return independent geometry and diagnostics, preserving frozen hydraulics.

    The callback receives ``(edge_id, actual_path_uv_m)`` and owns terrain
    protection at the unchanged physical width. Each finite amplitude trial
    must preserve global split/merge rules, width-window turning, forward
    motion along the node chord, and zero river/self crossings. Failed edges
    remain unchanged; no repair or threshold relaxation is performed.
    An optional whole-graph callback may reject actual candidate geometry
    after terrain approval, for example to reserve physical mouth exits.
    """
    paths = _paths(graph)
    incoming, outgoing, _ = _junctions(graph)
    seed = _source_seed(graph, policy)
    if policy.edge_ids is not None and any(edge >= len(paths) for edge in policy.edge_ids):
        raise ValueError('requested edge ID is outside the frozen graph')
    before = dict(flow=validate_graph(graph), splits=measure_split_headings(graph, split_policy),
                  confluences=measure_confluence_headings(graph, confluence_policy))
    initial_crossings = _crossing_pairs(paths)
    if initial_crossings or not all(row['ok'] for row in before.values()):
        raise ValueError('naturalization requires a valid zero-crossing frozen graph')
    report = dict(algorithm_version=ALGORITHM_VERSION, world_seed=seed, policy=asdict(policy),
        split_policy=asdict(split_policy), confluence_policy=asdict(confluence_policy),
        ok=False, changed_edges=[], selected_edges=[], accepted=[], rejected=[], attempts=0,
        geometry_rejected=0, heading_rejected=0, crossing_rejected=0, terrain_rejected=0,
        global_safety_rejected=0,
        before=before, initial_crossing_pairs=initial_crossings,
        semantics='Alternative construction geometry; no elapsed migration or hydraulic re-solve')
    eligible = []
    allowed_kinds = {EDGE_KINDS.index(kind) for kind in policy.edge_kinds}
    for edge, path in enumerate(paths):
        metrics = _path_metrics(path)
        if (int(graph.edge_kind[edge]) in allowed_kinds and len(path) >= 4
                and metrics['length_m'] >= policy.minimum_length_m
                and metrics['straightness_ratio'] is not None
                and metrics['straightness_ratio'] <= policy.maximum_straightness_ratio
                and (policy.edge_ids is None or edge in policy.edge_ids)):
            eligible.append((metrics['straightness_ratio'], -metrics['length_m'], edge, metrics))
    eligible.sort()
    result = copy.deepcopy(graph)
    for _, _, edge, metrics in eligible:
        if len(report['changed_edges']) >= policy.maximum_changed_edges or policy.strength == 0:
            break
        report['selected_edges'].append(edge)
        base, displacement, metadata = _perturbation(
            graph, paths, edge, incoming, outgoing, seed, policy, split_policy, confluence_policy)
        if base is None:
            report['rejected'].append(dict(edge_id=edge, reason='no_unprotected_interior'))
            continue
        accepted = False
        for factor in policy.amplitude_fallbacks:
            report['attempts'] += 1
            candidate = base+displacement*factor
            chord = _unit(candidate[-1]-candidate[0])
            actual_amplitude = float(np.max(np.linalg.norm(candidate-base, axis=1)))
            if (actual_amplitude < policy.minimum_actual_displacement_m
                    or np.any(np.diff(candidate, axis=0)@chord <= 0)
                    or not _measure(candidate, _unit(candidate[1]-candidate[0]),
                                    float(graph.edge_w[edge]), split_policy)['ok']):
                report['geometry_rejected'] += 1
                continue
            if _crosses(candidate, candidate, same=True) or any(
                    _crosses(candidate, other) for i, other in enumerate(paths) if i != edge):
                report['crossing_rejected'] += 1
                continue
            trial_paths = paths.copy()
            trial_paths[edge] = candidate
            trial = _replace(graph, trial_paths)
            split = measure_split_headings(trial, split_policy)
            confluence = measure_confluence_headings(trial, confluence_policy)
            if not split['ok'] or not confluence['ok']:
                report['heading_rejected'] += 1
                continue
            if candidate_is_safe is not None and not bool(candidate_is_safe(edge, candidate.copy())):
                report['terrain_rejected'] += 1
                continue
            if candidate_graph_is_safe is not None and not bool(candidate_graph_is_safe(copy.deepcopy(trial))):
                report['global_safety_rejected'] += 1
                continue
            report['accepted'].append(dict(edge_id=edge, **metadata, amplitude_factor=float(factor),
                maximum_displacement_m=actual_amplitude, before=metrics, after=_path_metrics(candidate)))
            report['changed_edges'].append(edge)
            paths, result = trial_paths, trial
            accepted = True
            break
        if not accepted:
            report['rejected'].append(dict(edge_id=edge, reason='no_safe_amplitude_candidate'))
    report['after'] = dict(flow=validate_graph(result), splits=measure_split_headings(result, split_policy),
        confluences=measure_confluence_headings(result, confluence_policy))
    report['final_crossing_pairs'] = _crossing_pairs(paths)
    report['ok'] = not report['final_crossing_pairs'] and all(row['ok'] for row in report['after'].values())
    report['diagnosis'] = 'curved_saved_distributaries' if report['changed_edges'] else 'no_accepted_path_changes'
    return result, report
