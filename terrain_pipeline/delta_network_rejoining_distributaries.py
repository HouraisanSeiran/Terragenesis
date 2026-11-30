"""Bounded local split-and-rejoin branches on a frozen metric delta DAG.

The original reach is subdivided exactly. A new side channel rejoins farther
down the same reach, preserving all original mouths and their discharge.
This is alternative construction geometry, not physical river migration.
"""
from __future__ import annotations

import copy
import hashlib
import json
from dataclasses import asdict, dataclass

import numpy as np
from shapely.geometry import LineString, Polygon

from .delta_network_confluence_heading import ConfluenceTurnPolicy, measure_confluence_headings
from .delta_network_distributary_density import _subdivide
from .delta_network_path_naturalization import _crossing_pairs, _interp, _replace
from .delta_network_skeleton import EDGE_KINDS, NODE_KINDS, depth_of, solve_flow, validate_graph, width_of
from .delta_network_split_heading import (
    SplitTurnPolicy, _crosses, _junctions, _measure, _paths, _unit, measure_split_headings,
)


ALGORITHM_VERSION = 'frozen-local-split-rejoin-v1'
DEFAULT_SPLIT_POLICY = SplitTurnPolicy(hold_widths=.5,release_widths=2.,initial_turn_deg_per_width=60.)


@dataclass(frozen=True)
class RejoiningDistributaryPolicy:
    maximum_new_loops: int = 3
    maximum_branch_level: int = 14
    minimum_child_discharge: float = 25.
    minimum_child_width_m: float = 30.
    minimum_donor_length_m: float = 1800.
    minimum_loop_length_m: float = 1200.
    maximum_loop_length_m: float = 5500.
    minimum_station_distance_m: float = 150.
    minimum_island_area_m2: float = 10000.
    lateral_offsets_m: tuple = (240.,360.,520.,720.)
    station_windows: tuple = ((.18,.82),(.28,.72))
    diversion_fraction_range: tuple = (.15,.35)
    maximum_candidate_edges: int = 12
    maximum_candidates_per_edge: int = 16
    sample_step_m: float = 25.
    preferred_departure_deg: float = 7.5
    edge_ids: tuple | None = None

    def __post_init__(self):
        counts = (self.maximum_new_loops,self.maximum_branch_level,
                  self.maximum_candidate_edges,self.maximum_candidates_per_edge)
        positive = np.asarray([self.minimum_child_discharge,self.minimum_child_width_m,
            self.minimum_donor_length_m,self.minimum_loop_length_m,self.maximum_loop_length_m,
            self.minimum_station_distance_m,self.minimum_island_area_m2,self.sample_step_m,
            self.preferred_departure_deg],float)
        offsets = np.asarray(self.lateral_offsets_m,float)
        windows = np.asarray(self.station_windows,float)
        fractions = np.asarray(self.diversion_fraction_range,float)
        if (any(isinstance(x,bool) or not isinstance(x,int) or x < 0 for x in counts)
                or self.maximum_candidate_edges == 0 or self.maximum_candidates_per_edge == 0
                or not np.isfinite(positive).all() or np.any(positive <= 0)
                or self.minimum_loop_length_m > self.maximum_loop_length_m
                or not self.preferred_departure_deg <= 15.
                or offsets.ndim != 1 or not len(offsets) or not np.isfinite(offsets).all()
                or np.any(offsets <= 0) or np.any(np.diff(offsets) <= 0)
                or windows.ndim != 2 or windows.shape[1] != 2 or not len(windows)
                or not np.isfinite(windows).all() or np.any(windows <= 0) or np.any(windows >= 1)
                or np.any(windows[:,0] >= windows[:,1])
                or fractions.shape != (2,) or not np.isfinite(fractions).all()
                or not 0 < fractions[0] <= fractions[1] <= .5):
            raise ValueError('invalid finite metric split-and-rejoin policy')
        if self.edge_ids is not None and any(isinstance(e,bool) or not isinstance(e,int) or e < 0 for e in self.edge_ids):
            raise ValueError('edge IDs must be nonnegative integers')


def _fraction(graph,edge,policy):
    seed = getattr(graph.params,'algorithm_world_seed',None)
    if seed is None or isinstance(seed,bool) or not isinstance(seed,(int,np.integer)):
        raise ValueError('frozen graph must record its algorithm_world_seed')
    identity = json.dumps([ALGORITHM_VERSION,int(seed),int(edge),graph.node_uv[graph.edge_from[edge]].tolist(),
                          graph.node_uv[graph.edge_to[edge]].tolist()],separators=(',',':'))
    digest = hashlib.sha256(identity.encode('utf8')).digest()
    value = int.from_bytes(digest[:8],'little')/2**64
    low,high = policy.diversion_fraction_range
    return float(low+(high-low)*value),digest.hex()


def _reach_parts(path,start_s,end_s):
    upstream,remainder,parent = _subdivide(path,start_s)
    middle,downstream,terminal = _subdivide(remainder,end_s-start_s)
    return upstream,middle,downstream,parent,terminal


def _branch(middle,parent,terminal,offset,side,policy):
    distances = np.r_[0.,np.cumsum(np.linalg.norm(np.diff(middle,axis=0),axis=1))]
    length = float(distances[-1])
    anchor = min(5.,policy.sample_step_m*.2)
    samples = np.unique(np.r_[np.linspace(0.,length,int(np.ceil(length/policy.sample_step_m))+1),anchor,length-anchor])
    base = _interp(middle,distances,samples)
    smoothing = min(100.,length*.1)
    tangent = (_interp(middle,distances,np.minimum(length,samples+smoothing))
               -_interp(middle,distances,np.maximum(0.,samples-smoothing)))
    normal = np.column_stack([-tangent[:,1],tangent[:,0]])
    normal /= np.linalg.norm(normal,axis=1)[:,None]
    fraction = samples/length
    slope = np.tan(np.radians(policy.preferred_departure_deg))
    displacement = side*(slope*length*fraction*(1-fraction)
        +(offset-slope*length*.25)*np.sin(np.pi*fraction)**2)
    result = base+normal*displacement[:,None]
    angle = side*np.radians(policy.preferred_departure_deg)
    def rotate(vector,radians):
        return np.array([vector[0]*np.cos(radians)-vector[1]*np.sin(radians),
                         vector[0]*np.sin(radians)+vector[1]*np.cos(radians)])
    result[0],result[-1] = middle[0],middle[-1]
    result[1] = result[0]+rotate(parent,angle)*anchor
    result[-2] = result[-1]-rotate(terminal,-angle)*anchor
    return result


def _build(graph,paths,edge,parts,branch,fraction):
    upstream,middle,downstream,_,_ = parts
    split,merge = len(graph.node_uv),len(graph.node_uv)+1
    target = int(graph.edge_to[edge])
    trial = copy.deepcopy(graph)
    trial.node_uv = np.vstack([graph.node_uv,upstream[-1],downstream[0]])
    trial.node_kind = np.r_[graph.node_kind,NODE_KINDS.index('bifurcation'),NODE_KINDS.index('confluence')].astype(np.int8)
    trial.edge_from = np.r_[graph.edge_from,split,merge,split].astype(np.int64)
    trial.edge_to = np.r_[graph.edge_to,merge,target,merge].astype(np.int64)
    trial.edge_to[edge] = split
    trial.edge_frac = np.r_[graph.edge_frac,1-fraction,1.,fraction]
    trial.edge_level = np.r_[graph.edge_level,*([graph.edge_level[edge]+1]*3)].astype(np.int16)
    trial.edge_lobe = np.r_[graph.edge_lobe,*([graph.edge_lobe[edge]]*3)].astype(np.int16)
    trial.edge_kind = np.r_[graph.edge_kind,graph.edge_kind[edge],graph.edge_kind[edge],EDGE_KINDS.index('distributary')].astype(np.int8)
    trial.node_q,trial.edge_q,trial.edge_frac,order = solve_flow(len(trial.node_uv),
        trial.edge_from,trial.edge_to,trial.edge_frac,trial.params.q_total,0)
    trial.topo = np.asarray(order,np.int64)
    incoming,outgoing,_ = _junctions(trial)
    for node in order:
        if incoming[node]:
            depth = max(int(trial.edge_level[e]) for e in incoming[node])+int(len(outgoing[node])>1)
            for child in outgoing[node]:
                trial.edge_level[child] = max(int(trial.edge_level[child]),depth)
    trial.edge_w,trial.edge_h = width_of(trial.edge_q,trial.params),depth_of(trial.edge_q,trial.params)
    trial_paths = paths.copy()
    trial_paths[edge] = upstream
    trial_paths.extend([middle,downstream,branch])
    return _replace(trial,trial_paths),trial_paths


def _hydraulics_ok(graph,policy):
    return bool(np.max(graph.edge_level) <= policy.maximum_branch_level
        and np.min(graph.edge_q) >= policy.minimum_child_discharge-1e-9
        and np.min(graph.edge_w) >= policy.minimum_child_width_m-1e-9)


def _audit(graph,split_policy,confluence_policy):
    _junctions(graph)
    return dict(flow=validate_graph(graph),splits=measure_split_headings(graph,split_policy),
                confluences=measure_confluence_headings(graph,confluence_policy))


def add_rejoining_distributaries(graph, *, policy=RejoiningDistributaryPolicy(),
                                split_policy=DEFAULT_SPLIT_POLICY,
                                confluence_policy=ConfluenceTurnPolicy(),candidate_is_safe=None,
                                candidate_graph_is_safe=None):
    """Return independent graph/report with finite downstream-only local loops.

    ``candidate_is_safe(path_uv_m,width_m)`` approves actual branch and main
    corridors. Island area is geometric area outside both channel widths;
    a terrain consumer must separately establish material/dry-land semantics.
    Original node positions, mouths, and post-rejoin discharge are preserved.
    An optional whole-graph callback can reserve all physical mouth exits;
    its rejection proceeds to the next bounded candidate without publishing.
    """
    paths = _paths(graph)
    before = _audit(graph,split_policy,confluence_policy)
    initial_crossings = _crossing_pairs(paths)
    if initial_crossings or not all(row['ok'] for row in before.values()):
        raise ValueError('local loops require a valid zero-crossing frozen graph')
    if policy.edge_ids is not None and any(edge >= len(paths) for edge in policy.edge_ids):
        raise ValueError('requested edge ID is outside the frozen graph')
    # Validate the source seed even for a disabled/empty search.
    if len(paths):
        _fraction(graph,0,policy)
    eligible = [edge for edge in range(len(paths))
        if int(graph.edge_kind[edge]) == EDGE_KINDS.index('distributary')
        and float(graph.edge_len[edge]) >= policy.minimum_donor_length_m
        and (policy.edge_ids is None or edge in policy.edge_ids)]
    eligible.sort(key=lambda e:(-float(graph.edge_len[e])*np.sqrt(float(graph.edge_w[e])),e))
    eligible = eligible[:policy.maximum_candidate_edges]
    report = dict(algorithm_version=ALGORITHM_VERSION,world_seed=int(graph.params.algorithm_world_seed),
        policy=asdict(policy),split_policy=asdict(split_policy),confluence_policy=asdict(confluence_policy),
        ok=False,added_loops=0,bounded_possible_loops=min(policy.maximum_new_loops,len(eligible)),
        selected_donors=eligible,attempts=0,hydraulic_donors_tested=0,hydraulic_donors_rejected=0,
        geometry_rejected=0,crossing_rejected=0,junction_rejected=0,area_rejected=0,terrain_rejected=0,
        global_safety_rejected=0,
        accepted=[],rejected=[],before=before,initial_crossing_pairs=initial_crossings,
        original_mouth_count=len(graph.mouth_nodes),area_semantics='enclosed polygon minus main/branch hydraulic-width buffers')
    result = copy.deepcopy(graph)
    for edge in eligible:
        if report['added_loops'] >= policy.maximum_new_loops:
            break
        fraction,identity = _fraction(result,edge,policy)
        length = float(result.edge_len[edge])
        windows = [(length*low,length*high) for low,high in policy.station_windows
            if length*low >= policy.minimum_station_distance_m
            and length*(1-high) >= policy.minimum_station_distance_m
            and policy.minimum_loop_length_m <= length*(high-low) <= policy.maximum_loop_length_m]
        if not windows:
            report['rejected'].append(dict(edge_id=edge,reason='no_finite_station_window'))
            continue
        parts = _reach_parts(paths[edge],*windows[0])
        preview,_ = _build(result,paths,edge,parts,np.vstack([parts[1][0],parts[1][-1]]),fraction)
        report['hydraulic_donors_tested'] += 1
        if not _hydraulics_ok(preview,policy):
            report['hydraulic_donors_rejected'] += 1
            report['rejected'].append(dict(edge_id=edge,reason='global_hydraulic_or_level_limit'))
            continue
        accepted = False
        donor_attempts = 0
        for start_s,end_s in windows:
            parts = _reach_parts(paths[edge],start_s,end_s)
            upstream,middle,downstream,parent,terminal = parts
            for side in (1.,-1.):
                for offset in policy.lateral_offsets_m:
                    if donor_attempts >= policy.maximum_candidates_per_edge:
                        break
                    donor_attempts += 1
                    report['attempts'] += 1
                    branch = _branch(middle,parent,terminal,offset,side,policy)
                    branch_length = float(np.linalg.norm(np.diff(branch,axis=0),axis=1).sum())
                    if (branch_length > policy.maximum_loop_length_m
                            or np.any(np.diff(branch,axis=0)@_unit(branch[-1]-branch[0]) <= 0)
                            or not _measure(branch,parent,float(result.edge_w[edge]),split_policy)['ok']):
                        report['geometry_rejected'] += 1
                        continue
                    obstacles = [p for i,p in enumerate(paths) if i != edge]+[upstream,middle,downstream]
                    if _crosses(branch,branch,same=True) or any(_crosses(branch,p) for p in obstacles):
                        report['crossing_rejected'] += 1
                        continue
                    trial,trial_paths = _build(result,paths,edge,parts,branch,fraction)
                    audit = _audit(trial,split_policy,confluence_policy)
                    if not all(row['ok'] for row in audit.values()):
                        report['junction_rejected'] += 1
                        continue
                    main_edge,downstream_edge,branch_edge = len(trial.edge_from)-3,len(trial.edge_from)-2,len(trial.edge_from)-1
                    polygon = Polygon(np.vstack([middle,branch[::-1]]))
                    channels = LineString(middle).buffer(float(trial.edge_w[main_edge])*.5).union(
                        LineString(branch).buffer(float(trial.edge_w[branch_edge])*.5))
                    island_area = float(polygon.difference(channels).area)
                    if not polygon.is_valid or island_area < policy.minimum_island_area_m2:
                        report['area_rejected'] += 1
                        continue
                    if candidate_is_safe is not None:
                        branch_safe = bool(candidate_is_safe(branch.copy(),float(trial.edge_w[branch_edge])))
                        main_safe = bool(candidate_is_safe(middle.copy(),float(trial.edge_w[main_edge])))
                        if not branch_safe or not main_safe:
                            report['terrain_rejected'] += 1
                            continue
                    if candidate_graph_is_safe is not None and not bool(candidate_graph_is_safe(copy.deepcopy(trial))):
                        report['global_safety_rejected'] += 1
                        continue
                    split_node,merge_node = len(result.node_uv),len(result.node_uv)+1
                    report['accepted'].append(dict(parent_edge_id=edge,split_node_id=split_node,merge_node_id=merge_node,
                        upstream_edge_id=edge,main_edge_id=main_edge,downstream_edge_id=downstream_edge,branch_edge_id=branch_edge,
                        split_uv_m=upstream[-1].tolist(),merge_uv_m=downstream[0].tolist(),
                        start_station_m=float(start_s),end_station_m=float(end_s),side=float(side),offset_m=float(offset),
                        derived_seed_sha256=identity,diversion_fraction=fraction,branch_length_m=branch_length,
                        enclosed_area_m2=float(polygon.area),island_area_m2=island_area,
                        original_discharge_m3s=float(result.edge_q[edge]),main_discharge_m3s=float(trial.edge_q[main_edge]),
                        branch_discharge_m3s=float(trial.edge_q[branch_edge]),downstream_discharge_m3s=float(trial.edge_q[downstream_edge]),
                        split_budget_error_m3s=float(abs(trial.edge_q[edge]-trial.edge_q[main_edge]-trial.edge_q[branch_edge])),
                        merge_budget_error_m3s=float(abs(trial.edge_q[downstream_edge]-trial.edge_q[main_edge]-trial.edge_q[branch_edge])),
                        main_width_m=float(trial.edge_w[main_edge]),branch_width_m=float(trial.edge_w[branch_edge]),
                        branch_level=int(trial.edge_level[branch_edge])))
                    result,paths = trial,trial_paths
                    report['added_loops'] += 1
                    accepted = True
                    break
                if accepted or donor_attempts >= policy.maximum_candidates_per_edge:
                    break
            if accepted or donor_attempts >= policy.maximum_candidates_per_edge:
                break
        if not accepted:
            report['rejected'].append(dict(edge_id=edge,reason='no_safe_split_rejoin_candidate',attempts=donor_attempts))
    report['after'] = _audit(result,split_policy,confluence_policy)
    report['final_crossing_pairs'] = _crossing_pairs(paths)
    report['final_mouth_count'] = len(result.mouth_nodes)
    report['maximum_original_mouth_discharge_change_m3s'] = float(np.max(np.abs(
        result.node_q[graph.mouth_nodes]-graph.node_q[graph.mouth_nodes])))
    report['ok'] = bool(not report['final_crossing_pairs'] and all(row['ok'] for row in report['after'].values())
        and report['maximum_original_mouth_discharge_change_m3s'] <= 1e-9)
    report['diagnosis'] = 'added_local_downstream_rejoining_branches' if report['added_loops'] else 'no_safe_local_loop'
    return result,report
