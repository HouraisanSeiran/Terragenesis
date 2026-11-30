"""Shared physical design-node profile for candidate display channels."""

from collections import deque
from collections import OrderedDict

import numpy as np

_PROFILE_CACHE = OrderedDict()


def cached_shared_design_profiles(lines):
    """Reuse profiles of immutable frozen vector lists; retain at most four views."""
    key = id(lines)
    cached = _PROFILE_CACHE.get(key)
    if cached is not None and cached[0] is lines:
        _PROFILE_CACHE.move_to_end(key)
        return cached[1]
    result = shared_design_profiles(lines)
    _PROFILE_CACHE[key] = (lines, result)
    if len(_PROFILE_CACHE) > 4:
        _PROFILE_CACHE.popitem(last=False)
    return result

def shared_design_profiles(lines):
    """Resolve shared node heights once and propagate cut-only downstream.

    Only shared endpoint IDs are hard anchors. Interior stations can be moved
    by the bounded centerline curve, so their original IDs are not merged.
    This changes display values only; actual P5 design arrays stay immutable.
    """
    heights, outgoing, indegree, keys_by_line = {}, {}, {}, []
    shared_values = {}
    for index, line in enumerate(lines):
        points = np.asarray(line['points_xz_m'], float)
        bed = np.asarray(line['design_bed_m'], float)
        ids = line['shared_node_ids']
        if len(ids) != len(points) or bed.shape != (len(points),) or not np.isfinite(bed).all():
            raise ValueError('Matching actual station design bed and shared node IDs required')
        keys = []
        for station, (node, value) in enumerate(zip(ids, bed)):
            shared = node is not None and station in (0, len(points) - 1)
            key = ('shared', int(node)) if shared else ('private', index, station)
            keys.append(key)
            heights[key] = min(heights.get(key, float('inf')), float(value))
            outgoing.setdefault(key, set())
            indegree.setdefault(key, 0)
            if shared:
                shared_values.setdefault(key, []).append(float(value))
        for upstream, downstream in zip(keys[:-1], keys[1:]):
            if upstream != downstream and downstream not in outgoing[upstream]:
                outgoing[upstream].add(downstream)
                indegree[downstream] += 1
        keys_by_line.append(keys)
    queue = deque(key for key, degree in indegree.items() if degree == 0)
    visited = 0
    while queue:
        key = queue.popleft()
        visited += 1
        for downstream in outgoing[key]:
            heights[downstream] = min(heights[downstream], heights[key])
            indegree[downstream] -= 1
            if indegree[downstream] == 0:
                queue.append(downstream)
    if visited != len(heights):
        raise ValueError('Directed shared design-node graph contains a cycle')
    return [np.array([heights[key] for key in keys]) for keys in keys_by_line], dict(
        shared_nodes=len(shared_values), inconsistent_design_nodes=sum(
            max(values) != min(values) for values in shared_values.values()),
        physical_bed_modified=False)
