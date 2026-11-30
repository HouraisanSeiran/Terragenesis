"""Build P5 centerlines and cut-only design beds over the routed channel graph."""
from dataclasses import dataclass
from math import isfinite

import numpy as np
from scipy.interpolate import CubicHermiteSpline
from scipy.ndimage import map_coordinates
from shapely.geometry import LineString, MultiPoint
from shapely.strtree import STRtree

from .channel_geometry import solve_shared_bed
from .pyramid_river_water import DRY_VALLEY, NO_CHANNEL


@dataclass(frozen=True)
class ChannelReach:
    """A directed export reach. Per-station quantities align with points_xz_m."""

    reach_id: str
    channel_class: int
    node_ids: tuple
    points_xz_m: np.ndarray
    bed_m: np.ndarray
    width_m: np.ndarray
    depth_m: np.ndarray
    valley_width_m: np.ndarray
    mean_q_m3_s: np.ndarray
    sinuosity: float
    shape_status: str


@dataclass(frozen=True)
class ChannelRejection:
    reach_ids: tuple
    reason: str


@dataclass(frozen=True)
class PyramidChannelGeometry:
    reaches: tuple
    rejected: tuple


def _reach_chains(receiver, kind):
    source = np.flatnonzero((kind != NO_CHANNEL) & (receiver >= 0))
    target = receiver[source]
    incoming = dict(zip(*np.unique(target, return_counts=True)))
    single_donor = dict(zip(target, source))
    edges = dict(zip(source, target))
    starts = [a for a in source if incoming.get(a, 0) != 1 or kind[a] != kind[single_donor[a]]]
    visited = set()
    for start in starts:
        chain = [start]
        a = start
        while a in edges and a not in visited and kind[a] == kind[start]:
            visited.add(a)
            b = edges[a]
            chain.append(b)
            if incoming[b] != 1:
                break
            a = b
        if len(chain) > 1:
            yield tuple(chain)
    # A component made only of a directed cycle has no normal reach start.
    if len(visited) != len(source):
        raise ValueError("Selected receiver graph contains a cycle")


def _station(points):
    lengths = np.linalg.norm(np.diff(points, axis=0), axis=1)
    if np.any(lengths <= 0.0):
        raise ValueError("Channel edge has coincident endpoint coordinates")
    return np.r_[0.0, np.cumsum(lengths)]


def _sinuosity(points):
    chord = np.linalg.norm(points[-1] - points[0])
    return float(np.sum(np.linalg.norm(np.diff(points, axis=0), axis=1)) / chord)


def _samples(level, field, points, *, nearest=False):
    sampler = getattr(level, "physical_sampler", None)
    if sampler is not None:
        return sampler(field, points, nearest=nearest)
    grid = (points - level.origin_m) / level.spacing_m
    return map_coordinates(field, grid[:, ::-1].T, order=0 if nearest else 1,
                           mode="nearest", prefilter=False)


def _shape(level, points, anchors, station, reference, attrs, raw, eligible, *, max_cut_m):
    """Try a bounded spline and a flow/slope-scaled bend on top of that spline."""
    spacing = level.spacing_m
    width, depth, valley, q = attrs
    if not np.any(valley > 0):
        return points, raw, "routed"
    tangent = np.gradient(anchors, station, axis=0)
    tangent[0] = (anchors[1] - anchors[0]) / (station[1] - station[0])
    tangent[-1] = (anchors[-1] - anchors[-2]) / (station[-1] - station[-2])
    spline = CubicHermiteSpline(station, anchors, tangent)(reference)
    spline_delta = spline - points
    normals = np.gradient(spline, reference, axis=0)[:, ::-1] * [-1.0, 1.0]
    lengths = np.linalg.norm(normals, axis=1)
    normals /= np.maximum(lengths[:, None], 1e-12)
    slope = max(0.0, (raw[0] - raw[-1]) / station[-1])
    flow = q / (q + 100.0)
    envelope = np.sin(np.pi * reference / station[-1]) ** 2
    detour_limit = np.minimum(spacing * .20, np.maximum(valley - width, 0.0) * .5)
    shift = np.minimum(detour_limit, width * .7) * flow * np.clip(1.0 - slope / .002, 0.0, 1.0)
    wave = np.sin(2.0 * np.pi * reference / max(spacing * 2.5, station[-1] / 8.0))
    meander = normals * (envelope * wave * shift)[:, None]
    for delta, label in ((spline_delta + meander, "meandered"), (spline_delta, "smoothed")):
        for strength in (1.0, .5, .25):
            moved = delta * strength
            distance = np.linalg.norm(moved, axis=1)
            if not np.any(distance > 1e-8) or np.any(distance > detour_limit + 1e-8):
                continue
            trial = points + moved
            trial[[0, -1]] = points[[0, -1]]
            if _sinuosity(trial) > 1.8:
                continue
            # Check midpoint as well as each dense station, including the width
            # of the proposed channel where it moved into a neighboring cell.
            mid = (trial[1:] + trial[:-1]) * .5
            station_normal = np.gradient(trial, reference, axis=0)[:, ::-1] * [-1.0, 1.0]
            station_normal /= np.maximum(np.linalg.norm(station_normal, axis=1)[:, None], 1e-12)
            bank = station_normal * (width[:, None] * .5)
            footprint = np.concatenate((trial, mid, trial[1:-1] + bank[1:-1], trial[1:-1] - bank[1:-1]))
            if not np.all(_samples(level, eligible, footprint, nearest=True)):
                continue
            # Both endpoints use the exact original nodal elevation shared
            # with every incident reach; sample only the interior detour.
            trial_raw = raw.copy()
            try:
                trial_raw[1:-1] = _samples(level, level.bed_m, trial[1:-1])
            except ValueError:
                if getattr(level, "physical_sampler", None) is None:
                    raise
                continue
            if np.any(trial_raw - raw + depth > max_cut_m):
                continue
            status = label if np.any(meander) else "smoothed"
            return trial, trial_raw, status
    return points, raw, "routed_shape_refused"


def _crossing_detours(reaches):
    """Test moves against both versions so independent rollbacks are safe."""
    moved = [i for i, (_, _, _, base, trial, _, _, _) in enumerate(reaches)
             if not np.array_equal(base, trial)]
    if not moved:
        return set()
    lines = [LineString(reach[3]) for reach in reaches]
    owners = list(range(len(reaches)))
    trials = {i: LineString(reaches[i][4]) for i in moved}
    lines.extend(trials.values())
    owners.extend(trials)
    tree = STRtree(lines)
    refused = set()
    for i, trial in trials.items():
        if not trial.is_simple:
            refused.add(i)
            continue
        ends = {tuple(reaches[i][3][0]), tuple(reaches[i][3][-1])}
        for slot in tree.query(trial, predicate="intersects"):
            j = owners[slot]
            if i == j:
                continue
            common = ends & {tuple(reaches[j][3][0]), tuple(reaches[j][3][-1])}
            if not common or not trial.intersection(lines[slot]).equals(MultiPoint(sorted(common))):
                refused.add(i)
                break
    return refused


def _fit(raw, depth, arcs, max_cut_m):
    bed, component, reasons = solve_shared_bed(raw - depth, arcs, max_cut_m=max_cut_m)
    exceeds = np.unique(component[np.isfinite(bed) & (raw - bed > max_cut_m + 1e-8)])
    for cid in exceeds:
        reasons[cid] = "total_cut_cap"
    return bed, component, reasons


def build_pyramid_channel_geometry(level, mesh, water, *, valley_mask=None, max_cut_m=80.0, sampler=None):
    """Export bounded reaches from CandidateWaterYear without rerouting.

    Every original reach endpoint, including class changes and junctions, stays
    fixed. Cubic smoothing and meanders are admitted inside the sampled valley
    corridor and only if the whole connected bed fits the excavation cap. A
    refusal falls back to the routed line or is reported if that bed also fails.
    A result is a continuous piecewise linear centerline bed for subsequent
    local section carving; it does not mutate the supplied DEM or model flow.
    """
    if sampler is not None:
        from types import SimpleNamespace
        level = SimpleNamespace(bed_m=level.bed_m, land=level.land, origin_m=level.origin_m, spacing_m=level.spacing_m, physical_sampler=sampler)
    if not isfinite(max_cut_m) or max_cut_m <= 0.0:
        raise ValueError("Maximum cut must be finite and positive")
    if getattr(mesh, "period_x_m", None):
        raise ValueError("Channel export needs a non-wrapping window")
    raw = np.asarray(level.bed_m)
    eligible = np.array(level.land, dtype=bool, copy=True)
    if valley_mask is not None:
        eligible &= np.asarray(valley_mask, dtype=bool).reshape(raw.shape)
    eligible &= np.asarray(water.wet_months).reshape(raw.shape) < 6
    rec = np.asarray(water.receiver).reshape(-1)
    kind = np.asarray(water.channel_class).reshape(-1)
    x = np.asarray(mesh.node_x_m).reshape(-1)
    z = np.asarray(mesh.node_z_m).reshape(-1)
    fields = [np.asarray(v).reshape(-1) for v in (
        water.width_m, water.depth_m, water.valley_width_m, water.mean_q_m3_s)]
    if (any(v.size != raw.size for v in (x, z, rec, kind, *fields)) or
            np.any((rec < -1) | (rec >= raw.size))):
        raise ValueError("Terrain, mesh and routed channel grids must agree")

    reaches, arcs = [], []
    baseline, detour, depth = [], [], []
    junctions = {}
    for chain in _reach_chains(rec, kind):
        nodes = np.array(chain)
        anchors = np.column_stack((x[nodes], z[nodes]))
        node_station = _station(anchors)
        intervals = np.maximum(1, np.ceil(np.diff(node_station) / (level.spacing_m / 8.0)).astype(int))
        station = np.r_[np.concatenate([
            np.linspace(a, b, n, endpoint=False)
            for a, b, n in zip(node_station[:-1], node_station[1:], intervals)]), node_station[-1]]
        points = np.column_stack([np.interp(station, node_station, axis) for axis in anchors.T])
        points[[0, -1]] = anchors[[0, -1]]
        attrs = np.array([np.interp(station, node_station, field[nodes]) for field in fields])
        klass = int(kind[nodes[0]])
        if klass == DRY_VALLEY:
            attrs[:3] = 0.0
        if getattr(level, "physical_sampler", None) is not None:
            # Routed baseline is certified mesh edges: exact P1 edge trace.
            # Qhull may choose the unsupported hull-side simplex on the edge.
            source = np.interp(station, node_station, raw.ravel()[nodes])
        else:
            source = _samples(level, raw, points)
        source[[0, -1]] = raw.ravel()[nodes[[0, -1]]]
        candidate, candidate_source, status = _shape(
            level, points, anchors, node_station, station, attrs, source, eligible, max_cut_m=max_cut_m)
        ids = []
        for sample, value in enumerate(source):
            terminal = chain[0] if sample == 0 else chain[-1] if sample == len(source) - 1 else None
            token = junctions.get(terminal)
            if token is None:
                token = len(depth)
                baseline.append(value)
                detour.append(candidate_source[sample])
                depth.append(attrs[1, sample])
                if terminal is not None:
                    junctions[terminal] = token
            else:
                depth[token] = max(depth[token], attrs[1, sample])
            ids.append(token)
        arcs.extend(zip(ids[:-1], ids[1:]))
        start, end = anchors[0], anchors[-1]
        reach_id = f"{level.spacing_m:g}:{start[0]:.8f},{start[1]:.8f}>{end[0]:.8f},{end[1]:.8f}"
        reaches.append((reach_id, klass, chain, points, candidate, attrs, status, np.asarray(ids)))

    if not reaches:
        return PyramidChannelGeometry((), ())
    baseline, detour, depth = (np.asarray(v) for v in (baseline, detour, depth))
    for i in sorted(_crossing_detours(reaches)):
        reach_id, klass, chain, points, _, attrs, _, ids = reaches[i]
        detour[ids] = baseline[ids]
        reaches[i] = (reach_id, klass, chain, points, points, attrs, "routed_crossing_refused", ids)
    bed, components, reasons = _fit(detour, depth, arcs, max_cut_m)
    fallback = np.array([reason != "accepted" for reason in reasons])
    if fallback.any() and np.any(detour != baseline):
        fallback_samples = fallback[components]
        detour[fallback_samples] = baseline[fallback_samples]
        bed, components, reasons = _fit(detour, depth, arcs, max_cut_m)
    result, rejected = [], {}
    for reach_id, klass, chain, points, candidate, attrs, status, ids in reaches:
        component = components[ids[0]]
        if reasons[component] != "accepted":
            rejected.setdefault(component, []).append(reach_id)
            continue
        if fallback[component] and not np.array_equal(points, candidate):
            status = "routed_shape_cut_refused"
        elif not fallback[component]:
            points = candidate
        reach_bed = bed[ids]
        for field in (points, reach_bed, attrs):
            field.flags.writeable = False
        result.append(ChannelReach(reach_id, klass, chain, points, reach_bed, *attrs,
                                   _sinuosity(points), status))
    failures = tuple(ChannelRejection(tuple(rejected[cid]), reasons[cid]) for cid in sorted(rejected))
    return PyramidChannelGeometry(tuple(result), failures)
