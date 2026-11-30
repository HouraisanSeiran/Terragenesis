"""Source-constrained swept river sections in local metric (u, v) coordinates.

Physical widths remain metres even when narrower than a DEM cell. A separate
four-connected cell traversal represents those channels on the saved raster;
its area must not be interpreted as a hydraulic width or excavation estimate
at finer resolution. This constructs a declared bed, not a hydraulic solution.
"""

import heapq
from dataclasses import asdict, dataclass

import numpy as np
from scipy import ndimage as ndi

from terrain_pipeline.delta_network_admission import edge_points


JUNCTION_WIDTH_ALGORITHM = "shared-main-directed-junction-width-v2"
# The raster coverage pass traverses station-resampled segments because the sweep
# needs one sample per station. That resampling can step past a grid corner that
# the declared polyline actually clips, leaving that cell unrepresented. The raw
# polyline is therefore traversed too, under the same coverage-only rules.
ORIGINAL_POLYLINE_SUPPORT = "raw-vertex-four-connected-coverage-v1"


@dataclass(frozen=True)
class JunctionWidthPolicy:
    """Local metre-space transitions; allocated ends never exceed nominal width."""

    transition_widths: float = 4.0
    minimum_transition_m: float = 120.0
    maximum_reach_fraction: float = 0.4
    maximum_width_gradient: float = 0.25
    minimum_alignment_cosine: float = 0.5
    discharge_width_exponent: float = 0.5

    def __post_init__(self):
        values = np.asarray(list(asdict(self).values()), float)
        if (not np.isfinite(values).all() or np.any(values <= 0)
                or self.maximum_reach_fraction >= 0.5
                or self.minimum_alignment_cosine > 1 or self.discharge_width_exponent > 1):
            raise ValueError("invalid junction width policy")


def _smoothstep(value):
    value = np.clip(value, 0.0, 1.0)
    return value * value * (3.0 - 2.0 * value)


def _sample(spec, field, points, order=1):
    indices = (np.asarray(points) - [spec.u0_m, spec.v0_m]) / spec.spacing_m - 0.5
    return ndi.map_coordinates(field, indices.T, order=order, mode="nearest")


def _stations(points, step_m):
    lengths = np.linalg.norm(np.diff(points, axis=0), axis=1)
    if np.any(lengths <= 0.0):
        raise ValueError("river centreline contains duplicate points")
    distance = np.r_[0.0, np.cumsum(lengths)]
    stations = np.linspace(0.0, distance[-1], max(2, int(np.ceil(distance[-1] / step_m)) + 1))
    positions = np.column_stack([np.interp(stations, distance, points[:, axis]) for axis in (0, 1)])
    tangent = np.gradient(positions, axis=0)
    tangent /= np.linalg.norm(tangent, axis=1)[:, None]
    normal = np.column_stack([-tangent[:, 1], tangent[:, 0]])
    return stations, positions, normal


def _topological_nodes(node_count, edge_from, edge_to):
    outgoing = [[] for _ in range(node_count)]
    indegree = np.bincount(edge_to, minlength=node_count)
    for edge, node in enumerate(edge_from):
        outgoing[node].append(edge)
    ready = list(np.flatnonzero(indegree == 0))
    heapq.heapify(ready)
    order = []
    while ready:
        node = heapq.heappop(ready)
        order.append(node)
        for edge in outgoing[node]:
            target = edge_to[edge]
            indegree[target] -= 1
            if indegree[target] == 0:
                heapq.heappush(ready, int(target))
    if len(order) != node_count:
        raise ValueError("river sections require a directed acyclic graph")
    return order, outgoing


def _junction_profile(distance, nominal, start, end):
    # Limit blending so a small distributary never inherits its parent's width.
    transition = min(max(3.0 * nominal, 120.0), 0.4 * distance[-1])
    start = np.clip(start, 0.8 * nominal, 1.2 * nominal)
    end = np.clip(end, 0.8 * nominal, 1.2 * nominal)
    return (
        nominal
        + (start - nominal) * (1.0 - _smoothstep(distance / transition))
        + (end - nominal) * (1.0 - _smoothstep((distance[-1] - distance) / transition))
    )


def _allocate_width(capacities, discharge, budget):
    """Allocate projected width by Q, redistributing shares at nominal caps."""
    allocation = np.zeros(len(capacities))
    active = np.ones(len(capacities), dtype=bool)
    remaining = float(budget)
    for _ in range(len(capacities)):
        shares = remaining * discharge[active] / discharge[active].sum()
        saturated = shares >= capacities[active]
        indices = np.flatnonzero(active)
        if not saturated.any():
            allocation[indices] = shares
            break
        filled = indices[saturated]
        allocation[filled] = capacities[filled]
        remaining = max(0.0, remaining - float(capacities[filled].sum()))
        active[filled] = False
        if not active.any():
            break
    return allocation


def _directed_width_targets(graph, widths, outgoing, policy):
    discharge = np.asarray(graph.edge_q, float)
    if (discharge.shape != widths.shape or not np.isfinite(discharge).all()
            or np.any(discharge <= 0)):
        raise ValueError("junction width allocation requires positive finite edge Q")
    incoming = [[] for _ in graph.node_uv]
    for edge, node in enumerate(graph.edge_to):
        incoming[node].append(edge)
    targets = {}
    nodes = []
    for node, outlets in enumerate(outgoing):
        inlets = incoming[node]
        if not inlets or not outlets or max(len(inlets), len(outlets)) < 2:
            continue
        reference = max(outlets, key=lambda edge: (discharge[edge], -edge))
        path = np.asarray(edge_points(graph, reference), float)
        direction = path[1] - path[0]
        direction /= np.linalg.norm(direction)
        sides = []
        for edges, endpoint in ((inlets, "end"), (outlets, "start")):
            alignments = []
            for edge in edges:
                path = np.asarray(edge_points(graph, edge), float)
                tangent = path[-1] - path[-2] if endpoint == "end" else path[1] - path[0]
                tangent /= np.linalg.norm(tangent)
                alignments.append(max(float(tangent @ direction), policy.minimum_alignment_cosine))
            alignments = np.asarray(alignments)
            sides.append((edges, endpoint, alignments, widths[edges] * alignments))
        # The narrower projected side sets the shared cross-flow budget.
        # No circular node width or enlargement of a minor arm is introduced.
        budget = min(float(side[3].sum()) for side in sides)
        node_report = dict(node_id=int(node), reference_edge_id=int(reference),
            downstream_tangent_uv=direction.tolist(), projected_width_budget_m=budget,
            incoming_q_m3_s=float(discharge[inlets].sum()), outgoing_q_m3_s=float(discharge[outlets].sum()),
            incoming_edges=list(map(int, inlets)), outgoing_edges=list(map(int, outlets)))
        nodes.append(node_report)
        for edges, endpoint, alignments, capacities in sides:
            weights = discharge[edges] ** policy.discharge_width_exponent
            projected = _allocate_width(capacities, weights, budget)
            for edge, alignment, allocated, weight in zip(edges, alignments, projected, weights):
                targets[edge, endpoint] = dict(node_id=int(node), reference_edge_id=int(reference),
                    target_width_m=float(min(widths[edge], allocated / alignment)),
                    nominal_width_m=float(widths[edge]), alignment_cosine=float(alignment),
                    projected_target_width_m=float(allocated), projected_width_budget_m=budget,
                    q_fraction=float(discharge[edge] / discharge[edges].sum()),
                    width_weight_fraction=float(weight / weights.sum()),
                    downstream_tangent_uv=direction.tolist())
        main_incoming = max(inlets, key=lambda edge: (discharge[edge], -edge))
        main_outgoing = reference
        main_width = min(widths[main_incoming], widths[main_outgoing],
            targets[main_incoming, "end"]["target_width_m"],
            targets[main_outgoing, "start"]["target_width_m"])
        node_report.update(main_incoming_edge_id=int(main_incoming),
            main_outgoing_edge_id=int(main_outgoing), main_shared_width_m=float(main_width))
        for edges, endpoint, _, _ in sides:
            main_edge = main_incoming if endpoint == "end" else main_outgoing
            for edge in edges:
                target = targets[edge, endpoint]
                target.update(main_flow=bool(edge == main_edge),
                    main_incoming_edge_id=int(main_incoming), main_outgoing_edge_id=int(main_outgoing),
                    main_shared_width_m=float(main_width),
                    pre_shared_target_width_m=target["target_width_m"],
                    pre_shared_projected_target_width_m=target["projected_target_width_m"])
                if edge == main_edge:
                    target["target_width_m"] = float(main_width)
                    target["projected_target_width_m"] = float(main_width * target["alignment_cosine"])
    return targets, nodes


def _directed_width_profile(distance, nominal, start, end, edge, targets, policy):
    length = float(distance[-1])
    ends = {}
    for endpoint, legacy_target in (("start", start), ("end", end)):
        allocation = targets.get((edge, endpoint))
        target = float(np.clip(legacy_target, 0.8 * nominal, 1.2 * nominal))
        requested = max(3.0 * nominal, 120.0)
        fraction = 0.4
        if allocation is not None:
            target = allocation["target_width_m"]
            requested = max(policy.minimum_transition_m,
                policy.transition_widths * max(nominal, allocation["projected_width_budget_m"]),
                1.5 * abs(target - nominal) / policy.maximum_width_gradient)
            fraction = policy.maximum_reach_fraction
        transition = min(requested, fraction * length)
        ends[endpoint] = dict(junction=allocation is not None, target_width_m=target,
            transition_length_m=float(transition), requested_transition_length_m=float(requested),
            limited_by_reach_length=bool(transition < requested),
            maximum_width_gradient=float(1.5 * abs(target - nominal) / transition),
            **({"allocation": allocation} if allocation is not None else {}))
    width = (nominal
        + (ends["start"]["target_width_m"] - nominal)
          * (1.0 - _smoothstep(distance / ends["start"]["transition_length_m"]))
        + (ends["end"]["target_width_m"] - nominal)
          * (1.0 - _smoothstep((length - distance) / ends["end"]["transition_length_m"])))
    return width, dict(algorithm=JUNCTION_WIDTH_ALGORITHM, start=ends["start"], end=ends["end"],
        measured_maximum_width_gradient=float(np.max(np.abs(np.diff(width) / np.diff(distance)))))


def _share_main_actual_sections(profiles, nodes):
    """Share protected-bank contractions without enlarging either main reach."""
    for profile in profiles:
        for side in ("left", "right"):
            field = side + "_half_width_m"
            profile["pre_shared_" + field] = profile[field].copy()
    for node in nodes:
        incoming = profiles[node["main_incoming_edge_id"]]
        outgoing = profiles[node["main_outgoing_edge_id"]]
        shared = {side: min(incoming["pre_shared_" + side + "_half_width_m"][-1],
                            outgoing["pre_shared_" + side + "_half_width_m"][0])
                  for side in ("left", "right")}
        actual = float(shared["left"] + shared["right"])
        node.update(actual_main_shared_width_m=actual,
            actual_main_left_half_width_m=float(shared["left"]),
            actual_main_right_half_width_m=float(shared["right"]))
        for profile, endpoint, index in ((incoming, "end", -1), (outgoing, "start", 0)):
            diagnostic = profile["junction_width"][endpoint]
            distance = profile["distance_m"]
            local_distance = distance[-1] - distance if endpoint == "end" else distance
            blend = 1.0 - _smoothstep(local_distance / diagnostic["transition_length_m"])
            original = {side: float(profile["pre_shared_" + side + "_half_width_m"][index])
                        for side in ("left", "right")}
            diagnostic.update(pre_shared_actual_width_m=original["left"] + original["right"],
                pre_shared_left_half_width_m=original["left"],
                pre_shared_right_half_width_m=original["right"], main_shared_actual_width_m=actual,
                shared_left_half_width_m=float(shared["left"]),
                shared_right_half_width_m=float(shared["right"]))
            for side in ("left", "right"):
                field = side + "_half_width_m"
                profile[field] = np.maximum(0.0,
                    profile[field] - (original[side] - shared[side]) * blend)
    for profile in profiles:
        profile["actual_width_m"] = profile["left_half_width_m"] + profile["right_half_width_m"]


def _cell_path(spec, start, end, surface, protected):
    """Traverse intersected cells, resolving exact corners to four-connectivity."""
    origin = np.array([spec.u0_m, spec.v0_m])
    first = (start - origin) / spec.spacing_m
    delta = (end - start) / spec.spacing_m
    cell = np.floor(first).astype(int)
    target = np.floor(first + delta).astype(int)
    step = np.sign(delta).astype(int)
    crossing = np.full(2, np.inf)
    stride = np.full(2, np.inf)
    for axis in (0, 1):
        if step[axis]:
            boundary = cell[axis] + (step[axis] > 0)
            crossing[axis] = (boundary - first[axis]) / delta[axis]
            stride[axis] = 1.0 / abs(delta[axis])
    result = [(tuple(cell), 0.0)]
    while np.any(cell != target):
        axes = [int(np.argmin(crossing))]
        if abs(crossing[0] - crossing[1]) < 1e-10:
            def obstruction(axis):
                candidate = cell.copy()
                candidate[axis] += step[axis]
                row, col = candidate
                if not (0 <= row < spec.nu and 0 <= col < spec.nv) or protected[row, col]:
                    return np.inf
                return surface[row, col]
            axes = sorted((0, 1), key=obstruction)
        for axis in axes:
            if cell[axis] == target[axis]:
                continue
            fraction = float(np.clip(crossing[axis], 0.0, 1.0))
            cell[axis] += step[axis]
            crossing[axis] += stride[axis]
            result.append((tuple(cell), fraction))
    return result


def rasterize_channels(
    spec, surface, source_bed, source_ocean, graph, *, protected_elevation_m=45.0, freeboard_m=0.8,
    lowland_excavation_ceiling_m=12.0, junction_width_policy=None,
):
    """Return bed, channel mask, actual stage/depth, physical width and audit.

    Source land at or above ``protected_elevation_m`` is immutable. Sections
    contract against that land and against banks above their local clearance.
    Unrepresentable centreline crossings are reported rather than excavated.
    The water stage is a filtered valley profile, shared at graph junctions
    and non-increasing along every directed reach, with sea-level mouths.
    Reconstructable lowland up to ``lowland_excavation_ceiling_m`` can be cut
    without raising that stage; higher ground needs actual bank clearance.
    An explicit JunctionWidthPolicy allocates only split/merge endpoint widths
    by discharge and actual downstream direction, with bounded smooth tapers
    and shared main-flow sections. Overlapping reach sweeps join the banks
    without hard node planes. None preserves the historical sweep.
    """
    surface = np.asarray(surface, dtype=float)
    source_bed = np.asarray(source_bed, dtype=float)
    source_ocean = np.asarray(source_ocean, dtype=bool)
    shape = (spec.nu, spec.nv)
    if (
        surface.shape != shape or source_bed.shape != shape or source_ocean.shape != shape
        or not np.isfinite(surface).all() or not np.isfinite(source_bed).all()
        or not np.isfinite([spec.spacing_m, freeboard_m, protected_elevation_m,
                            lowland_excavation_ceiling_m]).all()
        or spec.spacing_m <= 0.0 or freeboard_m < 0.0
        or not 0 <= lowland_excavation_ceiling_m < protected_elevation_m
    ):
        raise ValueError("matching finite source/surface grids and valid metric parameters required")
    edge_from = np.asarray(graph.edge_from, dtype=int)
    edge_to = np.asarray(graph.edge_to, dtype=int)
    widths = np.asarray(graph.edge_w, dtype=float)
    depths = np.asarray(graph.edge_h, dtype=float)
    node_count = len(graph.node_uv)
    if (
        edge_from.shape != edge_to.shape or widths.shape != edge_from.shape
        or depths.shape != edge_from.shape or not len(widths)
        or not np.isfinite(np.r_[widths, depths]).all() or np.any(widths <= 0) or np.any(depths <= 0)
        or np.any(edge_from < 0) or np.any(edge_to < 0)
        or np.any(edge_from >= node_count) or np.any(edge_to >= node_count)
    ):
        raise ValueError("finite positive channel dimensions and valid graph nodes required")
    order, outgoing = _topological_nodes(node_count, edge_from, edge_to)
    protected = (~source_ocean) & (source_bed >= protected_elevation_m)
    incident = [[] for _ in range(node_count)]
    for edge, (start, end) in enumerate(zip(edge_from, edge_to)):
        incident[start].append(edge)
        incident[end].append(edge)
    node_width = np.array([np.median(widths[edges]) if edges else 0.0 for edges in incident])
    node_depth = np.array([np.median(depths[edges]) if edges else 0.0 for edges in incident])
    width_targets, junction_width_nodes = {}, []
    if junction_width_policy is not None:
        if not isinstance(junction_width_policy, JunctionWidthPolicy):
            raise ValueError("junction_width_policy must be a JunctionWidthPolicy or None")
        width_targets, junction_width_nodes = _directed_width_targets(graph, widths, outgoing, junction_width_policy)
    profiles = []
    node_stage = np.full(node_count, np.inf)
    for edge in range(len(widths)):
        points = np.asarray(edge_points(graph, edge), dtype=float)
        if points.ndim != 2 or points.shape[1] != 2 or len(points) < 2 or not np.isfinite(points).all():
            raise ValueError("finite centreline polylines required")
        # Bound section interpolation in physical metres as well as pixels;
        # coarse rasters must still resolve a 120 m junction transition.
        distance, positions, normal = _stations(points, min(spec.spacing_m * 0.45, 18.0))
        start, end = edge_from[edge], edge_to[edge]
        width = _junction_profile(distance, widths[edge], node_width[start], node_width[end])
        width_diagnostic = None
        if junction_width_policy is not None:
            width, width_diagnostic = _directed_width_profile(distance, widths[edge],
                node_width[start], node_width[end], edge, width_targets, junction_width_policy)
        depth = _junction_profile(distance, depths[edge], node_depth[start], node_depth[end])
        # A low cross-valley quantile prevents an adjacent hill from raising
        # the channel stage. This never averages a high bank into the river.
        offsets = np.linspace(-0.5, 0.5, max(9, int(np.ceil(width.max() / (0.4 * spec.spacing_m))) + 1))
        probes = positions[:, None, :] + normal[:, None, :] * width[:, None, None] * offsets[None, :, None]
        # The DEM is cell-centred: do not bilinearly smear a cliff into its
        # low neighbouring cell before determining the river's water level.
        sampled = _sample(spec, surface, probes.reshape(-1, 2), order=0).reshape(probes.shape[:2])
        valley = np.minimum(_sample(spec, surface, positions, order=0), np.quantile(sampled, 0.2, axis=1))
        raw_stage = np.maximum(valley - freeboard_m, 0.0)
        sigma = max(1.0, min(widths[edge], 3.0 * spec.spacing_m) / (distance[1] - distance[0]))
        raw_stage = ndi.gaussian_filter1d(ndi.minimum_filter1d(raw_stage, size=3), sigma, mode="nearest")
        node_stage[start] = min(node_stage[start], raw_stage[0])
        node_stage[end] = min(node_stage[end], raw_stage[-1])
        profiles.append(dict(distance_m=distance, uv_m=positions, normal=normal, width_m=width,
                             design_depth_m=depth, raw_stage_m=raw_stage))
        if width_diagnostic is not None:
            profiles[-1]["junction_width"] = width_diagnostic
    node_stage[~np.isfinite(node_stage)] = 0.0
    node_stage[np.asarray(graph.mouth_nodes, dtype=int)] = 0.0
    for node in order:
        for edge in outgoing[node]:
            node_stage[edge_to[edge]] = min(node_stage[edge_to[edge]], node_stage[node],
                                           float(profiles[edge]["raw_stage_m"].min()))

    bed = surface.copy()
    stage = np.full(shape, np.inf)
    physical_width = np.zeros(shape)
    channel = np.zeros(shape, dtype=bool)
    coverage_only = np.zeros(shape, dtype=bool)
    physical_coverage = np.zeros(shape, dtype=bool)
    represented_centreline = np.zeros(shape, dtype=bool)
    edge_reports = []
    for edge, profile in enumerate(profiles):
        distance = profile["distance_m"]
        positions = profile["uv_m"]
        width = profile["width_m"]
        depth = profile["design_depth_m"]
        water_stage = np.minimum.accumulate(np.minimum(profile.pop("raw_stage_m"), node_stage[edge_from[edge]]))
        transition = min(max(3.0 * widths[edge], 120.0), distance[-1])
        water_stage -= (water_stage[-1] - node_stage[edge_to[edge]]) * _smoothstep(
            (distance - (distance[-1] - transition)) / transition
        )
        profile["stage_m"] = water_stage
        clearance = np.maximum(water_stage + freeboard_m + np.maximum(1.5, 0.5 * depth),
                               lowland_excavation_ceiling_m)
        half_widths = []
        for side in (-1.0, 1.0):
            fractions = np.linspace(0.0, 1.0, max(9, int(np.ceil(width.max() / (0.8 * spec.spacing_m))) + 1))
            probes = positions[:, None, :] + side * profile["normal"][:, None, :] * width[:, None, None] * 0.5 * fractions[None, :, None]
            values = _sample(spec, surface, probes.reshape(-1, 2), order=0).reshape(probes.shape[:2])
            hard = _sample(spec, protected, probes.reshape(-1, 2), order=0).reshape(values.shape)
            inside = np.all((probes >= [spec.u0_m, spec.v0_m]) &
                            (probes < [spec.u0_m + spec.nu * spec.spacing_m, spec.v0_m + spec.nv * spec.spacing_m]), axis=2)
            allowed = (values <= clearance[:, None]) & ~hard & inside
            contiguous = np.cumprod(allowed, axis=1).astype(bool)
            extent = (contiguous * fractions).max(axis=1) * 0.5 * width
            half_widths.append(extent)
        left, right = half_widths
        actual_width = left + right
        profile["left_half_width_m"] = left
        profile["right_half_width_m"] = right
        profile["actual_width_m"] = actual_width
    if junction_width_policy is not None:
        _share_main_actual_sections(profiles, junction_width_nodes)
    for edge, profile in enumerate(profiles):
        distance = profile["distance_m"]
        positions = profile["uv_m"]
        width = profile["width_m"]
        depth = profile["design_depth_m"]
        water_stage = profile["stage_m"]
        left, right = profile["left_half_width_m"], profile["right_half_width_m"]
        actual_width = profile["actual_width_m"]
        if junction_width_policy is not None:
            diagnostic = profile["junction_width"]
            diagnostic["start"]["actual_width_m"] = float(actual_width[0])
            diagnostic["end"]["actual_width_m"] = float(actual_width[-1])
            diagnostic["measured_actual_maximum_width_gradient"] = float(
                np.max(np.abs(np.diff(actual_width) / np.diff(distance))))
        blocked_cells = set()
        represented_cells = set()

        def apply_cells(rows, cols, local_stage, local_depth, local_width, fraction, coverage):
            valid = ~protected[rows, cols]
            valid &= surface[rows, cols] <= np.maximum(
                local_stage + freeboard_m + np.maximum(1.5, 0.5 * local_depth), lowland_excavation_ceiling_m
            )
            valid &= local_width > 0.0
            rows, cols = rows[valid], cols[valid]
            if not len(rows):
                return
            local_stage, local_depth = local_stage[valid], local_depth[valid]
            proposed = local_stage - local_depth * np.maximum(1.0 - fraction[valid] ** 4, 0.12)
            wins = (proposed < bed[rows, cols]) | ~channel[rows, cols]
            bed[rows, cols] = np.minimum(bed[rows, cols], proposed)
            stage[rows, cols] = np.minimum(stage[rows, cols], local_stage)
            physical_width[rows[wins], cols[wins]] = local_width[valid][wins]
            channel[rows, cols] = True
            if coverage:
                coverage_only[rows, cols] = True
            else:
                physical_coverage[rows, cols] = True

        for station in range(len(positions) - 1):
            start, end = positions[station:station + 2]
            vector = end - start
            squared_length = float(vector @ vector)
            reach_width = max(left[station:station + 2].max(), right[station:station + 2].max())
            lower = np.floor((np.minimum(start, end) - reach_width - [spec.u0_m, spec.v0_m]) / spec.spacing_m).astype(int)
            upper = np.floor((np.maximum(start, end) + reach_width - [spec.u0_m, spec.v0_m]) / spec.spacing_m).astype(int) + 1
            row0, col0 = np.maximum(lower, 0)
            row1, col1 = np.minimum(upper, shape)
            if row1 > row0 and col1 > col0 and reach_width > 0:
                rows, cols = np.meshgrid(np.arange(row0, row1), np.arange(col0, col1), indexing="ij")
                centres = np.stack([spec.u0_m + (rows + 0.5) * spec.spacing_m,
                                    spec.v0_m + (cols + 0.5) * spec.spacing_m], axis=-1)
                projection = np.clip(((centres - start) @ vector) / squared_length, 0.0, 1.0)
                offset = centres - (start + projection[..., None] * vector)
                lateral = vector[0] * offset[..., 1] - vector[1] * offset[..., 0]
                interpolate = lambda values: values[station] + projection * (values[station + 1] - values[station])
                half = np.where(lateral < 0, interpolate(left), interpolate(right))
                radial = np.linalg.norm(offset, axis=-1)
                inside = (radial < half) & (half > 0.0)
                apply_cells(rows[inside], cols[inside], interpolate(water_stage)[inside], interpolate(depth)[inside],
                            interpolate(actual_width)[inside], (radial / np.maximum(half, 1e-12))[inside], False)
            # Traversal is raster coverage only; it never increases physical width.
            for (row, col), projection in _cell_path(spec, start, end, surface, protected):
                if not (0 <= row < spec.nu and 0 <= col < spec.nv):
                    blocked_cells.add((row, col))
                    continue
                interpolate = lambda values: values[station] + projection * (values[station + 1] - values[station])
                local_stage, local_depth = interpolate(water_stage), interpolate(depth)
                local_width = interpolate(actual_width)
                limit = max(local_stage + freeboard_m + max(1.5, 0.5 * local_depth), lowland_excavation_ceiling_m)
                if protected[row, col] or surface[row, col] > limit or local_width <= 0:
                    blocked_cells.add((row, col))
                    continue
                represented_cells.add((row, col))
                apply_cells(np.array([row]), np.array([col]), np.array([local_stage]), np.array([local_depth]),
                            np.array([local_width]), np.array([0.0]), True)
                represented_centreline[row, col] = True
        # Station resampling can step past a corner that the declared polyline
        # clips, so traverse the raw vertices under the identical coverage rules.
        # This widens neither physical width nor excavation, and a blocked raw
        # vertex cell is still recorded as blocked rather than forced through.
        raw_points = np.asarray(edge_points(graph, edge), dtype=float)
        raw_distance = np.r_[0.0, np.cumsum(np.linalg.norm(np.diff(raw_points, axis=0), axis=1))]
        for start, end, arc_start, arc_end in zip(
                raw_points[:-1], raw_points[1:], raw_distance[:-1], raw_distance[1:]):
            for (row, col), projection in _cell_path(spec, start, end, surface, protected):
                cell = (row, col)
                if not (0 <= row < spec.nu and 0 <= col < spec.nv):
                    blocked_cells.add(cell)
                    continue
                station_arc = arc_start + projection * (arc_end - arc_start)
                local_stage = float(np.interp(station_arc, distance, water_stage))
                local_depth = float(np.interp(station_arc, distance, depth))
                local_width = float(np.interp(station_arc, distance, actual_width))
                limit = max(local_stage + freeboard_m + max(1.5, 0.5 * local_depth),
                            lowland_excavation_ceiling_m)
                if protected[row, col] or surface[row, col] > limit or local_width <= 0:
                    blocked_cells.add(cell)
                    continue
                represented_cells.add(cell)
                apply_cells(np.array([row]), np.array([col]), np.array([local_stage]),
                            np.array([local_depth]), np.array([local_width]), np.array([0.0]), True)
                represented_centreline[row, col] = True
        blocked_cells.difference_update(represented_cells)
        edge_reports.append(dict(
            edge=int(edge), section_count=int(len(distance)),
            contracted_section_count=int(np.count_nonzero(actual_width < 0.99 * width)),
            blocked_section_count=int(np.count_nonzero(actual_width <= 0.0)),
            blocked_centreline_cell_count=len(blocked_cells), represented_centreline_cell_count=len(represented_cells),
            physical_width_min_m=float(actual_width.min()), physical_width_max_m=float(actual_width.max()),
            nominal_width_m=float(widths[edge]),
            maximum_stage_slope=float(np.max(np.abs(np.diff(water_stage) / np.diff(distance)))),
        ))
    labels, components_before_cleanup = ndi.label(channel)
    represented_components = np.unique(labels[represented_centreline])
    # A cell-centred sweep can leave a detached bank-edge pixel around an
    # excluded high bank. It is not a separate river: retain every component
    # containing a successfully represented centreline cell, including both
    # sides of genuinely blocked reaches, and restore only unanchored sweep.
    retained_components = np.zeros(components_before_cleanup + 1, dtype=bool)
    retained_components[represented_components] = True
    retained_components[0] = False
    detached_sweep = channel & ~retained_components[labels]
    removed_components = np.unique(labels[detached_sweep])
    channel[detached_sweep] = False
    bed[detached_sweep] = surface[detached_sweep]
    physical_width[detached_sweep] = 0.0
    coverage_only[detached_sweep] = False
    physical_coverage[detached_sweep] = False
    stage[~channel] = 0.0
    # Intersections use the lower of the coherent reach stages. Keep the
    # corresponding saved bed wet instead of leaving high, dry edge pixels.
    bed[channel] = np.minimum(bed[channel], stage[channel] - 0.05)
    actual_depth = np.where(channel, stage - bed, 0.0)
    coverage_only &= ~physical_coverage
    _, components = ndi.label(channel)
    report = dict(
        operator="continuous swept cross sections with source bank clearance",
        stage_semantics="non-increasing filtered valley profile; shared node stages; sea-level mouths",
        protected_elevation_m=float(protected_elevation_m), freeboard_m=float(freeboard_m),
        lowland_excavation_ceiling_m=float(lowland_excavation_ceiling_m),
        protected_source_cells_cut=int(np.count_nonzero((bed < surface) & protected)),
        contracted_section_count=sum(item["contracted_section_count"] for item in edge_reports),
        blocked_section_count=sum(item["blocked_section_count"] for item in edge_reports),
        blocked_centreline_cell_count=sum(item["blocked_centreline_cell_count"] for item in edge_reports),
        channel_components_4_connected=int(components), channel_cell_count=int(channel.sum()),
        channel_components_before_sweep_cleanup_4_connected=int(components_before_cleanup),
        detached_sweep_cells_removed=int(detached_sweep.sum()),
        detached_sweep_components_removed=int(len(removed_components)),
        subcell_coverage_cell_count=int(coverage_only.sum()),
        raster_coverage_area_m2=float(channel.sum() * spec.spacing_m ** 2),
        coverage_semantics=("four-connected intersected cells; physical width is never floored to cell size; "
                            "the declared raw polyline is traversed as well as the station-resampled one"),
        original_polyline_support=dict(
            revision=ORIGINAL_POLYLINE_SUPPORT,
            semantics="raw declared vertices traversed under the same coverage-only rules",
            widens_physical_width=False,
            replaces_station_resampled_support=False,
            blocked_raw_cells_still_rejected=True,
        ),
        raster_excavation_is_resolution_dependent=True, edges=edge_reports,
    )
    if junction_width_policy is not None:
        report["junction_width"] = dict(algorithm=JUNCTION_WIDTH_ALGORITHM,
            policy=asdict(junction_width_policy), nodes=junction_width_nodes,
            cap_semantics="overlapping reach sweeps at shared main-flow width; no hard node planes or node-centred excavation")
    return dict(bed=bed, chan=channel, stage=stage, width=physical_width, depth=actual_depth,
                report=report, profiles=profiles, node_stage=node_stage, raster_coverage_only=coverage_only,
                represented_centreline_mask=represented_centreline, levee=np.zeros(shape))
