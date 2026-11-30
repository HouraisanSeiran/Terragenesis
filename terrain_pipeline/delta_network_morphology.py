"""Sparse distributary morphology using the existing growth and width laws.

Construction is a geological scenario, independent from later physical events.
The seed describes the algorithm; the frozen TD source retains its historical seed.
"""

from dataclasses import dataclass, asdict
import numpy as np
from scipy import ndimage as ndi
from scipy.ndimage import map_coordinates
from skimage.graph import MCP_Geometric
from terrain_pipeline import delta_network_admission as sk
from terrain_pipeline.delta_network_terrain import _densify, _Stamps, _smoothstep, _Grid
from terrain_pipeline.delta_network_site import local_to_world
from terrain_pipeline.channel_geometry import turn_penalty
from terrain_pipeline.large_delta_landform_regional import _routes

WORLD_SEED = 20260903
# One declared hard-terrain identity for the initial construction.  It restates
# the few fixed gates the later repair acceptors already use; it is not a grid
# of tunable options.
HARD_TERRAIN_IDENTITY = "hard-terrain-initial-construction-3-lookahead"
HARD_TERRAIN_BUDGET64_IDENTITY = "hard-terrain-initial-construction-3-lookahead-budget64"


@dataclass(frozen=True)
class PlainParameters:
    """Source-controlled, finite-inventory lowland and bay construction."""

    catchment_km2: float = 80000.0
    denudation_m: float = 0.35
    delivery_fraction: float = 0.3
    porosity: float = 0.4
    shelf_depth_bound_m: float = 1000.0
    landward_elevation_limit_m: float = 45.0
    landward_full_reconstruction_below_m: float = 12.0
    landward_blend_m: float = 2500.0
    landward_max_distance_from_coast_m: float = 18000.0
    longshore_transport_m: float = 26000.0
    # Support-window fade and physical foreset width are separate lengths.
    deposition_transition_m: float = 18000.0
    front_transition_m: float = 2000.0
    plain_height_m: float = 0.8
    plain_slope: float = 0.000055

    def __post_init__(self):
        if not np.isfinite(list(asdict(self).values())).all():
            raise ValueError("plain parameters must be finite")
        lengths = (
            self.shelf_depth_bound_m,
            self.landward_blend_m,
            self.landward_max_distance_from_coast_m,
            self.longshore_transport_m,
            self.deposition_transition_m,
        )
        if min(lengths) <= 0.0 or not 0.0 <= self.porosity < 1.0 or not 0.0 <= self.delivery_fraction <= 1.0:
            raise ValueError("invalid plain lengths, porosity or delivery fraction")
        if min(self.catchment_km2, self.denudation_m, self.plain_height_m, self.plain_slope) < 0.0:
            raise ValueError("negative geological stock or plain height/slope")
        if not 0.0 <= self.landward_full_reconstruction_below_m < self.landward_elevation_limit_m:
            raise ValueError("landward reconstruction elevations must be increasing")


def whole_plain(spec, td_bed, td_ocean, pp=None):
    """Fill connected source accommodation, preserving hills and deep bays.

    No circle, lobe union, fan, ellipse or channel buffer defines this body.
    The existing terrain-routing operator orders shallow-bay accommodation;
    a finite geological solid stock determines how far the fill can proceed.
    Source lowlands blend toward a floodplain; high hills remain unchanged.
    This is a declared geological initialization, not a simulated event.
    """
    pp = pp or PlainParameters()
    values = np.array(list(asdict(pp).values()), float)
    if (
        not np.isfinite(values).all()
        or pp.catchment_km2 <= 0.0
        or pp.denudation_m < 0.0
        or not 0.0 <= pp.delivery_fraction <= 1.0
        or not 0.0 <= pp.porosity < 1.0
        or min(
            pp.front_transition_m,
            pp.deposition_transition_m,
            pp.landward_blend_m,
            pp.longshore_transport_m,
            pp.shelf_depth_bound_m,
        )
        <= 0.0
        or pp.landward_elevation_limit_m <= pp.landward_full_reconstruction_below_m
    ):
        raise ValueError("invalid finite plain material or transition parameters")
    base = np.asarray(td_bed, float).copy()
    td_ocean = np.asarray(td_ocean, bool)
    if base.shape != (spec.nu, spec.nv) or td_ocean.shape != base.shape or not np.isfinite(base).all():
        raise ValueError("matching finite saved TD terrain required")
    U, V = np.meshgrid(
        spec.u0_m + (np.arange(spec.nu) + 0.5) * spec.spacing_m,
        spec.v0_m + (np.arange(spec.nv) + 0.5) * spec.spacing_m,
        indexing="ij",
    )
    phase = (WORLD_SEED % 997) / 997.0 * 2.0 * np.pi
    relief = (
        np.sin(U / 4300.0 + 0.7 * np.sin(V / 6200.0) + phase)
        + 0.6 * np.sin(V / 5100.0 - U / 7900.0 + phase * 1.7)
    ) / 1.6
    inland_m = ndi.distance_transform_edt(~td_ocean) * spec.spacing_m
    height_weight = 1.0 - _smoothstep(
        (base - pp.landward_full_reconstruction_below_m)
        / (pp.landward_elevation_limit_m - pp.landward_full_reconstruction_below_m)
    )
    lowlands = (~td_ocean) & (base < pp.landward_elevation_limit_m)
    lowlands &= inland_m < pp.landward_max_distance_from_coast_m
    # Blend into high ground, not back into the original coastal cliffs.
    # The marine side continues the floodplain, so it is not a lowland edge.
    edge = ndi.distance_transform_edt(lowlands | td_ocean) * spec.spacing_m
    alongshore = np.maximum(pp.longshore_transport_m - np.abs(V), 0.0) / pp.landward_blend_m
    weight = height_weight * _smoothstep(edge / pp.landward_blend_m) * _smoothstep(alongshore)
    weight *= lowlands
    target = pp.plain_height_m + pp.plain_slope * inland_m + 0.12 * relief
    landward = base * (1.0 - weight) + target * weight
    factor = spec.spacing_m**2 * (1.0 - pp.porosity)
    inventory = pp.catchment_km2 * 1e6 * pp.denudation_m * pp.delivery_fraction
    proposed_landward_fill = float(np.maximum(landward - base, 0.0)[~td_ocean].sum() * factor)
    if proposed_landward_fill > inventory:
        fill_ratio = inventory / proposed_landward_fill
        landward = np.where(landward > base, base + (landward - base) * fill_ratio, landward)
    # Source bay bathymetry, its connected shallow shelf and hard islands
    # determine accommodation. Deep sea and bedrock land are never flattened.
    eligible = td_ocean & (base < 0.0) & (base > -pp.shelf_depth_bound_m)
    labels, _ = ndi.label(eligible)
    candidates = np.argwhere(eligible)
    if not len(candidates):
        raise ValueError("no shallow source-connected marine accommodation")
    inlet = np.array([(-spec.u0_m) / spec.spacing_m, (-spec.v0_m) / spec.spacing_m])
    start = tuple(candidates[np.argmin(np.sum((candidates - inlet) ** 2, axis=1))])
    eligible = labels == labels[start]
    transport, _ = _routes(base, eligible, start, spec.spacing_m)
    # The mild alongshore loss represents an explicitly declared asymmetry;
    # source depth/path resistance supplies the principal geometric control.
    transport = transport + np.maximum(V, 0.0) * 0.35 + np.maximum(-V, 0.0) * 0.15
    eligible &= np.isfinite(transport) & (np.abs(V) < pp.longshore_transport_m)
    room = np.maximum(pp.plain_height_m + 0.10 * relief - base, 0.0) * eligible
    ids = np.flatnonzero(eligible)
    order = ids[np.argsort(transport.ravel()[ids], kind="stable")]
    landward_fill = float(np.maximum(landward - base, 0.0)[~td_ocean].sum() * factor)
    if landward_fill > inventory:
        positive = np.maximum(landward - base, 0.0)
        landward = base + np.minimum(landward - base, 0.0) + positive * (inventory / landward_fill)
        landward_fill = float(np.maximum(landward - base, 0.0)[~td_ocean].sum() * factor)
    available = max(inventory - landward_fill, 0.0)
    flat_room = room.ravel()
    costs = transport.ravel()[order]
    support_taper = _smoothstep((pp.longshore_transport_m - np.abs(V)) / max(pp.deposition_transition_m, 1.0))
    deep_boundary = td_ocean & (base <= -pp.shelf_depth_bound_m)
    if deep_boundary.any():
        # A depth eligibility bound may constrain accommodation, but must not
        # become a vertical depositional wall on its isobath.
        margin = ndi.distance_transform_edt(~deep_boundary) * spec.spacing_m
        support_taper *= _smoothstep(margin / pp.front_transition_m)
    # Routing cost grows with depth. A fixed cost interval therefore becomes
    # only a few physical cells in deep water. Normalize by cost/metre so the
    # foreset keeps its declared physical width at both small and large scale.
    nearest = ndi.distance_transform_edt(~eligible, return_distances=False, return_indices=True)
    extended = transport[tuple(nearest)]
    gradient = np.hypot(*np.gradient(extended, spec.spacing_m))
    transition_cost = np.maximum(gradient.ravel()[order], 1.0) * pp.front_transition_m
    capacity = flat_room[order] * support_taper.ravel()[order]
    # Solve the stock allocation after the transition taper. Applying a taper
    # after an untapered cutoff would silently leave a large usable stock idle.
    lo = 0.0
    hi = float(np.max(costs + transition_cost)) if len(order) else 0.0
    for _ in range(42):
        cutoff = (lo + hi) * 0.5
        fraction = _smoothstep((cutoff - costs) / transition_cost)
        if float(np.sum(capacity * fraction) * factor) > available:
            hi = cutoff
        else:
            lo = cutoff
    cutoff = lo
    fractions = np.zeros(base.size, float)
    fractions[order] = _smoothstep((cutoff - costs) / transition_cost)
    deposit = room * fractions.reshape(base.shape) * support_taper
    marine_retained = float(deposit.sum() * factor)
    surface = np.where(td_ocean, base + deposit, landward)
    active = ((weight > 0.01) & ~td_ocean) | (deposit > 0.01)
    difference = surface - base
    ledger = dict(
        declared_geological_solid_m3=float(inventory),
        marine_retained_solid_m3=marine_retained,
        marine_unplaced_solid_m3=float(max(inventory - landward_fill - marine_retained, 0.0)),
        landward_cut_solid_m3=float(np.maximum(-difference, 0.0)[~td_ocean].sum() * factor),
        landward_fill_solid_m3=landward_fill,
        landward_unmet_fill_solid_m3=float(max(0.0, proposed_landward_fill - landward_fill)),
        physical_event_input_solid_m3=0.0,
        physical_elapsed_seconds=0.0,
        marine_operator="terrain_pipeline.large_delta_landform_regional._routes + finite accommodation allocation",
        landward_operator="source lowland elevation and connectivity; smooth geological transition",
        geometry_not_defined_by_lobes_circles_fan_or_channel_buffers=True,
        actual_deposition_cost_cutoff_m=cutoff,
        front_transition_semantics="physical metres after local transport-cost gradient normalization; depth eligibility edge also tapers",
        plain_parameters=asdict(pp),
    )
    return dict(
        bed=surface,
        base=base,
        active=active,
        deposit=deposit,
        landward_weight=weight,
        ledger=ledger,
        eligible_bay_mask=eligible,
    )


VARIANTS = {
    # A long plain spacing keeps the front legible while links still provide
    # real, legal confluences.  These are morphology scenarios, not hydrology.
    "base": dict(link_prob=0.85, link_spacing_k=14.0, link_gap_k=6.0, link_donor_q_min=800.0),
    "few_loops": dict(
        link_prob=0.10, link_spacing_k=70.0, link_gap_k=24.0, link_donor_q_min=4000.0, merge_frac=0.35
    ),
    "many_loops": dict(link_prob=0.95, link_spacing_k=10.0, link_gap_k=5.0, link_donor_q_min=600.0),
}


def parameters(variant="base", **overrides):
    """Lengths are metres. Independent reach/spread controls remain in DeltaParamsV3."""
    values = dict(
        variant=variant,
        algorithm_world_seed=WORLD_SEED,
        apex_u=-4000.0,
        width_a=5.2,
        width_b=0.56,
        beta=6.0,
        r_young=53000.0,
        spread_deg=50.0,
        spacing_plain_m=2200.0,
        spacing_front_m=1600.0,
        split_gap_factor=1.8,
        front_boost=1.1,
        min_remaining_split_m=1200.0,
        min_split_len_factor=2.0,
        c_terr=4.0,
        c_goal=1.6,
        c_coast=0.15,
        avul_first_m=500.0,
        avul_gap_m=700.0,
    )
    values.update(VARIANTS[variant])
    values.update(overrides)
    return sk.DeltaParamsV3(**values)


@dataclass(frozen=True)
class ChannelStampParameters:
    """Only the unchanged v4 channel cross-section operator is reused."""

    freeboard_m: float = 0.8
    stamp_step_m: float = 18.0
    channel_floor: float = 0.15

    def to_dict(self):
        return asdict(self)


def terrain_parameters():
    return ChannelStampParameters()


def geometry_audit(spec, g, T, tp=None):
    """Check the frozen physical centreline, raster water and real XZ turns.

    A raster tolerance of one cell accounts for centre-versus-cell sampling.
    This audit never changes the geometry or hides a channel in a figure.
    The turn penalty uses k=1 and includes every inbound/outbound junction.
    """
    tp = tp or terrain_parameters()
    grid = T["grid"]
    distance = ndi.distance_transform_edt(~T["chan"]) * spec.spacing_m
    max_distance = 0.0
    outside = 0
    endpoint_error = 0.0
    first, last, penalties = [], [], []
    for eid in range(len(g.edge_from)):
        P = sk.edge_points(g, eid)
        endpoint_error = max(
            endpoint_error,
            float(np.linalg.norm(P[0] - g.node_uv[g.edge_from[eid]])),
            float(np.linalg.norm(P[-1] - g.node_uv[g.edge_to[eid]])),
        )
        dense = _densify(P, max(spec.spacing_m * 0.5, 1.0))
        inside = (
            (dense[:, 0] >= spec.u0_m)
            & (dense[:, 0] < spec.u0_m + spec.nu * spec.spacing_m)
            & (dense[:, 1] >= spec.v0_m)
            & (dense[:, 1] < spec.v0_m + spec.nv * spec.spacing_m)
        )
        outside += int((~inside).sum())
        max_distance = max(max_distance, float(np.max(grid.sample(distance, dense[:, 0], dense[:, 1]))))
        X, Z = local_to_world(spec, P[:, 0], P[:, 1])
        directions = np.diff(np.column_stack([X, Z]), axis=0)
        if np.any(np.linalg.norm(directions, axis=1) <= 1e-8):
            raise ValueError("duplicate graph centreline point")
        first.append(directions[0])
        last.append(directions[-1])
        penalties.extend(float(turn_penalty(a, b, 1.0)) for a, b in zip(directions[:-1], directions[1:]))
    for node in range(len(g.node_uv)):
        for inbound in np.flatnonzero(g.edge_to == node):
            for outbound in np.flatnonzero(g.edge_from == node):
                penalties.append(float(turn_penalty(last[inbound], first[outbound], 1.0)))
    border = np.zeros(T["water"].shape, bool)
    border[[0, -1], :] = T["water"][[0, -1], :]
    border[:, [0, -1]] |= T["water"][:, [0, -1]]
    connected = ndi.binary_propagation(border, mask=T["water"])
    mouths = []
    for node in g.mouth_nodes:
        u, v = g.node_uv[node]
        row = int(np.clip((u - spec.u0_m) / spec.spacing_m, 0, spec.nu - 1))
        col = int(np.clip((v - spec.v0_m) / spec.spacing_m, 0, spec.nv - 1))
        stage = max(0.0, float(T["z_plain"][row, col]) - tp.freeboard_m)
        mouths.append(
            dict(
                node=int(node),
                u_m=float(u),
                v_m=float(v),
                connected_to_open_water=bool(connected[row, col]),
                raster_depth_m=float(stage - T["bed"][row, col]),
            )
        )
    return dict(
        ok=bool(
            outside == 0
            and endpoint_error <= 1e-6
            and max_distance <= spec.spacing_m
            and all(m["connected_to_open_water"] and m["raster_depth_m"] > 0 for m in mouths)
            and np.isfinite(penalties).all()
        ),
        centreline_samples_outside_window=outside,
        endpoint_max_error_m=endpoint_error,
        maximum_centreline_to_channel_mask_m=max_distance,
        raster_tolerance_m=float(spec.spacing_m),
        xz_turn_penalty_k1_sum=float(np.sum(penalties)),
        xz_forbidden_turns=int(np.isinf(penalties).sum()),
        mouths=mouths,
        tidal_creeks_are_separate_from_fluvial_dag=True,
    )


def whole_plain_metrics(spec, g, T, td_ocean):
    """Measure real low-plain area, lateral continuity and interior width.

    The footprint is the saved pre-channel geological surface from 0.02 to
    8 m, intersected with the actual construction support. Water cuts remain
    part of the plain footprint; dry land is also reported separately. The
    8 m diagnostic band is not a lithological or realism classification.
    """
    plain = T["whole_plain"]
    grid = T["grid"]
    dx = spec.spacing_m
    footprint = plain["active"] & (plain["bed"] >= 0.02) & (plain["bed"] <= 8.0)
    dry = footprint & T["land_dry"]
    source_land = footprint & ~td_ocean
    marine = footprint & td_ocean
    pts = np.argwhere(footprint)
    span = (np.ptp(pts, axis=0) * dx).tolist() if len(pts) else [0.0, 0.0]
    interior = ndi.distance_transform_edt(np.pad(footprint, 1))[1:-1, 1:-1] * dx
    core = interior >= 2000.0
    to_channels = ndi.distance_transform_edt(~T["chan"]) * dx
    widths = []
    for station in (-18000.0, -12000.0, -6000.0, -2000.0, 0.0, 2000.0, 6000.0, 12000.0, 20000.0, 28000.0):
        row = int(round((station - spec.u0_m) / dx - 0.5))
        if row < 0 or row >= spec.nu:
            continue
        col = int(np.clip(round(-spec.v0_m / dx - 0.5), 0, spec.nv - 1))
        if not footprint[row, col]:
            left = right = 0.0
        else:
            lo = col
            hi = col
            while lo > 0 and footprint[row, lo - 1]:
                lo -= 1
            while hi + 1 < spec.nv and footprint[row, hi + 1]:
                hi += 1
            left = (col - lo + 0.5) * dx
            right = (hi - col + 0.5) * dx
        widths.append(
            dict(
                u_m=float(station),
                left_plain_width_m=float(left),
                right_plain_width_m=float(right),
                total_continuous_width_m=float(left + right),
            )
        )
    inland_edge = (plain["landward_weight"] > 0.02) & (plain["landward_weight"] < 0.98) & ~td_ocean
    gu, gv = np.gradient(plain["bed"], dx)
    slope = np.hypot(gu, gv)[inland_edge]
    mouths = g.node_uv[g.mouth_nodes]
    return dict(
        footprint_definition="saved pre-channel geological surface in [0.02,8] m within construction support",
        plain_footprint_area_km2=float(footprint.sum() * dx**2 / 1e6),
        plain_dry_area_km2=float(dry.sum() * dx**2 / 1e6),
        source_landward_plain_area_km2=float(source_land.sum() * dx**2 / 1e6),
        source_marine_plain_area_km2=float(marine.sum() * dx**2 / 1e6),
        actual_plain_span_u_v_m=span,
        plain_distance_from_any_channel_m=dict(
            p50=float(np.median(to_channels[footprint])) if footprint.any() else 0.0,
            p90=float(np.percentile(to_channels[footprint], 90)) if footprint.any() else 0.0,
        ),
        plain_area_at_least_1km_from_channels_km2=float(
            (footprint & (to_channels >= 1000.0)).sum() * dx**2 / 1e6
        ),
        plain_area_at_least_2km_from_channels_km2=float(
            (footprint & (to_channels >= 2000.0)).sum() * dx**2 / 1e6
        ),
        plain_2km_interior_core_area_km2=float(core.sum() * dx**2 / 1e6),
        maximum_plain_interior_distance_m=float(interior.max()),
        alongstream_lateral_widths=widths,
        actual_mouth_span_u_v_m=np.ptp(mouths, axis=0).tolist(),
        landward_transition_slope_p50_p95=(
            np.percentile(slope, [50, 95]).tolist() if len(slope) else [0.0, 0.0]
        ),
        flat_footprint_touches_window=bool(footprint[[0, -1], :].any() or footprint[:, [0, -1]].any()),
        whole_plain_body_is_not_derived_from_river_fan=True,
        geological_initial_condition=True,
        physical_elapsed_seconds=0.0,
    )


@dataclass(frozen=True)
class HardTerrainPolicy:
    """The single declared hard-terrain identity for the initial construction.

    These numbers restate the few fixed gates the later repair acceptors already
    use -- 12 m on the original geological surface, 45 m protected source land,
    and the 1.5-cell minimum footprint the shared stamp operator applies.  This
    is one identity, not a grid of dozens of settings: a caller either binds it
    or does not, and ``None`` keeps the historical behaviour.
    """

    identity: str = HARD_TERRAIN_IDENTITY
    protected_elevation_m: float = 45.0
    surface_ceiling_m: float = 12.0
    min_footprint_cells: float = 1.5
    step_candidate_budget: int = 8
    source_search_half_width_m: float = 4000.0

    def to_dict(self):
        return asdict(self)


def _sample_nearest(grid, arr, pts):
    """Conservative nearest-cell sampling at local metre points."""
    pts = np.atleast_2d(np.asarray(pts, float))
    rows = (pts[:, 0] - grid.spec.u0_m) / grid.dx - 0.5
    cols = (pts[:, 1] - grid.spec.v0_m) / grid.dx - 0.5
    return map_coordinates(arr, [rows, cols], order=0, mode="nearest")


class HardTerrainAdmission:
    """Hard-terrain gate over the saved construction surface and source TD.

    The gate answers exactly one question per committed segment: would the
    complete densified centreline, times the footprint actually stamped
    (``max(width, 1.5 * dx)``), cut any cell whose original geological surface
    is above the ceiling, or any protected source cell?  Distances are measured
    in metres to cell centres, so the answer does not become permissive on a
    coarse raster.  It never mutates geometry and never excuses an existing cut.
    """

    def __init__(self, spec, grid, surface, td_bed, td_ocean, policy=None):
        # The boolean ocean mask is validated on the *source object it really is*:
        # converting first would turn a float or NaN mask into a permissive bool
        # mask and silently accept source data this gate must refuse.
        ocean_source = np.asarray(td_ocean)
        if ocean_source.dtype != bool:
            raise ValueError("hard terrain needs a boolean source ocean mask, got dtype %s"
                             % (ocean_source.dtype,))
        if not isinstance(policy, HardTerrainPolicy) and policy is not None:
            raise ValueError("hard terrain policy must be a HardTerrainPolicy or None")
        policy = HardTerrainPolicy() if policy is None else policy
        self.policy = policy
        self.step_candidate_budget = policy.step_candidate_budget
        self.spec, self.grid = spec, grid
        self.surface = np.asarray(surface, float)
        self.td = np.asarray(td_bed, float)
        self.ocean = ocean_source.astype(bool, copy=False)
        shape = grid.shape
        if self.surface.shape != shape or self.td.shape != shape:
            raise ValueError("hard terrain needs a saved surface and TD on the construction grid")
        if self.ocean.shape != shape:
            raise ValueError("hard terrain needs a source ocean mask on the construction grid")
        if not (np.isfinite(self.surface).all() and np.isfinite(self.td).all()):
            raise ValueError("hard terrain refuses non-finite source elevations")
        # One declared identity: the gates may not be loosened by passing a
        # same-name policy with different numbers.
        declared = HardTerrainPolicy()
        if policy.identity not in (HARD_TERRAIN_IDENTITY, HARD_TERRAIN_BUDGET64_IDENTITY):
            raise ValueError("unknown hard-terrain identity %r" % (policy.identity,))
        budget_limit = 64 if policy.identity == HARD_TERRAIN_BUDGET64_IDENTITY else 8
        if not np.isfinite([policy.protected_elevation_m, policy.surface_ceiling_m,
                            policy.min_footprint_cells, policy.source_search_half_width_m]).all():
            raise ValueError("hard terrain policy must be finite")
        if not isinstance(policy.step_candidate_budget, int) or isinstance(policy.step_candidate_budget, bool):
            raise ValueError("hard terrain step budget must be a plain int, not a bool or float")
        if policy.protected_elevation_m != declared.protected_elevation_m:
            raise ValueError("hard terrain must keep the declared protected elevation %r"
                             % (declared.protected_elevation_m,))
        if policy.surface_ceiling_m != declared.surface_ceiling_m:
            raise ValueError("hard terrain must keep the declared surface ceiling %r"
                             % (declared.surface_ceiling_m,))
        if policy.min_footprint_cells != declared.min_footprint_cells:
            raise ValueError("hard terrain must keep the declared minimum footprint %r cells"
                             % (declared.min_footprint_cells,))
        if not 0 < policy.step_candidate_budget <= budget_limit:
            raise ValueError("hard terrain step budget must be in (0, %d] for identity %s"
                             % (budget_limit, policy.identity))
        if not 0.0 < policy.source_search_half_width_m <= declared.source_search_half_width_m:
            raise ValueError("hard terrain source search half width must be in (0, %r] m"
                             % (declared.source_search_half_width_m,))
        self.ceiling = float(policy.surface_ceiling_m)
        # The ceiling is measured on the original geological construction surface,
        # never on a bed that this construction has already excavated.
        self.protected = (~self.ocean) & (self.td >= self.policy.protected_elevation_m)
        # Surface ceiling applies to every actually stamped cell, including a
        # reconstructed high cell whose original source flag happened to be sea.
        self.above_ceiling = self.surface > self.ceiling + 1e-8
        self.blocked = self.protected | self.above_ceiling
        self.clearance = ndi.distance_transform_edt(~self.blocked) * grid.dx
        self.lower = np.array([spec.u0_m, spec.v0_m], float)
        self.upper = self.lower + np.array(shape, float) * grid.dx

    # ------------------------------------------------------------------ envelope
    def footprint_width(self, width):
        """The width the stamp operator will actually cut (never below 1.5 cells)."""
        return max(float(width), float(self.policy.min_footprint_cells) * self.grid.dx)

    def required_clearance(self, width, sample_step):
        """Distance to the nearest blocked cell centre that leaves it uncut.

        Half the stamped footprint, plus the half diagonal of a raster cell, plus
        half the sample spacing: a conservative envelope, identical in spirit to
        the later acceptors' ``width/2 + dx/sqrt(2) + step/2``.
        """
        return 0.5 * self.footprint_width(width) + self.grid.dx / np.sqrt(2.0) + 0.5 * float(sample_step)

    def _exact_capsule_report(self, points, radius):
        """Inspect only local forbidden cell centres, independent of stamp phase.

        Every circle stamped on a polyline is a subset of its continuous capsule.
        Roundoff-sized boundary contact is refused in the safe direction; a thin
        real intrusion cannot disappear through a strict floating comparison.
        """
        tolerance = 32.0 * np.finfo(float).eps * max(
            1.0, radius, float(np.max(np.abs(points))), float(np.max(np.abs(self.lower))))
        bound = radius + tolerance
        hits = set()
        for a, b in zip(points[:-1], points[1:]):
            low = np.minimum(a, b) - bound
            high = np.maximum(a, b) + bound
            start = np.maximum(np.ceil((low - self.lower) / self.grid.dx - 0.5).astype(int), 0)
            stop = np.minimum(np.floor((high - self.lower) / self.grid.dx - 0.5).astype(int) + 1,
                              self.grid.shape)
            if np.any(start >= stop):
                continue
            rows, cols = np.nonzero(self.blocked[start[0]:stop[0], start[1]:stop[1]])
            if not len(rows):
                continue
            rows, cols = rows + start[0], cols + start[1]
            centres = np.column_stack((self.grid.u[rows], self.grid.v[cols]))
            vector = b - a
            length2 = float(vector @ vector)
            fraction = (np.clip(((centres - a) @ vector) / length2, 0.0, 1.0)
                        if length2 > 0.0 else np.zeros(len(centres)))
            distance = np.linalg.norm(centres - (a + fraction[:, None] * vector), axis=1)
            hits.update((int(row), int(col)) for row, col in zip(rows[distance <= bound],
                                                                 cols[distance <= bound]))
        return dict(exact_checked=True, exact_hits=len(hits),
                    exact_protected_hits=sum(bool(self.protected[index]) for index in hits),
                    exact_above_ceiling_hits=sum(bool(self.above_ceiling[index]) for index in hits),
                    exact_boundary_tolerance_m=float(tolerance),
                    exact_geometry='continuous polyline capsule over forbidden cell centres')

    def segment_report(self, points, width, sample_step=None):
        """Check one complete centreline plus its footprint. Never mutates state.

        ``surface_max_m`` and its ceiling test are reported independently of the
        ocean flag: a constructed dryland cell above the ceiling is refused even
        where the source mask says sea.  That is a strict reading, not a loosened
        one, and the same ceiling also belongs to the footprint's blocked mask.
        """
        pts = np.asarray(points, float)
        if pts.ndim != 2 or pts.shape[1] != 2 or len(pts) < 2 or not np.isfinite(pts).all():
            raise ValueError("a hard terrain segment needs finite (n>=2, 2) metre points")
        if not np.isfinite(width) or width <= 0.0:
            raise ValueError("a hard terrain segment needs a finite positive width")
        step = float(self.grid.dx * 0.25) if sample_step is None else float(sample_step)
        if not np.isfinite(step) or step <= 0.0:
            raise ValueError("a hard terrain sample step must be finite and positive")
        step = max(step, 1.0)
        dense = _densify(pts, step)
        outside = int(np.count_nonzero(np.any(dense < self.lower, axis=1) | np.any(dense >= self.upper, axis=1)))
        outside_vertices = int(np.count_nonzero(np.any(pts < self.lower, axis=1) |
                                                np.any(pts >= self.upper, axis=1)))
        surface = _sample_nearest(self.grid, self.surface, dense)
        clearance = _sample_nearest(self.grid, self.clearance, dense)
        blocked = _sample_nearest(self.grid, self.blocked.astype(np.float32), dense) > 0.5
        footprint = self.footprint_width(width)
        required = self.required_clearance(width, step)
        report = dict(
            ok=True,
            reason="admitted",
            footprint_width_m=float(footprint),
            required_clearance_m=float(required),
            clearance_min_m=float(clearance.min()),
            surface_max_m=float(surface.max()),
            blocked_samples=int(np.count_nonzero(blocked)),
            samples=int(len(dense)),
            outside_window_samples=outside,
            outside_window_vertices=outside_vertices,
            conservative_clearance_failed=bool(clearance.min() <= required),
            exact_checked=False, exact_hits=0,
            exact_protected_hits=0, exact_above_ceiling_hits=0,
            start_uv_m=[float(pts[0][0]), float(pts[0][1])],
            end_uv_m=[float(pts[-1][0]), float(pts[-1][1])],
            policy=self.policy.to_dict(),
        )
        if outside or outside_vertices:
            report.update(ok=False, reason="outside_grid")
        elif report["blocked_samples"] > 0:
            report.update(ok=False, reason="blocked_footprint")
        elif report["surface_max_m"] > self.ceiling + 1e-8:
            report.update(ok=False, reason="surface_above_ceiling")
        elif report["conservative_clearance_failed"]:
            report.update(self._exact_capsule_report(pts, 0.5 * footprint))
            if report["exact_hits"]:
                report.update(ok=False, reason="exact_capsule_blocked")
            else:
                report.update(reason="admitted_exact_capsule")
        return report

    # ------------------------------------------------------------------ source
    def choose_inlet(self, requested_uv, trunk_width, land_test=None):
        """Pick a legal inlet inside a declared, bounded search rectangle.

        Requested position, algorithm seed and window are all unchanged.  A cell
        qualifies only if it is original land (not the declared sea), not
        protected, has ``0 <= surface <= ceiling`` and finite source values, and
        a finite-width tube of admissible cells reaches the real sea. Candidates
        are ordered by distance to the declared sea ascending (nearest first),
        then width margin descending and lateral proximity. This bounded source
        declaration does not promise an upstream trunk or a tens-of-km delta.
        """
        grid, spec = self.grid, self.spec
        ru, rv = float(requested_uv[0]), float(requested_uv[1])
        half = float(self.policy.source_search_half_width_m)
        dx = grid.dx
        rows = np.arange(max(int(np.floor((ru - half - spec.u0_m) / dx)), 0),
                         min(int(np.ceil((ru + half - spec.u0_m) / dx)) + 1, grid.shape[0]))
        cols = np.arange(max(int(np.floor((rv - half - spec.v0_m) / dx)), 0),
                         min(int(np.ceil((rv + half - spec.v0_m) / dx)) + 1, grid.shape[1]))
        if not len(rows) or not len(cols):
            raise ValueError("the declared inlet search rectangle falls outside the window")
        checks = [dict(candidate_uv_m=[ru, rv], reason="requested_position")]
        # A finite-width tube: cells the trunk could actually occupy, joined to the
        # real declared sea. Finite distance-to-sea below is that existence proof.
        required = self.required_clearance(trunk_width, dx)
        passable = (~self.blocked) & (self.clearance >= required) & ~self.ocean
        if land_test is not None:
            passable = passable & np.asarray(land_test, bool)
        sea_ends = ndi.binary_dilation(passable) & self.ocean
        if not sea_ends.any() or not passable.any():
            checks[0]["reason"] = "no_admissible_corridor_to_declared_sea"
            raise sk.HardTerrainAdmissionError(dict(
                kind="no_legal_source", requested_uv_m=[ru, rv], checks=checks,
                trunk_width_m=float(trunk_width), required_clearance_m=float(required),
                semantics="no legal inlet and no finite-width tube to the real sea; nothing was grown"))
        # The tube may end in the declared sea, so those cells stay traversable;
        # only blocked or too-narrow land cells are walls.
        cost, _ = MCP_Geometric(np.where(passable | self.ocean, 1.0, np.inf)).find_costs(
            np.argwhere(sea_ends))
        cost *= dx  # MCP's default sampling is cells; saved distances are metres.
        rr, cc = np.meshgrid(np.arange(len(rows)), np.arange(len(cols)), indexing="ij")
        iu = rows[rr]
        iv = cols[cc]
        cu = spec.u0_m + (iu + 0.5) * dx
        cv = spec.v0_m + (iv + 0.5) * dx
        legal = (~self.ocean[iu, iv]) & (~self.protected[iu, iv]) & \
                (self.surface[iu, iv] >= 0.0) & (self.surface[iu, iv] <= self.ceiling) & \
                np.isfinite(self.surface[iu, iv]) & np.isfinite(self.td[iu, iv])
        legal &= (np.abs(cu - ru) <= half) & (np.abs(cv - rv) <= half)
        margin = self.clearance[iu, iv] - required
        distance = cost[iu, iv]
        reachable = legal & np.isfinite(distance) & (margin > 0.0)
        for name, mask in (("declared_sea", self.ocean[iu, iv]), ("protected_source", self.protected[iu, iv]),
                           ("surface_out_of_range",
                            ~self.ocean[iu, iv] & ~self.protected[iu, iv]
                            & ((self.surface[iu, iv] < 0.0) | (self.surface[iu, iv] > self.ceiling))),
                           ("no_finite_width_tube", legal & ~reachable)):
            count = int(np.count_nonzero(mask))
            if count:
                checks.append(dict(reason=name, rejected_cells=count))
        if not reachable.any():
            checks.append(dict(reason="no_legal_source_cell", search_rectangle_uv_m=[float(ru - half), float(ru + half)]))
            raise sk.HardTerrainAdmissionError(dict(
                kind="no_legal_source", requested_uv_m=[ru, rv], checks=checks,
                trunk_width_m=float(trunk_width), required_clearance_m=float(required),
                semantics="no legal inlet and no finite-width tube to the real sea; nothing was grown"))
        order = np.lexsort((cv[reachable], np.abs(cv[reachable] - rv), -margin[reachable], distance[reachable]))
        exp_u, exp_v = cu[reachable][order], cv[reachable][order]
        exp_d, exp_m = distance[reachable][order], margin[reachable][order]
        chosen = (float(exp_u[0]), float(exp_v[0]))
        grid_cell = [int(iu[reachable][order][0]), int(iv[reachable][order][0])]
        return dict(
            identity=self.policy.identity,
            requested_uv_m=[ru, rv],
            actual_uv_m=[chosen[0], chosen[1]],
            actual_grid_index=[grid_cell[0], grid_cell[1]],
            actual_surface_m=float(self.surface[grid_cell[0], grid_cell[1]]),
            actual_td_m=float(self.td[grid_cell[0], grid_cell[1]]),
            width_margin_m=float(exp_m[0]),
            upstream_distance_to_declared_sea_m=float(exp_d[0]),
            legal_candidate_count=int(np.count_nonzero(reachable)),
            candidate_order=[dict(uv_m=[float(u), float(v)], upstream_distance_m=float(d), margin_m=float(m))
                             for u, v, d, m in zip(exp_u[:16], exp_v[:16], exp_d[:16], exp_m[:16])],
            rejection_summary=checks,
            ranking="upstream_distance_to_declared_sea, then width_margin (desc), then |v-v_requested|, then v",
            search_rectangle_half_width_m=half,
            semantics="bounded lateral inlet pick inside the fixed window; source is a declared boundary, not a real river",
        )


class _PlainField:
    """Existing five-component steering interface sampled from saved terrain."""

    def __init__(self, grid, surface):
        self.grid = grid
        land = surface >= 0.0
        wet = ~land
        border = np.zeros(grid.shape, bool)
        border[[0, -1], :] = wet[[0, -1], :]
        border[:, [0, -1]] |= wet[:, [0, -1]]
        self.open_sea = ndi.binary_propagation(border, mask=wet)
        self.sea_float = self.open_sea.astype(float)
        d = (ndi.distance_transform_edt(land) - ndi.distance_transform_edt(wet)) * grid.dx
        d = ndi.gaussian_filter(d, max(1.0, 300.0 / grid.dx))
        # Least-cost travel to any actual coast steers across source lowlands
        # and around hills. Local DEM downhill alone gets trapped at flats and
        # allows the radial guide to excavate an arbitrary mountain crossing.
        coast = land & ndi.binary_dilation(self.open_sea)
        resistance = 1.0 + (np.maximum(surface - 4.0, 0.0) / 8.0) ** 2
        potential, _ = MCP_Geometric(resistance).find_costs(np.argwhere(coast))
        potential = ndi.gaussian_filter(potential, max(1.0, 200.0 / grid.dx))
        gu, gv = np.gradient(potential, grid.dx)
        routing_scale = np.hypot(gu, gv) + 1e-12
        terrain_strength = np.clip(
            ndi.gaussian_filter(np.maximum(surface - 4.0, 0.0), max(1.0, 650.0 / grid.dx)) / 12.0, 0.0, 1.0
        )
        gu = gu / routing_scale * 1e-4 * terrain_strength
        gv = gv / routing_scale * 1e-4 * terrain_strength
        nu, nv = np.gradient(d, grid.dx)
        scale = np.hypot(nu, nv) + 1e-12
        self.F = np.stack([d, -gu, -gv, -nu / scale, -nv / scale], axis=-1)

    def sample(self, u, v):
        grid = self.grid
        row = np.clip((u - grid.spec.u0_m) / grid.dx - 0.5, 0.0, grid.shape[0] - 1.001)
        col = np.clip((v - grid.spec.v0_m) / grid.dx - 0.5, 0.0, grid.shape[1] - 1.001)
        i, j = int(row), int(col)
        a, b = row - i, col - j
        return (
            self.F[i, j] * (1 - a) * (1 - b)
            + self.F[i + 1, j] * a * (1 - b)
            + self.F[i, j + 1] * (1 - a) * b
            + self.F[i + 1, j + 1] * a * b
        )

    def is_open_sea(self, u, v):
        return bool(self.grid.sample(self.sea_float, u, v) > 0.5)


def build(spec, td_bed, td_ocean, variant="base", delta_params=None, plain_params=None, *,
          hard_terrain=None):
    """Return the real-coast DAG and matching, source-preserving terrain.

    The flow fan steers directions. The geometric boundary comes exclusively
    from the constructed source accommodation and original TD. All terminal
    water paths are part of the graph; no separate painted channel tails exist.

    ``hard_terrain`` is an optional, keyword-only admission policy
    (``HardTerrainPolicy`` or ``True`` for the declared default identity).
    Only those two forms are accepted; any other value raises, so a typo cannot
    silently run the historical construction while a caller believes it is
    bound.
    ``None`` -- the default -- keeps every existing call and draw unchanged.
    When bound, three declared things change and nothing else:

    * the inlet is picked by a fixed, bounded rule inside a declared rectangle
      (same window, same source, same algorithm seed) and the requested and
      actual coordinates are both recorded;
    * every growth commit path and the final whole-network re-check ask the
      gate about the complete segment plus its real stamped footprint;
    * a refused candidate raises ``HardTerrainAdmissionError`` before any
      product is stamped, instead of being cropped into a fake delta.
    """
    p = delta_params or parameters(
        variant,
        window_u_m=(spec.u0_m, spec.u0_m + spec.nu * spec.spacing_m),
        window_v_m=(spec.v0_m, spec.v0_m + spec.nv * spec.spacing_m),
    )
    tp = terrain_parameters()
    plain = whole_plain(spec, td_bed, td_ocean, plain_params)
    grid = _Grid(spec)
    admission = None
    inlet = None
    if hard_terrain is not None and hard_terrain is not False:
        policy = HardTerrainPolicy() if hard_terrain is True else hard_terrain
        if not isinstance(policy, HardTerrainPolicy):
            raise ValueError("hard_terrain must be None, True or a HardTerrainPolicy; got %r"
                             % (hard_terrain,))
        admission = HardTerrainAdmission(spec, grid, plain["bed"], td_bed, td_ocean, policy)
        inlet = admission.choose_inlet((float(p.apex_u), 0.0),
                                       float(sk.width_of(p.q_total, p)))
        source_uv = (inlet["actual_uv_m"][0], inlet["actual_uv_m"][1])
    else:
        source_uv = (float(p.apex_u), 0.0)
    field = _PlainField(grid, plain["bed"])
    g = sk.build_delta_network_v3(p, field_override=field, shore_test=field.is_open_sea,
                                  admission=admission, apex_uv=source_uv)
    paths = [sk.edge_points(g, e).copy() for e in range(len(g.edge_from))]
    # The explicit catchment inflow is at the source node. Do not draw an
    # unsupported upstream river through the TD mountain to the window edge.
    mouths = []
    profiles = {}
    for node in g.mouth_nodes:
        eid = int(np.flatnonzero(g.edge_to == node)[0])
        P = paths[eid]
        direction = P[-1] - P[-2]
        direction /= np.linalg.norm(direction)
        end = P[-1]
        profiles[eid] = dict(
            has_marine_extension=False,
            final_extension_m=0.0,
            construction_mouth_uv_m=end.tolist(),
            base_width_m=float(g.edge_w[eid]),
            base_depth_m=float(g.edge_h[eid]),
            profile_semantics="Stop at actual source-controlled coast; no marine channel extension",
        )
        mouths.append(
            dict(
                node=int(node),
                pos=end.copy(),
                dir=direction.copy(),
                q=float(g.node_q[node]),
                share=float(g.node_q[node] / p.q_total),
                w=float(g.edge_w[eid]),
                h=float(g.edge_h[eid]),
                Le_m=0.0,
            )
        )
    g.pt_off = np.cumsum([0] + [len(P) for P in paths]).astype(np.int64)
    g.pts_uv = np.vstack(paths)
    g.edge_len = np.array([np.linalg.norm(np.diff(P, axis=0), axis=1).sum() for P in paths])
    g.construction_profiles = profiles
    g.geological_mouth_trims = []
    surface = plain["bed"]
    final_admission = []
    if admission is not None:
        # All final widths, including downstream flow gained by merges, must pass
        # before the first stamp. A late refusal leaves no partially stamped grid.
        for eid, P in enumerate(paths):
            P = _densify(P, tp.stamp_step_m)
            # Widths can only grow once the final flow split is known, so the
            # whole network is re-checked with the actual width plus the exact
            # footprint the stamp operator will cut. Nothing is cropped.
            report = admission.segment_report(P, float(g.edge_w[eid]), sample_step=tp.stamp_step_m)
            if not report["ok"]:
                diagnostic = dict(report)
                diagnostic.update(kind="final_width_recheck", edge=int(eid), stage="before_stamp")
                raise sk.HardTerrainAdmissionError(diagnostic)
            final_admission.append(dict(edge=int(eid), width_m=float(g.edge_w[eid]),
                                        footprint_width_m=report["footprint_width_m"],
                                        clearance_min_m=report["clearance_min_m"],
                                        surface_max_m=report["surface_max_m"],
                                        conservative_clearance_failed=report["conservative_clearance_failed"],
                                        exact_checked=report["exact_checked"], exact_hits=report["exact_hits"],
                                        exact_protected_hits=report["exact_protected_hits"],
                                        exact_above_ceiling_hits=report["exact_above_ceiling_hits"]))
    st = _Stamps(grid)
    for eid, P in enumerate(paths):
        P = _densify(P, tp.stamp_step_m)
        width = np.full(len(P), g.edge_w[eid])
        depth = np.full(len(P), g.edge_h[eid])
        stage = np.maximum(0.0, grid.sample(surface, P[:, 0], P[:, 1]) - tp.freeboard_m)
        st.add(
            P[:, 0], P[:, 1], width, depth, stage, np.zeros(len(P)), np.full(len(P), 60.0), tp.channel_floor
        )
    if admission is not None and np.any(st.chan & admission.blocked):
        raise sk.HardTerrainAdmissionError(dict(
            kind="blocked_cell_cut",
            blocked_channel_cells=int(np.count_nonzero(st.chan & admission.blocked)),
            protected_channel_cells=int(np.count_nonzero(st.chan & admission.protected)),
            semantics="the stamped channel touched a cell it was never allowed to cut; candidate refused",
        ))
    bed = np.where(st.chan, np.minimum(surface, st.bed), surface)
    env = surface >= 0.0
    water = (bed < 0.0) | st.chan
    dry = ~water
    labels, count = ndi.label(dry)
    border_ids = np.unique(np.concatenate([labels[0, :], labels[-1, :], labels[:, 0], labels[:, -1]]))
    mainland = np.isin(labels, border_ids[border_ids > 0])
    ids = np.unique(labels[(labels > 0) & ~mainland])
    remap = np.zeros(count + 1, np.int32)
    remap[ids] = np.arange(1, len(ids) + 1)
    islands = remap[labels]
    zeros = np.zeros(grid.shape, bool)
    ledger = dict(plain["ledger"])
    porosity = (plain_params or PlainParameters()).porosity
    ledger["channel_excavated_solid_m3"] = float(
        np.maximum(surface - bed, 0.0).sum() * grid.dx**2 * (1.0 - porosity)
    )
    ledger["channel_excavation_is_unresolved_construction_stock"] = True
    if admission is not None:
        ledger["hard_terrain_identity"] = admission.policy.identity
        ledger["hard_terrain_policy"] = admission.policy.to_dict()
        ledger["hard_terrain_protected_cells_cut"] = int(np.count_nonzero(st.chan & admission.protected))
        ledger["hard_terrain_above_ceiling_cells_cut"] = int(
            np.count_nonzero(st.chan & (~admission.ocean) & (surface > admission.ceiling + 1e-8)))
        ledger["hard_terrain_inlet"] = inlet
    T = dict(
        grid=grid,
        bed=bed,
        water=water,
        land_env=env,
        land_dry=dry,
        chan=st.chan,
        tidal=zeros,
        spit=zeros.copy(),
        sand=zeros.copy(),
        island_label=islands,
        mainland=mainland,
        z_plain=surface,
        mouths=mouths,
        n_tidal_pts=0,
        n_creeks=0,
        n_bars=0,
        n_drowned=0,
        levee=st.lev,
        conn_build=dict(N=24.0, n_detached_removed=0),
        v4=dict(reused_skeleton=True, legacy_land_cones_applied=False),
        whole_plain=plain,
        geological_ledger=ledger,
        hard_terrain=(None if admission is None else dict(
            identity=admission.policy.identity,
            policy=admission.policy.to_dict(),
            inlet=inlet,
            blocked_cells=int(np.count_nonzero(admission.blocked)),
            protected_cells=int(np.count_nonzero(admission.protected)),
            admission_blocks=list(getattr(g, "admission_blocks", [])),
            n_admission_blocks=int(getattr(g, "n_admission_blocks", 0)),
            n_bifurcation_attempts=int(g.n_bifurcation_attempts),
            n_birth_heading_refusals=int(g.n_birth_heading_refusals),
            birth_heading_refusals=list(g.birth_heading_refusals),
            lookahead_evaluations=int(g.lookahead_evaluations),
            lookahead_records=list(g.lookahead_records),
            birth_corridor_records=list(g.birth_corridor_records),
            final_edge_recheck=final_admission,
            semantics="gates restated, not loosened: 12 m original surface, 45 m protected source land, "
                      "complete segment plus the real stamped footprint",
        )),
        source_hill_preservation_mask=(~td_ocean)
        & (td_bed >= (plain_params or PlainParameters()).landward_elevation_limit_m)
        & ~st.chan,
    )
    return g, T, tp
