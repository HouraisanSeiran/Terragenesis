"""Offline single-conduit erosion on frozen adaptive volume geometry.

One-dimensional quasi-steady diffusive flow, section-average wall shear and
empirical abrasion. No momentum, pressure flow, branches, deposition or chemistry.
Temporary dyadic sampling is rebuilt into an octree after every geometry step.
"""

from dataclasses import asdict, dataclass

import numpy as np
from scipy.ndimage import generate_binary_structure, label, map_coordinates
from scipy.optimize import brentq

from terrain_pipeline.adaptive_volume import (
    freeze_sampled_volume, sample_volume, validate_volume,
)
from terrain_pipeline.common_infra import readonly
from terrain_pipeline.hybrid_hydraulics import common_Section, common_signed_flow

CATEGORY = "C"
ALGORITHM_VERSION = "local-volume-hydraulic-erosion-1"
RHO_WATER_KG_M3 = 1000.0
GRAVITY_M_S2 = 9.81


@dataclass(frozen=True)
class ErosionConfig:
    duration_s: float = 300.0
    steps: int = 6
    discharge_m3_s: float = 1.0
    tailwater_depth_m: float = 0.8
    roughness_manning: float = 0.15
    critical_shear_pa: float = 8.0
    erodibility_m_s_pa: float = 3e-6
    transport_solid_fraction: float = 0.01
    max_retreat_per_step_m: float = 0.1
    reconstruction_depth: int = 5
    station_count: int = 17
    angular_samples: int = 64
    max_nodes: int = 250_000

    def __post_init__(self):
        positive = ("duration_s", "tailwater_depth_m", "roughness_manning",
                    "max_retreat_per_step_m")
        nonnegative = ("discharge_m3_s", "critical_shear_pa", "erodibility_m_s_pa",
                       "transport_solid_fraction")
        for name in positive + nonnegative:
            value = getattr(self, name)
            if (isinstance(value, (bool, np.bool_)) or not np.isfinite(value)
                    or value < 0 or (name in positive and value == 0)):
                raise ValueError("invalid erosion parameter: " + name)
        for name, low, high in (("steps", 1, 100), ("reconstruction_depth", 3, 6),
                                ("station_count", 3, 64), ("angular_samples", 16, 128),
                                ("max_nodes", 1, 500_000)):
            value = getattr(self, name)
            if type(value) is not int or not low <= value <= high:
                raise ValueError("invalid erosion work budget: " + name)
        if self.transport_solid_fraction > 0.1:
            raise ValueError("dilute sediment capacity must not exceed 0.1")


def sample_lattice(volume, depth):
    """Sample saved geometry in bounded chunks; lattice axes are XYZ."""
    if type(depth) is not int or not 1 <= depth <= 7:
        raise ValueError("invalid lattice depth")
    origin = np.asarray(volume["metadata"]["origin_xyz_m"])
    size = volume["metadata"]["size_m"]
    axis = np.linspace(0, size, 2**depth + 1)
    points = np.stack(np.meshgrid(axis, axis, axis, indexing="ij"), axis=-1)
    flat = points.reshape(-1, 3) + origin
    values = np.concatenate([sample_volume(volume, part)["phi_m"]
                             for part in np.array_split(flat, max(1, len(flat) // 8192))])
    return values.reshape(points.shape[:-1])


def extract_sections(volume, axis_xyz_m, *, angular_samples=64):
    """Trace first rock boundary of star-shaped YZ sections along increasing X.

    Axis points are explicit geometric sampling anchors, not a solved flow path.
    Any sampled detached pocket, extra crossing or open radial edge is rejected.
    General folded/branched sections require a different extraction algorithm.
    """
    axis = np.asarray(axis_xyz_m, dtype=float)
    origin = np.asarray(volume["metadata"]["origin_xyz_m"])
    upper = origin + volume["metadata"]["size_m"]
    if (axis.ndim != 2 or axis.shape[1] != 3 or not 3 <= len(axis) <= 64
            or not np.isfinite(axis).all() or np.any(np.diff(axis[:, 0]) <= 0)
            or np.any(axis < origin) or np.any(axis > upper)
            or type(angular_samples) is not int or not 16 <= angular_samples <= 128):
        raise ValueError("bounded X-ordered interior section anchors required")
    if np.any(sample_volume(volume, axis)["phi_m"] <= 0):
        raise ValueError("conduit axis is blocked")
    theta = np.arange(angular_samples) * (2 * np.pi / angular_samples)
    directions = np.column_stack((np.zeros_like(theta), np.sin(theta), np.cos(theta)))
    rings, sections = [], []
    spacing = volume["metadata"]["size_m"] / 2**volume["metadata"]["max_depth"]
    for center in axis:
        limits = np.full((angular_samples, 3), np.inf)
        for k in (1, 2):
            nonzero = np.abs(directions[:, k]) > 1e-14
            face = np.where(directions[nonzero, k] > 0, upper[k], origin[k])
            limits[nonzero, k] = (face - center[k]) / directions[nonzero, k]
        distance_max = limits.min(axis=1)
        samples = max(32, int(np.ceil(distance_max.max() / (spacing / 4))) + 1)
        fractions = np.linspace(0, 1, samples)
        rays = center + directions[:, None, :] * distance_max[:, None, None] * fractions[None, :, None]
        rays = np.clip(rays, origin, upper)
        phi = sample_volume(volume, rays.reshape(-1, 3))["phi_m"].reshape(angular_samples, samples)
        air = phi > 0
        if np.any(air[:, -1]) or np.any(np.diff(air.astype(int), axis=1) > 0):
            raise ValueError("section is open, disconnected or not star-shaped at ray resolution")
        first = np.argmax(~air, axis=1)
        lo = distance_max * fractions[first - 1]
        hi = distance_max * fractions[first]
        for _ in range(30):
            mid = (lo + hi) / 2
            positive = sample_volume(volume, center + directions * mid[:, None])["phi_m"] > 0
            lo = np.where(positive, mid, lo)
            hi = np.where(positive, hi, mid)
        ring = center + directions * ((lo + hi) / 2)[:, None]
        section = common_Section.from_record({
            "kind": "closed_polygon", "polygon_transverse_elevation_m": ring[:, [2, 1]].tolist(),
            # Existing section API requires a compliance slot. This solver
            # rejects crown contact, so this unused slot never stores water.
            "pressure_slot_width_m": 0.01,
        })
        rings.append(ring)
        sections.append(section)
    return {"axis_xyz_m": axis.copy(), "rings_xyz_m": np.asarray(rings),
            "sections": tuple(sections), "theta_rad": theta}


def solve_flow(geometry, config, *, tailwater_head_m):
    """Steady Q chain with prescribed tailwater; atmospheric free-surface only.

    Explicit reservoir boundary at each end. Inertia/critical-flow transitions
    are not resolved. Harmonic Manning conveyance supplies signed diffusive Q.
    """
    axis, sections = geometry["axis_xyz_m"], geometry["sections"]
    lengths = np.linalg.norm(np.diff(axis, axis=0), axis=1)
    count = len(axis)
    heads = np.empty(count)
    heads[-1] = tailwater_head_m
    q = config.discharge_m3_s
    if not np.isfinite(tailwater_head_m):
        raise ValueError("finite tailwater head required")
    if q == 0:
        heads[:] = tailwater_head_m
        if any(head >= section.crown_m for head, section in zip(heads, sections)):
            raise ValueError("pressure flow is unsupported")
    else:
        if not sections[-1].floor_m < heads[-1] < sections[-1].crown_m:
            raise ValueError("tailwater must wet the outlet below its crown")

        def conveyance(section, head):
            area, perimeter = section.area_perimeter(head)
            return area * (area / perimeter)**(2 / 3) / config.roughness_manning if area > 0 else 0.

        for i in range(count - 2, -1, -1):
            downstream = conveyance(sections[i+1], heads[i+1])

            def residual(head):
                upstream = conveyance(sections[i], head)
                k = 2 * upstream * downstream / (upstream + downstream) if upstream > 0 else 0.
                return common_signed_flow(k, head - heads[i+1], lengths[i], 1e-4) - q

            lower = max(sections[i].floor_m, heads[i+1])
            upper = sections[i].crown_m - 1e-7
            if upper <= lower or residual(upper) <= 0:
                raise ValueError("prescribed flow requires crown contact or exceeds section capacity")
            heads[i] = brentq(residual, lower, upper, xtol=1e-10)
    area_perimeter = np.array([s.area_perimeter(h) for s, h in zip(sections, heads)])
    area, perimeter = area_perimeter.T
    radius = np.divide(area, perimeter, out=np.zeros(count), where=perimeter > 0)
    friction = np.zeros(count)
    if q > 0:
        link_slope = np.diff(-heads) / lengths
        friction[0], friction[-1] = link_slope[0], link_slope[-1]
        friction[1:-1] = (link_slope[:-1] + link_slope[1:]) / 2
    tau = RHO_WATER_KG_M3 * GRAVITY_M_S2 * radius * friction
    velocity = np.divide(q, area, out=np.zeros(count), where=area > 0)
    top_width = np.zeros(count)
    for index, (section, head) in enumerate(zip(sections, heads)):
        hits = []
        for start, end in zip(section.polygon, section.polygon[1:]+section.polygon[:1]):
            if start[1] <= head < end[1] or end[1] <= head < start[1]:
                hits.append(start[0]+(end[0]-start[0])*(head-start[1])/(end[1]-start[1]))
        hits.sort()
        top_width[index] = sum(b-a for a, b in zip(hits[::2], hits[1::2]))
    froude = velocity*np.sqrt(np.divide(top_width, GRAVITY_M_S2*area,
                                         out=np.zeros(count), where=area > 0))
    if np.any(froude >= 1):
        raise ValueError("supercritical flow requires a momentum solver; diffusive approximation refused")
    cell_length = np.r_[lengths[0]/2, (lengths[:-1]+lengths[1:])/2, lengths[-1]/2]
    return {"heads_m": heads, "area_m2": area, "wetted_perimeter_m": perimeter,
            "velocity_m_s": velocity, "froude_number": froude,
            "shear_pa": tau, "friction_slope": friction,
            "water_storage_m3": float(area @ cell_length),
            "section_length_m": cell_length, "q_m3_s": np.full(count, q)}


def cavity_volume_m3(phi, spacing_m):
    """Oriented marching-cubes volume relative to fixed root boundary caps.

    The end caps are omitted in absolute volume. Their contribution cancels in
    differences because the update fixes a two-cell collar on every root face.
    This is a discrete surface volume measurement, not an analytical integral.
    """
    from skimage.measure import marching_cubes

    vertices, faces, _, _ = marching_cubes(phi.astype(np.float32), level=0,
                                          spacing=(spacing_m,)*3)
    a, b, c = vertices[faces].astype(float).transpose(1, 0, 2)
    # skimage's default face winding points into the positive region.
    return -float(np.einsum("ij,ij->i", a, np.cross(b, c)).sum() / 6)


def _check_ports(phi):
    """Require one sampled cavity joining exactly the two X root faces."""
    air = phi > 0
    _, count = label(air, generate_binary_structure(3, 1))
    if count != 1 or not air[0].any() or not air[-1].any():
        raise ValueError("single through-connected X-port cavity required")
    if (air[:, 0].any() or air[:, -1].any()
            or air[:, :, 0].any() or air[:, :, -1].any()):
        raise ValueError("cavity opens a non-port root face")


def _warp(phi, geometry, flow, retreat, spacing):
    """Pull back coordinates toward air; never interpret phi itself as distance."""
    axis, rings = geometry["axis_xyz_m"], geometry["rings_xyz_m"]
    origin = geometry["origin_xyz_m"]
    xyz = np.stack(np.meshgrid(*[np.arange(n) for n in phi.shape], indexing="ij"), axis=-1)
    points = origin + xyz * spacing
    flat = points.reshape(-1, 3)
    x = flat[:, 0]
    cy = np.interp(x, axis[:, 0], axis[:, 1])
    cz = np.interp(x, axis[:, 0], axis[:, 2])
    dy, dz = flat[:, 1] - cy, flat[:, 2] - cz
    radius = np.hypot(dy, dz)
    angle = np.mod(np.arctan2(dy, dz), 2*np.pi)
    angular = len(geometry["theta_rad"])
    coordinate = angle * angular / (2*np.pi)
    j0 = np.floor(coordinate).astype(int) % angular
    j1, t = (j0+1) % angular, coordinate - np.floor(coordinate)
    i0 = np.clip(np.searchsorted(axis[:, 0], x, side="right") - 1, 0, len(axis)-2)
    tx = np.clip((x-axis[i0, 0]) / (axis[i0+1, 0]-axis[i0, 0]), 0, 1)

    def interp(values):
        a = (1-t)*values[i0, j0] + t*values[i0, j1]
        b = (1-t)*values[i0+1, j0] + t*values[i0+1, j1]
        return (1-tx)*a + tx*b

    wall_radius = np.linalg.norm(rings[:, :, 1:] - axis[:, None, 1:], axis=2)
    wall = interp(wall_radius)
    displacement = interp(retreat)
    # Compact band, smooth wet/dry cutoff, and fixed boundary collars.
    band = np.clip(1 - np.abs(radius-wall)/(3*spacing), 0, 1)
    head = np.interp(x, axis[:, 0], flow["heads_m"])
    wet = np.clip((head-flat[:, 1])/spacing, 0, 1)
    edge = np.minimum(flat-origin, origin + spacing*(np.array(phi.shape)-1)-flat).min(axis=1)
    collar = np.clip((edge-2*spacing)/spacing, 0, 1)
    shift = np.minimum(displacement*band*wet*collar, radius/2)
    factor = np.divide(shift, radius, out=np.zeros_like(shift), where=radius > 0)
    query = flat.copy()
    query[:, 1] -= dy*factor
    query[:, 2] -= dz*factor
    warped = map_coordinates(phi, ((query-origin)/spacing).T, order=1, mode="nearest",
                              prefilter=False).reshape(phi.shape)
    # Mechanical removal only; deposition is deliberately not implemented.
    return np.maximum(phi, warped)


def run_erosion(volume, axis_xyz_m, config=ErosionConfig()):
    """Return immutable snapshots and explicit quasi-steady boundary/solid ledgers.

    All work is local until success; the caller's frozen input remains unchanged.
    Generated rock is capacity-limited and exported immediately. No travel time,
    mobile sediment storage, deposition or supply feedback is claimed.
    """
    validate_volume(volume)
    axis = np.asarray(axis_xyz_m, dtype=float)
    if len(axis) != config.station_count:
        raise ValueError("station count differs from explicit anchors")
    origin = np.asarray(volume["metadata"]["origin_xyz_m"], dtype=float)
    size = volume["metadata"]["size_m"]
    spacing = size / 2**config.reconstruction_depth
    if config.max_retreat_per_step_m > spacing/4:
        raise ValueError("retreat must not exceed one quarter of reconstruction spacing")
    phi = sample_lattice(volume, config.reconstruction_depth)
    _check_ports(phi)
    # Make temporary resampling and its parent identity explicit even at step 0.
    baseline = freeze_sampled_volume(phi, origin_xyz_m=origin, size_m=size,
        parent_identity_sha256=volume["identity_sha256"],
        world_seed=volume["metadata"]["world_seed"], max_nodes=config.max_nodes,
        operation={"algorithm": ALGORITHM_VERSION, "kind": "initial_resampling",
                   "config": asdict(config)})
    current = baseline
    phi = sample_lattice(current, config.reconstruction_depth)
    geometry = extract_sections(current, axis, angular_samples=config.angular_samples)
    tailwater = geometry["sections"][-1].floor_m + config.tailwater_depth_m
    flow = solve_flow(geometry, config, tailwater_head_m=tailwater)
    snapshots = [current]
    flows = [flow]
    history = []
    initial_storage = flow["water_storage_m3"]
    dt = config.duration_s/config.steps
    for step in range(config.steps):
        rings = geometry["rings_xyz_m"]
        wet = rings[:, :, 1] < flow["heads_m"][:, None]
        retreat = np.minimum(config.max_retreat_per_step_m,
            dt*config.erodibility_m_s_pa*np.maximum(flow["shear_pa"]-config.critical_shear_pa, 0))
        retreat = retreat[:, None]*wet
        # A simple declared dilute advective capacity (no sediment feedback).
        # It is an explicit engineering approximation with units m3 solid / s.
        capacity = config.discharge_m3_s * config.transport_solid_fraction
        before_measure = cavity_volume_m3(phi, spacing)
        geometry["origin_xyz_m"] = origin
        candidate_phi = _warp(phi, geometry, flow, retreat, spacing) if np.any(retreat) and capacity > 0 else phi
        raw_change = cavity_volume_m3(candidate_phi, spacing)-before_measure
        if raw_change < -1e-8:
            raise ValueError("discrete cavity volume decreased during removal")
        capacity_volume = capacity*dt
        scale = 1.0
        if raw_change > capacity_volume:
            lo, hi = 0., 1.
            for _ in range(24):
                scale = (lo+hi)/2
                trial = _warp(phi, geometry, flow, retreat*scale, spacing)
                change = cavity_volume_m3(trial, spacing)-before_measure
                if change <= capacity_volume:
                    lo = scale
                else:
                    hi = scale
            scale = lo
            candidate_phi = _warp(phi, geometry, flow, retreat*scale, spacing)
        changed = not np.array_equal(phi, candidate_phi)
        candidate = freeze_sampled_volume(candidate_phi, origin_xyz_m=origin, size_m=size,
            parent_identity_sha256=current["identity_sha256"],
            world_seed=volume["metadata"]["world_seed"], max_nodes=config.max_nodes,
            operation={"algorithm": ALGORITHM_VERSION, "step": step+1, "time_s": (step+1)*dt,
                       "config": asdict(config)}) if changed else current
        next_geometry = extract_sections(candidate, axis, angular_samples=config.angular_samples)
        next_flow = solve_flow(next_geometry, config, tailwater_head_m=tailwater)
        # Re-sample the actual published tree, not an unpublished candidate field.
        saved_phi = sample_lattice(candidate, config.reconstruction_depth)
        _check_ports(saved_phi)
        removed = cavity_volume_m3(saved_phi, spacing)-before_measure
        if removed < -1e-8 or removed > capacity_volume+1e-7:
            raise ValueError("published geometry exceeds solid transport budget")
        storage_change = next_flow["water_storage_m3"]-flow["water_storage_m3"]
        source_water = config.discharge_m3_s*dt
        refill, drain = max(storage_change, 0.), max(-storage_change, 0.)
        history.append({"step": step+1, "time_s": (step+1)*dt,
            "rock_removed_m3": removed, "exported_solid_m3": removed,
            "solid_balance_residual_m3": removed-removed, "capacity_solid_m3": capacity_volume,
            "retreat_scale": scale, "max_requested_retreat_m": float(np.max(retreat)*scale),
            "source_water_m3": source_water, "outlet_water_m3": source_water,
            "reservoir_refill_m3": refill, "reservoir_drain_m3": drain,
            "storage_change_m3": storage_change,
            "water_balance_residual_m3": source_water+refill-source_water-drain-storage_change,
            "volume_identity_sha256": candidate["identity_sha256"]})
        phi, current, geometry, flow = saved_phi, candidate, next_geometry, next_flow
        snapshots.append(current)
        flows.append(flow)
    return {"volumes": tuple(snapshots), "flows": tuple(flows), "history": history,
            "axis_xyz_m": readonly(axis), "config": asdict(config),
            "algorithm_version": ALGORITHM_VERSION, "tailwater_head_m": tailwater,
            "initial_storage_m3": initial_storage,
            "source_identity_sha256": volume["identity_sha256"],
            "scope": "single X-ordered star-shaped conduit; quasi-steady diffusive flow; "
                     "uniform wetted-wall shear; immediate capacity-limited solid export; "
                     "boundary reservoir re-equilibration; no deposition or pressure flow"}
