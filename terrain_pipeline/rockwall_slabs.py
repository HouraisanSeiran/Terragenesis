"""Faceted rock shape presets for a local bedding plane."""

from collections.abc import Mapping
from dataclasses import dataclass

import numpy as np
from scipy.ndimage import distance_transform_edt, gaussian_filter
from scipy.spatial import HalfspaceIntersection, Voronoi
from scipy.spatial.transform import Rotation

ALGORITHM_VERSION = "rockwall-bedded-slabs-1"
FACETED_VERSION = "rockwall-angular-slabs-1"
MIXED_VERSION = "rockwall-mixed-fragments-1"
CREST_BLEND_VERSION = "rockwall-crest-blend-1"
MIXED_SPAN_RANGE_XZH_M = ((2.4, 1.25, .75), (5.6, 5.8, 4.2))
MIXED_CUT_COUNT_RANGE = (25, 36)
CRYSTAL_FACET_VERSION = "rockwall-crystal-facets-1"
CRYSTAL_FAMILIES = ("triclinic", "monoclinic", "orthorhombic", "tetragonal", "hexagonal", "cubic")


def _crystal_directions(family):
    """Representative form normals in XYZ, with Y as the principal axis."""
    if family == "triclinic":
        axes = [[1., .19, .23], [.26, 1., .31], [-.14, .41, 1.]]
    elif family == "monoclinic":
        axes = [[1., 0., .42], [0., 1., 0.], [.10, 0., 1.]]
    elif family == "orthorhombic":
        axes = [[1., 0., 0.], [.31, .95, 0.], [.31, -.95, 0.], [0., .57, .82], [0., -.57, .82]]
    elif family == "tetragonal":
        angle = np.arange(4) * np.pi / 2.
        axes = np.column_stack((np.cos(angle), np.full(4, .69), np.sin(angle)))
    elif family == "hexagonal":
        # The six-family convention includes the trigonal system here. Use a
        # trigonal rhombohedral form, not a six-sided column, in this trial.
        angle = np.deg2rad([0., 120., 240.])
        axes = np.column_stack((np.cos(angle), np.full(3, .87), np.sin(angle)))
    elif family == "cubic":
        axes = [[1., 1., 1.], [1., 1., -1.], [1., -1., 1.], [1., -1., -1.]]
    else:
        raise ValueError(f"unknown crystal family: {family}")
    axes = np.asarray(axes)
    unit = axes / np.linalg.norm(axes, axis=1)[:, None]
    return np.vstack((unit, -unit))


def _clip_crystal_faces(local, centre, cell, directions, seed):
    # A separate random stream preserves the original blocks and their cuts.
    rng = np.random.default_rng(np.random.SeedSequence([seed, 1891, int(cell)]))
    if rng.random() >= .66:
        return local
    # Nearby blocks share a broad orientation; a small site rotation avoids a
    # single template across the whole wall. All six options use the same draw.
    section = int(np.floor(centre[2] / 6.))
    patch_rng = np.random.default_rng(np.random.SeedSequence([seed, 3217, section & 0xffffffff]))
    angles = patch_rng.uniform([-18., -42., -17.], [18., 42., 17.])
    angles += rng.uniform(-6., 6., 3)
    normals = Rotation.from_euler("xyz", angles, degrees=True).apply(directions)
    choices = np.flatnonzero(normals[:, 0] < -.20)
    if not len(choices):
        choices = np.array([np.argmin(normals[:, 0])])
    for index in rng.permutation(choices)[:2]:
        normal = normals[index]
        support = float(np.max(_intersections(local) @ normal))
        depth = min(support * rng.uniform(.24, .38), rng.uniform(.33, .62))
        local = np.vstack((local, np.r_[normal, depth - support]))
    return local


def blend_rockwall_crest(field, spacing_m, crest_xy_by_z_m, *, frame_m, protected_xz,
                        sigma_m=.42, across_m=2.8, vertical_m=2.3):
    """Round the upper rim of a sampled rockwall before freezing its XYZ field.

    The guide is one (X, Y) point per Z sample in the field's local metres;
    nonfinite entries mark sections with no crest. Protected XZ columns are
    kept at their original field values for all heights.
    """
    crest = np.asarray(crest_xy_by_z_m)
    valid = np.isfinite(crest).all(axis=1)
    if not valid.any():
        return field.copy()

    def smoothstep(value):
        t = np.clip(value, 0., 1.)
        return t * t * (3. - 2. * t)

    # Compute the field filter only around the rim and its finite kernel halo.
    halo = round(2.7 * sigma_m / spacing_m)
    limits = np.array((across_m, vertical_m))
    lower = np.r_[(crest[valid].min(axis=0) - limits) / spacing_m, np.flatnonzero(valid)[0]]
    upper = np.r_[(crest[valid].max(axis=0) + limits) / spacing_m, np.flatnonzero(valid)[-1]]
    start = np.maximum(0, np.floor(lower).astype(int) - halo)
    stop = np.minimum(field.shape, np.ceil(upper).astype(int) + halo + 1)
    window = tuple(slice(lo, hi) for lo, hi in zip(start, stop, strict=True))
    ix, iy, iz = window
    patch = field[window]
    x, y, z = ((np.arange(lo, hi) * spacing_m).reshape(shape) for lo, hi, shape in
               zip(start, stop, ((-1, 1, 1), (1, -1, 1), (1, 1, -1)), strict=True))
    crest_x, crest_y = np.where(valid[:, None], crest, 0.)[iz].T
    radial = np.hypot((x - crest_x) / across_m, (y - crest_y) / vertical_m)
    end_distance = distance_transform_edt(np.pad(valid, 1))[1:-1] * spacing_m
    weight = smoothstep((1. - radial) / .74)
    weight *= smoothstep((end_distance[iz] - spacing_m) / .75)
    for axis, coordinate in enumerate((x, y, z)):
        frame_clearance = np.minimum(coordinate, (field.shape[axis] - 1) * spacing_m - coordinate) - frame_m
        weight *= smoothstep(frame_clearance / .75)
    if np.any(protected_xz):
        bed_clearance = distance_transform_edt(~protected_xz) * spacing_m
        weight *= smoothstep(bed_clearance[ix, iz][:, None, :] / .75)

    softened = gaussian_filter(patch, sigma_m / spacing_m, radius=halo, mode="nearest")
    result = field.copy()
    result[window] = patch + weight * (softened - patch)
    return result


@dataclass(frozen=True)
class SlabPreset:
    """Dimensions in metres; pitch is the nominal width between joint sites."""

    pitch_m: float
    thickness_m: float
    joint_gap_m: float
    bevel_m: float
    side_lean_deg: float = 0.
    cap_lean_deg: float = 0.
    corner_cut_m: float = 0.

    def __post_init__(self):
        dims = (self.pitch_m, self.thickness_m, self.joint_gap_m, self.bevel_m)
        if (not np.isfinite(dims).all() or min(dims) <= 0. or 2 * self.bevel_m >= self.thickness_m
                or self.joint_gap_m / 2 + self.bevel_m >= self.pitch_m / 4):
            raise ValueError("invalid slab dimensions")
        angles = (self.side_lean_deg, self.cap_lean_deg, self.corner_cut_m)
        if (not np.isfinite(angles).all() or min(angles) < 0. or self.side_lean_deg > 40.
                or self.cap_lean_deg > 10. or self.corner_cut_m > self.thickness_m / 2.):
            raise ValueError("invalid facet angles or corner depth")


@dataclass(frozen=True)
class Slab:
    """An intersection of world-space planes; the first two are bedding faces."""

    planes: np.ndarray
    vertices_xyz_m: np.ndarray
    site_xyz_m: np.ndarray
    side_count: int


def _planes(normals, cut):
    norm = np.linalg.norm(normals, axis=1)
    return np.column_stack((normals / norm[:, None], -cut / norm))


def _intersections(local):
    return HalfspaceIntersection(local, np.zeros(3)).intersections


def _angular_planes(edge, radius, normal, preset, rng):
    """Cut different angles from one cell while staying inside the original joints."""
    half = preset.thickness_m / 2.
    caps = np.stack((normal, -normal))
    bounds = _planes(np.vstack((caps, edge)), np.r_[half, half, radius])
    vertices = _intersections(bounds)

    # Independent tilt along the bed for each cap, moderated on unusually wide cells.
    cap_jitter = rng.normal(size=(2, 3))
    cap_jitter -= (cap_jitter @ normal)[:, None] * normal
    cap_jitter /= np.linalg.norm(cap_jitter, axis=1)[:, None]
    cap_jitter *= np.tan(np.deg2rad(preset.cap_lean_deg * rng.uniform(.42, 1., (2, 1))))
    inward = np.maximum(-(vertices @ cap_jitter.T).min(axis=0), 0.)
    factor = np.minimum(1., .30 * half / np.maximum(inward, 1e-12))
    cap_planes = _planes(caps + cap_jitter * factor[:, None], half - inward * factor)

    # Give each side a different batter. The original sides still guard the joint.
    side_lean = np.tan(np.deg2rad(preset.side_lean_deg * rng.uniform(.35, 1., len(edge))))
    side_lean *= rng.choice((-1., 1.), len(edge))
    slope = edge + side_lean[:, None] * normal
    setback = half * np.abs(side_lean) * rng.uniform(.40, .85, len(edge))
    middle = _planes(slope, radius - np.minimum(setback, .25 * radius))
    # Unequal rims: each rim angle and width are sampled independently.
    weights = rng.uniform(.44, 1.45, (2, len(edge)))
    rim_width = preset.bevel_m * rng.uniform(.40, 2.05, (2, len(edge)))
    rakes = edge[None, :, :] + weights[:, :, None] * caps[:, None, :]
    rim_limit = radius[None, :] + weights * half - rim_width
    rims = _planes(rakes.reshape(-1, 3), np.maximum(rim_limit.ravel(), np.tile(radius, 2) * .70))
    local = np.vstack((cap_planes, bounds, middle, rims))

    if preset.corner_cut_m == 0.:
        return local
    # Tilt corner fractures by a different weighted blend of their incident planes.
    # Compare against the current polyhedron so each accepted cut produces a face.
    base_plane_count = len(local)
    for side in (1., -1.):
        for _ in range(int(rng.integers(2, 5))):
            vertices = _intersections(local)
            heights = side * (vertices @ normal)
            corners = np.flatnonzero(heights > .26 * half)
            if len(corners) == 0:
                break
            for row in rng.permutation(corners):
                at_corner = np.flatnonzero(np.abs(local[:, :3] @ vertices[row] + local[:, 3]) < 1e-8)
                if len(at_corner) < 3 or at_corner.max() >= base_plane_count:
                    continue
                ray = rng.uniform(.2, 1.4, len(at_corner)) @ local[at_corner, :3]
                ray /= np.linalg.norm(ray)
                support = float(vertices[row] @ ray)
                depth = min(preset.corner_cut_m * rng.uniform(.34, 1.), .40 * support)
                if depth > 1e-6:
                    local = np.vstack((local, np.r_[ray, depth - support]))
                    break
    return local


def bed_slabs(sites_xz_m, selected, *, height_at_anchor_m, bedding_gradient_xz,
              anchor_xz_m, preset, facet_seed=0):
    """Lift finite Voronoi footprints into a bed and chamfer both rims with planes.

    Joint gaps use half their width per adjacent slab. The angular preset
    leans and truncates the original cell independently at each site.
    """
    sites = np.asarray(sites_xz_m, dtype=float)
    grad = np.asarray(bedding_gradient_xz, dtype=float)
    anchor = np.asarray(anchor_xz_m, dtype=float)
    if (sites.ndim != 2 or sites.shape[1] != 2 or grad.shape != (2,) or anchor.shape != (2,)
            or not all(np.isfinite(a).all() for a in (sites, grad, anchor, height_at_anchor_m))):
        raise ValueError("invalid bedding coordinates")
    graph = Voronoi(sites - anchor)
    adjacent = [[] for _ in sites]
    for a, b in graph.ridge_points:
        adjacent[a].append(b)
        adjacent[b].append(a)
    normal = np.array([-grad[0], 1., -grad[1]])
    normal /= np.linalg.norm(normal)
    half = preset.thickness_m / 2.
    for cell in selected:
        if -1 in graph.regions[graph.point_region[cell]]:
            raise ValueError("selected slab footprint requires an enclosing ring of sites")
        xz = sites[cell]
        centre = np.array([xz[0], height_at_anchor_m + (xz - anchor) @ grad, xz[1]])
        delta = sites[sorted(adjacent[cell])] - xz
        length = np.linalg.norm(delta, axis=1)
        edge = np.zeros((len(delta), 3))
        edge[:, [0, 2]] = delta / length[:, None]
        radius = length / 2. - preset.joint_gap_m / 2.
        if np.any(radius <= preset.bevel_m):
            raise ValueError("joint and bevel leave insufficient space for the selected slab")
        if preset.side_lean_deg or preset.cap_lean_deg or preset.corner_cut_m:
            rng = np.random.default_rng(np.random.SeedSequence([facet_seed, int(cell)]))
            local = _angular_planes(edge, radius, normal, preset, rng)
        else:
            normals = np.vstack((normal, -normal, edge, edge + normal, edge - normal))
            cut = np.r_[half, half, radius, radius + half - preset.bevel_m, radius + half - preset.bevel_m]
            local = _planes(normals, cut)
        vertices = _intersections(local) + centre
        world = local.copy()
        world[:, 3] -= world[:, :3] @ centre
        yield Slab(world, vertices, centre, len(edge))


def slab_faces(slab):
    """Return the actual outward plane and ordered polygon of each exposed face."""
    seen = set()
    for nx, ny, nz, offset in slab.planes:
        normal = np.array([nx, ny, nz])
        idx = tuple(np.flatnonzero(np.abs(slab.vertices_xyz_m @ normal + offset) < 1e-7))
        if len(idx) < 3 or idx in seen:
            continue
        seen.add(idx)
        points = slab.vertices_xyz_m[list(idx)]
        centred = points - points.mean(axis=0)
        u = np.cross(normal, np.eye(3)[np.argmin(np.abs(normal))])
        u /= np.linalg.norm(u)
        v = np.cross(normal, u)
        order = np.argsort(np.arctan2(centred @ v, centred @ u))
        yield normal, points[order]


def mixed_slabs(sites_zh_m, selected, centres_xyz_m, *, bedding_gradient_xz, seed,
                horizontal_stretch=1.65, joint_gap_m=.16, broad_cut_count=None, crystal_family=None):
    """Fill irregular wall-plane cells with individual tapered and chipped rocks.

    Z is horizontal along the cliff, H is elevation after removing bedding dip.
    Each XYZ centre must project back to its site (up to a common H offset).
    The projected Voronoi boundaries remain hard limits, so adjoining rocks can
    differ in all three dimensions without entering one another's interiors.
    The optional crystal family adds bounded cuts to some blocks after ordinary
    chipping. A mapping assigns families by stable site index; omitted sites
    receive no family. Both forms preserve the centres and joint envelope.
    """
    if isinstance(crystal_family, Mapping):
        directions_by_family = {family: _crystal_directions(family) for family in set(crystal_family.values())}
        directions_by_cell = {cell: directions_by_family[family] for cell, family in crystal_family.items()}
        uniform_directions = None
    else:
        directions_by_cell = {}
        uniform_directions = None if crystal_family is None else _crystal_directions(crystal_family)
    sites = np.asarray(sites_zh_m) / (horizontal_stretch, 1.)
    graph = Voronoi(sites)
    adjacent = [[] for _ in sites]
    for a, b in graph.ridge_points:
        adjacent[a].append(b)
        adjacent[b].append(a)
    gx, gz = bedding_gradient_xz
    bedding = np.array([-gx, 1., -gz])
    bedding /= np.linalg.norm(bedding)
    for cell, centre in zip(selected, centres_xyz_m, strict=True):
        if -1 in graph.regions[graph.point_region[cell]]:
            raise ValueError("selected fragment requires an enclosing ring of sites")
        rng = np.random.default_rng(np.random.SeedSequence([seed, int(cell)]))
        delta = sites[sorted(adjacent[cell])] - sites[cell]
        length = np.linalg.norm(delta, axis=1)
        nz, nh = (delta / length[:, None]).T
        edge = np.column_stack((-gx * nh, nh, nz / horizontal_stretch - gz * nh))
        radii = length / 2. - joint_gap_m / 2. * np.linalg.norm(edge, axis=1)
        if np.any(radii <= 0.):
            raise ValueError("fragment centres are too close for the joint gap")
        boundary = _planes(edge, radii)

        # Three separate draws vary depth, width and height. Oblique front
        # and end planes break the silhouette even before the corner cuts.
        span_x, span_z, span_h = rng.uniform(*MIXED_SPAN_RANGE_XZH_M)
        front_share = rng.uniform(.30, .62)
        normals = np.vstack(([-1., *rng.uniform(-.48, .48, 2)],
                             [1., *rng.uniform(-.28, .28, 2)],
                             [rng.uniform(-.22, .22), rng.uniform(-.25, .25), 1.],
                             [rng.uniform(-.22, .22), rng.uniform(-.25, .25), -1.],
                             bedding + rng.uniform(-.10, .10, 3), -bedding + rng.uniform(-.10, .10, 3)))
        splits = rng.uniform(.34, .66, 2)
        limits = np.r_[front_share * span_x, (1. - front_share) * span_x,
                       span_z * splits[0], span_z * (1. - splits[0]),
                       span_h * splits[1], span_h * (1. - splits[1])]
        local = np.vstack((_planes(normals, limits)[[4, 5, 0, 1, 2, 3]], boundary))

        # Alternate broad fractures with small chips. Add actual support cuts
        # around the front and rims, instead of another uniform bevel ring.
        cut_count = int(rng.integers(*MIXED_CUT_COUNT_RANGE, endpoint=True))
        if broad_cut_count is not None:
            cut_count = broad_cut_count
        for cut_index in range(cut_count):
            vertices = _intersections(local)
            broad = broad_cut_count is not None or cut_index % 3 == 0
            candidates = vertices
            if cut_index % 3 != 2:
                candidates = vertices[vertices[:, 0] <= np.median(vertices[:, 0])]
            corner = candidates[rng.integers(len(candidates))]
            sides = np.flatnonzero(np.abs(local[:, :3] @ corner + local[:, 3]) < 1e-8)
            direction = rng.uniform(.25, 1.6, len(sides)) @ local[sides, :3]
            direction /= np.linalg.norm(direction)
            support = float(corner @ direction)
            if broad:
                depth = min(support * rng.uniform(.16, .34), rng.uniform(.29, .72))
            else:
                depth = min(support * rng.uniform(.09, .23), rng.uniform(.13, .38))
            local = np.vstack((local, np.r_[direction, depth - support]))
        directions = directions_by_cell.get(cell, uniform_directions)
        if directions is not None:
            local = _clip_crystal_faces(local, centre, cell, directions, seed)
        vertices = _intersections(local) + centre
        world = local.copy()
        world[:, 3] -= world[:, :3] @ centre
        yield Slab(world, vertices, centre, len(edge))


def stamp_slabs(shape, spacing_m, slabs, *, support_spacing_m=None):
    """Sample convex rocks, optionally fixing their evaluation support to a coarser grid."""
    field = np.full(shape, np.inf, dtype=np.float32)
    support_spacing = spacing_m if support_spacing_m is None else support_spacing_m
    stride = round(support_spacing / spacing_m)
    if stride < 1 or not np.isclose(support_spacing, spacing_m * stride):
        raise ValueError("rock support spacing must be a positive multiple of the sample spacing")
    for slab in slabs:
        vertices = slab.vertices_xyz_m / support_spacing
        lo = np.maximum((np.floor(vertices.min(axis=0)).astype(int) - 2) * stride, 0)
        hi = np.minimum((np.ceil(vertices.max(axis=0)).astype(int) + 3) * stride, shape)
        if np.any(lo >= hi):
            continue
        axes = [(np.arange(a, b) * spacing_m).astype(np.float32) for a, b in zip(lo, hi)]
        x, y, z = np.meshgrid(*axes, indexing="ij", sparse=True)
        sample = np.full(tuple(hi - lo), -np.inf, dtype=np.float32)
        for nx, ny, nz, offset in slab.planes:
            np.maximum(sample, x * nx + y * ny + z * nz + offset, out=sample)
        window = tuple(slice(a, b) for a, b in zip(lo, hi))
        np.minimum(field[window], sample, out=field[window])
    return field
