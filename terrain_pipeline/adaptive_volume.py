"""Experimental, offline octree rock field; never called by default world generation.

X east, Y up, Z south, metres. Negative field values denote rock. A height
graph supplies the initial solid; explicit capsule cutters remove material.
This is an implicit field, not an exact Euclidean signed-distance field.
"""

from dataclasses import asdict, dataclass

import numpy as np

from terrain_pipeline.common_infra import (
    TerrainGrid,
    identity,
    load_bundle,
    readonly,
    save_bundle,
)
from terrain_pipeline.perlin_volume import PerlinNoise3D

CATEGORY = "C"
ALGORITHM_VERSION = "adaptive-volume-3-perlin"
_BASE_ALGORITHM_VERSION = "adaptive-volume-2-bounded-error"
FORMAT_VERSION = "adaptive-volume-npz-2"
_LEGACY_FORMAT = "adaptive-volume-npz-1"
# Child/corner index = 4*x_bit + 2*y_bit + z_bit.
_BITS = np.array([(x, y, z) for x in (0, 1) for y in (0, 1) for z in (0, 1)])
_MAX_NODES = 500_000


@dataclass(frozen=True)
class CapsuleCut:
    """An explicit geometric cutter, not a river or hydraulic process."""

    start_xyz_m: tuple[float, float, float]
    end_xyz_m: tuple[float, float, float]
    radius_m: float

    def __post_init__(self):
        for name in ("start_xyz_m", "end_xyz_m"):
            value = np.asarray(getattr(self, name), dtype=np.float64)
            if value.shape != (3,) or not np.isfinite(value).all():
                raise ValueError("capsule endpoints must be finite XYZ triples")
            object.__setattr__(self, name, tuple(float(v) for v in value))
        if not np.isfinite(self.radius_m) or self.radius_m <= 0:
            raise ValueError("capsule radius must be positive and finite")
        object.__setattr__(self, "radius_m", float(self.radius_m))


def _field(terrain, cutters, points, *, components=False):
    """Bilinear height implicit field minus the union of capsule cutters."""
    shape = points.shape[:-1]
    points = points.reshape(-1, 3)
    column = (points[:, 0] - terrain.x0_m) / terrain.dx_m
    row = (points[:, 2] - terrain.z0_m) / terrain.dz_m
    height = terrain.elevation_m
    ix = np.clip(np.floor(column).astype(int), 0, height.shape[1] - 2)
    iz = np.clip(np.floor(row).astype(int), 0, height.shape[0] - 2)
    tx, tz = np.clip(column - ix, 0, 1), np.clip(row - iz, 0, 1)
    ground = (
        (1 - tx) * (1 - tz) * height[iz, ix]
        + tx * (1 - tz) * height[iz, ix + 1]
        + (1 - tx) * tz * height[iz + 1, ix]
        + tx * tz * height[iz + 1, ix + 1]
    )
    phi = points[:, 1] - ground
    fields = [phi] if components else None
    for cutter in cutters:
        start = np.asarray(cutter.start_xyz_m)
        segment = np.asarray(cutter.end_xyz_m) - start
        length_squared = float(segment @ segment)
        if length_squared == 0:
            closest = start
        else:
            along = np.clip((points - start) @ segment / length_squared, 0, 1)
            closest = start + along[:, None] * segment
        cut_phi = np.linalg.norm(points - closest, axis=1) - cutter.radius_m
        if components:
            fields.append(-cut_phi)
        phi = np.maximum(phi, -cut_phi)
    if components:
        return np.stack(fields, axis=-1).reshape(shape + (len(cutters) + 1,))
    return phi.reshape(shape)


def _height_patch(terrain, lower, size, cache):
    """Exact bilinear reconstruction residual extrema on clipped source patches.

    The difference between source height and the cube-corner interpolant is
    bilinear on each source patch, so its extrema occur at patch corners.
    Cache XZ patches because vertically stacked cubes share the same heights.
    """
    key = (float(lower[0]), float(lower[2]), float(size))
    if key not in cache:
        axes = []
        for start, spacing, low in ((terrain.x0_m, terrain.dx_m, lower[0]),
                                    (terrain.z0_m, terrain.dz_m, lower[2])):
            first = int(np.floor((low - start) / spacing)) + 1
            stop = int(np.ceil((low + size - start) / spacing))
            interior = start + np.arange(first, stop) * spacing
            interior = interior[(interior > low) & (interior < low + size)]
            axes.append(np.r_[low, interior, low + size])
        x, z = np.meshgrid(*axes)
        points = np.stack((x, np.zeros_like(x), z), axis=-1)
        height = -_field(terrain, (), points)
        tx, tz = (x - lower[0]) / size, (z - lower[2]) / size
        reconstructed = ((1 - tx) * (1 - tz) * height[0, 0]
                         + tx * (1 - tz) * height[0, -1]
                         + (1 - tx) * tz * height[-1, 0]
                         + tx * tz * height[-1, -1])
        cache[key] = (float(np.max(np.abs(height - reconstructed))),
                      float(height.min()), float(height.max()))
    return cache[key]


def _error_bounds(terrain, cutters, lower, size, center_fields, corner_fields, cache):
    """Conservative sup-norm field error, including component-switching error.

    For distance d to a convex segment, Jensen gives I(d)>=d. Using the
    closest segment point to p gives I(d)<=sqrt(d(p)^2+V), where the corner
    interpolation variance V<=3*size^2/4. Thus a lower distance bound gives
    an upper interpolation-error bound without assuming a smooth Hessian.
    For max_i(f_i), also bound the gap introduced by switching components;
    sampling only the centre/faces would not bound an unseen internal cutter.
    """
    patch = np.array([_height_patch(terrain, p, size, cache) for p in lower])
    radius = np.sqrt(3) * size / 2
    errors = np.empty_like(center_fields)
    errors[:, 0] = patch[:, 0]
    low, high = np.empty_like(errors), np.empty_like(errors)
    low[:, 0] = lower[:, 1] - patch[:, 2]
    high[:, 0] = lower[:, 1] + size - patch[:, 1]
    for index, cutter in enumerate(cutters, 1):
        distance_lower = np.maximum(cutter.radius_m - center_fields[:, index] - radius, 0)
        errors[:, index] = radius**2 / (np.hypot(distance_lower, radius) + distance_lower)
        low[:, index] = corner_fields[:, :, index].min(axis=1)
        high[:, index] = cutter.radius_m - distance_lower
    # Exclude a component only when another dominates it throughout the cube.
    active = high >= low.max(axis=1, keepdims=True)
    corners = corner_fields.max(axis=2)
    gaps = (corners[:, :, None] - corner_fields).max(axis=1)
    # Capsule contributions are concave: their corner interpolation lies below
    # the actual contribution. Only ground has a two-sided residual here.
    gaps[:, 0] += errors[:, 0]
    bound = np.maximum(np.where(active, errors, 0).max(axis=1),
                       np.where(active, gaps, np.inf).min(axis=1))
    roundoff = 64 * np.finfo(float).eps * np.maximum(1, np.abs(corner_fields).max(axis=(1, 2)))
    return bound + roundoff


def build_volume(terrain, *, origin_xyz_m, size_m, max_depth=6,
                 cutters=(), max_nodes=250_000, field_tolerance_m=0.5, noise=None):
    """Freeze a bounded cube into a deterministic adaptive octree bundle.

    The full XZ footprint must lie inside an all-valid TerrainGrid (>=2x2).
    Uniform cells stop immediately. Crossing cells also stop when their
    conservative trilinear field-error bound fits field_tolerance_m. Cells
    with all corners strictly on one side cannot use that early exit, so
    hidden cavities still trigger subdivision. None selects sign-only mode.
    max_depth sets the smallest cell; unmet boundary tolerance is reported.
    max_nodes bounds storage growth and raises ValueError before exceeding it.
    No source terrain, river topology or other module is modified.
    Optional PerlinNoise3D adds A*N(world XYZ / wavelength) to the final field,
    perturbing both ground and cutter walls. Zero amplitude is exactly the
    original path, including its artifact identity. Noise is baked into corners;
    frozen queries never evaluate it or require the noise engine.
    """
    if (not isinstance(terrain, TerrainGrid)
            or min(terrain.elevation_m.shape) < 2 or not terrain.valid_mask.all()):
        raise ValueError("an all-valid TerrainGrid of at least 2x2 is required")
    origin = np.asarray(origin_xyz_m, dtype=np.float64)
    if origin.shape != (3,) or not np.isfinite(origin).all():
        raise ValueError("origin must be a finite XYZ triple")
    if not np.isfinite(size_m) or size_m <= 0:
        raise ValueError("size_m must be positive and finite")
    if type(max_depth) is not int or not 0 <= max_depth <= 12:
        raise ValueError("max_depth must be an integer from 0 to 12")
    if type(max_nodes) is not int or not 1 <= max_nodes <= _MAX_NODES:
        raise ValueError(f"max_nodes must be an integer from 1 to {_MAX_NODES}")
    if field_tolerance_m is not None:
        if (isinstance(field_tolerance_m, (bool, np.bool_))
                or not np.isfinite(field_tolerance_m) or field_tolerance_m <= 0):
            raise ValueError("field_tolerance_m must be positive and finite, or None")
        field_tolerance_m = float(field_tolerance_m)
    size_m = float(size_m)
    upper = origin + size_m
    finest = size_m / 2**max_depth
    if (not np.isfinite(upper).all() or np.any(origin + finest <= origin)
            or np.any(upper - finest >= upper)):
        raise ValueError("root or finest cell is not representable at this origin")
    x_max = terrain.x0_m + (terrain.elevation_m.shape[1] - 1) * terrain.dx_m
    z_max = terrain.z0_m + (terrain.elevation_m.shape[0] - 1) * terrain.dz_m
    if (origin[0] < terrain.x0_m or origin[2] < terrain.z0_m
            or upper[0] > x_max or upper[2] > z_max):
        raise ValueError("root XZ footprint lies outside source samples")
    cutters = tuple(cutters)
    if not all(isinstance(cut, CapsuleCut) for cut in cutters):
        raise ValueError("cutters must contain CapsuleCut instances")
    if noise is not None and not isinstance(noise, PerlinNoise3D):
        raise ValueError("noise must be PerlinNoise3D or None")
    if noise is not None and noise.amplitude_m == 0:
        noise = None
    noise_metadata = None
    noise_allowance = 0.0
    if noise is not None:
        noise_metadata = noise.metadata()
        noise_allowance = noise.evaluation_allowance_m(origin + _BITS * size_m)
        noise_metadata["root_evaluation_allowance_m"] = noise_allowance
        noise_metadata["application"] = "add to max(height_field, capsule_cut_fields)"
    slope_x = np.max(np.abs(np.diff(terrain.elevation_m, axis=1))) / terrain.dx_m
    slope_z = np.max(np.abs(np.diff(terrain.elevation_m, axis=0))) / terrain.dz_m
    lipschitz = float(np.hypot(1, np.hypot(slope_x, slope_z)))
    if noise is not None:
        lipschitz += noise.lipschitz_bound
    if not np.isfinite(lipschitz):
        raise ValueError("source slopes exceed field range")

    chunks = {key: [] for key in (
        "lower_xyz_m", "size_m", "first_child", "state", "corner_phi_m", "error_bound_m"
    )}
    height_cache = {}
    lower = origin[None, :]
    size = size_m
    node_count = 1
    for depth in range(max_depth + 1):
        count = len(lower)
        if field_tolerance_m is None:
            center_phi = _field(terrain, cutters, lower + size / 2)
            corner_phi = _field(terrain, cutters, lower[:, None, :] + _BITS * size)
        else:
            center_fields = _field(terrain, cutters, lower + size / 2, components=True)
            corner_fields = _field(terrain, cutters, lower[:, None, :] + _BITS * size, components=True)
            center_phi, corner_phi = center_fields.max(axis=1), corner_fields.max(axis=2)
        if noise is not None:
            center_phi = center_phi + noise.sample(lower + size / 2)
            corner_phi = corner_phi + noise.sample(
                (lower[:, None, :] + _BITS * size).reshape(-1, 3)).reshape(count, 8)
        # Strict comparison leaves tangencies unresolved rather than certifying them.
        radius_bound = lipschitz * np.sqrt(3) * size / 2 + 2 * noise_allowance
        state = np.where(center_phi > radius_bound, 1,
                         np.where(center_phi < -radius_bound, -1, 0)).astype(np.int8)
        error_bound = np.full(count, radius_bound)
        crossing = (corner_phi.min(axis=1) <= 0) & (corner_phi.max(axis=1) >= 0)
        candidate = np.flatnonzero((state == 0) & crossing)
        accurate = np.zeros(count, dtype=bool)
        if field_tolerance_m is not None and len(candidate):
            candidate_error = _error_bounds(
                terrain, cutters, lower[candidate], size, center_fields[candidate],
                corner_fields[candidate], height_cache)
            if noise is not None:
                candidate_error += noise.interpolation_error_bound_m(size, noise_allowance)
            error_bound[candidate] = np.minimum(radius_bound, candidate_error)
            accurate = crossing & (error_bound <= field_tolerance_m)
        split = (np.flatnonzero((state == 0) & ~accurate)
                 if depth < max_depth else np.array([], int))
        child_count = 8 * len(split)
        if node_count + child_count > max_nodes:
            raise ValueError("octree node budget exceeded; reduce depth or enlarge budget")
        first_child = np.full(count, -1, dtype=np.int64)
        first_child[split] = node_count + 8 * np.arange(len(split))
        for key, value in (
            ("lower_xyz_m", lower), ("size_m", np.full(count, size)),
            ("first_child", first_child), ("state", state),
            ("corner_phi_m", corner_phi),
            ("error_bound_m", error_bound),
        ):
            chunks[key].append(value)
        if not child_count:
            break
        lower = (lower[split, None, :] + _BITS * (size / 2)).reshape(-1, 3)
        size /= 2
        node_count += child_count

    arrays = {key: readonly(np.concatenate(values)) for key, values in chunks.items()}
    metadata = {
        "algorithm_version": ALGORITHM_VERSION if noise is not None else _BASE_ALGORITHM_VERSION,
        "format_version": FORMAT_VERSION,
        "status": "experimental_offline_geometry_only",
        "coordinates": "X east, Y up, Z south; metres",
        "sign": "negative rock; positive empty; zero boundary",
        "origin_xyz_m": origin.tolist(), "size_m": size_m,
        "max_depth": max_depth, "max_nodes": max_nodes,
        "field_tolerance_m": field_tolerance_m,
        "refinement": "sign_only" if field_tolerance_m is None else "bounded_field_error",
        "lipschitz_bound": lipschitz,
        "source_identity_sha256": terrain.identity_sha256,
        "source": terrain.metadata(), "world_seed": terrain.generation_seed,
        "cutters": [asdict(cut) for cut in cutters],
        "reconstruction": "leaf trilinear interpolation; not an exact distance field",
    }
    if noise_metadata is not None:
        metadata["noise"] = noise_metadata
    result = {"arrays": arrays, "metadata": metadata,
              "identity_sha256": identity(arrays, metadata)}
    validate_volume(result)
    return result


def validate_volume(volume):
    """Check the saved topology, geometry, finite samples and content identity."""
    arrays, meta = volume["arrays"], volume["metadata"]
    expected = {"lower_xyz_m", "size_m", "first_child", "state", "corner_phi_m"}
    if meta["format_version"] == FORMAT_VERSION:
        expected.add("error_bound_m")
    elif meta["format_version"] != _LEGACY_FORMAT:
        raise ValueError("unsupported volume format")
    if set(arrays) != expected:
        raise ValueError("unsupported volume arrays or format")
    lower, size = arrays["lower_xyz_m"], arrays["size_m"]
    child, state, phi = arrays["first_child"], arrays["state"], arrays["corner_phi_m"]
    count = len(size)
    if (not 1 <= count <= _MAX_NODES or lower.shape != (count, 3)
            or size.shape != (count,) or phi.shape != (count, 8)
            or child.shape != (count,) or state.shape != (count,)):
        raise ValueError("invalid octree array shapes")
    if (any(value.dtype != np.float64 for value in (lower, size, phi))
            or child.dtype != np.int64 or state.dtype != np.int8
            or not all(np.isfinite(value).all() for value in (lower, size, phi))
            or np.any(size <= 0) or not np.isin(state, (-1, 0, 1)).all()):
        raise ValueError("invalid octree values or dtypes")
    depth = meta["max_depth"]
    if (type(depth) is not int or not 0 <= depth <= 12
            or type(meta["max_nodes"]) is not int
            or not count <= meta["max_nodes"] <= _MAX_NODES):
        raise ValueError("invalid octree depth or node budget")
    root_size = meta["size_m"]
    if (size[0] != root_size or not np.array_equal(lower[0], meta["origin_xyz_m"])
            or np.any(size < root_size / 2**depth)):
        raise ValueError("octree root or resolution mismatch")
    parents = np.flatnonzero(child != -1)
    starts = child[parents]
    if (count != 1 + 8 * len(parents)
            or not np.array_equal(starts, 1 + 8 * np.arange(len(parents)))
            or np.any(starts <= parents) or np.any(state[parents] != 0)):
        raise ValueError("invalid octree child topology")
    indices = starts[:, None] + np.arange(8)
    if (not np.array_equal(size[indices], np.repeat(size[parents, None] / 2, 8, axis=1))
            or not np.array_equal(lower[indices],
                                  lower[parents, None, :] + _BITS * size[parents, None, None] / 2)):
        raise ValueError("octree children do not partition their parent")
    accurate = np.zeros(count, dtype=bool)
    if meta["format_version"] == FORMAT_VERSION:
        error = arrays["error_bound_m"]
        tolerance = meta["field_tolerance_m"]
        if (error.shape != (count,) or error.dtype != np.float64
                or not np.isfinite(error).all() or np.any(error < 0)):
            raise ValueError("invalid field error bounds")
        if tolerance is not None:
            if (isinstance(tolerance, bool) or not isinstance(tolerance, (int, float))
                    or not np.isfinite(tolerance) or tolerance <= 0):
                raise ValueError("invalid field tolerance")
            accurate = ((phi.min(axis=1) <= 0) & (phi.max(axis=1) >= 0)
                        & (error <= tolerance))
    if (np.any(phi[state == -1] >= 0) or np.any(phi[state == 1] <= 0)
            or np.any((state == 0) & (child == -1) & ~accurate & (size != root_size / 2**depth))):
        raise ValueError("octree leaf state mismatch")
    if volume["identity_sha256"] != identity(arrays, meta):
        raise ValueError("volume identity mismatch")
    return True


def sample_volume(volume, points_xyz_m):
    """Query only frozen tree data at finite Nx3 points (inclusive root bounds).

    phi_m is an approximation, with a field_error_bound_m per queried leaf.
    Boundary leaves meeting field tolerance are resolved approximations; this
    is not a bound on surface-position error. Unmet/hidden finest boundaries
    remain boundary_unresolved. Subcell features may remain unresolved.
    Coarse/fine interpolants are not guaranteed to be continuous across faces.
    """
    points = np.asarray(points_xyz_m, dtype=np.float64)
    if points.ndim != 2 or points.shape[1] != 3 or not np.isfinite(points).all():
        raise ValueError("query points must be a finite Nx3 array")
    arrays = volume["arrays"]
    lower, size, child = arrays["lower_xyz_m"], arrays["size_m"], arrays["first_child"]
    if np.any(points < lower[0]) or np.any(points > lower[0] + size[0]):
        raise ValueError("query outside volume root")
    leaf = np.zeros(len(points), dtype=np.int64)
    for _ in range(volume["metadata"]["max_depth"]):
        active = child[leaf] != -1
        if not active.any():
            break
        parent = leaf[active]
        bits = points[active] >= lower[parent] + size[parent, None] / 2
        leaf[active] = child[parent] + bits @ np.array([4, 2, 1])
    coordinate = (points - lower[leaf]) / size[leaf, None]
    weights = np.prod(np.where(_BITS[None, :, :], coordinate[:, None, :],
                               1 - coordinate[:, None, :]), axis=2)
    error = (arrays["error_bound_m"][leaf] if "error_bound_m" in arrays else
             volume["metadata"]["lipschitz_bound"] * np.sqrt(3) * size[leaf] / 2)
    accurate = np.zeros(len(leaf), dtype=bool)
    tolerance = volume["metadata"].get("field_tolerance_m")
    if tolerance is not None:
        phi = arrays["corner_phi_m"][leaf]
        accurate = (phi.min(axis=1) <= 0) & (phi.max(axis=1) >= 0) & (error <= tolerance)
    return {
        "phi_m": np.sum(weights * arrays["corner_phi_m"][leaf], axis=1),
        "leaf_index": leaf,
        "leaf_size_m": size[leaf],
        "field_error_bound_m": error,
        "boundary_unresolved": (arrays["state"][leaf] == 0) & ~accurate,
    }


def freeze_sampled_volume(phi_xyz_m, *, origin_xyz_m, size_m, parent_identity_sha256,
                          world_seed, max_nodes=250_000, operation=None):
    """Freeze a bounded dyadic reconstruction lattice as an adaptive octree.

    The lattice is temporary generation workspace, not the saved representation.
    All zero-crossing cells and their vertex halo retain the finest resolution;
    sign-uniform interiors coarsen. Bounds refer to the piecewise trilinear input
    lattice, not to an upstream analytical field or Euclidean distances.
    """
    from terrain_pipeline.common_infra import require_sha256_hex

    phi = np.asarray(phi_xyz_m, dtype=np.float64)
    if (phi.ndim != 3 or len(set(phi.shape)) != 1 or phi.shape[0] < 3
            or not np.isfinite(phi).all()):
        raise ValueError("finite cubic dyadic field lattice required")
    cells = phi.shape[0] - 1
    depth = cells.bit_length() - 1
    if cells != 2**depth or not 1 <= depth <= 7:
        raise ValueError("sampled reconstruction supports depths 1 through 7")
    origin = np.asarray(origin_xyz_m, dtype=np.float64)
    if (origin.shape != (3,) or not np.isfinite(origin).all()
            or not np.isfinite(size_m) or size_m <= 0
            or type(max_nodes) is not int or not 1 <= max_nodes <= _MAX_NODES):
        raise ValueError("invalid reconstruction root or budget")
    require_sha256_hex(parent_identity_sha256)
    spacing = float(size_m) / cells
    if (not np.isfinite(origin + size_m).all()
            or np.any(origin + spacing <= origin)
            or np.any(origin + size_m - spacing >= origin + size_m)):
        raise ValueError("unrepresentable reconstruction root")
    minimum = np.minimum.reduce([phi[x:x+cells, y:y+cells, z:z+cells]
                                 for x, y, z in _BITS])
    maximum = np.maximum.reduce([phi[x:x+cells, y:y+cells, z:z+cells]
                                 for x, y, z in _BITS])
    crossing = (minimum <= 0) & (maximum >= 0)
    halo = np.zeros(phi.shape, dtype=bool)
    for x, y, z in _BITS:
        halo[x:x+cells, y:y+cells, z:z+cells] |= crossing
    chunks = {key: [] for key in ("lower_xyz_m", "size_m", "first_child",
                                  "state", "corner_phi_m", "error_bound_m")}
    lower = np.zeros((1, 3), dtype=np.int64)
    count_total = 1
    width = cells
    for level in range(depth + 1):
        count = len(lower)
        corners = np.empty((count, 8), dtype=np.float64)
        states = np.empty(count, dtype=np.int8)
        errors = np.empty(count, dtype=np.float64)
        split = []
        grid = np.linspace(0, 1, width + 1)
        for index, low in enumerate(lower):
            xyz = low + _BITS * width
            values = phi[tuple(xyz.T)]
            corners[index] = values
            slices = tuple(slice(int(v), int(v + width + 1)) for v in low)
            region = phi[slices]
            sign = 1 if region.min() > 0 else -1 if region.max() < 0 else 0
            refine = level < depth and (sign == 0 or halo[slices].any())
            states[index] = 0 if refine else sign
            if refine:
                split.append(index)
            reconstructed = np.zeros(region.shape)
            for bits, value in zip(_BITS, values):
                weights = [grid if bit else 1 - grid for bit in bits]
                reconstructed += value * (weights[0][:, None, None]
                                            * weights[1][None, :, None]
                                            * weights[2][None, None, :])
            # Both fields are multilinear on every source cell, so the
            # supremum difference occurs at a source lattice vertex.
            errors[index] = float(np.abs(region - reconstructed).max())
        split = np.asarray(split, dtype=np.int64)
        if count_total + 8 * len(split) > max_nodes:
            raise ValueError("octree node budget exceeded during reconstruction")
        children = np.full(count, -1, dtype=np.int64)
        children[split] = count_total + 8 * np.arange(len(split))
        for key, value in (("lower_xyz_m", origin + lower * spacing),
                           ("size_m", np.full(count, width * spacing)),
                           ("first_child", children), ("state", states),
                           ("corner_phi_m", corners), ("error_bound_m", errors)):
            chunks[key].append(value)
        if not len(split):
            break
        lower = (lower[split, None, :] + _BITS * (width // 2)).reshape(-1, 3)
        width //= 2
        count_total += 8 * len(split)
    arrays = {key: readonly(np.concatenate(value)) for key, value in chunks.items()}
    gradients = [np.abs(np.diff(phi, axis=axis)).max() / spacing for axis in range(3)]
    metadata = {
        "algorithm_version": "adaptive-volume-sampled-1",
        "format_version": FORMAT_VERSION,
        "status": "experimental_offline_geometry_only",
        "coordinates": "X east, Y up, Z south; metres",
        "sign": "negative rock; positive empty; zero boundary",
        "origin_xyz_m": origin.tolist(), "size_m": float(size_m),
        "max_depth": depth, "max_nodes": max_nodes,
        "field_tolerance_m": None, "refinement": "sampled_zero_crossing_vertex_halo",
        "lipschitz_bound": float(np.linalg.norm(gradients)),
        "parent_identity_sha256": parent_identity_sha256, "world_seed": world_seed,
        "operation": operation, "sample_spacing_m": spacing,
        "reconstruction": "leaf trilinear; bounds relative to temporary input lattice only",
    }
    result = {"arrays": arrays, "metadata": metadata,
              "identity_sha256": identity(arrays, metadata)}
    validate_volume(result)
    return result


def save_volume(path, volume):
    """Publish a new NPZ bundle, refusing to overwrite an existing artifact."""
    save_bundle(path, volume, validator=validate_volume)


def load_volume(path, *, expected_sha256):
    """Cold-load a checked bundle without the original TerrainGrid or cutters."""
    return load_bundle(path, expected_sha256=expected_sha256, validator=validate_volume)
