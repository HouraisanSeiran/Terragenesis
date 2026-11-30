"""World-anchored geology and sparse joint blocks for a local rock wall."""

from dataclasses import dataclass
import json
import math

import numpy as np
from scipy.ndimage import binary_dilation, generate_binary_structure

from terrain_pipeline.common_infra import readonly, seed_mountains_v1
from terrain_pipeline.geology import (
    MAX_POINTS,
    ROCK_ORDER,
    ROCK_POSITION,
    joint_distance,
    normalize_faults,
    normalize_joints,
    normalize_stack,
    query_layers,
)

CATEGORY = "C"
ALGORITHM_VERSION = "rockwall-geology-1"
_FACE_NEIGHBORS = generate_binary_structure(3, 1)


@dataclass(frozen=True)
class RockResponse:
    """Bulk density, wet detachment, abrasion and intact joint strength.

    Rates are per unit active face area. The wind coefficient relates lost
    solid volume to impacting sand energy. Fabric weakens loading parallel to
    bedding or foliation; joint strength is a separate rock-mass input.
    """

    density_kg_m3: float
    water_threshold_pa: float
    water_erodibility_m_pa_s: float
    wind_abrasion_m3_j: float
    joint_cohesion_pa: float
    parallel_weakening: float
    source: str

    def __post_init__(self):
        for name in (
            "density_kg_m3", "water_threshold_pa", "water_erodibility_m_pa_s",
            "wind_abrasion_m3_j", "joint_cohesion_pa", "parallel_weakening",
        ):
            value = getattr(self, name)
            if isinstance(value, (bool, np.bool_)) or not math.isfinite(value) or value < 0:
                raise ValueError(f"{name} must be finite and nonnegative")
            object.__setattr__(self, name, float(value))
        if self.density_kg_m3 <= 0 or self.parallel_weakening > 0.95:
            raise ValueError("density must be positive; fabric weakening must be at most 0.95")
        if not isinstance(self.source, str) or not self.source.strip():
            raise ValueError("rock response provenance is required")


# Local experiment settings, not field measurements or a conversion from Mohs.
# Density [kg/m³], threshold [Pa], wet rate [m/(Pa·s)], abrasion [m³/J],
# effective joint cohesion [Pa], fractional weakening parallel to the fabric.
_TRIAL_ROWS = {
    "granite": (2700, 20, 1.1e-7, 1.1e-9, 160e3, .05),
    "basalt": (2900, 17, 1.5e-7, 1.5e-9, 120e3, .08),
    "andesite": (2600, 14, 1.8e-7, 1.7e-9, 95e3, .09),
    "rhyolite": (2470, 15, 1.7e-7, 1.7e-9, 90e3, .10),
    "gabbro": (3000, 23, .9e-7, .9e-9, 175e3, .05),
    "tuff": (1900, 5, 7e-7, 6e-9, 30e3, .25),
    "limestone": (2600, 11, 2.8e-7, 2.2e-9, 65e3, .25),
    "sandstone": (2400, 9, 4.0e-7, 3.2e-9, 55e3, .35),
    "shale": (2400, 3, 1.2e-6, 8e-9, 14e3, .55),
    "conglomerate": (2430, 8, 5e-7, 4e-9, 47e3, .22),
    "mudstone": (2220, 2, 1.6e-6, 9e-9, 11e3, .41),
    "dolomite": (2750, 13, 2.2e-7, 1.8e-9, 80e3, .24),
    "schist": (2740, 11, 3.6e-7, 3e-9, 45e3, .68),
    "gneiss": (2750, 18, 1.8e-7, 1.6e-9, 100e3, .50),
    "marble": (2700, 12, 2.9e-7, 2.5e-9, 66e3, .18),
    "quartzite": (2650, 26, .8e-7, .7e-9, 165e3, .24),
    "slate": (2750, 10, 3.3e-7, 2.8e-9, 48e3, .58),
    "hornfels": (2690, 22, 1.0e-7, 1.2e-9, 142e3, .10),
}


def trial_rock_responses():
    """Explicitly uncalibrated starting inputs, keyed to existing lithology IDs."""
    return {name: RockResponse(*_TRIAL_ROWS[name], "Terragenesis local rockwall trial; uncalibrated")
            for name in ROCK_ORDER}


@dataclass(frozen=True)
class RockSection:
    """Compact, immutable declarations; interior geology needs no fine labels."""

    declaration_json: str
    world_seed: int
    split_fraction: float

    @classmethod
    def from_declarations(cls, strata, joints, *, world_seed, faults=None, split_fraction=.55):
        stack = normalize_stack(strata)
        normalized_joints = normalize_joints(joints)
        if stack["status"] != "declared" or normalized_joints["status"] != "declared":
            raise ValueError("declared strata and three joint sets are required")
        sets = normalized_joints["sets"]
        if len(sets) != 3:
            raise ValueError("three independent joint sets are required to define bounded blocks")
        normals = np.array([_normal(entry["strike_deg"], entry["dip_deg"]) for entry in sets])
        if abs(np.linalg.det(normals)) < .05:
            raise ValueError("joint normals do not bound a three-dimensional block")
        if type(world_seed) is not int or not 0 <= world_seed < 2**64:
            raise ValueError("world seed must be an unsigned 64-bit integer")
        if not math.isfinite(split_fraction) or not 0 <= split_fraction <= 1:
            raise ValueError("split fraction must be in [0, 1]")
        declaration = {"strata": stack, "joints": normalized_joints, "faults": normalize_faults(faults)}
        return cls(json.dumps(declaration, sort_keys=True, allow_nan=False), world_seed, float(split_fraction))

    def geology_at(self, points_xyz_m):
        """Query layered material independently of any surface or block grid."""
        x, y, z = _points(points_xyz_m).T
        declaration = json.loads(self.declaration_json)
        return query_layers(x, z, y, declaration["strata"], faults=declaration["faults"])

    def blocks_at(self, points_xyz_m, *, damage_width_m):
        """Stable triplet identity from the joint intervals, with some smaller daughter blocks."""
        x, y, z = _points(points_xyz_m).T
        declaration = json.loads(self.declaration_json)
        width = float(damage_width_m)
        if not math.isfinite(width) or width <= 0:
            raise ValueError("joint damage width must be positive and finite")
        joints = joint_distance(x, z, y, declaration["joints"])["sets"]
        signed_cells = np.column_stack([
            j["signed_distance_m"] / j["spacing_m"] for j in joints
        ])
        nearest = np.column_stack([j["joint_index"] for j in joints])
        parent = nearest - (signed_cells < 0)
        fraction = signed_cells + (signed_cells < 0)
        key = parent * 2
        number = _block_number(parent, self.world_seed)
        split = ((number >> np.uint64(11)).astype(float) / 2**53 < self.split_fraction)
        axis = (number % np.uint64(3)).astype(int)
        rows = np.flatnonzero(split)
        key[rows, axis[rows]] += fraction[rows, axis[rows]] >= .5
        main_distance = np.min(np.column_stack([j["absolute_distance_m"] for j in joints]), axis=1)
        spacing = np.array([j["spacing_m"] for j in joints])
        distance = main_distance.copy()
        selected = axis[rows]
        distance[rows] = np.minimum(distance[rows], abs(fraction[rows, selected] - .5) * spacing[selected])
        weakness = np.clip(1 - distance / width, 0., 1.)
        return key, weakness

    @property
    def fabric_normal(self):
        stack = json.loads(self.declaration_json)["strata"]
        return np.array(_normal(stack["strike_deg"], stack["dip_deg"]))


def _normal(strike_deg, dip_deg):
    strike = math.radians(strike_deg)
    dip = math.radians(dip_deg)
    return (math.cos(strike) * math.sin(dip), math.cos(dip), math.sin(strike) * math.sin(dip))


def _points(points):
    xyz = np.asarray(points, dtype=float)
    if xyz.ndim != 2 or xyz.shape[1] != 3 or not np.isfinite(xyz).all():
        raise ValueError("finite Nx3 world coordinates are required")
    return xyz


def _block_number(parent, seed):
    derived = seed_mountains_v1(seed, "rockwall/joint-block-split")
    with np.errstate(over="ignore"):
        key = np.full(len(parent), derived, dtype=np.uint64)
        for index, multiplier in enumerate((0x9E3779B185EBCA87, 0xC2B2AE3D27D4EB4F, 0x165667B19E3779F9)):
            key ^= parent[:, index].astype(np.uint64) * np.uint64(multiplier)
        key = (key ^ (key >> np.uint64(30))) * np.uint64(0xBF58476D1CE4E5B9)
        key = (key ^ (key >> np.uint64(27))) * np.uint64(0x94D049BB133111EB)
        return key ^ (key >> np.uint64(31))


def wall_cells(solid_xyz, section, *, origin_xyz_m, spacing_m, shell_m, damage_width_m):
    """Label only rock within a face-connected shell of the actual air cells.

    Array order is XYZ. The far interior is represented by the declarations;
    a new exposed cell obtains its world-anchored layer and block on demand.
    Shell thickness is rounded up to a whole number of face-neighbor steps.
    """
    solid = np.asarray(solid_xyz)
    origin = np.asarray(origin_xyz_m, dtype=float)
    if solid.dtype != np.bool_ or solid.ndim != 3 or not min(solid.shape):
        raise ValueError("a nonempty XYZ rock mask is required")
    if origin.shape != (3,) or not np.isfinite(origin).all():
        raise ValueError("finite XYZ origin is required")
    if not (math.isfinite(spacing_m) and math.isfinite(shell_m)
            and spacing_m > 0 and shell_m >= spacing_m):
        raise ValueError("shell must be at least one positive cell spacing")
    steps = min(sum(solid.shape), math.ceil(shell_m / spacing_m))
    fine = solid & binary_dilation(~solid, structure=_FACE_NEIGHBORS, iterations=steps)
    ids = np.flatnonzero(fine)
    lattice = np.column_stack(np.unravel_index(ids, solid.shape))
    points = origin + (lattice + .5) * spacing_m
    if not len(ids):
        return {"cell_index": readonly(ids), "layer_index": readonly(np.empty(0, np.int64)),
                "rock_index": readonly(np.empty(0, np.int64)),
                "block_key": readonly(np.empty((0, 3), np.int64)),
                "joint_weakness": readonly(np.empty(0))}
    layer_chunks = [section.geology_at(points[start:start + MAX_POINTS])
                    for start in range(0, len(points), MAX_POINTS)]
    rock_index = np.concatenate([part["rock_index"] for part in layer_chunks])
    if (rock_index < 0).any():
        raise ValueError("rock wall extends outside declared stratigraphy")
    key, weakness = section.blocks_at(points, damage_width_m=damage_width_m)
    return {"cell_index": readonly(ids),
            "layer_index": readonly(np.concatenate([part["layer_index"] for part in layer_chunks])),
            "rock_index": readonly(rock_index),
            "block_key": readonly(key), "joint_weakness": readonly(weakness)}


def response_table(overrides=None):
    """Resolve per-rock trial or user-declared values in canonical lithology order."""
    table = trial_rock_responses()
    if overrides is not None:
        for name, response in overrides.items():
            if name not in ROCK_POSITION or not isinstance(response, RockResponse):
                raise ValueError(f"invalid rock response override for {name!r}")
            table[name] = response
    return tuple(table[name] for name in ROCK_ORDER)
