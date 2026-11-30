"""Apply local rock-wall weathering to a frozen scalar field and freeze the result."""

from dataclasses import asdict
import json

import numpy as np
from scipy.ndimage import distance_transform_edt

from terrain_pipeline.adaptive_volume import freeze_sampled_volume, sample_volume, validate_volume
from terrain_pipeline.common_infra import readonly
from terrain_pipeline.rockwall_geology import ROCK_ORDER, RockSection, response_table
from terrain_pipeline.rockwall_weathering import ALGORITHM_VERSION, evolve_wall

CATEGORY = "C"


def _sample_grid(volume, origin, size, count):
    """Sample vertex planes in small batches to bound transient query arrays."""
    result = np.empty((count, count, count))
    axes = [np.linspace(value, value + size, count) for value in origin]
    yy, zz = np.meshgrid(axes[1], axes[2], indexing="ij")
    points = np.column_stack((np.zeros(yy.size), yy.ravel(), zz.ravel()))
    for index, x in enumerate(axes[0]):
        points[:, 0] = x
        result[index] = sample_volume(volume, points)["phi_m"].reshape(count, count)
    return result


def weather_volume(volume, section, *, depth, shell_m, damage_width_m, dt_s, steps,
                   feeds=(), open_faces=(), wind=None, responses=None, protection_cells=1,
                   manning_n=.04, joint_acceleration=.65, max_nodes=250_000):
    """Process an explicitly selected local volume without resampling the world.

    The world-aligned work grid determines stock and material budgets. The
    scalar field changes only near opened cell centres, with separate checks
    at those centres. An unchanged result keeps the original geometry object.
    """
    validate_volume(volume)
    meta = volume["metadata"]
    if type(depth) is not int or not 2 <= depth <= 6:
        raise ValueError("wall working depth must be in [2, 6]")
    if not isinstance(section, RockSection) or section.world_seed != meta["world_seed"]:
        raise ValueError("the rock section and source volume must use the same world seed")
    origin = np.asarray(meta["origin_xyz_m"], dtype=float)
    size = meta["size_m"]
    count = 2**depth
    spacing = size / count
    feeds = tuple(feeds)
    open_faces = tuple(tuple(side) for side in open_faces)
    phi = _sample_grid(volume, origin, size, 2 * count + 1)
    centres = np.s_[1::2, 1::2, 1::2]
    solid = phi[centres] <= 0
    result = evolve_wall(solid, section, origin_xyz_m=origin, spacing_m=spacing,
                         shell_m=shell_m, damage_width_m=damage_width_m, dt_s=dt_s, steps=steps,
                         feeds=feeds, open_faces=open_faces, wind=wind, responses=responses,
                         protection_cells=protection_cells, manning_n=manning_n,
                         joint_acceleration=joint_acceleration)
    removed = solid & ~result["solid_xyz"]
    operation = {
        "algorithm": ALGORITHM_VERSION, "work_depth": depth, "work_spacing_m": spacing,
        "source_volume_identity_sha256": volume["identity_sha256"],
        "height_identity_sha256": meta.get("source_identity_sha256", (meta.get("operation") or {}).get("height_identity_sha256")),
        "shell_m": shell_m, "damage_width_m": damage_width_m, "step_s": dt_s,
        "steps": steps, "boundary_protection_cells": protection_cells, "manning_n": manning_n,
        "joint_acceleration": joint_acceleration,
        "geology": json.loads(section.declaration_json), "joint_split_fraction": section.split_fraction,
        "rock_response": {name: asdict(row) for name, row in zip(ROCK_ORDER, response_table(responses))},
        "feeds": [asdict(feed) for feed in feeds], "open_faces": open_faces,
        "wind": asdict(wind) if wind is not None else None,
    }
    if not removed.any():
        return result | {"volume": volume, "initial_solid_xyz": readonly(solid), "operation": operation}
    # Each opened voxel contributes a local cut, connected to removed face
    # neighbors but not expanded as far as diagonal work-cell centres.
    untouched = np.ones(phi.shape, dtype=bool)
    untouched[centres] = ~removed
    offset = distance_transform_edt(untouched)
    affected = offset <= 1
    phi[affected] = np.maximum(phi[affected], (.51 - .5 * offset[affected]) * spacing)
    edited = freeze_sampled_volume(phi, origin_xyz_m=origin, size_m=size,
                                   parent_identity_sha256=volume["identity_sha256"],
                                   world_seed=section.world_seed, operation=operation, max_nodes=max_nodes)
    coords = np.column_stack(np.indices(solid.shape).reshape(3, -1))
    points = origin + (coords + .5) * spacing
    edited_solid = sample_volume(edited, points)["phi_m"].reshape(solid.shape) <= 0
    if not np.array_equal(edited_solid, result["solid_xyz"]):
        raise RuntimeError("frozen volume does not preserve the edited working grid")
    return result | {"volume": edited, "initial_solid_xyz": readonly(solid), "operation": operation}
