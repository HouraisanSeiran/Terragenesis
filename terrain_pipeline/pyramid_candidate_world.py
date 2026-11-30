"""Explicit S4b-a world feedback orchestration; no default generation changes.

The terrain callback owns the unchanged S4b-a recipe, including its transport
and drainage postprocessing. It receives None on pass one and metre-valued
fixed inland anchors on pass two. Saved regional climate samples are never
accepted as a substitute for a world climate solve.
"""
from pathlib import Path
from time import perf_counter
from dataclasses import dataclass
from types import SimpleNamespace

import numpy as np

from . import world_climate
from .common_infra import identity
from .pyramid_closed_basins import solve_closed_basins
from .pyramid_world import PyramidWorld, _climate_pass

VERSION = "pyramid-s4ba-world-feedback-1"
BASELINE_TAG = "terrain-base-s4b-a-r10"


@dataclass(frozen=True)
class EmbeddedWorldResult(PyramidWorld):
    world_level: object
    world_climate: dict


def _overlap_axis(n_source, source_first, source_dx, n_target, target_first, target_dx):
    from scipy.sparse import csr_matrix
    source_left = source_first + np.arange(n_source)*source_dx - source_dx/2
    target_left = target_first + np.arange(n_target)*target_dx - target_dx/2
    overlap = np.maximum(0., np.minimum(target_left[:, None]+target_dx,
        source_left[None, :]+source_dx) - np.maximum(target_left[:, None], source_left[None, :]))
    return csr_matrix(overlap)


def embed_region_world(region, context):
    """Cell-centre rectangular overlap, including partial coarse boundary cells.

    Fine support must lie wholly inside the world cell footprints. Coarse
    uncovered area retains the original context elevation and land fraction;
    land fraction >= 0.5 is land. No claim of S4b-a outside regional support.
    """
    from .pyramid_erosion import _LevelRouting
    from .pyramid_terrain_levels import raster_perimeter
    for axis, count in enumerate(region.bed_m.shape[::-1]):
        lo = region.origin_m[axis]-region.spacing_m/2
        hi = lo+count*region.spacing_m
        world_lo = context.origin_m[axis]-context.spacing_m/2
        world_hi = world_lo+context.bed_m.shape[1-axis]*context.spacing_m
        if lo < world_lo or hi > world_hi:
            raise ValueError("Regional cell footprints must lie inside world support")
    wx = _overlap_axis(region.bed_m.shape[1], region.origin_m[0], region.spacing_m,
                       context.bed_m.shape[1], context.origin_m[0], context.spacing_m)
    wz = _overlap_axis(region.bed_m.shape[0], region.origin_m[1], region.spacing_m,
                       context.bed_m.shape[0], context.origin_m[1], context.spacing_m)
    covered = np.asarray(wz.sum(axis=1))*np.asarray(wx.sum(axis=1)).T
    cell_area = context.spacing_m**2
    def mix(values, original):
        integral = (wx @ (wz @ np.asarray(values, float)).T).T
        mixed = (integral+(cell_area-covered)*original)/cell_area
        mixed[covered == 0] = original[covered == 0]
        return mixed
    bed = mix(region.bed_m, context.bed_m)
    land = mix(region.land, context.land) >= .5
    outlets = ~land | raster_perimeter(land.shape)
    receiver, order = _LevelRouting(context.mesh, outlets, None).route(bed)
    result = SimpleNamespace(bed_m=bed, land=land, origin_m=context.origin_m,
        spacing_m=context.spacing_m, receiver=receiver, order=order, mesh=context.mesh)
    return result, dict(rule="exact rectangular cell-overlap mean; uncovered original context",
        covered_world_cells=int(np.count_nonzero(covered)),
        region_area_m2=float(covered.sum()), land_rule="area fraction >= 0.5")


def _sample_climate(fields, world, region, storage=None):
    from .pyramid_terrain_levels import sample_level
    if storage is not None:
        storage = Path(storage)
        storage.mkdir(parents=True, exist_ok=True)
        result = {}
        for name, value in fields.items():
            shape = (value.shape[0], *region.bed_m.shape) if value.ndim == 3 else region.bed_m.shape
            path = storage / (name + '.npy')
            output = np.lib.format.open_memmap(path, mode='w+', dtype='float64', shape=shape)
            def sample(field):
                return sample_level(field, world.origin_m, world.spacing_m,
                    region.origin_m, region.spacing_m, region.bed_m.shape)
            if value.ndim == 3:
                for month in range(value.shape[0]):
                    output[month] = sample(value[month])
            else:
                output[:] = sample(value)
            output.flush()
            del output
            # Reopen without touching pages from earlier fields: bounded working set.
            result[name] = np.load(path, mmap_mode='r')
        return result
    return {name: (np.stack([sample_level(month, world.origin_m, world.spacing_m,
        region.origin_m, region.spacing_m, region.bed_m.shape) for month in value])
        if value.ndim == 3 else sample_level(value, world.origin_m, world.spacing_m,
        region.origin_m, region.spacing_m, region.bed_m.shape)) for name, value in fields.items()}


def solve_candidate_world(initial_m, land_mask, mesh, *, terrain_pass, world_seed,
                          terrain_identity, climate_config, work, progress=None,
                          world_context=None, world_context_identity=None,
                          file_backed_regional_climate=False):
    """Run terrain, climate, one Budyko classification, terrain, final climate.

    ``terrain_pass(inland_base_m)`` returns ``(ErosionLevel, report)``. Both
    calls must regenerate from the same initial physical inputs, never evolve
    the first bed for an extra model age. ``initial_m`` is the uplifted surface
    used for depression analysis, not the repaired pass-one final bed.
    Caller schedules resource checks and records process peak memory.
    """
    initial = np.asarray(initial_m)
    land = np.asarray(land_mask, dtype=bool)
    if (initial.ndim != 2 or initial.shape != land.shape or initial.shape != mesh.shape
            or not initial.size or not np.isfinite(initial).all()):
        raise ValueError("Finite initial uplifted surface, land and mesh must share a 2D grid")
    if not terrain_identity:
        raise ValueError("Explicit S4b-a physical input/recipe identity required")
    if world_context is not None and not world_context_identity:
        raise ValueError("Explicit retained exterior world identity required")
    cfg = world_climate.game_configuration(climate_config)
    key = identity(dict(initial_m=initial, land=land, node_x_m=mesh.node_x_m,
                        node_z_m=mesh.node_z_m), dict(
        version=VERSION, baseline=BASELINE_TAG, terrain_identity=terrain_identity,
        world_seed=world_seed, climate_config=cfg,
        spacing_m=mesh.spacing_m, world_context_identity=world_context_identity,
        **({'regional_storage': 'file-backed'} if file_backed_regional_climate else {})))
    timings = {}

    def step(name, run):
        if progress:
            progress(name)
        started = perf_counter()
        result = run()
        timings[name] = round(perf_counter() - started, 3)
        return result

    def terrain(anchors):
        level, report = terrain_pass(anchors)
        if (level.bed_m.shape != initial.shape or not np.array_equal(level.land, land)
                or level.spacing_m != mesh.spacing_m or not np.isfinite(level.bed_m).all()):
            raise ValueError("S4b-a callback changed world support or returned invalid bed")
        if anchors is not None:
            fixed = np.isfinite(anchors)
            if not np.array_equal(level.bed_m[fixed], anchors[fixed]):
                raise ValueError("S4b-a second pass did not preserve fixed inland base elevations")
        return level, report

    first, terrain1 = step("terrain_1", lambda: terrain(None))
    origin = (float(mesh.node_x_m[0]), float(mesh.node_z_m[0]))
    if tuple(first.origin_m) != origin:
        raise ValueError("Climate grid origin differs from basin mesh")
    world1, embedding = (embed_region_world(first, world_context)
        if world_context is not None else (first, None))
    climate1, climate_meta1 = step("climate_1", lambda: _climate_pass(
        world1, world_seed, key + ":terrain-1", cfg, Path(work) / "climate-1"))
    if world_context is not None:
        fields = ("monthly_precipitation_mm", "monthly_pet_mm") if file_backed_regional_climate else (
            "monthly_precipitation_mm", "monthly_pet_mm", "monthly_temperature_c")
        climate1 = _sample_climate({k: climate1[k] for k in fields}, world1, first,
            Path(work) / 'regional-climate-1' if file_backed_regional_climate else None)
    area = world_climate.cell_area_m2(initial.shape, origin, mesh.spacing_m, cfg)
    basins = step("classify_basins", lambda: solve_closed_basins(
        initial, land, mesh, climate1["monthly_precipitation_mm"],
        climate1["monthly_pet_mm"], cell_area_m2=area))
    del first, climate1, world1
    second, terrain2 = step("terrain_2", lambda: terrain(basins.inland_base_m))
    world2, _ = (embed_region_world(second, world_context)
        if world_context is not None else (second, None))
    climate2, climate_meta2 = step("climate_2", lambda: _climate_pass(
        world2, world_seed, key + ":terrain-2", cfg, Path(work) / "climate-2"))
    record = dict(version=VERSION, baseline=BASELINE_TAG, source_identity=key,
                  terrain_identity=terrain_identity, world_seed=world_seed,
                  feedback_iterations=1, seconds=timings,
                  embedding=embedding, exterior_world_identity=world_context_identity,
                  depression_surface="uplifted residual; not residual-U*age",
                  first=dict(terrain=terrain1, climate=climate_meta1),
                  final=dict(terrain=terrain2, climate=climate_meta2))
    record["identity"] = identity(dict(bed_m=second.bed_m, receiver=second.receiver,
        water_class=basins.water_class), dict(source_identity=key,
        first_climate=climate_meta1["identity"], final_climate=climate_meta2["identity"]))
    if world_context is not None:
        forcing_names = ("monthly_precipitation_mm", "monthly_pet_mm", "monthly_temperature_c",
                         "monthly_wind_x_m_s", "monthly_wind_z_m_s", "temperature_c")
        regional_forcing = {name: climate2[name] for name in forcing_names if name in climate2}
        record["regional_climate"] = "bilinear world forcing only; native runoff/stocks/routing not recomputed"
        return EmbeddedWorldResult(second, basins, _sample_climate(regional_forcing, world2, second,
                                   Path(work) / 'regional-climate-2' if file_backed_regional_climate else None),
                                   record, world2, climate2)
    return PyramidWorld(second, basins, climate2, record)
