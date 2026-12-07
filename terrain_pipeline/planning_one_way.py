"""Plan from one climate calculation and physically settled drainage basins."""
import json
from dataclasses import asdict, dataclass, field, replace
from hashlib import sha256
from pathlib import Path

import numpy as np

from .climate_forcing import MONTH_DAYS
from .drainage import accumulate_flow
from .planning_basin_sediment import ISOSTATIC_LIFT, BasinForcing, FanForcing
from .planning_climate import (
    MACRO_SPACING_M,
    PlanningClimate,
    aggregate_to_macro,
    compute_planning_climate,
)
from .planning_construction import _atomic_npz
from .planning_flow import annual_discharge
from .planning_residual_pools import (
    settle_planning_pools,
    unresolved_terminals,
    water_surface,
)
from .planning_scheduler import (
    PET,
    RUNOFF,
    P,
    array_sha,
    file_sha,
    json_text,
    planning_runoff_mm,
)
from .pyramid_closed_basins import ClosedBasinForcing, classify_closed_basins
from .pyramid_depression_repair import _coordinate_keys, _gm_route
from .pyramid_erosion import _build_level_mesh
from .world_lowland_roughness import LowlandRoughness, coastal_taper, world_roughness

CATEGORY = "A"
VERSION = "planning-one-way-3"


@dataclass(frozen=True)
class PlanningTerrain:
    initial: np.ndarray
    erodibility: np.ndarray
    land: np.ndarray
    outlets: np.ndarray
    boundary: np.ndarray
    origin_m: tuple[float, float]
    spacing_m: float
    world_seed: int


@dataclass(frozen=True)
class OneWayOptions:
    age_myr: float
    mesh_workers: int = 2
    lowland_roughness: LowlandRoughness = field(default_factory=LowlandRoughness)

    def __post_init__(self):
        if not np.isfinite(self.age_myr) or self.age_myr <= 0.:
            raise ValueError("Planning age must be finite and positive")


@dataclass(frozen=True)
class FanPlanningOptions(OneWayOptions):
    """R37e inlet-anchored fan fill. Adopted column: F0 (``bury_m=0``, user 2026-12-05); 40 m stays a test column."""

    bury_m: float = 0.

    def __post_init__(self):
        super().__post_init__()
        if self.bury_m not in (0., 40.):
            raise ValueError("Test columns use 0 or 40 m burial depth")


def _identity(terrain, options):
    fields = ("initial", "erodibility", "land", "outlets", "boundary")
    modules = ("planning_one_way", "planning_basin_sediment", "planning_climate", "planning_flow",
               "pyramid_closed_basins", "pyramid_depression_repair", "planning_residual_pools",
               "world_lowland_roughness")
    if isinstance(options, FanPlanningOptions):
        modules += ("planning_basin_fans", "planning_residual_breach")
    return json.loads(json_text({
        "version": VERSION, "options": asdict(options), "origin_m": terrain.origin_m,
        "spacing_m": terrain.spacing_m, "seed": terrain.world_seed,
        "fields": {name: array_sha(getattr(terrain, name)) for name in fields},
        "modules": {name: file_sha(Path(__file__).with_name(f"{name}.py")) for name in modules},
    }))


def _climate(terrain, original, path, run_id):
    if path.exists():
        with np.load(path, allow_pickle=False) as saved:
            metadata = json.loads(str(saved["meta"]))
            if metadata["run_identity"] != run_id or metadata["source_bed_sha"] != array_sha(original):
                raise ValueError("Saved original climate belongs to a different planning run")
            raw = {key: saved[key] for key in saved.files if key != "meta"}
        return PlanningClimate(metadata["grid"], raw, metadata, metadata["identity"], land40=raw["land40"]), raw
    climate = compute_planning_climate(original, terrain.land, terrain.origin_m, terrain.spacing_m, terrain.world_seed)
    raw = {key: value for key, value in climate.arrays.items() if value.ndim == 3 and value.shape[0] == 12}
    raw["bed40"], _ = aggregate_to_macro(original, terrain.land, terrain.origin_m, terrain.spacing_m, MACRO_SPACING_M)
    raw["land40"] = climate.land40
    _atomic_npz(path, **raw, meta=json_text({
        "grid": climate.grid, "identity": climate.identity, "run_identity": run_id,
        "source_bed_sha": array_sha(original),
    }))
    return climate, raw


def _route(work, outlets, sinks, gap, seed):
    surface = water_surface(work)
    mesh = work.mesh
    terminal = outlets.ravel() | sinks
    unresolved = unresolved_terminals(surface, terminal, gap, mesh.indptr, mesh.indices)
    keys = _coordinate_keys(mesh, seed)
    receiver, toward, _ = _gm_route(
        surface, terminal | unresolved, mesh.indptr, mesh.indices, mesh.node_x_m, mesh.node_z_m, keys)
    order = np.lexsort((toward, surface))
    return receiver, order, keys, unresolved


def _initial_surface(terrain, options, mesh):
    original = np.where(terrain.outlets, terrain.boundary, terrain.initial).astype(float)
    if options.lowland_roughness.sigma_m == 0.:
        return original, np.zeros_like(original)
    unit = world_roughness(mesh.node_x_m, mesh.node_z_m, terrain.world_seed, options.lowland_roughness)
    roughness = unit.reshape(original.shape) * coastal_taper(terrain.land, terrain.spacing_m)
    roughness[terrain.outlets | ~terrain.land] = 0.
    changed = roughness != 0.
    original[changed] += roughness[changed]
    return original, roughness


def _discharge(receiver, order, runoff, land, cell_area):
    annual = annual_discharge(receiver, order, runoff.sum(axis=0, dtype=float), land, cell_area)
    monthly = np.empty_like(runoff, dtype=float)
    for month, days in enumerate(MONTH_DAYS):
        local = np.where(land, runoff[month] * cell_area * .001, 0.)
        volume = accumulate_flow(receiver, order, local.ravel()).reshape(land.shape)
        monthly[month] = volume / (days * 86400.)
    return annual, monthly


def _atomic_json(path, data):
    temporary = path.with_suffix(".writing")
    temporary.write_text(json_text(data) + "\n", encoding="utf8")
    temporary.replace(path)


def plan_one_way(terrain, options, output_directory, *, log=None):
    """Classify the initial surface, then settle its pools and any residual pits."""
    out = Path(output_directory)
    out.mkdir(parents=True, exist_ok=True)
    land = terrain.land
    shape = land.shape
    identity = _identity(terrain, options)
    run_id = sha256(json_text(identity).encode("utf8")).hexdigest()
    mesh = _build_level_mesh(shape, terrain.spacing_m, terrain.origin_m,
                             terrain.world_seed, mesh_workers=options.mesh_workers)
    original, roughness = _initial_surface(terrain, options, mesh)
    climate_path = out / "k8.npz"
    resumed = climate_path.is_file()
    climate, raw = _climate(terrain, original, climate_path, run_id)
    if log:
        log({"event": "original_climate", "identity": climate.identity, "resumed": resumed})
    climate.arrays[RUNOFF] = planning_runoff_mm(climate.arrays)
    coords = (mesh.node_x_m.reshape(shape), mesh.node_z_m.reshape(shape))
    sampled = {key: climate.at_points(key, *coords, land=land) for key in (P, PET, RUNOFF)}
    runoff = sampled[RUNOFF]
    forcing = ClosedBasinForcing(outlet_mask=terrain.outlets, monthly_runoff_mm=runoff, exclude_marine=True)

    def classify(surface, outlets):
        return classify_closed_basins(surface, land, mesh, sampled[P], sampled[PET], replace(forcing, outlet_mask=outlets))

    closed = classify(original, terrain.outlets)
    if log:
        log({"event": "classified_raw_basins", "count": len(closed.records)})
    params = BasinForcing(options.age_myr)
    if isinstance(options, FanPlanningOptions):
        params = FanForcing(options.age_myr, bury_m=options.bury_m,
                            runoff_volume=runoff.sum(axis=0, dtype=float).ravel() * (terrain.spacing_m**2 * .001))
    work, sinks, gap, sediment = settle_planning_pools(terrain, original, mesh, closed, classify, params, log)
    receiver, order, keys, unresolved = _route(work, terrain.outlets, sinks, gap, terrain.world_seed)
    area = accumulate_flow(receiver, order, land.ravel().astype(float) * terrain.spacing_m**2).reshape(shape)
    annual, monthly = _discharge(receiver, order, runoff, land, terrain.spacing_m**2)
    depth = work.stage - work.bed
    labels = closed.network.labels
    bay = work.bay & (depth > 0.)
    lake = (depth >= params.wetland_depth_m) & ~bay
    wetland = (depth > 0.) & ~lake & ~bay
    classes = np.where(lake, 1, np.where(wetland, 4, 0)).astype(np.uint8)
    inland_lake = (work.water_kind > 0) & lake
    classes[inland_lake] = work.water_kind[inland_lake]
    classes[sinks & ~(lake | wetland)] = 3
    sinks_path = out / "sinks.npz"
    _atomic_npz(sinks_path, mask=sinks.reshape(shape), lake_stage_m=work.stage.reshape(shape),
                water_class=classes.reshape(shape), records=json_text([asdict(record) for record in closed.records]))
    _atomic_json(out / "sediment.json", sediment)
    return {
        "mode": "one_way", "complete": True, "age_myr": options.age_myr, "mesh": mesh,
        "identity": identity, "run_identity": run_id, "bed": work.bed.reshape(shape),
        "receiver": receiver, "order": order, "area": area, "q": annual, "route_keys": keys,
        "sinks_path": sinks_path, "climate_grid": climate.grid, "climate_id": climate.identity,
        "climate_arrays": raw, "climate_relaxed": {key: climate.arrays[key] for key in (P, PET, RUNOFF)},
        "monthly_runoff_mm": runoff, "monthly_discharge_m3_s": monthly,
        "hydraulic_gap_cells": int(np.count_nonzero(gap & land.ravel())),
        "residual_history": sediment["residual_history"],
        "basin_fields": {
            "lake_mask": lake.reshape(shape), "wetland_mask": wetland.reshape(shape),
            "deposit_m": work.deposit.reshape(shape), "cut_m": work.cut.reshape(shape),
            "sediment_thickness_m": work.deposit.reshape(shape) / ISOSTATIC_LIFT,
            "marine_bay_mask": bay.reshape(shape),
            "pool_id": labels.reshape(shape), "hydraulic_gap": (gap & land.ravel()).reshape(shape),
            "fill_ceiling_m": work.fill_ceiling.reshape(shape), "roughness_m": roughness,
            "unresolved_terminal": unresolved.reshape(shape), "inland_lake_mask": inland_lake.reshape(shape),
            **({"breach_m": work.breach.reshape(shape)} if work.breach is not None else {}),
        },
    }
