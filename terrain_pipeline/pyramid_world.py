"""The P4 candidate: two terrain/climate passes over one finite metric world."""
from dataclasses import asdict, dataclass
from time import perf_counter

import numpy as np

from . import world_climate
from .common_infra import identity
from .pyramid_closed_basins import solve_closed_basins
from .pyramid_erosion import _build_level_mesh
from .pyramid_erosion_strata import ErosionStrata
from .pyramid_terrain_levels import solve_level
from .world_climate_hydrology import compute_year

VERSION = "pyramid-world-two-pass-v1"


@dataclass(frozen=True)
class PyramidWorld:
    level: object
    basins: object
    climate: dict
    metadata: dict


class _ClimateYear:
    """Read the climate fields already computed for this exact terrain."""
    def __init__(self, result):
        self.metadata = result["metadata"]
        self._fields = result["arrays"]

    def query(self, fields, months=None):
        return {"arrays": {name: self._fields[name] if months is None else
                           self._fields[name][np.asarray(months) - 1] for name in fields}}


def _climate_pass(level, seed, source_key, cfg, work):
    source = dict(elevation_m=level.bed_m, ocean_mask=~level.land,
                  first_xz_m=level.origin_m, spacing_m=level.spacing_m, world_seed=seed,
                  source_identity=source_key, receiver=level.receiver.ravel(), order=level.order)
    result = world_climate.compute_climate(source, cfg)
    view = _ClimateYear(result)
    work.mkdir(parents=True, exist_ok=True)
    stocks = {}
    computed = compute_year(source, [], view, {}, None, None, stocks, work)
    fields = {name: result["arrays"][name] for name in
              ("monthly_temperature_c", "monthly_precipitation_mm", "monthly_pet_mm",
               "monthly_wind_x_m_s", "monthly_wind_z_m_s", "temperature_c")}
    fields.update(stocks, monthly_runoff_mm=computed["bucket"]["monthly_runoff_mm"])
    return fields, dict(identity=view.metadata["identity"], geometry=view.metadata["geometry"],
                        macro_grid=view.metadata["macro_grid"], surface=computed["surface"],
                        snow=computed["snow_budget"], routing=computed["routing"])


def solve_pyramid_world(fields, window, *, seed, erosion, transient_age, climate_config, work,
                        progress=None):
    """Classify original surface depressions once using pass-one climate."""
    origin, dx = window.first_xz_m, window.spacing_m
    climate_config = world_climate.game_configuration(climate_config)
    record = dict(version=VERSION, grid=asdict(window), world_seed=seed, erosion=asdict(erosion),
                  transient_age=transient_age, climate_config=climate_config)
    input_key = identity(fields, record)
    timings = {}

    def step(name, run):
        started = perf_counter()
        if progress:
            progress(name)
        result = run()
        timings[name] = round(perf_counter() - started, 3)
        if progress:
            progress(f"{name}: {timings[name]} s")
        return result

    cap = fields["rock_cap"]
    strata = ErosionStrata(np.where(cap > 0.05, fields["base"] - cap * 220., np.nan))

    def terrain(inland_base=None):
        return solve_level(
            fields["base"], fields["floor"], fields["land"], fields["uplift"], fields["erodibility"],
            dx, origin, config=erosion, world_seed=seed, detail_strength=0.,
            transient_age=transient_age, plateau_mask=fields["plateau"],
            strata=strata, inland_base_m=inland_base,
        )

    first, first_terrain = step("terrain_1", terrain)
    climate1, first_climate = step("climate_1", lambda: _climate_pass(
        first, seed, input_key + ":terrain-1", climate_config, work / "climate-1"))
    basins = step("classify_basins", lambda: solve_closed_basins(
        fields["base"], fields["land"], _build_level_mesh(window.shape, dx, origin, seed),
        climate1["monthly_precipitation_mm"], climate1["monthly_pet_mm"]))
    del climate1, first
    second, second_terrain = step("terrain_2", lambda: terrain(basins.inland_base_m))
    climate2, second_climate = step("climate_2", lambda: _climate_pass(
        second, seed, input_key + ":terrain-2", climate_config, work / "climate-2"))
    final_key = identity(dict(bed_m=second.bed_m, receiver=second.receiver, water_class=basins.water_class),
                         dict(input_key=input_key, first_climate=first_climate["identity"],
                              final_climate=second_climate["identity"]))
    record.update(source_identity=input_key, identity=final_key, seconds=timings,
                  first=dict(terrain=first_terrain, climate=first_climate),
                  final=dict(terrain=second_terrain, climate=second_climate))
    return PyramidWorld(second, basins, climate2, record)
