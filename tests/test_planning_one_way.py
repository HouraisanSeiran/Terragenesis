import numpy as np
import pytest

from terrain_pipeline import planning_one_way as one_way
from terrain_pipeline.climate_forcing import MONTH_DAYS
from terrain_pipeline.planning_basin_sediment import (
    ISOSTATIC_LIFT,
    _deposit_basin,
    _pool_paths,
)
from terrain_pipeline.planning_climate import (
    LAND_WATER_FIELDS,
    PlanningClimate,
    macro_grid,
)
from terrain_pipeline.planning_product import product_groups
from terrain_pipeline.planning_residual_pools import _ledger
from terrain_pipeline.planning_scheduler import PET, RUNOFF, P, run_planning
from terrain_pipeline.world_lowland_roughness import (
    LowlandRoughness,
    coastal_taper,
    world_roughness,
)


def test_sediment_budget_raises_a_sloping_deposit_below_the_sill():
    old = np.array([0., 0., 0.])
    rise = np.array([0., 1., 2.])
    physical_budget = 10. * ISOSTATIC_LIFT
    updated, full = _deposit_basin(old, rise, 5., 6.5, physical_budget, 1.)
    assert not full
    assert np.all(np.diff(updated) > 0.)
    assert np.all(updated <= 5.)
    assert updated.sum() == pytest.approx(physical_budget)
    updated, full = _deposit_basin(old, rise, 5., 6.5, 100., 1.)
    assert full
    np.testing.assert_array_equal(updated, [5., 6., 6.5])


def test_bent_pool_uses_internal_edges_not_a_shortcut():
    from types import SimpleNamespace

    # 0 → 1 → 2 → 3 bends back toward 0; an easier path through 4
    # is outside the pool and cannot be considered.
    mesh = SimpleNamespace(indptr=np.array([0, 2, 4, 6, 8, 10]),
                           indices=np.array([1, 4, 0, 2, 1, 3, 2, 4, 3, 0]),
                           edge_length_m=np.array([2., 1., 2., 2., 2., 2., 2., 1., 1., 1.]))
    distances, predecessors, _ = _pool_paths(mesh, np.array([1, 2, 3]), 0)
    assert distances[3] == 6.
    assert [predecessors[node] for node in (3, 2, 1)] == [2, 1, 0]


def test_coordinate_field_is_identical_in_overlapping_windows():
    x_m, z_m = np.meshgrid(np.arange(8) * 12_000., np.arange(7) * 12_000.)
    selection = np.s_[2:6, 1:5]
    full = world_roughness(x_m, z_m, 1234, LowlandRoughness(20.))
    cropped = world_roughness(x_m[selection], z_m[selection], 1234, LowlandRoughness(20.))
    np.testing.assert_array_equal(full[selection], cropped)
    assert full.std() > 0.
    coast = np.arange(7)[None, :] > 0
    np.testing.assert_allclose(coastal_taper(coast, 12_000.), [[0., 0., .24, .48, .72, .96, 1.]])


def test_sediment_captured_by_existing_sinks_is_retained_across_passes():
    def stage(local, deposited, marine, existing_inland):
        return {
            "records": [],
            "summary": {"local_m3": local, "deposited_m3": deposited, "stored_m3": 0.,
                        "opening_m3": 0., "opening_rock_m3": 0., "marine_m3": marine,
                        "frame_m3": 0., "existing_inland_m3": existing_inland},
        }

    passes = [stage(100., 20., 80., 0.), stage(80., 3., 70., 7.), stage(70., 6., 60., 4.)]
    summary = _ledger(passes, [])["summary"]
    assert summary["local_m3"] == 100.
    assert summary["deposited_m3"] == 29.
    assert summary["stored_m3"] == 11.
    assert summary["marine_m3"] == 60.
    assert summary["residual_m3"] == 0.


def test_coastal_water_sampling_uses_only_land():
    grid = {"first_xz_m": (0., 0.), "spacing_m": 40_000.}
    mask = np.zeros((6, 8), dtype=bool)
    mask[0, 0] = True
    mask[2:5, 5:8] = True
    water = np.where(mask, np.arange(mask.size).reshape(mask.shape) + 2., 0.)
    stack = np.arange(1., 13.)[:, None, None] * water
    arrays = {key: stack for key in (*LAND_WATER_FIELDS, "monthly_wind_x_m_s", "monthly_temperature_c")}
    climate = PlanningClimate(grid, arrays, {}, "test", land40=mask)
    x = np.array([.25, 1.25, 5.25, 6.25, .25]) * grid["spacing_m"]
    z = np.array([.75, 1.25, 1.5, 3.5, .75]) * grid["spacing_m"]
    land = np.array([True, True, True, True, False])

    for key in sorted(LAND_WATER_FIELDS):
        legacy = climate.at_points(key, x, z)
        sampled = climate.at_points(key, x, z, land=land)
        np.testing.assert_array_equal(sampled[:, 0], stack[:, 0, 0])
        assert np.all(legacy[:, 1] == 0.) and np.all(sampled[:, 1] > 0.)
        np.testing.assert_array_equal(sampled[:, 1], stack[:, 0, 0])
        np.testing.assert_array_equal(sampled[:, 2], .75 * stack[:, 2, 5] + .25 * stack[:, 2, 6])
        assert sampled[:, 3:].tobytes() == legacy[:, 3:].tobytes()
        assert sampled.tobytes() == climate.at_points(key, x, z, land=land).tobytes()
    for key in ("monthly_wind_x_m_s", "monthly_temperature_c"):
        assert climate.at_points(key, x, z).tobytes() == climate.at_points(key, x, z, land=land).tobytes()


def test_raw_basin_planning_and_resume(tmp_path, monkeypatch):
    rows, cols = np.indices((8, 9))
    bed = 10. + 15. * rows + 40. * cols
    land = cols != 0
    bed[~land] = -2.
    bed[4, 4] = 115.
    outlets = ~land | (rows == 0) | (rows == 7) | (cols == 8)
    terrain = one_way.PlanningTerrain(bed, np.ones_like(bed), land, outlets, bed,
                                          (0., 0.), 12_000., 1234)
    climate_beds = []
    classifications = []
    original_classify = one_way.classify_closed_basins

    def fake_k8(height, cover, origin, spacing, seed):
        climate_beds.append(height.copy())
        grid = macro_grid(origin, height.shape, spacing)
        arrays = {key: np.full((12, *grid["shape_zx"]), value)
                  for key, value in ((P, 80.), (PET, 45.), (RUNOFF, 23.))}
        return PlanningClimate(grid, arrays, {}, "fake", land40=np.ones(grid["shape_zx"], dtype=bool))

    def classify(height, *args):
        classifications.append(height.copy())
        return original_classify(height, *args)

    monkeypatch.setattr(one_way, "compute_planning_climate", fake_k8)
    monkeypatch.setattr(one_way, "classify_closed_basins", classify)

    def run(name, log=None):
        return run_planning(terrain, one_way.OneWayOptions(1., mesh_workers=1), tmp_path / name, log=log)

    untouched = run("uninterrupted")
    np.testing.assert_array_equal(climate_beds[0], bed)
    np.testing.assert_array_equal(classifications[0], bed)
    assert untouched["basin_fields"]["deposit_m"][4, 4] > 0.
    with np.load(untouched["sinks_path"]) as sinks:
        assert not np.isfinite(sinks["lake_stage_m"][4, 4])
    deposit = untouched["basin_fields"]["deposit_m"]
    cut = untouched["basin_fields"]["cut_m"]
    np.testing.assert_allclose(untouched["bed"], bed + deposit - cut)
    assert not deposit[outlets].any() and not cut[outlets].any()

    def interrupt(record):
        if record["event"] == "original_climate":
            raise InterruptedError

    with pytest.raises(InterruptedError):
        run("interrupted", log=interrupt)
    assert len(climate_beds) == 2 and len(classifications) == 1
    events = []
    resumed = run("interrupted", log=events.append)
    assert events[0]["resumed"]
    assert len(climate_beds) == len(classifications) == 2
    np.testing.assert_array_equal(classifications[1], bed)
    for key in ("bed", "receiver", "order", "q", "monthly_discharge_m3_s"):
        assert resumed[key].tobytes() == untouched[key].tobytes()
    np.testing.assert_allclose(
        (resumed["monthly_discharge_m3_s"] * MONTH_DAYS[:, None, None]).sum(axis=0) / 365., resumed["q"]
    )
    groups = product_groups(resumed, land, land, terrain.spacing_m, terrain.origin_m)
    assert groups["climate"]["land40"].dtype == bool
    np.testing.assert_allclose(groups["ledger"]["ledger_m3"][:, -1], 0., atol=1e-5)
