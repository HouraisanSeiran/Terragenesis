import numpy as np
import pytest

from terrain_pipeline import planning_scheduler
from terrain_pipeline.drainage import grid_mesh
from terrain_pipeline.planning_climate import PlanningClimate, macro_grid
from terrain_pipeline.planning_inland import (
    InlandEpoch,
    PlanningStepObserver,
    fill_initial_bed,
)
from terrain_pipeline.pyramid_closed_basins import (
    ClosedBasinForcing,
    classify_closed_basins,
)
from terrain_pipeline.pyramid_erosion import ErosionConfig
from terrain_pipeline.pyramid_hash_tie_routing import HashTieRouting
from terrain_pipeline.pyramid_terrain_levels import raster_perimeter
from terrain_pipeline.pyramid_time_steady import TimeSteadyConfig, solve_time_steady


def basin(sill):
    bed = np.full((11, 11), sill + 80.0)
    bed[2:9, 2:9] = sill - 10.0
    bed[4, 4] = sill - 30.0
    bed[6, 6] = sill - 28.0
    bed[0, 5] = -100.0
    bed[1, 5] = sill
    land = np.ones_like(bed, dtype=bool)
    land[0, 5] = False
    outlets = raster_perimeter(bed.shape)
    return bed, land, outlets, grid_mesh(bed.shape, dx_m=12000.0, world_seed=17)


def classify(bed, land, outlets, mesh):
    forcing = ClosedBasinForcing(outlet_mask=outlets, exclude_marine=True)
    precipitation = np.full((12, *bed.shape), 25.0)
    return classify_closed_basins(
        bed, land, mesh, precipitation, precipitation * 4.0, forcing
    )


def test_initial_fill_drains_and_keeps_the_construction_input():
    bed, land, outlets, mesh = basin(10.0)
    original = bed.copy()
    drained = fill_initial_bed(bed, land, outlets, mesh, 1e-5)
    np.testing.assert_array_equal(bed, original)
    np.testing.assert_array_equal(drained[~land], bed[~land])
    assert np.min(drained[land]) >= 0.0
    assert drained[4, 4] > bed[1, 5]
    assert not classify(drained, land, outlets, mesh).records
    receiver, _ = HashTieRouting(mesh, outlets, 17).route(drained)
    interior = ~outlets.ravel()
    assert np.all(drained.ravel()[interior] > drained.ravel()[receiver[interior]])


def test_zero_sill_at_sea_is_a_bay_but_zero_on_open_land_edge_is_not():
    bed, land, outlets, mesh = basin(0.0)
    marine = classify(bed, land, outlets, mesh)
    assert marine.records[0].spill_elevation_m == 0.0
    assert not marine.inland_anchor_mask.any()
    land[0, 5] = True
    inland = classify(bed, land, outlets, mesh)
    assert inland.records[0].spill_elevation_m == 0.0
    assert inland.inland_anchor_mask[4, 4]


def test_uplift_moves_lake_stage_and_bed_without_filling_with_water():
    bed, land, outlets, mesh = basin(30.0)
    closed = classify(bed, land, outlets, mesh)
    anchors = closed.inland_anchor_mask
    stages = closed.inland_base_m[anchors]
    assert stages[0] > bed[anchors][0]
    inland = InlandEpoch(mesh, outlets, anchors, stages, settle_every=10)
    observed = []
    observer = PlanningStepObserver(
        inland, lambda record, height, state: observed.append(inland.stage.copy())
    )
    uplift = anchors.astype(float) * 0.1
    config = ErosionConfig(1.0, hillslope_coefficient=0.0, max_slope=np.inf)
    # Isolate uplift: zero runoff now retains a minimum erosion multiplier.
    negligible_erodibility = np.full_like(bed, 1e-20)
    result, _ = solve_time_steady(
        bed,
        uplift,
        negligible_erodibility,
        outlets | anchors,
        bed,
        12000.0,
        (0.0, 0.0),
        world_seed=17,
        config=config,
        time_config=TimeSteadyConfig(steps=4),
        land_mask=land,
        reference_tau=1.0,
        annual_runoff_mm=np.zeros_like(bed),
        reference_runoff_mm=300.0,
        observer=observer,
        stop_when_stable=False,
    )
    increments = 0.075 * np.arange(1, 5)
    np.testing.assert_allclose(
        np.asarray(observed)[:, 0], stages[0] + increments, atol=1e-13, rtol=0.0
    )
    np.testing.assert_allclose(
        result[anchors], bed[anchors] + increments[-1], atol=1e-13, rtol=0.0
    )


def test_sediment_is_conserved_and_fills_then_opens_deterministically():
    starting_bed, land, outlets, mesh = basin(30.0)
    closed = classify(starting_bed, land, outlets, mesh)
    mask = closed.inland_anchor_mask
    stages = closed.inland_base_m[mask]
    route = HashTieRouting(mesh, outlets | mask, 17).route(starting_bed)
    area = mesh.spacing_m**2
    downslope_cell = 4 * starting_bed.shape[1] + 4
    donor = int(np.flatnonzero(route[0] == downslope_cell)[0])

    def evolve():
        inland = InlandEpoch(mesh, outlets, mask, stages, settle_every=10)
        bed = starting_bed.ravel().copy()
        previous = bed.copy()
        previous[donor] += 24.0
        inland.finish_step(previous, bed, np.zeros_like(bed), route, settle=True)
        assert bed[downslope_cell] == bed[6 * starting_bed.shape[1] + 6] == 13.0
        assert inland.totals()["deposited_m3"] == 24.0 * area
        assert len(inland.live()) == 1

        # Resume with the exact budget before the remaining volume arrives.
        resumed = InlandEpoch(
            mesh, outlets, mask, stages, settle_every=10, saved=inland.snapshot()
        )
        previous = bed.copy()
        previous[donor] += 1000.0
        resumed.finish_step(previous, bed, np.zeros_like(bed), route, settle=True)
        totals = resumed.totals()
        assert len(resumed.live()) == 0
        assert bed[downslope_cell] == 30.0
        assert not classify(
            bed.reshape(land.shape), land, outlets, mesh
        ).inland_anchor_mask.any()
        assert totals["exported_m3"] > 0.0
        assert totals["max_basin_relative_error"] < 1e-9
        observed_gain = np.sum(bed - starting_bed.ravel()) * area
        assert totals["deposited_m3"] == pytest.approx(observed_gain, rel=1e-12)
        return bed.tobytes(), resumed.snapshot()

    assert evolve() == evolve()


def test_scheduler_restart_preserves_inland_evolution(tmp_path, monkeypatch):
    bed, land, outlets, _ = basin(30.0)
    uplift = np.zeros_like(bed)
    uplift[1:10, 1:10] = 3.0
    uplift[3:8, 3:8] = 0.01

    def dry_climate(bed, land, origin, spacing, seed, **kwargs):
        grid = macro_grid(origin, bed.shape, spacing)
        arrays = {
            key: np.full((12, *grid["shape_zx"]), value)
            for key, value in (
                (planning_scheduler.P, 0.0),
                (planning_scheduler.PET, 150.0),
                (planning_scheduler.RUNOFF, 0.0),
            )
        }
        return PlanningClimate(
            grid, arrays, {}, "dry-" + planning_scheduler.array_sha(bed),
            land40=np.ones(grid["shape_zx"], dtype=bool),
        )

    monkeypatch.setattr(planning_scheduler, "compute_planning_climate", dry_climate)
    loop = planning_scheduler.PlanningLoopConfig(
        climate_period=6, max_steps=18, checkpoint_every=1
    )

    class Interrupted(Exception):
        pass

    def stop(record):
        if record["event"] == "terrain_checkpoint" and record["step"] == 7:
            raise Interrupted

    def run(path, progress=None):
        return planning_scheduler.run_coupled_planning(
            bed,
            uplift,
            np.ones_like(bed),
            land,
            outlets,
            bed,
            (0.0, 0.0),
            12000.0,
            17,
            path,
            tau=1.0,
            loop=loop,
            log=progress,
        )

    path = tmp_path / "interrupted"
    with pytest.raises(Interrupted):
        run(path, stop)
    exact = run(tmp_path / "independent")
    saved, state, metadata = planning_scheduler._read_state(
        path / "restart.npz", exact["identity"]
    )
    assert saved.shape == bed.shape and state["completed_steps"] == 7
    assert metadata["inland"]["stage"]
    resumed = run(path)
    assert resumed["initial_fill"]["filled_below_zero_m2"] == 0.0
    for key in ("bed", "receiver", "order", "area", "q"):
        assert resumed[key].tobytes() == exact[key].tobytes()
    assert [epoch.get("sediment") for epoch in resumed["epochs"]] == [
        epoch.get("sediment") for epoch in exact["epochs"]
    ]
