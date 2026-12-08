import numpy as np
import pytest

from terrain_pipeline.planning_construction import PlanningDomain
from terrain_pipeline.world_map import generate_world_map
from terrain_pipeline.world_water_layout import (
    LAND_POLICY_ENV, PLANNING_CORE_FRAME_M, PLANNING_CORE_LAND_BAND, WORLD_MAP_FRAME_M, LayoutError, LayoutSpec,
    core_banded_field, land_policy, landform_field, set_land_policy)


@pytest.fixture(autouse=True)
def _no_policy(monkeypatch):
    monkeypatch.delenv(LAND_POLICY_ENV, raising=False)
    yield
    set_land_policy()


def _grid(frame, n=128):
    ox, oz, side = frame
    axis = (np.arange(n) + .5) * side / n
    return np.meshgrid(ox + axis, oz + axis)


def test_world_frame_is_the_planning_support():
    domain = PlanningDomain()
    assert WORLD_MAP_FRAME_M == (*domain.support_origin_m, domain.support_side_m)


def test_default_policy_is_the_planning_core_band():
    assert land_policy() == (PLANNING_CORE_FRAME_M, PLANNING_CORE_LAND_BAND)
    x, z = _grid(PLANNING_CORE_FRAME_M)
    spec = LayoutSpec("earth", .65, world_seed=4)
    assert np.array_equal(landform_field(4, x, z), core_banded_field(spec, x, z))


def test_policy_round_trip_and_validation():
    set_land_policy(band=(.3, .4))
    frame, band = land_policy()
    assert frame == WORLD_MAP_FRAME_M and band == (.3, .4)
    set_land_policy()
    assert land_policy() == (PLANNING_CORE_FRAME_M, PLANNING_CORE_LAND_BAND)
    with pytest.raises(LayoutError):
        set_land_policy(band=(.5, .4))


@pytest.mark.parametrize("band", [(.30, .40), (.20, .25), (.45, .55)])
def test_quick_world_map_holds_the_band(band):
    for seed in (1, 42, 20260903):
        stats = generate_world_map(seed, band=band, level="quick")["stats"]
        assert band[0] - .015 <= stats["land_fraction"] <= band[1] + .015, (seed, stats)


@pytest.mark.parametrize("raw", ["0,0,1e6,0.6,0.4", "0,0,1e6,0,1", "0,0,-5,0.3,0.4", "0,0,1e6,nan,0.4", "1,2,3", "a,b"])
def test_bad_environment_policy_is_a_layout_error(monkeypatch, raw):
    monkeypatch.setenv(LAND_POLICY_ENV, raw)
    with pytest.raises(LayoutError) as error:
        land_policy()
    assert "unknown refusal code" not in str(error.value)


def test_quick_map_uses_the_coast_rule_of_the_windows():
    """Seed 777 has a flat land-form field around (875, -1124) km: P1 coast noise turns a third of
    a 300 km window there into sea, which the plain form field > 0 map did not show."""
    from terrain_pipeline.regional_orogen_relief import coast_land
    world = generate_world_map(777, level="quick")
    x0, z0, _ = world["frame_m"]
    spacing, n = world["spacing_m"], 313
    ox, oz = 875_520.0, -1_124_160.0
    axis = np.arange(n) * 960.0
    X, Z = np.meshgrid(ox + axis, oz + axis)
    window = coast_land(777, landform_field(777, X, Z), (ox, oz), (n, n), 960.0)
    j = ((X - x0) // spacing).astype(int)
    i = ((Z - z0) // spacing).astype(int)
    disagree = float((window != world["land"][i, j]).mean())
    # The 50 km map cannot show the 14-90 km coast noise, but it must show where the sea is.
    assert disagree < 0.25, disagree
    assert float((window != (landform_field(777, X, Z) > 0)).mean()) > 0.3  # the form field alone would not
    assert world["stats"]["land_fraction"] != world["stats"]["land_fraction_field"]
