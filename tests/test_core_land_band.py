import numpy as np

from terrain_pipeline.planning_construction import PlanningDomain
from terrain_pipeline.world_water_layout import (
    PLANNING_CORE_FRAME_M, PLANNING_CORE_LAND_BAND, LayoutSpec, core_banded_field, layout_field)


def _core_grid(n=128):
    ox, oz, side = PLANNING_CORE_FRAME_M
    axis = (np.arange(n) + .5) * side / n
    return np.meshgrid(ox + axis, oz + axis)


def test_core_frame_matches_default_planning_domain():
    domain = PlanningDomain()
    assert PLANNING_CORE_FRAME_M == (*domain.core_origin_m, domain.core_side_m)


def test_seed_inside_band_is_unchanged():
    spec = LayoutSpec("earth", .65, world_seed=20260903)
    x, z = _core_grid()
    assert np.array_equal(core_banded_field(spec, x, z), layout_field(spec, x, z))


def test_seeds_outside_band_are_moved_to_its_edges():
    x, z = _core_grid(256)
    low, high = PLANNING_CORE_LAND_BAND
    for seed in (1, 4, 24):
        spec = LayoutSpec("earth", .65, world_seed=seed)
        raw = float((layout_field(spec, x, z) > 0).mean())
        banded = float((core_banded_field(spec, x, z) > 0).mean())
        assert not low <= raw <= high
        assert low - .01 <= banded <= high + .01
