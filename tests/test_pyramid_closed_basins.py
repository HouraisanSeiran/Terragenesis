import numpy as np
import pytest

from terrain_pipeline.drainage import grid_mesh
from terrain_pipeline.pyramid_closed_basins import (
    FRESH_TAIL_LAKE, NO_WATER, SALINE_LAKE, SALT_FLAT, solve_closed_basins,
)


def _two_sink_basin():
    bed = np.full((11, 11), 100.)
    bed[1:10, 1:10] = 40.
    bed[2:9, 2:9] = 20.
    bed[4, 4] = 0.
    bed[6, 6] = 2.
    bed[0, 5] = -10.
    bed[1, 5] = 30.
    land = bed >= 0.
    return bed, land


@pytest.mark.parametrize(("precip", "expected_class"), [
    (60., SALT_FLAT), (300., SALINE_LAKE), (660., FRESH_TAIL_LAKE), (850., NO_WATER),
])
def test_retains_a_spill_connected_group_with_multiple_raw_sinks(precip, expected_class):
    bed, land = _two_sink_basin()
    mesh = grid_mesh(bed.shape, dx_m=100.)
    monthly = np.ones((12, *bed.shape))
    result = solve_closed_basins(bed, land, mesh, monthly * (precip / 12.), monthly * (1000. / 12.))
    record, = result.records
    assert record.spill_elevation_m == 30.
    assert record.spill_cell_rc == (1, 5)
    assert record.floor_cell_rc == (4, 4)
    assert record.spill_lake_area_m2 == 49 * 10000.
    assert record.catchment_area_m2 > record.spill_lake_area_m2
    assert record.runoff_m3_year == pytest.approx(
        (np.hypot(precip, 1000.) - 1000.) * record.catchment_area_m2 / 1000.)
    assert record.water_class == expected_class
    assert record.endorheic == (expected_class != NO_WATER)
    assert np.array_equal(result.inland_anchor_mask, np.isfinite(result.inland_base_m))
    if record.endorheic:
        assert result.inland_anchor_mask.sum() == 1
        assert result.inland_base_m[4, 4] == result.lake_stage_m[4, 4] == record.lake_stage_m
        assert record.lake_stage_m < record.spill_elevation_m
        assert result.water_class[4, 4] == expected_class
    else:
        assert not result.inland_anchor_mask.any()
        assert not np.isfinite(result.lake_stage_m).any()


def test_uses_weighted_lake_climate_and_ignores_ocean_forcing():
    bed, land = _two_sink_basin()
    mesh = grid_mesh(bed.shape, dx_m=100.)
    area = np.ones_like(bed)
    area[4, 4] = 2.
    precip = np.full((12, *bed.shape), 25.)
    precip[:, 4, 4] = 50.
    precip[:, ~land] = 10000.
    pet = np.full_like(precip, 100.)
    result = solve_closed_basins(bed, land, mesh, precip, pet, cell_area_m2=area)
    record, = result.records
    assert record.spill_lake_area_m2 == 50.
    assert record.lake_precip_mm_year == 312.
    assert record.lake_pet_mm_year == 1200.
    assert 300. <= record.catchment_precip_mm_year <= 312.
    assert result.water_class[0, 5] == NO_WATER
    assert np.isnan(result.lake_stage_m[0, 5])


def test_zero_forcing_does_not_create_outflow_or_positive_lake_depth():
    bed, land = _two_sink_basin()
    mesh = grid_mesh(bed.shape)
    forcing = np.zeros((12, *bed.shape))
    result = solve_closed_basins(bed, land, mesh, forcing, forcing)
    record, = result.records
    assert record.endorheic
    assert record.water_class == SALT_FLAT
    assert record.equilibrium_lake_area_m2 == 0.
    assert record.lake_stage_m == bed[record.floor_cell_rc]
