import numpy as np
import pytest
from terrain_pipeline.pyramid_breach_only_repair import repair_by_breaching
from test_pyramid_depression_repair import mesh_for, assert_drainage


def test_unbreachable_small_basin_keeps_floor_and_collapses_hydraulic_node():
    bed = np.full((5, 5), 100.)
    bed[2, 2] = 0.
    bed[0, 2] = -1.
    source = bed.copy()
    outlets = np.zeros_like(bed, bool)
    outlets[0, 2] = True
    result = repair_by_breaching(bed, mesh_for(bed.shape), outlets)
    np.testing.assert_array_equal(bed, source)
    np.testing.assert_array_equal(result.physical_bed_m, source)
    assert result.report['filled_cells'] == 0
    assert result.report['small_depressions'] == 1
    assert result.basins[0]['small_depression']
    assert result.routing_bed_m[2, 2] == 100.
    assert result.lake_id[2, 2] > 0
    assert_drainage(result, outlets)
    terminals = result.collapsed_receiver == -1
    assert np.isclose(result.collapsed_area_m2[terminals].sum(), bed.size * 1e6)


def test_breaching_only_lowers_and_leaves_deep_basin_unchanged():
    bed = np.full((7, 7), 8.)
    bed[2, 2] = 5.
    bed[0, 2] = 0.
    outlets = np.zeros_like(bed, bool)
    outlets[0, 2] = True
    result = repair_by_breaching(bed, mesh_for(bed.shape), outlets)
    assert np.all(result.physical_bed_m <= bed)
    assert result.report['filled_cells'] == 0
    assert result.cut_m.max() == 3.
    assert_drainage(result, outlets)

    bed = np.full((7, 7), 20.)
    bed[2:5, 2:5] = 0.
    bed[0, 2] = 10.
    result = repair_by_breaching(bed, mesh_for(bed.shape), outlets)
    np.testing.assert_array_equal(result.physical_bed_m, bed)
    assert result.report['lakes'] == 1
    assert result.report['small_depressions'] == 0
    assert_drainage(result, outlets)


def test_explicit_immutable_outlet_cannot_be_excavated():
    bed = np.full((5, 5), 100.)
    bed[2, 2] = 0.
    bed[1, 2] = 5.
    bed[0, 2] = 5.
    outlets = np.zeros_like(bed, bool)
    outlets[0, 2] = True
    immutable = outlets.copy()
    result = repair_by_breaching(bed, mesh_for(bed.shape), outlets,
                                immutable_mask=immutable)
    np.testing.assert_array_equal(result.physical_bed_m[immutable], bed[immutable])
    assert result.report['filled_cells'] == 0


@pytest.mark.parametrize('lock_perimeter', [False, True])
def test_explicit_sea_base_level_retains_negative_land_as_basin_not_cut_to_seabed(lock_perimeter):
    bed = np.full((7, 7), 20.)
    bed[:, 0] = -100.
    bed[2:5, 1:3] = -5.
    land = np.ones_like(bed, bool)
    land[:, 0] = False
    outlets = ~land
    immutable = np.zeros_like(land)
    immutable[[0, -1], :] = True
    immutable[:, [0, -1]] = True
    source = bed.copy()
    result = repair_by_breaching(bed, mesh_for(bed.shape), outlets, land,
        immutable_mask=immutable if lock_perimeter else None, sea_baselevel_floor_m=0.)
    np.testing.assert_array_equal(bed, source)
    np.testing.assert_array_equal(result.physical_bed_m[~land], source[~land])
    np.testing.assert_array_equal(result.physical_bed_m[immutable], source[immutable])
    np.testing.assert_array_equal(result.physical_bed_m[land & (source < 0)], source[land & (source < 0)])
    assert np.all(result.routing_bed_m[~land] == 0.)
    assert np.all(result.lake_id[land & (source < 0)] > 0)
    assert result.report['filled_cells'] == 0
    assert result.report['physical_seabed_changed_cells'] == 0
    rank = np.empty(bed.size, int)
    rank[result.order] = np.arange(bed.size)
    donors = np.flatnonzero(result.receiver >= 0)
    assert np.all(rank[donors] > rank[result.receiver[donors]])
    assert np.all(result.routing_bed_m.ravel()[donors] >= result.routing_bed_m.ravel()[result.receiver[donors]])
