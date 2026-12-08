from types import SimpleNamespace
import numpy as np
from terrain_pipeline.pyramid_depression_repair import DepressionRepairParameters, repair_depressions


def mesh_for(shape, spacing=1000.):
    z, x = np.indices(shape)
    adjacent = []
    pointer = [0]
    for row in range(shape[0]):
        for col in range(shape[1]):
            for dr, dc in ((-1, 0), (1, 0), (0, -1), (0, 1)):
                r, c = row + dr, col + dc
                if 0 <= r < shape[0] and 0 <= c < shape[1]:
                    adjacent.append(r * shape[1] + c)
            pointer.append(len(adjacent))
    return SimpleNamespace(spacing_m=spacing, node_x_m=x.ravel()*spacing,
        node_z_m=z.ravel()*spacing, indptr=np.array(pointer, dtype='i8'),
        indices=np.array(adjacent, dtype='i4'))


def assert_drainage(result, outlets):
    rank = np.empty(result.order.size, int)
    rank[result.order] = np.arange(result.order.size)
    donors = np.flatnonzero(result.receiver >= 0)
    assert np.all(rank[donors] > rank[result.receiver[donors]])
    assert np.all(result.routing_bed_m.ravel()[donors] >=
                  result.routing_bed_m.ravel()[result.receiver[donors]])
    assert np.isclose(result.area_m2[outlets].sum(), result.area_m2.size * 1e6)


def test_large_deep_lake_preserves_physical_floor():
    bed = np.full((7, 7), 20.)
    bed[2:5, 2:5] = 0.
    bed[0, 3] = 10.
    outlets = np.zeros_like(bed, bool)
    outlets[0, 3] = True
    result = repair_depressions(bed, mesh_for(bed.shape), outlets)
    assert np.array_equal(result.physical_bed_m, bed)
    assert np.count_nonzero(result.lake_id) == 9
    assert np.all(result.lake_surface_m[result.lake_id > 0] == 20.)
    active = result.collapsed_receiver != -2
    rank = np.empty(bed.size, int)
    rank[result.collapsed_order] = np.arange(result.collapsed_order.size)
    donors = np.flatnonzero(result.collapsed_receiver >= 0)
    assert np.all(rank[donors] > rank[result.collapsed_receiver[donors]])
    assert active.sum() == bed.size - 9 + 1
    terminals = result.collapsed_receiver == -1
    assert np.isclose(result.collapsed_area_m2[terminals].sum(), bed.size * 1e6)
    assert_drainage(result, outlets)


def test_shallow_basin_breaches_and_leaves_source_immutable():
    bed = np.full((5, 5), 8.)
    bed[2, 2] = 5.
    bed[0, 2] = 0.
    source = bed.copy()
    outlets = np.zeros_like(bed, bool)
    outlets[0, 2] = True
    result = repair_depressions(bed, mesh_for(bed.shape), outlets)
    assert np.array_equal(bed, source)
    assert result.report['lakes'] == 0
    assert result.cut_m.max() == 3.
    assert result.basins[0]['action'] == 'breach'
    assert len(result.basins[0]['breach_path']) - 1 <= 20
    assert_drainage(result, outlets)


def test_unbreachable_basin_fills():
    bed = np.full((5, 5), 100.)
    bed[2, 2] = 0.
    bed[0, 2] = -1.
    outlets = np.zeros_like(bed, bool)
    outlets[0, 2] = True
    result = repair_depressions(bed, mesh_for(bed.shape), outlets)
    assert result.basins[0]['action'] == 'fill_after_bounded_breach_failure'
    assert result.physical_bed_m[2, 2] == 100.
    assert result.cut_m.max() == 0.
    assert_drainage(result, outlets)


def test_flat_routing_is_deterministic():
    bed = np.full((6, 6), 5.)
    outlets = np.zeros_like(bed, bool)
    outlets[0, 0] = True
    first = repair_depressions(bed, mesh_for(bed.shape), outlets)
    second = repair_depressions(bed, mesh_for(bed.shape), outlets)
    assert np.array_equal(first.receiver, second.receiver)
    assert_drainage(first, outlets)
