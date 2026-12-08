import numpy as np
import pytest

from terrain_pipeline.pyramid_tile_grid import (
    GridWindow,
    PyramidTile,
    blend_continuous,
    intersection_mean,
    overlap_weights,
    tiles_for_window,
)


@pytest.mark.parametrize("spacing_m, size_m", [(7680, 2_000_000), (1920, 2_000_000), (960, 500_000), (480, 500_000)])
def test_adjacent_cores_partition_global_centres_at_non_divisible_edges(spacing_m, size_m):
    left = PyramidTile(spacing_m, -2, -1)
    right = PyramidTile(spacing_m, -1, -1)
    assert left.core_bounds_m == (-2 * size_m, -size_m, -size_m, 0)
    assert left.expanded_bounds_m == (-2 * size_m - 20000, -size_m - 20000, -size_m + 20000, 20000)
    assert left.core.col_stop == right.core.col_start
    assert left.core.x_centers_m[-1] < -size_m <= right.core.x_centers_m[0]
    np.testing.assert_array_equal(left.expanded.x_centers_m[left.core.slices_within(left.expanded)[1]],
                                  left.core.x_centers_m)


def test_half_open_bounds_at_exact_cell_centres():
    window = GridWindow.from_bounds(10, (-15, -5, 15, 15))
    assert window.first_xz_m == (-15, -5)
    assert window.cell_bounds_m == (-20, -10, 10, 10)
    assert window.shape == (2, 3)


def test_four_tile_corner_has_linear_weights_and_is_order_independent():
    request = GridWindow.from_bounds(7680, (1_980_000, -20_000, 2_020_000, 20_000))
    tiles = list(tiles_for_window(request))
    assert [(tile.tile_x, tile.tile_z) for tile in tiles] == [(0, -1), (1, -1), (0, 0), (1, 0)]
    x = (request.x_centers_m - 1_980_000) / 40_000
    z = (request.z_centers_m + 20_000) / 40_000
    np.testing.assert_allclose(sum(overlap_weights(tile, request) for tile in tiles), 1.0)
    values = [(tile, np.full(tile.expanded.shape, float(tile.tile_x + 2 * (tile.tile_z + 1)))) for tile in tiles]
    blend = blend_continuous(request, values)
    np.testing.assert_allclose(blend, x + 2 * z[:, None])
    np.testing.assert_array_equal(blend, blend_continuous(request, values[::-1]))
    with pytest.raises(ValueError, match="floating field"):
        blend_continuous(request, [(tiles[0], np.zeros(tiles[0].expanded.shape, dtype=np.int32))])


@pytest.mark.parametrize("source_m, target_m", [(7680, 24000), (1920, 24000), (480, 1920)])
def test_intersection_mean_matches_exact_area_and_conserves_across_complete_cells(source_m, target_m):
    target = GridWindow(target_m, -2, -2, 2, 2)
    n = -(-2 * target_m // source_m)
    source = GridWindow(source_m, -n, -n, n, n)
    values = np.arange(n * n * 4, dtype=float).reshape(source.shape)

    def overlap(indices, target_index):
        return np.maximum(0, np.minimum((indices + 1) * source_m, (target_index + 1) * target_m)
                          - np.maximum(indices * source_m, target_index * target_m))

    indices = np.arange(-n, n)
    expected = np.empty(target.shape)
    for row, z in enumerate(range(-2, 2)):
        for col, x in enumerate(range(-2, 2)):
            expected[row, col] = overlap(indices, z) @ values @ overlap(indices, x) / target_m ** 2
    actual = intersection_mean(values, source, target)
    np.testing.assert_allclose(actual, expected)
    combined = np.maximum(0, np.minimum((indices + 1) * source_m, 2 * target_m)
                          - np.maximum(indices * source_m, -2 * target_m))
    assert np.sum(actual) * target_m ** 2 == pytest.approx(combined @ values @ combined)


def test_intersection_mean_does_not_silently_renormalize_partial_cells():
    source = GridWindow(7680, -3, -3, 4, 4)
    target = GridWindow(24000, -2, -1, 2, 1)
    mean, fraction = intersection_mean(np.ones(source.shape), source, target, return_coverage=True)
    np.testing.assert_allclose(fraction[1], [0, 0.96, 1, 0.28])
    np.testing.assert_allclose(mean[1], [np.nan, np.nan, 1, np.nan])
    assert np.isnan(mean[0]).all()
