import numpy as np
from scipy import ndimage as ndi

from terrain_pipeline.plateau_atlas import PlateauAtlas, edge_distance, warp_labels


def test_warp_preserves_every_source_area_and_stays_on_the_same_land():
    row, col = np.ogrid[:100, :140]
    source = (((row-37)**2 + (col-45)**2 <= 12**2)
              | ((row-62)**2 + (col-96)**2 <= 17**2)
              | ((row-3)**2 + (col-35)**2 <= 8**2))
    eligible = np.broadcast_to((col >= 14) & (col < 118), source.shape)
    labels, count = ndi.label(source)
    mapped, audit = warp_labels(labels, eligible, 42, (-192_000., 96_000.), 2_880., 1.)
    np.testing.assert_array_equal(np.bincount(mapped.ravel()), np.bincount(labels.ravel()))
    assert ndi.label(mapped > 0)[1] == count
    assert not np.any(mapped[~eligible])
    assert not np.array_equal(mapped, labels)
    assert audit['clipped'] == [1]
    np.testing.assert_array_equal(mapped == 1, labels == 1)


def test_same_world_coordinates_have_same_plateau_and_rim_in_other_windows():
    y, x = np.ogrid[:80, :95]
    labels, _ = ndi.label((y-25)**2 + (x-38)**2 < 20**2)
    dx = 960.
    atlas = PlateauAtlas(1, (0., 0.), dx, labels, edge_distance(labels, dx), np.ones(labels.shape, bool))
    # Different precision, including points near the source atlas edge.
    overview = atlas.sample(1, (0., 0.), (38, 42), 2*dx)
    close = atlas.sample(1, (16*dx, 0.), (76, 66), dx)
    for a, b in zip(overview, close):
        np.testing.assert_array_equal(a[:, 8:41], b[::2, ::2])
    for spacing, results in ((2*dx, overview), (dx, close)):
        assert results[0].shape == results[1].shape
    overview_rim = atlas.escarpment(1, (0., 0.), (38, 42), 2*dx, 15_000.)
    close_rim = atlas.escarpment(1, (16*dx, 0.), (76, 66), dx, 15_000.)
    np.testing.assert_array_equal(overview_rim[:, 8:41], close_rim[::2, ::2])
