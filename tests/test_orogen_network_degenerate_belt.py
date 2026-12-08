import numpy as np
import pytest

from terrain_pipeline.mountain_ridges import _normals
from terrain_pipeline.world_water_layout import LAND_POLICY_ENV, WORLD_MAP_FRAME_M, set_land_policy


def test_normals_of_a_one_vertex_belt():
    tangent, normal = _normals(np.array([[3_024_000., -1_176_000.]]))
    assert tangent.shape == normal.shape == (1, 2) and np.isfinite(normal).all()


def test_normals_unchanged_for_a_real_line():
    pts = np.array([[0., 0.], [1., 0.], [2., 1.], [3., 3.]])
    tangent, normal = _normals(pts)
    assert np.allclose(np.hypot(*tangent.T), 1.0) and np.allclose((tangent * normal).sum(1), 0.0)


def test_world_map_window_with_a_collapsed_belt_builds(monkeypatch):
    """Seed 1, 300 km window at (1376, -1424) km under the 30-40% world-map policy used to stop with
    'Shape of array too small to calculate a numerical gradient'."""
    from terrain_pipeline.pyramid_orogen_network import PLATE_WARP, tectonic_orogen_network
    monkeypatch.delenv(LAND_POLICY_ENV, raising=False)
    set_land_policy(WORLD_MAP_FRAME_M, (0.30, 0.40))
    try:
        origin = (1_375_680.0, -1_423_680.0)
        end = (origin[0] + 312 * 960, origin[1] + 312 * 960)
        net, meta, _ = tectonic_orogen_network(1, (*origin, *end), plate_warp=PLATE_WARP)
    finally:
        set_land_policy()
    assert meta["statistics"]["belts"] > 0
