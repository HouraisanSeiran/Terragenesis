import numpy as np
import pytest

from terrain_pipeline.pyramid_runoff_downscale import (
    SmithBarstadParameters,
    downscale_month,
    orographic_anomaly_mm_h,
)
from terrain_pipeline.pyramid_tile_grid import GridWindow


PARAMETERS = SmithBarstadParameters(0.003, 2000.0, 0.006, 240.0, 420.0)


def test_flat_uniform_land_splits_parent_water_only_over_known_land():
    parent = GridWindow(4, 0, 0, 2, 1)
    child = GridWindow(2, 0, 0, 4, 2)
    land = np.ones(child.shape, dtype=bool)
    land[0, 0] = False
    height = np.full(child.shape, 200.0)
    result = downscale_month([[12.0, 0.0]], parent, height, child, land,
                             wind_u_m_s=8.0, wind_v_m_s=-5.0, background_mm_h=1.0,
                             parameters=PARAMETERS, boundary="reflect", halo_cells=2)
    np.testing.assert_array_equal(result, [[0.0, 4.0, 0.0, 0.0], [4.0, 4.0, 0.0, 0.0]])
    with pytest.raises(ValueError, match="overlapping land"):
        downscale_month([[0.0, 1.0]], parent, height, child, result > 0.0,
                        wind_u_m_s=0.0, wind_v_m_s=0.0, background_mm_h=1.0,
                        parameters=PARAMETERS)


def test_periodic_single_mode_matches_published_transfer():
    rows, cols, dx = 9, 17, 1000
    x = np.arange(cols)[None, :] * dx
    z = np.arange(rows)[:, None] * dx
    k = 2.0 * np.pi / (cols * dx)
    ell = -2.0 * np.pi / (rows * dx)
    phase = k * x + ell * z
    for u, v in [(9.0, 2.0), (-9.0, -2.0), (15.0, -10.0)]:
        sigma = u * k + v * ell
        m_squared = ((0.006 / sigma) ** 2 - 1.0) * (k**2 + ell**2)
        m = (np.copysign(np.sqrt(m_squared), sigma) if m_squared >= 0.0
             else 1j * np.sqrt(-m_squared))
        amplitude = 3.6e3j * 0.003 * sigma / (
            (1.0 - 2e3j * m) * (1.0 + 240.0j * sigma) * (1.0 + 420.0j * sigma))
        actual = orographic_anomaly_mm_h(200.0 * np.cos(phase), dx, wind_u_m_s=u,
                                         wind_v_m_s=v, parameters=PARAMETERS)
        np.testing.assert_allclose(actual, 200.0 * (amplitude * np.exp(1j * phase)).real,
                                   atol=1e-13)


def test_reflected_halo_retains_window_shape_and_local_signal():
    height = np.broadcast_to([100.0, 200.0, 400.0, 900.0, 900.0, 900.0], (5, 6))
    wind = dict(wind_u_m_s=8.0, wind_v_m_s=0.0, parameters=PARAMETERS)
    reflected = orographic_anomaly_mm_h(height, 1000, **wind, boundary="reflect", halo_cells=3)
    periodic = orographic_anomaly_mm_h(height, 1000, **wind)
    assert reflected.shape == height.shape
    assert np.isfinite(reflected).all()
    assert np.any(reflected > 0.0) and np.any(reflected < 0.0)
    assert not np.allclose(reflected, periodic)


def test_non_nested_parent_contributions_conserve_each_volume_and_sum():
    parent = GridWindow(3, -2, -2, 2, 2)
    child = GridWindow(2, -3, -3, 3, 3)
    terrain = 500.0 + 250.0 * np.cos(child.x_centers_m / 2.0)[None, :] * (
        np.sin(child.z_centers_m / 3.0)[:, None])
    land = np.ones(child.shape, dtype=bool)
    land[3, 3] = False
    volume = 1.0 + np.arange(16).reshape(parent.shape)

    def run(source):
        return downscale_month(source, parent, terrain, child, land, wind_u_m_s=0.02,
                               wind_v_m_s=-0.02, background_mm_h=0.2, parameters=PARAMETERS)

    actual = run(volume)
    pieces = np.zeros(child.shape)
    for row, col in np.ndindex(parent.shape):
        isolated = np.zeros(parent.shape)
        isolated[row, col] = volume[row, col]
        piece = run(isolated)
        np.testing.assert_allclose(piece.sum(), volume[row, col], rtol=1e-14)
        x0 = 3 * (parent.col_start + col)
        z0 = 3 * (parent.row_start + row)
        xs = child.x_centers_m
        zs = child.z_centers_m
        overlaps = ((z0 < zs + 1) & (zs - 1 < z0 + 3))[:, None] & (
            (x0 < xs + 1) & (xs - 1 < x0 + 3))
        assert not piece[~(overlaps & land)].any()
        pieces += piece
    np.testing.assert_allclose(actual, pieces, rtol=1e-14)
    assert np.all(actual >= 0.0)
    assert actual[3, 3] == 0.0


def test_partial_parent_support_fails_rather_than_filling_missing_area():
    parent = GridWindow(3, 0, 0, 2, 2)
    child = GridWindow(2, 0, 0, 2, 3)
    with pytest.raises(ValueError, match="matching complete"):
        downscale_month(np.ones(parent.shape), parent, np.zeros(child.shape), child,
                        np.ones(child.shape, dtype=bool), wind_u_m_s=0.0, wind_v_m_s=0.0,
                        background_mm_h=1.0, parameters=PARAMETERS)
