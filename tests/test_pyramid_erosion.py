import numpy as np
import pytest

from terrain_pipeline import pyramid_erosion
from terrain_pipeline.drainage import build_mesh, route_graph
from terrain_pipeline.pyramid_erosion import ErosionConfig, calibrate_slope_scale, solve_erosion_level


SEED = 20260903


def test_single_chain_integrates_hack_slope_from_fixed_base_with_inflow():
    bed = np.array([[8., 26., 32., 50.]])
    uplift = np.array([[0., 0.5, 0.2, 100.]])
    erodibility = np.array([[1., 2., 1., 3.]])
    fixed = np.array([[True, False, False, False]])
    base = np.array([[10., np.nan, np.nan, np.nan]])
    extra = np.array([[0., 0., 1000., 0.]])
    config = ErosionConfig(8., area_exponent=0.5, hillslope_coefficient=40., hack_exponent=0.4)
    height, info = solve_erosion_level(
        bed, uplift, erodibility, fixed, base, 10., (0., 0.), world_seed=SEED,
        config=config, external_area_m2=extra,
    )
    np.testing.assert_array_equal(info["receiver"], [-1, 0, 1, 2])
    np.testing.assert_array_equal(info["area_m2"], [[1400., 1300., 1200., 100.]])
    a = np.array([1300., 1200., 100.])
    expected_slope = np.minimum(0.75, 8. * uplift[0, 1:] / (erodibility[0, 1:] * a ** 0.5 + 40. * a ** -0.4))
    mesh = build_mesh(bed.shape, (0, 0), 10., SEED)
    lengths = np.hypot(np.diff(mesh.node_x_m), np.diff(mesh.node_z_m))
    expected_equilibrium = 10. + np.cumsum(lengths * expected_slope)
    fraction_initial = 0.5 ** 6
    np.testing.assert_allclose(
        height[0, 1:], fraction_initial * bed[0, 1:] + (1. - fraction_initial) * expected_equilibrium,
    )
    assert height[0, 0] == 10.
    assert bed[0, 0] == 8.
    assert info["iterations"][-1]["capped_fraction"] == 0.25


def test_locked_crossing_cannot_switch_to_nearer_outlet():
    bed = np.array([[0., 1., 2., 300., 200.]])
    fixed = np.array([[True, False, False, False, True]])
    extra = np.array([[0., 1e9, 0., 0., 0.]])
    forced = np.array([[-1, 2, 3, 4, -1]])
    common = dict(world_seed=SEED, config=ErosionConfig(200.), external_area_m2=extra)
    args = (bed, np.ones_like(bed), np.ones_like(bed), fixed, bed, 480., (0., 0.))
    _, free = solve_erosion_level(*args, **common)
    _, locked = solve_erosion_level(*args, **common, constrain_receivers=lambda mesh: forced)
    assert free["area_m2"][0, 0] >= 1e9
    np.testing.assert_array_equal(locked["receiver"], forced.ravel())
    assert locked["area_m2"][0, -1] == 1e9 + 4 * 480. ** 2
    assert locked["area_m2"][fixed].sum() == extra.sum() + bed.size * 480. ** 2

    forced[0, 3] = 2
    with pytest.raises(ValueError, match="without an explicit outlet"):
        solve_erosion_level(*args, **common, constrain_receivers=lambda mesh: forced)


def test_finish_edits_bed_then_reroutes_without_rebuilding_mesh(monkeypatch):
    bed = np.array([[20., 9., 8., 7., 0.]])
    fixed = np.array([[True, False, False, False, True]])
    meshes = []

    def remember(*args, **kwargs):
        mesh = build_mesh(*args, **kwargs)
        meshes.append(mesh)
        return mesh

    def finish(height, receiver, order, area_m2, mesh):
        assert mesh is meshes[0]
        assert receiver[2] == 3
        return np.array([[200., 2., 10., 300., 400.]])

    monkeypatch.setattr(pyramid_erosion, "build_mesh", remember)
    height, info = solve_erosion_level(
        bed, np.ones_like(bed), np.ones_like(bed), fixed, bed, 480., (0., 0.),
        world_seed=SEED, config=ErosionConfig(100.), finish=finish,
    )
    assert len(meshes) == 1
    assert info["receiver"][2] == 1
    np.testing.assert_array_equal(info["receiver"], route_graph(height, fixed, meshes[0]).receiver)
    np.testing.assert_array_equal(height[fixed], bed[fixed])


def test_calibration_recovers_one_physical_multiplier():
    area = np.array([[1920. ** 2, 13e6, 1e9, 2e9, 8e9]])
    uplift = np.array([[1., 2., 0.7, 1.5, 1.]])
    erodibility = np.array([[0.6, 1., 1.4, 2., 3.]])
    coefficient = 2.7e6
    scale = 19.
    slopes = scale * uplift / (erodibility * area ** 0.45 + coefficient * area ** -0.55)
    slopes[0, -2:] = [0.75, np.nan]
    assert calibrate_slope_scale(
        uplift, erodibility, area, slopes, hillslope_coefficient=coefficient,
    ) == pytest.approx(scale)


def test_floor_keeps_high_plain_and_propagates_it_to_upstream_target():
    bed = np.array([[5., 10., 10.]])
    fixed = np.array([[True, False, False]])
    floor = np.array([[50., 200., 30.]])
    height, info = solve_erosion_level(
        bed, np.zeros_like(bed), np.ones_like(bed), fixed, bed, 480., (0., 0.),
        world_seed=SEED, config=ErosionConfig(1.), floor_m=floor,
    )
    assert height[0, 0] == 5.
    assert height[0, 1] == 200.
    # The lowest permissible initialized bed moves halfway to the same
    # upstream-facing plain on each step even when local uplift is zero.
    assert height[0, 2] == 200. + (30. - 200.) * 0.5 ** 6
    np.testing.assert_array_equal(info["receiver"], [-1, 0, 1])


def test_transient_front_uses_inherited_time_area_and_local_erodibility():
    bed = np.array([[0., 100., 100., 100.]])
    fixed = np.array([[True, False, False, False]])
    plateau = np.array([[False, True, True, False]])
    k = np.array([[1., 2., 0.2, 1.]])
    extra = np.array([[0., 0., 100., 0.]])
    inherited = np.array([[3., np.nan, np.nan, np.nan]])
    mesh = build_mesh(bed.shape, (0, 0), 10., SEED)
    lengths = np.hypot(np.diff(mesh.node_x_m), np.diff(mesh.node_z_m))
    times = 3. + np.r_[0., np.cumsum(lengths / (k[0, 1:] * np.sqrt([400., 300., 100.])))]
    height, info = solve_erosion_level(
        bed, np.zeros_like(bed), k, fixed, bed, 10., (0., 0.),
        world_seed=SEED, config=ErosionConfig(1., area_exponent=0.5),
        external_area_m2=extra, transient_age=(times[1] + times[2]) / 2.,
        plateau_mask=plateau, outlet_travel_time=inherited,
    )
    np.testing.assert_allclose(info["travel_time"], times.reshape(bed.shape))
    np.testing.assert_array_equal(height, [[0., 100. / 64., 100., 100. / 64.]])


def test_unreached_plateau_keeps_original_surface_after_anchor_and_finish():
    bed = np.array([[5., 20.], [20., 20.]])
    initial = np.array([[9., 81.], [72., 63.]], dtype=np.float32)
    fixed = np.array([[True, False], [False, False]])
    plateau = np.array([[True, True], [False, True]])

    def finish(height, *_):
        np.testing.assert_array_equal(height[plateau & ~fixed], initial[plateau & ~fixed])
        height[:] = 50.
        return height

    height, info = solve_erosion_level(
        bed, np.zeros_like(bed), np.ones_like(bed), fixed, bed, 10., (0., 0.),
        world_seed=SEED, config=ErosionConfig(1., hillslope_diffusion_m=10., parent_anchor_m=20.),
        parent_cell_mean_m=np.array([[120.]]), floor_m=np.full_like(bed, 55.),
        finish=finish, transient_age=0., plateau_mask=plateau, plateau_initial_bed_m=initial,
    )
    np.testing.assert_array_equal(height, [[5., 81.], [55., 63.]])
    np.testing.assert_array_equal(initial, [[9., 81.], [72., 63.]])
    assert info["travel_time"][fixed] == 0.
    assert np.all(info["travel_time"][~fixed] > 0.)
