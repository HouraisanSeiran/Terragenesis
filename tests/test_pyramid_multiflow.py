import numpy as np
import pytest

from terrain_pipeline.pyramid_multiflow import (
    MultiflowConfig,
    accumulate_multiflow,
    freeman_weights,
    integrate_multiflow,
)


def fork_graph():
    # Node 2 has two lower neighbors; node 3 is equal-height with higher rank.
    indptr = np.array([0, 1, 2, 5, 6], dtype=np.int64)
    indices = np.array([2, 2, 0, 1, 3, 2], dtype=np.int32)
    lengths = np.array([2., 1., 2., 1., 1., 1.])
    filled = np.array([0., 2., 4., 4.])
    rank = np.array([0, 1, 2, 3])
    receiver = np.array([-1, -1, 1, 2], dtype=np.int32)
    return indptr, indices, lengths, filled, rank, receiver


def test_weights_use_actual_metric_slope_and_strictly_lower_rank_and_surface():
    args = fork_graph()
    weights = freeman_weights(*args, np.empty(0, dtype=np.int32), 1.1)
    assert np.array_equal(weights, [0., 0., .5, .5, 0., 1.])
    # Equal rise with a shorter metric edge increases its weight by length^-p.
    args[2][2] = 4.
    weights = freeman_weights(*args, np.empty(0, dtype=np.int32), 1.1)
    ratio = 2. ** 1.1
    assert weights[3] / weights[2] == pytest.approx(ratio)


def test_forced_edge_and_flat_fallback_preserve_single_receiver():
    args = fork_graph()
    forced = np.array([-1, -1, 1, -2], dtype=np.int32)
    weights = freeman_weights(*args, forced, 1.1)
    assert np.array_equal(weights[2:5], [0., 1., 0.])
    args[3][:] = 4.
    weights = freeman_weights(*args, np.empty(0, dtype=np.int32), 1.1)
    assert np.array_equal(weights[2:5], [0., 1., 0.])
    assert weights[5] == 1.


def test_multiflow_accumulation_splits_local_and_external_area_once():
    indptr, indices, lengths, filled, rank, receiver = fork_graph()
    weights = freeman_weights(indptr, indices, lengths, filled, rank, receiver,
                              np.empty(0, dtype=np.int32), 1.1)
    local = np.array([1., 1., 11., 1.])
    area = accumulate_multiflow(np.array([0, 1, 2, 3]), indptr, indices, weights, local)
    assert np.array_equal(area, [7., 7., 12., 1.])
    assert area[receiver < 0].sum() == local.sum()


def test_integrated_height_averages_branches_and_applies_cap_and_floor():
    indptr, indices, lengths, _, _, receiver = fork_graph()
    weights = np.array([0., 0., .25, .75, 0., 1.])
    args = (np.array([0, 1, 2, 3]), receiver, indptr, indices, lengths, weights,
            np.ones(4), np.ones(4), np.ones(4), np.empty(0), np.array([10., 20., 0., 0.]),
            2., .45, 1., .55, .75, np.empty(0), np.empty(0, dtype=bool),
            1., 1., 1., 1., 0.)
    height, capped = integrate_multiflow(*args)
    assert height[2] == pytest.approx(.25 * (10. + .75 * 2.) + .75 * (20. + .75))
    assert capped == 2
    with_floor = list(args)
    with_floor[9] = np.array([0., 0., 100., 0.])
    assert integrate_multiflow(*with_floor)[0][2] == 100.


@pytest.mark.parametrize("split_area", [False, True])
def test_solver_uses_registered_finish_areas_and_exact_checkpoint_resume(split_area):
    from terrain_pipeline.drainage import accumulate_flow, route_graph
    from terrain_pipeline.pyramid_erosion import ErosionConfig, solve_erosion_level

    shape = (9, 9)
    z, x = np.indices(shape)
    initial = 800. + 10. * z + 5. * x
    fixed = np.zeros(shape, bool)
    fixed[[0, -1], :] = True
    fixed[:, [0, -1]] = True
    args = (np.ones(shape), np.ones(shape), fixed, initial, 960., (0., 0.))
    kwargs = dict(world_seed=20260903, config=ErosionConfig(196.574),
                  multiflow=MultiflowConfig(split_area))
    calls = []

    def finish(height, receiver, order, area, mesh):
        local = np.full(height.size, 960. ** 2)
        if split_area:
            graph = route_graph(height, fixed, mesh)
            weights = freeman_weights(mesh.indptr, mesh.indices, mesh.edge_length_m,
                                      graph.filled.ravel(), graph.rank, receiver,
                                      np.empty(0, dtype=np.int32), 1.1)
            expected = accumulate_multiflow(order, mesh.indptr, mesh.indices, weights, local)
        else:
            expected = accumulate_flow(receiver, order, local)
        assert area.tobytes() == expected.reshape(shape).tobytes()
        calls.append(True)
        height[~fixed] += .125
        return height

    expected, expected_info = solve_erosion_level(initial, *args, **kwargs, finish=finish)
    saved = {}

    class Stop(Exception):
        pass

    def observe(iteration, target, mixed, entry):
        if iteration == 2:
            saved.update(bed=mixed.copy(), completed=iteration + 1)
            raise Stop

    with pytest.raises(Stop):
        solve_erosion_level(initial, *args, **kwargs, finish=finish, coupling_observer=observe)
    actual, info = solve_erosion_level(saved['bed'], *args, **kwargs, finish=finish,
                                      multiflow_resume=saved['completed'])
    assert len(calls) == 2
    assert actual.tobytes() == expected.tobytes()
    assert info['receiver'].tobytes() == expected_info['receiver'].tobytes()
    assert len(expected_info['iterations']) == 6
    assert info['iterations'] == expected_info['iterations'][3:]


def test_multiflow_none_keeps_default_result_and_info_bytes():
    from terrain_pipeline.pyramid_erosion import ErosionConfig, solve_erosion_level

    initial = np.arange(81., dtype=float).reshape(9, 9)
    fixed = np.zeros_like(initial, dtype=bool)
    fixed[[0, -1], :] = True
    fixed[:, [0, -1]] = True
    args = (initial, np.ones_like(initial), np.ones_like(initial), fixed, initial, 960., (0., 0.))
    kwargs = dict(world_seed=20260903, config=ErosionConfig(196.574))
    expected, old = solve_erosion_level(*args, **kwargs)
    actual, info = solve_erosion_level(*args, **kwargs, multiflow=None)
    assert actual.tobytes() == expected.tobytes()
    assert info['iterations'] == old['iterations']
    assert 'multiflow' not in info
