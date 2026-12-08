"""P2 equation equivalence, constraints, exact restart and disabled dispatch."""
from copy import deepcopy

import numpy as np
import pytest

from terrain_pipeline.pyramid_erosion import ErosionConfig, _integrate, solve_erosion_level
from terrain_pipeline.pyramid_time_steady import TimeSteadyConfig, front_time, implicit_step


def chain():
    order = np.arange(4, dtype=np.int64)
    receiver = np.array([-1, 0, 1, 2], dtype=np.int64)
    x = np.arange(4, dtype=float) * 10.
    z = np.zeros(4)
    area = np.array([400., 300., 200., 100.])
    fixed = np.array([True, False, False, False])
    return order, receiver, x, z, area, fixed


def test_backward_euler_includes_both_p2_transport_terms_and_uplift():
    order, receiver, x, z, area, fixed = chain()
    old = np.array([5., 100., 300., 500.])
    result = old.copy()
    uplift = np.array([0., .2, .3, .4])
    k = np.array([1., 2., 3., 4.])
    dt, scale, m, c, exponent, cap = .03, 2., .45, 40., .55, .75
    implicit_step(result, order, receiver, x, z, uplift, k, area, fixed, old,
                  np.empty(0), dt, scale, m, c, exponent, cap)
    expected = old.copy()
    for cell in order[1:]:
        coefficient = dt * (k[cell] * area[cell] ** m + c * area[cell] ** -exponent) / 10.
        expected[cell] = min((old[cell] + dt * scale * uplift[cell] + coefficient * expected[cell - 1]) /
                             (1. + coefficient), expected[cell - 1] + cap * 10.)
    np.testing.assert_array_equal(result, expected)
    tau = front_time(order, receiver, x, z, k, area, m, c, exponent)
    expected_time = np.r_[0., np.cumsum(10. / (k[1:] * area[1:] ** m + c * area[1:] ** -exponent))]
    np.testing.assert_allclose(tau, expected_time, rtol=1e-15)


@pytest.mark.parametrize('with_floor', [False, True])
def test_old_integrate_target_is_stationary_under_new_step_even_when_capped(with_floor):
    order, receiver, x, z, area, fixed = chain()
    uplift = np.array([0., .2, 50., .4])
    k = np.ones(4)
    outlets = np.array([5., 0., 0., 0.])
    floor = np.array([500., 12., 8., 30.]) if with_floor else np.empty(0)
    args = (order, receiver, x, z, uplift, k, area, floor, outlets,
            2., .45, 40., .55, .75, np.empty(0), np.empty(0, dtype=bool), 1., 1., 1., 1., 0.)
    target, _ = _integrate(*args)
    actual = target.copy()
    implicit_step(actual, order, receiver, x, z, uplift, k, area, fixed, outlets, floor,
                  100., 2., .45, 40., .55, .75)
    np.testing.assert_allclose(actual, target, rtol=1e-14, atol=1e-13)
    assert actual[0] == 5.  # A floor above the outlet never changes a fixed outlet.


def small_inputs():
    rows, cols = np.indices((9, 9))
    bed = (300. + rows * 17. + cols * 11.).astype('f4')
    fixed = np.zeros(bed.shape, bool)
    fixed[[0, -1], :] = True
    fixed[:, [0, -1]] = True
    args = (np.ones(bed.shape), np.ones(bed.shape), fixed, bed.copy(), 960., (0., 0.))
    options = dict(world_seed=20260903, config=ErosionConfig(196.574),
                   time_steady=TimeSteadyConfig(steps=30, stable_steps=1000,
                                               workflow_budget_s=1e20),
                   time_steady_land=np.ones(bed.shape, bool), continental_base_m=np.full(bed.shape, 150.))
    return bed, args, options


def test_saved_float64_step_resumes_same_bed_and_routes_then_finishes_once():
    initial, args, options = small_inputs()
    finishes = []
    def finish(height, *_):
        finishes.append(height.copy())
        result = height.copy()
        result[~args[2]] += 3.
        return result
    expected, expected_info = solve_erosion_level(initial, *args, **options, finish=finish)
    assert len(finishes) == 1
    finishes.clear()
    saved = {}
    class StopAtCheckpoint(Exception):
        pass
    def checkpoint(record, height, state):
        if record['step'] == 10:
            saved.update(height=height.copy(), state=deepcopy(state))
            raise StopAtCheckpoint
    with pytest.raises(StopAtCheckpoint):
        solve_erosion_level(initial, *args, **options, finish=finish, time_steady_observer=checkpoint)
    assert finishes == []
    actual, info = solve_erosion_level(saved['height'], *args, **options, finish=finish,
                                      time_steady_resume=saved['state'])
    assert actual.dtype == expected.dtype and actual.tobytes() == expected.tobytes()
    np.testing.assert_array_equal(info['receiver'], expected_info['receiver'])
    assert len(finishes) == 1
    assert info['time_steady']['resumed'] and info['time_steady']['start_step'] == 10
    assert [record['step'] for record in info['iterations']] == list(range(1, 31))


def test_twenty_step_whole_four_call_cost_gate_stops_before_finish():
    initial, args, options = small_inputs()
    options['time_steady'] = TimeSteadyConfig(steps=300, workflow_budget_s=1e-9)
    finish_calls = []
    actual, info = solve_erosion_level(initial, *args, **options,
        finish=lambda height, *_: finish_calls.append(True) or height)
    assert info['time_steady']['reason'] == 'whole_p2_cost_limit'
    assert info['time_steady']['steps_completed'] == 20
    assert not info['time_steady']['completed'] and finish_calls == []
    assert np.isfinite(actual).all()


def test_nonconstant_foundation_is_kept_physical_while_zero_relief_is_stationary():
    rows, cols = np.indices((5, 5))
    foundation = (rows + cols).astype(float)
    fixed = np.zeros((5, 5), bool)
    fixed[[0, -1], :] = True
    fixed[:, [0, -1]] = True
    actual, info = solve_erosion_level(foundation, np.zeros((5, 5)), np.ones((5, 5)), fixed,
        foundation, 960., (0., 0.), world_seed=20260903, config=ErosionConfig(196.574),
        continental_base_m=foundation, time_steady=TimeSteadyConfig(steps=20, workflow_budget_s=1e20),
        time_steady_land=np.ones((5, 5), bool))
    np.testing.assert_array_equal(actual, foundation)
    np.testing.assert_array_equal(info['time_steady']['residual_pre_finish_p50_p99_max_m'], [0., 0., 0.])


def test_explicit_disabled_option_keeps_all_solver_output_bytes():
    initial, args, options = small_inputs()
    for key in ('time_steady', 'time_steady_land'):
        options.pop(key)
    expected, old = solve_erosion_level(initial, *args, **options)
    actual, current = solve_erosion_level(initial, *args, **options, time_steady=None)
    assert actual.tobytes() == expected.tobytes()
    for name in ('receiver', 'order', 'area_m2'):
        assert current[name].dtype == old[name].dtype and current[name].tobytes() == old[name].tobytes()
    assert current['iterations'] == old['iterations']


def test_enabled_ice_is_rejected_before_any_candidate_solve():
    initial, args, options = small_inputs()
    with pytest.raises(ValueError, match='ice'):
        solve_erosion_level(initial, *args, **options, glacial_relief=object())
