"""One shared n=1 incision update for the 960 m chain and the planning layer."""
import numpy as np
from numba import njit

from terrain_pipeline.pyramid_time_steady import implicit_step
from terrain_pipeline.world_terrain import _incise_in_receiver_order


@njit(cache=False)
def _legacy_960m_kernel(height, fixed, receiver, order, factor):
    # Byte-for-byte copy of the kernel before the shared helper (TG 0d6f414).
    for node in order:
        target = receiver[node]
        if target >= 0 and not fixed[node] and height[node] > height[target]:
            height[node] = (height[node] + factor[node] * height[target]) / (1.0 + factor[node])


def _random_chain(rng, n):
    order = rng.permutation(n)
    receiver = np.full(n, -1, np.int64)
    for i in range(1, n):  # each node drains to one processed before it
        receiver[order[i]] = order[rng.integers(0, i)]
    return receiver, order


def test_960m_kernel_is_bitwise_unchanged():
    rng = np.random.default_rng(7)
    for _ in range(20):
        n = 400
        receiver, order = _random_chain(rng, n)
        height = rng.normal(500., 300., n)
        fixed = rng.random(n) < .05
        factor = rng.lognormal(0., 2., n)
        old, new = height.copy(), height.copy()
        _legacy_960m_kernel(old, fixed, receiver, order, factor)
        _incise_in_receiver_order(new, fixed, receiver, order, factor)
        assert old.tobytes() == new.tobytes()


def _planning_step(relief, receiver, order, uplift, dt=1.):
    n = relief.size
    x = np.arange(n, dtype=np.float64) * 1000.
    z = np.zeros(n)
    fixed = receiver < 0
    implicit_step(relief, order, receiver, x, z, uplift, np.full(n, 1e-3), np.full(n, 1e8), fixed,
                  relief.copy(), np.empty(0), dt, 1., .45, 1e-4, .45, 10.)
    return relief


def test_planning_step_never_raises_a_pit_cell():
    # Node 1 sits below its receiver (node 2), as inside a flooded depression.
    receiver = np.array([-1, 2, 0], np.int64)
    order = np.array([0, 2, 1], np.int64)
    relief = _planning_step(np.array([0., 5., 50.]), receiver, order, np.zeros(3))
    assert relief[1] == 5.
    assert relief[2] < 50.
    uplifted = _planning_step(np.array([0., 5., 50.]), receiver, order, np.array([0., 2., 0.]))
    assert uplifted[1] == 7.


def test_planning_step_matches_the_old_formula_above_the_receiver():
    receiver = np.array([-1, 0, 1], np.int64)
    order = np.array([0, 1, 2], np.int64)
    start = np.array([0., 40., 90.])
    uplift = np.array([0., 1., 1.])
    relief = _planning_step(start.copy(), receiver, order, uplift)
    n = 3
    expected = start.copy()
    for cell in (1, 2):
        d = receiver[cell]
        coefficient = 1. * (1e-3 * 1e8 ** .45 + 1e-4 * 1e8 ** (-.45)) / 1000.
        expected[cell] = (expected[cell] + 1. * 1. * uplift[cell] + coefficient * expected[d]) / (1. + coefficient)
    assert relief.tobytes() == expected.tobytes()


def test_planning_configuration_is_the_960m_formula():
    import pytest
    from terrain_pipeline.pyramid_erosion import ErosionConfig
    cfg = ErosionConfig(196.574, hillslope_coefficient=0., max_slope=np.inf)
    receiver = np.array([-1, 0, 1], np.int64)
    order = np.array([0, 1, 2], np.int64)
    n = 3
    x = np.arange(n, dtype=np.float64) * 12000.
    k, area, dt = np.full(n, 2e-4), np.array([3e9, 2e9, 1.44e8]), 5.
    relief = np.array([0., 900., 5000.])
    uplift = np.array([0., 1., 1.])
    expected = relief.copy()
    for cell in (1, 2):
        f = dt * k[cell] * area[cell] ** cfg.area_exponent / 12000.
        t = expected[cell] + dt * cfg.slope_scale * uplift[cell]
        expected[cell] = (t + f * expected[receiver[cell]]) / (1. + f) if t > expected[receiver[cell]] else t
    capped = implicit_step(relief, order, receiver, x, np.zeros(n), uplift, k, area, receiver < 0,
                           relief.copy(), np.empty(0), dt, cfg.slope_scale, cfg.area_exponent,
                           cfg.hillslope_coefficient, cfg.hack_exponent, cfg.max_slope)
    assert capped == 0
    np.testing.assert_allclose(relief, expected, rtol=1e-14)
    for bad in (dict(hillslope_coefficient=-1.), dict(max_slope=.8), dict(max_slope=0.)):
        with pytest.raises(ValueError):
            ErosionConfig(1., **bad)
