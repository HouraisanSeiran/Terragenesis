from dataclasses import replace

import numpy as np
from scipy.sparse import csr_matrix

from terrain_pipeline.planning_basin_fans import (
    FanSurface,
    InletSources,
    _raise_traps,
    advance,
)
from terrain_pipeline.planning_basin_sediment import FanForcing
from terrain_pipeline.planning_one_way import PlanningTerrain
from terrain_pipeline.planning_residual_pools import (
    settle_planning_pools,
    water_surface,
)
from terrain_pipeline.pyramid_closed_basins import (
    ClosedBasinForcing,
    classify_closed_basins,
)
from terrain_pipeline.pyramid_erosion import _build_level_mesh


def test_first_entry_keeps_spill_as_a_single_point_source():
    labels = np.array([-1, -1, 0, 0, -1, 1, -1])
    receiver = np.array([1, 2, 3, 4, 5, 6, -1])
    order = np.arange(6, -1, -1)
    from types import SimpleNamespace
    network = SimpleNamespace(labels=labels, receiver=receiver, order=order)
    sources = InletSources.trace(network, np.arange(1., 8.), np.ones(7), 10., np.arange(7.))
    sources.spill(4, 3, 25., 40., 10.)
    np.testing.assert_array_equal(sources.loads[2], [3., 20., 2.])
    np.testing.assert_array_equal(sources.loads[5], [30., 50., 11.])
    assert sources.upstream[2] == 1.
    assert sources.upstream[5] == 4.


def test_partial_fan_spends_only_balance_at_front():
    change = advance(np.array([4., 10., 1., 6.]), np.array([3., 1., 1., 0.]), 13.)
    np.testing.assert_array_equal(change, [0., 7., 0., 6.])


def test_burial_caps_positive_residual_only():
    graph = csr_matrix([[0., 12_000., 12_000.], [12_000., 0., 0.], [12_000., 0., 0.]])
    fan = FanSurface(
        cells=np.arange(3), bed=np.array([0., 100., 0.]), graph=graph, anchor=0,
        distance_m=np.array([0., 12_000., 12_000.]), spill=300., grade=0.,
        residual=np.array([0., 120., -70.]), bury_m=40., inlets=np.array([0]),
        inlet_distance_m=np.array([[0., 12_000., 12_000.]]), loads=np.ones((1, 3)),
        radii_m=np.array([12_000.]), height_m=np.array([0.]), upstream_m=np.array([300.]),
    )
    _, before_burial = fan.target(100.)
    _, during_burial = fan.target(110.)
    assert during_burial[1] > before_burial[1]
    np.testing.assert_allclose(during_burial, [110., 110. + 40. * np.exp(-.25), 110. - 70. * np.exp(-2.75)])
    np.testing.assert_array_equal(replace(fan, bury_m=0.).target(110.)[1], [110., 110., 110.])


def test_epsilon_flood_is_monotone_when_cells_start_draining():
    two_cells = csr_matrix([[0., 12_000.], [12_000., 0.]])
    low = _raise_traps(np.array([100., 99.99]), 0, 200., two_cells.indptr, two_cells.indices, two_cells.data)
    high = _raise_traps(np.array([100.005, 100.01]), 0, 200., two_cells.indptr, two_cells.indices, two_cells.data)
    np.testing.assert_allclose(low, [100., 100.24])
    np.testing.assert_allclose(high, [100.005, 100.245])

    rng = np.random.default_rng(160243)
    lengths = np.zeros((16, 16))
    for cell in range(16):
        for neighbor in (cell + 1, cell + 4, cell + 5):
            if neighbor < 16:
                lengths[cell, neighbor] = lengths[neighbor, cell] = rng.uniform(8_000., 18_000.)
    graph = csr_matrix(lengths)
    for _ in range(100):
        before = rng.uniform(99., 101., size=16)
        after = np.minimum(before + rng.uniform(0., .4, size=16), 101.)
        first = _raise_traps(before, 0, 101., graph.indptr, graph.indices, graph.data)
        second = _raise_traps(after, 0, 101., graph.indptr, graph.indices, graph.data)
        assert (before <= first).all() and (first <= second).all() and (second <= 101.).all()


def test_fan_pool_caps_fill_and_preserves_sediment():
    shape = (9, 10)
    bed = np.full(shape, 80.)
    bed[2:7, 2:8] = 20.
    bed[4, 8] = 35.
    bed[4, 9] = 5.
    land = np.ones(shape, bool)
    outlets = np.zeros(shape, bool)
    outlets[4, 9] = True
    mesh = _build_level_mesh(shape, 12_000., (0., 0.), 9, mesh_workers=1)
    runoff = np.full((12, *shape), 25.)

    def classify(surface, terminals):
        return classify_closed_basins(surface, land, mesh, runoff, runoff,
                                      ClosedBasinForcing(outlet_mask=terminals, monthly_runoff_mm=runoff))

    terrain = PlanningTerrain(bed, np.zeros(shape), land, outlets, bed, (0., 0.), 12_000., 9)
    params = FanForcing(1., denudation_m_per_myr=4., bury_m=40., runoff_volume=np.full(bed.size, 43.2e6))
    work, _, gap, ledger = settle_planning_pools(terrain, bed, mesh, classify(bed, outlets), classify, params, None)
    assert any(row["inlets"] for row in ledger["records"])
    assert not gap.any()
    filled = work.deposit > 0.
    assert filled.any()
    assert np.all(work.bed[filled] <= work.fill_ceiling[filled])
    assert abs(ledger["summary"]["residual_m3"]) / ledger["summary"]["local_m3"] < 1e-9
    assert (water_surface(work) >= work.bed).all()
