"""Review issues 1 and 4: lattice tie keys, block masks, locked channels, flow erosion."""
import numpy as np
import pytest

from terrain_pipeline.drainage import accumulate_flow
from terrain_pipeline.pyramid_direct_transient import integrate
from terrain_pipeline.pyramid_erosion import _build_level_mesh
from terrain_pipeline.pyramid_hash_tie_routing import HashTieRouting

SEED = 20260903


def _mesh(n, first, spacing=12000.):
    return _build_level_mesh((n, n), spacing, first, SEED)


def test_keys_are_distinct_and_shared_by_unaligned_windows():
    spacing = 12000.
    first = (-4_999_040., -7_999_040.)  # not a multiple of the spacing
    big = HashTieRouting(_mesh(40, first), np.zeros((40, 40), bool), SEED)
    assert np.unique(big.keys).size == big.keys.size
    shifted = (first[0] + 7 * spacing, first[1] + 5 * spacing)
    small = HashTieRouting(_mesh(20, shifted), np.zeros((20, 20), bool), SEED)
    assert np.array_equal(big.keys.reshape(40, 40)[5:25, 7:27], small.keys.reshape(20, 20))


def test_aligned_keys_equal_the_old_position_keys():
    from terrain_pipeline.drainage import _mix64
    mesh = _build_level_mesh((30, 30), 960., (-599040., -6000000.), SEED)
    x = np.rint(np.asarray(mesh.node_x_m) / mesh.spacing_m).astype('i8')
    z = np.rint(np.asarray(mesh.node_z_m) / mesh.spacing_m).astype('i8')
    old = _mix64(x.view('u8') ^ _mix64(z.view('u8')) ^ np.uint64(SEED))
    assert np.array_equal(HashTieRouting(mesh, np.zeros((30, 30), bool), SEED).keys, old)


def _slope(n):
    zz, xx = np.indices((n, n)).astype(float)
    return 5. * xx + .7 * np.abs(zz - n // 2) + np.random.default_rng(3).random((n, n))


def test_domain_mask_orders_only_valid_cells_and_conserves_area():
    n = 30
    bed = _slope(n)
    outlets = np.zeros((n, n), bool)
    outlets[:, 0] = True
    valid = np.zeros((n, n), bool)
    valid[5:25, :20] = True
    outlets &= valid
    routing = HashTieRouting(_mesh(n, (0., 0.)), outlets, SEED, valid=valid)
    receiver, order = routing.route(bed)
    assert order.size == valid.sum() and valid.ravel()[order].all()
    assert np.all(receiver[~valid.ravel()] == -1)
    inside = receiver[valid.ravel() & ~outlets.ravel()]
    assert valid.ravel()[inside].all()
    flow = accumulate_flow(receiver, order, np.where(valid, 1., 0.).ravel())
    assert flow[outlets.ravel()].sum() == valid.sum()


def _locked_trunk(n):
    bed = _slope(n) + 50.
    outlets = np.zeros((n, n), bool)
    outlets[n // 2, 0] = True
    row = n // 2
    locked = np.full(n * n, -1, np.int64)
    for col in range(1, n - 3):
        locked[row * n + col] = row * n + col - 1
        bed[row, col] = 2. * col  # prescribed profile, strictly descending to the outlet
    bed[row, 0] = 0.
    return bed, outlets, locked, row


def test_locked_channel_carries_water_to_its_outlet():
    n = 24
    bed, outlets, locked, row = _locked_trunk(n)
    # A deep pit beside the trunk must not capture it.
    bed[row + 1, 6] = -30.
    routing = HashTieRouting(_mesh(n, (0., 0.)), outlets, SEED, locked_receiver=locked)
    receiver, order = routing.route(bed)
    cells = np.flatnonzero(locked >= 0)
    assert np.array_equal(receiver[cells], locked[cells])
    flow = accumulate_flow(receiver, order, np.ones(n * n))
    # Every cell drains through the trunk to its single outlet.
    assert flow[row * n] == n * n


def test_locked_channel_rejects_a_rising_profile_and_non_neighbours():
    n = 24
    bed, outlets, locked, row = _locked_trunk(n)
    bed[row, 5] = 100.
    with pytest.raises(ValueError, match="descend"):
        HashTieRouting(_mesh(n, (0., 0.)), outlets, SEED, locked_receiver=locked).route(bed)
    bad = locked.copy()
    bad[row * n + 10] = row * n + 2
    with pytest.raises(ValueError, match="neighbour"):
        HashTieRouting(_mesh(n, (0., 0.)), outlets, SEED, locked_receiver=bad)


def _integrate(n=24, **options):
    bed, outlets, locked, row = _locked_trunk(n)
    mesh = _mesh(n, (0., 0.), 960.)
    return integrate(bed, np.full((n, n), 1e-3), np.full((n, n), 2e-5), mesh, outlets, age=200., steps=5,
                     diffusion_coefficient=0, fixed_height=outlets, routing_rule='global-cell-hash',
                     world_seed=SEED, **options), bed, locked


def test_integrate_keeps_locked_profile_and_block_outside():
    n = 24
    (h, receiver, order, area, report), bed, locked = _integrate(n)
    valid = np.ones((n, n), bool)
    valid[:, -3:] = False  # the trunk reaches column n-4
    (h2, receiver2, *_), _, _ = _integrate(n, domain_mask=valid, locked_receiver=locked)
    cells = locked >= 0
    assert np.array_equal(h2.ravel()[cells], bed.ravel()[cells])
    assert np.array_equal(h2[~valid], bed[~valid])
    assert np.all(receiver2[~valid.ravel()] == -1)


def test_flow_erosion_uniform_runoff_is_the_area_only_limit_and_contrast_matters():
    n = 24
    plain, _, _ = _integrate(n)
    uniform, _, _ = _integrate(n, annual_runoff_mm=np.full((n, n), 300.), reference_runoff_mm=300.)
    assert plain[0].tobytes() == uniform[0].tobytes()
    wet = np.where(np.indices((n, n))[1] > n // 2, 900., 100.)
    contrast, _, _ = _integrate(n, annual_runoff_mm=wet, reference_runoff_mm=300.)
    assert not np.array_equal(plain[0], contrast[0])


def test_external_inflow_needs_its_runoff_weighted_area():
    n = 24
    wet = np.where(np.indices((n, n))[1] > n // 2, 900., 100.)
    extra = np.zeros((n, n))
    extra[2, n - 2] = 1e9
    with pytest.raises(ValueError, match="runoff-weighted"):
        _integrate(n, annual_runoff_mm=wet, reference_runoff_mm=300., external_area_m2=extra)
    with pytest.raises(ValueError, match="only with flow erosion"):
        _integrate(n, external_effective_area_m2=extra)
    (h_small, *_), _, _ = _integrate(n, annual_runoff_mm=wet, reference_runoff_mm=300.,
                                     external_area_m2=extra, external_effective_area_m2=extra * .1)
    (h_large, *_), _, _ = _integrate(n, annual_runoff_mm=wet, reference_runoff_mm=300.,
                                     external_area_m2=extra, external_effective_area_m2=extra * 3.)
    assert h_large.sum() < h_small.sum()
