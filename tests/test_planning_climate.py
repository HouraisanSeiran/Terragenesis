"""K8 planning-layer climate entry: macro grid, 12 km to 40 km aggregation, bilinear access, small end-to-end run."""
import numpy as np
import pytest

from terrain_pipeline import planning_climate as pc

SPACING = 12000.
MACRO = pc.MACRO_SPACING_M


def island(n, radius_cells=12):
    z, x = np.mgrid[0:n, 0:n].astype(float)
    centre = (n - 1) / 2
    land = (x - centre) ** 2 + (z - centre) ** 2 <= radius_cells ** 2
    bed = np.where(land, 150. + 20. * np.cos(x / 3.), -60. - 5. * np.sin(z / 4.))
    return bed, land


def test_macro_grid_covers_domain_with_pad_on_every_side():
    first = (-11064000., 1368000.)
    shape = (30, 30)
    grid = pc.macro_grid(first, shape, SPACING)
    lo_x, lo_z = grid['first_xz_m']
    nz, nx = grid['shape_zx']
    end = np.asarray(first) + (np.array([30, 30]) - 1) * SPACING
    assert grid['spacing_m'] == MACRO
    assert lo_x <= first[0] - MACRO and lo_z <= first[1] - MACRO
    assert lo_x + (nx - 1) * MACRO >= end[0] + MACRO
    assert lo_z + (nz - 1) * MACRO >= end[1] + MACRO


def test_aggregate_fractions_means_pads_and_sign_rules():
    n = 30
    first = (0., 0.)
    z, x = np.mgrid[0:n, 0:n].astype(float)
    xm = x * SPACING
    land = xm < 180000.
    bed = np.where(land, 0.2, -0.5)  # land cells near 0 m, sea cells near 0 m (sign rules must act)
    bed[:, :5] = np.where(land[:, :5], 300., -40.)
    bed40, land40 = pc.aggregate_to_macro(bed, land, first, SPACING, MACRO)
    grid = pc.macro_grid(first, (n, n), SPACING)
    assert bed40.shape == tuple(grid['shape_zx']) and land40.shape == bed40.shape
    assert land40.any() and (~land40).any()
    # pad cells (first and last row/column of the 40 km grid) are filled, never NaN
    assert np.isfinite(bed40).all()
    for edge in (land40[0], land40[-1], land40[:, 0], land40[:, -1]):
        assert edge.dtype == bool
    # sign rules
    assert (bed40[land40] >= pc.LAND_MIN_BED_M).all()
    assert (bed40[~land40] <= pc.SEA_MAX_BED_M).all()
    # land fraction threshold: the interior west cells are land, east cells sea
    lo_x = grid['first_xz_m'][0]
    centre_x = lo_x + np.arange(grid['shape_zx'][1]) * MACRO
    assert land40[:, (centre_x > 40000.) & (centre_x < 120000.)].all()
    assert not land40[:, centre_x > 260000.].any()


def test_aggregate_mean_bed_of_cell():
    n = 12
    bed = np.full((n, n), -30.)
    bed[:4, :4] = 100.
    land = bed > 0
    bed40, land40 = pc.aggregate_to_macro(bed, land, (0., 0.), SPACING, MACRO)
    assert np.isclose(bed40.max(), 100.) or np.isclose(bed40[land40].max(), 100.)
    assert land40.sum() >= 1


def test_at_points_nodes_linear_and_outside():
    grid = pc.macro_grid((-100000., 50000.), (20, 20), SPACING)
    nz, nx = grid['shape_zx']
    lo_x, lo_z = grid['first_xz_m']
    row, col = np.mgrid[0:nz, 0:nx].astype(float)
    flat = 3. * row + 2. * col
    cube = np.stack([flat, flat + 1.])
    clim = pc.PlanningClimate(grid, dict(f=flat, g=cube, t=np.ones((5, 5), dtype=int), u=np.ones(4)), {}, 'id')
    assert set(clim.arrays) == {'f', 'g'}  # only 2-D / 3-D float arrays kept
    xs = lo_x + np.array([0., 2., 5.]) * MACRO
    zs = lo_z + np.array([0., 1., 4.]) * MACRO
    np.testing.assert_allclose(clim.at_points('f', xs, zs), 3. * np.array([0., 1., 4.]) + 2. * np.array([0., 2., 5.]))
    mid = clim.at_points('f', lo_x + 1.5 * MACRO, lo_z + 0.5 * MACRO)
    assert np.isclose(mid, 3. * 0.5 + 2. * 1.5)
    three = clim.at_points('g', lo_x + 1.5 * MACRO, lo_z + 0.5 * MACRO)
    assert three.shape == (2,) and np.allclose(three, [mid, mid + 1.])
    with pytest.raises(ValueError):
        clim.at_points('f', lo_x - 1., lo_z + MACRO)
    with pytest.raises(ValueError):
        clim.at_points('f', lo_x + (nx - 1) * MACRO + 1., lo_z)
    raster = clim.at_grid('f', (lo_x + 0.5 * MACRO, lo_z + 0.5 * MACRO), (3, 4), MACRO / 4)
    assert raster.shape == (3, 4)


def test_compute_planning_climate_island_deterministic_and_identity():
    bed, land = island(40)
    first = (-240000., 120000.)
    first_run = pc.compute_planning_climate(bed, land, first, SPACING, 20260903)
    second = pc.compute_planning_climate(bed, land, first, SPACING, 20260903)
    for key in ('monthly_precipitation_mm', 'monthly_pet_mm', 'monthly_runoff_mm'):
        value = first_run.arrays[key]
        assert np.isfinite(value).all()
        assert (value >= 0).all()
        np.testing.assert_array_equal(value, second.arrays[key])
    assert first_run.identity == second.identity
    changed = pc.compute_planning_climate(bed + 5. * land, land, first, SPACING, 20260903)
    assert changed.identity != first_run.identity
    sampled = first_run.at_grid('monthly_precipitation_mm', first, (40, 40), SPACING)
    assert sampled.shape == (12, 40, 40) and np.isfinite(sampled).all()


def test_aggregation_cell_of_a_sample_does_not_depend_on_the_window():
    """A 12 km sample lands in the same world 40 km cell whatever the window origin (ties go up, 2026-12-02)."""
    from terrain_pipeline.planning_climate import aggregate_to_macro, macro_grid
    rng = np.random.default_rng(3)
    spacing, macro = 12000., 40000.
    world = rng.uniform(1., 500., (60, 60))
    land = np.ones(world.shape, bool)
    full = aggregate_to_macro(world, land, (0., 0.), spacing, macro)[0]
    g = macro_grid((0., 0.), world.shape, spacing, macro)
    for di, dj in ((5, 7), (12, 3)):
        sub = aggregate_to_macro(world[di:di + 40, dj:dj + 40], land[di:di + 40, dj:dj + 40],
                                 (dj * spacing, di * spacing), spacing, macro)[0]
        h = macro_grid((dj * spacing, di * spacing), (40, 40), spacing, macro)
        oz = int(round((h['first_xz_m'][1] - g['first_xz_m'][1]) / macro))
        ox = int(round((h['first_xz_m'][0] - g['first_xz_m'][0]) / macro))
        # interior 40 km cells are filled completely in both windows, so their means must agree
        inner = sub[3:-3, 3:-3]
        np.testing.assert_allclose(inner, full[oz + 3:oz + 3 + inner.shape[0], ox + 3:ox + 3 + inner.shape[1]], rtol=0, atol=1e-12)
