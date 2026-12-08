"""The experimental PDE preserves constants and imposed height pins."""
import numpy as np
from numba import set_num_threads
from terrain_pipeline.pyramid_direct_transient import integrate
from terrain_pipeline.pyramid_erosion import _build_level_mesh
from terrain_pipeline.pyramid_terrain_levels import raster_perimeter


def test_constant_surface_without_uplift_is_stationary_with_diffusion():
    set_num_threads(2)
    shape = (9, 9)
    surface = np.full(shape, 100.)
    fixed = raster_perimeter(shape)
    mesh = _build_level_mesh(shape, 960., (0., 0.), 20260903)
    bed, _, _, _, info = integrate(surface, np.zeros(shape), np.ones(shape),
        mesh, fixed, age=.1, steps=2, diffusion_coefficient=1920.**2)
    np.testing.assert_array_equal(bed, surface)
    assert info['completed']
    assert info['fixed_max_change_m'] == 0


def test_external_inflow_increases_drainage_area_without_changing_fixed_heights():
    shape = (9, 9)
    surface = np.tile(np.arange(9, 0, -1, dtype=float), (9, 1))
    exits = raster_perimeter(shape)
    mesh = _build_level_mesh(shape, 960., (0., 0.), 20260903)
    external = np.zeros(shape)
    external[4, 2] = 1e8
    base = integrate(surface, np.zeros(shape), np.ones(shape), mesh, exits,
        age=.01, steps=2, diffusion_coefficient=0)
    with_inflow = integrate(surface, np.zeros(shape), np.ones(shape), mesh, exits,
        age=.01, steps=2, diffusion_coefficient=0, external_area_m2=external)
    assert with_inflow[3][4, 2] >= 1e8
    assert with_inflow[0][4, 2] <= base[0][4, 2]
    np.testing.assert_array_equal(with_inflow[0][exits], surface[exits])
