"""Sweep (whole-domain Gauss-Seidel) moisture solver: same steady state as the direct and tile solves, opt-in only."""
import numpy as np
import pytest

from terrain_pipeline.atmosphere_moisture import steady_moisture_budget
from terrain_pipeline.atmosphere_moisture_sweep import SweepSolver, sweep_steady_moisture_budget
from terrain_pipeline.atmosphere_climate import solve_diagnostic_monthly_rain
from terrain_pipeline import world_climate as climate

from test_moisture_partition import RAIN, SPACING, case, close, latitude_metric, periodic_case
from test_world_climate_partitioned import planet, reference


def whole(bed, east, south, evaporation, **kw):
    return steady_moisture_budget(bed, east, south, SPACING, evaporation, kw.pop('exterior', 0.), RAIN, **kw)


def sweep(bed, east, south, evaporation, **kw):
    return sweep_steady_moisture_budget(bed, east, south, SPACING, evaporation, kw.pop('exterior', 0.), RAIN,
                                        tolerance=1e-14, max_sweeps=5000, **kw)


KEYS = ('water_kg_m2', 'precipitation_kg_m2_s', 'terrain_rain_kg_m2_s', 'background_rain_kg_m2_s')


@pytest.mark.parametrize('kw', [
    dict(),
    dict(open_faces=('west', 'north', 'south'), exterior=12.),
    dict(max_orographic_rate_s_inv=4e-6),
])
def test_sweep_equals_direct_solve(kw):
    bed, east, south, evaporation = case(seed=11)
    ref = whole(bed, east, south, evaporation, **dict(kw))
    got = sweep(bed, east, south, evaporation, **dict(kw))
    for key in KEYS:
        close(got[key], ref[key], 1e-10)
    np.testing.assert_allclose(got['boundary_out_kg_s'], ref['boundary_out_kg_s'], rtol=1e-10, atol=1e-6)
    assert abs(got['residual_kg_s']) <= 1e-10 * got['precipitation_kg_s']
    assert got['partition']['relative_residual'] <= 1e-12 and got['partition']['tiles'] == 1


def test_sweep_periodic_metric_equals_direct_and_has_no_seam():
    bed, east, south, evaporation = periodic_case()
    f_row, f_face = latitude_metric(24)
    kw = dict(periodic_x=True, row_width_factor=f_row, face_width_factor=f_face)
    ref = whole(bed, east, south, evaporation, **kw)
    got = sweep(bed, east, south, evaporation, **kw)
    for key in KEYS:
        close(got[key], ref[key], 1e-10)
    k = 17
    east_rolled = np.concatenate([np.roll(east[:, :-1], k, axis=1), np.roll(east[:, :-1], k, axis=1)[:, :1]], axis=1)
    rolled = sweep(np.roll(bed, k, 1), east_rolled, np.roll(south, k, 1), np.roll(evaporation, k, 1), **kw)
    close(rolled['water_kg_m2'], np.roll(got['water_kg_m2'], k, 1), 1e-10)


def test_warm_start_and_non_convergence():
    bed, east, south, evaporation = case()
    solver = SweepSolver(*bed.shape, 1e-12, 5000)
    cold = sweep_steady_moisture_budget(bed, east, south, SPACING, evaporation, 0., RAIN,
                                        tolerance=1e-12, max_sweeps=5000, _solver=solver)
    warm = sweep_steady_moisture_budget(bed, east, south, SPACING, evaporation * 1.01, 0., RAIN,
                                        tolerance=1e-12, max_sweeps=5000, _solver=solver)
    assert warm['partition']['sweeps'] < cold['partition']['sweeps']
    close(warm['water_kg_m2'], 1.01 * cold['water_kg_m2'], 1e-9)          # linear in evaporation
    with pytest.raises(RuntimeError, match='did not converge'):
        sweep_steady_moisture_budget(bed, east, south, SPACING, evaporation, 0., RAIN, tolerance=1e-15, max_sweeps=1)


def test_monthly_rain_sweep_option_matches_tiles():
    bed, east, south, evaporation = periodic_case(rows=12, columns=24)
    ocean = bed < 0
    f_row, f_face = latitude_metric(12)
    wx = np.broadcast_to(east[:, :-1], (12, *bed.shape)).copy()
    wz = np.broadcast_to(0.5 * (south[1:] + south[:-1]), (12, *bed.shape)).copy()
    t = np.broadcast_to(np.linspace(25., -5., 12)[:, None], bed.shape)
    common = dict(spacing_m=SPACING, open_faces=('north', 'south'), periodic_x=True, row_width_factor=f_row,
                  face_width_factor=f_face, background_rain_rate_s_inv=5e-7, lift_scale_m=4000.,
                  land_recycling_fraction=0.75, evaporation_gustiness_m_s=8., exterior_water_kg_m2=20.)
    tiles = solve_diagnostic_monthly_rain(bed, ocean, t, wx, wz, partition=dict(
        max_tile_cells=50, tolerance=1e-13, max_sweeps=5000), **common)
    fast = solve_diagnostic_monthly_rain(bed, ocean, t, wx, wz, partition=dict(
        max_tile_cells=50, tolerance=1e-13, max_sweeps=5000, solver='sweep'), **common)
    close(fast['arrays']['monthly_precipitation_mm'], tiles['arrays']['monthly_precipitation_mm'], 1e-8)
    assert fast['metadata']['partition']['version'].startswith('sweep-')
    assert all(m['tiles'] == 1 and m['relative_residual'] < 1e-10 for m in fast['metadata']['partition']['months'])
    with pytest.raises(ValueError, match='solver'):
        solve_diagnostic_monthly_rain(bed, ocean, t, wx, wz, partition=dict(solver='lu'), **common)


def test_world_climate_sweep_option_and_default_unchanged():
    s, cfg = planet()
    tiles = climate.compute_climate(s, cfg, reference())
    fast_cfg = dict(cfg, partition=dict(max_tile_macro_cells=64, solver='sweep'))
    fast = climate.compute_climate(s, fast_cfg, reference())
    close(fast['arrays']['monthly_precipitation_mm'], tiles['arrays']['monthly_precipitation_mm'], 1e-7)
    assert fast['metadata']['config']['partition']['solver'] == 'sweep'
    assert 'solver' not in tiles['metadata']['config']['partition']                  # default config unchanged
    with pytest.raises(ValueError, match='solver'):
        climate._config(dict(cfg, partition=dict(solver='lu')))


def test_game_configuration_defaults_to_sweep_and_tight_recycling():
    cfg = climate._config(climate.game_configuration(dict(geometry='planet', radius_m=1e6, macro_spacing_m=40000.)))
    assert cfg['partition']['solver'] == 'sweep' and cfg['partition']['tolerance'] == climate.GAME_SWEEP_TOLERANCE
    assert cfg['diagnostic']['land_recycling_tolerance'] == climate.GAME_LAND_RECYCLING_TOLERANCE
    explicit = climate.game_configuration(dict(geometry='planet', partition=dict(solver='tiles', tolerance=1e-10)))
    assert explicit['partition'] == dict(solver='tiles', tolerance=1e-10)
    assert 'partition' not in climate.game_configuration()                # regional game config: no partition
    with pytest.raises(ValueError, match='land_recycling_tolerance'):
        climate._config(climate.game_configuration(dict(diagnostic=dict(land_recycling_tolerance=0.))))
