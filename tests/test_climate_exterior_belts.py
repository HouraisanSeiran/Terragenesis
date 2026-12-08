"""K4 pressure-belt exterior moisture: opt-in, window independent, default bit-identical."""
import numpy as np
import pytest

from terrain_pipeline import world_climate as climate

RADIUS_M = 6371000.
ROW_SPACING_M = 1667000.                         # ~15 deg of climate latitude; integer so window offsets are exact


def reference():
    months = np.arange(12)
    sst = 26. + 2. * np.cos(2 * np.pi * months / 12)
    return dict(schema='terragenesis-climate-reference-v1', latitude_deg=[-90., 0., 90.],
                monthly_zonal_sst_c=(sst[:, None] + np.array([-20., 0., -20.])[None]).tolist(),
                reference_period='fixture-not-observations')


def belt_source(rows=6, columns=5, first_row_m=0.):
    """Ocean west column, land elsewhere; row 0 sits on the equator, rows step 15 deg southward."""
    ocean = np.zeros((rows, columns), bool)
    ocean[:, 0] = True
    bed = np.where(ocean, -100., 300.)
    return dict(elevation_m=bed, ocean_mask=ocean,
                receiver=(np.arange(rows * columns, dtype=np.int64) - 1).reshape(rows, columns),
                order=np.arange(rows * columns, dtype=np.int64), world_seed=20260903,
                first_xz_m=[-(columns - 1) * ROW_SPACING_M / 2, first_row_m],
                spacing_m=ROW_SPACING_M, source_identity='exterior-belts-fixture')


def game_config(**diagnostic):
    cfg = climate.game_configuration(dict(macro_spacing_m=ROW_SPACING_M, reference_latitude_deg=0.))
    cfg['diagnostic'].update(diagnostic)
    return cfg


def belt_columns(source, config):
    validated = climate._config(config)
    context = climate.prepare_context(source, config, reference())
    return climate._exterior_water_columns(context, validated), context


def test_helper_annual_mean_column_falls_with_latitude():
    config = game_config(exterior_water_mode='pressure-belts')
    columns, _ = belt_columns(belt_source(), config)
    assert columns.shape == (12, 6, 5)
    annual = columns.mean(axis=0)[:, 1]                 # west edge column, cells at 0..75 deg
    assert 35. <= annual[0] <= 60.                      # equator
    assert 3. <= annual[4] <= 20.                       # 60 deg
    assert np.all(np.diff(annual) < 0.)                 # strictly drier poleward
    assert np.all(annual > 0.)


def test_helper_value_is_window_independent_and_exact():
    config = game_config(exterior_water_mode='pressure-belts')
    whole, _ = belt_columns(belt_source(rows=6), config)
    shifted_source = belt_source(rows=4, first_row_m=2 * ROW_SPACING_M)   # rows 2..5 of the big window
    window, _ = belt_columns(shifted_source, config)
    assert np.array_equal(window, whole[:, 2:6, :])


def test_default_and_explicit_constant_mode_are_bit_identical():
    source = belt_source()
    default = climate.compute_climate(source, game_config(), reference())
    constant = climate.compute_climate(source, game_config(exterior_water_mode='constant'), reference())
    ignored_scale = climate.compute_climate(source, game_config(exterior_water_mode='constant',
                                                                exterior_column_scale_kg_m2=1.), reference())
    for other in (constant, ignored_scale):
        assert other['metadata']['identity'] == default['metadata']['identity']
        assert set(other['arrays']) == set(default['arrays'])
        for name, array in default['arrays'].items():
            if isinstance(array, np.ndarray):
                assert np.array_equal(other['arrays'][name], array, equal_nan=True), name


def test_pressure_belts_changes_identity_and_records_mode():
    source = belt_source()
    default = climate.compute_climate(source, game_config(), reference())
    belts = climate.compute_climate(source, game_config(exterior_water_mode='pressure-belts'), reference())
    assert belts['metadata']['identity'] != default['metadata']['identity']
    belts_plan = climate.plan_climate(source, game_config(exterior_water_mode='pressure-belts'), reference())
    default_plan = climate.plan_climate(source, game_config(), reference())
    assert 'pressure-belts' in belts_plan['boundary']
    assert 'pressure-belts' not in default_plan['boundary']
    assert belts['metadata']['config']['diagnostic']['exterior_water_mode'] == 'pressure-belts'
    with pytest.raises(ValueError, match='exterior_water_mode'):
        climate._config(game_config(exterior_water_mode='sometimes'))
    for bad in (0., -1., float('nan')):
        with pytest.raises(ValueError, match='exterior_column_scale'):
            climate._config(game_config(exterior_water_mode='pressure-belts', exterior_column_scale_kg_m2=bad))


def test_pressure_belts_mass_balance_closes():
    out = climate.compute_climate(belt_source(), game_config(exterior_water_mode='pressure-belts'), reference())
    budget = out['budgets']['atmosphere']
    assert budget['maximum_relative_water_residual'] < 1e-8
    assert np.isfinite(out['arrays']['monthly_precipitation_mm']).all()


def test_pressure_belts_partitioned_tiles_and_sweep_agree():
    source = belt_source(rows=6, columns=5)
    results = {}
    for solver in ('tiles', 'sweep'):
        config = game_config(exterior_water_mode='pressure-belts')
        config['geometry'] = 'flat-plane'
        config['partition'] = dict(max_tile_macro_cells=6, solver=solver, tolerance=1e-12)
        results[solver] = climate.compute_climate(source, config, reference())
    tiles, sweep = results['tiles'], results['sweep']
    assert tiles['metadata']['partition']['months'][0]['tiles'] > 1
    expected = tiles['arrays']['monthly_precipitation_mm']
    scale = max(float(np.max(np.abs(expected))), 1e-30)
    assert float(np.max(np.abs(sweep['arrays']['monthly_precipitation_mm'] - expected))) <= 1e-7 * scale
