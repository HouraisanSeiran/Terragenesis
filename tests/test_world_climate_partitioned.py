"""World climate geometry/partition scenarios: flat plane beyond the regional bound, wrapping planet, legacy untouched."""
import math

import numpy as np
import pytest

from terrain_pipeline import world_climate as climate

BASE = dict(atmosphere_backend='game-diagnostic')


def reference():
    t = 20. + 3. * np.cos(2 * np.pi * (np.arange(12) - 6) / 12)
    return dict(schema='terragenesis-climate-reference-v1', latitude_deg=[-90., 0., 90.],
                monthly_zonal_sst_c=(t[:, None] + np.array([-25., 8., -25.])[None]).tolist(),
                reference_period='declared-fixture-not-observations')


def source(rows, columns, spacing, seed=4):
    rng = np.random.default_rng(seed)
    ocean = np.zeros((rows, columns), bool)
    ocean[:, : columns // 3] = True
    ocean[rows // 2:, columns // 2: columns // 2 + 2] = True
    land_height = 200. + np.abs(rng.normal(0., 800., (rows, columns)))
    bed = np.where(ocean, -150., land_height)
    receiver = np.arange(rows * columns, dtype=np.int64) - 1
    first = [-(columns - 1) * spacing / 2, -(rows - 1) * spacing / 2]
    return dict(elevation_m=bed, ocean_mask=ocean, receiver=receiver.reshape(rows, columns),
                order=np.arange(rows * columns, dtype=np.int64), world_seed=20260903,
                first_xz_m=first, spacing_m=spacing, source_identity='partition-fixture-%d' % seed)


def close(a, b, rtol=1e-7):
    assert float(np.max(np.abs(np.asarray(a, float) - np.asarray(b, float)))) <= rtol * max(float(np.max(np.abs(b))), 1e-30)


def test_flat_plane_partition_matches_regional_inside_the_regional_bound():
    s = source(12, 18, 20000.)
    legacy = climate.compute_climate(s, dict(BASE, macro_spacing_m=20000.), reference())
    cfg = dict(BASE, macro_spacing_m=20000., geometry='flat-plane', partition=dict(max_tile_macro_cells=30))
    tiled = climate.compute_climate(s, cfg, reference())
    assert legacy['metadata']['algorithm'] == climate.DIAGNOSTIC_VERSION
    assert tiled['metadata']['algorithm'] == climate.PARTITIONED_DIAGNOSTIC_VERSION
    assert tiled['metadata']['identity'] != legacy['metadata']['identity']
    np.testing.assert_array_equal(tiled['arrays']['monthly_temperature_c'], legacy['arrays']['monthly_temperature_c'])
    close(tiled['arrays']['monthly_precipitation_mm'], legacy['arrays']['monthly_precipitation_mm'])
    assert np.mean(tiled['arrays']['biome_id'] == legacy['arrays']['biome_id']) > .99
    part = tiled['metadata']['partition']
    assert part['periodic_x'] is False and all(m['tiles'] > 1 for m in part['months'])
    assert tiled['metadata']['geometry']['kind'] == 'flat-plane'


def test_flat_plane_exceeds_the_regional_longitude_bound():
    s = source(10, 330, 40000.)                       # 13200 km wide: beyond +-45 deg at 6371 km
    with pytest.raises(ValueError, match='Outside declared regional'):
        climate.plan_climate(s, dict(BASE, macro_spacing_m=40000.), reference())
    cfg = dict(BASE, macro_spacing_m=40000., max_macro_cells=1024, geometry='flat-plane')
    plan = climate.plan_climate(s, cfg, reference())
    assert plan['status'] == 'ready' and plan['partition_plan']['tiles'] >= 4
    out = climate.compute_climate(s, cfg, reference())
    assert np.isfinite(out['arrays']['monthly_precipitation_mm']).all()
    budget = out['budgets']['atmosphere']
    assert budget['maximum_relative_water_residual'] < 1e-8


def planet(rows=16, columns=32, spacing=100000., seed=4):
    s = source(rows, columns, spacing, seed)
    radius = columns * spacing / (2 * math.pi)
    cfg = dict(BASE, macro_spacing_m=spacing, radius_m=radius, reference_latitude_deg=0., geometry='planet',
               partition=dict(max_tile_macro_cells=64))
    return s, cfg


def test_planet_wraps_conserves_and_has_no_seam():
    s, cfg = planet()
    assert climate.plan_climate(s, cfg, reference())['latitude_range_deg'][1] < 90.
    out = climate.compute_climate(s, cfg, reference())
    meta = out['metadata']
    assert meta['algorithm'] == climate.PARTITIONED_DIAGNOSTIC_VERSION and meta['geometry']['periodic_x']
    assert meta['routing']['cell_area_m2'].startswith('spacing_m**2*cos')
    assert out['budgets']['atmosphere']['maximum_relative_water_residual'] < 1e-8
    lon = out['arrays']['longitude_deg']
    assert lon.min() >= -180. and lon.max() < 180.
    # Different tilings agree, and rolling the planet east rolls its climate (no seam at x=0).
    single = climate.compute_climate(s, dict(cfg, partition=dict(max_tile_macro_cells=16 * 32)), reference())
    close(out['arrays']['monthly_precipitation_mm'], single['arrays']['monthly_precipitation_mm'])
    k = 11
    rolled = dict(s, elevation_m=np.roll(s['elevation_m'], k, 1), ocean_mask=np.roll(s['ocean_mask'], k, 1),
                  source_identity='rolled')
    shifted = climate.compute_climate(rolled, cfg, reference())
    close(shifted['arrays']['monthly_precipitation_mm'], np.roll(out['arrays']['monthly_precipitation_mm'], k, 2))


def test_planet_area_shrinks_with_latitude_in_native_volumes():
    s, cfg = planet()
    out = climate.compute_climate(s, cfg, reference())
    land = out['budgets']['land']
    assert np.max(np.abs(land['monthly_residual_m3'])) <= 1e-6 * max(np.max(land['monthly_precipitation_m3']), 1.)
    area = out['arrays']['drainage_area_m2']
    rows = s['elevation_m'].shape[0]
    # Cell i drains to i-1, so the last cell drains only itself: spacing^2*cos(latitude of the last row).
    lat = float(out['arrays']['latitude_deg'][-1, -1])
    assert area[-1, -1] == pytest.approx(1e10 * math.cos(math.radians(lat)), rel=1e-5)
    # The terminal collects every cell: the sum of all row areas.
    rows_area = 1e10 * np.cos(np.deg2rad(out['arrays']['latitude_deg'][:, 0].astype(float))).sum() * s['elevation_m'].shape[1]
    assert area[0, 0] == pytest.approx(rows_area, rel=1e-5) and rows == 16


def test_rejections_and_legacy_identity():
    s, cfg = planet()
    with pytest.raises(ValueError, match='2\\*pi'):
        climate.plan_climate(s, dict(cfg, radius_m=cfg['radius_m'] * 1.01), reference())
    # K7: the planet geometry now carries an area-weighted snow/ice ledger (see test_planet_snow_ledger.py).
    assert climate._config(dict(cfg, snow_ice=dict(enabled=True, parameters={})))['snow_ice']['enabled']
    with pytest.raises(ValueError, match='partition accepts'):
        climate._config(dict(BASE, partition=dict(tiles=3)))
    with pytest.raises(ValueError, match='game-diagnostic'):
        climate._config(dict(geometry='flat-plane'))
    with pytest.raises(ValueError, match='flat-plane or planet'):
        climate._config(dict(BASE, geometry='torus'))
    legacy = climate._config(dict(BASE))
    assert 'partition' not in legacy and 'geometry' not in legacy
    assert climate._algorithm(legacy) == climate.DIAGNOSTIC_VERSION


def test_planet_product_saves_and_queries(tmp_path):
    s, cfg = planet()
    manifest = climate.prepare_climate(s, tmp_path / 'planet', cfg, reference())
    assert climate.query_climate(tmp_path / 'planet', [])['metadata']['algorithm'] == climate.PARTITIONED_DIAGNOSTIC_VERSION
    assert manifest['identity']
    got = climate.query_climate(tmp_path / 'planet', ['monthly_precipitation_mm', 'longitude_deg'], months=[1, 7])
    assert got['arrays']['monthly_precipitation_mm'].shape == (2, 16, 32)
    assert got['metadata']['partition']['periodic_x'] is True
