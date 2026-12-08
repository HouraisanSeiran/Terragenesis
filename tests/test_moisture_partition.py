"""Partitioned steady moisture budget: equals the whole-domain solve, conserves water, wraps a planet row."""
import numpy as np
import pytest

from terrain_pipeline.atmosphere_moisture import steady_moisture_budget
from terrain_pipeline.atmosphere_moisture_partition import partitioned_steady_moisture_budget, tile_layout

SPACING = 40000.
RAIN = 1e-5


def case(rows=36, columns=50, seed=7):
    rng = np.random.default_rng(seed)
    bed = rng.normal(0., 900., (rows, columns))
    bed[:, : columns // 3] = -200.                          # an ocean strip upwind
    east = rng.normal(4., 3., (rows, columns + 1))          # mostly eastward, some reversals
    south = rng.normal(0., 2., (rows + 1, columns))
    evaporation = np.where(bed < 0, 3e-5, 0.) + rng.uniform(0., 1e-6, (rows, columns))
    return bed, east, south, evaporation


def whole(bed, east, south, evaporation, **kw):
    return steady_moisture_budget(bed, east, south, SPACING, evaporation, kw.pop('exterior', 0.), RAIN, **kw)


def parts(bed, east, south, evaporation, **kw):
    return partitioned_steady_moisture_budget(bed, east, south, SPACING, evaporation, kw.pop('exterior', 0.), RAIN,
                                              tolerance=1e-13, **kw)


def close(a, b, rtol=1e-8):
    scale = max(float(np.max(np.abs(b))), 1e-30)
    assert float(np.max(np.abs(a - b))) <= rtol * scale


@pytest.mark.parametrize('tile', [60, 150, 400, 10000])
def test_tiles_reproduce_whole_domain_closed(tile):
    bed, east, south, evaporation = case()
    ref = whole(bed, east, south, evaporation)
    got = parts(bed, east, south, evaporation, max_tile_cells=tile)
    for key in ('water_kg_m2', 'precipitation_kg_m2_s', 'terrain_rain_kg_m2_s', 'background_rain_kg_m2_s'):
        close(got[key], ref[key])
    assert abs(got['residual_kg_s']) <= 1e-8 * got['precipitation_kg_s']
    p = got['partition']
    assert p['tiles'] == (len(p['z_cuts']) - 1) * (len(p['x_cuts']) - 1)
    assert abs(p['internal_exchange_imbalance_kg_s']) <= 1e-8 * max(p['internal_exchange_in_kg_s'], 1.)


def test_tiles_reproduce_whole_domain_with_open_sides():
    bed, east, south, evaporation = case(seed=11)
    kw = dict(open_faces=('west', 'north', 'south'), exterior=12.)
    ref = whole(bed, east, south, evaporation, **kw)
    got = parts(bed, east, south, evaporation, max_tile_cells=200, **kw)
    close(got['water_kg_m2'], ref['water_kg_m2'])
    np.testing.assert_allclose(got['boundary_in_kg_s'], ref['boundary_in_kg_s'], rtol=1e-8, atol=1e-6)
    np.testing.assert_allclose(got['boundary_out_kg_s'], ref['boundary_out_kg_s'], rtol=1e-8, atol=1e-6)


def test_month_factor_cache_reuses_operators_without_changing_budget(monkeypatch):
    from terrain_pipeline import atmosphere_moisture_partition as partition

    bed, east, south, evaporation = periodic_case(rows=10, columns=20)
    lu = partition.splu
    factorizations = []

    def counted(matrix):
        factorizations.append(matrix.shape)
        return lu(matrix)

    monkeypatch.setattr(partition, 'splu', counted)
    cache = partition._TileFactors(partition.MONTH_FACTOR_CACHE_BYTES)
    config = dict(periodic_x=True, max_tile_cells=50)
    for winds, rate in ((east, evaporation), (east, evaporation*.5), (east*.9, evaporation)):
        expect = parts(bed, winds, south, rate, **config)
        got = parts(bed, winds, south, rate, _factors=cache, **config)
        assert np.array_equal(got['precipitation_kg_m2_s'], expect['precipitation_kg_m2_s'])
        assert got['residual_kg_s'] == expect['residual_kg_s']
        tiles = got['partition']['tiles']
        assert len(factorizations) == (tiles if winds is east else 2*tiles)


def latitude_metric(rows):
    edges = np.linspace(-90., 90., rows + 1)                 # pole to pole
    centres = 0.5 * (edges[1:] + edges[:-1])
    face = np.cos(np.deg2rad(edges))
    face[[0, -1]] = 0.
    return np.cos(np.deg2rad(centres)), np.clip(face, 0., 1.)


def test_metric_tiles_reproduce_whole_domain_and_conserve():
    bed, east, south, evaporation = case(rows=30, columns=40, seed=3)
    f_row, f_face = latitude_metric(30)
    kw = dict(row_width_factor=f_row, face_width_factor=f_face)
    ref = whole(bed, east, south, evaporation, **kw)
    got = parts(bed, east, south, evaporation, max_tile_cells=150, **kw)
    close(got['water_kg_m2'], ref['water_kg_m2'])
    assert abs(ref['residual_kg_s']) <= 1e-9 * ref['precipitation_kg_s']
    assert abs(got['residual_kg_s']) <= 1e-8 * got['precipitation_kg_s']
    # A uniform metric of 1 is the uniform grid.
    ones = whole(bed, east, south, evaporation, row_width_factor=np.ones(30), face_width_factor=np.ones(31))
    close(ones['water_kg_m2'], whole(bed, east, south, evaporation)['water_kg_m2'], 1e-12)


def periodic_case(rows=24, columns=48, seed=5):
    bed, east, south, evaporation = case(rows, columns, seed)
    wrap = 0.5 * (east[:, 0] + east[:, -1])
    east[:, 0] = east[:, -1] = wrap
    return bed, east, south, evaporation


def test_periodic_planet_row_is_tiling_and_shift_invariant():
    bed, east, south, evaporation = periodic_case()
    f_row, f_face = latitude_metric(24)
    kw = dict(periodic_x=True, row_width_factor=f_row, face_width_factor=f_face)
    one = parts(bed, east, south, evaporation, max_tile_cells=24 * 48, **kw)     # a single self-wrapping tile
    many = parts(bed, east, south, evaporation, max_tile_cells=100, **kw)
    close(many['water_kg_m2'], one['water_kg_m2'])
    assert abs(many['residual_kg_s']) <= 1e-8 * many['precipitation_kg_s']
    assert np.allclose(many['boundary_in_kg_s'][:2], 0.) and np.allclose(many['boundary_out_kg_s'][:2], 0.)
    # Rolling the world east by k cells rolls the answer: no seam at x = 0.
    k = 17
    east_rolled = np.concatenate([np.roll(east[:, :-1], k, axis=1), np.roll(east[:, :-1], k, axis=1)[:, :1]], axis=1)
    rolled = parts(np.roll(bed, k, 1), east_rolled, np.roll(south, k, 1), np.roll(evaporation, k, 1),
                   max_tile_cells=100, **kw)
    close(rolled['water_kg_m2'], np.roll(many['water_kg_m2'], k, 1))


def test_rejections():
    bed, east, south, evaporation = case()
    with pytest.raises(ValueError):
        parts(bed, east, south, evaporation, periodic_x=True)                 # wrap faces differ
    bed, east, south, evaporation = periodic_case()
    with pytest.raises(ValueError):
        parts(bed, east, south, evaporation, periodic_x=True, open_faces=('west',))
    with pytest.raises(RuntimeError):
        partitioned_steady_moisture_budget(bed, east, south, SPACING, evaporation, 0., RAIN,
                                           max_tile_cells=50, tolerance=1e-15, max_sweeps=1)
    with pytest.raises(ValueError):
        steady_moisture_budget(bed, east, south, SPACING, evaporation, {'west': np.zeros(24)}, RAIN)  # not open


def test_layout_bounds_tile_size():
    for rows, columns, cap in ((1000, 3, 64), (7, 7, 1), (500, 800, 65536), (257, 255, 4096)):
        z, x = tile_layout(rows, columns, cap)
        assert z[0] == x[0] == 0 and z[-1] == rows and x[-1] == columns
        assert max(np.diff(z)) * max(np.diff(x)) <= cap and min(np.diff(z)) >= 1 and min(np.diff(x)) >= 1
