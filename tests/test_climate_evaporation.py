"""K6: one evaporation scheme (FAO-56 Penman-Monteith land PET, Penman open water) and its world_climate wiring."""
import math

import numpy as np
import pytest

from terrain_pipeline import climate_evaporation as ce
from terrain_pipeline import world_climate as climate

CONFIG = dict(atmosphere_backend='game-diagnostic', macro_spacing_m=20000.)


# --- FAO-56 numerical examples (Allen et al. 1998, Chapter 3 and 4) -----------------------------------

def test_fao56_pressure_and_psychrometric_constant():
    # Example 2: altitude 1800 m -> P = 81.8 kPa, gamma = 0.0544 kPa/C.
    assert ce.atmospheric_pressure_kpa(1800.) == pytest.approx(81.8, abs=0.05)
    assert ce.psychrometric_constant_kpa_per_c(81.8) == pytest.approx(0.054, abs=0.0005)
    assert ce.saturation_vapour_pressure_kpa(24.5) == pytest.approx(3.075, abs=0.002)   # Example 3, Tmax


def test_fao56_example_18_uccle_daily():
    # 6 July, 100 m: Tmean 16.9 C, Rn 13.28 MJ/m2/d, u2 2.078, es 1.997, ea 1.409 kPa -> ET0 3.9 mm/day.
    pressure = ce.atmospheric_pressure_kpa(100.)
    assert ce.saturation_slope_kpa_per_c(16.9) == pytest.approx(0.122, abs=0.0005)
    assert ce.psychrometric_constant_kpa_per_c(pressure) == pytest.approx(0.0666, abs=0.0002)
    et0 = ce.penman_monteith_et0_mm_day(13.28, 16.9, 2.078, 1.997, 1.409, pressure)
    assert et0 == pytest.approx(3.88, abs=0.03)


def test_fao56_example_17_bangkok_monthly_and_example_20_lyon():
    et0 = ce.penman_monteith_et0_mm_day(14.19, 30.2, 2.0, 4.42, 2.85, ce.atmospheric_pressure_kpa(2.))
    assert et0 == pytest.approx(5.7, abs=0.05)
    et0 = ce.penman_monteith_et0_mm_day(13.48, 20.7, 2.0, 2.58, 1.68, ce.atmospheric_pressure_kpa(200.))
    assert et0 == pytest.approx(4.56, abs=0.05)


def test_fao56_net_radiation_matches_the_examples():
    # Example 17 (Bangkok, April): Ra 38.06, n/N 8.5/12.3 -> Rn 14.33. Example 18 (Uccle): Ra 41.09 -> 13.28.
    # The code uses the mean temperature in the long-wave term; Tmax/Tmin of the examples would give a 0.0x difference.
    assert ce.net_radiation_mj_m2_day(38.06, 8.5 / 12.3, 30.2, 2.85, 2., 0.23) == pytest.approx(14.33, abs=0.05)
    assert ce.net_radiation_mj_m2_day(41.09, 9.25 / 16.1, 16.9, 1.409, 100., 0.23) == pytest.approx(13.28, abs=0.05)


def test_penman_open_water_limits():
    pressure = ce.atmospheric_pressure_kpa(0.)
    delta, gamma = ce.saturation_slope_kpa_per_c(20.), ce.psychrometric_constant_kpa_per_c(pressure)
    saturated = ce.penman_open_water_mm_day(10., 20., 3., 2.3, 2.3, pressure)       # no vapour deficit: equilibrium evaporation
    assert saturated == pytest.approx(delta / (delta + gamma) * 0.408 * 10., rel=1e-12)
    dry = ce.penman_open_water_mm_day(10., 20., 3., 2.3, 1.0, pressure)
    assert dry > saturated
    # Windier air evaporates more from a free surface; a closed canopy (grass) is less sensitive than open water per unit.
    assert ce.penman_open_water_mm_day(10., 20., 6., 2.3, 1.0, pressure) > dry
    # Penman's classical grass/open-water factor 0.6-0.8 (1948): open water above reference grass, same inputs.
    grass = ce.penman_monteith_et0_mm_day(10., 20., 3., 2.3, 1.0, pressure)
    assert 1.1 < dry / grass < 1.7


# --- Earth-like annual PET by climate zone ----------------------------------------------------------

def _profile(lat, tmean, amp, rain, wind):
    phase = np.cos(2 * np.pi * (np.arange(12) - 6) / 12) * (1 if lat >= 0 else -1)
    cell = (12, 1, 1)
    return (np.broadcast_to((tmean + amp * phase)[:, None, None], cell).copy(), np.full(cell, float(rain)),
            np.full(cell, float(wind)), np.zeros(cell), np.zeros((1, 1)), np.full((1, 1), float(lat)))


# Idealised monthly climates and the annual reference ET0 (mm/yr) of the matching real regions in the FAO-56
# Penman-Monteith global products (FAO CLIMWAT 2.0 stations; Zomer, Xu and Trabucco 2022, Sci. Data 9:409, WorldClim
# 1970-2000). The ranges are rounded from those published maps and station tables; they are not re-fitted here and
# no raster was downloaded to check them.
ZONES = {
    'tropical rainforest': ((2, 26.5, 1, 200, 5), (1100, 1600)),
    'tropical savanna': ((12, 27, 3, 70,5), (1500, 2200)),
    'Sahara': ((25, 24, 10, 2,5), (2000, 2900)),
    'Mediterranean': ((38, 17, 8, 45,5), (1100, 1600)),
    'temperate NW Europe': ((50, 10.5, 7, 60,5), (550, 900)),
    'continental steppe': ((48, 6, 16, 35,5), (650, 1000)),
    'boreal': ((62, -1, 15, 40,5), (300, 600)),
    'tundra': ((70, -10, 13, 25,5), (100, 350)),
    'polar ice': ((80, -18, 12, 15,5), (0, 50)),
}


@pytest.mark.parametrize('zone', sorted(ZONES))
def test_annual_pet_is_inside_the_earth_range_of_each_zone(zone):
    args, (low, high) = ZONES[zone]
    result = ce.monthly_evaporation(*_profile(*args))
    annual = float(result['potential_et_mm'].sum())
    assert low <= annual <= high, (zone, annual)
    # Open water evaporates more than grass wherever it is thawed and zero where the ground is frozen all year.
    water = float(result['open_water_evaporation_mm'].sum())
    assert water >= annual and (water > annual if annual > 0 else water == 0.)


def test_pet_responds_to_dryness_wind_sun_and_cold_in_the_right_direction():
    base = ce.monthly_evaporation(*_profile(30, 22, 8, 40, 5))['potential_et_mm'].sum()
    # Thornthwaite sees only temperature: the new PET must grow when the same temperatures get drier or windier.
    assert ce.monthly_evaporation(*_profile(30, 22, 8, 2, 5))['potential_et_mm'].sum() > base
    assert ce.monthly_evaporation(*_profile(30, 22, 8, 40, 9))['potential_et_mm'].sum() > base
    assert ce.monthly_evaporation(*_profile(30, 12, 8, 40, 5))['potential_et_mm'].sum() < base
    # Same cell, same inputs: a winter month below freezing evaporates nothing.
    cold = ce.monthly_evaporation(*_profile(45, -2, 12, 40, 3))
    t = _profile(45, -2, 12, 40, 3)[0][:, 0, 0]
    assert np.all(cold['potential_et_mm'][t <= 0.] == 0.) and np.all(cold['open_water_evaporation_mm'][t <= 0.] == 0.)


def test_latitude_and_insolation_are_read_as_given():
    t, p, w, wz, z, lat = _profile(40, 15, 9, 50, 3)
    from terrain_pipeline.atmosphere_climate import daily_mean_insolation_w_m2
    explicit = ce.monthly_evaporation(t, p, w, wz, z, lat, insolation_w_m2=daily_mean_insolation_w_m2(lat))
    np.testing.assert_array_equal(explicit['potential_et_mm'], ce.monthly_evaporation(t, p, w, wz, z, lat)['potential_et_mm'])
    # A bent climate-latitude field is just another latitude array: the polar-night month has no sun, so lifting the
    # insolation of that month to a mid-latitude value must raise its PET.
    warm = t + 15.
    dark = ce.monthly_evaporation(warm, p, w, wz, z, np.full((1, 1), 85.))
    assert float(daily_mean_insolation_w_m2(np.full((1, 1), 85.))[11].max()) == 0.
    lit = np.broadcast_to(daily_mean_insolation_w_m2(np.full((1, 1), 85.)), warm.shape).copy()
    lit[11] = 150.
    assert ce.monthly_evaporation(warm, p, w, wz, z, np.full((1, 1), 85.), insolation_w_m2=lit)['potential_et_mm'][11] > dark['potential_et_mm'][11]
    with pytest.raises(ValueError, match='match'):
        ce.monthly_evaporation(t, p, w, wz, z, np.zeros((2, 2)))
    with pytest.raises(ValueError, match='Unknown PET parameter'):
        ce.monthly_evaporation(t, p, w, wz, z, lat, parameters_override=dict(typo=1.))


def test_parameter_validation():
    assert ce.parameters()['minimum_wind_2m_m_s'] == 2.0
    with pytest.raises(ValueError):
        ce.parameters(dict(land_albedo=1.5))
    with pytest.raises(ValueError):
        ce.parameters(dict(angstrom_a=0.7, angstrom_b=0.5))
    with pytest.raises(ValueError):
        ce.parameters(dict(net_radiation_fraction=0.))


# --- world_climate wiring ------------------------------------------------------------------------

def source(n=8):
    ocean = np.zeros((n, n), bool)
    ocean[:, :n // 2] = True
    bed = np.where(ocean, -100., 100. + np.arange(n)[None] * 40.)
    receiver = np.arange(n * n, dtype=np.int64) - 1
    return dict(elevation_m=bed, ocean_mask=ocean, receiver=receiver.reshape(n, n),
                order=np.arange(n * n, dtype=np.int64), world_seed=20260903,
                first_xz_m=[-35000., -35000.], spacing_m=10000., source_identity='fixture')


def reference():
    t = 20. + 3. * np.cos(2 * np.pi * (np.arange(12) - 6) / 12)
    return dict(schema='terragenesis-climate-reference-v1', latitude_deg=[-80., 0., 80.],
                monthly_zonal_sst_c=(t[:, None] + np.array([-15., 8., -15.])[None]).tolist(),
                reference_period='declared-fixture-not-observations')


def planet_fixture(rows=16, columns=32, spacing=100000., seed=4):
    rng = np.random.default_rng(seed)
    ocean = np.zeros((rows, columns), bool)
    ocean[:, : columns // 3] = True
    ocean[rows // 2:, columns // 2: columns // 2 + 2] = True
    bed = np.where(ocean, -150., 200. + np.abs(rng.normal(0., 800., (rows, columns))))
    receiver = np.arange(rows * columns, dtype=np.int64) - 1
    s = dict(elevation_m=bed, ocean_mask=ocean, receiver=receiver.reshape(rows, columns),
             order=np.arange(rows * columns, dtype=np.int64), world_seed=20260903,
             first_xz_m=[-(columns - 1) * spacing / 2, -(rows - 1) * spacing / 2], spacing_m=spacing, source_identity='p')
    cfg = dict(atmosphere_backend='game-diagnostic', macro_spacing_m=spacing, radius_m=columns * spacing / (2 * math.pi),
               reference_latitude_deg=0., geometry='planet', partition=dict(max_tile_macro_cells=64))
    return s, cfg


def test_default_config_and_identity_are_byte_identical():
    """Golden identities computed with world_climate before the evaporation change."""
    assert 'pet_method' not in climate._config(CONFIG)['diagnostic']
    assert climate._config(dict(CONFIG, diagnostic=dict(pet_method='thornthwaite'))) == climate._config(CONFIG)
    plain = climate.compute_climate(source(), CONFIG, reference())
    assert plain['metadata']['identity'] == '4850a551477e8439c887ae953842c827ee0d443261c5a0c614c78c3d92d62388'
    assert 'monthly_open_water_evaporation_mm' not in plain['arrays'] and 'evaporation' not in plain['metadata']
    growing = climate.compute_climate(source(), dict(CONFIG, diagnostic=dict(growing_season_biomes=True)), reference())
    assert growing['metadata']['identity'] == '297a21476b5ffa1ccb38cbe62af11df7dc10844bb78acde37301c3e62b7365f3'
    s, cfg = planet_fixture()
    assert climate.compute_climate(s, cfg, reference())['metadata']['identity'] == \
        'ab2e29aa3531b983efe0079341c082731ae2d929bd867ff2304c90be85bd637f'


def test_config_validation_of_the_new_keys():
    cfg = climate._config(dict(CONFIG, diagnostic=dict(pet_method='penman-monteith-fao56')))
    assert cfg['diagnostic']['pet_method'] == 'penman-monteith-fao56' and 'pet_parameters' not in cfg['diagnostic']
    assert climate._config(cfg) == cfg                                   # normalised config is stable
    cfg = climate._config(dict(CONFIG, diagnostic=dict(pet_method='penman-monteith-fao56', pet_parameters=dict(land_albedo=.2))))
    assert cfg['diagnostic']['pet_parameters'] == dict(land_albedo=.2)
    with pytest.raises(ValueError, match='pet_method'):
        climate._config(dict(CONFIG, diagnostic=dict(pet_method='hargreaves')))
    with pytest.raises(ValueError, match='non-default'):
        climate._config(dict(CONFIG, diagnostic=dict(pet_parameters=dict(land_albedo=.2))))
    with pytest.raises(ValueError, match='Unknown PET parameter'):
        climate._config(dict(CONFIG, diagnostic=dict(pet_method='penman-monteith-fao56', pet_parameters=dict(x=1.))))


def test_new_method_feeds_bucket_water_budget_and_publishes_open_water():
    cfg = dict(CONFIG, diagnostic=dict(pet_method='penman-monteith-fao56'))
    new = climate.compute_climate(source(), cfg, reference())
    old = climate.compute_climate(source(), CONFIG, reference())
    a = new['arrays']
    land = ~a['ocean_mask']
    assert new['metadata']['identity'] != old['metadata']['identity']
    assert new['metadata']['evaporation']['method'] == 'penman-monteith-fao56'
    assert a['monthly_open_water_evaporation_mm'].shape == a['monthly_pet_mm'].shape
    assert np.all(a['monthly_open_water_evaporation_mm'][:, ~land] == 0.) and np.all(a['monthly_pet_mm'][:, ~land] == 0.)
    assert np.all(a['monthly_open_water_evaporation_mm'][:, land] >= a['monthly_pet_mm'][:, land])
    # The soil bucket consumed the new PET and its water ledger still closes.
    assert np.max(np.abs(new['budgets']['land']['monthly_residual_m3'])) <= 1e-6 * max(np.max(new['budgets']['land']['monthly_precipitation_m3']), 1.)
    assert not np.allclose(a['monthly_actual_et_mm'], old['arrays']['monthly_actual_et_mm'])
    assert np.all(a['monthly_actual_et_mm'] <= a['monthly_pet_mm'] + 1e-9)


def test_growing_season_biomes_read_the_new_pet(monkeypatch):
    cfg = dict(CONFIG, diagnostic=dict(pet_method='penman-monteith-fao56', growing_season_biomes=True))
    ordinary = climate.compute_climate(source(), cfg, reference())
    real = ce.monthly_evaporation

    def huge(*args, **kwargs):
        result = real(*args, **kwargs)
        result['potential_et_mm'] = np.where(args[0] >= 5., 1.e5, result['potential_et_mm'])
        return result
    monkeypatch.setattr(ce, 'monthly_evaporation', huge)
    arid = climate.compute_climate(source(), cfg, reference())
    land = ~arid['arrays']['ocean_mask']
    warm = (arid['arrays']['monthly_temperature_c'] >= 5.).sum(axis=0) >= 3
    assert np.all(arid['arrays']['biome_id'][land & warm] == 4)          # P/PET < 0.2 -> arid_sparse_vegetation
    assert not np.all(ordinary['arrays']['biome_id'][land & warm] == 4)


def test_planet_new_method_runs_and_saves(tmp_path):
    s, cfg = planet_fixture()
    cfg = dict(cfg, diagnostic=dict(pet_method='penman-monteith-fao56'))
    manifest = climate.prepare_climate(s, tmp_path / 'p', cfg, reference())
    assert manifest['fields']['monthly_open_water_evaporation_mm']['units'] == 'mm/month'
    got = climate.query_climate(tmp_path / 'p', ['monthly_open_water_evaporation_mm'], months=[7])
    assert got['arrays']['monthly_open_water_evaporation_mm'].shape == (1, 16, 32)


def test_surface_water_evaporation_volume_for_lakes_and_reaches():
    # 150 mm/month over a 2 km x 30 m river reach and over a 12 km2 lake.
    assert ce.surface_water_evaporation_m3(150., 30. * 2000.) == pytest.approx(9000.)
    np.testing.assert_allclose(ce.surface_water_evaporation_m3(np.array([100., 200.]), 12.e6), [1.2e6, 2.4e6])
    with pytest.raises(ValueError):
        ce.surface_water_evaporation_m3(-1., 10.)


def test_land_wind_factor_is_a_validated_parameter_and_lowers_the_aerodynamic_term():
    args = _profile(40, 14, 9, 30, 6)
    default = ce.monthly_evaporation(*args)['potential_et_mm'].sum()
    windy = ce.monthly_evaporation(*args, parameters_override=dict(land_wind_factor=1.0))['potential_et_mm'].sum()
    assert windy > default
    with pytest.raises(ValueError, match='land_wind_factor'):
        ce.parameters(dict(land_wind_factor=0.))


def test_month_lengths_and_insolation_follow_the_planet_parameters():
    t, p, w, wz, z, lat = _profile(40, 15, 9, 50, 5)
    base = ce.monthly_evaporation(t, p, w, wz, z, lat)
    default_table = ce.monthly_evaporation(t, p, w, wz, z, lat, month_days=ce.MONTH_DAYS,
                                           planet=dict(solar_constant_w_m2=1361., obliquity_deg=23.44, year_days=365.))
    np.testing.assert_array_equal(default_table['potential_et_mm'], base['potential_et_mm'])
    np.testing.assert_array_equal(default_table['open_water_evaporation_mm'], base['open_water_evaporation_mm'])
    # A 730-day year: same daily rates, twice as many days per month, so twice the monthly depth for twice the rain.
    long_year = ce.monthly_evaporation(t, 2 * p, w, wz, z, lat, month_days=2 * ce.MONTH_DAYS,
                                       planet=dict(solar_constant_w_m2=1361., obliquity_deg=23.44, year_days=730.))
    np.testing.assert_allclose(long_year['potential_et_mm'], 2 * base['potential_et_mm'], rtol=1e-12)
    # A brighter sun raises PET; the planet dict is what the insolation reads.
    bright = ce.monthly_evaporation(t, p, w, wz, z, lat, planet=dict(solar_constant_w_m2=1700., obliquity_deg=23.44, year_days=365.))
    assert bright['potential_et_mm'].sum() > base['potential_et_mm'].sum()
    with pytest.raises(ValueError, match='month_days'):
        ce.monthly_evaporation(t, p, w, wz, z, lat, month_days=[30.] * 11)
