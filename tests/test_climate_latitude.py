"""K1-K3: climate-latitude field, planet parameters and wind rotation (game scenario, 2026-12-02)."""
import math

import numpy as np
import pytest

from terrain_pipeline import atmosphere_climate as ac
from terrain_pipeline import climate_latitude as cl
from terrain_pipeline import world_climate as wc

R = 6371000.
BASE = dict(atmosphere_backend='game-diagnostic')


# ----------------------------------------------------------------------------------------- field
def field(mode, seed=20261202, **options):
    return cl.latitude_field(dict(mode=mode, seed=seed, **options), R)


def sample(rng, count, extent):
    return rng.uniform(-extent, extent, count), rng.uniform(-extent, extent, count)


@pytest.mark.parametrize('mode', cl.MODES)
def test_field_is_window_independent_and_seed_determined(mode):
    f = field(mode)
    x = (np.arange(-40, 41) * 700e3)[None, :] * np.ones((81, 1))
    z = (np.arange(-40, 41) * 700e3)[:, None] * np.ones((1, 81))
    whole = f.latitude_deg(x, z)
    assert whole.shape == x.shape and np.isfinite(whole).all() and np.all(abs(whole) <= 90.)
    for rows, cols in ((slice(5, 30), slice(10, 70)), (slice(40, 41), slice(0, 81)), (slice(60, 80), slice(3, 9))):
        np.testing.assert_array_equal(f.latitude_deg(x[rows, cols], z[rows, cols]), whole[rows, cols])
    # a single point equals the same point inside any array
    np.testing.assert_array_equal(f.latitude_deg(x[17, 33], z[17, 33]), whole[17, 33])
    np.testing.assert_array_equal(field(mode).latitude_deg(x, z), whole)               # cached or rebuilt
    assert not np.array_equal(field(mode, seed=7).latitude_deg(x, z), whole)


def test_equator_mode_is_linear_distance_inside_the_planet_rectangle():
    f = field('equator')
    x = np.linspace(-0.9 * f.half_width, 0.9 * f.half_width, 40)
    on_equator = f.latitude_deg(x, f.equator_offset(x))
    assert np.max(abs(on_equator)) < 1e-9
    v = np.linspace(-0.6, 0.6, 7) * f.D
    for offset in v:
        z = f.equator_offset(x) - offset                                     # +offset = north
        np.testing.assert_allclose(f.latitude_deg(x, z), 90. * offset / f.D, atol=0.03)
    # the polar corner is rounded: within 0.15 degree of linear even at 0.9 of the pole distance
    z = f.equator_offset(x) - 0.9 * f.D
    np.testing.assert_allclose(f.latitude_deg(x, z), 81., atol=0.15)
    # polar band: beyond the vertical pole distance the field sits at the pole (rounded corners, < 0.1 degree short)
    z_north = f.equator_offset(x) - (f.D + 0.5 * f.band)
    assert np.all(f.latitude_deg(x, z_north) > 89.5)
    assert np.all(f.latitude_deg(x, f.equator_offset(x) + f.D + 0.5 * f.band) < -89.5)
    # hemispheres: +z is south, so phi falls with z
    assert f.latitude_deg(0., f.equator_z - 3e6) > 0 > f.latitude_deg(0., f.equator_z + 3e6)


def test_equator_curve_is_periodic_gentle_and_pole_distance_follows_the_radius():
    f = field('equator')
    x = np.linspace(-2 * f.half_width, 2 * f.half_width, 4001)
    np.testing.assert_allclose(f.equator_offset(x), f.equator_offset(x + 2 * f.half_width), atol=1e-6)
    slope = np.max(abs(np.gradient(f.equator_offset(x), x)))
    assert slope <= f.options['equator_max_slope'] * 1.001
    assert math.isclose(f.pole_distance_m, math.pi * R / 2)
    small = cl.latitude_field(dict(mode='equator', seed=1), R / 4)
    assert math.isclose(small.pole_distance_m, math.pi * R / 8)
    assert math.isclose(small.max_gradient_deg_per_m * small.pole_distance_m, 90.)


def test_translation_of_the_equator_translates_the_field():
    z0 = 2.5e6
    a = cl.latitude_field(dict(mode='equator', seed=5, equator_z_m=0.), R)
    b = cl.latitude_field(dict(mode='equator', seed=5, equator_z_m=z0), R)
    rng = np.random.default_rng(3)
    x = rng.uniform(-0.8, 0.8, 500) * a.half_width
    z = rng.uniform(-0.8, 0.8, 500) * a.D
    np.testing.assert_allclose(b.latitude_deg(x, z + z0), a.latitude_deg(x, z), atol=1e-6)


def gradient_ratio(f, x, z):
    gx, gz = f.gradient_deg_per_m(x, z)
    return np.hypot(gx, gz) / f.max_gradient_deg_per_m


@pytest.mark.parametrize('seed', [1, 20261202, 987654321])
def test_equator_interior_never_exceeds_earth_and_the_whole_field_stays_near_it(seed):
    f = field('equator', seed=seed)
    rng = np.random.default_rng(seed % 1000)
    # planet rectangle and its polar bands: the signed-offset construction is never faster than Earth
    x = rng.uniform(-f.half_width, f.half_width, 6000)
    z = f.equator_offset(x) - rng.uniform(-f.D - f.band, f.D + f.band, 6000)
    assert gradient_ratio(f, x, z).max() <= 1.0 + 1e-3
    assert abs(1. / f.max_gradient_deg_per_m / 1000. - 111.19) < 0.05            # 1 degree per 111.19 km
    # whole field incl. the transition and the noise outside (default patches 10,000 km, strength 2): measured p99
    # 6.66-6.72 over 3 seeds; gate = measured max x 1.2 (old gate 2.5 was for the radius-scaled noise)
    x, z = sample(rng, 20000, 60e6)
    assert np.percentile(gradient_ratio(f, x, z), 99) <= 8.1


NOISE_STATS_SEEDS = (1, 7, 42, 20261202, 987654321)


def test_noise_default_statistics_at_10000_km_patches():
    """Default patches (10,000 km, strength 2), 50 km grid, window +-20,000 km, 5 seeds. Measured: median |grad|
    2.15-2.56 G (per seed); p99 6.67-6.93 G; max 8.8-10.1 G (reported, not gated); fraction |phi|>60 per seed
    0.29-0.57, mean 0.43; fraction |phi|<23.4 per seed 0.12-0.30, mean 0.22 (gated on the 5-seed mean).
    p99 gate = max over seeds 6.93 x 1.2 = 8.3."""
    g = np.arange(-20e6, 20e6 + 1, 50e3)
    GX, GZ = np.meshgrid(g, g)
    medians, p99s, polar, tropic = [], [], [], []
    for seed in NOISE_STATS_SEEDS:
        f = field('noise', seed=seed)
        phi = f.latitude_deg(GX, GZ)
        ratio = gradient_ratio(f, GX, GZ)
        medians.append(np.median(ratio))
        p99s.append(np.percentile(ratio, 99))
        polar.append(np.mean(np.abs(phi) > 60.))
        tropic.append(np.mean(np.abs(phi) < 23.4))
    assert all(2.0 <= m <= 3.2 for m in medians), medians
    assert max(p99s) <= 8.3, p99s
    assert 0.2 <= np.mean(polar) <= 0.45, polar
    assert 0.2 <= np.mean(tropic) <= 0.45, tropic


def test_noise_defaults_reproduce_the_10000_km_prototype_and_ignore_the_radius():
    x = np.linspace(-6.6e6, 6.6e6, 330)
    X, Z = np.meshgrid(x, x)
    for seed in (7, 42):
        f = cl.LatitudeField(cl.normalize_latitude_field(dict(mode='noise', seed=seed), R), R)
        lam = 1.0e7                                       # prototype: attribute overrides on the old-style object
        proto = cl.LatitudeField(cl.normalize_latitude_field(dict(mode='noise', seed=seed), R), R)
        proto.noise_lambda = lam
        proto.noise_warp = 0.18 * lam
        proto.noise_band = 4. * lam
        proto.noise_amplitude = 2.0
        np.testing.assert_allclose(f.latitude_deg(X, Z), proto.latitude_deg(X, Z), rtol=0, atol=1e-9)
        small = cl.LatitudeField(cl.normalize_latitude_field(dict(mode='noise', seed=seed), 2000e3), 2000e3)
        xs = np.linspace(-20e6, 20e6, 201)
        XX, ZZ = np.meshgrid(xs, xs)
        np.testing.assert_allclose(f.latitude_deg(XX, ZZ), small.latitude_deg(XX, ZZ), rtol=0, atol=1e-12)


def test_noise_mode_has_several_poles_and_every_belt_in_between():
    f = field('noise')
    rng = np.random.default_rng(11)
    x, z = sample(rng, 20000, 300e6)
    phi = f.latitude_deg(x, z)
    assert np.mean(phi > 80) > 0.02 and np.mean(phi < -80) > 0.02                 # north and south polar zones
    assert np.mean(abs(phi) < 23.44) > 0.15 and np.mean(abs(phi) >= 66.56) > 0.2  # tropics and polar circles both present
    assert np.all(abs(phi) <= 90.)
    # smooth: nearby points never jump (1 km apart); measured max 9.2 G, gate = measured x 1.2 = 11.1 G (old 4 G)
    step = np.abs(f.latitude_deg(x + 1000., z) - phi)
    assert np.max(step) <= 1000. * f.max_gradient_deg_per_m * 11.1


@pytest.mark.parametrize('seed', [7, 42])
def test_noise_default_has_closed_cold_and_hot_patches(seed):
    """Default patches: closed polar (|phi|>60) and tropical (|phi|<23.4) components inside a +-30,000 km window,
    50 km grid, not touching the border. Measured per seed: 11-21 closed components (gate 3)."""
    from scipy import ndimage
    g = np.arange(-30e6, 30e6 + 1, 50e3)
    X, Z = np.meshgrid(g, g)
    phi = field('noise', seed=seed).latitude_deg(X, Z)
    for mask in (np.abs(phi) > 60., np.abs(phi) < 23.4):
        labels, count = ndimage.label(mask)
        edge = set(np.unique(np.concatenate([labels[0], labels[-1], labels[:, 0], labels[:, -1]])))
        closed = [i for i in range(1, count + 1) if i not in edge]
        assert len(closed) >= 3, (count, len(closed))


def _isoline_radius_km(f, x, z, h):
    """Curvature radius (km) of the phi isolines and |grad phi| by central differences with step h."""
    p = f.latitude_deg
    c = p(x, z)
    px, pz = (p(x + h, z) - p(x - h, z)) / (2 * h), (p(x, z + h) - p(x, z - h)) / (2 * h)
    pxx, pzz = (p(x + h, z) - 2 * c + p(x - h, z)) / h**2, (p(x, z + h) - 2 * c + p(x, z - h)) / h**2
    pxz = (p(x + h, z + h) - p(x + h, z - h) - p(x - h, z + h) + p(x - h, z - h)) / (4 * h * h)
    g = np.hypot(px, pz)
    kappa = (pxx * pz**2 - 2 * px * pz * pxz + pzz * px**2) / g**3
    return 1. / np.abs(kappa) / 1e3, g


def test_noise_isolines_are_smooth_and_not_discs():
    """Isolines of the noise field are smooth curves, not kinks and not discs.

    A patch field has maxima, minima and saddles, so the gradient direction legitimately flips across
    them; the test therefore measures the isoline curvature itself (2026-12-02). Small radii
    occur only near saddles, where |grad phi| is small, and are smooth bends: the radius does not
    change with the difference step (a kink would shrink with it). Measured on seeds 7 / 42, 20,000
    points in +-30,000 km: min radius 90 / 124 km where |grad| > 1 G, median 1,808 / 1,845 km where
    |grad| > 0.3 G, std/mean of |kappa| 1.38 / 1.36."""
    for seed in (7, 42):
        f = cl.latitude_field(dict(mode='noise', seed=seed), R)
        g_earth = f.max_gradient_deg_per_m
        x, z = np.random.default_rng(1).uniform(-30e6, 30e6, (2, 20000))
        radius, g = _isoline_radius_km(f, x, z, 2e3)
        keep = g > 0.3 * g_earth
        steep = g > 1.0 * g_earth
        assert np.median(radius[keep]) >= 1000.                         # smooth at climate-grid spacing
        assert radius[steep].min() >= 70.                               # no kinks where the bands are well defined
        kappa = 1. / radius[keep]
        assert np.std(kappa) > 0.3 * np.mean(kappa)                     # not constant curvature: no discs
        # the tightest bends are real smooth curvature: same radius with a 4x smaller and 4x larger step
        i = np.argsort(np.where(keep, radius, np.inf))[:20]
        fine, _ = _isoline_radius_km(f, x[i], z[i], 0.5e3)
        coarse, _ = _isoline_radius_km(f, x[i], z[i], 8e3)
        np.testing.assert_allclose(fine, radius[i], rtol=0.05)
        np.testing.assert_allclose(coarse, radius[i], rtol=0.05)


def test_transition_between_modes_is_continuous_and_leaves_the_planet_untouched():
    f = field('equator')
    rng = np.random.default_rng(5)
    # the blend weight is 1 on and around the planet rectangle, so the equator-mode field is exactly unchanged there
    x = rng.uniform(-f.half_width, f.half_width, 2000)
    z = f.equator_offset(x) - rng.uniform(-f.D - f.band, f.D + f.band, 2000)
    np.testing.assert_array_equal(f.blend_weight(x, z), 1.)
    np.testing.assert_array_equal(f.latitude_deg(x, z), f.equator_latitude_deg(x, z))
    far_x, far_z = sample(rng, 2000, 400e6)
    weight = f.blend_weight(far_x, far_z)
    assert weight.min() == 0. and weight.max() == 1. and np.all((weight >= 0) & (weight <= 1))
    # points on and around the planet rectangle border (east and north edge): no jump
    # (measured max 5.19 G over 400 m, gate = measured x 1.2 = 6.2 G; old gate 4 G)
    z_east = rng.uniform(-1.5, 1.5, 200) * f.D
    for x_edge in (f.half_width, -f.half_width, 2 * f.half_width):
        a = f.latitude_deg(x_edge - 200., z_east)
        b = f.latitude_deg(x_edge + 200., z_east)
        assert np.max(abs(a - b)) <= 400. * f.max_gradient_deg_per_m * 6.2
    # along a line leaving the planet eastwards phi changes smoothly all the way
    # (measured max 6.49 G, gate = measured x 1.2 = 7.8 G; old gate 4 G)
    far = np.linspace(0, 5 * f.half_width, 3000)
    phi_line = f.latitude_deg(far, np.full_like(far, f.equator_z))
    assert np.max(abs(np.diff(phi_line))) <= (far[1] - far[0]) * f.max_gradient_deg_per_m * 7.8
    # the blend region is wide: from the first point with weight < 1 to the last with weight > 0 along the equator
    line_w = f.blend_weight(far, np.full_like(far, f.equator_z))
    inside = np.nonzero(line_w < 1.)[0][0]
    outside = np.nonzero(line_w > 0.)[0][-1]
    assert far[outside] - far[inside] >= 0.9 * f.transition


def test_latitude_field_configuration_validation():
    with pytest.raises(ValueError, match='mode'):
        cl.normalize_latitude_field(dict(mode='flat', seed=1), R)
    with pytest.raises(ValueError, match='seed'):
        cl.normalize_latitude_field(dict(mode='noise'), R)
    with pytest.raises(ValueError, match='Unknown'):
        cl.normalize_latitude_field(dict(mode='noise', seed=1, bogus=1), R)
    for removed in ('noise_wavelength_fraction', 'noise_band_fraction', 'noise_roughness'):
        with pytest.raises(ValueError, match='Unknown'):
            cl.normalize_latitude_field(dict(mode='noise', seed=1, **{removed: 1.}), R)
    with pytest.raises(ValueError, match='noise_patch_wavelength_m'):
        cl.normalize_latitude_field(dict(mode='noise', seed=1, noise_patch_wavelength_m=1e6), R)
    with pytest.raises(ValueError, match='noise_patch_wavelength_m'):
        cl.normalize_latitude_field(dict(mode='noise', seed=1, noise_patch_wavelength_m=2e8), R)
    with pytest.raises(ValueError, match='noise_patch_strength'):
        cl.normalize_latitude_field(dict(mode='noise', seed=1, noise_patch_strength=5.), R)
    with pytest.raises(ValueError, match='noise_patch_strength'):
        cl.normalize_latitude_field(dict(mode='noise', seed=1, noise_patch_strength=0.1), R)
    with pytest.raises(ValueError, match='flat-plane'):
        wc._config(dict(BASE, latitude_field=dict(mode='noise', seed=1)))
    with pytest.raises(ValueError, match='flat-plane'):
        wc._config(dict(BASE, geometry='planet', latitude_field=dict(mode='noise', seed=1)))


# --------------------------------------------------------------------------------- wind rotation
def test_rotation_reproduces_the_legacy_frame_exactly():
    rng = np.random.default_rng(1)
    u, v_south = rng.normal(size=(2, 12, 6, 7))
    north = (np.zeros((6, 7)), -np.ones((6, 7)))                                     # legacy: north = -z
    east = (np.ones((6, 7)), np.zeros((6, 7)))
    wx, wz = wc.rotate_local_wind(u, v_south, north, east)
    np.testing.assert_array_equal(wx, u)
    np.testing.assert_array_equal(wz, v_south)


def test_rotation_is_a_rotation_by_the_local_angle():
    rng = np.random.default_rng(2)
    u, v_south = rng.normal(size=(2, 500))
    angle = rng.uniform(0, 2 * np.pi, 500)
    north = (np.cos(angle), np.sin(angle))
    east = (-north[1], north[0])
    wx, wz = wc.rotate_local_wind(u, v_south, north, east)
    np.testing.assert_allclose(np.hypot(wx, wz), np.hypot(u, v_south), rtol=1e-12)
    np.testing.assert_allclose(wx * north[0] + wz * north[1], -v_south, atol=1e-12)   # along north = -south
    np.testing.assert_allclose(wx * east[0] + wz * east[1], u, atol=1e-12)           # along east = zonal
    # east is north turned clockwise on the (x east, z south) map: north (0,-1) -> east (1,0)
    nx, ez = cl.north_east_unit(field('equator'), np.array([0.]), np.array([field('equator').equator_z]))
    assert nx[0][0] == pytest.approx(0., abs=0.12) and nx[1][0] == pytest.approx(-1., abs=0.01)


def test_north_follows_the_gradient_and_east_is_clockwise_from_it():
    f = field('equator')
    x = np.linspace(-0.7, 0.7, 25) * f.half_width
    z = f.equator_offset(x)
    north, east = cl.north_east_unit(f, x, z)
    length = np.hypot(*north)
    np.testing.assert_allclose(length, 1., atol=1e-3)
    assert np.all(north[1] < 0)                                                      # north is toward -z
    np.testing.assert_allclose(east[0], -north[1])
    np.testing.assert_allclose(east[1], north[0])
    assert np.all(east[0] > 0)                                                       # east roughly +x
    # across the field the gradient is perpendicular to the equator curve
    slope = np.gradient(z, x)
    tangent = np.stack([np.ones_like(slope), slope]) / np.hypot(1., slope)
    np.testing.assert_allclose((north[0] * tangent[0] + north[1] * tangent[1])[1:-1], 0., atol=0.02)   # ends: one-sided slope


def test_floor_makes_the_north_vector_shrink_at_polar_zones():
    f = field('noise')
    rng = np.random.default_rng(8)
    x, z = sample(rng, 3000, 150e6)
    nx, nz = f.north_unit(x, z)
    assert np.max(np.hypot(nx, nz)) <= 1. + 1e-9
    assert np.min(np.hypot(nx, nz)) < 0.9 and np.all(np.isfinite(nx))


# ------------------------------------------------------------------------------------- planet
def legacy_insolation(latitude_deg):
    centers = np.cumsum(ac.MONTH_DAYS) - ac.MONTH_DAYS / 2.0
    declination = np.deg2rad(23.44) * np.sin(2.0 * np.pi * (centers - 80.0) / 365.0)
    latitude = np.deg2rad(np.asarray(latitude_deg, dtype=np.float64))[None, ...]
    declination = declination.reshape((12,) + (1,) * (latitude.ndim - 1))
    hour_angle = np.arccos(np.clip(-np.tan(latitude) * np.tan(declination), -1.0, 1.0))
    insolation = 1361.0 / np.pi * (hour_angle * np.sin(latitude) * np.sin(declination) + np.cos(latitude) * np.cos(declination) * np.sin(hour_angle))
    return np.maximum(insolation, 0.0)


def test_insolation_defaults_are_bit_identical_and_parameters_act():
    lat = np.linspace(-89., 89., 91)
    np.testing.assert_array_equal(ac.daily_mean_insolation_w_m2(lat), legacy_insolation(lat))
    np.testing.assert_array_equal(ac.daily_mean_insolation_w_m2(lat, solar_constant_w_m2=1361.0, obliquity_deg=23.44, year_days=365.0),
                                  legacy_insolation(lat))
    np.testing.assert_allclose(ac.daily_mean_insolation_w_m2(lat, solar_constant_w_m2=2722.), 2 * legacy_insolation(lat), rtol=1e-14)
    tilted = ac.daily_mean_insolation_w_m2(np.array([85.]), obliquity_deg=35.)
    assert tilted.max() > ac.daily_mean_insolation_w_m2(np.array([85.])).max()      # more polar summer sun
    assert ac.daily_mean_insolation_w_m2(np.array([0.]), obliquity_deg=1.).std() < 5.  # no seasons without tilt
    longer = ac.daily_mean_insolation_w_m2(lat, year_days=730.)
    assert longer.shape == (12, 91) and np.all(np.isfinite(longer))


def test_planet_resolution_defaults_and_conflicts():
    planet, rotation, radius = cl.resolve_planet({}, rotation_rad_s=7.292e-5, radius_m=R)
    assert (rotation, radius) == (7.292e-5, R)                                       # untouched bit for bit
    assert planet == dict(solar_constant_w_m2=1361., obliquity_deg=23.44, year_days=365.,
                          rotation_period_h=2 * math.pi / 7.292e-5 / 3600., radius_m=R)
    again = cl.resolve_planet(planet, rotation_rad_s=rotation, radius_m=radius, explicit={'rotation_rad_s', 'radius_m'})
    assert again == (planet, rotation, radius)                                       # idempotent
    p, w, r = cl.resolve_planet(dict(rotation_period_h=48., radius_m=3e6), rotation_rad_s=7.292e-5, radius_m=R)
    assert w == pytest.approx(2 * math.pi / (48 * 3600)) and r == 3e6
    with pytest.raises(ValueError, match='radius_m'):
        cl.resolve_planet(dict(radius_m=3e6), rotation_rad_s=7.292e-5, radius_m=R, explicit={'radius_m'})
    for bad in (dict(obliquity_deg=50.), dict(obliquity_deg=0.), dict(solar_constant_w_m2=-1.), dict(year_days=3.), dict(foo=1.)):
        with pytest.raises(ValueError):
            cl.resolve_planet(bad, rotation_rad_s=7.292e-5, radius_m=R)
    cfg = wc._config(dict(BASE, planet=dict(rotation_period_h=12.)))
    assert cfg['rotation_rad_s'] == pytest.approx(2 * math.pi / (12 * 3600)) and cfg['planet']['rotation_period_h'] == 12.
    assert wc._config(cfg) == cfg                                                    # _config is idempotent
    assert 'planet' not in wc._config(BASE) and 'latitude_field' not in wc._config(BASE)


def test_zone_boundaries_follow_tilt_rotation_and_radius():
    lat = np.array([-80., -45., 0., 10., 23.44, 30., 45., 60., 66.56, 89., 90.])
    assert cl.equivalent_latitude_for_temperature(lat, 23.44) is lat or np.array_equal(cl.equivalent_latitude_for_temperature(lat, 23.44), lat)
    assert cl.equivalent_latitude_for_wind(lat, 30.) is lat or np.array_equal(cl.equivalent_latitude_for_wind(lat, 30.), lat)
    assert cl.hadley_edge_deg(7.292e-5, R) == 30.
    assert cl.hadley_edge_deg(2 * 7.292e-5, R) == pytest.approx(15.)                  # twice as fast -> half as wide
    assert cl.hadley_edge_deg(7.292e-5 / 2, R) == pytest.approx(60.)                  # clipped at 60
    assert cl.hadley_edge_deg(7.292e-5 / 10, R) == 60.
    assert cl.hadley_edge_deg(7.292e-5, R / 2) == pytest.approx(60.)                  # smaller planet, wider cell
    tropics = cl.equivalent_latitude_for_temperature(np.array([35., -35., 0., 90.]), 35.)
    np.testing.assert_allclose(tropics, [23.44, -23.44, 0., 90.])                    # the 35 degree tropic gets the Earth tropic
    np.testing.assert_allclose(cl.equivalent_latitude_for_temperature(np.array([55.]), 35.), 66.56)
    belts = cl.equivalent_latitude_for_wind(np.array([15., -15., 52.5, 90.]), 15.)
    np.testing.assert_allclose(belts, [30., -30., 60., 90.])                          # edges 15 and 52.5 (halfway to the pole) map to 30 and 60
    assert np.all(np.diff(cl.equivalent_latitude_for_wind(np.linspace(0, 90, 91), 20.)) > 0)   # monotone
    assert cl.solar_temperature_offset_c(1361.) == 0.
    assert cl.solar_temperature_offset_c(1500.) > 0 > cl.solar_temperature_offset_c(1200.)
    assert cl.solar_temperature_offset_c(1361. * 1.1) == pytest.approx(255. * (1.1 ** .25 - 1.))
    assert cl.season_scale(23.44) == 1. and cl.season_scale(11.72) == 0.5


# ----------------------------------------------------------------------------- full climate runs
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
    bed = np.where(ocean, -150., 200. + np.abs(rng.normal(0., 800., (rows, columns))))
    receiver = np.arange(rows * columns, dtype=np.int64) - 1
    return dict(elevation_m=bed, ocean_mask=ocean, receiver=receiver.reshape(rows, columns),
                order=np.arange(rows * columns, dtype=np.int64), world_seed=20260903,
                first_xz_m=[-(columns - 1) * spacing / 2, -(rows - 1) * spacing / 2], spacing_m=spacing,
                source_identity='latitude-fixture-%d' % seed)


def small_config(**extra):
    return dict(BASE, macro_spacing_m=200000., geometry='flat-plane', partition=dict(max_tile_macro_cells=2000, solver='sweep'),
                diagnostic=dict(exterior_water_kg_m2=20., open_faces=['west', 'east', 'north', 'south'],
                                land_recycling_fraction=.5, seasonal_wind_belt_shift_deg=8., meridional_wind_m_s=.6),
                **extra)


def run(**extra):
    return wc.compute_climate(source(24, 48, 200000.), small_config(**extra), reference())


def test_default_configuration_adds_no_keys_and_the_earth_planet_changes_no_array():
    plain = run()
    for key in ('planet', 'latitude_field', 'climate_latitude'):
        assert key not in plain['metadata']['config'] and key not in plain['metadata']
    earth = run(planet=dict(solar_constant_w_m2=1361., obliquity_deg=23.44, year_days=365))
    assert set(earth['arrays']) == set(plain['arrays'])
    for name, value in plain['arrays'].items():
        np.testing.assert_array_equal(earth['arrays'][name], value, err_msg=name)
    assert earth['metadata']['planet']['zones']['hadley_edge_deg'] == 30.
    assert earth['metadata']['identity'] != plain['metadata']['identity']             # configuration echo differs
    # the Earth planet given through rotation/radius keys is the same default too
    period = 2 * math.pi / 7.292e-5 / 3600.
    again = run(planet=dict(rotation_period_h=period, radius_m=R))
    for name, value in plain['arrays'].items():
        np.testing.assert_allclose(again['arrays'][name], value, rtol=1e-6, atol=1e-6, err_msg=name)


@pytest.mark.parametrize('mode', cl.MODES)
def test_latitude_field_climate_runs_and_reports(mode):
    out = run(latitude_field=dict(mode=mode, seed=3))
    arrays = out['arrays']
    f = cl.latitude_field(dict(mode=mode, seed=3), R)
    # downstream reads the same phi the field gives, at native cell centres
    lat, _ = wc.spatial_fields((24, 48), [-(47) * 100000., -(23) * 100000.], 200000., wc._config(small_config(latitude_field=dict(mode=mode, seed=3))))
    np.testing.assert_array_equal(arrays['latitude_deg'], lat.astype(np.float32))
    assert np.isfinite(arrays['monthly_precipitation_mm']).all() and arrays['monthly_precipitation_mm'].sum() > 0
    meta = out['metadata']
    assert meta['climate_latitude']['mode'] == mode and meta['config']['latitude_field']['seed'] == 3
    assert meta['budgets' if 'budgets' in meta else 'algorithm'] is not None
    assert out['budgets']['atmosphere']['maximum_relative_water_residual'] < 1e-8
    # deterministic
    again = run(latitude_field=dict(mode=mode, seed=3))
    np.testing.assert_array_equal(again['arrays']['monthly_precipitation_mm'], arrays['monthly_precipitation_mm'])


def test_wind_follows_a_rotated_equator_in_the_full_chain():
    """Equator mode: the zonal trade wind blows along the equator curve, not along x."""
    f = cl.latitude_field(dict(mode='equator', seed=9, equator_max_slope=.3), R)
    cfg = wc._config(small_config(latitude_field=dict(mode='equator', seed=9, equator_max_slope=.3)))
    ref = wc.prepare_context(source(24, 48, 200000.), cfg, reference())
    base = np.broadcast_to(ref['atmosphere_boundary']['monthly_wind_x_m_s'], (12, 24, 48)).copy()
    zero = np.zeros_like(base)
    wx, wz = wc._climate_frame_wind(base, zero, ref, cfg)
    x, z = np.meshgrid(ref['first_xz_m'][0] + np.arange(48) * ref['spacing_m'],
                       ref['first_xz_m'][1] + np.arange(24) * ref['spacing_m'])
    north, east = cl.north_east_unit(f, x, z)
    np.testing.assert_allclose(wx, base * east[0][None], rtol=1e-12)
    np.testing.assert_allclose(wz, base * east[1][None], rtol=1e-12)
    # inside the planet rectangle the zonal speed is kept (unit east vector)
    inside = np.abs(x) < 0.9 * f.half_width
    np.testing.assert_allclose(np.hypot(wx, wz)[:, inside], np.abs(base)[:, inside], rtol=2e-3)


def test_planet_year_and_tilt_act_on_the_game_climate():
    plain = run()
    longer = run(planet=dict(year_days=730.))
    assert longer['metadata']['month_days'][0] == pytest.approx(62.)
    ratio = longer['arrays']['monthly_precipitation_mm'] / np.where(plain['arrays']['monthly_precipitation_mm'] > 0,
                                                                    plain['arrays']['monthly_precipitation_mm'], np.nan)
    assert np.nanmax(abs(ratio - 2.)) < 1e-6                                          # depths per month scale with the month
    warm = run(planet=dict(solar_constant_w_m2=1500.))
    assert np.mean(warm['arrays']['monthly_temperature_c']) > np.mean(plain['arrays']['monthly_temperature_c']) + 3.
    fast = run(planet=dict(rotation_period_h=12.))
    assert fast['metadata']['planet']['zones']['hadley_edge_deg'] == pytest.approx(15., rel=1e-2)   # 12 h solar day vs sidereal
    assert not np.array_equal(fast['arrays']['monthly_wind_x_m_s'], plain['arrays']['monthly_wind_x_m_s'])
    tilted = run(planet=dict(obliquity_deg=35.))
    assert tilted['metadata']['planet']['seasonal_wind_belt_shift_deg_effective'] == pytest.approx(8. * 35. / 23.44)
