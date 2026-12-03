"""Climate-latitude field phi(x, z) and planet-parameter zone scaling for the game climate.

Game scenario, not an observed climatology. ``phi`` is a *climate latitude* in degrees (-90..90,
north positive, +z points south) that the climate modules read instead of the geometric latitude
``reference_latitude_deg - (z - centre_z)/R``. ``phi`` depends only on the seed, the configuration and
the coordinates (never on a window).

Mode split (decided 2026-12-02). Inside the planet range the field is the ``equator`` mode, an
Earth-like zone layout (one equator, two poles, zones in order). Beyond the planet range, i.e. for
huge and infinite worlds, it is the ``noise`` mode. The transition between the two is a wide wavy
blend (see below). With ``mode='noise'`` the noise field is used everywhere.

* ``noise`` mode: noise-dominated patches, MC-biome style. A weak warped ramp plus multi-octave
  gradient noise, folded into [-90, 90] by ``rounded_triangle`` (linear slope, quadratically rounded
  poles). The octave noise dominates the ramp, so closed cold (polar) and hot patches appear and
  several north and south poles exist. The patch size is an absolute length, ``noise_patch_wavelength_m``
  (default 10,000 km), independent of the planet radius; ``noise_patch_strength`` (default 2) is the
  octave-noise amplitude in the climate coordinate. Trade-off: smaller patches give narrower climate
  bands (more bands and boundaries per map, steeper gradients). There are no discs, Voronoi borders or
  straight edges; iso-latitude lines are smooth curves of the warped field. The gradient is not
  hard-limited; p99 and the maximum |grad phi| are measured and reported, not bounded.
* ``equator`` mode: inside a planet-sized rectangle (east-west circumference 2*pi*R, north-south the
  two polar bands) ``phi`` is the signed offset from a seeded, gently curved, east-west periodic
  equator, linear at exactly 90 degrees per pole distance (never faster than Earth there; a rounded
  polar band holds it at the pole). Outside the rectangle the noise field takes over: the two are
  blended with a smootherstep weight whose edge coordinates are domain-warped, so the border is a
  wide wavy transition, never a seam. ``transition_width_fraction`` * D_v is the width.

The planet helpers further down map ``phi`` to an "equivalent Earth latitude" so the zone widths
follow obliquity (tropics, polar circles), rotation and radius (Hadley cell width), and the solar
constant (overall warmth).
"""
from __future__ import annotations

from functools import lru_cache
import json
import math

import numpy as np

MODES = ('equator', 'noise')
LATITUDE_FIELD_DEFAULTS = dict(
    equator_z_m=None,                # None: seeded offset within +-0.8 * pole distance of the origin
    equator_max_slope=0.10,          # max |d z_eq / d x| of the equator curve
    polar_band_fraction=0.15,        # thickness of the equator-mode polar band, in pole distances
    transition_width_fraction=2.0,   # equator -> noise blend width, in D_v
    noise_patch_wavelength_m=1.0e7,  # base wavelength of the warp and the octave noise (patch size), metres
    noise_warp_fraction=0.18,        # domain-warp displacement amplitude, in base wavelengths
    noise_patch_strength=2.0)        # octave-noise amplitude in the climate coordinate t (closed patches)
CORNER_FRACTION = 0.02               # rounding of polar-band edges, in D_v
NOISE_RAMP_WAVELENGTHS = 4.0         # weak ramp: one equator->pole distance per this many patch wavelengths
NOISE_OCTAVES = 3
NOISE_GAIN = 0.45                    # amplitude ratio between octaves (wavelength halves)
NOISE_RAW_GRADIENT = 0.6             # rms gradient (per unit lattice length) of the unit octave sum, measured
GRADIENT_STEP_M = 1000.              # finite-difference half step, independent of any window
EARTH = dict(radius_m=6371000., rotation_rad_s=7.292e-5, obliquity_deg=23.44, solar_constant_w_m2=1361.,
             year_days=365.)
PLANET_KEYS = ('solar_constant_w_m2', 'obliquity_deg', 'year_days', 'rotation_period_h', 'radius_m')
_MASK = (1 << 64) - 1


# ---------------------------------------------------------------------------------------------
# configuration
# ---------------------------------------------------------------------------------------------
def normalize_latitude_field(given, radius_m):
    """Validate ``latitude_field`` and fill defaults. ``seed`` (unsigned 64-bit int) and ``mode`` are required."""
    if not isinstance(given, dict):
        raise ValueError('latitude_field must be a dict')
    allowed = {'mode', 'seed'} | set(LATITUDE_FIELD_DEFAULTS)
    if set(given) - allowed:
        raise ValueError('Unknown latitude_field keys: '+str(sorted(set(given)-allowed)))
    if given.get('mode') not in MODES:
        raise ValueError("latitude_field mode must be 'equator' or 'noise'")
    seed = given.get('seed')
    if type(seed) is not int or not 0 <= seed < 2**64:
        raise ValueError('latitude_field seed must be an unsigned 64-bit integer')
    options = dict(LATITUDE_FIELD_DEFAULTS)
    options.update({k: v for k, v in given.items() if k in LATITUDE_FIELD_DEFAULTS})
    for key, value in options.items():
        if value is None and key == 'equator_z_m':
            continue
        if not np.isscalar(value) or not np.isfinite(value):
            raise ValueError('latitude_field '+key+' must be a finite scalar')
        options[key] = float(value)
    if not 0. <= options['equator_max_slope'] <= 0.3:
        raise ValueError('equator_max_slope must lie in [0, 0.3]')
    if not 0.02 <= options['polar_band_fraction'] <= 1.:
        raise ValueError('polar_band_fraction must lie in [0.02, 1]')
    if not 0.5 <= options['transition_width_fraction'] <= 10.:
        raise ValueError('transition_width_fraction must lie in [0.5, 10]')
    if not 2e6 <= options['noise_patch_wavelength_m'] <= 1e8:
        raise ValueError('noise_patch_wavelength_m must lie in [2e6, 1e8] metres')
    if not 0.5 <= options['noise_patch_strength'] <= 4.:
        raise ValueError('noise_patch_strength must lie in [0.5, 4]')
    if not 0. <= options['noise_warp_fraction'] <= 0.2:
        raise ValueError('noise_warp_fraction must lie in [0, 0.2] (larger folds the warp)')
    if not np.isfinite(radius_m) or radius_m <= 0.:
        raise ValueError('positive planet radius required')
    return dict(mode=given['mode'], seed=seed, **options)


# ---------------------------------------------------------------------------------------------
# counter-based hashing and gradient noise (window independent)
# ---------------------------------------------------------------------------------------------
def _mix(value):
    """splitmix64 finalizer on uint64 arrays."""
    with np.errstate(over='ignore'):
        value = value + np.uint64(0x9E3779B97F4A7C15)
        value = (value ^ (value >> np.uint64(30))) * np.uint64(0xBF58476D1CE4E5B9)
        value = (value ^ (value >> np.uint64(27))) * np.uint64(0x94D049BB133111EB)
        return value ^ (value >> np.uint64(31))


def _uniform(seed, ix, iz, channel):
    """Deterministic uniform [0, 1) per integer cell and channel."""
    with np.errstate(over='ignore'):
        h = _mix(np.uint64(seed & _MASK) ^ (ix.astype(np.int64).astype(np.uint64) * np.uint64(0x632BE59BD9B4E019)))
        h = _mix(h ^ (iz.astype(np.int64).astype(np.uint64) * np.uint64(0x9E6C63D0676A9A99)) ^ np.uint64(channel * 0x2545F4914F6CDD1D & _MASK))
    return (h >> np.uint64(11)).astype(np.float64) / float(1 << 53)


def _fade(t):
    """Quintic smootherstep 6t^5 - 15t^4 + 10t^3 (C2)."""
    return t*t*t*(t*(t*6.-15.)+10.)


def gradient_noise(seed, channel, x, z):
    """2-D gradient (Perlin-style) noise on the unit lattice, range about +-0.7; smooth (C2), window independent."""
    ix, iz = np.floor(x).astype(np.int64), np.floor(z).astype(np.int64)
    fx, fz = x-ix, z-iz
    total = 0.
    corners = {}
    for dz in (0, 1):
        for dx in (0, 1):
            angle = 2.*math.pi*_uniform(seed, ix+dx, iz+dz, channel)
            corners[dx, dz] = np.cos(angle)*(fx-dx)+np.sin(angle)*(fz-dz)
    u, v = _fade(fx), _fade(fz)
    bottom = corners[0, 0]*(1.-u)+corners[1, 0]*u
    top = corners[0, 1]*(1.-u)+corners[1, 1]*u
    return bottom*(1.-v)+top*v


def _relu(a, eps):
    """Smooth max(a, 0); slope in [0, 1]."""
    return 0.5*(a+np.sqrt(a*a+eps*eps))


POLE_ROUNDING = 0.25                 # share of the equator-pole distance over which a pole is rounded


def rounded_triangle(t, delta=POLE_ROUNDING):
    """Period-4 profile of the climate coordinate: linear (slope 1) from the equator to near the pole, a
    quadratic arc over the last ``delta`` so the pole is a smooth maximum (C1), then back down. Range [-1, 1]."""
    u = np.mod(np.asarray(t, float)+1., 4.)-1.                      # [-1, 3)
    f = np.where(u <= 1., u, 2.-u)                                  # fold at the pole: [-1, 1]
    a = np.abs(f)
    over = np.maximum(a-(1.-delta), 0.)
    rounded = a-over*over/(2.*delta)
    return np.sign(f)*rounded/(1.-0.5*delta)


def _smootherstep(t):
    t = np.clip(t, 0., 1.)
    return t*t*t*(t*(t*6.-15.)+10.)


# ---------------------------------------------------------------------------------------------
# the field
# ---------------------------------------------------------------------------------------------
class LatitudeField:
    """Evaluate phi and its gradient. Build with :func:`latitude_field`; instances are immutable."""

    def __init__(self, options, radius_m):
        self.options = dict(options)
        self.radius_m = float(radius_m)
        self.mode = options['mode']
        self.seed = options['seed']
        s = options['equator_max_slope']
        # Largest squared gradient of the vertical offset v = z_eq(x) - z against a horizontal offset
        # (corner of the polar band): eigenvalue of [[1 + s^2, s], [s, 1]].
        self.gradient_factor = math.sqrt(1.+s*s/2.+math.sqrt(s**4/4.+s*s))
        self.pole_distance_m = 0.5*math.pi*self.radius_m
        self.D = self.pole_distance_m*self.gradient_factor          # D_v: vertical distance of the poles
        self.max_gradient_deg_per_m = 90./self.pole_distance_m      # Earth's gradient, the reference
        self.eps = CORNER_FRACTION*self.D
        self.band = options['polar_band_fraction']*self.D
        self.half_width = math.pi*self.radius_m                     # planet east-west half extent
        self.transition = options['transition_width_fraction']*self.D
        # noise mode depends on the absolute patch size only, never on the planet radius
        self.noise_lambda = options['noise_patch_wavelength_m']
        self.noise_warp = options['noise_warp_fraction']*self.noise_lambda
        self.noise_band = NOISE_RAMP_WAVELENGTHS*self.noise_lambda     # equator -> pole distance along the ramp
        self.noise_amplitude = options['noise_patch_strength']          # octave-noise amplitude in t
        rng = np.random.default_rng([self.seed & 0xFFFFFFFF, self.seed >> 32, 0x6C61])
        angle = rng.uniform(0., 2.*math.pi)
        self.noise_direction = (math.cos(angle), math.sin(angle))
        self.noise_offset = float(rng.uniform(0., 4.))
        if options['equator_z_m'] is None:
            self.equator_z = float(rng.uniform(-.8, .8)*self.pole_distance_m)
        else:
            self.equator_z = options['equator_z_m']
        # East-west periodic equator wobble: integer harmonics of the circumference; the slope budget is
        # shared among them so max |f'| <= equator_max_slope (sum of A_i k_i).
        harmonics = rng.choice([1, 2, 3, 4], size=3, replace=False)
        share = rng.dirichlet(np.ones(3))
        k = 2.*math.pi*harmonics/(2.*self.half_width)
        self.wobble_k = k
        self.wobble_amplitude = share*s/np.maximum(k, 1e-30)
        self.wobble_phase = rng.uniform(0., 2.*math.pi, 3)

    # equator curve ---------------------------------------------------------------------------
    def equator_offset(self, x):
        """z of the equator curve at x (m)."""
        x = np.asarray(x, float)
        total = np.zeros(x.shape)
        for amplitude, k, phase in zip(self.wobble_amplitude, self.wobble_k, self.wobble_phase):
            total = total+amplitude*np.sin(k*x+phase)
        return self.equator_z+total

    def equator_latitude_deg(self, x, z):
        """Equator-mode phi without the east-west ends: 90 (dS - dN)/(dS + dN) of two polar bands (1-D in v)."""
        v = self.equator_offset(x)-z                                # north positive
        e, d, w = self.eps, self.D, self.band
        gap_n = _relu(d-v, e)+_relu(v-d-w, e)
        gap_s = _relu(d+v, e)+_relu(-v-d-w, e)
        return 90.*(gap_s-gap_n)/(gap_s+gap_n)

    # noise -----------------------------------------------------------------------------------
    def _warp(self, x, z, channel, wavelength, amplitude):
        """Domain-warped coordinates x + A n1, z + A n2 (n about +-0.7, so A * 1.4 peak displacement)."""
        wx = gradient_noise(self.seed, channel, x/wavelength, z/wavelength)
        wz = gradient_noise(self.seed, channel+1, x/wavelength+17.3, z/wavelength-9.1)
        return x+2.*amplitude*wx, z+2.*amplitude*wz

    def noise_field(self, x, z):
        """Climate coordinate t: 0 at an equator, +-1 at a pole, period 4 (equator -> pole -> equator -> pole).

        t = ramp(warped position) / D_band + octave noise (the rounded-triangle profile then folds it into [-1, 1]). The ramp gives bands of the planet's width in a
        seeded direction; the domain warp bends them; the octave noise adds undulation and lets the polar and
        hot zones close into patches where it wins over the ramp."""
        qx, qz = self._warp(x, z, 10, self.noise_lambda*1.3, self.noise_warp)
        ramp = (qx*self.noise_direction[0]+qz*self.noise_direction[1])/self.noise_band+self.noise_offset
        total = np.zeros(np.shape(qx))
        for octave in range(NOISE_OCTAVES):
            wavelength = self.noise_lambda/2**octave
            total = total+NOISE_GAIN**octave*gradient_noise(self.seed, 20+octave, qx/wavelength+3.7*octave, qz/wavelength+1.9*octave)
        return ramp+self.noise_amplitude*total

    def noise_latitude_deg(self, x, z):
        return 90.*rounded_triangle(self.noise_field(x, z))

    def blend_weight(self, x, z):
        """Equator-mode weight: 1 inside the planet rectangle, smootherstep to 0 over ``transition`` outside.

        Edge coordinates are domain-warped (wavelength 3 widths, displacement up to 0.255 widths) so the border wanders."""
        w = self.transition
        amplitude = 0.18*w
        reach = 2.*amplitude*0.7072                                   # largest warp displacement (noise <= sqrt(2)/2)
        qx, qz = self._warp(x, z, 40, 3.*w, amplitude)
        v = self.equator_offset(qx)-qz
        # the border is pushed out by ``reach`` so the planet rectangle itself is never touched by the blend
        ex = np.maximum(np.abs(qx)-(self.half_width+reach), 0.)/w
        ez = np.maximum(np.abs(v)-(self.D+self.band+reach), 0.)/w
        return (1.-_smootherstep(ex))*(1.-_smootherstep(ez))

    # public evaluation -----------------------------------------------------------------------
    def latitude_deg(self, x, z):
        x, z = np.broadcast_arrays(np.asarray(x, float), np.asarray(z, float))
        shape = x.shape
        return self._latitude_flat(x.ravel(), z.ravel()).reshape(shape)

    def _latitude_flat(self, x, z):
        if self.mode == 'noise':
            return self.noise_latitude_deg(x, z)
        weight = self.blend_weight(x, z)
        phi = self.equator_latitude_deg(x, z)
        outside = weight < 1.
        if np.any(outside):
            phi = np.array(phi, float)
            phi[outside] = (weight[outside]*phi[outside]
                            + (1.-weight[outside])*self.noise_latitude_deg(x[outside], z[outside]))
        return phi

    def gradient_deg_per_m(self, x, z, step_m=GRADIENT_STEP_M):
        """(dphi/dx, dphi/dz) by central differences with a fixed physical step."""
        x, z = np.asarray(x, float), np.asarray(z, float)
        h = step_m
        gx = (self.latitude_deg(x+h, z)-self.latitude_deg(x-h, z))/(2.*h)
        gz = (self.latitude_deg(x, z+h)-self.latitude_deg(x, z-h))/(2.*h)
        return gx, gz

    def north_unit(self, x, z, floor_fraction=0.25):
        """Local north as a (x, z) vector field of length <= 1: grad(phi)/max(|grad(phi)|, floor * G).

        The floor makes the vector shrink smoothly towards zero at saddles and at polar patches, where
        grad(phi) vanishes, instead of flipping direction discontinuously."""
        gx, gz = self.gradient_deg_per_m(x, z)
        norm = np.hypot(gx, gz)
        scale = np.maximum(norm, floor_fraction*self.max_gradient_deg_per_m)
        return gx/scale, gz/scale

    def metadata(self):
        return dict(kind='climate-latitude-field-2', mode=self.mode, seed=self.seed,
                    radius_m=self.radius_m, pole_distance_m=self.pole_distance_m,
                    vertical_pole_distance_m=self.D, earth_gradient_deg_per_m=self.max_gradient_deg_per_m,
                    equator_z_m=self.equator_z, polar_band_m=self.band,
                    planet_half_width_m=self.half_width, transition_width_m=self.transition,
                    noise_wavelength_m=self.noise_lambda,
                    options={k: v for k, v in self.options.items()},
                    formula='noise: phi = 90 * rounded_triangle(t), t = ramp + 3-octave gradient noise at domain-warped coordinates; equator: signed offset from a seeded '
                            'equator inside a planet-sized rectangle, smootherstep-blended (warped edge) into the noise field outside; '
                            'game scenario, not observed')


@lru_cache(maxsize=16)
def _cached(key, radius_m):
    return LatitudeField(json.loads(key), radius_m)


def latitude_field(config, radius_m):
    """Cached :class:`LatitudeField` for a (normalized or raw) ``latitude_field`` dict."""
    options = normalize_latitude_field(config, radius_m)
    return _cached(json.dumps(options, sort_keys=True), float(radius_m))


def north_east_unit(field, x, z, floor_fraction=0.25):
    """Local (north, east) unit-ish vectors in (x, z) components; east = north rotated clockwise on the map.

    With x east and z south, north = (n_x, n_z) and east = (-n_z, n_x). Equals ((0, -1), (1, 0)) for the
    legacy latitude ``reference - z/R``."""
    nx, nz = field.north_unit(x, z, floor_fraction)
    return (nx, nz), (-nz, nx)


# ---------------------------------------------------------------------------------------------
# planet parameters
# ---------------------------------------------------------------------------------------------
def resolve_planet(given, *, rotation_rad_s, radius_m, explicit=()):
    """Validate the ``planet`` key; return (planet dict with all five keys, rotation_rad_s, radius_m).

    ``rotation_period_h`` and ``radius_m`` fall back to the top-level ``rotation_rad_s`` / ``radius_m``
    (so an Earth-default ``planet`` leaves them bit-identical). A planet value that disagrees with an
    explicitly given top-level value is an error."""
    if not isinstance(given, dict):
        raise ValueError('planet must be a dict')
    if set(given) - set(PLANET_KEYS):
        raise ValueError('Unknown planet keys: '+str(sorted(set(given)-set(PLANET_KEYS))))
    planet = dict(solar_constant_w_m2=EARTH['solar_constant_w_m2'], obliquity_deg=EARTH['obliquity_deg'],
                  year_days=EARTH['year_days'])
    for key in ('solar_constant_w_m2', 'obliquity_deg', 'year_days', 'rotation_period_h', 'radius_m'):
        if key in given:
            value = given[key]
            if not np.isscalar(value) or not np.isfinite(value) or float(value) <= 0.:
                raise ValueError('planet '+key+' must be a finite positive scalar')
            planet[key] = float(value)
    if not 50. <= planet['solar_constant_w_m2'] <= 20000.:
        raise ValueError('planet solar_constant_w_m2 must lie in [50, 20000]')
    if not 1. <= planet['obliquity_deg'] <= 44.:
        raise ValueError('planet obliquity_deg must lie in [1, 44] (the Earth reference table cannot represent a pole warmer than the equator)')
    if not 20. <= planet['year_days'] <= 2000.:
        raise ValueError('planet year_days must lie in [20, 2000]')
    if 'rotation_period_h' in given:
        omega = 2.*math.pi/(planet['rotation_period_h']*3600.)
        gap = abs(omega-rotation_rad_s)/rotation_rad_s
        if 'rotation_rad_s' in explicit and gap > 1e-3:
            raise ValueError('planet rotation_period_h disagrees with rotation_rad_s')
        if gap > 1e-9:                      # a value derived from the same rotation keeps it bit-identical
            rotation_rad_s = omega
    else:
        planet['rotation_period_h'] = 2.*math.pi/rotation_rad_s/3600.
    if 'radius_m' in given:
        if 'radius_m' in explicit and abs(planet['radius_m']-radius_m) > 1e-9*radius_m:
            raise ValueError('planet radius_m disagrees with radius_m')
        radius_m = planet['radius_m']
    else:
        planet['radius_m'] = float(radius_m)
    return planet, rotation_rad_s, radius_m


def month_days_for_year(year_days):
    """Month lengths of a year of ``year_days`` days: the 365-day table scaled (exactly the table at 365)."""
    from terrain_pipeline.climate_classification import MONTH_DAYS
    return MONTH_DAYS if float(year_days) == 365. else MONTH_DAYS*(float(year_days)/365.)


def hadley_edge_deg(rotation_rad_s, radius_m):
    """Equivalent poleward edge of the Hadley cell, degrees (Earth 30).

    Scaling from Held & Hou (1980), J. Atmos. Sci. 37, 515-533: for an angular-momentum-conserving,
    nearly inviscid axisymmetric atmosphere the cell edge grows as the square root of the thermal
    Rossby number R = g H dTheta / (Omega^2 a^2 Theta_0), i.e. phi_H ~ 1/(Omega * a) at fixed
    g, H, dTheta/Theta_0 (small-angle form phi_H ~ (5R/3)^(1/2)). The exponent is the theory's; the
    prefactor is **calibrated so Earth gives the observed 30 degrees** (the theory alone gives ~20),
    and gravity, tropopause height and the equator-pole contrast are held at Earth values
    (engineering assumption, not observed for other planets). Clipped to [10, 60] degrees: faster
    rotators would need more than three cells per hemisphere, slower ones a single cell; the
    three-cell wind formulas are kept and only their boundaries move."""
    ratio = EARTH['rotation_rad_s']*EARTH['radius_m']/(rotation_rad_s*radius_m)
    if abs(ratio-1.) < 1e-9:
        return 30.
    return float(np.clip(30.*ratio, 10., 60.))


def zone_summary(planet, rotation_rad_s, radius_m):
    """Latitudes of tropics, polar circles and the three-cell boundaries for the reported metadata."""
    hadley = hadley_edge_deg(rotation_rad_s, radius_m)
    return dict(tropic_deg=planet['obliquity_deg'], polar_circle_deg=90.-planet['obliquity_deg'],
                hadley_edge_deg=hadley, ferrel_polar_edge_deg=hadley+(90.-hadley)/2.,
                solar_temperature_offset_c=solar_temperature_offset_c(planet['solar_constant_w_m2']))


def mapping_is_identity(planet, rotation_rad_s, radius_m):
    return (planet['obliquity_deg'] == EARTH['obliquity_deg']
            and hadley_edge_deg(rotation_rad_s, radius_m) == 30.)


def equivalent_latitude_for_temperature(latitude_deg, obliquity_deg):
    """Earth latitude whose reference temperature the planet's ``latitude_deg`` receives.

    Piecewise linear, odd in latitude: 0 -> 0, obliquity -> 23.44 (tropic), 90 - obliquity -> 66.56 (polar
    circle), 90 -> 90. The tropics' warm plateau and the polar circles therefore sit where the planet's
    tilt puts them. Annual-mean insolation of a high-obliquity planet is not represented beyond that."""
    latitude = np.asarray(latitude_deg, float)
    if obliquity_deg == EARTH['obliquity_deg']:
        return latitude
    knots = [0., obliquity_deg, 90.-obliquity_deg, 90.]
    return np.sign(latitude)*np.interp(np.abs(latitude), knots, [0., 23.44, 66.56, 90.])


def equivalent_latitude_for_wind(latitude_deg, hadley_deg):
    """Earth latitude whose wind-belt phase the planet's ``latitude_deg`` receives.

    0 -> 0, Hadley edge -> 30, mid-latitude/polar-cell boundary -> 60 (halfway between the Hadley edge
    and the pole, which is 60 for Earth), 90 -> 90; piecewise linear and odd. The three-cell formulas
    cos(3 lat), sin(6 lat) then put their 30/60 degree boundaries on those planet latitudes."""
    latitude = np.asarray(latitude_deg, float)
    if hadley_deg == 30.:
        return latitude
    ferrel = hadley_deg+(90.-hadley_deg)/2.
    return np.sign(latitude)*np.interp(np.abs(latitude), [0., hadley_deg, ferrel, 90.], [0., 30., 60., 90.])


def solar_temperature_offset_c(solar_constant_w_m2):
    """Overall warming (K) of a planet receiving ``solar_constant_w_m2`` instead of Earth's 1361 W/m2.

    No-feedback grey-body scaling T_e ~ S^(1/4) about Earth's effective temperature 255 K (albedo and
    greenhouse held fixed): dT = 255 * ((S/1361)^(1/4) - 1). It ignores ice-albedo and water-vapour
    feedback; a game scenario, not a climate sensitivity estimate."""
    if solar_constant_w_m2 == EARTH['solar_constant_w_m2']:
        return 0.
    return 255.*((solar_constant_w_m2/EARTH['solar_constant_w_m2'])**.25-1.)


def season_scale(obliquity_deg):
    """Seasonal amplitude factor relative to Earth (obliquity / 23.44; exactly 1 at Earth's)."""
    return 1. if obliquity_deg == EARTH['obliquity_deg'] else obliquity_deg/EARTH['obliquity_deg']
