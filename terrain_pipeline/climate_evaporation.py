"""One evaporation scheme for the game climate: land PET and open-water evaporation.

Game scenario, not an observational calibration. The scheme replaces the
temperature-only Thornthwaite potential evapotranspiration (which under-predicts
where the air is dry, windy and sunny) by the FAO-56 Penman-Monteith reference
evapotranspiration for land, and by the Penman open-water equation for lakes
and river surfaces. Both use the same radiation, humidity and wind inputs, so a
lake and the land beside it differ only by albedo, surface resistance and heat
storage.

Sources
-------
- Allen, R.G., Pereira, L.S., Raes, D., Smith, M. (1998) *Crop evapotranspiration -
  Guidelines for computing crop water requirements*, FAO Irrigation and Drainage
  Paper 56 (FAO-56). Equation numbers below refer to it: Eq. 6/50 Penman-Monteith,
  Eq. 7 pressure, Eq. 8 psychrometric constant, Eq. 11/13 vapour pressure and its
  slope, Eq. 35-40 radiation terms, Eq. 43 monthly soil heat flux, Eq. 47 wind
  profile, "missing data" rule u2 = 2 m/s.
- Penman, H.L. (1948) Natural evaporation from open water, bare soil and grass,
  Proc. R. Soc. A 193, 120-145; wind function in the metric form
  f(u2) = 2.6 (1 + 0.536 u2) mm/day/kPa used for open water in Shuttleworth (1993),
  Handbook of Hydrology, Ch. 4 (6.43 (1 + 0.536 u2) / lambda with lambda = 2.45
  MJ/kg).
- Thornthwaite (1948) is kept in ``climate_classification._thornthwaite_pet`` as the
  default scheme; this module never touches it.
- UNEP/Middleton & Thomas (1997) World Atlas of Desertification: the aridity index
  P/PET with Penman-type PET (<0.05 hyper-arid, <0.2 arid, <0.5 semi-arid), which is
  the reason the game's P/PET rules (0.2 and 0.5) suit this PET.

Engineering assumptions (the game climate has no measured value of these inputs):

- Daily mean top-of-atmosphere insolation comes from
  ``atmosphere_climate.daily_mean_insolation_w_m2`` (read only) at the given
  latitude; the Earth-orbit eccentricity factor of FAO-56 Eq. 23 is omitted (<= 3%).
- Sunshine fraction n/N and relative humidity are linear in a wetness ratio
  w = min(1, P_day / E_rad), the month's rain over the energy-limited evaporation
  E_rad = D/(D+g) 0.408 * 0.35 Ra that its insolation could drive (w = 0: n/N 0.8,
  RH 0.30; w = 1: n/N 0.4, RH 0.80). A dry month is clear and dry, a month whose rain
  covers the radiative demand is cloudy and humid, whatever the temperature. Angstrom
  a = 0.25, b = 0.50 (FAO-56 Eq. 35 defaults). Actual vapour pressure ea = RH * es(Tmean). There is no Tmax/Tmin: es and the long-wave term use
  the monthly mean temperature (a 1-3 % underestimate of both).
- The monthly mean 10 m wind from the climate is an ocean-like free flow (about 5 m/s in
  the three-cell scenario); over land it is scaled by ``land_wind_factor`` = 0.6 (surface
  roughness: global-mean land wind is roughly 0.5-0.7 of the ocean's), converted to 2 m with
  FAO-56 Eq. 47 and combined with the FAO-56 default of 2 m/s as sqrt(u2^2 + 2^2), so calm
  months keep a gust-level aerodynamic term. Lakes and rivers inside land cells use the same
  wind.
- Soil heat flux G is FAO-56 Eq. 43 on land and zero for water. A deep lake stores
  heat and shifts its evaporation season by months; that is not modelled.
- Frozen surfaces (monthly mean air temperature <= 0 C) evaporate nothing here;
  sublimation is owned by the snow/ice ledger.
"""
from __future__ import annotations

import numpy as np

VERSION = 'game-evaporation-fao56-penman-1'
METHOD_THORNTHWAITE = 'thornthwaite'
METHOD_PENMAN_MONTEITH = 'penman-monteith-fao56'
METHODS = (METHOD_THORNTHWAITE, METHOD_PENMAN_MONTEITH)

MONTH_DAYS = np.array([31, 28, 31, 30, 31, 30, 31, 31, 30, 31, 30, 31], dtype=np.float64)
STEFAN_BOLTZMANN_MJ_K4_M2_DAY = 4.903e-9      # FAO-56 Eq. 39
KELVIN = 273.16
W_M2_TO_MJ_M2_DAY = 0.0864

PARAMETER_DEFAULTS = dict(
    land_albedo=0.23,                      # FAO-56 Eq. 38, reference grass
    water_albedo=0.08,                     # open fresh water, engineering value
    angstrom_a=0.25, angstrom_b=0.50,      # FAO-56 Eq. 35 defaults
    sunshine_fraction_dry=0.80,            # n/N of a month with no rain
    sunshine_fraction_wet=0.40,            # n/N of a month whose rain covers the radiative demand
    relative_humidity_dry=0.30,
    relative_humidity_wet=0.80,
    net_radiation_fraction=0.35,           # Rn/Ra scale of the wetness ratio (FAO-56 examples: 0.32-0.38)
    land_wind_factor=0.6,                  # land/ocean surface wind ratio: the climate wind is an ocean-like 10 m flow
    minimum_wind_2m_m_s=2.0,               # FAO-56 "missing data" default
    wind_10m_to_2m=0.748,                  # FAO-56 Eq. 47 at z = 10 m
    water_wind_function_a=2.6,             # Penman wind function, mm/day/kPa
    water_wind_function_b=0.536,
)


def parameters(overrides=None):
    """Validated parameter set; unknown or non-finite values are rejected."""
    values = dict(PARAMETER_DEFAULTS)
    if overrides:
        if not isinstance(overrides, dict) or set(overrides) - set(values):
            raise ValueError('Unknown PET parameter; allowed: ' + str(sorted(values)))
        values.update(overrides)
    try:
        values = {key: float(value) for key, value in values.items()}
    except (TypeError, ValueError) as error:
        raise ValueError('numeric PET parameters required') from error
    if not all(np.isfinite(value) for value in values.values()):
        raise ValueError('finite PET parameters required')
    for key in ('land_albedo', 'water_albedo', 'sunshine_fraction_dry', 'sunshine_fraction_wet',
                'relative_humidity_dry', 'relative_humidity_wet'):
        if not 0. <= values[key] <= 1.:
            raise ValueError(key + ' must lie in [0, 1]')
    if not 0. < values['land_wind_factor'] <= 1.:
        raise ValueError('land_wind_factor must lie in (0, 1]')
    for key in ('angstrom_a', 'angstrom_b', 'minimum_wind_2m_m_s', 'wind_10m_to_2m',
                'water_wind_function_a', 'water_wind_function_b'):
        if values[key] < 0.:
            raise ValueError(key + ' must be nonnegative')
    if not 0. < values['net_radiation_fraction'] <= 1.:
        raise ValueError('net_radiation_fraction must lie in (0, 1]')
    if values['angstrom_a'] + values['angstrom_b'] > 1.:
        raise ValueError('angstrom_a + angstrom_b must not exceed one')
    return values


# --- FAO-56 building blocks (scalars or arrays) -------------------------------------------------

def saturation_vapour_pressure_kpa(temperature_c):
    """FAO-56 Eq. 11: e0(T) = 0.6108 exp(17.27 T / (T + 237.3)), kPa."""
    t = np.asarray(temperature_c, dtype=np.float64)
    return 0.6108 * np.exp(17.27 * t / (t + 237.3))


def saturation_slope_kpa_per_c(temperature_c):
    """FAO-56 Eq. 13: Delta = 4098 e0(T) / (T + 237.3)^2, kPa per degree C."""
    t = np.asarray(temperature_c, dtype=np.float64)
    return 4098. * saturation_vapour_pressure_kpa(t) / (t + 237.3) ** 2


def atmospheric_pressure_kpa(elevation_m):
    """FAO-56 Eq. 7: P = 101.3 ((293 - 0.0065 z) / 293)^5.26, kPa."""
    z = np.asarray(elevation_m, dtype=np.float64)
    return 101.3 * ((293. - 0.0065 * z) / 293.) ** 5.26


def psychrometric_constant_kpa_per_c(pressure_kpa):
    """FAO-56 Eq. 8 with cp = 1.013e-3 MJ/kg/C, eps = 0.622, lambda = 2.45 MJ/kg: 0.665e-3 P."""
    return 0.665e-3 * np.asarray(pressure_kpa, dtype=np.float64)


def penman_monteith_et0_mm_day(net_radiation_minus_g_mj, temperature_c, wind_2m_m_s, es_kpa, ea_kpa, pressure_kpa):
    """FAO-56 Eq. 6/50 reference evapotranspiration (grass, rs = 70 s/m, ra = 208/u2), mm per day.

    ET0 = [0.408 D (Rn - G) + g 900/(T + 273) u2 (es - ea)] / [D + g (1 + 0.34 u2)]
    """
    t = np.asarray(temperature_c, dtype=np.float64)
    gamma = psychrometric_constant_kpa_per_c(pressure_kpa)
    delta = saturation_slope_kpa_per_c(t)
    u2 = np.asarray(wind_2m_m_s, dtype=np.float64)
    numerator = (0.408 * delta * net_radiation_minus_g_mj
                 + gamma * 900. / (t + 273.) * u2 * (np.asarray(es_kpa) - np.asarray(ea_kpa)))
    return numerator / (delta + gamma * (1. + 0.34 * u2))


def penman_open_water_mm_day(net_radiation_minus_g_mj, temperature_c, wind_2m_m_s, es_kpa, ea_kpa, pressure_kpa,
                             wind_a=2.6, wind_b=0.536):
    """Penman (1948) open-water evaporation, mm per day.

    E = [0.408 D (Rn - G) + g f(u2) (es - ea)] / (D + g), f(u2) = a (1 + b u2) mm/day/kPa.
    Zero surface resistance, so the denominator has no (1 + 0.34 u2) term.
    """
    t = np.asarray(temperature_c, dtype=np.float64)
    gamma = psychrometric_constant_kpa_per_c(pressure_kpa)
    delta = saturation_slope_kpa_per_c(t)
    u2 = np.asarray(wind_2m_m_s, dtype=np.float64)
    numerator = (0.408 * delta * net_radiation_minus_g_mj
                 + gamma * wind_a * (1. + wind_b * u2) * (np.asarray(es_kpa) - np.asarray(ea_kpa)))
    return numerator / (delta + gamma)


def net_radiation_mj_m2_day(extraterrestrial_mj, sunshine_fraction, temperature_c, ea_kpa, elevation_m, albedo, p=None):
    """FAO-56 Eq. 35-40 net radiation from Ra, n/N, Tmean (K^4 of the mean), ea and altitude."""
    p = PARAMETER_DEFAULTS if p is None else p
    ra = np.asarray(extraterrestrial_mj, dtype=np.float64)
    rs = (p['angstrom_a'] + p['angstrom_b'] * sunshine_fraction) * ra               # Eq. 35
    rso = (0.75 + 2.e-5 * np.asarray(elevation_m, dtype=np.float64)) * ra            # Eq. 37
    ratio = np.divide(rs, rso, out=np.ones_like(rs), where=rso > 0.)
    ratio = np.clip(ratio, 0.3, 1.0)
    longwave = (STEFAN_BOLTZMANN_MJ_K4_M2_DAY * (np.asarray(temperature_c, dtype=np.float64) + KELVIN) ** 4
                * (0.34 - 0.14 * np.sqrt(np.maximum(ea_kpa, 0.))) * (1.35 * ratio - 0.35))   # Eq. 39
    return (1. - albedo) * rs - longwave                                              # Eq. 38, 40


def soil_heat_flux_mj_m2_day(monthly_temperature_c):
    """FAO-56 Eq. 43 on a cyclic year: G_i = 0.07 (T_{i+1} - T_{i-1}), [12, ...] input."""
    t = np.asarray(monthly_temperature_c, dtype=np.float64)
    return 0.07 * (np.roll(t, -1, axis=0) - np.roll(t, 1, axis=0))


# --- The game scheme ----------------------------------------------------------------------------

def monthly_evaporation(monthly_temperature_c, monthly_precipitation_mm, monthly_wind_x_m_s, monthly_wind_z_m_s,
                        elevation_m, latitude_deg, *, parameters_override=None, insolation_w_m2=None,
                        month_days=None, planet=None):
    """Monthly land PET and open-water evaporation on one grid, mm per month.

    ``monthly_*`` are [12, z, x]; ``elevation_m`` and ``latitude_deg`` are [z, x]. The latitude is
    read as given (an equator-pole latitude field or a bent climate latitude field alike).
    ``insolation_w_m2`` [12, z, x] overrides the default daily-mean TOA insolation lookup.
    ``month_days`` (twelve lengths, default the 365-day table) and ``planet`` (a resolved ``planet`` config with
    ``solar_constant_w_m2``, ``obliquity_deg`` and ``year_days``; default Earth) tie the month lengths and the
    insolation to the planetary parameters; both absent keeps the historical outputs bit for bit.
    Returns ``dict(potential_et_mm, open_water_evaporation_mm, metadata)``; both arrays are
    [12, z, x] float64, zero where the monthly mean temperature is <= 0 C. Callers zero the sea.
    Game scenario, not an observational calibration.
    """
    p = parameters(parameters_override)
    temperature = np.asarray(monthly_temperature_c, dtype=np.float64)
    rain = np.asarray(monthly_precipitation_mm, dtype=np.float64)
    if temperature.ndim != 3 or temperature.shape[0] != 12 or rain.shape != temperature.shape:
        raise ValueError('matching [12,z,x] temperature and precipitation required')
    spatial = temperature.shape[1:]
    wind_x = np.asarray(monthly_wind_x_m_s, dtype=np.float64)
    wind_z = np.asarray(monthly_wind_z_m_s, dtype=np.float64)
    elevation = np.maximum(np.asarray(elevation_m, dtype=np.float64), 0.)
    latitude = np.asarray(latitude_deg, dtype=np.float64)
    if wind_x.shape != temperature.shape or wind_z.shape != temperature.shape or elevation.shape != spatial or latitude.shape != spatial:
        raise ValueError('wind [12,z,x], elevation [z,x] and latitude [z,x] must match the temperature grid')
    if not (np.isfinite(temperature).all() and np.isfinite(rain).all() and np.isfinite(wind_x).all()
            and np.isfinite(wind_z).all() and np.isfinite(elevation).all() and np.isfinite(latitude).all()) or np.any(rain < 0.):
        raise ValueError('finite temperature/wind/elevation/latitude and nonnegative precipitation required')
    if insolation_w_m2 is None:
        from terrain_pipeline.atmosphere_climate import daily_mean_insolation_w_m2
        insolation_w_m2 = (daily_mean_insolation_w_m2(latitude) if planet is None else daily_mean_insolation_w_m2(
            latitude, solar_constant_w_m2=planet['solar_constant_w_m2'], obliquity_deg=planet['obliquity_deg'],
            year_days=planet['year_days']))
    month_days = MONTH_DAYS if month_days is None else np.asarray(month_days, dtype=np.float64)
    if month_days.shape != (12,) or not np.isfinite(month_days).all() or np.any(month_days <= 0.):
        raise ValueError('month_days must be twelve finite positive month lengths')
    ra_all = np.asarray(insolation_w_m2, dtype=np.float64) * W_M2_TO_MJ_M2_DAY
    if ra_all.shape != temperature.shape:
        raise ValueError('insolation must be [12,z,x]')
    heat_flux = soil_heat_flux_mj_m2_day(temperature)
    pressure = atmospheric_pressure_kpa(elevation)
    land_pet = np.zeros(temperature.shape)
    water_e = np.zeros(temperature.shape)
    for month in range(12):
        t = temperature[month]
        days = month_days[month]
        # Wetness ratio: rain against the energy-limited evaporation the month's insolation could drive.
        # Rain that covers the demand makes a cloudy, humid month; no rain makes a clear, dry one.
        gamma = psychrometric_constant_kpa_per_c(pressure)
        radiative_demand = (saturation_slope_kpa_per_c(t) / (saturation_slope_kpa_per_c(t) + gamma)
                            * 0.408 * p['net_radiation_fraction'] * ra_all[month])
        wetness = np.minimum(np.divide(rain[month] / days, radiative_demand, out=np.where(rain[month] > 0., 1., 0.),
                                       where=radiative_demand > 1.e-9), 1.)
        sun = p['sunshine_fraction_dry'] + (p['sunshine_fraction_wet'] - p['sunshine_fraction_dry']) * wetness
        humidity = p['relative_humidity_dry'] + (p['relative_humidity_wet'] - p['relative_humidity_dry']) * wetness
        es = saturation_vapour_pressure_kpa(t)
        ea = humidity * es
        u2 = np.hypot(p['wind_10m_to_2m'] * p['land_wind_factor'] * np.hypot(wind_x[month], wind_z[month]),
                      p['minimum_wind_2m_m_s'])
        rn_land = net_radiation_mj_m2_day(ra_all[month], sun, t, ea, elevation, p['land_albedo'], p)
        rn_water = net_radiation_mj_m2_day(ra_all[month], sun, t, ea, elevation, p['water_albedo'], p)
        et0 = penman_monteith_et0_mm_day(rn_land - heat_flux[month], t, u2, es, ea, pressure)
        e_water = penman_open_water_mm_day(rn_water, t, u2, es, ea, pressure, p['water_wind_function_a'],
                                           p['water_wind_function_b'])
        thawed = t > 0.
        land_pet[month] = np.where(thawed, np.maximum(et0, 0.), 0.) * days
        water_e[month] = np.where(thawed, np.maximum(e_water, 0.), 0.) * days
    metadata = dict(version=VERSION, method=METHOD_PENMAN_MONTEITH, parameters=p,
        land='FAO-56 Penman-Monteith reference grass ET0 (Allen et al. 1998, Eq. 50), G by Eq. 43',
        open_water='Penman (1948) open-water equation, wind function 2.6 (1 + 0.536 u2), albedo water_albedo, G = 0',
        inputs='monthly mean T, P (via the wetness ratio: cloud and humidity proxy), 10 m wind, elevation, latitude and TOA insolation',
        frozen_rule='zero where the monthly mean air temperature <= 0 C; sublimation belongs to the snow ledger',
        calibration='none; game scenario, not an observational calibration')
    return dict(potential_et_mm=land_pet, open_water_evaporation_mm=water_e, metadata=metadata)


def surface_water_evaporation_m3(open_water_evaporation_mm, surface_area_m2):
    """Water lost from a free surface in a month, m3: depth [mm] x wetted surface area [m2] / 1000.

    A lake uses its wet area; a river reach uses width x length. Both read the same
    ``open_water_evaporation_mm`` of the cell, so lakes, reaches and the land beside them share one
    scheme. Seepage along the reach is a separate loss and is not computed here.
    """
    depth = np.asarray(open_water_evaporation_mm, dtype=np.float64)
    area = np.asarray(surface_area_m2, dtype=np.float64)
    if np.any(depth < 0.) or np.any(area < 0.) or not (np.isfinite(depth).all() and np.isfinite(area).all()):
        raise ValueError('finite nonnegative depth and area required')
    return depth * area / 1000.
