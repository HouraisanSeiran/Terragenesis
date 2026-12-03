"""Meltwater for frozen land: sub-monthly temperature spread and a steady-state glacier flux.

Game scenario, not an observational calibration. ``world_environment.diagnostic_snow_ice``
melts only where the monthly mean temperature is above the melt threshold, so a land cell
whose warmest month is below 0 C stores every snowflake forever and its runoff is exactly
zero (round-20 problem: 24 % of the land of a 600 km window had no runoff, hence no erosion
and no river). Two opt-in additions, both off by default:

1. ``temperature_sigma_c``: day-to-day and within-day temperature spread inside a month. The
   positive degree days of a month with mean T and Gaussian spread sigma are the analytic
   expectation of max(T', 0) over the distribution (Calov and Greve 2005, J. Glaciol. 51,
   173-175, their Eq. 5; the same idea as Braithwaite 1984 and Reeh 1991, who use sigma about
   5 C for ice sheets):
       PDD/day = sigma/sqrt(2 pi) exp(-T^2/(2 sigma^2)) + T/2 erfc(-T/(sqrt(2) sigma)).
   A cell with a monthly mean of -3 C then still melts a little on its warm days.
2. ``glacier_discharge_fraction``: in a land cell that gains ice and snow over a year, the
   equilibrium glacier or ice sheet sends the net accumulation downhill as ice flux, where it
   melts or calves. The cell-local game scheme returns a fraction f of that net annual gain
   as liquid in the same cell (split over the months by the month's share of the annual
   snowfall) and removes it from the stored snow, then ice. The liquid goes to the bucket and
   the river network like any melt; no water is created because the stock decreases by exactly
   the amount handed over. The flux is not transported along a flowline here (P7b owns glacier
   geometry); it is a lumped steady-state closure, not glacier dynamics.

With sigma = 0 and no discharge, ``diagnostic_snow_ice_frozen_melt`` equals
``diagnostic_snow_ice`` exactly.
"""
from __future__ import annotations

import numpy as np
from scipy.special import erfc

from terrain_pipeline.climate_forcing import MONTH_DAYS
from terrain_pipeline.world_environment import diagnostic_snow_ice

VERSION = 'diagnostic-snow-ice-frozen-melt-1'
FROZEN_MELT_KEYS = ('temperature_sigma_c', 'glacier_discharge_fraction')
MAX_SIGMA_C = 10.


def validated_options(options):
    """Return the options dict with both keys present, or None when everything is off."""
    if not isinstance(options, dict) or set(options) - set(FROZEN_MELT_KEYS):
        raise ValueError('frozen_melt accepts ' + ', '.join(FROZEN_MELT_KEYS))
    values = dict(temperature_sigma_c=0., glacier_discharge_fraction=0.)
    values.update(options)
    try:
        values = {key: float(value) for key, value in values.items()}
    except (TypeError, ValueError) as error:
        raise ValueError('numeric frozen_melt options required') from error
    if not all(np.isfinite(value) for value in values.values()):
        raise ValueError('finite frozen_melt options required')
    if not 0. <= values['temperature_sigma_c'] <= MAX_SIGMA_C:
        raise ValueError('temperature_sigma_c must lie in [0, %g]' % MAX_SIGMA_C)
    if not 0. <= values['glacier_discharge_fraction'] <= 1.:
        raise ValueError('glacier_discharge_fraction must lie in [0, 1]')
    if values['temperature_sigma_c'] == 0. and values['glacier_discharge_fraction'] == 0.:
        return None
    return values


def positive_degree_days_per_day(excess_c, sigma_c):
    """Expected max(T', 0) for a Gaussian T' with mean ``excess_c`` and spread ``sigma_c`` (C)."""
    t = np.asarray(excess_c, dtype=np.float64)
    if sigma_c <= 0.:
        return np.maximum(t, 0.)
    s = float(sigma_c)
    return s / np.sqrt(2. * np.pi) * np.exp(-t * t / (2. * s * s)) + 0.5 * t * erfc(-t / (np.sqrt(2.) * s))


def diagnostic_snow_ice_frozen_melt(monthly_temperature_c, monthly_precipitation_mm, *, ocean_mask,
                                    initial_snow_swe_mm=0., initial_ice_swe_mm=0., start_month=1,
                                    parameters=None, temperature_sigma_c=0., discharge_annual_mm=None,
                                    snowfall_annual_mm=None, month_days=None):
    """``diagnostic_snow_ice`` with the two frozen-land options; same inputs, outputs and units.

    ``discharge_annual_mm`` [z, x] is the glacier flux (mm water equivalent per year) to hand over and
    ``snowfall_annual_mm`` [z, x] the year's snowfall that splits it over the months; both are needed
    together. The extra arrays are ``monthly_glacier_discharge_mm`` and the budget entry
    ``glacier_discharge_mm``. The liquid handoff is rain + melt + glacier discharge.
    ``month_days`` (twelve lengths, default the 365-day table) follows a planet's year length; with the default
    table and both options off the result equals ``diagnostic_snow_ice`` exactly.
    """
    temperature = np.asarray(monthly_temperature_c, np.float64)
    precipitation = np.asarray(monthly_precipitation_mm, np.float64)
    ocean = np.asarray(ocean_mask)
    # Parameter checking and defaults come from the unchanged kernel (one-cell probe).
    check = diagnostic_snow_ice(np.zeros((1, 1, 1)), np.zeros((1, 1, 1)), ocean_mask=np.zeros((1, 1), bool),
                                parameters=parameters)
    p = check['metadata']['parameters']
    if (discharge_annual_mm is None) != (snowfall_annual_mm is None):
        raise ValueError('discharge_annual_mm and snowfall_annual_mm are used together')
    if not np.isscalar(temperature_sigma_c) or not np.isfinite(temperature_sigma_c) or temperature_sigma_c < 0.:
        raise ValueError('temperature_sigma_c must be a finite nonnegative scalar')
    if type(start_month) is not int or not 1 <= start_month <= 12:
        raise ValueError('start_month must be an integer in 1..12')
    if temperature.ndim != 3 or not 1 <= temperature.shape[0] <= 12 or precipitation.shape != temperature.shape:
        raise ValueError('finite [1..12,z,x] temperature/nonnegative precipitation and bool ocean_mask required')
    days_table = MONTH_DAYS if month_days is None else np.asarray(month_days, dtype=np.float64)
    if days_table.shape != (12,) or not np.isfinite(days_table).all() or np.any(days_table <= 0.):
        raise ValueError('month_days must be twelve finite positive month lengths')
    shape = ocean.shape
    land = ~ocean

    def stock(value):
        result = np.broadcast_to(np.asarray(value, np.float64), shape).copy()
        if not np.isfinite(result).all() or np.any(result < 0) or np.any(result[ocean] != 0):
            raise ValueError('finite nonnegative SWE required; ocean stocks must be zero')
        return result
    snow = stock(initial_snow_swe_mm)
    ice = stock(initial_ice_swe_mm)
    initial_snow, initial_ice = snow.copy(), ice.copy()
    plan = None
    if discharge_annual_mm is not None:
        plan = (np.broadcast_to(np.asarray(discharge_annual_mm, np.float64), shape),
                np.broadcast_to(np.asarray(snowfall_annual_mm, np.float64), shape))
    names = ('rainfall_mm', 'snowfall_mm', 'snow_swe_mm', 'ice_swe_mm',
        'snow_melt_mm', 'ice_melt_mm', 'meltwater_mm', 'sublimation_mm',
        'snow_sublimation_mm', 'ice_sublimation_mm', 'snow_to_ice_mm',
        'liquid_water_input_to_bucket_mm', 'snow_cover_fraction', 'snow_depth_m',
        'ice_cover_fraction', 'ice_thickness_m', 'initial_storage_mm',
        'final_storage_mm', 'water_residual_mm', 'glacier_discharge_mm')
    arrays = {'monthly_' + name: np.empty(temperature.shape) for name in names}
    for index, t in enumerate(temperature):
        month = (start_month - 1 + index) % 12
        days = float(days_table[month])
        before = snow + ice
        rain_total = np.where(land, precipitation[index], 0.)
        snowfall = np.where(t < p['freezing_threshold_c'], rain_total, 0.)
        rainfall = rain_total - snowfall
        available = snow + snowfall
        degree_days = np.where(land, positive_degree_days_per_day(t - p['min_melt_temperature_c'], temperature_sigma_c) * days, 0.)
        snow_melt = np.minimum(available, p['snow_degree_day_mm_per_day_c'] * degree_days)
        if p['snow_degree_day_mm_per_day_c'] > 0:
            ice_degree_days = np.maximum(degree_days - snow_melt / p['snow_degree_day_mm_per_day_c'], 0.)
        else:
            ice_degree_days = np.where(available > 0, 0., degree_days)
        ice_melt = np.minimum(ice, p['ice_degree_day_mm_per_day_c'] * ice_degree_days)
        snow = available - snow_melt
        ice = ice - ice_melt
        demand = np.where(land, p['sublimation_mm_per_day'] * days, 0.)
        snow_sub = np.minimum(snow, demand)
        snow = snow - snow_sub
        ice_sub = np.minimum(ice, demand - snow_sub)
        ice = ice - ice_sub
        discharge = np.zeros(shape)
        if plan is not None:
            total = plan[1]
            share = np.divide(snowfall, total, out=np.zeros(shape), where=total > 0.)
            wanted = plan[0] * share
            from_snow = np.minimum(snow, wanted)
            snow = snow - from_snow
            from_ice = np.minimum(ice, wanted - from_snow)
            ice = ice - from_ice
            discharge = from_snow + from_ice
        transfer = snow * p['year_end_snow_to_ice_fraction'] if month == 11 else np.zeros(shape)
        snow = snow - transfer
        ice = ice + transfer
        melt = snow_melt + ice_melt
        sub = snow_sub + ice_sub
        liquid = rainfall + melt + discharge
        after = snow + ice
        values = (rainfall, snowfall, snow, ice, snow_melt, ice_melt, melt, sub,
            snow_sub, ice_sub, transfer, liquid,
            np.minimum(snow / p['snow_cover_scale_swe_mm'], 1.),
            snow / p['snow_density_kg_m3'],
            np.minimum(ice / p['ice_cover_scale_swe_mm'], 1.),
            ice / p['ice_density_kg_m3'], before, after,
            before + rain_total - liquid - sub - after, discharge)
        for name, value in zip(names, values):
            arrays['monthly_' + name][index] = value
    arrays['monthly_ice_mask'] = arrays['monthly_ice_swe_mm'] > 0
    final = dict(snow_swe_mm=snow.copy(), ice_swe_mm=ice.copy(),
                 next_month=(start_month - 1 + len(temperature)) % 12 + 1)
    budget = dict(initial_snow_swe_mm=initial_snow, initial_ice_swe_mm=initial_ice,
        final_snow_swe_mm=snow.copy(), final_ice_swe_mm=ice.copy(),
        precipitation_mm=np.where(land, precipitation.sum(axis=0), 0.),
        liquid_water_input_to_bucket_mm=arrays['monthly_liquid_water_input_to_bucket_mm'].sum(axis=0),
        sublimation_mm=arrays['monthly_sublimation_mm'].sum(axis=0),
        snow_to_ice_mm=arrays['monthly_snow_to_ice_mm'].sum(axis=0),
        glacier_discharge_mm=arrays['monthly_glacier_discharge_mm'].sum(axis=0))
    budget['water_residual_mm'] = (initial_snow + initial_ice + budget['precipitation_mm']
        - budget['liquid_water_input_to_bucket_mm'] - budget['sublimation_mm'] - snow - ice)
    metadata = dict(check['metadata'], algorithm=VERSION, start_month=start_month, month_count=len(temperature),
        frozen_melt=dict(temperature_sigma_c=float(temperature_sigma_c), glacier_discharge=plan is not None,
            degree_days='Calov and Greve (2005) analytic positive degree days for Gaussian sub-monthly spread',
            glacier_flux='lumped steady-state closure: net annual snow/ice gain handed over as liquid, no flowline',
            calibration='none; game scenario, not an observational calibration'))
    return dict(arrays=arrays, state=final, annual_budget=budget, metadata=metadata)


def annual_discharge_plan(temperature, precipitation, ocean, snow_config, options, month_days=None):
    """Glacier flux plan of one 12-month year: ``dict(discharge_annual_mm, snowfall_annual_mm)``.

    A first pass with the same melt but no discharge gives each cell's net annual gain of snow and ice;
    a fraction ``glacier_discharge_fraction`` of the positive part is the flux to hand over.
    """
    parameters = snow_config['parameters']
    initial_snow = np.where(ocean, 0., snow_config['initial_snow_swe_mm'])
    initial_ice = np.where(ocean, 0., snow_config['initial_ice_swe_mm'])
    snow, ice, next_month = initial_snow, initial_ice, 1
    for month in range(12):
        result = diagnostic_snow_ice_frozen_melt(temperature[month:month + 1], precipitation[month:month + 1],
            ocean_mask=ocean, initial_snow_swe_mm=snow, initial_ice_swe_mm=ice, start_month=next_month,
            parameters=parameters, temperature_sigma_c=options['temperature_sigma_c'], month_days=month_days)
        snow, ice, next_month = result['state']['snow_swe_mm'], result['state']['ice_swe_mm'], result['state']['next_month']
    gain = np.maximum((snow + ice) - (initial_snow + initial_ice), 0.)
    freezing = float(parameters['freezing_threshold_c'])
    snowfall = np.zeros(ocean.shape)
    for month in range(12):
        snowfall += np.where((temperature[month] < freezing) & ~ocean, precipitation[month], 0.)
    return dict(discharge_annual_mm=options['glacier_discharge_fraction'] * gain, snowfall_annual_mm=snowfall)
