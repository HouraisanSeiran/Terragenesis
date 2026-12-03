"""Explicit source-bound regional ocean/atmosphere preparation and read-only query.

The product is an idealized equilibrium monthly forcing scenario. It never owns
the native world's water/heat stocks. A saved parent is queried for subwindows;
independent windows do not invent their own external climate context.
"""
from __future__ import annotations

from copy import deepcopy
import hashlib
import json
import math
import shutil
import tempfile
from pathlib import Path
import time
import uuid

import numpy as np
from scipy.ndimage import gaussian_filter, label, map_coordinates

from terrain_pipeline.common_infra import array_sha256, identity

VERSION = 'regional-coupled-climate-5'
DIAGNOSTIC_VERSION = 'game-diagnostic-world-climate-1'
SNOW_DIAGNOSTIC_VERSION = 'game-diagnostic-snow-ice-world-climate-1'
# Explicit geometry/partition scenarios (absent keys keep every identity above unchanged).
PARTITIONED_DIAGNOSTIC_VERSION = 'game-diagnostic-partitioned-world-climate-1'
PARTITIONED_SNOW_DIAGNOSTIC_VERSION = 'game-diagnostic-partitioned-snow-ice-world-climate-1'
GEOMETRIES = ('flat-plane', 'planet')
PARTITION_DEFAULTS = dict(tolerance=1e-10, max_sweeps=500)   # max_tile_macro_cells defaults to max_macro_cells
GAME_LAND_RECYCLING_FRACTION = 0.75
GAME_EVAPORATION_GUSTINESS_M_S = 8.
GAME_BACKGROUND_RAIN_RATE_S_INV = 5.e-7
# 2026-12-02 game track: the sweep moisture solver makes a planet year take ~1 min, so the
# land-recycling fixed point and the linear solve are converged tightly instead of loosely.
GAME_LAND_RECYCLING_TOLERANCE = 1.e-6
GAME_SWEEP_TOLERANCE = 1.e-12
# K4 exterior water of the open faces. 'constant' keeps the single exterior_water_kg_m2 column.
# 'pressure-belts' uses RH * qsat(T_month, edge cell) * exterior_column_scale_kg_m2 per edge cell.
# Scale 2760 kg/m2 = 1.2 kg/m3 (near-surface air density) x 2300 m (water-vapour scale height).
EXTERIOR_WATER_MODES = ('constant', 'pressure-belts')
EXTERIOR_COLUMN_SCALE_KG_M2 = 1.2 * 2300.
DIAGNOSTIC_DEFAULTS = dict(exterior_water_kg_m2=0., open_faces=[],
    background_rain_rate_s_inv=1.e-5, lift_scale_m=800., temperature_offset_c=0.,
    land_season_amplitude_c=8., lapse_rate_c_per_m=.0065, wind_season_amplitude_m_s=1.5,
    exterior_water_mode='constant', exterior_column_scale_kg_m2=EXTERIOR_COLUMN_SCALE_KG_M2)
SCHEMA = 'terragenesis-regional-climate-v1'
REFERENCE_FILE = Path(__file__).with_name('world_climate_reference.json')
MONTH_DAYS = np.array([31,28,31,30,31,30,31,31,30,31,30,31])
DEFAULTS = dict(reference_latitude_deg=35., reference_longitude_deg=0.,
    center_xz_m=[0.,0.], radius_m=6371000., rotation_rad_s=7.292e-5,
    macro_spacing_m=10000., max_macro_cells=65536, max_world_cells=1000000,
    max_outer_cycles=36, temperature_tolerance_c=.05, wind_tolerance_m_s=.05,
    precipitation_relative_tolerance=.01, precipitation_floor_mm=1.,
    background_wind_m_s=5., background_relative_humidity=.75,
    reference_air_offset_c=-1., ocean={}, atmosphere={})


#: Game-track diagnostic wind options (default 0 = absent, historical identities unchanged):
#: ``meridional_wind_m_s`` adds the three-cell surface meridional branch to the background wind;
#: ``evaporation_gustiness_m_s`` is the bulk-formula gustiness, effective speed sqrt(u^2 + g^2).
GAME_WIND_OPTIONS = ('meridional_wind_m_s', 'evaporation_gustiness_m_s',
                     'seasonal_coastal_transport_max_m_s', 'seasonal_wind_belt_shift_deg')


def game_configuration(config=None):
    """Current game-map scenario; historical diagnostic defaults stay explicit.

    A 20 kg/m2 exterior column feeds inflow faces. A 1e-6/s background
    condensation rate allows wind to carry moisture inland before it rains.
    A 4000 m lift scale and 4e-6/s max orographic condensation rate prevent
    fine-grid local windows from exploding on steep slopes while keeping exact
    moisture balance. A 0.6 land recycling fraction re-evaporates part of the
    rain that fell on land, so continental interiors far from any coast are not
    left with only the decaying ocean moisture (2026-11-17: on a 20000 x 12000
    km world 78% of land got < 10 mm/yr without it). These are declared game
    parameters, not an observed climatology.

    2026-11-18 dryness tuning (40000 x 20000 km planet, area-weighted): the
    monthly-mean three-cell wind is ~0 at 30 deg and at the poles, so bulk
    ocean evaporation was 423 mm/yr (Earth ~1200) and land got 196 mm/yr with
    58% arid. An 8 m/s evaporation gustiness, a 5e-7/s background rain rate
    (~23-day residence, moisture reaches continental interiors) and a 0.75
    recycling fraction give ocean evaporation ~1120 mm/yr, land ~710 mm/yr and
    ~32% arid (the rest of the arid land is the subtropical interior).

    The planet profile also migrates the subtropical wind belts each season
    and calculates lift on the scale of mountain belts rather than single
    cells. It uses the existing bounded condensation fraction without an
    additional per-edge rate cap.
    """
    cfg = dict(atmosphere_backend='game-diagnostic', macro_spacing_m=40000.,
               reference_latitude_deg=0., center_xz_m=[0., 0.],
               diagnostic=dict(exterior_water_kg_m2=20.,
                   open_faces=['west', 'east', 'north', 'south'],
                   background_rain_rate_s_inv=GAME_BACKGROUND_RAIN_RATE_S_INV,
                   lift_scale_m=4000.,
                   max_orographic_rate_s_inv=4.e-6,
                   season_latitude_weighting='sine-latitude',
                   land_recycling_fraction=GAME_LAND_RECYCLING_FRACTION,
                   land_recycling_tolerance=GAME_LAND_RECYCLING_TOLERANCE,
                   evaporation_gustiness_m_s=GAME_EVAPORATION_GUSTINESS_M_S))
    if (config or {}).get('geometry') == 'planet':
        cfg['diagnostic'].update(seasonal_wind_belt_shift_deg=8.,
                                 seasonal_coastal_transport_max_m_s=1.,
                                 orographic_smoothing_m=80_000.,
                                 max_orographic_rate_s_inv=None)
    for name, value in (config or {}).items():
        if name == 'diagnostic':
            cfg[name].update(deepcopy(value))
        else:
            cfg[name] = deepcopy(value)
    if cfg.get('geometry') == 'planet':
        cfg['diagnostic']['open_faces'] = [face for face in cfg['diagnostic']['open_faces']
                                          if face not in ('west', 'east')]
    if 'geometry' in cfg or 'partition' in cfg:
        # Partitioned game climates use the whole-domain sweep solver unless the caller names one.
        partition = dict(cfg.get('partition') or {})
        partition.setdefault('solver', 'sweep')
        if partition['solver'] == 'sweep':
            partition.setdefault('tolerance', GAME_SWEEP_TOLERANCE)
        cfg['partition'] = partition
    return cfg


def _config(config):
    cfg = deepcopy(DEFAULTS)
    unknown = set(config or {}) - set(cfg) - {'atmosphere_backend', 'layered_atmosphere', 'diagnostic', 'snow_ice', 'ocean_spacing_m', 'atmosphere_spacing_m', 'geometry', 'partition', 'planet', 'latitude_field'}
    if unknown:
        raise ValueError('Unknown regional climate configuration: '+str(sorted(unknown)))
    cfg.update(deepcopy(config or {}))
    backend = cfg.get('atmosphere_backend', 'column')
    grids = ('ocean_spacing_m', 'atmosphere_spacing_m')
    if any(key in cfg for key in grids):
        if not all(key in cfg for key in grids) or backend != 'layered':
            raise ValueError('ocean_spacing_m and atmosphere_spacing_m require the layered backend and must be supplied together')
        for key in grids:
            if not np.isscalar(cfg[key]) or not np.isfinite(cfg[key]) or cfg[key] <= 0:
                raise ValueError(key+' must be finite positive')
            cfg[key] = float(cfg[key])
    if backend not in ('column', 'layered', 'game-diagnostic'):
        raise ValueError('atmosphere_backend must be column, layered or game-diagnostic')
    if backend != 'game-diagnostic' and 'diagnostic' in cfg:
        raise ValueError('diagnostic configuration requires game-diagnostic backend')
    if 'snow_ice' in cfg:
        if backend != 'game-diagnostic' or not isinstance(cfg['snow_ice'], dict):
            raise ValueError('snow_ice dict requires game-diagnostic backend')
        snow = dict(enabled=False, parameters={}, initial_snow_swe_mm=0., initial_ice_swe_mm=0.)
        if set(cfg['snow_ice']) - set(snow) - {'frozen_melt'}:
            raise ValueError('Unknown snow_ice configuration')
        snow.update(deepcopy(cfg['snow_ice']))
        if type(snow['enabled']) is not bool or not isinstance(snow['parameters'], dict):
            raise ValueError('snow_ice requires boolean enabled and parameter dict')
        # K7: optional meltwater for frozen land; an all-off block is dropped so identities stay unchanged.
        if 'frozen_melt' in snow:
            from terrain_pipeline.climate_snow_melt import validated_options as frozen_melt_options
            frozen_melt = frozen_melt_options(snow.pop('frozen_melt'))
            if frozen_melt is not None:
                snow['frozen_melt'] = frozen_melt
        for key in ('initial_snow_swe_mm','initial_ice_swe_mm'):
            if not np.isscalar(snow[key]) or not np.isfinite(snow[key]) or snow[key] < 0:
                raise ValueError('Finite nonnegative scalar snow/ice initial stock required')
            snow[key] = float(snow[key])
        from terrain_pipeline.world_environment import diagnostic_snow_ice
        checked = diagnostic_snow_ice(np.zeros((1,1,1)), np.zeros((1,1,1)),
            ocean_mask=np.zeros((1,1),bool), parameters=snow['parameters'])
        snow['parameters'] = checked['metadata']['parameters']
        cfg['snow_ice'] = snow
    if backend == 'game-diagnostic':
        if cfg.get('layered_atmosphere') or cfg['atmosphere'] or cfg['ocean']:
            raise ValueError('game-diagnostic does not consume column/layered/ocean solver parameters')
        options = deepcopy(DIAGNOSTIC_DEFAULTS)
        if set(cfg.get('diagnostic', {})) - set(options) - {'season_latitude_weighting', 'max_orographic_rate_s_inv',
                                                             'land_recycling_fraction', 'land_recycling_tolerance',
                                                             'growing_season_biomes', 'pet_method', 'pet_parameters',
                                                             'orographic_smoothing_m'} - set(GAME_WIND_OPTIONS):
            raise ValueError('Unknown diagnostic configuration')
        options.update(cfg.get('diagnostic', {}))
        # K4: both keys leave the options here and re-enter only in 'pressure-belts' mode, so the
        # default 'constant' configuration (and its identity) is exactly the historical one.
        exterior_mode = options.pop('exterior_water_mode')
        exterior_scale = options.pop('exterior_column_scale_kg_m2')
        if exterior_mode not in EXTERIOR_WATER_MODES:
            raise ValueError('exterior_water_mode must be one of '+str(EXTERIOR_WATER_MODES))
        if not np.isscalar(exterior_scale) or not np.isfinite(exterior_scale) or float(exterior_scale) <= 0.:
            raise ValueError('exterior_column_scale_kg_m2 must be a finite positive scalar')
        # K6: one evaporation scheme. Absent or 'thornthwaite' keeps the historical config and identity.
        from terrain_pipeline.climate_evaporation import METHODS as PET_METHODS, METHOD_THORNTHWAITE, parameters as pet_parameters
        pet_method = options.pop('pet_method', METHOD_THORNTHWAITE)
        pet_overrides = options.pop('pet_parameters', None)
        if pet_method not in PET_METHODS:
            raise ValueError('pet_method must be one of '+str(PET_METHODS))
        if pet_overrides is not None and pet_method == METHOD_THORNTHWAITE:
            raise ValueError('pet_parameters require a non-default pet_method')
        if pet_overrides is not None:
            pet_parameters(pet_overrides)
        season_weighting = options.pop('season_latitude_weighting', 'legacy-sign')
        if season_weighting not in ('legacy-sign', 'sine-latitude'):
            raise ValueError('season_latitude_weighting must be legacy-sign or sine-latitude')
        max_oro_rate = options.pop('max_orographic_rate_s_inv', None)
        growing_season = options.pop('growing_season_biomes', False)
        if type(growing_season) is not bool:
            raise ValueError('growing_season_biomes must be a boolean')
        recycling = options.pop('land_recycling_fraction', None)
        recycling_tolerance = options.pop('land_recycling_tolerance', None)
        if recycling_tolerance is not None:
            if not np.isscalar(recycling_tolerance) or not np.isfinite(recycling_tolerance) or float(recycling_tolerance) <= 0.:
                raise ValueError('land_recycling_tolerance must be a finite positive scalar')
            options['land_recycling_tolerance'] = float(recycling_tolerance)
        if recycling is not None:
            from terrain_pipeline.atmosphere_climate import MAX_LAND_RECYCLING_FRACTION
            if not np.isscalar(recycling) or not np.isfinite(recycling) or not 0. <= float(recycling) < MAX_LAND_RECYCLING_FRACTION:
                raise ValueError('land_recycling_fraction must be a finite scalar in [0, %g)' % MAX_LAND_RECYCLING_FRACTION)
        if max_oro_rate is not None:
            if not np.isscalar(max_oro_rate) or not np.isfinite(max_oro_rate) or float(max_oro_rate) < 0.:
                raise ValueError('Finite nonnegative diagnostic scalar required: max_orographic_rate_s_inv')
            options['max_orographic_rate_s_inv'] = float(max_oro_rate)
        # Only a positive fraction enters the configuration (and so the identity).
        if recycling is not None and float(recycling) > 0.:
            options['land_recycling_fraction'] = float(recycling)
        # Optional game forcing scales only enter the identity if enabled.
        for name in (*GAME_WIND_OPTIONS, 'orographic_smoothing_m'):
            value = options.pop(name, None)
            if value is None:
                continue
            if not np.isscalar(value) or not np.isfinite(value) or float(value) < 0.:
                raise ValueError('Finite nonnegative diagnostic scalar required: '+name)
            if float(value) > 0.:
                options[name] = float(value)
        if options.get('seasonal_wind_belt_shift_deg', 0.) > 15.:
            raise ValueError('seasonal_wind_belt_shift_deg must be at most 15 degrees')
        # Do not add a default key to historical config/binding/metadata identities.
        if season_weighting == 'sine-latitude':
            options['season_latitude_weighting'] = season_weighting
        for key, value in options.items():
            if key not in ('open_faces', 'season_latitude_weighting', 'max_orographic_rate_s_inv', 'land_recycling_fraction') + GAME_WIND_OPTIONS and (not np.isscalar(value) or not np.isfinite(value)):
                raise ValueError('Finite diagnostic scalar required: '+key)
        if options['exterior_water_kg_m2'] < 0 or options['background_rain_rate_s_inv'] <= 0 or options['lift_scale_m'] <= 0 or options['lapse_rate_c_per_m'] < 0:
            raise ValueError('Invalid diagnostic water/lift/lapse parameters')
        if not isinstance(options['open_faces'], (list, tuple)) or set(options['open_faces']) - {'west','east','north','south'}:
            raise ValueError('Invalid diagnostic open faces')
        if exterior_mode == 'pressure-belts':
            options['exterior_water_mode'] = exterior_mode
            options['exterior_column_scale_kg_m2'] = float(exterior_scale)
        if growing_season:
            options['growing_season_biomes'] = True
        if pet_method != METHOD_THORNTHWAITE:
            options['pet_method'] = pet_method
            if pet_overrides:
                options['pet_parameters'] = dict(sorted(deepcopy(pet_overrides).items()))
        cfg['diagnostic'] = options
    elif backend == 'column':
        if cfg.get('layered_atmosphere'):
            raise ValueError('layered_atmosphere requires the layered backend')
        cfg.pop('atmosphere_backend', None)
        cfg.pop('layered_atmosphere', None)
    else:
        from dataclasses import asdict
        from terrain_pipeline.atmosphere_layered import _layered_parameters
        cfg['layered_atmosphere'] = asdict(_layered_parameters(cfg.get('layered_atmosphere')))
    for key in ('max_macro_cells','max_world_cells','max_outer_cycles'):
        if type(cfg[key]) is not int or cfg[key] < 1:
            raise ValueError(key+' must be a positive integer')
    for key in ('radius_m','macro_spacing_m','temperature_tolerance_c',
                'wind_tolerance_m_s','precipitation_relative_tolerance','precipitation_floor_mm'):
        if not np.isfinite(cfg[key]) or cfg[key] <= 0:
            raise ValueError(key+' must be finite positive')
    for key in ('reference_latitude_deg','reference_longitude_deg','rotation_rad_s',
                'background_wind_m_s','background_relative_humidity','reference_air_offset_c'):
        if not np.isfinite(cfg[key]):
            raise ValueError(key+' must be finite')
    if not -80. <= cfg['reference_latitude_deg'] <= 80. or cfg['rotation_rad_s'] < 0:
        raise ValueError('Regional latitude and rotation outside supported range')
    if not 0. <= cfg['background_relative_humidity'] <= 1.:
        raise ValueError('Relative humidity must be 0..1')
    if len(cfg['center_xz_m']) != 2 or not np.isfinite(cfg['center_xz_m']).all():
        raise ValueError('Finite regional metric centre required')
    _planet_config(cfg, set(config or {}))
    _partition_config(cfg)
    _latitude_field_config(cfg)
    return cfg


def _planet_config(cfg, given_keys):
    """Resolve the optional ``planet`` key in place (K2); absent keeps every historical identity.

    One place for solar constant, obliquity, year length, rotation period and radius. ``radius_m`` and
    ``rotation_rad_s`` stay the values every consumer reads; a planet value replaces them."""
    if 'planet' not in cfg:
        return
    from terrain_pipeline.climate_latitude import resolve_planet
    planet, rotation, radius = resolve_planet(cfg['planet'], rotation_rad_s=cfg['rotation_rad_s'],
                                              radius_m=cfg['radius_m'], explicit=given_keys)
    cfg['planet'], cfg['rotation_rad_s'], cfg['radius_m'] = planet, rotation, radius


def _latitude_field_config(cfg):
    """Validate the optional ``latitude_field`` key in place (K1); it needs the flat-plane game scenario."""
    if 'latitude_field' not in cfg:
        return
    if cfg.get('atmosphere_backend') != 'game-diagnostic' or cfg.get('geometry') != 'flat-plane':
        raise ValueError("latitude_field requires the game-diagnostic backend and geometry='flat-plane'")
    from terrain_pipeline.climate_latitude import normalize_latitude_field
    cfg['latitude_field'] = normalize_latitude_field(cfg['latitude_field'], cfg['radius_m'])


def _partition_config(cfg):
    """Validate the optional ``geometry`` / ``partition`` scenario keys in place.

    ``geometry`` 'flat-plane': x/z are true metres on a plane; latitude follows z
    only (the regional formula) and longitude is a planar angle x/R, so no
    equirectangular longitude bound applies. 'planet': an east-west periodic
    equirectangular planet whose x extent is exactly 2*pi*radius; east-west
    lengths shrink by cos(latitude). Either selects the partitioned moisture
    solve; ``partition`` alone partitions a regional domain.
    """
    if 'geometry' not in cfg and 'partition' not in cfg:
        return
    if cfg.get('atmosphere_backend') != 'game-diagnostic':
        raise ValueError('geometry/partition require the game-diagnostic backend')
    if 'geometry' in cfg and cfg['geometry'] not in GEOMETRIES:
        raise ValueError('geometry must be flat-plane or planet')
    options = dict(PARTITION_DEFAULTS, max_tile_macro_cells=cfg['max_macro_cells'])
    given = cfg.get('partition') or {}
    if not isinstance(given, dict) or set(given) - set(options) - {'solver'}:
        raise ValueError('partition accepts max_tile_macro_cells, tolerance, max_sweeps and solver')
    if given.get('solver', 'tiles') not in ('tiles', 'sweep'):
        raise ValueError("partition solver must be 'tiles' (default) or 'sweep'")
    options.update(given)
    for key in ('max_tile_macro_cells', 'max_sweeps'):
        if type(options[key]) is not int or options[key] < 1:
            raise ValueError('partition '+key+' must be a positive integer')
    if not isinstance(options['tolerance'], float) or not np.isfinite(options['tolerance']) or options['tolerance'] <= 0:
        raise ValueError('partition tolerance must be a finite positive float')
    cfg['partition'] = options


def _source(source, cfg):
    for name in ('elevation_m','ocean_mask','first_xz_m','spacing_m','world_seed','source_identity'):
        if name not in source:
            raise ValueError('Missing explicit climate source: '+name)
    bed = np.asarray(source['elevation_m'], float)
    raw_ocean = np.asarray(source['ocean_mask'])
    raw_valid = np.asarray(source.get('valid_mask', np.ones(bed.shape,bool)))
    if not np.isin(raw_ocean,[False,True]).all() or not np.isin(raw_valid,[False,True]).all():
        raise ValueError('Finite boolean masks required; unknown support cannot be cast to ocean')
    ocean = raw_ocean.astype(bool)
    valid = raw_valid.astype(bool)
    if bed.ndim != 2 or min(bed.shape) < 2 or bed.size > cfg['max_world_cells']:
        raise ValueError('Bounded two-dimensional climate source required')
    if ocean.shape != bed.shape or valid.shape != bed.shape or not valid.all() or not np.isfinite(bed).all():
        raise ValueError('Unknown regional support requires a prepared parent context; cannot fill it')
    if np.any(ocean & (bed >= 0)):
        raise ValueError('Ocean depth must be supplied by actual below-sea-level bed')
    if not np.isfinite(source['spacing_m']) or source['spacing_m'] <= 0:
        raise ValueError('Positive metric spacing required')
    if len(source['first_xz_m']) != 2 or not np.isfinite(source['first_xz_m']).all():
        raise ValueError('Explicit finite metric first cell centre required')
    if type(source['world_seed']) is not int or not 0 <= source['world_seed'] < 2**64:
        raise ValueError('Unsigned world seed required')
    if not isinstance(source['source_identity'],str) or not source['source_identity']:
        raise ValueError('Source identity required')
    return bed, ocean


def spatial_fields(shape, first_xz_m, spacing_m, config=None):
    cfg = _config(config)
    x,z = np.meshgrid(first_xz_m[0]+np.arange(shape[1])*spacing_m,
                      first_xz_m[1]+np.arange(shape[0])*spacing_m)
    latitude = cfg['reference_latitude_deg']-np.rad2deg((z-cfg['center_xz_m'][1])/cfg['radius_m'])
    geometry = cfg.get('geometry')
    if 'latitude_field' in cfg:
        # K1: climate latitude from the seeded field (world coordinates, window independent); never stops at a pole.
        from terrain_pipeline.climate_latitude import latitude_field
        latitude = latitude_field(cfg['latitude_field'], cfg['radius_m']).latitude_deg(x, z)
        longitude = cfg['reference_longitude_deg']+np.rad2deg((x-cfg['center_xz_m'][0])/cfg['radius_m'])
        return latitude,longitude
    if geometry is not None:
        if np.any(abs(latitude) >= 90.):
            raise ValueError('Cell centres must lie strictly between the poles')
        longitude = cfg['reference_longitude_deg']+np.rad2deg((x-cfg['center_xz_m'][0])/cfg['radius_m'])
        if geometry == 'planet':
            width = shape[1]*spacing_m
            circumference = 2*math.pi*cfg['radius_m']
            if abs(width-circumference) > 1e-6*circumference:
                raise ValueError('planet geometry needs x extent == 2*pi*radius_m (%.1f m), got %.1f m' % (circumference, width))
            longitude = (longitude+180.) % 360.-180.
        return latitude,longitude
    longitude = cfg['reference_longitude_deg']+np.rad2deg((x-cfg['center_xz_m'][0])/
        (cfg['radius_m']*math.cos(math.radians(cfg['reference_latitude_deg']))))
    if np.any(abs(latitude) > 85.) or np.any(abs(longitude-cfg['reference_longitude_deg']) > 45.):
        raise ValueError('Outside declared regional equirectangular approximation; prepare another explicit context')
    return latitude,longitude


def row_metric(shape, first_xz_m, spacing_m, config=None):
    """Planet east-west length factors (cos latitude) of cell rows and face rows; None off the planet."""
    cfg = _config(config)
    if cfg.get('geometry') != 'planet':
        return None
    z_faces = first_xz_m[1]-spacing_m/2+np.arange(shape[0]+1)*spacing_m
    face_lat = cfg['reference_latitude_deg']-np.rad2deg((z_faces-cfg['center_xz_m'][1])/cfg['radius_m'])
    row_lat = 0.5*(face_lat[1:]+face_lat[:-1])
    face = np.cos(np.deg2rad(np.clip(face_lat,-90.,90.)))
    face[np.abs(face_lat) >= 90.-1e-9] = 0.
    return np.cos(np.deg2rad(row_lat)), np.clip(face,0.,1.)


def cell_area_m2(shape, first_xz_m, spacing_m, config=None):
    """Scalar on planar grids; broadcastable physical row areas on a planet."""
    metric = row_metric(shape, first_xz_m, spacing_m, config)
    area = float(spacing_m)**2
    return area if metric is None else area * metric[0][:, None]


def _volume_m3(depth_mm, cell_area):
    """Sum of per-cell depths [mm] as m3. Scalar areas keep the historical expression exactly; a planet's
    per-row area column [z, 1] weights every cell (K7: area-weighted snow/ice/soil ledgers)."""
    if np.ndim(cell_area) == 0:
        return float(depth_mm.sum()*cell_area/1000.)
    return float((depth_mm*cell_area).sum()/1000.)


def _scaled_sum(depth_mm, scale):
    """Like _volume_m3 for a prepared ``cell_area/1000`` factor (scalar: value.sum()*scale, unchanged)."""
    if np.ndim(scale) == 0:
        return float(depth_mm.sum()*scale)
    return float((depth_mm*scale).sum())


def _reference(references):
    if references is None:
        references = REFERENCE_FILE
    if isinstance(references, (str,Path)):
        path = Path(references)
        record = json.loads(path.read_text(encoding='utf-8'))
        digest = hashlib.sha256(path.read_bytes()).hexdigest()
    else:
        record = deepcopy(references)
        digest = hashlib.sha256(json.dumps(record,sort_keys=True,allow_nan=False).encode()).hexdigest()
    if record.get('schema') != 'terragenesis-climate-reference-v1':
        raise ValueError('Explicit prepared reference bundle required')
    latitude = np.asarray(record['latitude_deg'],float)
    temperature = np.asarray(record['monthly_zonal_sst_c'],float)
    if latitude.ndim != 1 or temperature.shape != (12,len(latitude)) or np.any(np.diff(latitude)<=0):
        raise ValueError('Twelve monthly SST latitude profiles required')
    if not np.isfinite(temperature).all() or not np.isfinite(latitude).all():
        raise ValueError('Finite SST reference required')
    return record,digest


def _factor(shape, spacing, cfg):
    target = max(1,int(round(cfg['macro_spacing_m']/spacing)))
    return next(f for f in range(target,0,-1) if shape[0]%f == shape[1]%f == 0)


def _algorithm(cfg):
    if 'ocean_spacing_m' in cfg:
        return 'regional-dual-grid-layered-climate-1'
    if cfg.get('atmosphere_backend') == 'game-diagnostic':
        snow = cfg.get('snow_ice', {}).get('enabled')
        if 'partition' in cfg:
            return PARTITIONED_SNOW_DIAGNOSTIC_VERSION if snow else PARTITIONED_DIAGNOSTIC_VERSION
        return SNOW_DIAGNOSTIC_VERSION if snow else DIAGNOSTIC_VERSION
    return 'regional-coupled-layered-climate-1' if cfg.get('atmosphere_backend') == 'layered' else VERSION


def plan_climate(source, config=None, references=None, *, file_backed_diagnostics=False):
    cfg = _config(config)
    if 'ocean_spacing_m' in cfg:
        from terrain_pipeline.world_climate_coupling import plan_context
        return plan_context(source, cfg, references, file_backed_diagnostics=file_backed_diagnostics)
    bed,ocean = _source(source,cfg)
    latitude,_ = spatial_fields(bed.shape, source['first_xz_m'], source['spacing_m'],cfg)
    factor = _factor(bed.shape,source['spacing_m'],cfg)
    macro_shape = [n//factor for n in bed.shape]
    cells = math.prod(macro_shape)
    missing = []
    reference_identity = None
    try:
        _,reference_identity = _reference(references)
    except FileNotFoundError:
        missing.append('prepared-reference-bundle')
    partition_plan = None
    if 'partition' in cfg:
        # The coarse solve is bounded per tile; the whole macro grid only holds result arrays.
        from terrain_pipeline.atmosphere_moisture_partition import tile_layout
        z_cuts,x_cuts = tile_layout(macro_shape[0],macro_shape[1],cfg['partition']['max_tile_macro_cells'])
        partition_plan = dict(geometry=cfg.get('geometry','regional'),tiles=(len(z_cuts)-1)*(len(x_cuts)-1),
            z_cuts=z_cuts,x_cuts=x_cuts,largest_tile_cells=int(max(np.diff(z_cuts))*max(np.diff(x_cuts))),
            periodic_x=cfg.get('geometry') == 'planet',options=cfg['partition'])
    elif cells > cfg['max_macro_cells']:
        missing.append('macro-grid-exceeds-budget')
    # Include monthly top-exchange/carrier/saturation diagnostics and their
    # working arrays, in addition to the coupled solver/publication allowance.
    estimated = int(256*2**20 + cells*8*12*122 + bed.size*4*12*12)
    if type(file_backed_diagnostics) is not bool:
        raise ValueError('file_backed_diagnostics must be a boolean')
    air_plan = None
    if cfg.get('atmosphere_backend') == 'layered':
        from terrain_pipeline.atmosphere_layered import air_graph_counts, GRID_FIELDS
        macro_bed = _macro_source(bed, ocean, factor)[0]
        params = cfg['layered_atmosphere']
        air_plan = air_graph_counts(macro_bed, params['layer_edges_m'])
        n, f = air_plan['air_cells'], air_plan['internal_air_faces']
        if np.max(macro_bed) >= params['layer_edges_m'][-1]:
            missing.append('air-top-below-terrain')
        if n > params['max_air_cells'] or f > params['max_air_faces']:
            missing.append('air-graph-exceeds-budget')
        # 13 shared month-boundary q stocks + 12*(sumq,rain,pi).
        # The complete archive is retained at float64 on either storage path.
        archive = (49*n+len(GRID_FIELDS)*12*cells)*8+4*12*5*8
        active_rows = (5*n+len(GRID_FIELDS)*cells)*8
        # Calibrated against the 400x400/10-layer graph+ILU/GMRES probe.
        # Includes working vectors and factorization allowance; no assumed
        # speedup or guaranteed worst-month bound from that one sample.
        air_working = n*1024+f*128
        persistent_ocean_context = cells*8*12*40
        air_phase = (256*2**20+air_working+persistent_ocean_context
            +(active_rows if file_backed_diagnostics else archive))
        publication_phase = estimated
        estimated = max(air_phase, publication_phase)
        air_plan.update(estimated_increment_bytes=int(air_phase),
            single_archive_bytes=int(archive), active_archive_rows_bytes=int(active_rows),
            archive_storage='file-backed-float64' if file_backed_diagnostics else 'memory-float64',
            working_air_allowance_bytes=int(air_working),
            ocean_context_allowance_bytes=int(persistent_ocean_context),
            publication_phase_allowance_bytes=int(publication_phase),
            planning_reserve_bytes=256*2**20,
            estimate_kind='phase lifetime allowance calibrated by full10 single-day probe; seasonal fill/OS paging still require monitoring')
    if cfg.get('atmosphere_backend') == 'game-diagnostic':
        missing.extend('source-'+key for key in ('receiver','order') if key not in source)
        # Native monthly outputs, transient bucket/routing vectors, coarse sparse
        # solve and publication reserve. No 3-D archive or outer iteration.
        estimated = int(128*2**20 + bed.size*(12*8*10+8*20) + cells*12*8*40)
        if partition_plan is not None:
            from terrain_pipeline.atmosphere_moisture_partition import MONTH_FACTOR_CACHE_BYTES
            # One tile factorization plus a bounded resident cache (per monthly worker).
            estimated += int(partition_plan['largest_tile_cells']*8*256) + MONTH_FACTOR_CACHE_BYTES
        if cfg.get('snow_ice', {}).get('enabled'):
            # Author prepare streams monthly snow/ice outputs to files; direct
            # compute without a directory retains the selected yearly archive.
            estimated += int(bed.size*12*8 + 32*2**20) if file_backed_diagnostics else int(bed.size*12*8*16)
    return dict(schema=SCHEMA,algorithm=_algorithm(cfg),status='ready' if not missing else 'pending-input',
        missing=missing,source_identity=source['source_identity'],world_seed=source['world_seed'],
        shape_zx=list(bed.shape),macro_shape_zx=macro_shape,coarsening_factor=factor,
        spacing_m=float(source['spacing_m']),macro_spacing_m=float(source['spacing_m']*factor),
        latitude_range_deg=[float(latitude.min()),float(latitude.max())],
        estimated_peak_increment_bytes=estimated,reference_identity=reference_identity,
        layered_air_plan=air_plan,partition_plan=partition_plan,
        maximum_outer_cycles=0 if cfg.get('atmosphere_backend') == 'game-diagnostic' else cfg['max_outer_cycles'],
        steady_monthly_solves=12 if cfg.get('atmosphere_backend') == 'game-diagnostic' else None,requires_network=False,
        boundary=('declared diagnostic moisture faces '+str(cfg['diagnostic']['open_faces'])+'; all other faces no-flow; '+_exterior_water_description(cfg['diagnostic'])
            if cfg.get('atmosphere_backend') == 'game-diagnostic' else 'explicit author-prepared pressure-open ocean and monthly atmospheric external scenario'),
        ocean_cells=int(ocean.sum()),config=cfg)


def _macro_source(bed, ocean, factor):
    nz,nx = (n//factor for n in bed.shape)
    shape = nz,factor,nx,factor
    fraction = ocean.reshape(shape).mean(axis=(1,3))
    wet = fraction > 0.
    wet_bed = (bed*ocean).reshape(shape).sum(axis=(1,3))/np.maximum(1,ocean.reshape(shape).sum(axis=(1,3)))
    height = bed.reshape(shape).mean(axis=(1,3))
    height = np.where(wet,wet_bed,height)
    fx = np.zeros((nz,nx-1),bool)
    fz = np.zeros((nz-1,nx),bool)
    for col in range(nx-1):
        face = ocean[:,(col+1)*factor-1] & ocean[:,(col+1)*factor]
        fx[:,col] = face.reshape(nz,factor).any(axis=1)
    for row in range(nz-1):
        face = ocean[(row+1)*factor-1,:] & ocean[(row+1)*factor,:]
        fz[row] = face.reshape(nx,factor).any(axis=1)
    split_blocks = []
    for row,col in zip(*np.nonzero(wet & (fraction < 1.))):
        sub = ocean[row*factor:(row+1)*factor,col*factor:(col+1)*factor]
        _,count = label(sub)
        if count > 1:
            split_blocks.append([int(row),int(col),int(count)])
    # A coarse cell cannot represent several disconnected pieces. Its incident
    # ports would connect them artificially; report/reject rather than merge.
    return height,wet,fraction,fx,fz,split_blocks


def prepare_context(source, config=None, references=None):
    """Prepare explicit scenario arrays offline; no data downloads or plate wrap."""
    cfg = _config(config)
    if 'ocean_spacing_m' in cfg:
        from terrain_pipeline.world_climate_coupling import prepare_context as prepare_dual_context
        return prepare_dual_context(source, cfg, references)
    bed,ocean = _source(source,cfg)
    reference,reference_identity = _reference(references)
    factor = _factor(bed.shape,source['spacing_m'],cfg)
    macro,wet,fraction,fx,fz,split = _macro_source(bed,ocean,factor)
    if cfg.get('atmosphere_backend') == 'game-diagnostic':
        # Majority-area coarse climate mask: narrow straits/islands can vanish.
        # There is no ocean circulation solve on this approximate mask.
        macro = bed.reshape(bed.shape[0]//factor,factor,bed.shape[1]//factor,factor).mean(axis=(1,3))
        wet = fraction >= .5
        macro = np.where(wet, np.minimum(macro,-.01), np.maximum(macro,0.))
    first = [float(v+(factor-1)*source['spacing_m']/2) for v in source['first_xz_m']]
    spacing = float(source['spacing_m']*factor)
    latitude,longitude = spatial_fields(macro.shape,first,spacing,cfg)
    temperature_latitude, wind_latitude, solar_offset = _planet_zone_latitudes(latitude, cfg)
    sst = np.stack([np.interp(temperature_latitude,np.asarray(reference['latitude_deg']),month)
                    for month in reference['monthly_zonal_sst_c']])
    if solar_offset:
        sst = sst+solar_offset            # K2: overall warmth from the declared solar constant
    # Three-cell zonal circulation is a declared external scenario. Its values
    # are not labelled observed ERA5 or inferred from plate velocity.
    background_x = -cfg['background_wind_m_s']*np.cos(3*np.deg2rad(wind_latitude))
    atmosphere = dict(kind='reference-forced-regional',
        provenance='WOA23 zonal surface temperature '+reference_identity+
            '; idealized three-cell zonal background wind, fixed relative humidity; no atmospheric observational calibration',
        edge_types={e:'open' for e in ('west','east','north','south')},
        monthly_temperature_c=sst+cfg['reference_air_offset_c'],
        monthly_relative_humidity=cfg['background_relative_humidity'],
        monthly_wind_x_m_s=np.broadcast_to(background_x,sst.shape).copy(),
        monthly_wind_z_m_s=np.zeros(sst.shape))
    width_x = np.zeros_like(fx,float)
    width_z = np.zeros_like(fz,float)
    for col in range(wet.shape[1]-1):
        face = ocean[:,(col+1)*factor-1] & ocean[:,(col+1)*factor]
        width_x[:,col] = face.reshape(wet.shape[0],factor).mean(axis=1)
    for row in range(wet.shape[0]-1):
        face = ocean[(row+1)*factor-1,:] & ocean[(row+1)*factor,:]
        width_z[row] = face.reshape(wet.shape[1],factor).mean(axis=1)
    ocean_boundary = dict(face_open_x=fx,face_open_z=fz,wet_area_fraction=fraction,
        face_width_fraction_x=width_x,face_width_fraction_z=width_z)
    nz,nx = wet.shape
    actual_edge_fraction = dict(west=ocean[:,0].reshape(nz,factor).mean(axis=1),
        east=ocean[:,-1].reshape(nz,factor).mean(axis=1),
        north=ocean[0,:].reshape(nx,factor).mean(axis=1),
        south=ocean[-1,:].reshape(nx,factor).mean(axis=1))
    for edge,slice_ in dict(west=(slice(None),0),east=(slice(None),-1),
                           north=(0,slice(None)),south=(-1,slice(None))).items():
        ocean_boundary[edge] = dict(kind=np.where(actual_edge_fraction[edge]>0,'open','closed'),
            open_width_fraction=actual_edge_fraction[edge],
            mode='pressure',sea_level_m=0.,temperature_c=sst[(slice(None),)+slice_],
            source='actual fine-edge wet support; external mean sea level 0m engineering scenario; WOA23 zonal monthly temperature '+reference_identity)
    return dict(bed_m=macro,ocean_mask=wet,ocean_fraction=fraction,
        latitude_deg=latitude,longitude_deg=longitude,monthly_reference_sst_c=sst,
        ocean_boundary=ocean_boundary,atmosphere_boundary=atmosphere,
        first_xz_m=first,spacing_m=spacing,factor=factor,
        unresolved_split_ocean_blocks=split,reference=reference,reference_identity=reference_identity,
        **({} if wind_latitude is latitude else dict(wind_latitude_deg=wind_latitude)))


def _planet_zone_latitudes(latitude, cfg):
    """(temperature-table latitude, wind-belt latitude, solar offset in K) of a climate latitude (K2).

    Without ``planet`` or with Earth-equivalent parameters the inputs come back unchanged (same object,
    zero offset), so the historical arrays stay byte-identical. See ``climate_latitude`` for the maps."""
    planet = cfg.get('planet')
    if planet is None:
        return latitude, latitude, 0.
    from terrain_pipeline import climate_latitude as cl
    offset = cl.solar_temperature_offset_c(planet['solar_constant_w_m2'])
    if cl.mapping_is_identity(planet, cfg['rotation_rad_s'], cfg['radius_m']):
        return latitude, latitude, offset
    return (cl.equivalent_latitude_for_temperature(latitude, planet['obliquity_deg']),
            cl.equivalent_latitude_for_wind(latitude, cl.hadley_edge_deg(cfg['rotation_rad_s'], cfg['radius_m'])),
            offset)


def _resample(value, shape, factor, *, order=1):
    value = np.asarray(value)
    zz,xx = np.meshgrid((np.arange(shape[0])+.5)/factor-.5,
                        (np.arange(shape[1])+.5)/factor-.5,indexing='ij')
    if value.ndim == 2:
        return map_coordinates(value,[zz,xx],order=order,mode='nearest',prefilter=False)
    return np.stack([map_coordinates(v,[zz,xx],order=order,mode='nearest',prefilter=False) for v in value])


def _changes(current, previous, ocean, cfg):
    result = {}
    for key in ('monthly_temperature_c','monthly_sea_temperature_c',
                'monthly_wind_x_m_s','monthly_wind_z_m_s','monthly_precipitation_mm'):
        delta = abs(current[key]-previous[key])
        support = np.broadcast_to(ocean,delta.shape) if key == 'monthly_sea_temperature_c' else np.isfinite(delta)
        if key == 'monthly_precipitation_mm':
            delta /= np.maximum(cfg['precipitation_floor_mm'],abs(previous[key]))
        result[key] = float(np.percentile(delta[support],95)) if support.any() else 0.
    difference = np.hypot(current['monthly_wind_x_m_s']-previous['monthly_wind_x_m_s'],
                           current['monthly_wind_z_m_s']-previous['monthly_wind_z_m_s'])
    result['monthly_wind_vector_m_s'] = float(np.percentile(difference,95))
    return result


def _discard_air_workspace(path, parent):
    if path is None:
        return
    target = Path(path).resolve()
    if parent is None or target.parent != Path(parent).resolve() or not target.name.startswith('air-'):
        raise ValueError('Air diagnostic workspace outside its explicit owner')
    shutil.rmtree(target)


class ClimateBudgetExceeded(TimeoutError):
    """Execution stopped at a complete stage; its checkpoint remains resumable."""


def compute_climate(source, config=None, references=None, *, initial_state=None, cycle_callback=None, diagnostic_directory=None, wall_budget_s=None, deadline=None):
    """Solve one finite prepared regional parent; never called by query."""
    from terrain_pipeline.atmosphere_climate import solve_atmosphere
    from terrain_pipeline.ocean_circulation import solve_ocean
    from terrain_pipeline.climate_classification import classify_climate, monsoon_diagnostics
    started, cpu = time.perf_counter(),time.process_time()
    cfg = _config(config)
    if wall_budget_s is not None:
        if not np.isscalar(wall_budget_s) or not np.isfinite(wall_budget_s) or wall_budget_s <= 0:
            raise ValueError('wall_budget_s must be finite positive')
        if deadline is not None:
            raise ValueError('Choose wall_budget_s or deadline')
        deadline = started+wall_budget_s
    if 'ocean_spacing_m' in cfg:
        from terrain_pipeline.world_climate_coupling import compute_climate as compute_dual_climate
        return compute_dual_climate(source, cfg, references, initial_state=initial_state,
            cycle_callback=cycle_callback, diagnostic_directory=diagnostic_directory, deadline=deadline)
    if cfg.get('atmosphere_backend') == 'game-diagnostic':
        if initial_state is not None:
            raise ValueError('game-diagnostic is a one-year diagnostic; no coupled restart')
        result = _compute_diagnostic(source, cfg, references, diagnostic_directory=diagnostic_directory)
        if cycle_callback is not None:
            cycle_callback(result['state'])
        return result
    if cfg.get('atmosphere_backend') == 'layered':
        from functools import partial
        from terrain_pipeline.atmosphere_layered import solve_layered_atmosphere
        solve_atmosphere = partial(solve_layered_atmosphere, layered_parameters=cfg['layered_atmosphere'],
            diagnostic_directory=diagnostic_directory)
    file_backed = diagnostic_directory is not None and cfg.get('atmosphere_backend') == 'layered'
    planned = plan_climate(source,cfg,references,file_backed_diagnostics=file_backed)
    if planned['status'] != 'ready':
        raise ValueError('Climate preparation pending: '+str(planned['missing']))
    bed,ocean = _source(source,cfg)
    context = prepare_context(source,cfg,references)
    # Reject unrepresentable topology. The caller may explicitly request a
    # finer macro grid; never silently bridge disconnected coastal supports.
    if context['unresolved_split_ocean_blocks']:
        raise ValueError('pending-topology: disconnected ocean pieces within macro cells; refine macro_spacing_m')
    binding = identity(dict(bed_m=bed,ocean_mask=ocean),dict(source_identity=source['source_identity'],
        plate_identity=source.get('plate_identity'),world_seed=source['world_seed'],
        first_xz_m=list(source['first_xz_m']),spacing_m=float(source['spacing_m']),
        config={k:v for k,v in cfg.items() if k != 'max_outer_cycles'},reference_identity=context['reference_identity'],algorithm=_algorithm(cfg)))
    if initial_state is not None and initial_state.get('binding') != binding:
        raise ValueError('Climate restart source/config/reference binding mismatch')
    state = deepcopy(initial_state or {})
    previous = state.get('previous_cycle')
    atmosphere_state = state.get('atmosphere')
    ocean_state = state.get('ocean')
    winds = state.get('winds')
    atmosphere_parameters = dict(cfg['atmosphere'],months_to_run=12,rotation_rate_s_inv=cfg['rotation_rad_s'])
    if winds is None:
        warm = solve_atmosphere(context['bed_m'],context['ocean_mask'],context['latitude_deg'],
            context['monthly_reference_sst_c'],spacing_m=context['spacing_m'],
            boundary=context['atmosphere_boundary'],parameters=atmosphere_parameters)
        winds = {key:np.array(warm['arrays'][key],copy=True) if file_backed else warm['arrays'][key]
            for key in ('monthly_wind_x_m_s','monthly_wind_z_m_s')}
        atmosphere_state = dict(warm['state'],monthly_arrays={})
        warm_workspace = warm.get('_diagnostic_directory')
        del warm
        _discard_air_workspace(warm_workspace,diagnostic_directory)
    history = deepcopy(state.get('convergence_history',[]))
    converged = False
    for cycle_index in range(cfg['max_outer_cycles']):
        ocean_config = dict(cfg['ocean'],max_cycles=1,stop_on_convergence=False,
            rotation_rate_s_inv=cfg['rotation_rad_s'],max_cells=cfg['max_macro_cells'])
        warm_ocean = None if ocean_state is None else {'temperature_c':ocean_state['temperature_c']}
        sea = solve_ocean(context['bed_m'],context['ocean_mask'],winds['monthly_wind_x_m_s'],
            winds['monthly_wind_z_m_s'],context['latitude_deg'],context['spacing_m'],
            monthly_reference_sst_c=context['monthly_reference_sst_c'],
            boundary=context['ocean_boundary'],config=ocean_config,initial_state=warm_ocean)
        air = solve_atmosphere(context['bed_m'],context['ocean_mask'],context['latitude_deg'],
            sea['arrays']['monthly_sea_temperature_c'],spacing_m=context['spacing_m'],
            boundary=context['atmosphere_boundary'],parameters=atmosphere_parameters,
            initial_state=atmosphere_state,allow_new_forcing=True)
        current = {key:np.array(air['arrays'][key],copy=True) if file_backed else air['arrays'][key]
            for key in ('monthly_temperature_c','monthly_precipitation_mm',
            'monthly_wind_x_m_s','monthly_wind_z_m_s')}
        current['monthly_sea_temperature_c'] = sea['arrays']['monthly_sea_temperature_c']
        changes = None if previous is None else _changes(current,previous,context['ocean_mask'],cfg)
        converged = changes is not None and all(changes[key] <= limit for key,limit in
            [('monthly_temperature_c',cfg['temperature_tolerance_c']),
             ('monthly_sea_temperature_c',cfg['temperature_tolerance_c']),
             ('monthly_wind_vector_m_s',cfg['wind_tolerance_m_s']),
             ('monthly_precipitation_mm',cfg['precipitation_relative_tolerance'])])
        history.append(dict(cycle=len(history)+1,changes_p95=changes,converged=converged))
        winds = {key:current[key] for key in ('monthly_wind_x_m_s','monthly_wind_z_m_s')}
        # At a complete-year boundary every monthly slot is overwritten next
        # call. Retain physical stocks and comparison trajectory, not a second
        # copy of the entire water/heat diagnostic archive in the restart.
        atmosphere_state = dict(air['state'],monthly_arrays={})
        air['state'] = atmosphere_state
        ocean_state = sea['state']
        previous = current
        state = dict(binding=binding,atmosphere=atmosphere_state,ocean=ocean_state,
            winds=winds,previous_cycle=previous,convergence_history=history)
        if cycle_callback is not None:
            cycle_callback(state)
        if converged:
            break
        if cycle_index+1 < cfg['max_outer_cycles']:
            old_workspace = air.get('_diagnostic_directory')
            del air,sea
            _discard_air_workspace(old_workspace,diagnostic_directory)
    arrays = {}
    factor = context['factor']
    for key in ('monthly_temperature_c','monthly_precipitation_mm','monthly_wind_x_m_s','monthly_wind_z_m_s'):
        arrays[key] = _resample(air['arrays'][key],bed.shape,factor).astype(np.float32)
    coarse_height = _resample(np.maximum(context['bed_m'],0.),bed.shape,factor)
    lapse = cfg['atmosphere'].get('lapse_rate_c_per_m',.0065)
    arrays['monthly_temperature_c'] -= (lapse*(np.maximum(bed,0.)-coarse_height)*(~ocean))[None]
    for key in ('monthly_current_x_m_s','monthly_current_z_m_s','monthly_sea_temperature_c'):
        # Mask-preserving nearest-cell remap; velocity is never interpolated
        # across a terrestrial barrier. Native straits need actual finer solve.
        field = np.nan_to_num(sea['arrays'][key],nan=0.)
        arrays[key] = np.where(ocean[None],_resample(field,bed.shape,factor,order=0),np.nan).astype(np.float32)
    latitude,longitude = spatial_fields(bed.shape,source['first_xz_m'],source['spacing_m'],cfg)
    arrays.update(latitude_deg=latitude.astype(np.float32),longitude_deg=longitude.astype(np.float32),
        ocean_mask=ocean,valid_mask=np.ones(bed.shape,bool))
    classified = classify_climate(arrays['monthly_temperature_c'],arrays['monthly_precipitation_mm'],latitude,ocean_mask=ocean)
    arrays.update(classified['arrays'])
    monsoon = monsoon_diagnostics(arrays['monthly_precipitation_mm'],arrays['monthly_wind_x_m_s'],
        arrays['monthly_wind_z_m_s'],latitude,valid_mask=~ocean)
    arrays.update(monsoon['arrays'])
    arrays['temperature_c'] = np.sum(arrays['monthly_temperature_c']*MONTH_DAYS[:,None,None],axis=0)/365.
    arrays['wind_x_m_s'] = np.sum(arrays['monthly_wind_x_m_s']*MONTH_DAYS[:,None,None],axis=0)/365.
    arrays['wind_z_m_s'] = np.sum(arrays['monthly_wind_z_m_s']*MONTH_DAYS[:,None,None],axis=0)/365.
    arrays['sea_temperature_c'] = np.sum(arrays['monthly_sea_temperature_c']*MONTH_DAYS[:,None,None],axis=0)/365.
    metadata = dict(schema=SCHEMA,algorithm=_algorithm(cfg),status='complete' if converged else 'candidate-unconverged',
        identity=None,binding=binding,world_seed=source['world_seed'],source_identity=source['source_identity'],
        plate_identity=source.get('plate_identity'),terrain_sha256=array_sha256(bed),
        first_xz_m=list(source['first_xz_m']),spacing_m=float(source['spacing_m']),shape_zx=list(bed.shape),
        macro_grid=dict(first_xz_m=context['first_xz_m'],spacing_m=context['spacing_m'],shape_zx=list(context['bed_m'].shape)),
        config=cfg,reference_identity=context['reference_identity'],reference=context['reference'],
        spatial_context=dict(kind='fictional-earth-like-regional-equirectangular',earth_reference_location=None,
            axes='X east/Z south, arrays[z,x]',north_south_wrap=False,inherit_plate_periodicity=False,
            latitude_range_deg=[float(latitude.min()),float(latitude.max())],
            reference_latitude_deg=cfg['reference_latitude_deg'],reference_longitude_deg=cfg['reference_longitude_deg'],
            radius_m=cfg['radius_m'],rotation_rad_s=cfg['rotation_rad_s'],axial_tilt_deg=cfg['planet']['obliquity_deg'] if 'planet' in cfg else 23.44),
        semantics='idealized_monthly_climatology',calendar='noleap365',month_days=MONTH_DAYS.tolist(),
        new_sst_replaces_legacy_prior_feedback=True,climate_state_role='forcing-scenario-not-native-stock-owner',
        downscaling='monthly macro fields remapped to world cells; lapse correction once; nearest wet-current remap; output spacing does not imply finer ocean resolution',
        convergence=dict(converged=converged,history=history),ocean=sea['metadata'],atmosphere=air['metadata'],
        classification=json.loads(json.dumps(classified['metadata'],allow_nan=False)),monsoon=monsoon['metadata'],
        capability_flags=dict(real_wind_driven_rotating_ocean=True,conservative_heat_advection=True,
            land_sea_thermal_response=True,finite_moisture_transport=True,complete_koppen_30=True,
            observationally_calibrated=False,global_infinite_circulation=False),
        costs=dict(wall_seconds=time.perf_counter()-started,cpu_seconds=time.process_time()-cpu))
    def numerical(record):
        if isinstance(record,dict):
            return {k:numerical(v) for k,v in record.items() if k not in ('costs','identity') and not k.endswith('_seconds')}
        if isinstance(record,list):
            return [numerical(v) for v in record]
        return record
    metadata['identity'] = identity(arrays,numerical(metadata))
    return dict(arrays=arrays,metadata=metadata,state=state,
        diagnostics=dict(ocean=sea['arrays'],atmosphere=air['arrays'],
            context=dict(bed_m=context['bed_m'],ocean_mask=context['ocean_mask'],
                ocean_fraction=context['ocean_fraction'],latitude_deg=context['latitude_deg'])),
        budgets=dict(ocean=sea.get('budgets',sea['metadata'].get('budgets')),atmosphere=air['budgets']))


def _digest(path):
    h = hashlib.sha256()
    with Path(path).open('rb') as stream:
        for chunk in iter(lambda:stream.read(1<<20),b''):
            h.update(chunk)
    return h.hexdigest()


def _save_tree(record, root, prefix):
    if isinstance(record,np.ndarray):
        filename = prefix+'.npy'
        np.save(root/filename,record,allow_pickle=False)
        return dict(npy_file=filename,sha256=_digest(root/filename))
    if isinstance(record,dict):
        return {str(k):_save_tree(v,root,prefix+'__'+str(k)) for k,v in record.items()}
    if isinstance(record,(list,tuple)):
        return [_save_tree(v,root,prefix+'__'+str(i)) for i,v in enumerate(record)]
    if isinstance(record,np.generic):
        return record.item()
    return record


def _load_tree(record, root):
    if isinstance(record,dict):
        if 'npy_file' in record:
            path = (root/record['npy_file']).resolve()
            if path.parent != root.resolve() or _digest(path) != record['sha256']:
                raise ValueError('Climate state path/hash differs')
            return np.load(path,allow_pickle=False)
        return {k:_load_tree(v,root) for k,v in record.items()}
    if isinstance(record,list):
        return [_load_tree(v,root) for v in record]
    return record


def _write_json(path, record):
    temporary = path.with_suffix(path.suffix+'.tmp')
    temporary.write_text(json.dumps(record,ensure_ascii=False,sort_keys=True,allow_nan=False),encoding='utf-8')
    temporary.replace(path)


def _manifest_hash(record):
    # JSON object keys (e.g. numeric biome IDs) normalize to strings on disk.
    # Hash that representation so ordering survives an actual cold JSON read.
    normalized = json.loads(json.dumps(record,ensure_ascii=False,allow_nan=False))
    return hashlib.sha256(json.dumps(normalized,sort_keys=True,ensure_ascii=False,allow_nan=False).encode()).hexdigest()


def _field_units(name, value):
    if value.dtype.kind in 'bUS' or name.endswith('_id'):
        return '1'
    if name in ('wettest_month','driest_month','coldest_month','warmest_month',
                'wet_season_start_month','wet_season_end_month'):
        return 'month_index_1_12'
    if name.endswith('_month_count'):
        return 'month'
    if name in ('PET_mm','koppen_aridity_threshold_mm_yr','precipitation_mm_yr','water_deficit_mm_yr'):
        return 'mm/yr'
    if name in ('monthly_soil_water_mm','monthly_snow_swe_mm','monthly_ice_swe_mm'):
        return 'mm'
    if name.startswith('monthly_') and name.endswith('_mm'):
        return 'mm/month'
    if name.endswith('_mm_day'):
        return 'mm/day'
    if name.endswith('_mm'):
        return 'mm'
    if name.endswith('_m3_s'):
        return 'm3/s'
    if name.endswith('_m3'):
        return 'm3/month' if name.startswith('monthly_') else 'm3'
    if name.endswith('_m2'):
        return 'm2'
    if name.endswith('_m'):
        return 'm'
    if name.endswith('_kg_m2'):
        return 'kg/m2'
    if name.endswith('_m_s'):
        return 'm/s'
    if name.endswith('_deg'):
        return 'degree'
    if name.endswith('_c'):
        return 'degC'
    return '1'


def prepare_climate(source, out_dir, config=None, references=None, *, resume=False, resume_from=None, wall_budget_s=None):
    started = time.perf_counter()
    if wall_budget_s is not None and (not np.isscalar(wall_budget_s) or not np.isfinite(wall_budget_s) or wall_budget_s <= 0):
        raise ValueError('wall_budget_s must be finite positive')
    root = Path(out_dir)
    if (root/'manifest.json').exists():
        raise FileExistsError('Published climate products are immutable; use a new directory')
    root.mkdir(parents=True,exist_ok=True)
    saved = None
    checkpoint = root/'checkpoint.json'
    if resume and resume_from is not None:
        raise ValueError('Choose local checkpoint resume or an immutable parent climate product')
    parent_identity = None
    if resume_from is not None:
        parent = Path(resume_from)
        if parent.resolve() == root.resolve():
            raise ValueError('A published climate restart requires a new output directory')
        query_climate(parent,fields=[],allow_candidate=True)
        parent_manifest = json.loads((parent/'manifest.json').read_text(encoding='utf-8'))
        saved = _load_tree(parent_manifest['restart'],parent)
        parent_identity = parent_manifest['identity']
    if checkpoint.exists():
        if not resume:
            raise FileExistsError('Existing climate checkpoint requires explicit resume')
        saved = _load_tree(json.loads(checkpoint.read_text(encoding='utf-8')),root)
    def save_cycle(state):
        old = json.loads(checkpoint.read_text(encoding='utf-8')) if checkpoint.exists() else None
        record = _save_tree(state,root,'restart_cycle'+str(len(state['convergence_history']))+'_'+uuid.uuid4().hex)
        _write_json(checkpoint,record)
        def discard(value):
            if isinstance(value,dict):
                if 'npy_file' in value:
                    path = (root/value['npy_file']).resolve()
                    if path.parent == root.resolve() and path.name.startswith('restart_cycle'):
                        path.unlink(missing_ok=True)
                else:
                    for item in value.values():
                        discard(item)
            elif isinstance(value,list):
                for item in value:
                    discard(item)
        if old is not None:
            discard(old)
    working = None
    compute_options = {}
    if wall_budget_s is not None:
        compute_options['deadline'] = started+wall_budget_s
    prepared_cfg = _config(config)
    snow_files = prepared_cfg.get('snow_ice', {}).get('enabled', False)
    if prepared_cfg.get('atmosphere_backend') == 'layered' or snow_files:
        prefix = '.diagnostic-snow-' if snow_files else '.layered-'
        working = Path(tempfile.mkdtemp(prefix=prefix,dir=root))
        compute_options['diagnostic_directory'] = working
    result = compute_climate(source,config,references,initial_state=saved,cycle_callback=save_cycle,**compute_options)
    def check_publication_budget():
        if wall_budget_s is not None and time.perf_counter()-started >= wall_budget_s:
            raise ClimateBudgetExceeded('Climate wall budget reached during save; completed-stage checkpoint retained')
    check_publication_budget()
    fields = {}
    for name,value in result['arrays'].items():
        filename = name+'.npy'
        np.save(root/filename,value,allow_pickle=False)
        fields[name] = dict(file=filename,sha256=_digest(root/filename),shape=list(value.shape),dtype=str(value.dtype),
            units=_field_units(name,value),role='prepared-climate-forcing-or-diagnostic')
        if snow_files and isinstance(value,np.memmap):
            value._mmap.close()
        check_publication_budget()
    diagnostics = _save_tree(result['diagnostics'],root,'diagnostic')
    check_publication_budget()
    budgets = _save_tree(result['budgets'],root,'budget')
    metadata = result['metadata']
    record = dict(schema=SCHEMA,status=metadata['status'],identity=metadata['identity'],
        metadata=metadata,fields=fields,diagnostics=diagnostics,budgets=budgets,
        restart=json.loads(checkpoint.read_text(encoding='utf-8')))
    if parent_identity is not None:
        record['continuation'] = dict(parent_climate_identity=parent_identity,kind='whole-year-coupled-warm-start')
    del result
    if working is not None:
        target = working.resolve()
        if target.parent != root.resolve() or not target.name.startswith(('.layered-','.diagnostic-snow-')):
            raise ValueError('Climate diagnostic workspace outside output directory')
        shutil.rmtree(target)
    metadata['costs']['prepare_total_wall_seconds'] = time.perf_counter()-started
    record['manifest_identity'] = _manifest_hash(record)
    check_publication_budget()
    _write_json(root/'manifest.json',record)
    return record


def _climate_file_stamp(path):
    info = path.stat()
    return info.st_dev, info.st_ino, info.st_size, info.st_mtime_ns, info.st_ctime_ns


class ClimateReader:
    """Read windows from one immutable published climate product.

    Verify the manifest at open and each field on first use. Later queries
    reuse the read-only mapping while its file stamp agrees. Use a new reader
    for another publication; modifying published files in place is unsupported.
    """

    def __init__(self, product, *, allow_candidate=False):
        self._root = Path(product).resolve()
        self._manifest_path = self._root/'manifest.json'
        self._manifest_stamp = _climate_file_stamp(self._manifest_path)
        manifest = json.loads(self._manifest_path.read_text(encoding='utf-8'))
        expected = manifest.pop('manifest_identity')
        self._check_manifest()
        if expected != _manifest_hash(manifest) or manifest['schema'] != SCHEMA:
            raise ValueError('Climate manifest identity/schema differs')
        if manifest['status'] != 'complete' and not allow_candidate:
            raise ValueError('Climate product is not converged and complete')
        self._manifest = manifest
        self._manifest_identity = expected
        self._verified_fields = {}

    def __enter__(self):
        return self

    def __exit__(self, exc_type, exc_value, traceback):
        self.close()

    def close(self):
        """Drop cached mappings; existing array views retain their own lifetime."""
        self._verified_fields = None

    @property
    def product_path(self):
        return self._root

    @property
    def status(self):
        return self._manifest['status']

    def _check_manifest(self):
        if _climate_file_stamp(self._manifest_path) != self._manifest_stamp:
            raise ValueError('Climate manifest changed during read session')

    def _open_field(self, name, record, *, verify):
        path = (self._root/record['file']).resolve()
        if path.parent != self._root:
            raise ValueError('Climate field path/hash differs')
        stamp = _climate_file_stamp(path)
        if verify and name in self._verified_fields:
            cached_path, cached_stamp, value = self._verified_fields[name]
            if (path, stamp) != (cached_path, cached_stamp):
                raise ValueError('Climate field changed during read session')
            return value
        if verify and _digest(path) != record['sha256']:
            raise ValueError('Climate field path/hash differs')
        value = np.load(path, mmap_mode='r', allow_pickle=False)
        if list(value.shape) != record['shape'] or str(value.dtype) != record['dtype']:
            raise ValueError('Climate array descriptor differs')
        if _climate_file_stamp(path) != stamp:
            raise ValueError('Climate field changed during read session')
        if verify:
            self._verified_fields[name] = path, stamp, value
        return value

    def query(self, fields=None, *, months=None, window=None):
        """Return the selected fields; months are 1-based and the window is half-open."""
        return self._query(fields, months=months, window=window, verify=True)

    def _query(self, fields, *, months, window, verify):
        if self._verified_fields is None:
            raise ValueError('Climate read session is closed')
        self._check_manifest()
        manifest = self._manifest
        requested = list(manifest['fields']) if fields is None else list(fields)
        if any(name not in manifest['fields'] for name in requested):
            raise ValueError('Climate field not published')
        if months is not None and (not len(months) or any(type(m) is not int or m not in range(1, 13) for m in months)):
            raise ValueError('Months must be 1..12')
        shape = manifest['metadata']['shape_zx']
        if window is not None:
            if len(window) != 4 or any(type(i) is not int for i in window):
                raise ValueError('Integer z0,x0,z1,x1 window required')
            z0, x0, z1, x1 = window
            if not 0 <= z0 < z1 <= shape[0] or not 0 <= x0 < x1 <= shape[1]:
                raise ValueError('Window outside prepared parent')
        arrays = {}
        for name in requested:
            record = manifest['fields'][name]
            value = self._open_field(name, record, verify=verify)
            if window is not None:
                value = value[..., z0:z1, x0:x1]
            if months is not None and len(record['shape']) == 3:
                value = value[np.asarray(months)-1]
            arrays[name] = value
        return dict(arrays=arrays, metadata=deepcopy(manifest['metadata']), manifest_identity=self._manifest_identity)


def query_climate(product, fields=None, *, months=None, window=None, verify=True, allow_candidate=False):
    """One-off saved-array query; use ClimateReader to reuse verified fields."""
    with ClimateReader(product, allow_candidate=allow_candidate) as reader:
        return reader._query(fields, months=months, window=window, verify=verify)


def _monthly_land_bucket(precipitation, potential_et, parameters, land):
    """One finite diagnostic year, initially dry; all precipitation is liquid.

    Split quickflow/infiltration first, ET is limited by available liquid, then
    excess over biome capacity spills. This stock is not any native-world stock.
    """
    from terrain_pipeline.soil_water import monthly_biome_bucket_step

    p = np.asarray(precipitation, dtype=np.float64)
    pet = np.asarray(potential_et, dtype=np.float64)
    if p.shape != pet.shape or p.shape != (12, *land.shape) or not np.isfinite(p).all() or not np.isfinite(pet).all() or np.any(p < 0) or np.any(pet < 0):
        raise ValueError('Finite nonnegative monthly precipitation/PET required')
    capacity, infiltration, quickflow, et_factor = [np.where(land, parameters[key], 0.) for key in
        ('soil_capacity_mm','infiltration_fraction','quickflow_fraction','et_fraction')]
    if (not all(np.isfinite(v).all() for v in (capacity,infiltration,quickflow,et_factor))
            or np.any(capacity < 0) or np.any(et_factor < 0)
            or np.any((infiltration < 0) | (infiltration > 1))
            or np.any((quickflow < 0) | (quickflow > 1))
            or not np.allclose((infiltration+quickflow)[land],1.,rtol=0,atol=1.e-14)):
        raise ValueError('Invalid biome bucket parameters')
    storage = np.zeros(land.shape, dtype=np.float64)
    runoff, actual_et, stocks = [np.zeros(p.shape, dtype=np.float64) for _ in range(3)]
    residual = np.zeros(12)
    for month in range(12):
        rain = np.where(land, p[month], 0.)
        storage, runoff[month], actual_et[month], month_residual = monthly_biome_bucket_step(
            rain, pet[month], storage, capacity, infiltration, quickflow, et_factor)
        stocks[month] = storage
        residual[month] = np.max(abs(month_residual))
    return dict(monthly_runoff_mm=runoff, monthly_actual_et_mm=actual_et,
        monthly_soil_water_mm=stocks), residual


def _seasonal_zonal_wind(latitude_deg, phase, speed, shift_deg):
    """Migrate the wind belts towards the summer hemisphere, tapering at the poles."""
    latitude_rad = np.deg2rad(latitude_deg)
    shifted_latitude = latitude_deg - shift_deg * phase * np.cos(latitude_rad)**2
    return -speed * np.cos(3 * np.deg2rad(shifted_latitude)) * (1. + .2 * phase)


def rotate_local_wind(east_m_s, south_m_s, north_unit, east_unit):
    """Local (east, south) wind components -> map (x east, z south) components.

    ``north_unit`` / ``east_unit`` are (x, z) component pairs of the local north and east directions
    (``climate_latitude.north_east_unit``). The local meridional wind is ``-south`` (north positive).
    For the legacy latitude (north = -z, east = +x) the result is exactly ``(east, south)``."""
    north_wind = -south_m_s
    return (east_m_s*east_unit[0]+north_wind*north_unit[0],
            east_m_s*east_unit[1]+north_wind*north_unit[1])


def _climate_frame_wind(east_m_s, south_m_s, context, cfg):
    """Rotate the zonal/meridional game wind into the map frame with the local climate-latitude gradient."""
    from terrain_pipeline.climate_latitude import latitude_field, north_east_unit
    shape = context['bed_m'].shape
    x, z = np.meshgrid(context['first_xz_m'][0]+np.arange(shape[1])*context['spacing_m'],
                       context['first_xz_m'][1]+np.arange(shape[0])*context['spacing_m'])
    field = latitude_field(cfg['latitude_field'], cfg['radius_m'])
    north, east = north_east_unit(field, x, z)
    east_m_s, south_m_s = np.broadcast_arrays(east_m_s, south_m_s)
    wx, wz = rotate_local_wind(east_m_s, south_m_s, (north[0][None], north[1][None]), (east[0][None], east[1][None]))
    return np.ascontiguousarray(wx), np.ascontiguousarray(wz)


def _orographic_bed(bed, ocean, spacing, smoothing_m, *, periodic_x):
    """Remove grid-scale rises from the lift operator, without moving the coastline."""
    if smoothing_m <= 0.:
        return bed
    height = np.where(ocean, 0., np.maximum(bed, 0.))
    mode = ('nearest', 'wrap' if periodic_x else 'nearest')
    # Include sea level in the filter so the coast rises gradually to the interior.
    smooth = gaussian_filter(height, smoothing_m / spacing, mode=mode)
    return np.where(ocean, 0., smooth)


def _exterior_water_description(options):
    """Boundary text naming the exterior mode actually used (K4)."""
    if options.get('exterior_water_mode') == 'pressure-belts':
        return ('exterior column pressure-belts: RH*qsat(T_month,edge cell)*'
                +str(options['exterior_column_scale_kg_m2'])+' kg/m2 per edge cell and month')
    return 'exterior column kg/m2 '+str(options['exterior_water_kg_m2'])


def _exterior_water_columns(context, cfg):
    """K4 pressure-belt exterior column [12,z,x] in kg/m2; only the open edge cells are read by the solver.

    RH * qsat(T, 101325 Pa) * scale, with T the per-cell monthly reference temperature (climate latitude
    and month only, no lapse), so the value does not depend on the window the cell sits in.
    """
    from terrain_pipeline.atmosphere_climate import saturation_specific_humidity
    temperature = context['atmosphere_boundary']['monthly_temperature_c']
    saturation = saturation_specific_humidity(temperature, 101325.0)
    return cfg['background_relative_humidity']*saturation*cfg['diagnostic']['exterior_column_scale_kg_m2']


def _compute_diagnostic(source, cfg, references, *, diagnostic_directory=None):
    """Source-bound 12-solve climate -> biome -> finite bucket -> saved receiver."""
    from terrain_pipeline.atmosphere_climate import solve_diagnostic_monthly_rain
    from terrain_pipeline.climate_classification import biome_from_climate_and_terrain, _thornthwaite_pet
    from terrain_pipeline.drainage import accumulate_graph
    started, cpu = time.perf_counter(), time.process_time()
    planned = plan_climate(source, cfg, references, file_backed_diagnostics=diagnostic_directory is not None)
    if planned['status'] != 'ready':
        raise ValueError('Climate preparation pending: '+str(planned['missing']))
    bed, ocean = _source(source, cfg)
    receiver_raw, order_raw = np.asarray(source['receiver']), np.asarray(source['order'])
    if receiver_raw.dtype.kind not in 'iu' or order_raw.dtype.kind not in 'iu':
        raise ValueError('Integer saved receiver/order required')
    receiver, order = receiver_raw.astype(np.int64).ravel(), order_raw.astype(np.int64).ravel()
    cell_area = cell_area_m2(bed.shape, source['first_xz_m'], source['spacing_m'], cfg)
    native_metric = row_metric(bed.shape, source['first_xz_m'], source['spacing_m'], cfg)
    # Validation plus actual source-area consumption, using the existing kernel.
    drainage_area = accumulate_graph(receiver, order, np.broadcast_to(cell_area, bed.shape).copy())
    context = prepare_context(source, cfg, references)
    options = cfg['diagnostic']
    # K2/K3: climate latitude and planet scenario. Without ``planet`` every factor below is exactly 1 / MONTH_DAYS.
    wind_latitude = context.get('wind_latitude_deg', context['latitude_deg'])
    planet_cfg = cfg.get('planet')
    year_days = 365. if planet_cfg is None else planet_cfg['year_days']
    month_days = MONTH_DAYS
    season_factor = 1.
    if planet_cfg is not None:
        from terrain_pipeline.climate_latitude import month_days_for_year, season_scale
        month_days = month_days_for_year(year_days) if year_days != 365. else MONTH_DAYS
        season_factor = season_scale(planet_cfg['obliquity_deg'])
    phase = np.cos(2*np.pi*(np.arange(12)-6)/12)[:,None,None]
    hemisphere = np.where(context['latitude_deg'] >= 0, 1., -1.)
    if options.get('season_latitude_weighting') == 'sine-latitude':
        # Shared continuous engineering season for land temperature and meridional
        # wind: zero at the equator, reversed phase across hemispheres, not a GCM.
        hemisphere = np.sin(np.deg2rad(context['latitude_deg']))
    temperature = (context['monthly_reference_sst_c']+cfg['reference_air_offset_c']
        + options['temperature_offset_c']
        - options['lapse_rate_c_per_m']*np.maximum(context['bed_m'],0.)[None]
        + options['land_season_amplitude_c']*season_factor*phase*hemisphere[None]*(~context['ocean_mask'])[None])
    background_x = context['atmosphere_boundary']['monthly_wind_x_m_s']
    shift = options.get('seasonal_wind_belt_shift_deg', 0.)
    if shift and season_factor != 1.:
        shift = min(shift*season_factor, 15.)       # belt migration scales with the tilt (engineering assumption)
    wind_x = (_seasonal_zonal_wind(wind_latitude, phase, cfg['background_wind_m_s'], shift)
              if shift else background_x * (1. + .2 * phase))
    wind_z = np.broadcast_to(options['wind_season_amplitude_m_s']*phase*hemisphere[None], temperature.shape).copy()
    if cfg.get('geometry') == 'planet':
        # On a sphere the meridional velocity must vanish at the poles: the seasonal term peaks there
        # (sin latitude) and piled every month's poleward moisture into the narrow polar rows.
        wind_z *= np.cos(np.deg2rad(context['latitude_deg']))[None]
    meridional = options.get('meridional_wind_m_s', 0.)
    if meridional > 0.:
        # Game track: surface branch of the three-cell circulation. +z points south (latitude falls with z), so
        # +A*sin(6*lat) blows equatorward in the trades (0-30), poleward in the westerlies (30-60) and
        # equatorward again in the polar easterlies; zero at the equator, at 30/60 degrees and at the poles.
        wind_z += meridional*np.sin(6.*np.deg2rad(wind_latitude))[None]
    if 'latitude_field' in cfg:
        # K3: the zonal (east) and meridional (south) components above are local-frame values; turn them
        # into map x/z components with north = grad(phi). Done before the coastal transport, which is
        # already expressed on the map axes.
        wind_x, wind_z = _climate_frame_wind(wind_x, wind_z, context, cfg)
    transport_max = options.get('seasonal_coastal_transport_max_m_s', 0.)
    transport_options = {}
    coastal_transport = {}
    if transport_max > 0.:
        from terrain_pipeline.game_coastal_transport import COASTAL_TRANSPORT_VERSION, warm_land_transport
        planet = cfg.get('geometry') == 'planet'
        row_cos = row_metric(context['bed_m'].shape, context['first_xz_m'], context['spacing_m'], cfg)[0] if planet else None
        transport_options['monthly_evaporation_wind_speed_m_s'] = np.hypot(wind_x, wind_z)
        wind_x = np.broadcast_to(wind_x, temperature.shape).copy()
        for month in range(12):
            warming = options['land_season_amplitude_c'] * phase[month] * hemisphere
            east, south = warm_land_transport(warming, context['ocean_mask'], context['spacing_m'],
                                              transport_max, periodic_x=planet, row_cos=row_cos)
            wind_x[month] += east
            wind_z[month] += south
        coastal_transport['seasonal_coastal_transport'] = dict(version=COASTAL_TRANSPORT_VERSION,
                                                               max_speed_m_s=transport_max)
    solve_started = time.perf_counter()
    partition_arguments = {}
    if 'partition' in cfg:
        macro_metric = row_metric(context['bed_m'].shape, context['first_xz_m'], context['spacing_m'], cfg)
        partition_arguments = dict(periodic_x=cfg.get('geometry') == 'planet',
            partition=dict(max_tile_cells=cfg['partition']['max_tile_macro_cells'],
                           tolerance=cfg['partition']['tolerance'], max_sweeps=cfg['partition']['max_sweeps'],
                           **({'solver': cfg['partition']['solver']} if 'solver' in cfg['partition'] else {})))
        if macro_metric is not None:
            partition_arguments.update(row_width_factor=macro_metric[0], face_width_factor=macro_metric[1])
    smoothing = options.get('orographic_smoothing_m', 0.)
    lift_bed = _orographic_bed(context['bed_m'], context['ocean_mask'], context['spacing_m'], smoothing,
                               periodic_x=cfg.get('geometry') == 'planet')
    exterior_water = (_exterior_water_columns(context, cfg) if options.get('exterior_water_mode') == 'pressure-belts'
                      else options['exterior_water_kg_m2'])
    rain = solve_diagnostic_monthly_rain(lift_bed, context['ocean_mask'], temperature, wind_x, wind_z,
        spacing_m=context['spacing_m'], exterior_water_kg_m2=exterior_water,
        open_faces=options['open_faces'], background_rain_rate_s_inv=options['background_rain_rate_s_inv'],
        lift_scale_m=options['lift_scale_m'],
        max_orographic_rate_s_inv=options.get('max_orographic_rate_s_inv'),
        land_recycling_fraction=options.get('land_recycling_fraction', 0.),
        **({'land_recycling_tolerance': options['land_recycling_tolerance']}
           if 'land_recycling_tolerance' in options else {}),
        evaporation_gustiness_m_s=options.get('evaporation_gustiness_m_s', 0.), **transport_options, **partition_arguments,
        **({} if month_days is MONTH_DAYS else dict(month_days=month_days)))
    rain['metadata'].update(coastal_transport)
    if smoothing:
        rain['metadata']['orographic_height'] = dict(
            sigma_m=smoothing, source='Gaussian-smoothed positive terrain for lift only; sea level fixed')
    if shift:
        rain['metadata']['seasonal_wind_belt_shift'] = dict(
            amplitude_deg=shift, rule='effective latitude = latitude - amplitude * monthly phase * cos(latitude)^2')
    solve_seconds = time.perf_counter()-solve_started
    arrays = {}
    for key in ('monthly_temperature_c','monthly_precipitation_mm','monthly_wind_x_m_s','monthly_wind_z_m_s'):
        arrays[key] = _resample(rain['arrays'][key], bed.shape, context['factor']).astype(np.float32)
    coarse_height = _resample(np.maximum(context['bed_m'],0.), bed.shape, context['factor'])
    arrays['monthly_temperature_c'] -= (options['lapse_rate_c_per_m']*(np.maximum(bed,0.)-coarse_height)*(~ocean))[None]
    latitude, longitude = spatial_fields(bed.shape,source['first_xz_m'],source['spacing_m'],cfg)
    arrays.update(latitude_deg=latitude.astype(np.float32), longitude_deg=longitude.astype(np.float32),
        ocean_mask=ocean, valid_mask=np.ones(bed.shape,bool))
    evaporation = None
    if options.get('pet_method'):
        # K6: FAO-56 Penman-Monteith land PET and Penman open-water evaporation from one set of inputs.
        from terrain_pipeline.climate_evaporation import monthly_evaporation
        evaporation = monthly_evaporation(arrays['monthly_temperature_c'],arrays['monthly_precipitation_mm'],
            arrays['monthly_wind_x_m_s'],arrays['monthly_wind_z_m_s'],bed,latitude,
            parameters_override=options.get('pet_parameters'),
            **({} if planet_cfg is None else dict(month_days=month_days,planet=planet_cfg)))
        pet = evaporation['potential_et_mm'] if options.get('growing_season_biomes') else None
    else:
        pet = (_thornthwaite_pet(arrays['monthly_temperature_c'].astype(float),latitude)
               if options.get('growing_season_biomes') else None)
    biome = biome_from_climate_and_terrain(arrays['monthly_temperature_c'],arrays['monthly_precipitation_mm'],
        bed,source['spacing_m'],ocean_mask=ocean,
        growing_season_pet_mm=pet)
    # Names are obtainable from the stable metadata table; avoid a large native
    # Unicode copy. All actual hydrology parameters are published and consumed.
    for key in ('biome_id','biome_override_reason','soil_capacity_mm','infiltration_fraction',
                'quickflow_fraction','et_fraction','slope_deg','water_evidence_wetland_mask'):
        arrays[key] = biome['arrays'][key]
    biome_metadata = biome['metadata']
    if options.get('growing_season_biomes'):
        biome_metadata['game_aridity_rule'] = 'Growing months >=5 C; P/PET <0.2 arid, <0.5 semi-arid; two wet months allow tropical savanna'
    del biome
    land = ~ocean
    if pet is None:
        pet = (evaporation['potential_et_mm'] if evaporation is not None
               else _thornthwaite_pet(arrays['monthly_temperature_c'].astype(float),latitude))
    pet[:,ocean] = 0.
    if evaporation is not None:
        # Open-water evaporation of lakes and river surfaces (land cells); the sea belongs to the atmosphere.
        evaporation['open_water_evaporation_mm'][:,ocean] = 0.
        arrays['monthly_open_water_evaporation_mm'] = evaporation['open_water_evaporation_mm']
    snow = None
    liquid = arrays['monthly_precipitation_mm']
    if cfg.get('snow_ice', {}).get('enabled'):
        snow = _diagnostic_snow_year(arrays['monthly_temperature_c'],arrays['monthly_precipitation_mm'],
            ocean,cfg['snow_ice'],diagnostic_directory,month_days=None if month_days is MONTH_DAYS else month_days)
        arrays.update(snow['arrays'])
        # The sole handoff: replace P, never add rain or melt a second time.
        liquid = arrays['monthly_liquid_water_input_to_bucket_mm']
    bucket, bucket_residual = _monthly_land_bucket(liquid,pet,arrays,land)
    arrays.update(bucket)
    arrays['monthly_pet_mm'] = pet
    arrays['monthly_routed_volume_m3'] = np.empty((12,*bed.shape),dtype=np.float64)
    outlet = receiver < 0
    monthly_input, monthly_outlet, monthly_marine_outlet = [], [], []
    for month in range(12):
        local = bucket['monthly_runoff_mm'][month]*(cell_area/1000.)
        routed = accumulate_graph(receiver,order,local)
        arrays['monthly_routed_volume_m3'][month] = routed
        monthly_input.append(float(local.sum()))
        monthly_outlet.append(float(routed.ravel()[outlet].sum()))
        monthly_marine_outlet.append(float(routed.ravel()[outlet & ocean.ravel()].sum()))
    seconds = month_days[:,None,None]*86400.
    arrays['monthly_discharge_m3_s'] = arrays['monthly_routed_volume_m3']/seconds
    arrays.update(receiver=receiver.reshape(bed.shape),drainage_area_m2=drainage_area,
        precipitation_mm_yr=arrays['monthly_precipitation_mm'].astype(float).sum(axis=0),
        temperature_c=np.sum(arrays['monthly_temperature_c']*month_days[:,None,None],axis=0)/year_days)
    # These ledgers are recomputed from actual published native depths, separately
    # from the coarse atmosphere's water budget (different stock ownership).
    if snow is None:
        land_p = np.where(land[None],arrays['monthly_precipitation_mm'],0.).astype(float)
        storage_change = np.diff(bucket['monthly_soil_water_mm'],axis=0,prepend=np.zeros((1,*bed.shape)))
        if native_metric is None:
            water_residual = ((land_p-bucket['monthly_actual_et_mm']-bucket['monthly_runoff_mm']-storage_change).sum(axis=(1,2))*cell_area/1000.)
            liquid_totals = land_p.sum(axis=(1,2))*cell_area/1000.
            soil_changes = storage_change.sum(axis=(1,2))*cell_area/1000.
        else:
            water_residual = ((land_p-bucket['monthly_actual_et_mm']-bucket['monthly_runoff_mm']-storage_change)*cell_area).sum(axis=(1,2))/1000.
            liquid_totals = (land_p*cell_area).sum(axis=(1,2))/1000.
            soil_changes = (storage_change*cell_area).sum(axis=(1,2))/1000.
    else:
        # Avoid two redundant native whole-year working arrays on the streaming
        # snow path. These are LIQUID bucket inputs, not original precipitation.
        previous_soil = np.zeros(bed.shape)
        liquid_totals, soil_changes, water_residual = [], [], []
        for month in range(12):
            stock = bucket['monthly_soil_water_mm'][month]
            liquid_totals.append(_volume_m3(liquid[month],cell_area))
            soil_changes.append(_volume_m3(stock-previous_soil,cell_area))
            water_residual.append(_volume_m3(liquid[month]-bucket['monthly_actual_et_mm'][month]-bucket['monthly_runoff_mm'][month]-(stock-previous_soil),cell_area))
            previous_soil = stock
    budgets = dict(atmosphere=rain['budgets'], atmosphere_ledgers=rain['ledgers'],
        land=dict(monthly_precipitation_m3=liquid_totals,
            monthly_actual_et_m3=(bucket['monthly_actual_et_mm'].sum(axis=(1,2))*cell_area/1000. if native_metric is None
                                  else (bucket['monthly_actual_et_mm']*cell_area).sum(axis=(1,2))/1000.),
            monthly_runoff_m3=np.asarray(monthly_input),
            monthly_storage_change_m3=soil_changes,
            monthly_residual_m3=water_residual,maximum_cell_residual_mm=float(bucket_residual.max())),
        routing=dict(monthly_local_input_m3=np.asarray(monthly_input),monthly_terminal_export_m3=np.asarray(monthly_outlet),
            monthly_marine_terminal_export_m3=np.asarray(monthly_marine_outlet),
            monthly_residual_m3=np.asarray(monthly_input)-np.asarray(monthly_outlet)))
    binding = identity(dict(bed_m=bed,ocean_mask=ocean,receiver=receiver,order=order),dict(
        source_identity=source['source_identity'],world_seed=source['world_seed'],
        first_xz_m=list(source['first_xz_m']),spacing_m=float(source['spacing_m']),
        config=cfg,reference_identity=context['reference_identity'],algorithm=_algorithm(cfg)))
    metadata = dict(schema=SCHEMA, algorithm=_algorithm(cfg),status='complete',binding=binding,
        world_seed=source['world_seed'],source_identity=source['source_identity'],plate_identity=source.get('plate_identity'),
        source_process_identity=source.get('source_process_identity'),source_product_path=source.get('source_product_path'),
        terrain_sha256=array_sha256(bed),first_xz_m=list(source['first_xz_m']),spacing_m=float(source['spacing_m']),shape_zx=list(bed.shape),
        macro_grid=dict(first_xz_m=context['first_xz_m'],spacing_m=context['spacing_m'],shape_zx=list(context['bed_m'].shape)),
        config=cfg,reference_identity=context['reference_identity'],
        calendar='noleap365' if month_days is MONTH_DAYS else 'noleap-scaled-%g-day-year' % year_days,
        month_days=month_days.tolist(),
        method='twelve independent 2-D steady moisture solves; biome rules; one initially dry finite land bucket year; saved receiver accumulation',
        convergence=dict(converged=False,joint_iteration=False,history=[],not_applicable=True),
        completion_semantics='complete diagnostic algorithm, not jointly converged ocean-atmosphere physics',
        forcing=dict(temperature='prepared zonal monthly SST reference + air offset + declared hemispheric land season + altitude lapse, no legacy rain read',
            wind='idealized latitude three-cell zonal flow with monthly seasonal modulation and meridional component, X east/Z south flow-to m/s',
            rain='02 default ocean bulk evaporation, zero land atmospheric evaporation; explicit exterior column and boundary; no noise rain'),
        topology_approximation='block mean terrain, majority-area ocean climate mask; narrow straits/islands can vanish; no ocean circulation or fine-sea connectivity claim',
        unresolved_split_ocean_blocks=len(context['unresolved_split_ocean_blocks']),
        downscaling='shared coarse parent bilinear climate depth/wind remap to native cells and one native elevation lapse correction; output spacing is not climate solver resolution; native remap is a separate forcing budget',
        land_water=dict(initial_storage_mm=0.,precipitation_phase='all liquid; no G7 snow/ice simulation',
            pet='existing Thornthwaite temperature/daylength monthly PET, not energy GCM or observational calibration',
            sequence='quickflow and infiltration, availability-limited ET, capacity overflow',
            owner='new diagnostic soil only; never modifies native stocks; atmosphere ocean evaporation is a separate external forcing owner'),
        routing=dict(method='existing drainage.accumulate_graph on source actual receiver/order and uniform source-cell area',
            receiver_sha256=array_sha256(receiver),order_sha256=array_sha256(order),
            cell_area_m2=cell_area if native_metric is None else 'spacing_m**2*cos(latitude) per native row',
            outlets='receiver=-1 terminals; marine subset uses actual source ocean mask; inland terminals retained separately',
            lakes='instantaneous receiver routing, no lake storage/delay or hydrodynamic erosion',default_world_replaced=False),
        classification=biome_metadata,atmosphere=rain['metadata'],
        upstream_metadata_scope='classification and atmosphere records describe standalone upstream modules; world product wiring/capabilities are declared here',
        capability_flags=dict(monthly_steady_rain_field=True,climate_driven_biome=True,finite_land_bucket=True,
            saved_receiver_consumes_runoff=True,joint_monthly_convergence=False,observationally_calibrated=False,
            real_wind_driven_rotating_ocean=False,snow_ice=False),
        costs=dict(wall_seconds=time.perf_counter()-started,cpu_seconds=time.process_time()-cpu,solver_seconds=solve_seconds))
    if 'partition' in cfg:
        metadata['geometry'] = dict(kind=cfg.get('geometry','regional'),radius_m=cfg['radius_m'],
            periodic_x=cfg.get('geometry') == 'planet',
            latitude='reference_latitude_deg - (z - centre_z)/radius (degrees); identical rule on every tile',
            longitude=('planar angle x/radius, not a spherical embedding' if cfg.get('geometry') == 'flat-plane'
                       else 'equirectangular planet longitude, wrapped to [-180, 180)' if cfg.get('geometry') == 'planet'
                       else 'regional equirectangular approximation'),
            area='uniform spacing**2' if native_metric is None else 'spacing**2*cos(latitude) per row')
        metadata['partition'] = rain['metadata']['partition']
        metadata['method'] += '; partitioned coarse moisture solve converged across tile borders'
    if options.get('season_latitude_weighting') == 'sine-latitude':
        metadata['forcing']['season_latitude_weighting'] = (
            'sin(latitude_deg): continuous equatorial zero and opposite hemisphere phase; '
            'same weight for added land-temperature season and meridional wind; '
            'reference SST and zonal-wind modulation unchanged; uncalibrated engineering scenario')
    if shift:
        metadata['forcing']['wind'] += '; zonal belt centres migrate with month and latitude'
    if planet_cfg is not None:
        from terrain_pipeline.climate_latitude import zone_summary
        metadata['planet'] = dict(parameters=planet_cfg, zones=zone_summary(planet_cfg, cfg['rotation_rad_s'], cfg['radius_m']),
            season_amplitude_factor=season_factor, seasonal_wind_belt_shift_deg_effective=shift,
            rule='climate latitude -> equivalent Earth latitude: tropics/polar circles from obliquity, three-cell boundaries from '
                 'rotation*radius (Held & Hou 1980 scaling, Earth-calibrated), warmth from the solar constant (grey body); '
                 'game scenario, not observed')
    if 'latitude_field' in cfg:
        from terrain_pipeline.climate_latitude import latitude_field
        metadata['climate_latitude'] = latitude_field(cfg['latitude_field'], cfg['radius_m']).metadata()
        metadata['geometry']['latitude'] = ('climate latitude field phi(x, z) from latitude_field (seeded, window independent); '
                                            'winds: zonal/meridional components rotated to the map with north = grad(phi)')
        metadata['forcing']['wind'] += '; local north = grad(phi), east = north rotated clockwise'
    state = dict(binding=binding,convergence_history=[])
    if evaporation is not None:
        metadata['land_water']['pet'] = ('FAO-56 Penman-Monteith reference PET from temperature, precipitation-derived cloud/humidity proxy, wind, '
            'elevation and latitude insolation; game scenario, not energy GCM or observational calibration')
        metadata['evaporation'] = evaporation['metadata']
        metadata['method'] += '; one FAO-56 / Penman evaporation scheme for land PET and open-water evaporation'
    if snow is not None:
        budgets['snow_ice'] = snow['annual_budget']
        budgets['land']['input_semantics'] = 'monthly_precipitation_m3 is liquid handoff only, not climate P; combined_land is the full water account'
        budgets['combined_land'] = _combined_snow_land_budget(arrays,snow['annual_budget'],land,cell_area)
        metadata['snow_ice'] = snow['metadata']
        metadata['method'] += '; finite monthly snow/ice phase and degree-day melt before sole liquid bucket handoff'
        metadata['land_water']['precipitation_phase'] = 'finite snow/ice; bucket receives monthly_liquid_water_input_to_bucket_mm only'
        metadata['capability_flags']['snow_ice'] = True
        metadata['state_recovery'] = 'saved calendar-year terminal snow/ice/soil fields and restart; read-only recovery and deterministic one-year regeneration only; no native/multiyear climate resume accepted'
        state['snow_ice'] = snow['state']
        state['soil_water_mm'] = bucket['monthly_soil_water_mm'][-1].copy()
        state['snow_ice_parameters'] = cfg['snow_ice']['parameters']
        state['snow_ice_version'] = snow['metadata']['algorithm']
        arrays['final_soil_water_mm'] = state['soil_water_mm']
    metadata['identity'] = (_diagnostic_stream_identity(arrays,{k:v for k,v in metadata.items() if k != 'costs'})
        if snow is not None and diagnostic_directory is not None else identity(arrays,{k:v for k,v in metadata.items() if k != 'costs'}))
    return dict(arrays=arrays,metadata=metadata,state=state,
        diagnostics=dict(atmosphere=rain['arrays'],context=dict(bed_m=context['bed_m'],ocean_mask=context['ocean_mask'],ocean_fraction=context['ocean_fraction'])),budgets=budgets)


def _diagnostic_snow_year(temperature, precipitation, ocean, config, directory, month_days=None):
    """Run the existing finite snow interface in 12 consecutive single months.

    File-backed preparation never retains the upstream nineteen-field full-year
    archive. This is storage orchestration only; phase/melt physics live in 06.
    """
    from terrain_pipeline.world_environment import diagnostic_snow_ice
    names = ('monthly_liquid_water_input_to_bucket_mm','monthly_snow_swe_mm','monthly_ice_swe_mm',
        'monthly_snow_cover_fraction','monthly_ice_cover_fraction','monthly_snow_depth_m','monthly_ice_thickness_m',
        'monthly_meltwater_mm','monthly_snow_melt_mm','monthly_ice_melt_mm','monthly_sublimation_mm',
        'monthly_snow_to_ice_mm','monthly_snowfall_mm','monthly_rainfall_mm')
    frozen = config.get('frozen_melt')
    step, step_options = diagnostic_snow_ice, {}
    if frozen or month_days is not None:
        # K7: opt-in meltwater for frozen land (sub-monthly temperature spread, steady-state glacier flux). A planet
        # year of another length also takes this path: it equals the kernel above exactly, plus the month lengths.
        from terrain_pipeline.climate_snow_melt import annual_discharge_plan, diagnostic_snow_ice_frozen_melt
        step = diagnostic_snow_ice_frozen_melt
        step_options = dict(temperature_sigma_c=frozen['temperature_sigma_c'] if frozen else 0.)
        if month_days is not None:
            step_options['month_days'] = month_days
    if frozen:
        names = names+('monthly_glacier_discharge_mm',)
        if frozen['glacier_discharge_fraction'] > 0.:
            step_options.update(annual_discharge_plan(temperature,precipitation,ocean,config,frozen,month_days=month_days))
    outputs = {}
    paths = {}
    for name in names:
        if directory is None:
            outputs[name] = np.empty(temperature.shape,dtype=np.float64)
        else:
            path = Path(directory)/(name+'.npy')
            target = np.lib.format.open_memmap(path,mode='w+',dtype=np.float64,shape=temperature.shape)
            target.flush()
            target._mmap.close()
            paths[name] = path
    initial_snow = np.where(ocean,0.,config['initial_snow_swe_mm'])
    initial_ice = np.where(ocean,0.,config['initial_ice_swe_mm'])
    state = dict(snow_swe_mm=initial_snow,ice_swe_mm=initial_ice,next_month=1)
    sums = {name:np.zeros(ocean.shape) for name in
        ('precipitation_mm','liquid_water_input_to_bucket_mm','sublimation_mm','snow_to_ice_mm')
        +(('glacier_discharge_mm',) if frozen else ())}
    metadata = None
    for month in range(12):
        result = step(temperature[month:month+1],precipitation[month:month+1],ocean_mask=ocean,
            initial_snow_swe_mm=state['snow_swe_mm'],initial_ice_swe_mm=state['ice_swe_mm'],
            start_month=state['next_month'],parameters=config['parameters'],**step_options)
        for name in names:
            if directory is None:
                outputs[name][month] = result['arrays'][name][0]
            else:
                target = np.load(paths[name],mmap_mode='r+',allow_pickle=False)
                target[month] = result['arrays'][name][0]
                target.flush()
                target._mmap.close()
        for name in sums:
            sums[name] += result['annual_budget'][name]
        state = result['state']
        metadata = result['metadata']
        del result
    if directory is not None:
        outputs.update({name:np.load(path,mmap_mode='r',allow_pickle=False) for name,path in paths.items()})
    outputs.update(initial_snow_swe_mm=initial_snow,initial_ice_swe_mm=initial_ice,
        final_snow_swe_mm=state['snow_swe_mm'],final_ice_swe_mm=state['ice_swe_mm'])
    annual = dict(sums,initial_snow_swe_mm=initial_snow,initial_ice_swe_mm=initial_ice,
        final_snow_swe_mm=state['snow_swe_mm'],final_ice_swe_mm=state['ice_swe_mm'])
    annual['water_residual_mm'] = (initial_snow+initial_ice+sums['precipitation_mm']
        -sums['liquid_water_input_to_bucket_mm']-sums['sublimation_mm']-state['snow_swe_mm']-state['ice_swe_mm'])
    metadata = dict(metadata,status='connected-game-diagnostic-not-default',start_month=1,month_count=12,
        budget_interval='one January-December calendar year',
        orchestration='12 calls to the unchanged finite monthly snow interface with exact terminal stocks passed forward',
        storage='monthly selected fields streamed to files' if directory is not None else 'in-memory selected fields')
    # Storage layout is not part of the scientific identity.
    metadata.pop('storage')
    return dict(arrays=outputs,state=state,annual_budget=annual,metadata=metadata)


def _combined_snow_land_budget(arrays, snow_budget, land, cell_area):
    """Original P + initial frozen stocks = ET+R+final soil/snow/ice+sub."""
    previous_soil = np.zeros(land.shape)
    previous_snow = snow_budget['initial_snow_swe_mm']
    previous_ice = snow_budget['initial_ice_swe_mm']
    names = ('precipitation_m3','actual_et_m3','runoff_m3','sublimation_m3',
        'soil_storage_change_m3','snow_storage_change_m3','ice_storage_change_m3','residual_m3')
    records = {name:[] for name in names}
    max_residual = 0.
    scale = cell_area/1000.
    for month in range(12):
        p = np.where(land,arrays['monthly_precipitation_mm'][month],0.).astype(float)
        et = arrays['monthly_actual_et_mm'][month]
        runoff = arrays['monthly_runoff_mm'][month]
        sub = arrays['monthly_sublimation_mm'][month]
        soil = arrays['monthly_soil_water_mm'][month]
        snow = arrays['monthly_snow_swe_mm'][month]
        ice = arrays['monthly_ice_swe_mm'][month]
        ds, dn, di = soil-previous_soil, snow-previous_snow, ice-previous_ice
        residual = p-et-runoff-sub-ds-dn-di
        max_residual = max(max_residual,float(np.max(abs(residual))))
        for name,value in zip(names,(p,et,runoff,sub,ds,dn,di,residual)):
            records[name].append(_scaled_sum(value,scale))
        previous_soil,previous_snow,previous_ice = soil,snow,ice
    annual_residual = (snow_budget['precipitation_mm']+snow_budget['initial_snow_swe_mm']+snow_budget['initial_ice_swe_mm']
        -arrays['monthly_actual_et_mm'].sum(axis=0)-arrays['monthly_runoff_mm'].sum(axis=0)
        -snow_budget['sublimation_mm']-arrays['monthly_soil_water_mm'][-1]
        -snow_budget['final_snow_swe_mm']-snow_budget['final_ice_swe_mm'])
    return dict(formula='P + initial_snow + initial_ice = ET + runoff + final_soil + final_snow + final_ice + sublimation; initial soil = 0',
        units='m3',monthly={name:np.asarray(value) for name,value in records.items()},
        annual={name:float(sum(value)) for name,value in records.items()},
        initial_snow_m3=_scaled_sum(snow_budget['initial_snow_swe_mm'],scale),
        initial_ice_m3=_scaled_sum(snow_budget['initial_ice_swe_mm'],scale),
        final_soil_m3=_scaled_sum(arrays['monthly_soil_water_mm'][-1],scale),
        final_snow_m3=_scaled_sum(snow_budget['final_snow_swe_mm'],scale),
        final_ice_m3=_scaled_sum(snow_budget['final_ice_swe_mm'],scale),
        maximum_monthly_cell_residual_mm=max_residual,
        maximum_annual_cell_residual_mm=float(np.max(abs(annual_residual))),
        annual_residual_m3=_scaled_sum(annual_residual,scale))


def _diagnostic_stream_identity(arrays, metadata):
    """Same common bundle identity, releasing each file mapping after hashing."""
    from terrain_pipeline.common_infra import json_sha256
    # Drop pages read during the coupled account before the publication phase.
    for name,value in list(arrays.items()):
        if isinstance(value,np.memmap):
            path = value.filename
            value._mmap.close()
            arrays[name] = np.load(path,mmap_mode='r',allow_pickle=False)
    hashes = {}
    for name in sorted(arrays):
        value = arrays[name]
        hashes[name] = array_sha256(value)
        if isinstance(value,np.memmap):
            path = value.filename
            value._mmap.close()
            arrays[name] = np.load(path,mmap_mode='r',allow_pickle=False)
    return json_sha256(dict(metadata=metadata,arrays=hashes))
