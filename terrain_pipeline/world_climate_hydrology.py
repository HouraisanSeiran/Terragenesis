"""Monthly snow/glacier handoff, land runoff and routed water accounts."""
import numpy as np
from terrain_pipeline import world_climate as climate
from terrain_pipeline.world_environment import diagnostic_snow_ice
from terrain_pipeline.drainage import accumulate_graph
from terrain_pipeline.common_infra import array_sha256
MONTH_DAYS = np.array([31,28,31,30,31,30,31,31,30,31,30,31])
PARAMETERS = ('soil_capacity_mm','infiltration_fraction','quickflow_fraction','et_fraction')
FLUXES = ('rain_water_m3','snow_melt_water_m3','ice_melt_water_m3')

def _edge_max(value):
    return float(max(np.max(value[...,0,:]), np.max(value[...,-1,:]),
                     np.max(value[...,:,0]), np.max(value[...,:,-1])))


def compute_year(source, prepared, view, cfg, diagnostic_snow_parameters, glacier_snow_config, arrays, work):
    from terrain_pipeline.world_glacier import generate_climate_slope_glacier
    shape = source['elevation_m'].shape
    monthly_shape = (12,*shape)
    area = climate.cell_area_m2(shape, source['first_xz_m'], source['spacing_m'],
                               view.metadata['config'])
    def volume_m3(depth):
        return float(np.sum(depth * area) / 1000.)
    land = ~source['ocean_mask']
    def monthly(name):
        value = np.lib.format.open_memmap(work/(name+'.npy'),mode='w+',dtype=np.float64,shape=monthly_shape)
        arrays[name] = value
        return value
    liquid = monthly('monthly_liquid_input_mm')
    snow_stock = monthly('monthly_snow_swe_mm')
    ice_stock = monthly('monthly_ice_swe_mm')
    sublimation = monthly('monthly_sublimation_mm')
    snow, ice = np.zeros(shape), np.zeros(shape)
    diagnostic_metadata = None
    # No precomputed climate runoff/ET/soil fields are read.
    precipitation_totals = np.zeros(12)
    for month in range(12):
        forcing = view.query(['monthly_temperature_c','monthly_precipitation_mm'],months=[month+1])['arrays']
        t, p = forcing['monthly_temperature_c'], forcing['monthly_precipitation_mm']
        result = diagnostic_snow_ice(t,p,ocean_mask=source['ocean_mask'],
            initial_snow_swe_mm=snow,initial_ice_swe_mm=ice,start_month=month+1,
            parameters=diagnostic_snow_parameters)
        a = result['arrays']
        liquid[month] = a['monthly_liquid_water_input_to_bucket_mm'][0]
        snow_stock[month] = a['monthly_snow_swe_mm'][0]
        ice_stock[month] = a['monthly_ice_swe_mm'][0]
        sublimation[month] = a['monthly_sublimation_mm'][0]
        snow,ice = result['state']['snow_swe_mm'],result['state']['ice_swe_mm']
        precipitation_totals[month] = volume_m3(np.where(land, p[0], 0.).astype(np.float64))
        diagnostic_metadata = result['metadata']
    initial_ice = np.zeros(shape)
    region_records = []
    for region in prepared:
        z0,x0,z1,x1 = region['window_zx']; sl = np.s_[z0:z1,x0:x1]
        forcing = view.query(['monthly_temperature_c','monthly_precipitation_mm'],window=region['window_zx'])['arrays']
        geometry = dict(bed_m=source['elevation_m'][sl],ice_thickness_m=region['initial_h'],
            dx_m=source['spacing_m'],dz_m=source['spacing_m'],
            origin_xz_m=[source['first_xz_m'][0]+x0*source['spacing_m'],source['first_xz_m'][1]+z0*source['spacing_m']],
            source_identity=source['source_identity'],terrain_identity=source['source_identity'])
        result = generate_climate_slope_glacier(geometry,forcing['monthly_temperature_c'],
            forcing['monthly_precipitation_mm'],state=None,target_years=1,
            snow_config=glacier_snow_config,config=cfg,export_monthly=True)
        meta, export = result['metadata'],result.get('monthly_export',{})
        if (meta.get('completed') is not True or meta.get('completed_years') != 1
                or export.get('start_month_index') != 0 or export.get('stop_month_index') != 12
                or not np.array_equal(export.get('year'), np.ones(12,int))
                or not np.array_equal(export.get('month'),np.arange(1,13))):
            raise ValueError('Incomplete dynamic glacier year/month export; refusing publication')
        for name in (*FLUXES,'snow_water_m','ice_thickness_m'):
            value = np.asarray(export[name])
            if value.shape != (12,z1-z0,x1-x0) or not np.isfinite(value).all() or np.any(value < 0):
                raise ValueError('Invalid native monthly glacier export')
        if _edge_max(export['ice_thickness_m']) != 0 or result['ledger']['boundary_ice_out_m3'] != 0:
            raise ValueError('Dynamic ice reaches closed boundary; report upstream, never crop/delete ice')
        rho = meta['parameters']['ice_density_kg_m3']
        initial_ice[sl] = region['initial_h']*rho
        # SOLE replacement: old cumulative/pending/melt stocks never enter.
        liquid[:,sl[0],sl[1]] = sum(export[k] for k in FLUXES)*1000./area
        snow_stock[:,sl[0],sl[1]] = export['snow_water_m']*1000.
        ice_stock[:,sl[0],sl[1]] = export['ice_thickness_m']*rho
        sublimation[:,sl[0],sl[1]] = 0.
        experiment = dict(old_identity=region['old_identity'],window_zx=region['window_zx'],
            initial_H_sha256=array_sha256(region['initial_h']),new_climate_identity=view.metadata['identity'],
            source_identity=source['source_identity'],native_model_identity=meta['model_identity'])
        region_records.append(dict(binding=experiment,metadata=meta,ledger=result['ledger']))
    native = view.query([*PARAMETERS,'monthly_pet_mm'])['arrays']
    bucket,residual = climate._monthly_land_bucket(liquid,native['monthly_pet_mm'],native,land)
    for name,value in bucket.items():
        np.save(work/(name+'.npy'),value,allow_pickle=False)
    volume = monthly('monthly_routed_volume_m3')
    discharge = monthly('monthly_discharge_m3_s')
    surface = dict(monthly_liquid_input_m3=[],monthly_actual_et_m3=[],monthly_runoff_m3=[],monthly_soil_change_m3=[],monthly_residual_m3=[],maximum_cell_residual_mm=float(residual.max()))
    snow_budget = dict(monthly_precipitation_m3=precipitation_totals.tolist(),monthly_liquid_m3=[],monthly_sublimation_m3=[],monthly_storage_change_m3=[],monthly_residual_m3=[])
    routing = dict(monthly_local_input_m3=[],monthly_terminal_export_m3=[],monthly_residual_m3=[])
    previous_soil = np.zeros(shape)
    previous_snowice = initial_ice
    terminals = np.asarray(source['receiver']).ravel() < 0
    for month in range(12):
        local = bucket['monthly_runoff_mm'][month]*area/1000.
        volume[month] = accumulate_graph(np.asarray(source['receiver'],np.int64).ravel(),source['order'],local)
        discharge[month] = volume[month]/(MONTH_DAYS[month]*86400.)
        liq = volume_m3(np.where(land, liquid[month], 0.))
        et = volume_m3(bucket['monthly_actual_et_mm'][month])
        runoff = float(local.sum())
        stock = bucket['monthly_soil_water_mm'][month]
        delta = volume_m3(stock-previous_soil)
        previous_soil = stock
        for key,value in zip(('monthly_liquid_input_m3','monthly_actual_et_m3','monthly_runoff_m3','monthly_soil_change_m3','monthly_residual_m3'),(liq,et,runoff,delta,liq-et-runoff-delta)):
            surface[key].append(value)
        snowice = snow_stock[month]+ice_stock[month]
        change = volume_m3(snowice-previous_snowice)
        previous_snowice = snowice
        sub = volume_m3(sublimation[month])
        for key,value in zip(('monthly_liquid_m3','monthly_sublimation_m3','monthly_storage_change_m3','monthly_residual_m3'),(liq,sub,change,float(precipitation_totals[month]-liq-sub-change))):
            snow_budget[key].append(value)
        terminal = float(volume[month].ravel()[terminals].sum())
        for key,value in zip(routing,(runoff,terminal,runoff-terminal)):
            routing[key].append(value)
    for account, scale in ((surface, surface['monthly_liquid_input_m3']),
                           (snow_budget, precipitation_totals+volume_m3(initial_ice)),
                           (routing, routing['monthly_local_input_m3'])):
        errors = np.asarray(account['monthly_residual_m3'])
        if not np.isfinite(errors).all() or np.any(abs(errors) > 1.e-8*np.maximum(np.asarray(scale),1.)):
            raise ValueError('Water account failed; refusing publication')
    return dict(shape=shape, area=area, initial_ice=initial_ice, snow_stock=snow_stock, ice_stock=ice_stock, bucket=bucket, region_records=region_records, diagnostic_metadata=diagnostic_metadata, precipitation_totals=precipitation_totals, surface=surface, snow_budget=snow_budget, routing=routing)
