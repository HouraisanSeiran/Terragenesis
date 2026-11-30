"""Read-only transfer of a prepared parent climate onto known native terrain.

This adapter changes forcing support and applies a terrain lapse difference.
It does not run another ocean/atmosphere solve or create native water stocks.
"""
from __future__ import annotations

import numpy as np
from scipy.ndimage import map_coordinates

from terrain_pipeline import world_climate
from terrain_pipeline.climate_classification import classify_climate, monsoon_diagnostics
from terrain_pipeline.common_infra import array_sha256, identity

VERSION = 'saved-parent-climate-native-terrain-1'
MONTHLY_FIELDS = ('monthly_temperature_c','monthly_precipitation_mm',
    'monthly_wind_x_m_s','monthly_wind_z_m_s','monthly_sea_temperature_c',
    'monthly_current_x_m_s','monthly_current_z_m_s')


def climate_for_terrain(product, parent_source, native_source):
    """Sample saved forcing; validate both source bindings before interpolation.

    ``parent_source`` is the authoritative terrain used to prepare ``product``.
    ``native_source`` supplies actual elevation, ocean mask, seed, plate, metric
    grid and immutable terrain source identity. Both follow world_climate's
    source contract. Coordinates must lie inside the parent's cell centres.
    Newly resolved wet support cannot invent subgrid currents or SST.
    """
    loaded = world_climate.query_climate(product,fields=MONTHLY_FIELDS+('ocean_mask',))
    m,a = loaded['metadata'],loaded['arrays']
    cfg = world_climate._config(m['config'])
    parent_bed,parent_ocean = world_climate._source(parent_source,cfg)
    bed,ocean = world_climate._source(native_source,cfg)
    if (m['source_identity'] != parent_source['source_identity'] or
            m['terrain_sha256'] != array_sha256(parent_bed) or
            m['shape_zx'] != list(parent_bed.shape) or
            m['first_xz_m'] != list(parent_source['first_xz_m']) or
            m['spacing_m'] != parent_source['spacing_m'] or
            not np.array_equal(a['ocean_mask'],parent_ocean)):
        raise ValueError('Prepared climate differs from authoritative parent terrain/grid')
    for source in (parent_source,native_source):
        if (source['world_seed'] != m['world_seed'] or
                source.get('plate_identity') != m['plate_identity']):
            raise ValueError('Native climate transfer seed/plate differs from prepared parent')
    x = native_source['first_xz_m'][0]+np.arange(bed.shape[1])*native_source['spacing_m']
    z = native_source['first_xz_m'][1]+np.arange(bed.shape[0])*native_source['spacing_m']
    columns = (x-m['first_xz_m'][0])/m['spacing_m']
    rows = (z-m['first_xz_m'][1])/m['spacing_m']
    if (columns.min() < 0 or rows.min() < 0 or columns.max() > parent_bed.shape[1]-1 or
            rows.max() > parent_bed.shape[0]-1):
        raise ValueError('Native terrain lies outside prepared climate parent support')
    zz,xx = np.meshgrid(rows,columns,indexing='ij')
    def sample(value,order=1):
        if value.ndim == 3:
            return np.stack([sample(month,order) for month in value])
        return map_coordinates(np.asarray(value),[zz,xx],order=order,mode='nearest',prefilter=False)
    arrays = {key:sample(a[key]).astype(np.float32) for key in MONTHLY_FIELDS[:4]}
    # The parent already includes macro -> world terrain adjustment. Apply
    # only world -> native height difference, once, at this separate seam.
    lapse = cfg['atmosphere'].get('lapse_rate_c_per_m',.0065)
    parent_height = sample(np.maximum(parent_bed,0.)*(~parent_ocean))
    delta = lapse*(np.maximum(bed,0.)*(~ocean)-parent_height)
    arrays['monthly_temperature_c'] -= delta[None]
    marine_support = ocean & sample(parent_ocean.astype(np.uint8),order=0).astype(bool)
    for key in MONTHLY_FIELDS[4:]:
        arrays[key] = np.where(marine_support[None],sample(a[key],order=0),np.nan).astype(np.float32)
    latitude,longitude = world_climate.spatial_fields(bed.shape,native_source['first_xz_m'],native_source['spacing_m'],cfg)
    arrays.update(latitude_deg=latitude.astype(np.float32),longitude_deg=longitude.astype(np.float32),
        ocean_mask=ocean,marine_forcing_valid_mask=marine_support,valid_mask=np.ones(bed.shape,bool))
    classified = classify_climate(arrays['monthly_temperature_c'],arrays['monthly_precipitation_mm'],latitude,ocean_mask=ocean)
    arrays.update(classified['arrays'])
    monsoon = monsoon_diagnostics(arrays['monthly_precipitation_mm'],arrays['monthly_wind_x_m_s'],
        arrays['monthly_wind_z_m_s'],latitude,valid_mask=~ocean)
    arrays.update(monsoon['arrays'])
    days = world_climate.MONTH_DAYS[:,None,None]
    for target,monthly in (('temperature_c','monthly_temperature_c'),('wind_x_m_s','monthly_wind_x_m_s'),
                           ('wind_z_m_s','monthly_wind_z_m_s'),('sea_temperature_c','monthly_sea_temperature_c')):
        arrays[target] = np.sum(arrays[monthly]*days,axis=0)/365.
    metadata = dict(algorithm=VERSION,status='complete' if np.all(~ocean|marine_support) else 'partial-marine-support',
        parent_climate_identity=m['identity'],reference_identity=m['reference_identity'],
        source_identity=native_source['source_identity'],plate_identity=m['plate_identity'],world_seed=m['world_seed'],
        terrain_sha256=array_sha256(bed),first_xz_m=list(native_source['first_xz_m']),
        spacing_m=float(native_source['spacing_m']),shape_zx=list(bed.shape),
        calendar=m['calendar'],semantics=m['semantics'],spatial_context=m['spatial_context'],
        macro_grid=m['macro_grid'],classification=classified['metadata'],monsoon=monsoon['metadata'],
        new_sst_replaces_legacy_prior_feedback=True,climate_state_role='forcing-scenario-not-native-stock-owner',
        unresolved_marine_cells=int(np.count_nonzero(ocean&~marine_support)),
        downscaling='saved parent bilinear T/P/wind; one parent-to-native lapse difference; nearest supported marine fields; no finer ocean/atmosphere dynamics')
    # Class legends use JSON object keys; keep the published forcing metadata
    # stable through actual JSON save/read, as the parent product does.
    import json
    metadata = json.loads(json.dumps(metadata,allow_nan=False))
    metadata['identity'] = identity(arrays,metadata)
    return dict(arrays=arrays,metadata=metadata)
