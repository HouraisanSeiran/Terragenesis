"""Versioned adapter over the existing regional delta libraries.

Preparation reads only admitted same-world native tiles. Geometry proposes
finite donor requests; only debited packets initialize the physical stocks.
The graph owns solid and the prism owns water/salt on one common bed.
"""
from copy import deepcopy
from dataclasses import asdict
import hashlib
import json

import numpy as np
from scipy.ndimage import binary_propagation, map_coordinates

from terrain_pipeline.common_infra import identity

BACKEND='regional-existing-delta-v1'


def dependency_request(source,candidate,config):
    size=float(config.get('coast_region_size_m',24000.))
    if not np.isfinite(size) or not 1200.<=size<=25600.:
        raise ValueError('regional coast extent must remain within existing bounded native work')
    center=np.asarray(candidate['location_xz_m'],float)
    low=center-size/2
    high=center+size/2
    settings=config.get('coast_regions',{}).get(candidate['id'])
    if settings is not None:
        from terrain_pipeline.delta_network_site import SiteSpec,local_to_world
        spec=SiteSpec(**settings['site'])
        u=np.array([spec.u0_m,spec.u0_m+spec.nu*spec.spacing_m])
        v=np.array([spec.v0_m,spec.v0_m+spec.nv*spec.spacing_m])
        uu,vv=np.meshgrid(u,v,indexing='ij')
        x,z=local_to_world(spec,uu,vv)
        low=np.array([x.min(),z.min()]);high=np.array([x.max(),z.max()])
    first=np.floor(low/15360.).astype(int)
    last=np.floor(high/15360.).astype(int)
    tiles=[[x,z] for z in range(first[1],last[1]+1) for x in range(first[0],last[0]+1)]
    return dict(schema='world-coast-regional-dependency-v1',backend=BACKEND,
        candidate_id=candidate['id'],source_identity=source['source_identity'],
        parent_terrain_revision=source['parent_terrain_revision'],plate_identity=source['plate_identity'],
        world_seed=source['world_seed'],bounds_xz_m=[low.tolist(),high.tolist()],required_tiles=tiles,
        required_preparation='explicit same-candidate site, plate path, geology fraction, graph and physical parameters')


def preparation_revision(source,candidates,plate_path,config):
    """Derive an explicit public recipe from saved final routing and materials.

    These are engineering settings, not measured sediment or historical supply.
    The single-cadence physical admission must be measured before annual use.
    """
    from terrain_pipeline.coastal_marine_base import MarineBaseParameters
    from terrain_pipeline.delta_network_morphology import PlainParameters
    from terrain_pipeline.coastal_delta_hydraulic_capacity import HydraulicCapacityRule
    from terrain_pipeline.coastal_marine_sediment import MarineConfig
    from terrain_pipeline.environment_processes import COASTAL_EXCHANGE_PARAMETERS
    regions={}
    shape=np.asarray(source['elevation_m']).shape
    rec=np.asarray(source['receiver']).ravel()
    depth_field=source.get('hydraulic_depth_m')
    if depth_field is None:
        from types import SimpleNamespace
        from terrain_pipeline.world_process_hydrology import representative_hydraulics
        mesh=SimpleNamespace(**{key:np.asarray(source['routing_mesh_'+key]) for key in
            ('node_x_m','node_z_m','indptr','indices','edge_length_m')},shape=shape,spacing_m=source['spacing_m'])
        depth_field=representative_hydraulics(source['elevation_m'],source['receiver'],
            source['discharge_m3_s'],mesh)['depth_m']
    for candidate in candidates:
        if candidate['kind']!='coast':
            continue
        node=int(candidate['node']);row,col=divmod(node,shape[1])
        target=int(rec[node])
        if target<0:
            continue
        tr,tc=divmod(target,shape[1])
        alpha=float(np.degrees(np.arctan2(tr-row,tc-col)))
        porosity=float(np.asarray(source['porosity']).ravel()[node])
        discharge=float(np.asarray(source['discharge_m3_s']).ravel()[node])
        depth=float(np.asarray(depth_field).ravel()[node])
        if discharge<=0 or depth<=0:
            continue
        erodibility=float(np.asarray(source['erodibility']).ravel()[node])
        wind=np.array([float(np.asarray(source.get(key,np.zeros(shape))).ravel()[node])
            for key in ('wind_x_m_s','wind_z_m_s')])
        angle=np.radians(alpha)
        model_wind=np.array([wind@np.array([np.sin(angle),-np.cos(angle)]),
            wind@np.array([np.cos(angle),np.sin(angle)])])
        direction=np.zeros(2);axis=int(np.argmax(abs(model_wind)))
        direction[axis]=1. if model_wind[axis]>=0 else -1.
        marine=asdict(MarineConfig(sea_level_m=config.get('mean_sea_level_m',0.),
            tide_amplitude_m=config.get('tide_amplitude_m',1.),tide_period_s=config.get('tide_period_s',44712.),
            wave_height_m=.016*float(wind@wind)/9.80665,wave_direction_xz=tuple(direction),
            transport_rate_s=1./COASTAL_EXCHANGE_PARAMETERS['wave_transfer_timescale_s'],
            entrainment_rate_s=erodibility/COASTAL_EXCHANGE_PARAMETERS['wave_transfer_timescale_s'],
            material_source='actual parent erodibility; existing one-day coastal transfer proxy; unknown grain size, no invented sand or settling velocity'))
        plain=asdict(PlainParameters())
        for name in ('catchment_km2','denudation_m','delivery_fraction','porosity'):
            plain.pop(name)
        settings=dict(site=dict(anchor_world_m=candidate['location_xz_m'],alpha_deg=alpha,
            u0_m=-12000.,v0_m=-12000.,nu=240,nv=240,spacing_m=100.),
            plate_path=str(plate_path),deposit_porosity=porosity,geology_fraction=1.,
            base_parameters=asdict(MarineBaseParameters()),plain_parameters=plain,
            graph_parameters=dict(apex_u=0.),
            hydraulic=dict(upstream_stage_limit_m=float(np.asarray(source['elevation_m']).ravel()[node])+depth),
            capacity_rule=asdict(HydraulicCapacityRule(sediment_erodibility_m_s_pa=1e-6*erodibility,
                material_provenance='actual parent erodibility times existing uncalibrated 1e-6 m/s/Pa coefficient')),
            marine=marine,
            control_spacing_m=1000.,geometry_tolerance_m=10.,
            admitted_event_seconds=float(config.get('time_quantum_s',900.)),
            provenance=dict(schema='source-derived-regional-coast-recipe-v1',
                source_identity=source['source_identity'],parent_terrain_revision=source['parent_terrain_revision'],
                plate_identity=source['plate_identity'],world_seed=source['world_seed'],
                design_discharge_m3_s=discharge,hydraulic_depth_m=depth,
                orientation='actual saved receiver vector',deposit_porosity='actual inlet parent material',
                actual_erodibility=erodibility,wind_world_xz_m_s=wind.tolist(),wind_model_xz_m_s=model_wind.tolist(),
                wave_direction='dominant cardinal model axis of actual world wind; existing marine-kernel restriction',
                geological_supply='finite actual loose parent allocation; no inferred denudation history',
                physical_admission='one canonical event; annual interval remains pending calibration'))
        regions[candidate['id']]=settings
    return dict(schema='world-coast-backend-revision-v1',backend=BACKEND,regions=regions)


def _plate_context(path,x,z,source):
    """Read verified Dream skeleton fields without importing the calling app."""
    from terrain_pipeline.common_infra import json_sha256
    with np.load(path,allow_pickle=False) as archive:
        manifest=json.loads(archive['manifest_json'].item())
        if manifest.get('schema')!='dream-world-skeleton-plate-v1':
            raise ValueError('regional tectonic source must be the actual Dream skeleton')
        unsigned={key:value for key,value in manifest.items() if key!='identity'}
        if manifest.get('identity')!=source['plate_identity'] or json_sha256(unsigned)!=manifest['identity']:
            raise ValueError('regional tectonic source identity differs')
        cfg=manifest['config']
        if cfg['world_seed']!=source['world_seed']:
            raise ValueError('regional tectonic source world seed differs')
        result={}
        for name in ('continental_fraction','crust_thickness_m'):
            key='final/'+name;field=np.asarray(archive[key])
            if hashlib.sha256(np.ascontiguousarray(field).tobytes()).hexdigest()!=manifest['arrays'][key]['sha256']:
                raise ValueError('regional tectonic source array SHA differs')
            # Skeleton origin is the outside grid corner, while fields are cell centred.
            rows=(z-cfg['origin_z_m'])/cfg['cell_size_m']-.5
            cols=(x-cfg['origin_x_m'])/cfg['cell_size_m']-.5
            if np.any(rows<0) or np.any(cols<0) or np.any(rows>field.shape[0]-1) or np.any(cols>field.shape[1]-1):
                raise ValueError('regional tectonic field support incomplete')
            result[name]=map_coordinates(field.astype(float),[rows,cols],order=1,mode='nearest')
    return result


def _sample_native(terrains,x,z):
    bed=np.full(x.shape,np.nan)
    owner=np.zeros(x.shape,bool)
    bindings=[]
    for terrain in terrains:
        first=terrain['grid']['first_sample_xz_m']
        dx=terrain['grid']['spacing_m']
        cols=(x-first[0])/dx
        rows=(z-first[1])/dx
        inside=(cols>=0)&(rows>=0)&(cols<=512)&(rows<=512)
        if not inside.any():
            continue
        sampled=map_coordinates(np.asarray(terrain['elevation_m'],float),[rows[inside],cols[inside]],order=1,mode='nearest')
        overlapping=owner[inside]
        if np.any(overlapping) and not np.allclose(bed[inside][overlapping],sampled[overlapping],rtol=0,atol=1e-5):
            raise ValueError('regional native tile overlap disagrees')
        bed[inside]=sampled
        owner[inside]=True
        bindings.append(terrain.get('binding',dict(identity=terrain['identity'])))
    if not owner.all():
        raise ValueError('pending-regional-source: exact native support has holes')
    return bed,bindings


def _graph_record(graph,profiles):
    from terrain_pipeline.delta_network_admission import edge_points
    nodes=[dict(id=i,u_m=float(point[0]),v_m=float(point[1]),Q_m3s=float(graph.node_q[i]))
           for i,point in enumerate(graph.node_uv)]
    edges=[]
    for i,(a,b) in enumerate(zip(graph.edge_from,graph.edge_to)):
        path=edge_points(graph,i)
        distance=np.r_[0.,np.cumsum(np.linalg.norm(np.diff(path,axis=0),axis=1))]
        profile=profiles[i]
        edges.append(dict(id=i,**{'from':int(a)},to=int(b),path_uv_m=path.tolist(),
            width_m=float(graph.edge_w[i]),width_profile_m=np.interp(distance,profile['distance_m'],profile['actual_width_m']).tolist()))
    return dict(nodes=nodes,edges=edges)


def construct_geometry(source_bed,ocean,protected,spec,*,continental_fraction,crust_thickness_m,
                       allocation_m3,rock_reserve_m3,porosity,discharge_m3_s,config,world_seed):
    """Call the established reconstruction chain and expose exact stock requests."""
    from terrain_pipeline.coastal_marine_base import reorganize,MarineBaseParameters
    from terrain_pipeline.delta_network_morphology import build,PlainParameters,parameters
    from terrain_pipeline.delta_network_path_refinement import refine_graph
    from terrain_pipeline.delta_network_sections import rasterize_channels
    if world_seed!=20260903:
        raise ValueError('existing whole_plain has a fixed20260903 relief seed; other seeds need an explicit shared-kernel seam')
    if not np.isfinite(discharge_m3_s) or discharge_m3_s<=0:
        raise ValueError('actual positive routed design discharge required')
    allocation=np.asarray(allocation_m3,float)
    if np.any(allocation<0) or not np.isfinite(allocation).all() or np.any(allocation[protected]):
        raise ValueError('finite unprotected actual parent allocation required')
    fraction=float(config['geology_fraction'])
    if not 0.<=fraction<=1.:
        raise ValueError('geology fraction must allocate an actual finite parent stock')
    amount=float(allocation.sum())*fraction
    if amount<=0:
        raise ValueError('pending-geology: no actual finite construction allocation')
    base=reorganize(source_bed,np.ones(source_bed.shape,bool),ocean,(source_bed<0)&~ocean,spec.spacing_m,
        MarineBaseParameters(**config['base_parameters']),continental_fraction=continental_fraction,
        crust_thickness_m=crust_thickness_m)['derived_base_bed'].astype(float)
    plain=dict(config['plain_parameters'],catchment_km2=1.,denudation_m=amount/1e6,
        delivery_fraction=1.,porosity=porosity)
    graph_parameters=dict(config['graph_parameters'],q_total=float(discharge_m3_s),algorithm_world_seed=world_seed,
        window_u_m=(spec.u0_m,spec.u0_m+spec.nu*spec.spacing_m),
        window_v_m=(spec.v0_m,spec.v0_m+spec.nv*spec.spacing_m))
    graph,terrain,_=build(spec,base,ocean,plain_params=PlainParameters(**plain),delta_params=parameters(**graph_parameters))
    graph,refinement=refine_graph(graph,spec,terrain['z_plain'],source_bed,ocean,seed=world_seed)
    sections=rasterize_channels(spec,terrain['z_plain'],source_bed,ocean,graph)
    final=sections['bed']
    if np.any(abs(final[protected]-source_bed[protected])>1e-8):
        raise ValueError('pending-geometry: existing reconstruction would change parent-protected support')
    if sections['report']['blocked_centreline_cell_count'] or sections['report']['blocked_section_count']:
        raise ValueError('pending-geometry: actual source blocks reconstructed channel sections')
    factor=spec.spacing_m**2*(1-porosity)
    fill=np.maximum(final-base,0.)*factor
    cut=np.maximum(base-final,0.)*spec.spacing_m**2
    if fill.sum()>amount+max(1e-7,amount*1e-10):
        raise ValueError('constructed fill exceeds actual allocated geological stock')
    if np.any(cut>np.asarray(rock_reserve_m3)+1e-7):
        raise ValueError('construction cut exceeds actual parent rock reserve')
    erodible=allocation*(1-fraction)+fill
    pending=allocation*fraction
    if amount:
        pending*=max(0.,amount-float(fill.sum()))/amount
    return dict(bed_m=final,reference_bed_m=base,graph=_graph_record(graph,sections['profiles']),
        erodible_solid_m3=erodible,construction_pending_solid_m3=pending+cut,
        construction_rock_request_m3=cut,allocation_request_m3=allocation,
        metadata=dict(backend=BACKEND,geological_base='declared derived geological mapping, not river sediment',
            finite_geology_allocation_m3=amount,placed_fill_m3=float(fill.sum()),
            construction_cut_m3=float(cut.sum()),refinement=refinement,sections=sections['report']))


def prepare_candidate(source,candidate,terrains,config):
    """Public native preparation: exact regional dependencies or a real plan."""
    request=dependency_request(source,candidate,config)
    settings=config.get('coast_regions',{}).get(candidate['id'])
    if settings is None:
        return None,dict(status='pending-regional-source',backend=BACKEND,dependency_request=request)
    required=('site','plate_path','deposit_porosity','geology_fraction','base_parameters','plain_parameters','graph_parameters',
              'hydraulic','capacity_rule','marine','control_spacing_m','geometry_tolerance_m')
    if any(key not in settings for key in required):
        raise ValueError('explicit regional coast preparation parameters required')
    from terrain_pipeline.delta_network_site import SiteSpec,local_to_world
    from terrain_pipeline.world_environment_native import _coarse_nodes
    spec=SiteSpec(**settings['site'])
    if spec.nu*spec.nv>config['max_native_cells'] or spec.nu<2 or spec.nv<2:
        raise ValueError('regional coast exceeds existing native cell budget')
    if not np.allclose(spec.anchor_world_m,candidate['location_xz_m'],rtol=0,atol=1e-8):
        raise ValueError('regional site is not the saved final coast candidate')
    u=spec.u0_m+(np.arange(spec.nu)+.5)*spec.spacing_m
    v=spec.v0_m+(np.arange(spec.nv)+.5)*spec.spacing_m
    uu,vv=np.meshgrid(u,v,indexing='ij')
    x,z=local_to_world(spec,uu,vv)
    try:
        bed,bindings=_sample_native(terrains,x,z)
    except ValueError as error:
        return None,dict(status='pending-regional-source',reason=str(error),backend=BACKEND,dependency_request=request)
    nodes=_coarse_nodes(source,np.column_stack([x.ravel(),z.ravel()]))
    shape=bed.shape
    ocean=np.asarray(source['ocean_mask']).ravel()[nodes].reshape(shape)&(bed<0)
    edge=np.zeros(shape,bool);edge[[0,-1]]=True;edge[:,[0,-1]]=True
    ocean=binary_propagation(edge&ocean,mask=ocean)
    if not ocean.any():
        return None,dict(status='pending-geometry',reason='no known regional external sea',dependency_request=request)
    material=source.get('coast_parent_materials')
    if material is None:
        return None,dict(status='pending-material',reason='actual parent loose/rock/porosity not supplied',dependency_request=request)
    sample=lambda name:np.asarray(material[name]).ravel()[nodes].reshape(shape)
    protected=np.asarray(source.get('protected_mask',np.zeros_like(source['ocean_mask']))).ravel()[nodes].reshape(shape).copy()
    protected|=(bed<0)&~ocean
    coverage=np.full(shape,spec.spacing_m**2/source['spacing_m']**2)
    owner_fraction=np.bincount(nodes,weights=coverage.ravel(),minlength=np.asarray(source['ocean_mask']).size)
    coverage*=np.minimum(1.,1./np.maximum(owner_fraction[nodes],1.)).reshape(shape)
    allocation=np.where(protected,0.,sample('loose_solid_m3')*coverage)
    porosity=float(settings['deposit_porosity'])
    physical_porosity=sample('porosity')
    if not np.isfinite(physical_porosity).all() or np.any(physical_porosity<0) or np.any(physical_porosity>=1):
        raise ValueError('actual parent porosity must lie in [0,1)')
    requested=float(source.get('requested_interval_s',config['time_quantum_s']))
    admitted=min(float(settings.get('admitted_event_seconds',config['time_quantum_s'])),float(config['time_quantum_s']))
    if requested>admitted:
        return None,dict(status='pending-runtime-calibration',backend=BACKEND,
            requested_interval_s=requested,admitted_interval_s=admitted,dependency_request=request,
            reason='measure source-bound finite event before admitting the annual graph interval; parent owners and clocks retained')
    context=_plate_context(settings['plate_path'],x,z,source)
    design_q=float(np.asarray(source['discharge_m3_s']).ravel()[candidate['node']])
    try:
        geometry=construct_geometry(bed,ocean,protected,spec,continental_fraction=context['continental_fraction'],
            crust_thickness_m=context['crust_thickness_m'],allocation_m3=allocation,
            rock_reserve_m3=sample('rock_reserve_m')*spec.spacing_m**2,porosity=porosity,
            discharge_m3_s=design_q,config=settings,world_seed=source['world_seed'])
    except ValueError as error:
        return None,dict(status='pending-geometry',reason=str(error),backend=BACKEND,dependency_request=request)
    context=dict(height_m=bed,spacing_m=spec.spacing_m,world_seed=source['world_seed'],
        valid_mask=np.ones(shape,bool),protected_mask=protected,ocean_mask=ocean,
        river_mask=np.zeros(shape,bool),receiver=np.full(shape,-1,np.int64),
        origin_native_xz=np.rint([spec.v0_m/spec.spacing_m,spec.u0_m/spec.spacing_m]).astype(np.int64),
        coordinate_frame='local model X=v,Z=u; world positions use saved site affine and world_xz_m')
    # Adapter input is the graph root, not an arbitrary wet pixel.
    root=geometry['graph']['nodes'][0]
    row=int((root['u_m']-spec.u0_m)/spec.spacing_m)
    col=int((root['v_m']-spec.v0_m)/spec.spacing_m)
    context['river_mask'][row,col]=True
    if protected[row,col]:
        return None,dict(status='pending-geometry',reason='actual inlet is parent protected')
    from terrain_pipeline.environment_processes import initialize_coastal_exchange
    core=initialize_coastal_exchange(context,sea_level_m=config['mean_sea_level_m'],
        ocean_salinity_kg_m3=config['ocean_salinity_kg_m3'],mobile_thickness_m=0.)
    core.update(reconstruction=None,initial_stock_pending=True,construction_pending_solid_m3=np.zeros(shape))
    region=dict(id=candidate['id'],kind='coast',node=candidate['node'],backend=BACKEND,
        terrain_identity=identity(dict(bed=bed),dict(bindings=bindings)),source_identity=source['source_identity'],
        parent_terrain_revision=source['parent_terrain_revision'],context=context,coarse_nodes=nodes,
        mapping_weights=coverage.ravel(),world_xz_m=np.stack([x,z],axis=-1),site=asdict(spec),
        settings=deepcopy(settings),geometry=geometry,initial_core=core)
    region['physical_porosity']=physical_porosity
    region['design_discharge_m3_s']=design_q
    return region,dict(status='prepared',backend=BACKEND)


def _state_record(state):
    return {name:getattr(state,name) for name in state.__dataclass_fields__}


def monthly_marine_parameters(settings, forcing, physical_time_s):
    """Rotate saved monthly world winds into the existing SiteSpec marine frame.

    Source-derived recipe waves are an existing wind proxy, so update that
    proxy each month. User-authored marine/wave configuration retains priority.
    The marine kernel's dominant-cardinal-direction restriction is unchanged.
    """
    parameters = dict(settings['marine'])
    if 'monthly_wind_xz_m_s' not in forcing:
        return parameters, None
    from terrain_pipeline.world_environment_native import monthly_driver_at_time
    from terrain_pipeline.delta_network_site import SiteSpec, axes
    sampled = monthly_driver_at_time(forcing, physical_time_s)
    wind = np.asarray(sampled['wind_xz_m_s'], float)
    eu, ev = axes(SiteSpec(**settings['site']))
    local_wind = np.array([wind @ ev, wind @ eu])  # marine X=v; marine Z=u
    generated = settings.get('provenance', {}).get('schema') == 'source-derived-regional-coast-recipe-v1'
    direction = np.zeros(2)
    axis = int(np.argmax(abs(local_wind)))
    direction[axis] = 1. if local_wind[axis] >= 0 else -1.
    if generated:
        parameters['wave_height_m'] = .016 * float(wind @ wind) / 9.80665
        parameters['wave_direction_xz'] = tuple(direction)
    if 'wave_height_m' in forcing:
        parameters['wave_height_m'] = forcing['wave_height_m']
    if 'wave_direction_xz' in forcing:
        explicit = np.asarray(forcing['wave_direction_xz'], float)
        if explicit.shape != (2,) or not np.isfinite(explicit).all() or not np.linalg.norm(explicit):
            raise ValueError('finite nonzero world wave direction required')
        local = np.array([explicit @ ev, explicit @ eu])
        cardinal = np.zeros(2)
        index = int(np.argmax(abs(local)))
        cardinal[index] = 1. if local[index] >= 0 else -1.
        parameters['wave_direction_xz'] = tuple(cardinal)
    diagnostic = dict(climate_month=sampled['climate_month'], calendar='noleap365',
        physical_sample_time_s=float(physical_time_s), wind_world_xz_m_s=wind.tolist(),
        wind_model_xz_m_s=local_wind.tolist(),
        wave_source='monthly wind proxy; explicit forcing overrides' if generated else 'explicit marine configuration retained',
        wave_direction_model_xz=list(parameters['wave_direction_xz']),
        wave_height_m=float(parameters['wave_height_m']))
    return parameters, diagnostic


def advance_region(prepared,region,state,forcing,inputs,edges,config):
    """Real graph/marine physical calls with one prism water/salt owner."""
    from terrain_pipeline.coastal_marine_sediment import MarineState,MarineConfig
    from terrain_pipeline.coastal_delta_hydraulics import HydraulicConfig
    from terrain_pipeline.coastal_delta_hydraulic_capacity import HydraulicCapacityRule
    from terrain_pipeline.delta_network_coupling import initialize_graph,advance_cadence
    from terrain_pipeline.world_environment_native import _coast
    previous=deepcopy(state)
    core=previous['core']
    shape=core['bed_m'].shape
    total=lambda quantity:sum((row[quantity] for row in inputs),np.zeros(np.prod(shape))).reshape(shape)
    water=total('water_m3');solid=total('solid_m3');salt=total('salt_kg')
    begin,end=float(edges[0]),float(edges[-1])
    dt=config['time_quantum_s']
    settings=region['settings']
    if end-begin>float(settings.get('admitted_event_seconds',dt)):
        raise ValueError('regional physical interval exceeds measured admitted event duration')
    if end-begin!=dt:
        raise ValueError('regional graph/prism staging currently admits exactly one native cadence per call')
    hydraulic=HydraulicConfig(**settings['hydraulic'])
    marine_parameters, monthly_wind_diagnostic = monthly_marine_parameters(settings, forcing, begin)
    marine=MarineConfig(**dict(marine_parameters,step_s=min(dt,float(marine_parameters.get('step_s',dt)))))
    capacity=HydraulicCapacityRule(**settings['capacity_rule'])
    if core['reconstruction'] is None:
        geometry=region['geometry']
        requested=geometry['allocation_request_m3']+geometry['construction_rock_request_m3']
        allocated=sum((row['solid_m3'] for row in inputs if row['_process']=='coast_initial_solid'),np.zeros(np.prod(shape))).reshape(shape)
        if not np.allclose(allocated,requested,rtol=1e-10,atol=1e-7):
            raise ValueError('actual debited parent construction packet differs from prepared stock request')
        phi=np.asarray(region['physical_porosity'])
        thickness=geometry['erodible_solid_m3']/(region['context']['spacing_m']**2*(1-phi))
        edge=np.zeros(shape,bool);edge[[0,-1]]=True;edge[:,[0,-1]]=True
        seeds=edge&region['context']['ocean_mask']
        graph,progress=initialize_graph(geometry['graph'],geometry['bed_m'],region['site'],
            region['context']['valid_mask'],seeds,source_identity=prepared['metadata']['source_identity'],
            source_seed=prepared['metadata']['world_seed'],algorithm_seed=prepared['metadata']['world_seed'],
            hydraulic_config=hydraulic,discharge_m3_s=float(water.sum()/(end-begin)) or region['design_discharge_m3_s'],solid_rate_m3_s=0.,
            erodible_thickness_m=thickness,porosity=phi,control_spacing_m=settings['control_spacing_m'],
            geometry_tolerance_m=settings['geometry_tolerance_m'],sea_level_m=config['mean_sea_level_m'])
        from dataclasses import replace
        graph=replace(graph,time_s=begin)
        core['construction_pending_solid_m3']=geometry['construction_pending_solid_m3'].copy()
    else:
        record=core['reconstruction']
        graph=MarineState(**record['state'])
        progress=record['progress']
    if graph.time_s!=begin:
        raise ValueError('reconstruction and native clocks differ')
    prior_export=graph.exported_solid_m3
    if graph.floodplain_water_m3 is not None and np.any(graph.floodplain_water_m3):
        raise ValueError('regional prism ownership requires floodplain coupling disabled and zero graph water storage')
    pending=core.setdefault('unaccepted_inputs',[])
    prior_pending_water=sum(row['water_m3'] for row in pending)
    prior_pending_salt=sum(row['salt_kg'] for row in pending)
    pending.append(dict(water_m3=float(water.sum()),solid_m3=float(solid.sum()-sum(
        row['solid_m3'].sum() for row in inputs if row['_process']=='coast_initial_solid')),
        salt_kg=float(salt.sum()),source_interval=[begin,end]))
    available_water=sum(row['water_m3'] for row in pending)
    available_solid=sum(row['solid_m3'] for row in pending)
    q=available_water/(end-begin)
    progress=deepcopy(progress)
    progress['discharge_m3_s']=q
    # Each fixed native interval is a distinct cadence identity; no historical forcing is replayed.
    progress.pop('physical_cadence',None)
    from terrain_pipeline.coastal_delta_branching import _record
    graph=_record(graph,progress)
    if q>0:
        graph,progress,reports=advance_cadence(graph,progress,1,cadence_s=dt,
            run_id='native:'+str(begin)+':'+str(end),marine_config=marine,hydraulic_config=hydraulic,
            capacity_rule=capacity,inlet_solid_rate_m3_s=available_solid/(end-begin),floodplain_config=None)
    else:
        from terrain_pipeline.coastal_marine_sediment import advance as marine_advance
        from terrain_pipeline.coastal_delta_node_inventory import ChannelInventory
        from terrain_pipeline.coastal_delta_multicell import _after_grid
        # No inlet water means no admitted solid; finite solid remains with its owner.
        pool=ChannelInventory(graph,progress)
        advanced=marine_advance(graph,[],end-begin,marine)
        graph,progress=_after_grid(pool,graph,advanced,progress)
        graph=_record(graph,progress)
        reports=[]
    accepted_water=sum(row['delivered_water_m3'] for row in reports)
    accepted_solid=sum(row['delivered_solid_m3'] for row in reports)
    available_salt=sum(row['salt_kg'] for row in pending)
    accepted_salt=available_salt*accepted_water/available_water if available_water else 0.
    if graph.floodplain_water_m3 is not None and np.any(graph.floodplain_water_m3):
        raise ValueError('graph floodplain water appeared despite explicit disabled coupling')
    # Retained pending is an actual already-debited source owner, not fresh input.
    pending[:]=[dict(water_m3=max(0.,available_water-accepted_water),solid_m3=max(0.,available_solid-accepted_solid),
        salt_kg=max(0.,available_salt-accepted_salt),source_interval=[begin,end])]
    start_bed=state['core']['bed_m'].copy()
    protected=region['context']['protected_mask']
    if np.any(abs(graph.bed_m[protected]-start_bed[protected])>1e-8):
        raise ValueError('physical reconstruction changed protected support; shared kernel needs explicit protection seam')
    core['bed_m']=graph.bed_m.copy()
    core['reconstruction']=dict(state=_state_record(graph),progress=progress)
    weights=np.zeros(shape)
    for record in reports:
        for row in record.get('outlet_water',[]):
            weights[tuple(row['mouth_zx'])]+=row['water_m3']
    if weights.sum():
        weights/=weights.sum()
    elif accepted_water:
        raise ValueError('accepted graph water lacks actual outlet witness')
    prism_region=deepcopy(region)
    prism_region['context']['river_mask']=weights>0
    prism_region['context']['height_m']=core['bed_m']
    prism_state=deepcopy(previous)
    prism_state['core']=dict(core,bed_solid_m3=np.zeros(shape))
    # No second solid transport or river injection in the prism.
    driver=dict(forcing,wave_height_m=0.,tide_phase_rad=0.)
    zero=np.zeros(np.prod(shape))
    packet={name:zero.copy() for name in ('water_m3','solid_m3','salt_kg','nutrient_kg','organic_carbon_kg','sensible_heat_j','latent_heat_j')}
    packet.update(water_m3=(weights*accepted_water).ravel(),salt_kg=(weights*accepted_salt).ravel(),_process='river_to_coast')
    result,data,fluxes,ledger=_coast(prepared,prism_region,prism_state,driver,[packet],edges,config)
    # The prism kernel owns only its five arrays; preserve the independent graph
    # and already-debited input owners explicitly across save/load and later calls.
    result['core'].update(reconstruction=core['reconstruction'],unaccepted_inputs=deepcopy(pending),
        construction_pending_solid_m3=core['construction_pending_solid_m3'].copy(),initial_stock_pending=False)
    # Compatibility aggregate reports all native solid holdings; the graph owns their evolution.
    holdings=graph.bed_solid_m3+graph.mobile_solid_m3+graph.stranded_solid_m3+core['construction_pending_solid_m3']
    inlet=tuple(progress['routes'][0][0])
    holdings[inlet]+=pending[0]['solid_m3']+graph.unresolved_solid_m3
    result['core']['bed_solid_m3']=holdings
    export_delta=graph.exported_solid_m3-prior_export
    data.update(bed_m=graph.bed_m,bed_change_m=graph.bed_m-start_bed,
        initial_solid_m3=state['core']['bed_solid_m3'].copy(),final_solid_m3=result['core']['bed_solid_m3'])
    ledger.update(backend=BACKEND,actual_delivered_water_m3=accepted_water,actual_delivered_solid_m3=accepted_solid,
        pending_water_m3=pending[0]['water_m3'],pending_solid_m3=pending[0]['solid_m3'],
        exported_solid_m3=graph.exported_solid_m3,external_export_solid_delta_m3=export_delta,
        graph_floodplain_water_m3=0.,floodplain_coupling='disabled: prism is sole water/salt owner',
        solid_residual_m3=float(state['core']['bed_solid_m3'].sum()+solid.sum()-holdings.sum()-export_delta),
        native_water_residual_m3=float(state['core']['water_m3'].sum()+prior_pending_water+water.sum()+ledger['signed_ocean_water_m3']-
            ledger['soil_water_export_m3']-result['core']['water_m3'].sum()-pending[0]['water_m3']),
        native_salt_residual_kg=float(state['core']['salt_kg'].sum()+prior_pending_salt+salt.sum()+ledger['signed_ocean_salt_kg']-
            ledger['soil_salt_export_kg']-result['core']['salt_kg'].sum()-pending[0]['salt_kg']),
        ownership='graph/channel inventory owns solid; prism owns water/salt; graph then prism per canonical cadence; common bed committed once')
    if monthly_wind_diagnostic is not None:
        ledger['monthly_wind_forcing'] = monthly_wind_diagnostic
    return result,data,fluxes,ledger
