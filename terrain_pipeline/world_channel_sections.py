"""Metric river sections and verified publication over the frozen water kernels."""
from pathlib import Path

import numpy as np

from terrain_pipeline import world_graph_hydrology as hydrology
from terrain_pipeline import world_terrain_io as product_io
from terrain_pipeline.channel_geometry import DischargeGeometryConfig, formative_section
from terrain_pipeline.common_infra import identity
from terrain_pipeline.geology import sample_lithology_points

CATEGORY = 'B'
ALGORITHM = 'formative-section-world-width-1'
WIDTH_UNITS = dict(channel_width_m='m', bottom_width_m='m')
STANDARD_LAYERS = dict(product_io.STANDARD_LAYERS, **WIDTH_UNITS)


def derive_sections(discharge, channel_mask, mesh, *, world_seed):
    """Use routed mean Q and absolute-coordinate material proxies; no excavation."""
    q = np.asarray(discharge, np.float64)
    selected = np.asarray(channel_mask, bool).reshape(q.shape) & (q > 0.)
    rock = sample_lithology_points(mesh.node_x_m, mesh.node_z_m, world_seed=world_seed)
    bed = np.asarray(rock['bed_hardness']).reshape(q.shape)
    bank = np.asarray(rock['bank_hardness']).reshape(q.shape)
    config = DischargeGeometryConfig()
    width = np.zeros(q.shape, np.float64)
    width[selected] = formative_section(
        q[selected], bed[selected], bank[selected], 0., .25,
        reference_width_m=config.width_at_unit_q_m,
        width_exponent=config.width_q_exponent, max_width_m=config.max_width_m).width_m
    arrays = dict(channel_width_m=width, bottom_width_m=width * config.bottom_width_fraction)
    metadata = dict(algorithm=ALGORITHM, world_seed=int(world_seed), units='m',
        parameters=dict(reference_discharge_m3_s=1., reference_width_m=config.width_at_unit_q_m,
                        width_exponent=config.width_q_exponent, max_width_m=config.max_width_m,
                        bottom_width_fraction=config.bottom_width_fraction), fracture=0., bank_cohesion=.25,
        discharge='output-period duration-weighted mean Q; uncalibrated formative-flow proxy',
        material_source='geology.sample_lithology_points at absolute mesh coordinates; uncalibrated proxy',
        material_identity=identity(dict(bed_hardness=bed, bank_hardness=bank), dict(world_seed=int(world_seed))),
        width_definition='channel_width_m is top incision width; bottom_width_m is flat bed width',
        bed_changed=False, hydraulic_solution=False, sediment_feedback=False,
        limitation='parametric subgrid sections; no resolved banks or width-change hydraulic re-solve')
    metadata['identity'] = identity(arrays, metadata)
    return dict(arrays=arrays, metadata=metadata)


def flow_hydrology(elevation, hyd, mesh, ocean, spacing, threshold, *, world_seed, **kwargs):
    """Explicit width-aware entry over the immutable monthly water calculation."""
    routed, active, stats, water = hydrology.flow_hydrology(
        elevation, hyd, mesh, ocean, spacing, threshold, world_seed=world_seed, **kwargs)
    wet = np.asarray(routed['lake_id']) > 0
    sections = derive_sections(water['arrays']['discharge_m3_s'],
        active.reshape(wet.shape) & ~wet, mesh, world_seed=world_seed)
    water['arrays'].update(sections['arrays'])
    water['metadata']['channel_sections'] = sections['metadata']
    water['metadata'].pop('identity')
    water['metadata']['identity'] = identity(water['arrays'], water['metadata'])
    return routed, active, stats, water


def complete_staged_product(path):
    """Add metric sections before publishing a new, otherwise unchanged world."""
    from terrain_pipeline import world_terrain
    path = Path(path)
    manifest, arrays, info = product_io.load_product(path)
    shape = info.shape_zx
    q = arrays['discharge_m3_s']
    mesh_purpose = 'fast-relief/mesh' if 'fast-relief/mesh' in manifest['subseeds'] else 'rivers/irregular-mesh'
    mesh_seed = int(manifest['subseeds'][mesh_purpose])
    period = (float(shape[1]) * float(info.spacing_m)
              if (manifest.get('parameters') or {}).get('periodic_x') else None)
    mesh = hydrology.build_graph(shape, info.first_sample_xz_m, info.spacing_m, mesh_seed, period_x_m=period)
    if 'channel_mask' in manifest['layers']:
        spec = manifest['layers']['channel_mask']
        active = product_io._array(path, spec['file'], spec['sha256'], shape, spec['dtype']).astype(bool)
    else:
        params = manifest['parameters']
        threshold = hydrology.zoned_threshold(arrays['elevation_m'], info.spacing_m,
            params['river_lo_km2'] * 1e6, params['river_hi_km2'] * 1e6, params['slope_split'])
        receiver = np.load(path / 'receiver.npy', allow_pickle=False).ravel()
        salt = arrays['status'] == 3
        if 'registered_lagoon' in manifest['layers']:
            spec = manifest['layers']['registered_lagoon']
            salt |= product_io._array(path, spec['file'], spec['sha256'], shape, spec['dtype']).astype(bool)
        active = hydrology.active_rivers(receiver, product_io.topological_order(receiver),
            arrays['drainage_area_m2'].ravel(), salt, threshold).reshape(shape)
    active &= ~np.isfinite(arrays['water_surface_m']) & (arrays['status'] != 3)
    sections = derive_sections(q, active, mesh, world_seed=info.world_seed)
    parent_file = path / 'channel-sections-parent.json'
    world_terrain.write_json(parent_file, manifest)
    metadata = sections['metadata']
    metadata['parent_product_identity'] = manifest['identity']
    sources = ('world_channel_sections.py', 'world_terrain_channels.py', 'channel_geometry.py', 'geology.py')
    metadata['source_sha256'] = {name: world_terrain.file_sha(Path(__file__).with_name(name)) for name in sources}
    metadata['parent_manifest_sha256'] = world_terrain.file_sha(parent_file)
    manifest['files'][parent_file.name] = metadata['parent_manifest_sha256']
    metadata.pop('identity')
    metadata['identity'] = identity(sections['arrays'], metadata)
    manifest['lineage'].append(manifest['identity'])
    for name, value in sections['arrays'].items():
        filename = name + '.npy'
        np.save(path / filename, value, allow_pickle=False)
        manifest['layers'][name] = dict(file=filename, sha256=world_terrain.file_sha(path / filename),
            dtype=str(value.dtype), unit='m', nodata=None, source='channel_sections',
            meaning=metadata['width_definition'], section_identity=metadata['identity'])
        manifest['files'][filename] = world_terrain.file_sha(path / filename)
    manifest['channel_sections'] = metadata
    manifest['algorithm_version'] += '+' + ALGORITHM
    manifest['declared_generated'].append('Metric channel top and flat riverbed widths from routed Q and material proxies')
    manifest['identity'] = world_terrain.identity_of(manifest)
    world_terrain.write_json(path / 'manifest.json', manifest)
    return manifest


def load_product(path, *, expected_identity=None):
    """Cold-load new width layers while preserving the frozen reader for old maps."""
    manifest, arrays, info = product_io.load_product(path, expected_identity=expected_identity)
    for name in WIDTH_UNITS:
        if name not in manifest['layers']:
            continue
        spec = manifest['layers'][name]
        product_io._require(spec['unit'] == 'm', 'Invalid metric river width unit')
        value = product_io._array(path, spec['file'], spec['sha256'], info.shape_zx, spec['dtype'])
        product_io._require(value.dtype.kind == 'f' and np.isfinite(value).all() and np.all(value >= 0.),
                            'Invalid river width array')
        value.flags.writeable = False
        arrays[name] = value
    return manifest, arrays, info
