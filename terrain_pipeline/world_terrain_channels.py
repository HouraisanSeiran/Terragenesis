"""Current world publication with physical river sections; frozen sources stay intact."""
from pathlib import Path
from tempfile import TemporaryDirectory

import numpy as np

from terrain_pipeline import world_terrain as terrain
from terrain_pipeline import world_td_surface
from terrain_pipeline import world_channel_sections as sections

CATEGORY = 'B'


def __getattr__(name):
    """Keep the existing author facade's terrain utilities available to consumers."""
    return getattr(terrain, name)


def compute(sk, *args, **kwargs):
    """Return metric sections alongside the existing in-memory terrain result."""
    result = terrain.compute(sk, *args, **kwargs)
    grid = result['terrain']
    mesh = terrain.gh.build_graph(grid['shape'], grid['first'], grid['params']['spacing_m'],
                                  result['mesh_seed'], period_x_m=terrain.period_x_of(grid['params'], grid['shape']))
    water = result.get('river_water')
    q = (water if water is not None else result['world_processes'])['arrays']['discharge_m3_s']
    active = np.asarray(result['active']).reshape(grid['shape']) & ~result['wet'] & ~result['ocean']
    result['channel_sections'] = sections.derive_sections(q, active, mesh, world_seed=sk['world_seed'])
    if water is not None:
        water['arrays'].update(result['channel_sections']['arrays'])
        water['metadata']['channel_sections'] = result['channel_sections']['metadata']
        water['metadata'].pop('identity')
        water['metadata']['identity'] = sections.identity(water['arrays'], water['metadata'])
    return result


def _publish(output, producer):
    output = Path(output)
    if output.exists():
        raise FileExistsError('published world maps are immutable; choose a new output')
    output.parent.mkdir(parents=True, exist_ok=True)
    with TemporaryDirectory(prefix='.channel-sections-', dir=output.parent) as temporary:
        staged = Path(temporary) / 'product'
        producer(staged)
        manifest = sections.complete_staged_product(staged)
        staged.rename(output)
    return output, manifest


def freeze(skeleton_path, out_dir, *args, **kwargs):
    """Default author entry: generation, metric sections, then immutable publication."""
    if kwargs.get('process_config') is not None:
        # The process engine resumes checkpoints at this exact output path.
        path, _ = terrain.freeze(skeleton_path, out_dir, *args, **kwargs)
        return path, sections.complete_staged_product(path)
    return _publish(out_dir, lambda staged: terrain.freeze(skeleton_path, staged, *args, **kwargs))


def freeze_td_surface(directory, *, out_name='world-960m', historical=False, **kwargs):
    """Publish TD pages through the same width-aware consumer contract."""
    if historical:
        return world_td_surface.freeze(directory, out_name=out_name, historical=True, **kwargs)
    directory = Path(directory)
    return _publish(directory / out_name, lambda staged: world_td_surface.freeze(
        directory, out_name=str(staged.relative_to(directory)), **kwargs))


def freeze_saved_td_surface(directory, output, **kwargs):
    """Recompute and publish rivers on verified, already generated TD terrain."""
    return _publish(output, lambda staged: world_td_surface.freeze_saved(directory, staged, **kwargs))


def region_world(world_seed, *, planning=None, generation='kinematic', historical=False):
    """Open the shared river solver on a seeded regional world; opt in to the old coarse model."""
    from terrain_pipeline.world_river_regions import RiverRegionWorld

    if generation not in ('coarse', 'kinematic'):
        raise ValueError('unknown regional river generation')
    return RiverRegionWorld(world_seed, planning=planning, kinematic=generation == 'kinematic', historical=historical)


def river_atlas(world_seed, directory, *, town_terrain='skeleton', td_bed_provider=None, historical=False):
    """Open the explicit three-level, seed-based authoring path."""
    from terrain_pipeline.world_river_regions import RiverAtlas

    return RiverAtlas(
        region_world(world_seed, historical=historical),
        directory,
        town_terrain=town_terrain,
        td_bed_provider=td_bed_provider,
    )
