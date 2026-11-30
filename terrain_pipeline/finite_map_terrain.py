"""Finite-map terrain prototype, retained for explicit DreamTerra consumers.

This legacy scenario is not the default plate/mountain-group world backend.
Settlement placement, roads and narrative assembly remain in the consumer.
"""
import hashlib
import importlib
import math
import os
import sys
from pathlib import Path
from types import SimpleNamespace
import numpy as np
from scipy import ndimage
SPACING = 1000.0
def sources():
    root = Path(os.environ.get('DREAMTERRA_SOURCE', str(Path(__file__).resolve().parents[1])))
    if not (root / 'terrain_pipeline/world_water_layout.py').is_file():
        raise ValueError('找不到 TerraGenesis 源工程，请配置 DREAMTERRA_SOURCE')
    if str(root) not in sys.path:
        sys.path.insert(0, str(root))
    names = ['terrain_pipeline.world_water_layout', 'terrain_pipeline.fictional_world_overview',
             'terrain_pipeline.drainage', 'diffusion.geographic_noise']
    modules = [importlib.import_module(name) for name in names]
    hashes = {name: hashlib.sha256(Path(module.__file__).read_bytes()).hexdigest()
              for name, module in zip(names, modules)}
    return modules, hashes


def point(cell, n):
    return [float(cell % n) + .5, float(cell // n) + .5]  # km, cell centres


def trace_rivers(routing, discharge, channel, water, n, threshold):
    rec, active = routing.receiver, channel.ravel()
    donors = np.zeros(rec.size, np.int32)
    selected = np.flatnonzero(active & (rec >= 0))
    np.add.at(donors, rec[selected], 1)
    starts = np.flatnonzero(active & ((donors != 1) | (water.ravel() == 2)))
    rivers = []
    for start in starts:
        if rec[start] < 0:
            continue
        cells = [int(start)]
        c = int(start)
        while rec[c] >= 0:
            c = int(rec[c]); cells.append(c)
            if not active[c] or donors[c] != 1 or water.flat[c] == 2:
                break
        end = cells[-1]
        q = float(discharge.flat[start])
        rivers.append({'id': f'river-{start}', 'cells': cells, 'points': [point(c,n) for c in cells],
                       'discharge_m3_s': q, 'level': 3 if q >= 10 else 2 if q >= 3 else 1,
                       'downstream_cell': end, 'outlet': 'ocean' if water.flat[end] == 1 else 'lake' if water.flat[end] == 2 else 'external' if rec[end] < 0 else 'river'})
    return rivers


def prepare_finite_map(p):
    (layout, overview, drainage, noise), hashes = sources()
    n = p.size_km
    extent = n * SPACING
    axis = (np.arange(n) + .5) * SPACING
    x, z = np.meshgrid(axis, axis)
    spec = layout.LayoutSpec('archipelago', p.water_fraction, world_seed=p.seed,
                             layout_id='DreamTerra', mode='finite', frame_origin_m=(0, 0), frame_side_m=extent)
    field = layout.layout_field(spec, x, z)
    land = field > 0
    if not land.any() or land.all():
        raise ValueError('区域没有可用海陆分界，请调整水域比例或区域规模')
    request = SimpleNamespace(spacing_m=SPACING, extent_m=extent, grid_size=n, seed=p.seed)
    ledger = {}
    elevation, inland = overview._elevation(request, land, ledger)
    # Reuse the continuous ridge builder, but use this layout's land components.
    components, count = ndimage.label(land)
    ridges = []
    for component in range(1, count + 1):
        zz, xx = np.where(components == component)
        if len(xx) < n * n * .015:
            continue
        seed = layout.derive_subseed(p.seed, 'DreamTerra', 'ridge', component)
        ledger['ridge', component] = seed
        rng = np.random.default_rng(seed)
        center = np.array([(xx.mean() + .5) * SPACING, (zz.mean() + .5) * SPACING])
        span = max(np.ptp(xx), np.ptp(zz)) * SPACING * .85
        angle = float(rng.uniform(0, math.pi))
        for branch in range(3):
            vertices = overview._draw_ridge(rng, center, span * (1 if branch == 0 else .62), angle + branch * .85)
            distance = overview._distance_to_polyline(vertices, x, z)
            width = extent * (.025 if branch == 0 else .014)
            added = (2100 if branch == 0 else 1100) * p.mountains * np.exp(-(distance / width)**2)
            elevation += added * inland * (components == component)
            ridges.append({'points': [[a/1000, b/1000] for a, b in vertices], 'width_km': width/1000})
    # A stable hotspot is a terrain source, not a volcano icon added after hydrology.
    hot_seed = layout.derive_subseed(p.seed, 'DreamTerra', 'hotspot')
    ledger['hotspot', 0] = hot_seed
    hot_rng = np.random.default_rng(hot_seed)
    candidates = np.flatnonzero(land & (inland > .5))
    volcanoes = []
    if candidates.size:
        c = int(candidates[int(hot_rng.integers(candidates.size))])
        vx, vz = point(c, n)
        radius = extent * .018
        cone = np.maximum(0, 1 - np.hypot(x - vx*1000, z - vz*1000) / radius)
        elevation += cone * 1300 * p.mountains * land
        volcanoes.append({'id': 'hotspot-0', 'cell': c, 'point': [vx, vz], 'basis': 'seeded_mantle_hotspot', 'radius_km': radius/1000})
    climate_seed = layout.derive_subseed(p.seed, 'DreamTerra', 'climate')
    ledger['climate', 0] = climate_seed
    humid = noise.field(x, z, climate_seed, 0, ((extent*.28, 1), (extent*.09, .3)))
    temperature = 24 - z/extent*14 - np.maximum(elevation, 0)*.006
    precipitation = np.clip((900 + humid*650 - elevation*.06) * p.rainfall, 90, 2600)
    ocean = ~land
    outlets = ocean.copy()
    outlets[[0, -1], :] = True
    outlets[:, [0, -1]] = True
    routing = drainage.route(elevation, outlets, SPACING)
    depth = routing.routing_height - elevation
    water = np.where(ocean, 1, np.where(depth > 3, 2, 0)).astype(np.uint8)
    # m/year -> m/second; discharge is m3/s, unlike civ's cell-weighted flux.
    runoff = np.maximum(.02, (precipitation - (250 + 22*np.maximum(temperature, 0))*.45)/1000)
    runoff *= land / (365.25*86400)
    flow = drainage.accumulate(routing, runoff, SPACING)
    threshold = 1.5 / p.river_density
    channel = (flow.discharge >= threshold) & land
    dz, dx = np.gradient(elevation, SPACING)
    slope = np.hypot(dx, dz)
    river_distance = ndimage.distance_transform_edt(~channel, sampling=SPACING)
    flood = (water == 0) & (river_distance <= 2000) & (slope < .012) & (elevation < 650) & (temperature > 0)
    wet = (water == 0) & (slope < .008) & (precipitation > 650) & (temperature > 2) & (elevation < 450) & ((depth > .15) | (channel & (flow.discharge > 2)))
    biome = np.full((n, n), 2, np.uint8)
    biome[(slope > .025) | (elevation > 450)] = 3
    biome[(elevation > 1100) & (slope < .04)] = 5
    biome[(slope > .12) | (elevation > 1800)] = 4
    biome[(precipitation > 950) & (temperature > 1) & (elevation < 1700)] = 6
    biome[(precipitation < 400) & (temperature > 8)] = 7
    biome[flood] = 9
    biome[wet] = 8
    biome[water == 1] = 0
    biome[water == 2] = 1
    rivers = trace_rivers(routing, flow.discharge, channel, water, n, threshold)
    return dict(n=n, elevation=elevation, slope=slope, water=water, precipitation=precipitation, temperature=temperature, channel=channel, flow=flow, biome=biome, rivers=rivers, wet=wet, flood=flood, threshold=threshold, volcanoes=volcanoes, ridges=ridges, hashes=hashes, spec=spec, ledger=ledger, routing=routing)


def finite_feature_masks(elevation, slope, channel):
    return dict(canyon=channel & (slope > .09) & (elevation > 500),
                passes=(slope < .04) & (elevation > 800) &
                (ndimage.maximum_filter(elevation, size=9) - elevation > 300))


def prepare_to_directory(parameters, output):
    """Transfer the finite prototype to a light consumer without Python pickles."""
    import json
    result = prepare_finite_map(SimpleNamespace(**parameters))
    root = Path(output)
    root.mkdir(parents=True, exist_ok=True)
    names = ('elevation', 'slope', 'water', 'precipitation', 'temperature',
             'channel', 'biome', 'wet', 'flood')
    arrays = {name: result[name] for name in names}
    arrays.update(discharge=result['flow'].discharge, receiver=result['routing'].receiver,
                  order=result['routing'].order, routing_height=result['routing'].routing_height)
    masks = finite_feature_masks(result['elevation'], result['slope'], result['channel'])
    arrays.update(feature_canyon=masks['canyon'], feature_passes=masks['passes'])
    np.savez(root / 'terrain.npz', **arrays)
    meta = {name: result[name] for name in ('n', 'rivers', 'threshold', 'volcanoes', 'ridges', 'hashes')}
    meta.update(layout=result['spec'].parameters(),
                ledger=[[a, b, int(v)] for (a, b), v in result['ledger'].items()],
                flow_residual=float(result['flow'].residual))
    (root / 'terrain.json').write_text(json.dumps(meta, ensure_ascii=False, allow_nan=False), encoding='utf8')


if __name__ == '__main__':
    import json
    prepare_to_directory(json.load(sys.stdin), sys.argv[1])
