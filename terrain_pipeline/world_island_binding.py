"""Optional frozen-island bridge. Geometry and sampling live in Terragenesis.

Loading never prepares islands or starts TD. Original skeletons are read-only.
"""
from dataclasses import asdict, dataclass
import hashlib
import json
from pathlib import Path
import sys

import numpy as np

from .world_config import sha256_json


CONDITION_POLICY = 'frozen-islands-metric-periodic-condition-v1'
SURFACE_POLICY = 'frozen-islands-before-after-erosion-v1'

# Audited frozen producers -> current reader with old paths retained. The
# complete stack is registered, so an unrelated live code change fails closed.
FROZEN_V3_STACK = {
    'terrain_pipeline/ocean_islands.py': '1c683938cf9d280b662c5cc1a29aa46f200dcfb3c03e5d09761df375e4a1d8ca',
    'terrain_pipeline/ocean_island_consumers.py': '0b80d6973286dd77bab6ad8eb4dc5ae17965a6584b0f5b706f39465fa371a4b5',
}
FROZEN_V4_STACK = dict(FROZEN_V3_STACK, **{
    'terrain_pipeline/ocean_islands.py': 'e6416975d97b494b3b6093e5eb180769e6870d9aae96ae72b62b8226223a9f78',
    'terrain_pipeline/island_volcanoes.py': 'fc9be55a1ec83bf8c84c08f6facc7ed12527e85e3f56b275214c39edfa6a848a',
})
FROZEN_V3_READER_STACK = dict(FROZEN_V4_STACK, **{
    'terrain_pipeline/ocean_islands.py': '81a4a36ba84d59817d84ce94e88e387f18a80dc1c75eaec06f2e90b612c3a34b',
    'terrain_pipeline/island_volcanoes.py': '07605199ac400516f1519a2d2f3428a9ad71a90736d7bc578b0f1539cc66c7ef',
    'terrain_pipeline/island_volcanoes_v4.py': 'fc9be55a1ec83bf8c84c08f6facc7ed12527e85e3f56b275214c39edfa6a848a',
})
# Historical producer for ocean-islands-volcanic-edifices-v5 (audited 2026-11-08).
# Same file digests as FROZEN_V3_READER_STACK today; kept as a named generation so later
# TG edits register a new stack instead of silently breaking v5 worlds.
FROZEN_V5_READER_STACK = dict(FROZEN_V3_READER_STACK)
_V5_ALGORITHM = 'ocean-islands-volcanic-edifices-v5'
_COMPATIBLE_READERS = (FROZEN_V3_READER_STACK, FROZEN_V5_READER_STACK)
# Audited 2026-11-10: the saved 10000x8000 v5 product cold-reads with the
# same full manifest, identity and every sampled query array bit-for-bit.
# Evidence: artifacts/island-cluster-improvement-20261110/legacy-reader-verification.json.
# Only this exact old -> new stack is admitted; unrelated source changes fail closed.
FROZEN_CLUSTERED_READER_STACK = dict(FROZEN_V5_READER_STACK, **{
    'terrain_pipeline/ocean_islands.py': 'f5d390920b3cce257b96f572965d19549de12cb9f9209c2052efda2ef1c2f517',
})
FROZEN_V5_TO_CLUSTERED_READER = {
    'saved': FROZEN_V5_READER_STACK,
    'current': FROZEN_CLUSTERED_READER_STACK,
}
# Audited 2026-11-14 against actual frozen v3, v4, v5 absolute and v5 clustered
# products: complete manifests and every query array match the original reader
# byte-for-byte at 1181 / 1181 / 4439 / 1593 points, including feature supports.
# Evidence: TG .scratch/island-formation-20261114/integration-legacy-reader-check.json.
# Register the complete final stack, including the new formation module; no
# unrelated future reader or dependency edit inherits this compatibility.
FROZEN_FORMATION_READER_STACK = dict(FROZEN_CLUSTERED_READER_STACK, **{
    'terrain_pipeline/ocean_islands.py': '8aa2ad90dfb4e66d207d0dfc5eb3db548809aff2743e114117742165a9e2f467',
    'terrain_pipeline/island_formation.py': '73b45fcb897d70c03bfe272f9ca2587c3c5dde5373671663a163595760714ba7',
})
_FORMATION_READER_SAVED_STACKS = {
    'ocean-islands-metric-detail-smooth-seabed-v3': (
        FROZEN_V3_STACK, FROZEN_V4_STACK, FROZEN_V3_READER_STACK, FROZEN_CLUSTERED_READER_STACK),
    'ocean-islands-volcanic-stages-v4': (
        FROZEN_V4_STACK, FROZEN_V3_READER_STACK, FROZEN_CLUSTERED_READER_STACK),
    _V5_ALGORITHM: (FROZEN_V5_READER_STACK, FROZEN_CLUSTERED_READER_STACK),
}
# Audited 2026-11-14: the constant-vector v6 low/high/body products retain
# complete manifests and all query bytes (1563 / 2168 / 1563 points). Earlier
# frozen readers retain their registered paths above; each transition below
# still requires the entire exact saved and current source stack.
# Evidence: TG .scratch/island-formation-20261114/integration-motion-legacy-reader-check.json.
FROZEN_SPATIAL_MOTION_READER_STACK = dict(FROZEN_FORMATION_READER_STACK, **{
    'terrain_pipeline/ocean_islands.py': '11ac4a6fa65f0e52bac3708e9397fff6a5b992050636902affe6599b721ff960',
    'terrain_pipeline/island_motion.py': '7c1004c2ad245ae4ca1f7cdac56b7c4738de74899636c956d33fd8516c3ad100',
})
_SPATIAL_MOTION_READER_SAVED_STACKS = {
    algorithm: (*stacks, FROZEN_FORMATION_READER_STACK)
    for algorithm, stacks in _FORMATION_READER_SAVED_STACKS.items()
}
_SPATIAL_MOTION_READER_SAVED_STACKS['ocean-islands-activity-formation-v6'] = (FROZEN_FORMATION_READER_STACK,)
# Audited 2026-11-14 against default/high/body/explicit v7 products: complete
# manifests and every query byte retained at 1558 / 2163 / 1558 / 1553 points.
# Evidence: TG .scratch/island-chain-rotation-20261114/integration-legacy-reader-check.json.
FROZEN_ROTATED_CHAIN_READER_STACK = dict(FROZEN_SPATIAL_MOTION_READER_STACK, **{
    'terrain_pipeline/ocean_islands.py': 'ab213a8d57bc3d54765207fd4dc638091f6ca723a127a3f794d183da69278c27',
    'terrain_pipeline/island_motion.py': '8d5a349022fe610d3bd54f90eca2d3d4a5bf61b9aadd413c64a3149e5d7960fe',
})
_ROTATED_CHAIN_READER_SAVED_STACKS = {
    algorithm: (*stacks, FROZEN_SPATIAL_MOTION_READER_STACK)
    for algorithm, stacks in _SPATIAL_MOTION_READER_SAVED_STACKS.items()
}
_ROTATED_CHAIN_READER_SAVED_STACKS['ocean-islands-spatial-motion-formation-v7'] = (FROZEN_SPATIAL_MOTION_READER_STACK,)

# Audited consolidation: current v8 geometry stays in the active module; v1-v7
# readers use the byte-preserved archive. Each complete dependency map is fixed.
# Evidence: TG .scratch/plate-module-consolidation-20261114/.
FROZEN_CONSOLIDATED_READER_STACK = {
    'terrain_pipeline/ocean_islands.py': 'd5c36c0f64d68a76b176048c7c133e2d7aad4819fc39427c52b392db977c087d',
    'terrain_pipeline/common_infra.py': 'c9a342c18ae10960d8a048a6b0ca79f3997ab3d1b5c52779633c24939b261d39',
}
FROZEN_DIVERSE_READER_STACK = {
    'terrain_pipeline/ocean_islands.py': '1bd959412a181adc32297d1620ab8766c3674738347f192bd219c8d9b4afde0c',
    'terrain_pipeline/common_infra.py': 'c9a342c18ae10960d8a048a6b0ca79f3997ab3d1b5c52779633c24939b261d39',
}
FROZEN_COASTAL_READER_STACK = {
    'terrain_pipeline/ocean_islands.py': '4225855ed3f9d5cbdc6b8295e349f9e8f6a2f129186a93289d8580e302437f4d',
    'terrain_pipeline/common_infra.py': 'c9a342c18ae10960d8a048a6b0ca79f3997ab3d1b5c52779633c24939b261d39',
}
FROZEN_CONSOLIDATED_HISTORICAL_READER_STACK = dict(FROZEN_CONSOLIDATED_READER_STACK, **{
    'legacy-code/plate-module-consolidation-20261114/manifest.json': 'b937be867bef99cd47b57b6813f4c1876ae56f4f58ad08124c569f8a9b3e0936',
    'legacy-code/plate-module-consolidation-20261114/terrain_pipeline/ocean_islands.py': 'ab213a8d57bc3d54765207fd4dc638091f6ca723a127a3f794d183da69278c27',
    'legacy-code/plate-module-consolidation-20261114/terrain_pipeline/island_motion.py': '8d5a349022fe610d3bd54f90eca2d3d4a5bf61b9aadd413c64a3149e5d7960fe',
    'legacy-code/plate-module-consolidation-20261114/terrain_pipeline/island_formation.py': '73b45fcb897d70c03bfe272f9ca2587c3c5dde5373671663a163595760714ba7',
    'legacy-code/plate-module-consolidation-20261114/terrain_pipeline/island_volcanoes.py': '07605199ac400516f1519a2d2f3428a9ad71a90736d7bc578b0f1539cc66c7ef',
    'legacy-code/plate-module-consolidation-20261114/terrain_pipeline/island_volcanoes_v4.py': 'fc9be55a1ec83bf8c84c08f6facc7ed12527e85e3f56b275214c39edfa6a848a',
    'legacy-code/plate-module-consolidation-20261114/terrain_pipeline/ocean_island_consumers.py': '0b80d6973286dd77bab6ad8eb4dc5ae17965a6584b0f5b706f39465fa371a4b5',
    'legacy-code/plate-module-consolidation-20261114/terrain_pipeline/common_infra.py': 'c9a342c18ae10960d8a048a6b0ca79f3997ab3d1b5c52779633c24939b261d39',
})
_CONSOLIDATED_HISTORICAL_SAVED_STACKS = {
    algorithm: (*stacks, FROZEN_ROTATED_CHAIN_READER_STACK)
    for algorithm, stacks in _ROTATED_CHAIN_READER_SAVED_STACKS.items()
}


def _audited_clustered_reader_transition(saved, current):
    """True only for the registered exact pair of reader stacks for the clustered layout.

    The clustered-provinces preset keeps v5 geometry for the old configuration (the layout
    selector defaults to 'absolute-slots-v1'), so an old sidecar can be read by the new
    reader; that is still a digest change and is allowed only for this measured pair.
    """
    registered = FROZEN_V5_TO_CLUSTERED_READER
    if not isinstance(registered, dict):
        return False
    return saved == registered.get('saved') and current == registered.get('current')


# Island producer stacks of the current algorithm whose later code changes were byte-identical speed-ups:
# products recorded against them stay readable by the current stack. 2026-11-17: the hotspot placement
# index (_Occupied) caches emerged radii and indexes placed features; a P0 island product and its terrain
# reproduce byte for byte.
_PERF_ONLY_PREDECESSOR_STACKS = {
    'ocean-islands-reef-sand-cays-v11': ({
        'terrain_pipeline/ocean_islands.py': 'e810df08a2f472d7def49491ef024c7c6c5e604733d997354b5cfc4d44e3f331',
        'terrain_pipeline/common_infra.py': 'c9a342c18ae10960d8a048a6b0ca79f3997ab3d1b5c52779633c24939b261d39',
    },),
}


def validate_saved_binding(recorded, current):
    """Compare all data bindings; permit only registered frozen reader stacks."""
    for row in (recorded, current):
        if row.get('identity') != sha256_json({k: v for k, v in row.items() if k != 'identity'}):
            raise ValueError('ocean island binding identity mismatch')
    data = lambda row: {k: v for k, v in row.items() if k not in ('identity', 'imported_sha256')}
    if data(recorded) != data(current):
        raise ValueError('world mountain source/island/run binding differs')
    old, new = recorded.get('imported_sha256'), current.get('imported_sha256')
    algo = recorded.get('island_algorithm')
    if old == new:
        policy = 'identical-producer-stack'
    elif old in _PERF_ONLY_PREDECESSOR_STACKS.get(algo, ()) and new == island_producer_stack(algo):
        policy = 'audited-byte-identical-perf-predecessor-stack'
    elif (algo == 'ocean-islands-metric-detail-smooth-seabed-v3' and
          ((old == FROZEN_V3_STACK and new in (FROZEN_V4_STACK, *_COMPATIBLE_READERS)) or
           (old == FROZEN_V4_STACK and new in _COMPATIBLE_READERS))):
        policy = 'audited-frozen-v3-reader-stack'
    elif (algo == 'ocean-islands-volcanic-stages-v4' and
          old == FROZEN_V4_STACK and new in _COMPATIBLE_READERS):
        policy = 'audited-frozen-v4-reader-stack'
    elif (algo == _V5_ALGORITHM and
          old in _COMPATIBLE_READERS and new in _COMPATIBLE_READERS):
        policy = 'audited-frozen-v5-reader-stack'
    elif (algo == _V5_ALGORITHM and _audited_clustered_reader_transition(old, new)):
        # Only the single registered old-v5 -> clustered-reader pair, and only while that
        # declared reader is byte-identical to the one an old v5 world was frozen against.
        policy = 'audited-v5-old-to-clustered-reader'
    elif (new == FROZEN_FORMATION_READER_STACK and
          old in _FORMATION_READER_SAVED_STACKS.get(algo, ())):
        # Preserve the v3 policy used by the separately audited empty mountain
        # correction reader; its own source SHA checks still apply.
        version = algo.rsplit('-', 1)[-1]
        policy = 'audited-frozen-' + version + '-reader-stack'
    elif (new == FROZEN_SPATIAL_MOTION_READER_STACK and
          old in _SPATIAL_MOTION_READER_SAVED_STACKS.get(algo, ())):
        version = algo.rsplit('-', 1)[-1]
        policy = 'audited-frozen-' + version + '-reader-stack'
    elif (new == FROZEN_ROTATED_CHAIN_READER_STACK and
          old in _ROTATED_CHAIN_READER_SAVED_STACKS.get(algo, ())):
        version = algo.rsplit('-', 1)[-1]
        policy = 'audited-frozen-' + version + '-reader-stack'
    elif (algo == 'ocean-islands-rotated-chain-formation-v8' and
          old == FROZEN_ROTATED_CHAIN_READER_STACK and new == FROZEN_CONSOLIDATED_READER_STACK):
        policy = 'audited-frozen-v8-reader-stack'
    elif (new == FROZEN_CONSOLIDATED_HISTORICAL_READER_STACK and
          old in _CONSOLIDATED_HISTORICAL_SAVED_STACKS.get(algo, ())):
        version = algo.rsplit('-', 1)[-1]
        policy = 'audited-frozen-' + version + '-reader-stack'
    elif (new == island_producer_stack(algo) and
          ((algo == COASTAL_ISLAND_ALGORITHM and old == FROZEN_COASTAL_READER_STACK) or
           (algo in (DIVERSE_ISLAND_ALGORITHM, ROTATED_ISLAND_ALGORITHM, *HISTORICAL_ISLAND_ALGORITHMS) and
            old == dict(new, **FROZEN_COASTAL_READER_STACK)) or
           (algo == DIVERSE_ISLAND_ALGORITHM and old == FROZEN_DIVERSE_READER_STACK) or
           (algo in (ROTATED_ISLAND_ALGORITHM, *HISTORICAL_ISLAND_ALGORITHMS) and
            old == dict(new, **FROZEN_DIVERSE_READER_STACK)) or
           (algo == 'ocean-islands-rotated-chain-formation-v8' and
            old in (FROZEN_ROTATED_CHAIN_READER_STACK, FROZEN_CONSOLIDATED_READER_STACK)) or
           (algo in HISTORICAL_ISLAND_ALGORITHMS and
            old in (*_CONSOLIDATED_HISTORICAL_SAVED_STACKS.get(algo, ()), FROZEN_CONSOLIDATED_HISTORICAL_READER_STACK)))):
        # Read the exact archived implementation for that algorithm. All data
        # bindings above still match; the current stack also hashes that archive.
        policy = 'audited-frozen-' + algo.rsplit('-', 1)[-1] + '-reader-stack'
    else:
        raise ValueError('world mountain island producer stack changed without compatible frozen reader')
    return dict(policy=policy, saved_binding_identity=recorded['identity'],
                consumer_binding_identity=current['identity'], consumer_imported_sha256=new)


def _public_api():
    root = Path(__file__).resolve().parents[1]
    if str(root) not in sys.path:
        sys.path.insert(0, str(root))
    from terrain_pipeline import ocean_islands
    return root, ocean_islands, ocean_islands


def file_sha(path):
    digest = hashlib.sha256()
    with Path(path).open('rb') as stream:
        for block in iter(lambda: stream.read(1024 * 1024), b''):
            digest.update(block)
    return digest.hexdigest()


@dataclass(frozen=True)
class IslandBinding:
    product: object
    record: dict


def load_binding(source_path, island_product_path, expected_identity, skeleton_run_path=None):
    """Strictly bind an existing island sidecar to its original plate source."""
    if not expected_identity:
        raise ValueError('expected island identity is required for an island product')
    _, core, _ = _public_api()
    source_path = Path(source_path).resolve()
    island_path = Path(island_product_path).resolve()
    source_sha, island_sha = file_sha(source_path), file_sha(island_path)
    source = core.PlateOceanSource.from_npz(source_path)
    product = core.load_product(island_path, expected_identity=expected_identity)
    if product.source.identity != source.identity:
        raise ValueError('island product belongs to a different skeleton identity')
    # Identity verification above binds full original manifests/arrays. Check
    # consumed arrays too, so a forged or future incompatible binding fails.
    for name in core.SOURCE_FIELDS:
        if not np.array_equal(getattr(source, name), getattr(product.source, name)):
            raise ValueError('island/source array mismatch: ' + name)
    if source.world_seed != product.source.world_seed or dict(source.grid) != dict(product.source.grid):
        raise ValueError('island/source seed or coordinate grid mismatch')
    quota = dict(status='unknown', target_fraction=None, tolerance_abs=None,
                 reason='no explicitly bound world config or skeleton-run supplied')
    if skeleton_run_path is not None:
        path = Path(skeleton_run_path).resolve()
        run = json.loads(path.read_text(encoding='utf-8'))
        payload = {k:v for k,v in run.items() if k not in ('identity', 'seconds', 'peak_rss_bytes')}
        if sha256_json(payload) != run.get('identity'):
            raise ValueError('skeleton-run identity mismatch')
        if run['product']['plate_identity'] != source.identity or run['product']['sha256'] != source_sha:
            raise ValueError('skeleton-run does not bind this source file/identity')
        with np.load(source_path, allow_pickle=False) as archive:
            original = json.loads(str(archive['manifest_json']))
        if run.get('config_identity') != original.get('world_config_identity'):
            raise ValueError('skeleton-run world config identity mismatch')
        targets = run['targets']
        target, tolerance = targets['ocean_fraction'], targets.get('ocean_tolerance_abs')
        if (type(target) not in (int,float) or not np.isfinite(target) or not 0<=target<=1
                or (tolerance is not None and (type(tolerance) not in (int,float) or not np.isfinite(tolerance) or tolerance<0))):
            raise ValueError('invalid source ocean target/tolerance')
        quota = dict(status='bound', target_fraction=target, tolerance_abs=tolerance,
                     source_path=str(path), source_sha256=file_sha(path), source_identity=run['identity'])
    record = dict(schema='dream-ocean-island-binding-v1', source_path=str(source_path), source_file_sha256=source_sha,
                  plate_identity=source.identity, source_world_seed=source.world_seed,
                  island_product_path=str(island_path), island_file_sha256=island_sha, island_identity=product.identity,
                  island_algorithm=product.manifest['algorithm'], island_world_seed=product.config.world_seed,
                  coordinates='absolute X east/Z south metres; finite source; cell-centre raster',
                  ocean_quota=quota, surface_policy=SURFACE_POLICY, condition_policy=CONDITION_POLICY,
                  condition_limitations='Finite product explicitly repeated for TD boundary sampling; periodic seams and TD model response are not verified.',
                  imported_sha256=island_producer_stack(product.manifest['algorithm']))
    if file_sha(source_path)!=source_sha or file_sha(island_path)!=island_sha:
        raise ValueError('source or island product changed while loading')
    record['identity'] = sha256_json(record)
    return IslandBinding(product, record)


# Island queries are pointwise (feature culling per batch is exact), so contiguous point
# chunks answered by worker processes concatenate to the serial answer byte for byte.
# Each worker loads and verifies the frozen product once (~40 s, ~150 MB for a 20000 km world).
POOLED_QUERY_MIN_CELLS = 250_000       # below this the worker product loads cost more than they save
POOLED_QUERY_WORKER_BYTES = 600_000_000
POOLED_QUERY_MIN_POINTS = 20_000
POOLED_QUERY_MIN_FEATURES = 1000      # few islands query quickly in one process; workers would only add memory
_POOL_PRODUCT = None


def _pool_product_init(path, identity, period_x_m=None):
    global _POOL_PRODUCT
    _, core, _ = _public_api()
    _POOL_PRODUCT = core.load_product(path, expected_identity=identity)
    if period_x_m:
        _POOL_PRODUCT = wrapped_islands(_POOL_PRODUCT, period_x_m)


def wrapped_islands(product, period_x_m):
    """The frozen product seen on an east-west wrapped world (game track).

    The frozen island product is finite (its producer files are pinned). Every feature whose support box
    crosses the west or east source edge gets a shadow copy one period over, with its own valley paths, so
    points on the other side of the seam see the same island. Island shapes are built in feature-local
    coordinates, so the shadow matches the original; only the small absolute-coordinate surface detail
    noise differs. Original features, their order and every other field are unchanged."""
    from dataclasses import replace
    from types import MappingProxyType
    _, core, _ = _public_api()
    xmin, _, xmax, _ = product.source.bounds_m
    period = float(period_x_m)
    if abs((xmax - xmin) - period) > 1e-6 * period:
        raise ValueError('wrap period differs from the island source width')
    domains = dict(product._valley_domains)
    networks = dict(product._valley_networks)
    shadows = []
    for feature in product.features:
        r = feature.support_radius_m
        for shift, tag in ((period, '+'), (-period, '-')):
            if (shift > 0 and feature.center_x_m - r < xmin) or (shift < 0 and feature.center_x_m + r > xmax):
                moved = {k: getattr(feature, k) + shift for k in ('center_x_m', 'hotspot_x_m', 'boundary_anchor_x_m')
                         if getattr(feature, k) is not None}
                shadow = replace(feature, feature_id=feature.feature_id + '@wrap' + tag, **moved)
                if domains:
                    domains[shadow.feature_id] = domains[feature.feature_id]
                    networks[shadow.feature_id] = (core.valley_paths(shadow)
                                                   if domains[shadow.feature_id].activation > 0 else ())
                else:
                    networks[shadow.feature_id] = ()
                shadows.append(shadow)
    view = object.__new__(type(product))
    for name in core.FrozenOceanIslands.__slots__:
        object.__setattr__(view, name, getattr(product, name))
    object.__setattr__(view, 'features', tuple(product.features) + tuple(shadows))
    object.__setattr__(view, '_valley_domains', MappingProxyType(domains) if domains else product._valley_domains)
    object.__setattr__(view, '_valley_networks', MappingProxyType(networks))
    return view


def _pool_query(chunk):
    x, z = chunk
    return _POOL_PRODUCT.query(x, z)


def _pooled_islands(binding, workers, period_x_m=None):
    """The bound product, answering large queries through a worker pool.

    A subclass only to satisfy the consumers' isinstance checks; every field is the
    loaded product's own object and every method except `query` is inherited."""
    _, core, _ = _public_api()
    from concurrent.futures import ProcessPoolExecutor

    class PooledIslands(core.FrozenOceanIslands):
        __slots__ = ('_pool', '_workers')

        def query(self, x_m, z_m):
            x, z = np.broadcast_arrays(np.asarray(x_m, dtype=float), np.asarray(z_m, dtype=float))
            if x.size < POOLED_QUERY_MIN_POINTS:
                return core.FrozenOceanIslands.query(self, x, z)
            if x.size > self.config.max_query_points or x.size * 224 > self.config.max_working_bytes:
                raise ValueError("query exceeds point/working-memory budget; split into tiles")
            xf, zf = x.ravel(), z.ravel()
            edges = np.linspace(0, x.size, 4 * self._workers + 1).astype(int)
            chunks = [(xf[a:b].copy(), zf[a:b].copy()) for a, b in zip(edges[:-1], edges[1:]) if b > a]
            parts = list(self._pool.map(_pool_query, chunks))
            return {key: np.concatenate([part[key] for part in parts]).reshape(x.shape) for key in parts[0]}

    product = binding.product if not period_x_m else wrapped_islands(binding.product, period_x_m)
    pooled = object.__new__(PooledIslands)
    for name in core.FrozenOceanIslands.__slots__:
        object.__setattr__(pooled, name, getattr(product, name))
    object.__setattr__(pooled, '_workers', workers)
    object.__setattr__(pooled, '_pool', ProcessPoolExecutor(
        max_workers=workers, initializer=_pool_product_init,
        initargs=(binding.record['island_product_path'], binding.record['island_identity'], period_x_m)))
    return pooled


def compose_world(binding, elevation_m, first_xz_m, spacing_m, period_x_m=None):
    """Sample the public frozen geometry after original coast cleanup.

    ``period_x_m`` (east-west wrapped worlds) samples the product with shadow copies of the islands that
    cross the seam (wrapped_islands)."""
    _, _, consumers = _public_api()
    shape = elevation_m.shape
    x = first_xz_m[0] + np.arange(shape[1])[None,:]*spacing_m
    z = first_xz_m[1] + np.arange(shape[0])[:,None]*spacing_m
    product, pooled = binding.product, None
    if period_x_m:
        product = wrapped_islands(binding.product, period_x_m)
    if (shape[0] * shape[1] >= POOLED_QUERY_MIN_CELLS
            and len(binding.product.features) >= POOLED_QUERY_MIN_FEATURES):
        from terrain_pipeline.parallel_workers import recommended_workers
        workers = recommended_workers(64, per_worker_bytes=POOLED_QUERY_WORKER_BYTES)
        if workers > 1:
            product = pooled = _pooled_islands(binding, workers, period_x_m)
    try:
        fields = consumers.compose_surface(product,x,z,elevation_m)
        bounds = (first_xz_m[0]-spacing_m/2,first_xz_m[1]-spacing_m/2,
                  first_xz_m[0]+(shape[1]-.5)*spacing_m,first_xz_m[1]+(shape[0]-.5)*spacing_m)
        # The caller already holds this exact grid (elevation_m), so the raster is no larger than it:
        # rasterize's 1e6 default output guard must not cap the world size here. Memory is the caller's
        # explicit budget (world_terrain memory_guard / the game's job estimate), not a fixed cell count.
        fractions = consumers.rasterize(product,bounds,spacing_m,2,
                                        max_cells=max(1000000,(shape[0]+1)*(shape[1]+1)))
    finally:
        if pooled is not None:
            pooled._pool.shutdown()
    return fields, fractions


def restore_after_erosion(initial_fields, eroded_elevation):
    """Restore saved island targets, never compose already-blended heights twice."""
    weight = initial_fields['protection_weight']
    elevation = np.asarray(eroded_elevation,dtype=float) + weight*(initial_fields['elevation_m']-eroded_elevation)
    elevation = elevation.astype(np.float32)
    lagoon = initial_fields['lagoon'] & (elevation<0)
    _, _, consumers = _public_api()
    return elevation, consumers.connected_ocean(elevation,lagoon), lagoon


def condition_height(binding, x_m, z_m, original_height):
    _, _, consumers = _public_api()
    return consumers.sample_td_condition(binding.product,x_m,z_m,original_height,periodic=True)['elevation_m']


def quota_statistics(binding, before_elevation, final_elevation):
    target = binding.record['ocean_quota']['target_fraction']
    tolerance = binding.record['ocean_quota']['tolerance_abs']
    before, after = float((before_elevation<0).mean()), float((final_elevation<0).mean())
    difference = None if target is None else after-target
    return dict(method='negative surface fraction on identical world cell centres; connected ocean reported separately',
                original_fraction=before, final_fraction=after, change_fraction=after-before,
                target_fraction=target,tolerance_abs=tolerance,target_deviation_fraction=difference,
                within_tolerance=None if difference is None or tolerance is None else abs(difference)<=tolerance,
                sea_level_adjusted=False)


def feature_records(binding):
    return [asdict(feature) for feature in binding.product.features]


ROOT = Path(__file__).resolve().parents[1]
ISLAND_FILES = (
    'terrain_pipeline/ocean_islands.py',
    'terrain_pipeline/common_infra.py',
)
HISTORICAL_ISLAND_ALGORITHMS = (
    'ocean-islands-absolute-slots-v1', 'ocean-islands-curved-valleys-v2',
    'ocean-islands-metric-detail-smooth-seabed-v3', 'ocean-islands-volcanic-stages-v4',
    'ocean-islands-volcanic-edifices-v5', 'ocean-islands-activity-formation-v6',
    'ocean-islands-spatial-motion-formation-v7',
)
ISLAND_ARCHIVE = 'legacy-code/plate-module-consolidation-20261114'
ROTATED_ISLAND_ALGORITHM = 'ocean-islands-rotated-chain-formation-v8'
ROTATED_ISLAND_ARCHIVE = 'legacy-code/island-diversity-20261115'
DIVERSE_ISLAND_ALGORITHM = 'ocean-islands-diverse-landforms-v9'
DIVERSE_ISLAND_ARCHIVE = 'legacy-code/island-morphology-20261116'
COASTAL_ISLAND_ALGORITHM = 'ocean-islands-coastal-morphology-v10'
COASTAL_ISLAND_ARCHIVE = 'legacy-code/reef-sand-cays-20261116'
HISTORICAL_ISLAND_FILES = (
    'ocean_islands.py', 'island_motion.py', 'island_formation.py', 'island_volcanoes.py',
    'island_volcanoes_v4.py', 'ocean_island_consumers.py', 'common_infra.py',
)


def island_producer_stack(island_algorithm=None) -> dict:
    """Bind the actual current implementation and, for old products, its frozen reader."""
    stack = {rel: file_sha(ROOT / rel) for rel in ISLAND_FILES}
    if island_algorithm in (ROTATED_ISLAND_ALGORITHM, DIVERSE_ISLAND_ALGORITHM, COASTAL_ISLAND_ALGORITHM):
        archive = {ROTATED_ISLAND_ALGORITHM: ROTATED_ISLAND_ARCHIVE,
                   DIVERSE_ISLAND_ALGORITHM: DIVERSE_ISLAND_ARCHIVE,
                   COASTAL_ISLAND_ALGORITHM: COASTAL_ISLAND_ARCHIVE}[island_algorithm]
        manifest_path = ROOT / archive / 'manifest.json'
        manifest = json.loads(manifest_path.read_text(encoding='utf-8'))
        expected_files = ('terrain_pipeline/ocean_islands.py', 'terrain_pipeline/common_infra.py')
        if tuple(manifest.get('historical_reader_files', ())) != expected_files:
            raise ValueError('historical island reader dependency inventory changed')
        stack[archive + '/manifest.json'] = file_sha(manifest_path)
        for name in expected_files:
            relative = archive + '/' + name
            actual = file_sha(ROOT / relative)
            if actual != manifest['files'][name]:
                raise ValueError('historical island reader source SHA mismatch: ' + name)
            stack[relative] = actual
    if island_algorithm in HISTORICAL_ISLAND_ALGORITHMS:
        manifest_path = ROOT / ISLAND_ARCHIVE / 'manifest.json'
        manifest = json.loads(manifest_path.read_text(encoding='utf-8'))
        files = manifest.get('files') if isinstance(manifest, dict) else None
        if not isinstance(files, dict) or set(files) != set(HISTORICAL_ISLAND_FILES):
            raise ValueError('historical island reader dependency inventory changed')
        stack[ISLAND_ARCHIVE + '/manifest.json'] = file_sha(manifest_path)
        for name in HISTORICAL_ISLAND_FILES:
            relative = ISLAND_ARCHIVE + '/terrain_pipeline/' + name
            actual = file_sha(ROOT / relative)
            if actual != files[name]:
                raise ValueError('historical island reader source SHA mismatch: ' + name)
            stack[relative] = actual
    return stack


from . import world_tile_state as local30
islands = sys.modules[__name__]

def validate_mountain_reader(record, current_sha, binding_compatibility):
    saved_sha = record['imported_sha256']
    policy = 'identical-mountain-reader'
    if saved_sha != current_sha:
        # This frozen CPU input has no TD corrections to reinterpret. Plans
        # are still loaded with their saved SHA/identity below. Nonempty
        # mountain products require their original reader and fail closed.
        if not (binding_compatibility['policy'] == 'audited-frozen-v3-reader-stack' and
                record['binding']['island_algorithm'] == 'ocean-islands-metric-detail-smooth-seabed-v3' and
                not record['mountains']['products'] and
                saved_sha == '6ad03099ff2b2eccd59fb02183e2b56494b974f7faaf285eb858aa28ff342879' and
                current_sha == 'c1cf6326a9a093a2a5f08dde76d906b075921f410cbef911998db0ba75e4db92'):
            raise ValueError('world mountain algorithm changed; prepare a new world input')
        policy = 'audited-v3-empty-correction-reader'
    return dict(policy=policy, producer_sha256=saved_sha, consumer_sha256=current_sha)


def read_island_record(path):
    record = json.loads(Path(path).read_text(encoding='utf-8'))
    if record.get('schema') != 'dream-world-island-input-v2' or record.get('identity') != sha256_json({k:v for k,v in record.items() if k!='identity'}):
        raise ValueError('world island input identity/schema mismatch')
    return record


class _PlanCheckProduct:
    """The frozen product for plan validation, with its identity read once.

    FrozenOceanIslands.identity parses the whole island manifest on every read (~1 s for a
    20000 km world); hundreds of plans bound to one product share one parse here. Every
    other attribute is the product's own."""
    __slots__ = ('identity', '_product')

    def __init__(self, product):
        self.identity = product.identity
        self._product = product

    def __getattr__(self, name):
        return getattr(self._product, name)


def apply_to_fields(path, binding, fields, first_xz_m, spacing_m):
    """Read-only sampling of verified native derived products into final targets."""
    record = read_island_record(path)
    if record['policy'] != 'frozen-derived-delta-before-final-hydrology-v2':
        raise ValueError('world mountain source/island/run binding differs')
    compatibility = islands.validate_saved_binding(record['binding'], binding.record)
    from terrain_pipeline import island_mountains as api
    mountain_reader = validate_mountain_reader(record, islands.file_sha(Path(api.__file__)), compatibility)
    checked = _PlanCheckProduct(binding.product)
    plans = {}
    for entry in record['plans']:
        if islands.file_sha(entry['path']) != entry['sha256']:
            raise ValueError('world mountain plan SHA changed')
        plan = api.load_mountain_plan(entry['path'],entry['identity'],checked)
        if plan.manifest['blend_policy'] != entry['blend_policy']:
            raise ValueError('world mountain blend policy changed')
        plans[entry['identity']] = entry
        del plan
    nz,nx = fields['elevation_m'].shape
    x = first_xz_m[0]+np.arange(nx)*spacing_m
    z = first_xz_m[1]+np.arange(nz)*spacing_m
    delta = np.zeros((nz,nx),np.float32)
    assigned = np.zeros((nz,nx),bool)
    from scipy.ndimage import map_coordinates
    current_plan_id = None
    plan = None
    for row in record['mountains']['products']:
        dm,rm = Path(row['derived_manifest']),Path(row['raw_manifest'])
        if islands.file_sha(dm)!=row['derived_manifest_sha256'] or islands.file_sha(rm)!=row['raw_manifest_sha256']:
            raise ValueError('world mountain raw/derived manifest SHA changed')
        derived=json.loads(dm.read_text(encoding='utf-8'));raw=json.loads(rm.read_text(encoding='utf-8'))
        if (local30._identity(derived)!=row['derived_identity'] or local30._identity(raw)!=row['raw_identity']
                or derived['identity']!=row['derived_identity'] or raw['identity']!=row['raw_identity']):
            raise ValueError('world mountain raw/derived identity mismatch')
        if current_plan_id != row['plan_identity']:
            entry=plans[row['plan_identity']]
            plan=api.load_mountain_plan(entry['path'],entry['identity'],checked)
            current_plan_id=plan.identity
        state=local30.tile_state(dm.parents[2],row['tile'],plate_identity=binding.product.source.identity,
            island_identity=checked.identity,island_condition_policy=binding.record['condition_policy'],
            mountain_plan_identity=plan.identity,mountain_blend_policy=plan.manifest['blend_policy'])
        if state['status']!='prepared':
            raise ValueError('world mountain derived cache is stale: '+str(state['reasons']))
        mb=derived['mountain_binding']
        if plan.manifest.get('peak_normalization_required'):
            nb=mb.get('peak_normalization',{})
            if not nb.get('path') or islands.file_sha(nb['path'])!=nb.get('sha256'):
                raise ValueError('world peak normalization SHA mismatch')
            normalization=json.loads(Path(nb['path']).read_text(encoding='utf-8'))
            api.validate_peak_normalization(plan,binding.product,normalization)
            if normalization['identity']!=nb.get('identity'):
                raise ValueError('world peak normalization identity differs')
        if (mb['plan_identity']!=plan.identity or mb['blend_policy']!=plan.manifest['blend_policy']
                or mb['raw_identity']!=raw['identity'] or mb['island_identity']!=checked.identity):
            raise ValueError('world mountain derived binding mismatch')
        for mp,m in ((dm,derived),(rm,raw)):
            spec=m['layers']['elevation_m']
            target=(mp.parent/spec['file']).resolve()
            if not target.is_relative_to(mp.parent.resolve()):
                raise ValueError('world mountain elevation escapes product')
            if islands.file_sha(target)!=spec['sha256']:
                raise ValueError('world mountain elevation SHA mismatch')
        if mb['raw_elevation_sha256']!=raw['layers']['elevation_m']['sha256']:
            raise ValueError('world mountain raw elevation binding differs')
        grid=derived['grid'];fx,fz=grid['first_sample_xz_m'];step=grid['spacing_m'];sz,sx=grid['shape_zx']
        ix=np.flatnonzero((x>=fx)&(x<=fx+(sx-1)*step))
        iz=np.flatnonzero((z>=fz)&(z<=fz+(sz-1)*step))
        if not len(ix) or not len(iz):continue
        xx,zz=np.meshgrid(x[ix],z[iz])
        native=np.load(dm.parent/derived['layers']['elevation_m']['file'],mmap_mode='r',allow_pickle=False)
        height=map_coordinates(native,[(zz-fz)/step,(xx-fx)/step],order=1,mode='nearest')
        base=binding.product.query(xx,zz)['elevation_m']
        weights=api.sample_mountain_weights(plan,binding.product,xx,zz)
        if plan.manifest.get('peak_normalization_required'):
            ready=[r['component_id'] for r in normalization['components'] if r['status']=='ready']
            components=api.sample_mountain_components(plan,binding.product,xx,zz)
            weights=np.where(np.isin(components,ready),weights,0.)
        window=np.ix_(iz,ix)
        use=(weights>0)&~assigned[window]
        patch=delta[window];patch[use]=(height-base)[use];delta[window]=patch
        mask=assigned[window];mask[use]=True;assigned[window]=mask
    fields=dict(fields)
    fields['elevation_m']=(fields['elevation_m']+delta).astype(np.float32)
    return fields,dict(record=record,input_file_sha256=islands.file_sha(path), binding_compatibility=compatibility,
                       mountain_reader=mountain_reader,
                       sampled_cells=int(assigned.sum()),nonzero_delta_cells=int(np.count_nonzero(delta)),
                       meaning='30m frozen derived-minus-analytic-base correction sampled at final world cell centres before erosion/hydrology')

