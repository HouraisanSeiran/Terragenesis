"""Read-only frozen local-terrain lineage validation."""
import hashlib
import json
from pathlib import Path
SCHEMA = 'terragenesis-local30-v1'
RUNTIME_KEYS = frozenset({'seconds', 'gate', 'available_bytes'})
def tile_manifest_path(world_root, tile):
    return Path(world_root) / 'local30' / tile / 'manifest.json'


def _identity(manifest):
    return hashlib.sha256(json.dumps({k: v for k, v in manifest.items() if k not in ('identity', 'source_path')},
                                     sort_keys=True, separators=(',', ':'), allow_nan=False).encode()).hexdigest()


def tile_state(world_root, tile, *, plate_identity, world_layer_identity=None,island_identity=None,island_condition_policy=None,
               mountain_plan_identity=None,mountain_blend_policy=None):
    """Read-only. status 'unprepared' (no manifest), 'prepared' (matches the current plate/world layer) or 'stale'.

    A stale tile lists its reasons: other plate identity, other lineage / world-layer identity, a manifest whose own
    identity does not recompute, or the legacy format that put run-time fields (seconds, gate) into the identity.
    """
    mp = tile_manifest_path(world_root, tile)
    if not mp.is_file():
        return dict(status='unprepared', reasons=[])
    try:
        m = json.loads(mp.read_text(encoding='utf-8'))
        if not isinstance(m, dict):
            raise ValueError('manifest is not an object')
    except (OSError, ValueError) as exc:
        return dict(status='stale', reasons=[f'manifest unreadable: {exc}'])
    reasons = []
    if m.get('schema') != SCHEMA:
        reasons.append(f'schema {m.get("schema")!r} != {SCHEMA!r}')
    if m.get('plate_identity') != plate_identity:
        reasons.append(f'plate identity changed (cached {m.get("plate_identity")}, current {plate_identity})')
    expected_lineage = ([plate_identity] + ([world_layer_identity] if world_layer_identity else [])
                        + ([island_identity] if island_identity else [])
                        + ([mountain_plan_identity] if mountain_plan_identity else []))
    if m.get('mountain_plan_identity') != mountain_plan_identity:
        reasons.append('mountain plan identity changed (including removal)')
    if m.get('mountain_blend_policy') != mountain_blend_policy:
        reasons.append('mountain blend policy changed')
    if m.get('island_identity') != island_identity:
        reasons.append('island identity changed (including removal of an island product)')
    if m.get('island_condition_policy') != island_condition_policy:
        reasons.append('island condition policy changed')
    if island_identity is not None:
        from . import world_island_binding as islands
        from .world_config import sha256_json
        saved_binding = m.get('ocean_island_binding')
        try:
            if not isinstance(saved_binding, dict):
                raise ValueError('cached ocean island binding is missing')
            current_binding = dict(saved_binding, imported_sha256=islands.island_producer_stack(saved_binding.get('island_algorithm')))
            current_binding['identity'] = sha256_json({k:v for k,v in current_binding.items() if k!='identity'})
            islands.validate_saved_binding(saved_binding, current_binding)
        except (OSError, ValueError) as exc:
            reasons.append('ocean island reader changed: ' + str(exc))
    if m.get('lineage') != expected_lineage:
        reasons.append('lineage differs from the current plate/world-layer lineage')
    if m.get('world_layer_identity') != world_layer_identity:
        reasons.append(f'world layer identity changed (cached {m.get("world_layer_identity")}, current {world_layer_identity})')
    gen = m.get('generator')
    if isinstance(gen, dict) and RUNTIME_KEYS & set(gen):
        reasons.append('legacy format: run-time fields (' + ', '.join(sorted(RUNTIME_KEYS & set(gen))) + ') are inside the identity')
    try:
        if _identity(m) != m.get('identity'):
            reasons.append('manifest identity does not recompute')
    except (TypeError, ValueError) as exc:
        reasons.append(f'manifest identity not computable: {exc}')
    return dict(status='stale' if reasons else 'prepared', reasons=reasons)

