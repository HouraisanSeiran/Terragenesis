"""Stable configuration vocabulary and seeds for the world-generation kernels.

The existing dream-world-gen seed namespace is retained for saved-world continuity.
"""
import hashlib
import json

WORLD_TYPES = ('multi-continent', 'pangaea', 'archipelago', 'two-continents', 'inland-sea')
def canonical(value):
    return json.dumps(value, sort_keys=True, separators=(',', ':'), allow_nan=False, ensure_ascii=False)


def sha256_json(value):
    return hashlib.sha256(canonical(value).encode('utf-8')).hexdigest()


def derive_subseed(world_seed, purpose):
    """Stable per-purpose seed: SHA256(f'{world_seed}:dream-world-gen:{purpose}')[:8] little endian."""
    digest = hashlib.sha256(f'{world_seed}:dream-world-gen:{purpose}'.encode()).digest()
    return int.from_bytes(digest[:8], 'little')

