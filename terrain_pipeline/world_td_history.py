"""Explicit replay of the immutable pre-unification TD source and dependencies."""
from __future__ import annotations

import hashlib
import importlib
import importlib.util
import json
from pathlib import Path
import sys
from types import ModuleType


def load_module(name):
    """Select historical source explicitly; verify its entire local source closure."""
    allowed = {"td_freeze", "td_freeze_v2", "td_freeze_v3", "td_freeze_v4", "td_freeze_v5", "td_freeze_v6"}
    if name not in allowed:
        raise ValueError("unknown historical TD module: " + name)
    root = Path(__file__).resolve().parents[1] / "legacy-code/weave-terrain-unification-20261115"
    manifest = json.loads((root / "manifest.json").read_text(encoding="utf-8"))
    for relative, expected in manifest["files"].items():
        source = root / relative
        if hashlib.sha256(source.read_bytes()).hexdigest() != expected:
            raise ValueError("historical terrain source hash mismatch: " + relative)
    dependencies = root / 'dependencies'
    records = json.loads((root / 'dependency-manifest.json').read_text(encoding='utf-8'))
    for relative, record in records.items():
        if hashlib.sha256((dependencies / relative).read_bytes()).hexdigest() != record['sha256']:
            raise ValueError('historical terrain dependency hash mismatch: ' + relative)
    package_name = "_terragenesis_td_history"
    if package_name not in sys.modules:
        package = ModuleType(package_name)
        package.__path__ = [str(root / "app/world_relief")]
        sys.modules[package_name] = package
    module = importlib.import_module(package_name + "." + name)
    if name == 'td_freeze_v6':
        # These names were retired before this migration. Restore the original
        # dependency bytes only for explicitly selected historical execution.
        for basename in ('irregular_drainage', 'irregular_grid'):
            qualified = 'terrain_pipeline.' + basename
            if qualified not in sys.modules:
                spec = importlib.util.spec_from_file_location(qualified, dependencies / 'terrain_pipeline' / (basename + '.py'))
                dependency = importlib.util.module_from_spec(spec)
                sys.modules[qualified] = dependency
                spec.loader.exec_module(dependency)
        module.terragenesis_root = lambda: dependencies
    return module


def replay(name, function, *args, historical=False, **kwargs):
    if historical is not True:
        raise ValueError("retired TD generation requires explicit historical=True; use canonical TD surface freeze")
    return getattr(load_module(name), function)(*args, **kwargs)
