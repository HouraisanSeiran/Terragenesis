"""Explicit finite-source regional cache; no terrain generation is performed."""

import hashlib
import json
from pathlib import Path
import shutil
import time

import numpy as np

VERSION = 'pyramid-saved-region-v1'


def source_identity(source):
    digest = hashlib.sha256()
    with Path(source).open('rb') as stream:
        for chunk in iter(lambda: stream.read(1024 * 1024), b''):
            digest.update(chunk)
    return digest.hexdigest()


class SavedRegion:
    """Cache the explicitly bound saved 960m domain, never an infinite generator."""

    def __init__(self, source, identity, cache):
        self.source, self.cache = Path(source), Path(cache)
        self.identity = identity
        if source_identity(self.source) != identity:
            raise ValueError('Saved regional source identity mismatch')
        with np.load(self.source, allow_pickle=False) as data:
            self.origin = np.asarray(data['origin'], dtype=float)
            self.shape = data['bed'].shape
            self.spacing = float(data['spacing_m'])
        if self.spacing != 960 or len(self.shape) != 2:
            raise ValueError('Expected saved native 960m region')

    def contains(self, x, z):
        return (np.isfinite([x, z]).all()
                and self.origin[0] <= x < self.origin[0] + (self.shape[1] - 1) * self.spacing
                and self.origin[1] <= z < self.origin[1] + (self.shape[0] - 1) * self.spacing)

    def warm(self, x, z):
        if not self.contains(x, z):
            raise ValueError('Outside saved regional support')
        started = time.perf_counter()
        self.cache.mkdir(parents=True, exist_ok=True)
        target = self.cache / (self.identity + '.npz')
        hot = target.is_file()
        if hot and source_identity(target) != self.identity:
            raise ValueError('Cached regional payload identity mismatch')
        if not hot:
            temporary = target.with_suffix('.partial')
            shutil.copyfile(self.source, temporary)
            if source_identity(temporary) != self.identity:
                temporary.unlink()
                raise ValueError('Source changed during cache publication')
            temporary.replace(target)
        return dict(version=VERSION, source_identity=self.identity, cache_hit=hot,
                    seconds=time.perf_counter() - started, bytes=target.stat().st_size,
                    support='finite saved 960m full domain; no solve or extrapolation',
                    path=str(target))

    def read(self, x, z):
        report = self.warm(x, z)
        with np.load(report['path'], allow_pickle=False) as data:
            arrays = {name: data[name] for name in data.files}
        return arrays, report
