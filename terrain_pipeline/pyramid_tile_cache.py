"""Save-local fixed-grid tiles, prepared explicitly or read without generation."""

import math
import os
from concurrent.futures import FIRST_COMPLETED, wait
from dataclasses import dataclass
from pathlib import Path

import numpy as np

from terrain_pipeline.common_infra import (
    MAX_METADATA,
    atomic_write,
    canonical_json,
    json_sha256,
    require_sha256_hex,
    sha256_chunks,
    strict_json,
)

SCHEMA = "pyramid-tile-cache-v1"


def _positive_int(value):
    return type(value) is int and value > 0


@dataclass(frozen=True, init=False)
class TileRequest:
    """Complete metric grid geometry, (rows, cols), and estimated peak bytes per job.

    Geometry must include the signed tile index, core/expanded bounds, and grid
    origin and spacing. The estimate covers the builder, cache I/O and arrays;
    it controls dispatch and does not affect tile identity.
    """

    _geometry_json: str
    shape: tuple[int, int]
    working_bytes: int

    def __init__(self, *, geometry, shape, working_bytes):
        shape = tuple(shape)
        if len(shape) != 2 or not all(map(_positive_int, shape)):
            raise ValueError("tile shape must be two positive integers")
        if not isinstance(geometry, dict) or not geometry:
            raise ValueError("tile geometry must be a nonempty JSON mapping")
        if not _positive_int(working_bytes):
            raise ValueError("tile working bytes must be positive")
        object.__setattr__(self, "_geometry_json", canonical_json(geometry))
        object.__setattr__(self, "shape", shape)
        object.__setattr__(self, "working_bytes", working_bytes)

    @property
    def geometry(self):
        return strict_json(self._geometry_json)


def _dtype(value):
    dtype = np.dtype(value)
    if dtype.kind not in "biuf" or dtype.itemsize > 8:
        raise ValueError("tile fields must be fixed-width numeric or boolean arrays")
    return dtype.newbyteorder("<")


def _field_record(array):
    return {"dtype": array.dtype.str, "sha256": sha256_chunks(memoryview(array).cast("B"))}


class TileCache:
    """One source and level within a save; config must identify all generation inputs."""

    def __init__(self, save_root, *, source_identity, world_seed, level, config):
        require_sha256_hex(source_identity, "source_identity")
        if type(world_seed) is not int or not 0 <= world_seed < 2**64:
            raise ValueError("world_seed must be an unsigned 64-bit integer")
        if not isinstance(level, str) or not level:
            raise ValueError("tile level must be a nonempty string")
        if not isinstance(config, dict):
            raise ValueError("tile config must be a JSON mapping")
        self._scope = {
            "schema": SCHEMA,
            "source_identity": source_identity,
            "world_seed": world_seed,
            "level": level,
            "config_sha256": json_sha256(config),
        }
        self._directory = Path(save_root) / "pyramid_tiles" / json_sha256(self._scope)

    def _metadata(self, request):
        return dict(self._scope, geometry=request.geometry, shape=list(request.shape))

    def identity(self, request):
        """Content-independent key for the inputs to a deterministic tile."""
        return json_sha256(self._metadata(request))

    def _path(self, request):
        return self._directory / (self.identity(request) + ".tile")

    def read(self, request):
        """Return validated read-only fields, or None for a missing tile."""
        try:
            stream = self._path(request).open("rb")
        except FileNotFoundError:
            return None
        with stream:
            header = stream.readline(MAX_METADATA + 1)
            if len(header) > MAX_METADATA or not header.endswith(b"\n"):
                raise ValueError("invalid tile header size")
            manifest = strict_json(header)
            if (
                not isinstance(manifest, dict)
                or set(manifest) != {"metadata", "identity", "fields", "manifest_sha256"}
                or manifest.get("metadata") != self._metadata(request)
                or manifest.get("identity") != self.identity(request)
            ):
                raise ValueError("tile identity mismatch")
            if manifest.pop("manifest_sha256") != json_sha256(manifest):
                raise ValueError("tile manifest digest mismatch")
            fields = manifest["fields"]
            if not isinstance(fields, dict) or not fields:
                raise ValueError("tile has no fields")
            dtypes = {name: _dtype(fields[name]["dtype"]) for name in sorted(fields)}
            size = math.prod(request.shape) * sum(dtype.itemsize for dtype in dtypes.values())
            if size > request.working_bytes or size + len(header) != os.fstat(stream.fileno()).st_size:
                raise ValueError("tile payload size mismatch or exceeds working bytes")
            arrays = {}
            for name, dtype in dtypes.items():
                array = np.fromfile(stream, dtype=dtype, count=math.prod(request.shape))
                array = array.reshape(request.shape)
                if _field_record(array) != fields[name]:
                    raise ValueError(f"tile field digest mismatch: {name}")
                array.setflags(write=False)
                arrays[name] = array
            return arrays

    def prepare(self, request, build):
        """Reuse or atomically publish the named 2D arrays from build(request)."""
        existing = self.read(request)
        if existing is not None:
            return existing
        values = build(request)
        if not isinstance(values, dict) or not values or not all(
            isinstance(name, str) and name for name in values
        ):
            raise ValueError("tile builder must return named fields")
        arrays = {}
        size = 0
        for name, value in sorted(values.items()):
            if not isinstance(value, np.ndarray) or value.shape != request.shape:
                raise ValueError(f"tile field shape mismatch: {name}")
            dtype = _dtype(value.dtype)
            size += value.size * dtype.itemsize
            if size > request.working_bytes:
                raise ValueError("tile payload exceeds working bytes")
            array = np.ascontiguousarray(value, dtype=dtype)
            if dtype.kind == "f" and not np.isfinite(array).all():
                raise ValueError(f"tile field must be finite: {name}")
            arrays[name] = array
        fields = {name: _field_record(array) for name, array in arrays.items()}
        manifest = dict(metadata=self._metadata(request), identity=self.identity(request), fields=fields)
        manifest["manifest_sha256"] = json_sha256(manifest)
        header = (canonical_json(manifest) + "\n").encode("ascii")
        if len(header) > MAX_METADATA:
            raise ValueError("tile header exceeds metadata budget")

        def write(stream):
            stream.write(header)
            for array in arrays.values():
                stream.write(memoryview(array).cast("B"))

        try:
            atomic_write(self._path(request), write, overwrite=False)
        except FileExistsError:
            existing = self.read(request)
            if existing is None or {name: _field_record(value) for name, value in existing.items()} != fields:
                raise ValueError("conflicting deterministic tile results") from None
            return existing
        for name, array in arrays.items():
            arrays[name] = view = array.view()
            view.setflags(write=False)
        return arrays

    def warmup(self, requests, build, *, executor, memory_budget_bytes, max_workers):
        """Prepare requested tiles within one batch's byte and concurrency limits.

        The caller owns the executor and can invoke this from its background
        coordinator for neighbor prefetch. Do not run this coordinator as a job
        on the same executor. No arrays are retained by completed jobs.
        """
        if not _positive_int(memory_budget_bytes) or not _positive_int(max_workers):
            raise ValueError("tile warmup requires positive byte and worker budgets")
        distinct = {}
        for request in requests:
            if request.working_bytes > memory_budget_bytes:
                raise ValueError("one tile exceeds the warmup byte budget")
            key = self.identity(request)
            if key not in distinct or request.working_bytes > distinct[key].working_bytes:
                distinct[key] = request
        pending = {}
        reserved = 0

        def reclaim():
            nonlocal reserved
            done, _ = wait(pending, return_when=FIRST_COMPLETED)
            for job in done:
                reserved -= pending.pop(job)
                job.result()

        try:
            for key, request in distinct.items():
                while len(pending) >= max_workers or reserved + request.working_bytes > memory_budget_bytes:
                    reclaim()
                job = executor.submit(_prepare_tile, self, request, build)
                pending[job] = request.working_bytes
                reserved += request.working_bytes
            while pending:
                reclaim()
        except BaseException:
            for job in pending:
                job.cancel()
            # A canceled job cannot publish; drain any job already running.
            for job in pending:
                if not job.cancelled():
                    wait((job,))
            raise
        return tuple(distinct)


def _prepare_tile(cache, request, build):
    cache.prepare(request, build)
