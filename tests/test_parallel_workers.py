"""Worker count stays under the Windows commit limit, and a pool that runs out of memory falls back."""
import multiprocessing

import pytest

from terrain_pipeline import parallel_workers
from terrain_pipeline.parallel_workers import WORKER_COMMIT_BYTES, pool_map, recommended_workers


def test_commit_limit_caps_workers(monkeypatch):
    monkeypatch.delenv("TG_WORKERS", raising=False)
    monkeypatch.setattr(parallel_workers.os, "cpu_count", lambda: 16)
    monkeypatch.setattr(parallel_workers, "commit_available_bytes", lambda: 4 * WORKER_COMMIT_BYTES)
    assert recommended_workers(100) == 3
    monkeypatch.setattr(parallel_workers, "commit_available_bytes", lambda: None)
    assert recommended_workers(100) == 15


def test_override_still_respects_commit_limit(monkeypatch):
    monkeypatch.setenv("TG_WORKERS", "12")
    monkeypatch.setattr(parallel_workers, "commit_available_bytes", lambda: 2 * WORKER_COMMIT_BYTES)
    assert recommended_workers(100) == 1


def _square_or_fail_in_child(value):
    if multiprocessing.parent_process() is not None:
        raise MemoryError("simulated commit failure in a worker")
    return value * value


def _fail_with_value_error(value):
    raise ValueError("a real bug")


def test_pool_map_falls_back_to_serial():
    assert pool_map(_square_or_fail_in_child, range(5), 2) == [0, 1, 4, 9, 16]


def test_pool_map_reraises_other_errors():
    with pytest.raises(ValueError):
        pool_map(_fail_with_value_error, range(3), 2)
