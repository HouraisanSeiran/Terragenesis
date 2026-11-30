"""Worker count for data-parallel steps: an auto-detected, recommended configuration.

``recommended_workers(tasks, per_worker_bytes)`` returns how many workers a step should use:
logical cores minus one (one core stays free for the caller and the OS), never more than the
number of independent tasks, and never more than half of the currently available physical
memory divided by the declared per-worker working set. The environment variable
``TG_WORKERS`` overrides the core-based choice (``TG_WORKERS=1`` forces serial execution);
the task cap still applies.

Parallel steps must produce results identical to serial execution: each task writes only its
own disjoint output and reads shared inputs read-only. Worker count never changes a value.
"""
from __future__ import annotations

import os

from .world_runtime import available_memory_bytes

ENV_OVERRIDE = "TG_WORKERS"
MEMORY_SHARE = 0.5          # at most this share of available memory for all workers together


def _override():
    raw = os.environ.get(ENV_OVERRIDE, "").strip()
    if not raw:
        return None
    try:
        value = int(raw)
    except ValueError as error:
        raise ValueError(f"{ENV_OVERRIDE} must be a positive integer, got {raw!r}") from error
    if value < 1:
        raise ValueError(f"{ENV_OVERRIDE} must be a positive integer, got {raw!r}")
    return value


def recommended_workers(tasks, per_worker_bytes=0):
    """Workers for ``tasks`` independent tasks, each holding about ``per_worker_bytes`` while running."""
    tasks = int(tasks)
    if tasks <= 1:
        return 1
    override = _override()
    workers = override if override is not None else max(1, (os.cpu_count() or 1) - 1)
    if per_worker_bytes and per_worker_bytes > 0:
        try:
            budget = available_memory_bytes() * MEMORY_SHARE
        except RuntimeError:
            return 1
        workers = min(workers, max(1, int(budget // per_worker_bytes)))
    return max(1, min(workers, tasks))
