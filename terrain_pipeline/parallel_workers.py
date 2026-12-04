"""Worker count for data-parallel steps: an auto-detected, recommended configuration.

``recommended_workers(tasks, per_worker_bytes)`` returns how many workers a step should use:
logical cores minus one (one core stays free for the caller and the OS), never more than the
number of independent tasks, and never more than half of the currently available physical
memory divided by the declared per-worker working set. On Windows the count is also held under
the remaining commit limit (physical memory plus page file): every spawned worker commits about
``WORKER_COMMIT_BYTES`` just by importing numpy and scipy (their OpenBLAS buffers), although it
touches little of it, and a pool that exceeds the limit dies with MemoryError, "paging file too
small" or BrokenProcessPool. The environment variable ``TG_WORKERS`` overrides the core-based
choice (``TG_WORKERS=1`` forces serial execution); the task and memory caps still apply.

``pool_map(function, tasks, workers)`` runs the tasks in a process pool and, if the pool fails
for lack of memory, retries with half the workers and finally in this process.

Parallel steps must produce results identical to serial execution: each task writes only its
own disjoint output and reads shared inputs read-only. Worker count never changes a value.
"""
from __future__ import annotations

import os
import sys

from .world_runtime import available_memory_bytes

ENV_OVERRIDE = "TG_WORKERS"
MEMORY_SHARE = 0.5          # at most this share of available memory for all workers together
COMMIT_SHARE = 0.75         # at most this share of the remaining Windows commit limit
WORKER_COMMIT_BYTES = 1 << 30   # commit charge of one worker after importing numpy, scipy and numba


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


def commit_available_bytes():
    """Windows: commit charge still available (physical memory plus page file). None elsewhere or on failure."""
    if sys.platform != "win32":
        return None
    import ctypes

    class MEMORYSTATUSEX(ctypes.Structure):
        _fields_ = [("dwLength", ctypes.c_ulong), ("dwMemoryLoad", ctypes.c_ulong),
                    ("ullTotalPhys", ctypes.c_ulonglong), ("ullAvailPhys", ctypes.c_ulonglong),
                    ("ullTotalPageFile", ctypes.c_ulonglong), ("ullAvailPageFile", ctypes.c_ulonglong),
                    ("ullTotalVirtual", ctypes.c_ulonglong), ("ullAvailVirtual", ctypes.c_ulonglong),
                    ("ullAvailExtendedVirtual", ctypes.c_ulonglong)]

    status = MEMORYSTATUSEX()
    status.dwLength = ctypes.sizeof(MEMORYSTATUSEX)
    if not ctypes.windll.kernel32.GlobalMemoryStatusEx(ctypes.byref(status)):
        return None
    return int(status.ullAvailPageFile)


def recommended_workers(tasks, per_worker_bytes=0):
    """Workers for ``tasks`` independent tasks, each holding about ``per_worker_bytes`` while running."""
    tasks = int(tasks)
    if tasks <= 1:
        return 1
    override = _override()
    workers = override if override is not None else max(1, (os.cpu_count() or 1) - 1)
    per_worker = max(0, per_worker_bytes or 0)
    if per_worker > 0:
        try:
            budget = available_memory_bytes() * MEMORY_SHARE
        except RuntimeError:
            return 1
        workers = min(workers, max(1, int(budget // per_worker)))
    commit = commit_available_bytes()
    if commit is not None:
        workers = min(workers, max(1, int(commit * COMMIT_SHARE // (WORKER_COMMIT_BYTES + per_worker))))
    return max(1, min(workers, tasks))


def _memory_failure(error):
    from concurrent.futures.process import BrokenProcessPool
    if isinstance(error, (BrokenProcessPool, MemoryError)):
        return True
    # A worker that cannot map a DLL for lack of commit raises ImportError/OSError
    # ("The paging file is too small", Windows error 1455).
    text = str(error)
    return isinstance(error, (ImportError, OSError)) and ("1455" in text or "paging file" in text.lower()
                                                           or "页面文件" in text)


def pool_map(function, tasks, workers):
    """list(map(function, tasks)) in ``workers`` processes; on a memory failure retry with half, finally serially.

    Results do not depend on the worker count, so a retry returns exactly what the first attempt would have."""
    tasks = list(tasks)
    workers = max(1, min(int(workers), len(tasks)))
    while workers > 1:
        from concurrent.futures import ProcessPoolExecutor
        try:
            with ProcessPoolExecutor(max_workers=workers) as pool:
                return list(pool.map(function, tasks))
        except Exception as error:
            if not _memory_failure(error):
                raise
            fallback = workers // 2
            print(f"terragenesis: worker pool of {workers} ran out of memory ({type(error).__name__}); "
                  f"retrying with {max(1, fallback)}. Set {ENV_OVERRIDE}=<n> to choose fewer workers.",
                  file=sys.stderr, flush=True)
            workers = fallback
    return [function(task) for task in tasks]
