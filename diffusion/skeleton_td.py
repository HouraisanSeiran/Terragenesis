"""Infinite world_skeleton conditioning and supervised 30 m Terrain Diffusion adapter.

Provides deterministic world-coordinate 30 m elevation windows conditioned on
``terrain_pipeline.world_skeleton.regional_surface`` at 7,680 m spacing.
Torch and upstream ``terrain_diffusion`` are imported lazily inside worker
execution only; importing this module on CPU never touches torch or CUDA.
"""
from __future__ import annotations

import hashlib
import json
import multiprocessing as mp
import os
from dataclasses import dataclass
from pathlib import Path
import queue
import sys
import threading
import time

import numpy as np

from diffusion.geography_physical import make_physical_map_factory
from diffusion.physical_config import PhysicalGenerationConfig
from diffusion.world_layout_backend import BUDGETS, BudgetExceeded, _child_rss_mib

CATEGORY = "A"
MODEL_ID = "terrain-diffusion-30m"
ANCHORED_MODEL_ID = "terrain-diffusion-30m-anchored-v1"
ANCHOR_MODE = "lowfreq-residual-v1"
DEFAULT_ANCHOR_SIGMA_M = 480.0
DEFAULT_ANCHOR_TRUNCATE = 3.5
DEFAULT_ANCHOR_SEA_DAMP_M = 15.0
NATIVE_SPACING_M = 30
CONDITIONING_SPACING_M = 7680
MAX_WINDOW_CELLS = 1337
PYRAMID_MAX_WINDOW_CELLS = 1664  # Includes the finite native anchoring halo.
PYRAMID_CONDITIONING_SOURCE = "p4-7680m-metric-bed-v1"
PYRAMID_PARENT_SPACING_M = 480
PYRAMID_WORKER_LIMIT_B = 1_500_000_000
PYRAMID_AGGREGATE_LIMIT_B = 2_000_000_000
_PYRAMID_RUN = threading.RLock()
_PYRAMID_THREAD_ENV = ("OPENBLAS_NUM_THREADS", "OMP_NUM_THREADS", "MKL_NUM_THREADS")


def _start_pyramid_worker(process):
    """Set thread limits before the spawn interpreter imports NumPy."""
    saved = {key: os.environ.get(key) for key in _PYRAMID_THREAD_ENV}
    try:
        for key in _PYRAMID_THREAD_ENV:
            os.environ[key] = "1"
        process.start()
    finally:
        for key, value in saved.items():
            if value is None:
                os.environ.pop(key, None)
            else:
                os.environ[key] = value

__all__ = [
    "CATEGORY",
    "MODEL_ID",
    "ANCHORED_MODEL_ID",
    "ANCHOR_MODE",
    "DEFAULT_ANCHOR_SIGMA_M",
    "DEFAULT_ANCHOR_TRUNCATE",
    "DEFAULT_ANCHOR_SEA_DAMP_M",
    "NATIVE_SPACING_M",
    "CONDITIONING_SPACING_M",
    "MAX_WINDOW_CELLS",
    "conditioning_source_id",
    "anchored_conditioning_source_id",
    "make_skeleton_factory",
    "generate_window",
    "skeleton_td_bed",
    "anchor_td_bed_to_skeleton",
    "skeleton_td_anchored_bed",
    "PyramidBedWindow",
    "PyramidHostBudget",
    "anchor_td_bed_to_pyramid",
    "pyramid_td_anchored_bed",
    "pyramid_conditioning_bounds",
    "diagnose_pyramid_cuda_startup",
]


@dataclass(frozen=True)
class PyramidBedWindow:
    """Explicit P4 elevation samples at regular metric cell centers, [z, x]."""

    bed_m: np.ndarray
    first_xz_m: tuple[float, float]
    spacing_m: int
    source_identity: str

    def __post_init__(self):
        origin = tuple(float(v) for v in self.first_xz_m)
        if len(origin) != 2 or not np.isfinite(origin).all():
            raise ValueError("Expected finite first cell center (x, z)")
        if self.spacing_m not in (CONDITIONING_SPACING_M, PYRAMID_PARENT_SPACING_M):
            raise ValueError("Expected a 7680 m conditioning grid or a 480 m P4 parent grid")
        if not isinstance(self.source_identity, str) or not self.source_identity.strip():
            raise ValueError("P4 source identity is required")
        arr = np.array(self.bed_m, dtype="<f8", order="C", copy=True)
        if arr.ndim != 2 or not arr.size or not np.isfinite(arr).all():
            raise ValueError("Expected a nonempty finite P4 metric bed")
        arr.flags.writeable = False
        object.__setattr__(self, "bed_m", arr)
        object.__setattr__(self, "first_xz_m", origin)

    def record(self):
        return {
            "source_identity": self.source_identity,
            "first_xz_m": list(self.first_xz_m),
            "spacing_m": int(self.spacing_m),
            "shape_zx": list(self.bed_m.shape),
            "bed_sha256": hashlib.sha256(memoryview(self.bed_m).cast("B")).hexdigest(),
            "bed_encoding": "<f8 C-order [z,x] metres",
        }

    def sample(self, xs, zs):
        """Bilinear sampling on outermost centers; extrapolation is an error."""
        grid = [(np.asarray(a, dtype=float) - first) / self.spacing_m
                for a, first in zip((xs, zs), self.first_xz_m)]
        for axis, count in zip(grid, self.bed_m.shape[::-1]):
            if not np.isfinite(axis).all() or np.any((axis < 0.0) | (axis > count - 1)):
                raise ValueError(f"P4 {self.spacing_m} m bed lacks requested sampling support")
        x, z = [a.ravel() for a in grid]
        ix, iz = (a.astype(np.intp) for a in (x, z))
        x2, z2 = np.minimum(ix + 1, self.bed_m.shape[1] - 1), np.minimum(iz + 1, self.bed_m.shape[0] - 1)
        wx, wz = x - ix, (z - iz)[:, None]
        arr = self.bed_m
        lo = (1 - wx) * arr[np.ix_(iz, ix)] + wx * arr[np.ix_(iz, x2)]
        hi = (1 - wx) * arr[np.ix_(z2, ix)] + wx * arr[np.ix_(z2, x2)]
        return (1 - wz) * lo + wz * hi


@dataclass(frozen=True)
class PyramidHostBudget:
    """Decimal byte limits; callers may only lower these candidate limits."""

    worker_bytes: int = PYRAMID_WORKER_LIMIT_B
    aggregate_bytes: int = PYRAMID_AGGREGATE_LIMIT_B

    def __post_init__(self):
        if (type(self.worker_bytes) is not int or type(self.aggregate_bytes) is not int or
                not 0 < self.worker_bytes <= PYRAMID_WORKER_LIMIT_B or
                not self.worker_bytes <= self.aggregate_bytes <= PYRAMID_AGGREGATE_LIMIT_B):
            raise ValueError("Pyramid host limits may only decrease and aggregate must cover the worker")


def conditioning_source_id() -> str:
    from terrain_pipeline.world_skeleton import REGIONAL_SKELETON

    return f"{MODEL_ID}:world_skeleton.{REGIONAL_SKELETON}"


def anchored_conditioning_source_id() -> str:
    from terrain_pipeline.world_skeleton import REGIONAL_SKELETON

    return f"{ANCHORED_MODEL_ID}:world_skeleton.{REGIONAL_SKELETON}"


def _validate_seed(world_seed) -> int:
    if isinstance(world_seed, bool) or not isinstance(world_seed, int) or world_seed < 0:
        raise ValueError("world_seed must be a nonnegative int")
    return int(world_seed)


def _validate_config(config: PhysicalGenerationConfig | None) -> PhysicalGenerationConfig:
    cfg = PhysicalGenerationConfig() if config is None else config
    if (
        not isinstance(cfg, PhysicalGenerationConfig)
        or cfg.native_resolution_m != NATIVE_SPACING_M
        or cfg.conditioning_spacing_m != CONDITIONING_SPACING_M
        or cfg.sea_datum_m != 0
    ):
        raise ValueError("wrong physical grid or sea datum for 30 m TD")
    if cfg.dtype != "fp32":
        raise ValueError("fp32 required for supervised TD inference")
    return cfg


def make_skeleton_factory(world_seed: int, config: PhysicalGenerationConfig | None = None, *,
                          historical: bool = False, conditioning_bed: PyramidBedWindow | None = None):
    """Build a 7,680 m conditioning factory backed by infinite ``regional_surface``.

    ``historical=True`` replays the retired skeleton only (see world_skeleton.regional_surface).
    """
    seed = _validate_seed(world_seed)
    cfg = _validate_config(config)
    if conditioning_bed is not None and (historical or not isinstance(conditioning_bed, PyramidBedWindow) or
                                         conditioning_bed.spacing_m != CONDITIONING_SPACING_M):
        raise ValueError("P4 conditioning requires a 7680 m bed and nonhistorical execution")
    physical = make_physical_map_factory(seed, cfg)

    def sample_raw(x1, z1, x2, z2):
        values = physical.sample_raw(x1, z1, x2, z2)
        x = np.arange(x1, x2, dtype=np.float64)[None, :] * cfg.conditioning_spacing_m
        z = np.arange(z1, z2, dtype=np.float64)[:, None] * cfg.conditioning_spacing_m
        if conditioning_bed is None:
            from terrain_pipeline.world_skeleton import regional_surface

            elevation, _ = regional_surface(seed, x, z, historical=historical)
        else:
            elevation = conditioning_bed.sample(x, z)
        old_elevation = values[0].copy()
        # Rebase lapse temperature and orographic precipitation to match skeleton elevation.
        values[1] = np.clip(
            values[1] + 0.0065 * (np.maximum(old_elevation, 0.0) - np.maximum(elevation, 0.0)),
            -35.0,
            38.0,
        )
        values[3] = np.clip(
            values[3] + 0.08 * (np.maximum(old_elevation - 1800.0, 0.0) - np.maximum(elevation - 1800.0, 0.0)),
            100.0,
            3200.0,
        )
        values[0] = elevation.astype(np.float32)
        return values

    def sample_full(x1, z1, x2, z2):
        import torch

        values = physical.finalize(sample_raw(x1, z1, x2, z2))
        values[0] = np.sign(values[0]) * np.sqrt(np.abs(values[0]))
        return torch.from_numpy(values)

    sample_full.sample_raw = sample_raw
    sample_full.finalize = physical.finalize
    return sample_full


def _grid_origin(x0_m: float | int, z0_m: float | int) -> tuple[int, int]:
    ix0 = int(round(float(x0_m) / NATIVE_SPACING_M))
    iz0 = int(round(float(z0_m) / NATIVE_SPACING_M))
    if (
        abs(float(x0_m) - ix0 * NATIVE_SPACING_M) > 1e-6
        or abs(float(z0_m) - iz0 * NATIVE_SPACING_M) > 1e-6
    ):
        raise ValueError("x0_m and z0_m must lie on the 30 m native grid")
    return ix0, iz0


def _install_worker_memory_limit(limit, *, observe=False):
    """Install a worker-side OS allocation ceiling before loading the model."""
    if sys.platform == "win32":
        import ctypes
        from ctypes import wintypes

        size = ctypes.c_size_t
        integer = ctypes.c_longlong

        class Basic(ctypes.Structure):
            _fields_ = [
                ("process_time", integer), ("job_time", integer), ("flags", wintypes.DWORD),
                ("working_min", size), ("working_max", size), ("active", wintypes.DWORD),
                ("affinity", size), ("priority", wintypes.DWORD), ("scheduling", wintypes.DWORD),
            ]

        class Extended(ctypes.Structure):
            _fields_ = [
                ("basic", Basic), ("io", integer * 6), ("process_limit", size),
                ("job_limit", size), ("peak_process", size), ("peak_job", size),
            ]

        kernel = ctypes.WinDLL("kernel32", use_last_error=True)
        kernel.CreateJobObjectW.argtypes = [ctypes.c_void_p, wintypes.LPCWSTR]
        kernel.CreateJobObjectW.restype = wintypes.HANDLE
        kernel.GetCurrentProcess.restype = wintypes.HANDLE
        kernel.SetInformationJobObject.argtypes = [wintypes.HANDLE, ctypes.c_int, ctypes.c_void_p, wintypes.DWORD]
        kernel.AssignProcessToJobObject.argtypes = [wintypes.HANDLE, wintypes.HANDLE]
        kernel.CloseHandle.argtypes = [wintypes.HANDLE]
        job = kernel.CreateJobObjectW(None, None)
        if not job:
            raise ctypes.WinError(ctypes.get_last_error())
        info = Extended()
        info.basic.flags = 0x100 | 0x200 | 0x2000  # process limit, job limit, kill on close
        info.process_limit = info.job_limit = limit
        port = None
        if observe:
            class Association(ctypes.Structure):
                _fields_ = [("key", ctypes.c_void_p), ("port", wintypes.HANDLE)]

            kernel.CreateIoCompletionPort.argtypes = [wintypes.HANDLE, wintypes.HANDLE, size, wintypes.DWORD]
            kernel.CreateIoCompletionPort.restype = wintypes.HANDLE
            kernel.GetQueuedCompletionStatus.argtypes = [
                wintypes.HANDLE, ctypes.POINTER(wintypes.DWORD), ctypes.POINTER(size),
                ctypes.POINTER(ctypes.c_void_p), wintypes.DWORD,
            ]
            kernel.QueryInformationJobObject.argtypes = [
                wintypes.HANDLE, ctypes.c_int, ctypes.c_void_p, wintypes.DWORD, ctypes.c_void_p,
            ]
            port = kernel.CreateIoCompletionPort(wintypes.HANDLE(-1), None, 0, 1)
            association = Association(1, port)
            if not port or not kernel.SetInformationJobObject(job, 7, ctypes.byref(association),
                                                            ctypes.sizeof(association)):
                error = ctypes.get_last_error()
                if port:
                    kernel.CloseHandle(port)
                kernel.CloseHandle(job)
                raise ctypes.WinError(error)
        if not (kernel.SetInformationJobObject(job, 9, ctypes.byref(info), ctypes.sizeof(info)) and
                kernel.AssignProcessToJobObject(job, kernel.GetCurrentProcess())):
            error = ctypes.get_last_error()
            if port:
                kernel.CloseHandle(port)
            kernel.CloseHandle(job)
            raise ctypes.WinError(error)
        # The worker owns both handles until process exit.
        if not observe:
            return None

        def snapshot():
            peak = Extended()
            if not kernel.QueryInformationJobObject(job, 9, ctypes.byref(peak), ctypes.sizeof(peak), None):
                raise ctypes.WinError(ctypes.get_last_error())
            events = []
            value, key, pointer = wintypes.DWORD(), size(), ctypes.c_void_p()
            while kernel.GetQueuedCompletionStatus(port, ctypes.byref(value), ctypes.byref(key),
                                                   ctypes.byref(pointer), 0):
                if value.value in (9, 10):
                    events.append({"message": int(value.value), "pid": pointer.value})
            return {"peak_process_commit_bytes": peak.peak_process, "peak_job_commit_bytes": peak.peak_job,
                    "job_memory_limit_events": events}

        return snapshot

    import resource

    current, maximum = resource.getrlimit(resource.RLIMIT_AS)
    limits = [v for v in (limit, current, maximum) if v != resource.RLIM_INFINITY]
    ceiling = min(limits)
    resource.setrlimit(resource.RLIMIT_AS, (ceiling, ceiling))
    return None


def _check_pyramid_budget(budget, worker_bytes, caller_bytes):
    if worker_bytes > budget.worker_bytes:
        raise BudgetExceeded("pyramid_worker_bytes", worker_bytes,
                             f"worker tree RSS exceeds {budget.worker_bytes} decimal bytes")
    if worker_bytes + caller_bytes > budget.aggregate_bytes:
        raise BudgetExceeded("pyramid_aggregate_bytes", worker_bytes + caller_bytes,
                             f"candidate caller and worker RSS exceed {budget.aggregate_bytes} decimal bytes")


def _load_pyramid_model(torch, model_class, folder, device, *, progress=None):
    """Instantiate FP32 checkpoint structure on meta and stage just one tensor."""
    from math import prod

    with torch.device("meta"):
        model = model_class.from_config(model_class.load_config(str(folder)))
    state = model.state_dict()
    path = folder / "diffusion_pytorch_model.safetensors"
    with path.open("rb") as stream:
        header_size = int.from_bytes(stream.read(8), "little")
        if not 0 < header_size <= 1_000_000:
            raise ValueError("Invalid local TD checkpoint header length")
        header = json.loads(stream.read(header_size))
        if set(header) - {"__metadata__"} != set(state):
            raise ValueError("Local TD checkpoint keys differ from model structure")
        payload_size = path.stat().st_size - 8 - header_size
        for key, spec in sorted(((k, header[k]) for k in state), key=lambda item: item[1]["data_offsets"][0]):
            shape, (first, last) = spec["shape"], spec["data_offsets"]
            if (spec["dtype"] != "F32" or list(state[key].shape) != shape or
                    not 0 <= first <= last <= payload_size or last - first != prod(shape) * 4):
                raise ValueError(f"Incompatible local TD tensor: {key}")
            stream.seek(8 + header_size + first)
            # np.fromfile allocates only this tensor and does not map the whole
            # checkpoint. CPU fixture can retain it; CUDA releases it after copy.
            if progress is not None:
                progress.update(stage="reading_weight", model=folder.name, tensor=key,
                                tensor_bytes=last - first, dtype=spec["dtype"])
            data = np.fromfile(stream, dtype="<f4", count=prod(shape)).reshape(shape)
            if progress is not None:
                progress["stage"] = "copying_weight"
            state[key] = torch.from_numpy(data).to(device)
            del data
    if progress is not None:
        progress.clear()
        progress.update(stage="assigning_weights", model=folder.name)
    model.load_state_dict(state, strict=True, assign=True)
    if any(tensor.is_meta for tensor in (*model.parameters(), *model.buffers())):
        raise ValueError("Local TD checkpoint left an uninitialized tensor")
    return model


class _PyramidWatch:
    """Sample while the queue is transferring, not only when its reads time out."""

    def __init__(self, process, budget):
        import psutil

        self.process = process
        self.budget = budget
        self.caller = psutil.Process()
        self.worker = psutil.Process(process.pid)
        self.psutil = psutil
        self.peak_worker = self.peak_aggregate = 0
        self.error = None
        self.done = threading.Event()
        self.thread = threading.Thread(target=self._run, daemon=True)
        self.thread.start()

    def _run(self):
        children = []
        try:
            while not self.done.is_set():
                try:
                    with self.worker.oneshot():
                        own = self.worker.memory_info()
                        children = self.worker.children(recursive=True)
                    child_bytes = 0
                    for child in children:
                        try:
                            child_bytes += child.memory_info().rss
                        except self.psutil.NoSuchProcess:
                            pass
                except self.psutil.NoSuchProcess:
                    break
                caller = self.caller.memory_info().rss
                total = own.rss + child_bytes
                worker_peak = max(total, getattr(own, "peak_wset", own.rss))
                self.peak_worker = max(self.peak_worker, worker_peak)
                self.peak_aggregate = max(self.peak_aggregate, total + caller)
                _check_pyramid_budget(self.budget, worker_peak, 0)
                _check_pyramid_budget(self.budget, total, caller)
                self.done.wait(.05)
        except Exception as error:
            self.error = error
            for child in reversed(children):
                try:
                    child.kill()
                except self.psutil.NoSuchProcess:
                    pass
            try:
                self.worker.kill()
            except self.psutil.NoSuchProcess:
                pass

    def close(self):
        self.done.set()
        self.thread.join()
        if self.error is not None:
            raise self.error


def _configure_candidate_cuda(torch, stage):
    cuda = torch.cuda
    stage("select_device")
    cuda.set_device(0)
    stage("device_properties")
    total = cuda.get_device_properties(0).total_memory
    stage("allocator_limit")
    cuda.set_per_process_memory_fraction(min(1.0, BUDGETS["gpu_peak_mib"] * 2**20 / total), device=0)
    stage("allocator_stats")
    cuda.reset_peak_memory_stats(0)


def _startup_probe(import_torch, install_limit, memory_snapshot):
    """Shared startup sequence; injected dependencies allow zero-CUDA tests."""
    report, phase, job = [], "install_host_limit", None

    def stage(name):
        nonlocal phase
        report.append(dict(phase=phase, **memory_snapshot(job)))
        phase = name

    try:
        job = install_limit()
        stage("import_torch")
        torch = import_torch()
        _configure_candidate_cuda(torch, stage)
        stage("complete")
    except Exception as error:
        stage("failed")
        evidence = any(row.get("job_memory_limit_events") for row in report)
        return dict(ok=False, failed_phase=report[-1]["phase"], error_type=type(error).__name__,
                    error=str(error), stages=report,
                    classification=("windows_job_limit_reported" if evidence else "cause_unconfirmed"))
    return dict(ok=True, stages=report, classification="startup_succeeded")


def _pyramid_process_snapshot(job):
    import psutil

    memory = psutil.Process().memory_info()
    result = dict(rss_bytes=memory.rss, private_commit_bytes=getattr(memory, "private", None))
    if job is not None:
        result.update(job())
    return result


def _diagnostic_worker(sender, budget):
    import importlib

    sender.send(_startup_probe(lambda: importlib.import_module("torch"),
                               lambda: _install_worker_memory_limit(budget.worker_bytes, observe=True),
                               _pyramid_process_snapshot))


def diagnose_pyramid_cuda_startup():
    """Explicitly initialize CUDA under candidate limits with no terrain model or weights."""
    import psutil

    budget = PyramidHostBudget()
    _check_pyramid_budget(budget, budget.worker_bytes, psutil.Process().memory_info().rss)
    if not _PYRAMID_RUN.acquire(blocking=False):
        raise BudgetExceeded("pyramid_worker_count", 2, "at most one opt-in candidate per caller")
    context = mp.get_context("spawn")
    watch = None
    receiver, sender = context.Pipe(duplex=False)
    process = context.Process(target=_diagnostic_worker, args=(sender, budget))
    try:
        _start_pyramid_worker(process)
        sender.close()
        watch = _PyramidWatch(process, budget)
        if not receiver.poll(30.0):
            raise RuntimeError("CUDA startup diagnostic exceeded its 30 second deadline")
        try:
            result = receiver.recv()
        except EOFError:
            if watch.error is not None:
                raise watch.error
            raise RuntimeError("CUDA startup worker exited without diagnostics") from None
        watch.close()
        return dict(result, worker_limit_bytes=budget.worker_bytes, aggregate_limit_bytes=budget.aggregate_bytes,
                    sampled_worker_peak_bytes=watch.peak_worker, sampled_aggregate_peak_bytes=watch.peak_aggregate,
                    model_weights_loaded=False)
    finally:
        try:
            if process.pid is not None:
                if process.is_alive():
                    process.kill()
                process.join(timeout=5)
            if watch is not None:
                watch.close()
        finally:
            receiver.close()
            sender.close()
            _PYRAMID_RUN.release()


def _worker(record, result_queue, conditioning_bed=None):
    deliver = result_queue.put if conditioning_bed is None else result_queue.send
    job = None
    progress = {"stage": "installing_limit"}
    cuda = None
    try:
        if conditioning_bed is not None:
            job = _install_worker_memory_limit(record["host_budget"]["worker_bytes"], observe=True)
        import torch
        from diffusion.paths import ROOT, inside
        if conditioning_bed is not None:
            _configure_candidate_cuda(torch, lambda stage: progress.update(stage=stage))
            cuda = torch.cuda
            progress["stage"] = "loading_pipeline"

        config = PhysicalGenerationConfig.from_record(record["config"])
        factory = make_skeleton_factory(record["seed"], config, historical=bool(record.get("historical", False)),
                                        conditioning_bed=conditioning_bed)
        model = json.loads((inside(config.model_dir) / "config.json").read_text(encoding="utf-8"))
        if (
            model["native_resolution"] != NATIVE_SPACING_M
            or model["native_resolution"] * model["latent_compression"] * 32 != CONDITIONING_SPACING_M
        ):
            raise ValueError("checkpoint grid mismatch")
        if conditioning_bed is not None and any(model.get(key, default) != default for key, default in (
            ("T", 2), ("coarse_pooling", 1), ("onestep_latent", False),
            ("decoder_tile_size", 512), ("decoder_tile_stride", 384),
        )):
            raise ValueError("Checkpoint tiling differs from the P4 conditioning dependency plan")
        upstream = json.loads((ROOT / "runtime/upstream.json").read_text(encoding="utf-8"))
        sys.path.insert(0, str(inside(upstream["source"])))
        from terrain_diffusion.inference.world_pipeline import WorldPipeline

        class SkeletonPipeline(WorldPipeline):
            def _init_conditioning(self):
                self.synthetic_map_factory = factory

        if conditioning_bed is None:
            if not torch.cuda.is_available():
                raise RuntimeError("CUDA required; no silent fallback")
            total = torch.cuda.get_device_properties(0).total_memory
            torch.cuda.set_per_process_memory_fraction(
                min(1.0, BUDGETS["gpu_peak_mib"] * 2**20 / total), device=0)
            torch.cuda.reset_peak_memory_stats(0)
        torch.set_num_threads(2)
        model_folder = inside(config.model_dir)
        options = dict(
            seed=record["seed"],
            latents_batch_size=1,
            torch_compile=False,
            dtype=None,
            caching_strategy="direct",
            cache_limit=64 * 1024 * 1024,
            cond_snr=list(config.cond_snr),
        )
        if conditioning_bed is None:
            pipeline = SkeletonPipeline.from_pretrained(str(model_folder), **options)
        else:
            from terrain_diffusion.models.edm_unet import EDMUnet2D

            pipeline = SkeletonPipeline(**{**SkeletonPipeline.load_config(str(model_folder)), **options})
            for field, folder in (
                ("coarse_model", pipeline.COARSE_MODEL_FOLDER), ("base_model", pipeline.BASE_MODEL_FOLDER),
                ("decoder_model", pipeline.DECODER_MODEL_FOLDER),
            ):
                progress.update(stage="building_model", model=folder)
                instance = _load_pyramid_model(torch, EDMUnet2D, model_folder / folder, "cuda", progress=progress)
                setattr(pipeline, field, instance)
            progress.clear()
            progress["stage"] = "configuring_pipeline"
            pipeline._apply_dtype_and_compile()
        try:
            if conditioning_bed is None:
                pipeline.to("cuda")
            pipeline.bind()
            ix0, iz0 = record["origin_cells"]
            nx, nz = record["shape_xz"]
            with_climate = bool(record["with_climate"])
            progress["stage"] = "inference"
            with torch.inference_mode():
                out = pipeline.get(iz0, ix0, iz0 + nz, ix0 + nx, with_climate=with_climate)
            elevation = out["elev"].detach().float().cpu().numpy().astype(np.float64)
            climate = (
                out["climate"].detach().float().cpu().numpy().astype(np.float32)
                if with_climate and out["climate"] is not None
                else None
            )
        finally:
            pipeline.close()
        deliver(
            {
                "ok": True,
                "elevation": elevation,
                "climate": climate,
                "allocated_peak_mib": torch.cuda.max_memory_allocated(0) / 2**20,
                "reserved_peak_mib": torch.cuda.max_memory_reserved(0) / 2**20,
            }
        )
    except BaseException as error:
        import traceback

        failure = {"ok": False, "error": str(error), "traceback": traceback.format_exc()}
        if conditioning_bed is not None:
            failure["candidate_diagnostics"] = _pyramid_failure_snapshot(progress, job, cuda)
        deliver(failure)


def _pyramid_failure_snapshot(progress, job, cuda):
    evidence = dict(progress)
    try:
        evidence["host"] = _pyramid_process_snapshot(job)
    except (OSError, RuntimeError) as error:
        evidence["host_snapshot_error"] = str(error)
    if cuda is not None:
        try:
            stats = cuda.memory_stats(0)
            keys = ("allocated_bytes.all.current", "reserved_bytes.all.current",
                    "allocated_bytes.all.peak", "reserved_bytes.all.peak", "num_alloc_retries", "num_ooms")
            evidence["cuda_allocator"] = {key: stats[key] for key in keys if key in stats}
        except (OSError, RuntimeError) as error:
            evidence["cuda_snapshot_error"] = str(error)
    return evidence


def generate_window(
    world_seed: int,
    x0_m: float | int,
    z0_m: float | int,
    nx: int,
    nz: int,
    *,
    config: PhysicalGenerationConfig | None = None,
    with_climate: bool = False,
    historical: bool = False,
    conditioning_bed: PyramidBedWindow | None = None,
    host_budget: PyramidHostBudget | None = None,
) -> dict:
    """Generate a deterministic 30 m TD window [nz, nx] in a supervised CUDA worker."""
    if not isinstance(historical, bool):
        raise TypeError("historical must be a bool")
    seed = _validate_seed(world_seed)
    cfg = _validate_config(config)
    candidate = conditioning_bed is not None
    if candidate and (historical or not isinstance(conditioning_bed, PyramidBedWindow) or
                      conditioning_bed.spacing_m != CONDITIONING_SPACING_M):
        raise ValueError("Opt-in conditioning needs an explicit 7680 m P4 bed and no historical mode")
    if not candidate and host_budget is not None:
        raise ValueError("The lower host limits apply to the opt-in pyramid conditioner")
    if candidate and host_budget is None:
        host_budget = PyramidHostBudget()
    if candidate and not isinstance(host_budget, PyramidHostBudget):
        raise TypeError("PyramidHostBudget required")
    limit = PYRAMID_MAX_WINDOW_CELLS if candidate else MAX_WINDOW_CELLS
    if (
        isinstance(nx, bool)
        or isinstance(nz, bool)
        or not isinstance(nx, int)
        or not isinstance(nz, int)
        or not (1 <= nx <= limit)
        or not (1 <= nz <= limit)
    ):
        raise ValueError(f"nx and nz must be ints in 1..{limit}")
    ix0, iz0 = _grid_origin(x0_m, z0_m)
    generation_id, generation = cfg.generation_identity()
    files = [
        Path(__file__),
        Path(__file__).parents[1] / "terrain_pipeline/world_skeleton.py",
        Path(__file__).with_name("geographic_noise.py"),
    ]
    before = {p.name: hashlib.sha256(p.read_bytes()).hexdigest() for p in files}

    import psutil
    import subprocess

    if candidate:
        # Conservative host reserve for result transfer, validation, and later
        # parent/Gaussian staging; model memory must fit inside the worker cap.
        staging = nx * nz * 160
        _check_pyramid_budget(host_budget, host_budget.worker_bytes, psutil.Process().memory_info().rss + staging)
        needed = host_budget.worker_bytes + staging
    else:
        needed = BUDGETS["host_rss_mib"] * 2**20 + 300_000_000 + nx * nz * 160
    if psutil.virtual_memory().available < needed:
        raise BudgetExceeded(
            "available_host_memory",
            psutil.virtual_memory().available,
            "full worker RSS budget must be available before launch",
        )
    try:
        query = subprocess.run(
            ["nvidia-smi", "--query-gpu=memory.free", "--format=csv,noheader,nounits"],
            capture_output=True,
            text=True,
            timeout=5,
            check=True,
        )
        free_mib = int(query.stdout.splitlines()[0].strip())
    except (OSError, ValueError, IndexError, subprocess.SubprocessError) as error:
        raise BudgetExceeded("gpu_free", None, "cannot measure free GPU memory") from error
    if free_mib < BUDGETS["gpu_peak_mib"]:
        raise BudgetExceeded("gpu_free", free_mib, "full worker GPU cap must be free")

    record = {
        "seed": seed,
        "origin_cells": [ix0, iz0],
        "origin_m": [ix0 * NATIVE_SPACING_M, iz0 * NATIVE_SPACING_M],
        "shape_xz": [nx, nz],
        "with_climate": bool(with_climate),
        "config": cfg.record(),
    }
    if historical:
        record["historical"] = True
    if candidate:
        record["p4_conditioning"] = conditioning_bed.record()
        record["host_budget"] = {"worker_bytes": host_budget.worker_bytes,
                                 "aggregate_bytes": host_budget.aggregate_bytes}
        record["checkpoint_loader"] = "fp32-meta-init-one-tensor-direct-device-v1"
    context = mp.get_context("spawn")
    if candidate:
        results, sender = context.Pipe(duplex=False)
    else:
        results = sender = context.Queue()
    process = context.Process(target=_worker, args=(record, sender, conditioning_bed))
    start = time.perf_counter()
    if candidate and not _PYRAMID_RUN.acquire(blocking=False):
        results.close()
        sender.close()
        raise BudgetExceeded("pyramid_worker_count", 2, "at most one opt-in worker per caller")
    rss = 0.0
    watch = None
    try:
        if candidate:
            _start_pyramid_worker(process)
        else:
            process.start()
        if candidate:
            sender.close()
            watch = _PyramidWatch(process, host_budget)
        result = None
        while result is None:
            if time.perf_counter() - start > BUDGETS["wall_clock_s"]:
                raise BudgetExceeded("wall_clock_s", time.perf_counter() - start, "deadline exceeded")
            try:
                if candidate:
                    if not results.poll(.05):
                        raise queue.Empty
                    result = results.recv()
                else:
                    result = results.get(timeout=BUDGETS["poll_interval_s"])
            except EOFError:
                if watch is not None and watch.error is not None:
                    raise watch.error
                raise RuntimeError("worker exited without a complete result") from None
            except queue.Empty:
                if watch is not None and watch.error is not None:
                    raise watch.error
                if not process.is_alive():
                    raise RuntimeError("worker exited without result")
                if watch is None:
                    rss = max(rss, _child_rss_mib(process.pid))
                    if rss > BUDGETS["host_rss_mib"]:
                        raise BudgetExceeded("memory", rss, "worker exceeded host RSS budget")
        if not result["ok"]:
            detail = result.get("candidate_diagnostics")
            extra = "" if detail is None else "\nTD candidate diagnostics: " + json.dumps(detail, sort_keys=True)
            raise RuntimeError(result["error"] + "\n" + result["traceback"] + extra)
        for key in ("allocated_peak_mib", "reserved_peak_mib"):
            val = result.get(key)
            if not isinstance(val, (int, float)) or not np.isfinite(val) or not 0 <= val <= BUDGETS["gpu_peak_mib"]:
                raise RuntimeError("missing or excessive allocator peak: " + key)
        elevation = result["elevation"]
        climate = result["climate"]
        if elevation.shape != (nz, nx) or not np.isfinite(elevation).all():
            raise ValueError("invalid TD elevation output")
        if with_climate and (
            climate is None or climate.shape != (5, nz, nx) or not np.isfinite(climate).all()
        ):
            raise ValueError("invalid TD climate output")
        if before != {p.name: hashlib.sha256(p.read_bytes()).hexdigest() for p in files}:
            raise RuntimeError("source code changed during inference")
        metadata = {
            "record": record,
            "model_id": MODEL_ID,
            "conditioning_source": PYRAMID_CONDITIONING_SOURCE if candidate else conditioning_source_id(),
            "conditioning_spacing_m": CONDITIONING_SPACING_M,
            "native_spacing_m": NATIVE_SPACING_M,
            "physical_generation_identity": generation_id,
            "physical_generation": generation,
            "source_sha256": before,
            "peak_child_rss_mib": rss,
            "allocated_peak_mib": float(result["allocated_peak_mib"]),
            "reserved_peak_mib": float(result["reserved_peak_mib"]),
            "wall_clock_s": time.perf_counter() - start,
        }
        if watch is not None:
            watch.close()
            metadata["peak_child_rss_mib"] = watch.peak_worker / 2**20
            metadata["pyramid_host_supervision"] = {
                "worker_peak_bytes": watch.peak_worker,
                "aggregate_sampled_peak_bytes": watch.peak_aggregate,
                "staging_reserve_bytes": staging,
                "worker_kernel_ceiling": "job_commit_bytes" if sys.platform == "win32" else "address_space_bytes",
            }
        return {"elevation": elevation, "climate": climate, "metadata": metadata}
    finally:
        try:
            if process.pid is not None:
                if process.is_alive():
                    process.terminate()
                process.join(timeout=5)
                if process.is_alive():
                    process.kill()
                    process.join()
        finally:
            try:
                if watch is not None:
                    watch.close()
            finally:
                results.close()
                if candidate:
                    sender.close()
                    _PYRAMID_RUN.release()


def skeleton_td_bed(
    world_seed: int,
    x0_m: float | int,
    z0_m: float | int,
    nx: int,
    nz: int,
    *,
    config: PhysicalGenerationConfig | None = None,
    historical: bool = False,
) -> tuple[np.ndarray, dict]:
    """Return deterministic 30 m TD elevation [nz, nx] and provenance metadata."""
    out = generate_window(world_seed, x0_m, z0_m, nx, nz, config=config, with_climate=False, historical=historical)
    return out["elevation"], out["metadata"]


def _gaussian_1d_filter(arr: np.ndarray, sigma_cells: float, truncate: float, axis: int) -> np.ndarray:
    """Deterministic finite-support separable 1D Gaussian filter in pure NumPy.

    With ``sigma_cells <= 16.0`` and ``truncate <= 3.5`` the half-width is at most
    56 cells (< 64-cell town tile guard), guaranteeing bit-exact 0.0 m seams across
    adjacent published town tiles.
    """
    radius = max(1, int(round(float(truncate) * float(sigma_cells))))
    offsets = np.arange(-radius, radius + 1, dtype=np.float64)
    kernel = np.exp(-0.5 * (offsets / float(sigma_cells)) ** 2)
    kernel /= kernel.sum()
    pad_spec = [(0, 0)] * arr.ndim
    pad_spec[axis] = (radius, radius)
    padded = np.pad(np.asarray(arr, dtype=np.float64), pad_spec, mode="edge")
    # Vectorized convolution along the target axis
    moved = np.moveaxis(padded, axis, -1)
    n_out = arr.shape[axis]
    out = np.zeros(moved.shape[:-1] + (n_out,), dtype=np.float64)
    for k, w in enumerate(kernel):
        out += w * moved[..., k:k + n_out]
    return np.moveaxis(out, -1, axis)


def anchor_td_bed_to_skeleton(
    td_bed: np.ndarray,
    world_seed: int,
    x0_m: float | int,
    z0_m: float | int,
    *,
    sigma_m: float = DEFAULT_ANCHOR_SIGMA_M,
    truncate: float = DEFAULT_ANCHOR_TRUNCATE,
    sea_damp_m: float = DEFAULT_ANCHOR_SEA_DAMP_M,
    historical: bool = False,
) -> tuple[np.ndarray, dict]:
    """Anchor a 30 m TD bed to parent ``world_skeleton`` low frequencies while injecting TD micro-relief.

    Preserves macro lake basins, coastlines, and sea datum sign (land stays > 0, ocean stays <= 0)
    while retaining deterministic high/mid-frequency TD gullies and slopes with finite filter support.
    """
    from terrain_pipeline.world_skeleton import regional_surface

    seed = _validate_seed(world_seed)
    bed = np.asarray(td_bed, dtype=np.float64)
    if bed.ndim != 2 or not np.isfinite(bed).all():
        raise ValueError("td_bed must be a finite 2D array")
    nz, nx = bed.shape
    ix0, iz0 = _grid_origin(x0_m, z0_m)
    xs = (ix0 + np.arange(nx, dtype=np.float64)) * NATIVE_SPACING_M
    zs = (iz0 + np.arange(nz, dtype=np.float64)) * NATIVE_SPACING_M
    skel = regional_surface(seed, xs[None, :], zs[:, None], historical=historical)[0]

    return _anchor_to_reference(bed, skel, sigma_m, truncate, sea_damp_m)


def _anchor_to_reference(bed, skel, sigma_m, truncate, sea_damp_m):
    sigma_cells = float(sigma_m) / float(NATIVE_SPACING_M)
    if sigma_cells <= 0.0 or truncate <= 0.0:
        raise ValueError("sigma_m and truncate must be positive")
    diff = bed - skel
    lowfreq = _gaussian_1d_filter(diff, sigma_cells, float(truncate), axis=0)
    lowfreq = _gaussian_1d_filter(lowfreq, sigma_cells, float(truncate), axis=1)
    residual = diff - lowfreq

    if sea_damp_m > 0.0:
        weight = np.tanh(np.abs(skel) / float(sea_damp_m))
        anchored = skel + residual * weight
    else:
        anchored = skel + residual

    # Strictly preserve parent sea-datum sign so inland shallow lakes never punch fake ocean holes
    anchored = np.where(
        skel > 0.0,
        np.maximum(anchored, 0.1 * skel),
        np.minimum(anchored, 0.1 * skel),
    )
    info = {
        "anchor_mode": ANCHOR_MODE,
        "anchor_sigma_m": float(sigma_m),
        "anchor_truncate": float(truncate),
        "anchor_radius_cells": max(1, int(round(float(truncate) * sigma_cells))),
        "anchor_sea_damp_m": float(sea_damp_m),
        "raw_mean_offset_m": float(diff.mean()),
        "residual_std_m": float(residual.std()),
    }
    return anchored, info


def skeleton_td_anchored_bed(
    world_seed: int,
    x0_m: float | int,
    z0_m: float | int,
    nx: int,
    nz: int,
    *,
    config: PhysicalGenerationConfig | None = None,
    sigma_m: float = DEFAULT_ANCHOR_SIGMA_M,
    truncate: float = DEFAULT_ANCHOR_TRUNCATE,
    sea_damp_m: float = DEFAULT_ANCHOR_SEA_DAMP_M,
    historical: bool = False,
) -> tuple[np.ndarray, dict]:
    """Generate a 30 m TD window and apply deterministic low-frequency skeleton anchoring."""
    out = generate_window(world_seed, x0_m, z0_m, nx, nz, config=config, with_climate=False, historical=historical)
    anchored, anchor_info = anchor_td_bed_to_skeleton(
        out["elevation"],
        world_seed,
        x0_m,
        z0_m,
        sigma_m=sigma_m,
        truncate=truncate,
        sea_damp_m=sea_damp_m,
        historical=historical,
    )
    meta = dict(out["metadata"])
    meta["model_id"] = ANCHORED_MODEL_ID
    meta["conditioning_source"] = anchored_conditioning_source_id()
    meta["anchoring"] = anchor_info
    return anchored, meta


def _pyramid_anchor_radius(sigma_m, truncate, sea_damp_m):
    if (not np.isfinite((sigma_m, truncate, sea_damp_m)).all() or
            not 0 < sigma_m <= DEFAULT_ANCHOR_SIGMA_M or
            not 0 < truncate <= DEFAULT_ANCHOR_TRUNCATE or sea_damp_m < 0):
        raise ValueError("Invalid P4 anchoring parameters or finite support exceeds 56 native cells")
    return max(1, int(round(truncate * sigma_m / NATIVE_SPACING_M)))


def _require_pyramid_parent(parent_bed):
    if not isinstance(parent_bed, PyramidBedWindow) or parent_bed.spacing_m != PYRAMID_PARENT_SPACING_M:
        raise ValueError("An explicit 480 m P4 parent bed is required")


def pyramid_conditioning_bounds(x0_m, z0_m, nx, nz, *, sigma_m=DEFAULT_ANCHOR_SIGMA_M,
                                truncate=DEFAULT_ANCHOR_TRUNCATE):
    """Half-open 7680 m TD indices for the pinned checkpoint with no climate.

    Reverse the pinned default native decode, two-pass latent and coarse tile
    windows. Include neighboring output tiles used in the latent blend.
    """
    def overlaps(lo, hi, size, stride):
        return -(-(lo - size + 1) // stride), (hi - 1) // stride

    def axis(core_start, size):
        radius = _pyramid_anchor_radius(sigma_m, truncate, 0.0)
        lo = ((core_start - radius - 48) // 8) * 8
        hi = -(-(core_start + size + radius + 48) // 8) * 8
        decoder_lo, decoder_hi = overlaps(lo, hi, 512, 384)
        latent_lo, latent_hi = overlaps(decoder_lo * 48, decoder_hi * 48 + 64, 64, 32)
        # The preceding latent pass is queried over a full 64-cell tile and
        # therefore also sees its immediate overlapping predecessor/successor.
        coarse_lo, coarse_hi = overlaps(latent_lo - 2, latent_hi + 4, 64, 48)
        return coarse_lo * 48, coarse_hi * 48 + 64

    ix, iz = _grid_origin(x0_m, z0_m)
    lo_x, hi_x = axis(ix, nx)
    lo_z, hi_z = axis(iz, nz)
    return lo_x, lo_z, hi_x, hi_z


def anchor_td_bed_to_pyramid(
    td_bed, x0_m, z0_m, *, parent_bed: PyramidBedWindow,
    sigma_m=DEFAULT_ANCHOR_SIGMA_M, truncate=DEFAULT_ANCHOR_TRUNCATE,
    sea_damp_m=DEFAULT_ANCHOR_SEA_DAMP_M,
):
    """Anchor and crop a haloed TD bed. x0/z0 locate its first halo sample."""
    _require_pyramid_parent(parent_bed)
    radius = _pyramid_anchor_radius(sigma_m, truncate, sea_damp_m)
    bed = np.asarray(td_bed, dtype=np.float64)
    if bed.ndim != 2 or min(bed.shape) <= 2 * radius or not np.isfinite(bed).all():
        raise ValueError("A finite TD bed with a full Gaussian halo and nonempty core is required")
    nz, nx = bed.shape
    ix, iz = _grid_origin(x0_m, z0_m)
    xs, zs = (ix + np.arange(nx)) * NATIVE_SPACING_M, (iz + np.arange(nz)) * NATIVE_SPACING_M
    reference = parent_bed.sample(xs, zs)
    anchored, info = _anchor_to_reference(bed, reference, sigma_m, truncate, sea_damp_m)
    core = anchored[radius:-radius, radius:-radius].copy()
    info.update(p4_parent=parent_bed.record(),
                output_origin_xz_m=[int(xs[radius]), int(zs[radius])],
                output_shape_zx=list(core.shape),
                output_bed_sha256=hashlib.sha256(memoryview(core.astype("<f8", copy=False)).cast("B")).hexdigest())
    return core, info


def pyramid_td_anchored_bed(
    world_seed, x0_m, z0_m, nx, nz, *, conditioning_bed: PyramidBedWindow,
    parent_bed: PyramidBedWindow, config: PhysicalGenerationConfig | None = None,
    host_budget: PyramidHostBudget | None = None, sigma_m=DEFAULT_ANCHOR_SIGMA_M,
    truncate=DEFAULT_ANCHOR_TRUNCATE, sea_damp_m=DEFAULT_ANCHOR_SEA_DAMP_M,
):
    """Opt-in 30 m TD conditioned by P4 at 7680 m and anchored to P4 at 480 m."""
    import psutil

    _require_pyramid_parent(parent_bed)
    if not isinstance(conditioning_bed, PyramidBedWindow) or conditioning_bed.spacing_m != CONDITIONING_SPACING_M:
        raise ValueError("An explicit 7680 m P4 conditioning bed is required")
    radius = _pyramid_anchor_radius(sigma_m, truncate, sea_damp_m)
    if any(type(v) is not int or not 1 <= v <= PYRAMID_MAX_WINDOW_CELLS - 2 * radius for v in (nx, nz)):
        raise ValueError("The requested core and Gaussian halo exceed the candidate window bound")
    budget = PyramidHostBudget() if host_budget is None else host_budget
    if not isinstance(budget, PyramidHostBudget):
        raise TypeError("PyramidHostBudget required")
    ix, iz = _grid_origin(x0_m, z0_m)
    x0, z0 = (ix - radius) * NATIVE_SPACING_M, (iz - radius) * NATIVE_SPACING_M
    padded_x, padded_z = nx + 2 * radius, nz + 2 * radius
    xs = [x0, x0 + (padded_x - 1) * NATIVE_SPACING_M]
    zs = [z0, z0 + (padded_z - 1) * NATIVE_SPACING_M]
    parent_bed.sample(xs, zs)  # Refuse a missing parent halo before any worker or GPU query.
    a, b, c, d = pyramid_conditioning_bounds(x0_m, z0_m, nx, nz, sigma_m=sigma_m, truncate=truncate)
    conditioning_bed.sample([7680 * a, 7680 * (c - 1)], [7680 * b, 7680 * (d - 1)])
    if not _PYRAMID_RUN.acquire(blocking=False):
        raise BudgetExceeded("pyramid_worker_count", 2, "at most one opt-in candidate per caller")
    try:
        out = generate_window(
            world_seed, x0, z0, padded_x, padded_z, config=config, with_climate=False,
            conditioning_bed=conditioning_bed, host_budget=budget,
        )
        caller = psutil.Process()
        _check_pyramid_budget(budget, 0, caller.memory_info().rss + padded_x * padded_z * 160)
        anchored, info = anchor_td_bed_to_pyramid(
            out["elevation"], x0, z0, parent_bed=parent_bed,
            sigma_m=sigma_m, truncate=truncate, sea_damp_m=sea_damp_m,
        )
        _check_pyramid_budget(budget, 0, caller.memory_info().rss)
        metadata = dict(out["metadata"], model_id=ANCHORED_MODEL_ID,
                        conditioning_source=PYRAMID_CONDITIONING_SOURCE, anchoring=info)
        return anchored, metadata
    finally:
        _PYRAMID_RUN.release()
