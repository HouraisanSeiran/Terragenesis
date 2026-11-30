"""Frozen-plate TD conditioning and explicitly supervised inference.

Factories query absolute coordinates inside the finite macro product. Inference
runs only through generate(), in a spawned worker with fixed resource budgets.
Torch and the upstream pipeline are imported only when those paths execute.
"""
import hashlib
import json
import multiprocessing as mp
from pathlib import Path
import queue
import re
import time

import numpy as np

from diffusion.geography_physical import make_physical_map_factory
from diffusion.physical_config import PhysicalGenerationConfig
from diffusion.world_layout_backend import BUDGETS, BudgetExceeded, _child_rss_mib
from terrain_pipeline.tectonic import load_product

__all__ = ["WORLD_SEED", "PLATE_IDENTITY", "make_plate_factory",
           "conditioning_footprint", "generate"]


# Frozen macro conditioning and native-window coverage.
# Historical defaults only; no longer enforced as hard checks. Callers pass the
# identity and seed recorded in their own skeleton manifest.
WORLD_SEED = 20261020
PLATE_IDENTITY = "b4c8bbdba29111b8c3ba3270e2f0d3a4fed3544655249fa07c506654b8ae6af9"
_HEX64 = re.compile(r"[0-9a-fA-F]{64}")


def make_plate_factory(source_path, expected_identity, seed, config):
    if not isinstance(expected_identity, str) or not _HEX64.fullmatch(expected_identity):
        raise ValueError("expected_identity must be 64 hexadecimal characters")
    if type(seed) is not int or seed < 0:
        raise ValueError("seed must be a nonnegative int")
    if not isinstance(config, PhysicalGenerationConfig) or config.native_resolution_m != 30 or config.conditioning_spacing_m != 7680 or config.sea_datum_m != 0:
        raise ValueError("wrong physical grid or sea datum")
    product = load_product(source_path, expected_identity=expected_identity.lower(), expected_world_seed=seed)
    if product.identity != expected_identity.lower():
        raise ValueError("plate identity mismatch")
    if product.manifest["config"]["world_seed"] != seed:
        raise ValueError("plate world seed mismatch")
    physical = make_physical_map_factory(seed, config)

    def sample_raw(x1, z1, x2, z2):
        values = physical.sample_raw(x1, z1, x2, z2)
        x = np.arange(x1, x2, dtype=np.float64)[None, :] * config.conditioning_spacing_m
        z = np.arange(z1, z2, dtype=np.float64)[:, None] * config.conditioning_spacing_m
        elevation = product.sample(x, z, outside="reject")["elevation_m"]
        old_elevation = values[0].copy()
        # Approximate rebase: the physical climate has already been clipped, so
        # this cannot recover its unclipped lapse or precipitation terms.
        values[1] = np.clip(values[1] + .0065 * (np.maximum(old_elevation, 0) - np.maximum(elevation, 0)), -35, 38)
        values[3] = np.clip(values[3] + .08 * (np.maximum(old_elevation - 1800, 0) - np.maximum(elevation - 1800, 0)), 100, 3200)
        values[0] = elevation
        return values

    def sample_full(x1, z1, x2, z2):
        import torch
        values = physical.finalize(sample_raw(x1, z1, x2, z2))
        values[0] = np.sign(values[0]) * np.sqrt(np.abs(values[0]))
        return torch.from_numpy(values)

    sample_full.sample_raw = sample_raw
    sample_full.finalize = physical.finalize
    return sample_full


def conditioning_footprint(origin, side):
    """Conservative coarse-tile coverage, half-open conditioning indices.

    Pinned pipeline uses 64-cell tiles at stride 48; climate pads eight
    coarse cells and latent windows add four. The 12-cell expansion covers climate padding and the four-cell latent
    window; complete overlapping coarse tiles are then included.
    Every actual factory query still passes the finite source sampler.
    """
    if len(origin) != 2 or any(type(v) is not int for v in origin) or type(side) is not int or not 1 <= side <= 1337:
        raise ValueError("invalid native window")
    bounds = []
    for value in origin:
        low = value // 256 - 12
        high = -(-(value + side) // 256) + 12
        bounds.append((((low - 64) // 48 + 1) * 48, ((high - 1) // 48) * 48 + 64))
    return [bounds[0][0], bounds[1][0], bounds[0][1], bounds[1][1]]


# Spawned inference and parent-process resource supervision.

def _worker(record, result_queue):
    try:
        import sys
        import torch
        from diffusion.paths import ROOT, inside
        config = PhysicalGenerationConfig.from_record(record["config"])
        factory = make_plate_factory(record["source"], record["plate_identity"], record["seed"], config)
        model = json.loads((inside(config.model_dir) / "config.json").read_text(encoding="utf-8"))
        if model["native_resolution"] != 30 or model["native_resolution"] * model["latent_compression"] * 32 != 7680:
            raise ValueError("checkpoint grid mismatch")
        upstream = json.loads((ROOT / "runtime/upstream.json").read_text(encoding="utf-8"))
        sys.path.insert(0, str(inside(upstream["source"])))
        from terrain_diffusion.inference.world_pipeline import WorldPipeline

        class PlatePipeline(WorldPipeline):
            def _init_conditioning(self):
                self.synthetic_map_factory = factory

        total = torch.cuda.get_device_properties(0).total_memory
        torch.cuda.set_per_process_memory_fraction(min(1.0, BUDGETS["gpu_peak_mib"] * 2**20 / total), device=0)
        torch.set_num_threads(2)
        torch.cuda.reset_peak_memory_stats(0)
        pipeline = PlatePipeline.from_pretrained(str(inside(config.model_dir)), seed=record["seed"],
            latents_batch_size=1, torch_compile=False, dtype=None,
            caching_strategy="direct", cache_limit=64 * 1024 * 1024, cond_snr=list(config.cond_snr))
        try:
            pipeline.to("cuda")
            pipeline.bind()
            x, z = record["origin"]
            side = record["side"]
            with torch.inference_mode():
                out = pipeline.get(z, x, z + side, x + side, with_climate=True)
            elevation = out["elev"].detach().float().cpu().numpy()
            climate = out["climate"].detach().float().cpu().numpy()
        finally:
            pipeline.close()
        result_queue.put({"ok": True, "elevation": elevation, "climate": climate,
                          "allocated_peak_mib": torch.cuda.max_memory_allocated(0) / 2**20,
                          "reserved_peak_mib": torch.cuda.max_memory_reserved(0) / 2**20})
    except BaseException as error:
        import traceback
        result_queue.put({"ok": False, "error": str(error), "traceback": traceback.format_exc()})


def generate(source, origin, side, config, *, expected_identity, world_seed=20261020):
    """Generate one window; no fallback, one worker, fixed FP32 and budgets."""
    if (len(origin) != 2 or any(type(v) is not int for v in origin) or
            type(side) is not int or not 1 <= side <= 1337 or config.dtype != "fp32"):
        raise ValueError("integer origin, side 1..1337 and fp32 required")
    if type(world_seed) is not int or world_seed < 0:
        raise ValueError("world_seed must be a nonnegative int")
    factory = make_plate_factory(source, expected_identity, world_seed, config)
    footprint = conditioning_footprint(origin, side)
    factory.sample_raw(footprint[0], footprint[1], footprint[2], footprint[3])
    generation_id, generation = config.generation_identity()
    files = [Path(__file__),
             Path(__file__).parents[1] / "terrain_pipeline/tectonic.py",
             Path(__file__).parents[1] / "terrain_pipeline/coastal_terrain.py",
             Path(__file__).with_name("geographic_noise.py")]
    before = {p.name: hashlib.sha256(p.read_bytes()).hexdigest() for p in files}
    import psutil
    staging = 300_000_000 + side * side * 160
    if psutil.virtual_memory().available < BUDGETS["host_rss_mib"] * 2**20 + staging:
        raise BudgetExceeded("available_host_memory", psutil.virtual_memory().available,
                             "full worker RSS budget must be available before launch")
    import subprocess
    try:
        query = subprocess.run(["nvidia-smi", "--query-gpu=memory.free", "--format=csv,noheader,nounits"], capture_output=True, text=True, timeout=5, check=True)
        free_mib = int(query.stdout.splitlines()[0].strip())
    except (OSError, ValueError, IndexError, subprocess.SubprocessError) as error:
        raise BudgetExceeded("gpu_free", None, "cannot measure free GPU memory") from error
    if free_mib < BUDGETS["gpu_peak_mib"]:
        raise BudgetExceeded("gpu_free", free_mib, "full worker GPU cap must be free")
    record = {"source": str(Path(source).resolve()), "plate_identity": expected_identity,
              "seed": world_seed, "origin": list(origin), "side": side, "config": config.record()}
    context = mp.get_context("spawn")
    results = context.Queue()
    process = context.Process(target=_worker, args=(record, results))
    start = time.perf_counter()
    process.start()
    rss = gpu = 0.0
    try:
        result = None
        while result is None:
            if time.perf_counter() - start > BUDGETS["wall_clock_s"]:
                raise BudgetExceeded("wall_clock_s", time.perf_counter() - start, "deadline exceeded")
            try:
                result = results.get(timeout=BUDGETS["poll_interval_s"])
            except queue.Empty:
                if not process.is_alive():
                    raise RuntimeError("worker exited without result")
                rss = max(rss, _child_rss_mib(process.pid))
                if rss > BUDGETS["host_rss_mib"]:
                    raise BudgetExceeded("memory", max(rss, gpu), "worker exceeded budget")
        if not result["ok"]:
            raise RuntimeError(result["error"] + "\n" + result["traceback"])
        for key in ("allocated_peak_mib", "reserved_peak_mib"):
            if not isinstance(result.get(key), (int, float)) or not np.isfinite(result[key]) or not 0 <= result[key] <= BUDGETS["gpu_peak_mib"]:
                raise RuntimeError("missing or excessive allocator peak: " + key)
        elevation, climate = result["elevation"], result["climate"]
        if (elevation.shape != (side, side) or climate.shape != (5, side, side) or
                not np.isfinite(elevation).all() or not np.isfinite(climate).all()):
            raise ValueError("invalid TD output")
        if before != {p.name: hashlib.sha256(p.read_bytes()).hexdigest() for p in files}:
            raise RuntimeError("source code changed during inference")
        metadata = {"record": record, "physical_generation_identity": generation_id,
                    "physical_generation": generation, "source_sha256": before,
                    "coordinates": "30m cell centres; x east, z south; arrays [z,x]; sea datum 0m",
                    "boundary": "finite reject; product bilinear interpolation wraps at edge",
                    "peak_child_rss_mib": rss, "gpu_monitor": "allocator",
                    "gpu_scope": "PyTorch allocator only; excludes driver, non-PyTorch allocations and other processes",
                    "allocated_peak_mib": result["allocated_peak_mib"], "reserved_peak_mib": result["reserved_peak_mib"],
                    "wall_clock_s": time.perf_counter() - start, "budgets": dict(BUDGETS, page_side_cells=side)}
        return elevation, climate, metadata
    finally:
        if process.is_alive():
            process.terminate()
        process.join(timeout=5)
        if process.is_alive():
            process.kill()
            process.join()
        results.close()
