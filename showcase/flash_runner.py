"""Run a generator entry (world_map / mountain_region) with showcase parameter overrides.

Run from the repository root (``server.py`` does this)::

    python flash_runner.py world  -- --out D --seed 1 --level full --png
    python flash_runner.py region -- --out D --seed 1 --origin-x-m ... --png

Overrides come from the environment variable ``TERRAIN_SHOWCASE_PARAMS`` (JSON ``{param id: value}``),
looked up in ``params.json`` next to this file. They are applied at import time, on purpose at module
top level: worker pools on Windows start by re-importing this file as ``__mp_main__``, so the
workers get the same overrides. With no overrides nothing is touched and the output is byte for byte
the plain command's output.

Writes ``showcase-params.json`` into ``--out`` with the overrides actually applied.
"""
from __future__ import annotations

import importlib
import json
import os
import sys
from pathlib import Path

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parent))     # the repository root; a script run puts only HERE on sys.path

SPEC = json.loads((HERE / "params.json").read_text(encoding="utf-8"))
BY_ID = {p["id"]: p for p in SPEC["params"]}
CONFIG_OVERRIDES = {}


def _load_overrides():
    raw = os.environ.get("TERRAIN_SHOWCASE_PARAMS", "").strip()
    return json.loads(raw) if raw else {}


def _apply(overrides):
    applied = {}
    for pid, value in overrides.items():
        spec = BY_ID.get(pid)
        if spec is None or spec.get("kind") in ("bool", "choice") or spec.get("render"):
            continue
        if value == spec["default"]:
            continue
        value = float(value)
        if not spec["min"] <= value <= spec["max"]:
            raise SystemExit(f"parameter {pid}={value} is outside [{spec['min']}, {spec['max']}]")
        for target in spec["targets"]:
            where, attr = target["attr"].split(":")
            mode = target["mode"]
            if where == "config":
                CONFIG_OVERRIDES[attr] = int(round(value)) if mode == "int" else value
                continue
            module = importlib.import_module(where)
            old = getattr(module, attr)
            if mode == "value":
                new = value
            elif mode == "km":
                new = value * 1000.0
            elif mode == "scale":
                new = old * value
            elif mode == "warp_scale":
                new = tuple((wavelength, amplitude * value) for wavelength, amplitude in old)
            else:
                raise SystemExit(f"unknown override mode {mode}")
            setattr(module, attr, new)
        applied[pid] = value
    return applied


APPLIED = _apply(_load_overrides())


def _patch_region_config():
    if not CONFIG_OVERRIDES:
        return
    import dataclasses
    from terrain_pipeline import mountain_region
    original = mountain_region.generate_mountain_region

    def generate(config=mountain_region.MountainRegionConfig(), progress=None):
        return original(dataclasses.replace(config, **CONFIG_OVERRIDES), progress=progress)

    mountain_region.generate_mountain_region = generate


def main(argv):
    if len(argv) < 2 or argv[0] not in ("world", "region") or "--" not in argv:
        raise SystemExit("usage: flash_runner.py world|region -- FLASH ARGS")
    kind, args = argv[0], argv[argv.index("--") + 1:]
    out = Path(args[args.index("--out") + 1])
    out.mkdir(parents=True, exist_ok=True)
    (out / "showcase-params.json").write_text(
        json.dumps(dict(applied=APPLIED, config=CONFIG_OVERRIDES), ensure_ascii=False, indent=2) + "\n",
        encoding="utf-8")
    if APPLIED:
        print("showcase parameters: " + ", ".join(f"{k}={v}" for k, v in APPLIED.items()), flush=True)
    if kind == "world":
        from terrain_pipeline.world_map import main as run
    else:
        _patch_region_config()
        from terrain_pipeline.mountain_region import main as run
    run(args)
    if kind == "world" and "--no-extras" not in argv[:argv.index("--")]:
        try:
            world_extras(out)
        except Exception as error:  # noqa: BLE001 — the map itself is done; the picture falls back
            print(f"world extras skipped: {type(error).__name__}: {error}", flush=True)


EXTRAS_PX = 2000          # coast resolution of the world picture (5 km on the 10,000 km frame)


def world_extras(out):
    """Data for the detailed world picture, all from the generator itself, written to ``world-extras.npz``:

    - ``land_hi``: the land mask at EXTRAS_PX per side with the same coast rule the windows use
      (land-form field + P1 coast noise), instead of the 20/50 km cells upsampled;
    - with heights (full level): the planning-layer climate of the map (40 km K8 grid, the same
      entry the windows use for flow erosion): annual precipitation, temperature, PET, runoff.
    """
    import time
    import numpy as np
    from terrain_pipeline.world_water_layout import set_land_policy, landform_field
    from terrain_pipeline.regional_orogen_relief import coast_land

    t0 = time.perf_counter()
    rec = json.loads((out / "world-map.json").read_text(encoding="utf-8"))
    d = np.load(out / "world-map.npz")
    seed, frame, band = int(rec["seed"]), tuple(rec["frame_m"]), tuple(rec["band"])
    set_land_policy(frame, band)
    x0, z0, side = frame
    n = EXTRAS_PX
    sp = side / n
    first = (x0 + sp / 2, z0 + sp / 2)
    axis = np.arange(n) * sp
    X, Z = np.meshgrid(first[0] + axis, first[1] + axis)
    land_hi = coast_land(seed, landform_field(seed, X, Z), first, (n, n), sp)
    del X, Z
    print(f"{time.perf_counter() - t0:7.1f} s  world extras: {n} px coast", flush=True)
    arrays = dict(land_hi=land_hi.astype(np.uint8), hi_first_m=np.array(first), hi_spacing_m=sp)
    if "height_m" in d.files:
        from terrain_pipeline.planning_climate import compute_planning_climate
        s = float(d["spacing_m"])
        climate = compute_planning_climate(d["height_m"].astype(np.float64), d["land"].astype(bool),
                                           (x0 + s / 2, z0 + s / 2), s, seed)
        a = climate.arrays
        arrays.update(
            climate_first_m=np.array(climate.grid["first_xz_m"]), climate_spacing_m=climate.grid["spacing_m"],
            precipitation_mm=a["precipitation_mm_yr"].astype(np.float32),
            temperature_c=a["temperature_c"].astype(np.float32),
            pet_mm=a["monthly_pet_mm"].sum(axis=0).astype(np.float32),
            runoff_mm=a["monthly_runoff_mm"].sum(axis=0).astype(np.float32),
            latitude_deg=a["latitude_deg"].astype(np.float32))
        print(f"{time.perf_counter() - t0:7.1f} s  world extras: planning climate", flush=True)
    np.savez_compressed(out / "world-extras.npz", **arrays)


if __name__ == "__main__":
    main(sys.argv[1:])
