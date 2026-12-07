"""World map layer: land, sea and coarse mountain heights over a 10,000 km square.

Two levels:

- ``quick``: the land-form field with the P1 coast rule on a 50 km grid, in seconds. It shows where
  the continents and oceans are, which is enough to pick a window for a local map.
- ``full``: P1 window inputs and the P2 isostatic target on a 20 km grid, a few minutes. It adds
  the coarse height of the mountain belts (the same fields ``mountain_region`` searches over).

The land fraction of the map frame is held in a band (default 30-40%, user decision 2026-12-05)
through ``world_water_layout.set_land_policy``. A seed already inside the band keeps its threshold.
A local window cut from the map must be generated with the same band and frame, which
``mountain_region --land-band LOW HIGH --land-frame X0 Z0 SIDE`` does; the JSON written here
carries the arguments.

Coordinates: x grows east, z grows south. Row 0 of every array and of the PNG is the
northern edge (z = frame z0); cell (i, j) covers ``x0 + j * spacing`` to ``x0 + (j + 1) * spacing``.

    python -m terrain_pipeline.world_map --out world --seed 20260903 --level full --png
"""
from __future__ import annotations

import argparse
import json
import math
import os
import time
from pathlib import Path

import numpy as np

from terrain_pipeline.world_water_layout import (
    WORLD_MAP_FRAME_M, WORLD_MAP_LAND_BAND, LayoutSpec, landform_field, layout_field,
    set_land_policy)

LEVEL_SPACING_M = {"quick": 50_000.0, "full": 20_000.0}
MOUNTAIN_M = 2_000.0  # coarse target above this counts as mountain in the stats
MAX_CELLS_PER_SIDE = 1_000  # 10 km spacing on the default frame; a finer grid would not finish


class WorldMapError(ValueError):
    """The request cannot be served (frame or spacing); nothing is computed."""


def generate_world_map(seed, frame=WORLD_MAP_FRAME_M, band=WORLD_MAP_LAND_BAND, level="full",
                       spacing_m=None, progress=None):
    """Return ``dict(land, landform, height_m, frame_m, spacing_m, band, level, stats)``.

    ``height_m`` is the coarse P2 target (sea 0) for ``full`` and ``None`` for ``quick``. The land
    policy is set for this process (and the worker processes it starts) and left set, so a local
    window generated afterwards in the same process matches the map.
    """
    if level not in LEVEL_SPACING_M:
        raise ValueError(f"level must be one of {sorted(LEVEL_SPACING_M)}")
    start = time.perf_counter()

    def log(label):
        if progress is not None:
            progress(label, time.perf_counter() - start)

    frame = tuple(map(float, frame))
    band = tuple(map(float, band))
    set_land_policy(frame, band)
    x0, z0, side = frame
    spacing = float(spacing_m or LEVEL_SPACING_M[level])
    n = int(side // spacing)
    if n < 8:
        raise WorldMapError("the frame is too small for this spacing (fewer than 8 cells per side)")
    if n > MAX_CELLS_PER_SIDE:
        raise WorldMapError(f"{n} cells per side is too many (at most {MAX_CELLS_PER_SIDE}): use a larger --spacing-km")
    first = (x0 + spacing / 2, z0 + spacing / 2)
    axis = np.arange(n) * spacing
    X, Z = np.meshgrid(first[0] + axis, first[1] + axis)
    form64 = landform_field(seed, X, Z)
    form = form64.astype(np.float32)
    raw_land = layout_field(LayoutSpec("earth", .65, world_seed=int(seed)), X, Z) > 0
    log("land-form field")

    height = None
    land = form > 0
    if level == "quick":
        # The coast a 960 m window shows is the land-form field plus the P1 coast noise (250 m of
        # fractal noise on a 2000 m * form proxy). Where the form field is flat this moves the coast
        # by hundreds of km, so the quick map applies the same rule or it would not match the windows.
        from terrain_pipeline.regional_orogen_relief import coast_land
        land = coast_land(seed, form64, first, (n, n), spacing)
        log("P1 coast rule")
    if level == "full":
        land, height = _coarse_relief(seed, first, n, spacing)
        log("P1 inputs and P2 target")

    stats = dict(
        seed=int(seed), level=level, frame_m=list(frame), band=list(band), spacing_m=spacing, shape=[n, n],
        land_fraction=float(land.mean()),
        land_fraction_field=float((form > 0).mean()),
        land_fraction_unheld=float(raw_land.mean()),
        seconds=round(time.perf_counter() - start, 1),
    )
    if height is not None and land.any():
        h = height[land]
        stats.update(height_p50_m=float(np.percentile(h, 50)), height_p90_m=float(np.percentile(h, 90)),
                     height_p99_m=float(np.percentile(h, 99)), height_max_m=float(h.max()),
                     mountain_fraction_of_land=float((h > MOUNTAIN_M).mean()))
    return dict(land=land, landform=form, height_m=height, frame_m=frame, spacing_m=spacing, band=band,
                level=level, stats=stats)


def _coarse_relief(seed, first, n, spacing):
    """P1 land and the P2 isostatic target on an ``n``-square grid (serial workers, as the window search)."""
    from terrain_pipeline.mountain_region import P1_SLOPE_THRESHOLD
    from terrain_pipeline.pyramid_orogen_network import PLATE_WARP, tectonic_orogen_network
    from terrain_pipeline.pyramid_p2_broad_orogen import build_region_broad
    from terrain_pipeline.regional_orogen_relief import window_inputs_fractal

    previous = os.environ.get("TG_WORKERS")
    os.environ.setdefault("TG_WORKERS", "1")
    try:
        end = (first[0] + (n - 1) * spacing, first[1] + (n - 1) * spacing)
        net, _, _ = tectonic_orogen_network(seed, (*first, *end), plate_warp=PLATE_WARP)
        h = window_inputs_fractal(seed, net, first, (n, n), spacing, P1_SLOPE_THRESHOLD, pointwise_rows=64)
        land = h["land"].astype(bool)
        if not land.any():
            return land, np.zeros(land.shape, np.float32)
        historical = dict(floor=h["base"].astype(np.float32), land=land,
                          uplift=h["uplift"].astype(np.float32), rock=h["erodibility"].astype(np.float32))
        del h, net
        fields, _ = build_region_broad(seed, first, (n, n), spacing, historical)
        return land, np.where(land, fields["target"], 0.).astype(np.float32)
    finally:
        if previous is None:
            os.environ.pop("TG_WORKERS", None)


def land_policy_arguments(world):
    """``mountain_region`` arguments that give a window cut from this map the map's land policy."""
    x0, z0, side = world["frame_m"]
    low, high = world["band"]
    return ["--land-band", repr(low), repr(high), "--land-frame", repr(x0), repr(z0), repr(side)]


def save_png(path, world, scale=None):
    """One image pixel block per cell, north up, no axes, so a click maps straight to world metres."""
    import matplotlib
    matplotlib.use("Agg")
    from matplotlib import pyplot as plt
    from matplotlib.colors import LightSource

    land, form, height = world["land"], world["landform"], world["height_m"]
    n = land.shape[0]
    scale = scale or max(1, 1000 // n)
    if height is not None:
        vmax = max(float(np.percentile(height[land], 99.5)) if land.any() else 1.0, 1500.0)
        rgb = LightSource(315, 45).shade(np.maximum(height, 0), cmap=_land_cmap(), vert_exag=6,
                                         dx=world["spacing_m"], dy=world["spacing_m"],
                                         vmin=0, vmax=vmax, blend_mode="soft")[..., :3]
    else:
        t = np.clip(form / max(float(form[land].max()) if land.any() else 1.0, 1e-6), 0, 1)
        rgb = _land_cmap()(0.08 + 0.35 * t)[..., :3]
    # Shelf near the coast, flat open sea: the land-form field is not bathymetry.
    depth = np.clip(-form / max(0.25 * float(-form.min()), 1e-6), 0, 1)[..., None] ** 0.7
    sea = (1 - depth) * np.array([0.66, 0.79, 0.88]) + depth * np.array([0.40, 0.56, 0.72])
    rgb = np.where(land[..., None], rgb, sea)
    rgb = np.repeat(np.repeat(rgb, scale, 0), scale, 1)
    plt.imsave(path, np.clip(rgb, 0, 1))
    return scale


def _land_cmap():
    from matplotlib.colors import LinearSegmentedColormap
    return LinearSegmentedColormap.from_list("world-land", [
        (0.00, (0.47, 0.62, 0.40)), (0.15, (0.62, 0.70, 0.45)), (0.35, (0.80, 0.75, 0.52)),
        (0.60, (0.66, 0.53, 0.38)), (0.85, (0.55, 0.47, 0.42)), (1.00, (0.96, 0.96, 0.96))])


def main(argv=None):
    p = argparse.ArgumentParser(description=__doc__.split("\n\n")[0])
    p.add_argument("--out", type=Path, required=True, help="output folder")
    p.add_argument("--seed", type=int, default=20260903)
    p.add_argument("--level", choices=sorted(LEVEL_SPACING_M), default="full",
                   help="quick: land and sea only, 50 km, seconds; full: plus coarse heights, 20 km, minutes")
    p.add_argument("--land-band", nargs=2, type=float, metavar=("LOW", "HIGH"), default=WORLD_MAP_LAND_BAND,
                   help="land fraction of the frame (default 0.30 0.40)")
    p.add_argument("--frame", nargs=3, type=float, metavar=("X0", "Z0", "SIDE"), default=WORLD_MAP_FRAME_M,
                   help="map square in metres (default: the 10,000 km planning support)")
    p.add_argument("--spacing-km", type=float, help="grid spacing (default 50 quick / 20 full)")
    p.add_argument("--png", action="store_true", help="also write world-map.png (needs matplotlib)")
    a = p.parse_args(argv)
    low, high = a.land_band
    if not 0 < low <= high < 1:
        p.error("--land-band needs 0 < LOW <= HIGH < 1")
    if not 0 <= a.seed < 2**64:
        p.error("--seed must be between 0 and 2**64 - 1")
    if not (all(math.isfinite(v) for v in a.frame) and a.frame[2] > 0):
        p.error("--frame needs finite X0 Z0 and SIDE > 0 (metres)")
    if a.spacing_km is not None and not (math.isfinite(a.spacing_km) and a.spacing_km > 0):
        p.error("--spacing-km must be a positive number")
    try:
        world = generate_world_map(a.seed, tuple(a.frame), (low, high), a.level,
                                   a.spacing_km * 1000 if a.spacing_km is not None else None,
                                   progress=lambda label, s: print(f"{s:7.1f} s  {label}", flush=True))
    except WorldMapError as error:
        p.error(str(error))
    a.out.mkdir(parents=True, exist_ok=True)
    arrays = dict(land=world["land"].astype(np.uint8), landform=world["landform"],
                  frame_m=np.array(world["frame_m"]), spacing_m=world["spacing_m"])
    if world["height_m"] is not None:
        arrays["height_m"] = world["height_m"]
    np.savez_compressed(a.out / "world-map.npz", **arrays)
    record = dict(world["stats"], land_policy_args=land_policy_arguments(world))
    if a.png:
        record["png_scale"] = save_png(a.out / "world-map.png", world)
    (a.out / "world-map.json").write_text(json.dumps(record, indent=2, ensure_ascii=False) + "\n", encoding="utf-8")
    print(json.dumps(world["stats"]), flush=True)


if __name__ == "__main__":
    main()
