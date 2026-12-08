"""Seed-to-mountains regional entry: the Flash base recipe on one finite window.

The default scales river incision by upstream runoff (``--flow-erosion``);
``--no-flow-erosion`` uses uniform incision. The experimental plateau options
(``--use-plateau-atlas``, ``--hotspot-outline-fractal`` and others) stay off.

Chain (all inputs derived from the world seed; no saved intermediate files):

1. P1 forcing: plate kinematics, orogen ridge network and fractal window inputs
   (``tectonic_orogen_network`` + ``window_inputs_fractal``);
2. P2 broad orogen fields: flat-top thrust strips, crust thickness, isostatic target
   (``build_region_broad``), solved at 960 m with two damped isostatic feedbacks;
3. Base b3: continental long-wave floor plus residual relief and the R28
   t8 lowland initial roughness, 60 steps of direct
   transient stream-power integration with hash tie routing and 0.8 isostatic
   rebound above 100 km, 22 degree talus relaxation; incision is scaled by
   the upstream mean runoff from the planning-layer climate;
4. R3 breach-only depression repair (lakes are kept, nothing is filled).

The window is solved as its own region: its perimeter and the sea are fixed outlets
and no upstream area enters from outside. Relative to the full 2,017 km region of the
r21 base this gives the same mountain belts and coastlines, with small differences
near the window edges. Calibrated constants are tied to the 960 m spacing.
Lowland roughness defaults to R28 t8 (b3): its inland weight is a 0–10 km
smoothstep from mountains. ``--lowland-roughness-mode b2`` restores the R25/R26
150–300 km ramp; ``--no-lowland-roughness`` reproduces the previous base b
entry. Its mountain/plateau mask is classified from the
pre-integration steady bed, with no mountains assumed outside the window.
The roughness FFT is generated for the requested shape: overlapping independent
windows do not share a common realization. This finite-window entry does not
establish seamless infinite-world generation.

Example::

    python -m terrain_pipeline.mountain_region --out mountain-demo --size-km 600 --png

The default seed uses its registered window. Another ``--seed`` without an origin
searches the planning core for a mountain window first (``find_mountain_origin``).
"""
from __future__ import annotations

import argparse
from dataclasses import dataclass, asdict
import json
import math
from pathlib import Path
import time

import numpy as np

from .planning_construction import PlanningDomain, P1_SLOPE_THRESHOLD, build_construction

SPACING_M = 960.0
# Calibrated with the r21 base (P1 slope threshold, P2 and base stream-power scales,
# integration age in model units). Valid only at SPACING_M.
P2_SLOPE_SCALE = 227.678
BASE_SLOPE_SCALE = 196.574
INTEGRATION_AGE = 7.39155702645758
REBOUND_FRACTION = 0.8
REBOUND_CUTOFF_M = 100_000.0
TALUS_DEGREES = 22.0
LOW_LAND_WARNING = 0.05


@dataclass(frozen=True)
class MountainRegionConfig:
    world_seed: int = 20260903
    origin_x_m: float = -599_040.0
    origin_z_m: float = -6_000_000.0
    size_cells: int = 625                # 625 x 960 m = 600 km
    feedback_iterations: int = 2
    integration_steps: int = 60
    threads: int = 2
    lowland_roughness: bool = True
    lowland_roughness_mode: str = "t8"
    plateau_outline_fractal: bool = False
    hotspot_outline_fractal: bool = False  # experimental; off until its plateau-rim artefact is fixed
    plateau_atlas: str | None = None
    use_plateau_atlas: bool = False  # experimental; off until its plateau-rim artefact is fixed
    planning_domain: PlanningDomain = PlanningDomain()
    plateau_atlas_cache: str | None = None
    plateau_b3a: bool = False
    plateau_b3b: bool = False
    # Flow erosion uses the planning layer's upstream runoff multiplier.
    # False reproduces b3 byte for byte.
    flow_erosion: bool = True

    @property
    def origin(self):
        return (float(self.origin_x_m), float(self.origin_z_m))

    @property
    def shape(self):
        return (int(self.size_cells), int(self.size_cells))


def _window_runoff(bed, land, origin, shape, dx, seed, domain):
    """Annual planning runoff (mm) at the 960 m cells, for flow erosion.

    Same K8 climate entry, arid retention and 300 mm reference as the planning
    layer, solved on this window's 40 km aggregate with the planning domain's
    centre as the flat-plane reference. A basin block fed by a planning
    product should read the product's climate instead.
    """
    from terrain_pipeline.planning_climate import PlanningClimate, compute_planning_climate
    from terrain_pipeline.planning_scheduler import RUNOFF, PlanningLoopConfig, planning_runoff_mm

    centre = tuple(o + domain.support_side_m / 2 for o in domain.support_origin_m)
    climate = compute_planning_climate(bed, land, origin, dx, seed, centre_xz_m=centre)
    if not climate.land40.any():
        # A small coastal window can have land but no 40 km land source.
        return {}
    annual = planning_runoff_mm(climate.arrays).sum(axis=0)
    sampled = PlanningClimate(climate.grid, {RUNOFF: annual}, {}, climate.identity, land40=climate.land40)
    runoff = np.maximum(sampled.at_grid(RUNOFF, origin, shape, dx, land=land), 0.)
    return dict(annual_runoff_mm=runoff, reference_runoff_mm=PlanningLoopConfig().reference_runoff_mm)


MIN_SIZE_CELLS = 64          # about 61 km
MAX_SIZE_CELLS = 2_100       # about 2,016 km: the largest window the base was run at (r21)


def _window_has_land(seed, origin, size_cells):
    """Cheap pre-check of the P1 land mask of a window (the same coast rule ``build_construction`` uses)."""
    from .regional_orogen_relief import coast_land, landform
    axis = np.arange(size_cells) * SPACING_M
    x, z = np.meshgrid(origin[0] + axis, origin[1] + axis)
    return bool(coast_land(seed, landform(seed, x, z), origin, (size_cells, size_cells), SPACING_M).any())


SEARCH_SPACING_M = 20_000.0
SEARCH_MIN_LAND = 0.6


def find_mountain_origin(seed, size_m, domain=PlanningDomain(), spacing_m=SEARCH_SPACING_M, min_land=SEARCH_MIN_LAND):
    """Lower corner of a ``size_m`` window inside the planning core with the highest mountains.

    P1 forcing and the P2 isostatic target are computed once on a coarse grid over the core.
    Among windows with land fraction >= ``min_land`` the one with the highest 90th percentile
    of the target (sea counted as 0) wins; with none, the window with the most land. On eight
    test seeds this percentile tracks the final 600 km land p95 (r = 0.89); mean P1 uplift
    does not (r = 0.05), because the isostatic feedback rescales uplift to the target. The
    corner is snapped to the 960 m lattice. Worker pools run serially (``TG_WORKERS=1``
    unless already set): about one minute.
    Returns ``(origin_xz_m, dict(land_fraction, target_p90_m))``.
    """
    import os
    from numpy.lib.stride_tricks import sliding_window_view
    from .pyramid_orogen_network import PLATE_WARP, tectonic_orogen_network
    from .pyramid_p2_broad_orogen import build_region_broad
    from .regional_orogen_relief import window_inputs_fractal

    n = int(domain.core_side_m // spacing_m)
    k = int(round(size_m / spacing_m))
    if k > n:
        raise ValueError("the window is larger than the planning core")
    o = domain.core_origin_m
    previous = os.environ.get("TG_WORKERS")
    os.environ.setdefault("TG_WORKERS", "1")
    try:
        end = (o[0] + (n - 1) * spacing_m, o[1] + (n - 1) * spacing_m)
        net, _, _ = tectonic_orogen_network(seed, (*o, *end), plate_warp=PLATE_WARP)
        h = window_inputs_fractal(seed, net, o, (n, n), spacing_m, P1_SLOPE_THRESHOLD, pointwise_rows=64)
        land = h["land"].astype(bool)
        if land.any():
            historical = dict(floor=h["base"].astype(np.float32), land=land,
                              uplift=h["uplift"].astype(np.float32), rock=h["erodibility"].astype(np.float32))
            del h, net
            fields, _ = build_region_broad(seed, o, (n, n), spacing_m, historical)
            target = np.where(land, fields["target"], 0.).astype(np.float32)
            del fields, historical
        else:
            target = np.zeros(land.shape, np.float32)
    finally:
        if previous is None:
            del os.environ["TG_WORKERS"]

    c = np.pad(land.astype(float).cumsum(0).cumsum(1), ((1, 0), (1, 0)))
    land_mean = (c[k:, k:] - c[:-k, k:] - c[k:, :-k] + c[:-k, :-k]) / (k * k)
    windows = sliding_window_view(target, (k, k))
    target_p90 = np.full(land_mean.shape, -1.0)
    for row in range(land_mean.shape[0]):
        target_p90[row] = np.percentile(windows[row].reshape(land_mean.shape[1], -1), 90, axis=1)
    score = np.where(land_mean >= min_land, target_p90, -1.0)
    if score.max() < 0:
        score = land_mean
    r, c = np.unravel_index(np.argmax(score), score.shape)
    origin = tuple(round((v + i * spacing_m) / SPACING_M) * SPACING_M for v, i in zip(o, (c, r)))
    return origin, dict(land_fraction=float(land_mean[r, c]), target_p90_m=float(target_p90[r, c]))


def _log(progress, label, start):
    if progress is not None:
        progress(label, time.perf_counter() - start)


def generate_mountain_region(config: MountainRegionConfig = MountainRegionConfig(), progress=None):
    """Return ``dict(bed_m, land, lake_id, origin_m, spacing_m, stats)`` for one window."""
    from numba import set_num_threads
    from scipy.ndimage import gaussian_filter  # noqa: F401  (scipy is a hard dependency)
    from terrain_pipeline.pyramid_p2_broad_orogen import isostatic_feedback, lowpass_land
    from terrain_pipeline.pyramid_erosion import ErosionConfig, solve_erosion_level
    from terrain_pipeline.pyramid_erosion_detail import apply_pyramid_erosion_detail
    from terrain_pipeline.pyramid_terrain_levels import _basin_ids, raster_perimeter
    from terrain_pipeline.world_terrain import talus_relax
    from terrain_pipeline.pyramid_matched_incision import inherited_repair, initial_surface
    from terrain_pipeline.pyramid_talus_candidate import relax_surface
    from terrain_pipeline.pyramid_p2_bed_repair import repair_and_measure
    from terrain_pipeline.pyramid_direct_transient import integrate
    from terrain_pipeline.pyramid_breach_only_repair import repair_by_breaching

    if config.lowland_roughness_mode not in ("b2", "t8"):
        raise ValueError("Lowland roughness mode must be b2 or t8")
    if config.size_cells < 64:
        raise ValueError("size_cells must be at least 64")
    seed, origin, shape, dx = int(config.world_seed), config.origin, config.shape, SPACING_M
    set_num_threads(int(config.threads))
    start = time.perf_counter()

    # 1–2. Shared P1 / P2 construction and isostatic feedback.
    fields, _ = build_construction(
        seed, origin, shape, dx, domain=config.planning_domain, cache_dir=config.plateau_atlas_cache,
        use_plateau_atlas=config.use_plateau_atlas, atlas_path_override=config.plateau_atlas,
        hotspot_outline_fractal=config.hotspot_outline_fractal,
        plateau_outline_fractal=config.plateau_outline_fractal,
        plateau_b3a=config.plateau_b3a, plateau_b3b=config.plateau_b3b,
        progress=lambda label: _log(progress, label, start))
    target, isostasy, thickness = fields["target"], fields["isostasy"], fields["thickness"]
    forcing = {k: fields[k] for k in ("floor", "land", "uplift", "rock", "initial", "outlet_base")}
    del fields
    land = forcing["land"].astype(bool)
    if land.mean() < LOW_LAND_WARNING and progress is not None:
        progress(f"note: only {100 * land.mean():.1f}% of this window is land", time.perf_counter() - start)
    perimeter = raster_perimeter(shape)
    exits = ~land | perimeter
    _log(progress, "P2 fields", start)

    def p2_solve():
        def finish(h, receiver, order, area, mesh):
            h = apply_pyramid_erosion_detail(
                h, receiver, area, _basin_ids(receiver, order), land, exits, cells_m=dx,
                origin_x_m=origin[0], origin_z_m=origin[1], world_seed=seed, strength=1.0,
                node_x_m=mesh.node_x_m, node_z_m=mesh.node_z_m)
            for _ in range(8):
                h = talus_relax(h, exits, dx * 0.1, 0.88)
            return h
        bed, _ = solve_erosion_level(
            forcing["initial"], forcing["uplift"], forcing["rock"], exits, forcing["outlet_base"], dx, origin,
            config=ErosionConfig(P2_SLOPE_SCALE), world_seed=seed, floor_m=None, finish=finish, mesh_workers=2)
        return bed

    for iteration in range(int(config.feedback_iterations)):
        forcing["uplift"], _ = isostatic_feedback(forcing["uplift"], target, p2_solve(), land, dx)
        _log(progress, f"P2 isostatic feedback {iteration + 1}", start)
    parent = np.maximum(p2_solve(), 0)
    _log(progress, "P2 bed", start)

    # 3. Base b: continental floor, residual relief, transient integration with rebound.
    continental = lowpass_land(target - isostasy, land, dx)
    q = np.clip((thickness - 35.0) / 5.0, 0, 1)
    weight = q * q * (3 - 2 * q)
    weight[~land] = 0
    fixed = perimeter | ~land
    local_base = (continental * (1 - weight)).astype("f4")
    local_base[~land] = 0
    long_wave_target = lowpass_land(target, land, dx)
    del continental, q, thickness, isostasy
    boundary = np.maximum(parent + local_base, 0).astype("f4")
    boundary[~land] = 0
    init = forcing["initial"].copy()
    init[fixed] = boundary[fixed]
    uplift, rock = forcing["uplift"], forcing["rock"]
    talus = np.tan(np.deg2rad(TALUS_DEGREES))

    def finish(h, receiver, order, area, mesh):
        h = apply_pyramid_erosion_detail(
            h, receiver, area, _basin_ids(receiver, order), land, fixed, cells_m=dx,
            origin_x_m=origin[0], origin_z_m=origin[1], world_seed=seed, strength=1.0,
            node_x_m=mesh.node_x_m, node_z_m=mesh.node_z_m)
        relax_surface(h, fixed, np.ones(h.shape), dx, talus_slope=talus,
                      channel_sink_mask=(area >= 1e7) & land, transport_report={})
        h, _, _, _ = repair_and_measure(h, mesh, fixed, land, dx, origin)
        h[fixed] = boundary[fixed]
        return h

    p2, info = solve_erosion_level(
        init, uplift, rock, fixed, boundary, dx, origin, world_seed=seed, config=ErosionConfig(BASE_SLOPE_SCALE),
        external_area_m2=None, continental_base_m=local_base, finish=finish, mesh_workers=2, retain_mesh=True)
    mesh, receiver = info.pop("mesh"), info.pop("receiver")
    del info, init, forcing
    p2 = p2.astype("f4")
    raw = long_wave_target + 0.5 * (p2 - lowpass_land(p2, land, dx))
    residual_weight = weight.copy()
    residual_weight[fixed] = 0
    residual = (p2 + residual_weight * (raw - p2)).astype("f4")
    residual, _ = inherited_repair(residual, receiver, np.argsort(p2.ravel(), kind="stable"), land, dx, origin)
    del raw, receiver, target, long_wave_target
    scaled_uplift = BASE_SLOPE_SCALE * uplift
    if config.lowland_roughness:
        from terrain_pipeline.mountain_measurement import classify_terrain

        mountain, plateau = classify_terrain(p2, dx, land_mask=land)
        initial = initial_surface(
            residual, scaled_uplift, INTEGRATION_AGE, continental_bed_m=p2, thick_crust_weight=weight,
            lowland_roughness=True, roughness_land=land, roughness_mountains=mountain | plateau,
            roughness_fixed=fixed, spacing_m=dx, world_seed=seed,
            lowland_roughness_mode=config.lowland_roughness_mode)
    else:
        initial = initial_surface(residual, scaled_uplift, INTEGRATION_AGE, continental_bed_m=p2, thick_crust_weight=weight)
    initial[fixed] = boundary[fixed]
    del residual, p2
    _log(progress, "base b initial surface", start)
    flow = {}
    if config.flow_erosion:
        flow = _window_runoff(initial, land, origin, shape, dx, seed, config.planning_domain)
        _log(progress, "planning-climate runoff", start)
    h, _, _, area, record = integrate(
        initial, scaled_uplift, rock, mesh, fixed, age=INTEGRATION_AGE, steps=int(config.integration_steps),
        diffusion_coefficient=0, fixed_height=fixed, external_area_m2=None, routing_rule="global-cell-hash",
        world_seed=seed, rebound_fraction=REBOUND_FRACTION, rebound_cutoff_m=REBOUND_CUTOFF_M, rebound_land=land,
        **flow)
    if not record["completed"]:
        raise RuntimeError("transient integration did not complete")
    _log(progress, f"integration {config.integration_steps} steps", start)
    relax_surface(h, fixed, np.ones(h.shape), dx, talus_slope=talus,
                  channel_sink_mask=(area >= 1e7) & land, transport_report={})

    # 4. R3 breach-only repair.
    result = repair_by_breaching(h.astype("f4"), mesh, fixed, land, world_seed=seed,
                                 immutable_mask=perimeter, sea_baselevel_floor_m=0.0)
    bed = result.physical_bed_m.astype("f4")
    _log(progress, "R3 breach-only repair", start)
    values = bed[land]
    stats = dict(seconds=round(time.perf_counter() - start, 1), land_fraction=float(land.mean()))
    if values.size:
        p50, p95 = np.percentile(values, [50, 95])
        stats.update(land_elevation_p50_m=float(p50), land_elevation_p95_m=float(p95),
                     land_elevation_max_m=float(values.max()))
    return dict(bed_m=bed, land=land, lake_id=result.lake_id, origin_m=origin, spacing_m=dx, stats=stats)


def save_hillshade(path, bed, land, spacing_m):
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    from matplotlib.colors import LightSource, LinearSegmentedColormap

    terrain = LinearSegmentedColormap.from_list(
        "land", [(0.0, "#5f8f4e"), (0.15, "#a9b878"), (0.35, "#d8c99a"), (0.6, "#a88a6a"), (0.85, "#e8e4dc"),
                 (1.0, "#ffffff")])
    height = np.where(land, np.maximum(bed, 0), 0)
    vmax = max(float(np.percentile(height[land], 99.5)) if land.any() else 1.0, 1.0)
    shaded = LightSource(315, 45).shade(height, cmap=terrain, vert_exag=2, dx=spacing_m, dy=spacing_m,
                                        vmin=0, vmax=vmax, blend_mode="soft")
    shaded[~land, :3] = (0.62, 0.72, 0.82)
    km = bed.shape[0] * spacing_m / 1000
    fig, ax = plt.subplots(figsize=(9, 9))
    ax.imshow(shaded, extent=[0, km, km, 0])
    ax.set_xlabel("km")
    ax.set_ylabel("km")
    fig.tight_layout()
    fig.savefig(path, dpi=110)
    plt.close(fig)


def main(argv=None):
    p = argparse.ArgumentParser(description=__doc__.split("\n\n")[0])
    p.add_argument("--out", type=Path, required=True, help="output folder")
    p.add_argument("--seed", type=int, default=MountainRegionConfig.world_seed)
    p.add_argument("--size-km", type=float, default=600.0, help="window side length in km (960 m cells)")
    p.add_argument("--origin-x-m", type=float, help="window lower corner x; give both or neither")
    p.add_argument("--origin-z-m", type=float, help="window lower corner z; give both or neither")
    p.add_argument("--auto-origin", action="store_true",
                   help="search the planning core for a mountain window (default when --seed is not the "
                        "default seed and no origin is given)")
    p.add_argument("--threads", type=int, default=2)
    p.add_argument("--lowland-roughness-mode", choices=("b2", "t8"), default="t8",
                   help="how far from mountains the lowland roughness fades in: b2 over 150-300 km, "
                        "t8 over 0-10 km (default)")
    p.add_argument("--no-lowland-roughness", action="store_true", help="start from the earlier, smooth initial surface")
    p.add_argument("--png", action="store_true", help="also write a hillshade PNG (needs matplotlib)")
    x = p.add_argument_group("experimental options (all off by default)")
    x.add_argument("--plateau-outline-fractal", action="store_true", help="try the fractal P1 plateau outline")
    x.add_argument("--plateau-atlas", help="try a prepared world-coordinate P1 plateau atlas")
    x.add_argument("--hotspot-outline-fractal", action=argparse.BooleanOptionalAction, default=False,
                   help="warp the hotspot and companion hard-rock outline (experimental, default off)")
    x.add_argument("--use-plateau-atlas", action="store_true",
                   help="prepare and use the world plateau atlas (experimental, default off)")
    p.add_argument("--no-plateau-atlas", action="store_true", help="use the standard plateau forcing (default)")
    x.add_argument("--plateau-atlas-cache", help="directory for automatically prepared atlases")
    p.add_argument("--planning-core-origin-m", nargs=2, type=float, default=PlanningDomain().core_origin_m,
                   metavar=("X", "Z"), help="lower corner of the 6000 km planning core")
    x.add_argument("--plateau-b3a", action="store_true", help="add fine plateau outline detail (default off)")
    x.add_argument("--plateau-b3b", action="store_true", help="vary rim uplift and erodibility; requires B3a")
    p.add_argument("--flow-erosion", action=argparse.BooleanOptionalAction, default=True,
                   help="scale river incision by upstream mean runoff (default); --no-flow-erosion uses uniform incision")
    p.add_argument("--land-band", nargs=2, type=float, metavar=("LOW", "HIGH"),
                   help="hold the land fraction of --land-frame in [LOW, HIGH] (default: planning core, "
                        "0.25 0.50); a window cut from a world map must use the map's band and frame")
    p.add_argument("--land-frame", nargs=3, type=float, metavar=("X0", "Z0", "SIDE"),
                   help="square the land band applies to, in metres (default with --land-band: the "
                        "10,000 km world map frame)")
    a = p.parse_args(argv)
    if a.land_band is not None or a.land_frame is not None:
        from terrain_pipeline.world_water_layout import LayoutError, set_land_policy
        try:
            set_land_policy(a.land_frame, a.land_band)
        except LayoutError as error:
            p.error(f"--land-band / --land-frame: {error}")
    if a.plateau_atlas and a.no_plateau_atlas:
        p.error("--plateau-atlas and --no-plateau-atlas are mutually exclusive")
    if (a.origin_x_m is None) != (a.origin_z_m is None):
        p.error("give both --origin-x-m and --origin-z-m, or neither")
    if a.auto_origin and a.origin_x_m is not None:
        p.error("--auto-origin and an explicit origin are mutually exclusive")
    if not 0 <= a.seed < 2**64:
        p.error("--seed must be between 0 and 2**64 - 1")
    if not math.isfinite(a.size_km):
        p.error("--size-km must be a finite number")
    size_cells = int(round(a.size_km * 1000 / SPACING_M))
    if not MIN_SIZE_CELLS <= size_cells <= MAX_SIZE_CELLS:
        p.error(f"--size-km must be between {MIN_SIZE_CELLS * SPACING_M / 1000:.0f} and "
                f"{MAX_SIZE_CELLS * SPACING_M / 1000:.0f} km (960 m cells)")
    if a.origin_x_m is not None and not (math.isfinite(a.origin_x_m) and math.isfinite(a.origin_z_m)):
        p.error("the origin must be finite")
    if a.out.exists() and not a.out.is_dir():
        p.error(f"--out {a.out} exists and is not a folder")
    domain = PlanningDomain(tuple(a.planning_core_origin_m))
    if (a.origin_x_m is None) and size_cells * SPACING_M > domain.core_side_m and (
            a.auto_origin or a.seed != MountainRegionConfig.world_seed):
        p.error("the window is larger than the planning core: give an origin or a smaller --size-km")
    if a.origin_x_m is not None:
        origin = (a.origin_x_m, a.origin_z_m)
        if not (a.plateau_atlas or a.use_plateau_atlas or a.plateau_outline_fractal) and not _window_has_land(
                a.seed, origin, size_cells):
            p.error("no land in this window; pick another origin (e.g. on land in a world map) or omit the "
                    "origin to let the program search for a mountain window")
    elif a.auto_origin or a.seed != MountainRegionConfig.world_seed:
        print("searching the planning core for a mountain window (20 km P1 + P2, about a minute) ...", flush=True)
        origin, found = find_mountain_origin(a.seed, size_cells * SPACING_M, domain)
        print(f"origin ({origin[0]:.0f}, {origin[1]:.0f}) m: land {found['land_fraction']:.2f}, "
              f"coarse target p90 {found['target_p90_m']:.0f} m", flush=True)
        if found["land_fraction"] <= 0:
            p.error("the planning core of this seed has no land at this window size; pick an origin on land "
                    "in a world map (python -m terrain_pipeline.world_map)")
    else:
        # Fixed window of the default seed (the README hash refers to it).
        origin = (MountainRegionConfig.origin_x_m, MountainRegionConfig.origin_z_m)
    config = MountainRegionConfig(world_seed=a.seed, origin_x_m=origin[0], origin_z_m=origin[1],
                                  size_cells=size_cells, threads=a.threads,
                                  lowland_roughness=not a.no_lowland_roughness,
                                  lowland_roughness_mode=a.lowland_roughness_mode,
                                  plateau_outline_fractal=a.plateau_outline_fractal,
                                  hotspot_outline_fractal=a.hotspot_outline_fractal,
                                  plateau_atlas=a.plateau_atlas,
                                  use_plateau_atlas=a.use_plateau_atlas and not (a.no_plateau_atlas or a.plateau_outline_fractal),
                                  planning_domain=domain,
                                  plateau_atlas_cache=a.plateau_atlas_cache,
                                  plateau_b3a=a.plateau_b3a, plateau_b3b=a.plateau_b3b,
                                  flow_erosion=a.flow_erosion)
    a.out.mkdir(parents=True, exist_ok=True)
    result = generate_mountain_region(config, progress=lambda label, s: print(f"{s:7.1f} s  {label}", flush=True))
    np.savez_compressed(a.out / "mountain-region.npz", bed_m=result["bed_m"], land=result["land"],
                        lake_id=result["lake_id"], origin_m=result["origin_m"], spacing_m=result["spacing_m"])
    config_record = asdict(config)
    for option in ("plateau_outline_fractal", "plateau_atlas", "plateau_atlas_cache"):
        if not config_record[option]:
            del config_record[option]
    if a.land_band is not None or a.land_frame is not None:
        from terrain_pipeline.world_water_layout import land_policy
        frame, band = land_policy()
        config_record["land_policy"] = dict(frame_m=list(frame), band=list(band))
    (a.out / "mountain-region.json").write_text(
        json.dumps(dict(config=config_record, **result["stats"]), indent=2) + "\n", encoding="utf-8")
    if a.png:
        save_hillshade(a.out / "mountain-region.png", result["bed_m"], result["land"], result["spacing_m"])
    print(json.dumps(result["stats"]), flush=True)


if __name__ == "__main__":
    main()
