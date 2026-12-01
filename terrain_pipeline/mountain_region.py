"""Seed-to-mountains regional entry: the base b2 recipe on one finite window.

Chain (all inputs derived from the world seed; no saved intermediate files):

1. P1 forcing: plate kinematics, orogen ridge network and fractal window inputs
   (``tectonic_orogen_network`` + ``window_inputs_fractal``);
2. P2 broad orogen fields: flat-top thrust strips, crust thickness, isostatic target
   (``build_region_broad``), solved at 960 m with two damped isostatic feedbacks;
3. Base b2: continental long-wave floor plus residual relief and the R25/R26
   t6a lowland initial roughness, 60 steps of direct
   transient stream-power integration with hash tie routing and 0.8 isostatic
   rebound above 100 km, 22 degree talus relaxation;
4. R3 breach-only depression repair (lakes are kept, nothing is filled).

The window is solved as its own region: its perimeter and the sea are fixed outlets
and no upstream area enters from outside. Relative to the full 2,017 km region of the
r21 base this gives the same mountain belts and coastlines, with small differences
near the window edges. Calibrated constants are tied to the 960 m spacing.
Lowland roughness is enabled by default; ``--no-lowland-roughness`` restores
the base b initial-surface rule. Its mountain/plateau mask is classified from the
pre-integration steady bed, with no mountains assumed outside the window.
The roughness FFT is generated for the requested shape: overlapping independent
windows do not share a common realization. This finite-window entry does not
establish seamless infinite-world generation.

Example::

    python -m terrain_pipeline.mountain_region --out mountain-demo --size-km 600 --png
"""
from __future__ import annotations

import argparse
from dataclasses import dataclass, asdict
import json
from pathlib import Path
import time

import numpy as np

SPACING_M = 960.0
# Calibrated with the r21 base (P1 slope threshold, P2 and base stream-power scales,
# integration age in model units). Valid only at SPACING_M.
P1_SLOPE_THRESHOLD = 0.46640313075598255
P2_SLOPE_SCALE = 227.678
BASE_SLOPE_SCALE = 196.574
INTEGRATION_AGE = 7.39155702645758
REBOUND_FRACTION = 0.8
REBOUND_CUTOFF_M = 100_000.0
TALUS_DEGREES = 22.0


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
    natural_coast: bool = True

    @property
    def origin(self):
        return (float(self.origin_x_m), float(self.origin_z_m))

    @property
    def shape(self):
        return (int(self.size_cells), int(self.size_cells))


def _log(progress, label, start):
    if progress is not None:
        progress(label, time.perf_counter() - start)


def generate_mountain_region(config: MountainRegionConfig = MountainRegionConfig(), progress=None, *,
                             accelerator=None, include_hydrology=False, terrain_only=False, tectonic_context=None,
                             coast_mask=None):
    """Return ``dict(bed_m, land, lake_id, origin_m, spacing_m, stats)`` for one window."""
    from numba import set_num_threads
    from scipy.ndimage import gaussian_filter
    from terrain_pipeline.regional_orogen_relief import window_inputs_fractal
    from terrain_pipeline.pyramid_orogen_network import tectonic_orogen_network, PLATE_WARP
    from terrain_pipeline.pyramid_p2_broad_orogen import build_region_broad, isostatic_feedback, lowpass_land
    from terrain_pipeline.pyramid_erosion import ErosionConfig, solve_erosion_level
    from terrain_pipeline.pyramid_erosion_detail import apply_pyramid_erosion_detail, enhance_mountain_relief
    from terrain_pipeline.pyramid_terrain_levels import _basin_ids, raster_perimeter
    from terrain_pipeline.world_terrain import talus_relax
    from terrain_pipeline.pyramid_matched_incision import inherited_repair, initial_surface
    from terrain_pipeline.pyramid_talus_candidate import relax_surface
    from terrain_pipeline.pyramid_p2_bed_repair import repair_and_measure
    from terrain_pipeline.pyramid_direct_transient import integrate
    from terrain_pipeline.pyramid_breach_only_repair import repair_by_breaching

    if config.size_cells < 64:
        raise ValueError("size_cells must be at least 64")
    seed, origin, shape, dx = int(config.world_seed), config.origin, config.shape, SPACING_M
    set_num_threads(int(config.threads))
    blur = gaussian_filter if accelerator is None else accelerator.gaussian_filter
    start = time.perf_counter()

    # 1. P1 forcing from the seed.
    end = tuple(o + (n - 1) * dx for o, n in zip(origin, shape[::-1]))
    tectonics = tectonic_context
    if tectonics is None:
        tectonics = tectonic_orogen_network(seed, (*origin, *end), plate_warp=PLATE_WARP)
    hist = window_inputs_fractal(seed, tectonics[0], origin, shape, dx, P1_SLOPE_THRESHOLD,
                                 pointwise_rows=64, envelope_only=True, coast_mask=coast_mask)
    historical = dict(floor=hist["base"].astype(np.float32), land=hist["land"],
                      uplift=hist["uplift"].astype(np.float32), rock=hist["erodibility"].astype(np.float32))
    del hist
    _log(progress, "P1 forcing", start)

    # 2. P2 broad orogen fields and isostatic feedback.
    fields, _ = build_region_broad(seed, origin, shape, dx, historical, blur=blur, tectonics=tectonics)
    seabed = historical['floor'] if config.natural_coast else None
    del historical, tectonics
    target, isostasy, thickness = fields["target"], fields["isostasy"], fields["thickness"]
    forcing = {k: fields[k] for k in ("floor", "land", "uplift", "rock", "initial", "outlet_base")}
    del fields
    land = forcing["land"].astype(bool)
    perimeter = raster_perimeter(shape)
    exits = ~land | perimeter
    _log(progress, "P2 fields", start)
    mesh = None

    def p2_solve():
        nonlocal mesh
        def finish(h, receiver, order, area, mesh):
            h = apply_pyramid_erosion_detail(
                h, receiver, area, _basin_ids(receiver, order), land, exits, cells_m=dx,
                origin_x_m=origin[0], origin_z_m=origin[1], world_seed=seed, strength=1.0,
                node_x_m=mesh.node_x_m, node_z_m=mesh.node_z_m)
            for _ in range(8):
                h = talus_relax(h, exits, dx * 0.1, 0.88)
            return h
        bed, info = solve_erosion_level(
            forcing["initial"], forcing["uplift"], forcing["rock"], exits, forcing["outlet_base"], dx, origin,
            config=ErosionConfig(P2_SLOPE_SCALE), world_seed=seed, floor_m=None, finish=finish, mesh_workers=2,
            retain_mesh=True, prepared_mesh=mesh)
        mesh = info["mesh"]
        return bed

    for iteration in range(int(config.feedback_iterations)):
        forcing["uplift"], _ = isostatic_feedback(forcing["uplift"], target, p2_solve(), land, dx, blur=blur)
        _log(progress, f"P2 isostatic feedback {iteration + 1}", start)
    parent = np.maximum(p2_solve(), 0)
    _log(progress, "P2 bed", start)

    # 3. Base b: continental floor, residual relief, transient integration with rebound.
    continental = lowpass_land(target - isostasy, land, dx, blur=blur)
    q = np.clip((thickness - 35.0) / 5.0, 0, 1)
    weight = q * q * (3 - 2 * q)
    weight[~land] = 0
    fixed = perimeter | ~land
    local_base = (continental * (1 - weight)).astype("f4")
    local_base[~land] = 0
    long_wave_target = lowpass_land(target, land, dx, blur=blur)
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
        external_area_m2=None, continental_base_m=local_base, finish=finish, prepared_mesh=mesh)
    receiver = info.pop("receiver")
    del info, init, forcing
    p2 = p2.astype("f4")
    raw = long_wave_target + 0.5 * (p2 - lowpass_land(p2, land, dx, blur=blur))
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
            roughness_fixed=fixed, spacing_m=dx, world_seed=seed)
    else:
        initial = initial_surface(residual, scaled_uplift, INTEGRATION_AGE, continental_bed_m=p2, thick_crust_weight=weight)
    initial[fixed] = boundary[fixed]
    del residual, p2
    _log(progress, "base b initial surface", start)
    h, _, _, area, record = integrate(
        initial, scaled_uplift, rock, mesh, fixed, age=INTEGRATION_AGE, steps=int(config.integration_steps),
        diffusion_coefficient=0, fixed_height=fixed, external_area_m2=None, routing_rule="global-cell-hash",
        world_seed=seed, rebound_fraction=REBOUND_FRACTION, rebound_cutoff_m=REBOUND_CUTOFF_M,
        rebound_land=land, rebound_filter=blur, receiver_accelerator=accelerator)
    if not record["completed"]:
        raise RuntimeError("transient integration did not complete")
    _log(progress, f"integration {config.integration_steps} steps", start)
    relax_surface(h, fixed, np.ones(h.shape), dx, talus_slope=talus,
                  channel_sink_mask=(area >= 1e7) & land, transport_report={})

    physical = enhance_mountain_relief(h.astype('f4'), land, fixed)
    if config.natural_coast:
        from .region_coast import restore_coast

        physical = restore_coast(physical, land, seabed, dx)
        _log(progress, "coastal surface", start)
    if terrain_only:
        return dict(bed_m=physical, land=land, origin_m=origin, spacing_m=dx)

    # 4. R3 breach-only repair.
    result = repair_by_breaching(physical, mesh, fixed, land, world_seed=seed,
                                 immutable_mask=perimeter, sea_baselevel_floor_m=0.0)
    bed = result.physical_bed_m.astype("f4")
    _log(progress, "R3 breach-only repair", start)
    values = bed[land]
    stats = dict(seconds=round(time.perf_counter() - start, 1), land_fraction=float(land.mean()))
    if values.size:
        p50, p95 = np.percentile(values, [50, 95])
        stats.update(land_elevation_p50_m=float(p50), land_elevation_p95_m=float(p95),
                     land_elevation_max_m=float(values.max()))
    output = dict(bed_m=bed, land=land, lake_id=result.lake_id, origin_m=origin, spacing_m=dx, stats=stats)
    if include_hydrology:
        output['hydrology'] = result
        output['node_positions'] = (mesh.node_x_m, mesh.node_z_m)
    return output


def save_hillshade(path, bed, land, spacing_m, *, accelerator=None):
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    from matplotlib.colors import LightSource, LinearSegmentedColormap

    terrain = LinearSegmentedColormap.from_list(
        "land", [(0.0, "#5f8f4e"), (0.15, "#a9b878"), (0.35, "#d8c99a"), (0.6, "#a88a6a"), (0.85, "#e8e4dc"),
                 (1.0, "#ffffff")])
    height = np.where(land, np.maximum(bed, 0), 0)
    vmax = max(float(np.percentile(height[land], 99.5)) if land.any() else 1.0, 1.0)
    light = LightSource(315, 45)

    def shade_on_cpu():
        shaded = light.shade(height, cmap=terrain, vert_exag=2, dx=spacing_m, dy=spacing_m,
                             vmin=0, vmax=vmax, blend_mode="soft")
        shaded[~land, :3] = (0.62, 0.72, 0.82)
        return shaded

    shaded = (shade_on_cpu() if accelerator is None else
              accelerator.shade(height, land, spacing_m, vmax, light, terrain, shade_on_cpu))
    km = bed.shape[0] * spacing_m / 1000
    fig, ax = plt.subplots(figsize=(9, 9))
    ax.imshow(shaded, extent=[0, km, km, 0])
    ax.set_xlabel("km")
    ax.set_ylabel("km")
    fig.tight_layout()
    fig.savefig(path, dpi=110)
    plt.close(fig)


def main(argv=None):
    from terrain_pipeline.mountain_gpu import MountainDevice

    p = argparse.ArgumentParser(description=__doc__.split("\n\n")[0])
    p.add_argument("--out", type=Path, required=True, help="output folder")
    p.add_argument("--seed", type=int, default=MountainRegionConfig.world_seed)
    p.add_argument("--size-km", type=float, default=600.0, help="window side length in km (960 m cells)")
    p.add_argument("--origin-x-m", type=float, default=MountainRegionConfig.origin_x_m)
    p.add_argument("--origin-z-m", type=float, default=MountainRegionConfig.origin_z_m)
    p.add_argument("--threads", type=int, default=2)
    p.add_argument("--no-lowland-roughness", action="store_true", help="use the previous base b initial surface")
    p.add_argument("--png", action="store_true", help="also write a hillshade PNG (needs matplotlib)")
    p.add_argument("--device", default="cpu", help="cpu (default), auto, cuda, or cuda:N")
    p.add_argument("--timings", type=Path, help="write device selection and timing JSON")
    p.add_argument("--legacy-coast", action="store_true", help="keep the historical zero-depth sea and coast")
    a = p.parse_args(argv)
    config = MountainRegionConfig(world_seed=a.seed, origin_x_m=a.origin_x_m, origin_z_m=a.origin_z_m,
                                  size_cells=int(round(a.size_km * 1000 / SPACING_M)), threads=a.threads,
                                  lowland_roughness=not a.no_lowland_roughness,
                                  natural_coast=not a.legacy_coast)
    try:
        accelerator = MountainDevice(a.device, config.size_cells)
    except ValueError as error:
        p.error(str(error))
    a.out.mkdir(parents=True, exist_ok=True)
    result = generate_mountain_region(config, progress=lambda label, s: print(f"{s:7.1f} s  {label}", flush=True),
                                      accelerator=accelerator)
    np.savez_compressed(a.out / "mountain-region.npz", bed_m=result["bed_m"], land=result["land"],
                        lake_id=result["lake_id"], origin_m=result["origin_m"], spacing_m=result["spacing_m"])
    (a.out / "mountain-region.json").write_text(
        json.dumps(dict(config=asdict(config), **result["stats"]), indent=2) + "\n", encoding="utf-8")
    if a.png:
        save_hillshade(a.out / "mountain-region.png", result["bed_m"], result["land"], result["spacing_m"],
                       accelerator=accelerator)
    if a.timings:
        a.timings.write_text(json.dumps(accelerator.timings(), indent=2) + "\n", encoding="utf-8")
    print(json.dumps(result["stats"]), flush=True)


if __name__ == "__main__":
    main()
