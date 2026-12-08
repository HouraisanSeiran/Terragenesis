# Terragenesis

English · [中文](README.zh-CN.md)

Terragenesis generates terrain from a single seed by simulating the processes that shape it:

- plate motion raises mountain belts;
- rivers cut valleys while the crust rebounds;
- a coarse planning layer solves the climate, decides which basins drain to the sea, and settles lakes and sediment fill by water balance.

It runs on the CPU and reads no stored maps. The same seed gives byte-identical output: checked across machines and Python 3.11 patch versions on Windows; Linux and macOS are not checked yet.

> **Status: research prototype.** It makes finite regions (300–2,000 km windows at 960 m) and a 10,000 km world map. The terrain is not yet as good as I want it to be: the land is too flat, ranges are often one-sided, and neighbouring windows do not join seamlessly. See [Known limits](#how-it-compares-with-earth-and-known-limits), [Work in progress](#work-in-progress) and [Roadmap](#roadmap).

<p align="center">
  <img src="docs/images/region-600km-summer.jpg" width="640" alt="A 600 km mountain region generated from one seed">
</p>
<p align="center"><sub>A 600 km mountain region in summer, generated from one seed. This picture comes from an earlier version of the map renderer, with a paper frame; the showcase in <a href="showcase/"><code>showcase/</code></a> draws the same style without the frame.</sub></p>

<table>
  <tr>
    <td width="44%"><img src="docs/images/continent-rivers-lakes.jpg" alt="Continent-scale rivers and lakes"></td>
    <td width="56%"><img src="docs/images/detail-summer-autumn.jpg" alt="The same mountains in summer and autumn"></td>
  </tr>
  <tr>
    <td><sub>A continent about 10,000 km across: main rivers and lakes from the 12 km planning layer</sub></td>
    <td><sub>The same mountains in summer (left) and autumn (right)</sub></td>
  </tr>
</table>

## Quick start

Tested on Windows 10/11 with Python 3.11; Linux and macOS should work but are not tested yet. It needs no GPU, and a few GB of free RAM (each worker process takes about 1 GB). From the repository root:

```sh
python -m pip install -r requirements.txt
python -m terrain_pipeline.mountain_region --out mountain-demo --png
python -m terrain_pipeline.mountain_region --out seed-42 --seed 42 --png
```

- **Default seed.** The first run builds a 600 km × 600 km region at 960 m spacing. It takes about 2 minutes on a 16-thread machine. The elevation array should hash to `be420977c645c68c`:

  ```sh
  python -c "import numpy as np, hashlib; print(hashlib.sha256(np.load('mountain-demo/mountain-region.npz')['bed_m'].tobytes()).hexdigest()[:16])"
  ```

  Check the array, not the `.npz` file: the file bytes also depend on the zip writer of your Python patch version (3.11.0 and 3.11.11 write different zip headers around identical arrays).
- **Other seeds.** With any other seed, the program first searches the seed's 6,000 km planning core for a mountain window (about 1.5 minutes), then builds the region. That makes about 3 minutes in total.
- **World map.** `python -m terrain_pipeline.world_map --out world --level full --png` draws land, sea and coarse mountain heights over a 10,000 km square (about 3 minutes; `--level quick` gives land and sea in under a minute).
- **Outputs.**
  - `mountain-region.npz`: `bed_m` elevation, `land` mask, `lake_id`;
  - `mountain-region.json`: statistics;
  - with `--png`, a hillshade.
- **Parallel workers.**
  - By default the program uses one worker process fewer than the logical cores, capped by available memory. On Windows it is also capped by the remaining commit limit, because every worker reserves about 1 GB when it loads numpy and scipy.
  - If a pool still runs out of memory, the program retries with fewer workers.
  - To choose yourself, set `TG_WORKERS=4` (or `TG_WORKERS=1` for serial). The worker count never changes the output.
- **Tests.** `python -m pip install pytest`, then `python -m pytest tests`: 39 files, 270 tests, about 7 minutes on Windows. They cover routing, depression repair, erosion, climate and moisture, the planning layer and its water ledger, the window entry and the command lines, and pin byte-identical outputs where the code promises them.

## Showcase (local web page)

<p align="center"><img src="docs/images/showcase.jpg" width="760" alt="The showcase page: parameters on the left, the styled world map on the right"></p>

```sh
python -m pip install -r requirements.txt -r showcase/requirements.txt
python showcase/server.py          # opens http://127.0.0.1:8770
```

1. Pick a seed and a land fraction, then generate a world map. The default "full" level shows mountains and climate and takes about 4–5 minutes; "quick" shows only land and sea, in under a minute.
2. Click a spot on a mountain belt (a lowland spot gives a flat window) and generate a 300, 600 or 1,000 km window there (600 km: about 2–3 minutes).
3. Switch each picture between the styled map, the plain hillshade and a 3-D view (WebGL2).

A few generation constants can be changed with sliders: plate size, plate boundary warp, uplift, erosion time, angle of repose, erosional rebound, lowland roughness, number of steps. With every slider at its default, the output is byte for byte the command-line output. The page is in English and Chinese. Results stay in `showcase-output/`. Details: [`showcase/README.md`](showcase/README.md).

The styled pictures are display only. Vegetation, snow and the river widths on the window picture come from a declared display climate (lapse rate, distance to the sea, orographic rain), not from the planning layer. The world picture takes its colours from the planning-layer climate.

## What it does

The 960 m region (`terrain_pipeline/mountain_region.py`) runs these steps from the seed alone:

1. **Tectonics.** Plates and an orogen ridge network. Crustal thickening sets the isostatic height of broad, flat-topped belts: `pyramid_p2_broad_orogen` and `skeleton_mountains`.
2. **Continental base.** A low initial surface with 2–50 km roughness, so that lowland rivers join into trees.
3. **River incision.** Stream-power incision over 60 transient steps with isostatic rebound: `pyramid_direct_transient`.
   - Incision is weighted by upstream runoff, so wet mountains erode faster.
   - Equal heights are ordered by a hash, so flat ground does not drain in stripes: `pyramid_hash_tie_routing`.
4. **Debris and pits.** Debris transport, then pits are breached rather than filled: `pyramid_breach_only_repair`.

The 12 km planning layer (`planning_one_way`) covers up to 10,000 km and works one way: terrain first, climate once.

- **Climate.** A latitude-belt climate with moisture transport. The sweep solver, `atmosphere_moisture_sweep`, cut a planet-wide solve from about 43 minutes to about 80 seconds.
- **Basins.** Water balance decides whether each basin drains inland or to the sea. Outlets are cut according to discharge and landscape age.
- **Sediment.** Depressions fill with sediment from a per-basin volume budget (what is deposited is what the basin received), with isostasy included. The monthly water ledger of the planning core is checked to close. The water left over becomes lakes and wetlands. An option, `FanPlanningOptions`, lets sediment enter at the inlets and build fans from there (`planning_basin_fans`).

Modules whose names contain `candidate`, and the `plateau_*` modules, are experiments that are off by default.

## How it differs

The core equations are not new. What differs is where the inputs come from and what is coupled to what.

- **Uplift and stream-power papers** are the direct predecessors: [Cordonnier et al. 2016](https://hal.science/hal-01262376), [Schott et al. 2023](https://h-schott.github.io/publications/uplift/publi_uplift.html) and [Tzathas et al. 2024](https://diglib.eg.org/handle/10.1111/cgf15033). You paint an uplift map, and stream-power erosion carves the relief, interactively or analytically. Terragenesis uses the same family of equations, but:
  - the uplift comes from plate motion and an orogen network, not from a painted map;
  - incision is scaled by runoff from a solved climate;
  - a continental planning layer adds water balance, endorheic basins, lakes and sediment fill.

  In exchange it is slower, cannot be edited, and runs only at 960 m.
- **World Machine, Gaea and similar tools** are node-based heightmap editors with erosion filters. You design the terrain, with far more detail (metres) and control. Terragenesis has no editor: plate motion decides where the ranges go, and one seed decides everything else.
- **mapgen4, Azgaar and similar map generators** are fast and interactive. Elevation comes from noise and painting, and rivers follow that elevation. Terragenesis is much slower, but its rivers erode the terrain over time and the climate's runoff sets how fast they cut.
- **Whole-planet generators** such as [WorldEngine](https://github.com/Mindwerks/worldengine) and [Undiscovered Worlds](https://github.com/JonathanCRH/Undiscovered_Worlds) simulate plates, climate and rivers over a whole sphere. Terragenesis does not do a sphere (its world map is a 10,000 km square), but its mountains are carved by rivers, and its basins and lakes come from water balance.
- **Learned generators** such as [Terrain Diffusion](https://github.com/xandergos/terrain-diffusion) make infinite, seed-consistent terrain with realistic 30 m detail in real time on a GPU, learned from Earth elevation data. They do not guarantee connected rivers and do not conserve water or sediment. Terragenesis uses process models with stated constants and needs no data. (A learned model may later add the detail below 960 m; see the roadmap. It would only refine, not decide, the terrain.)

## How it compares with Earth, and known limits

**What matches.** Measured in my own planning-layer runs on a 10,000 km continent. The measurement scripts and the HydroRIVERS reference data are not in this repository.

| Measure | This project | Earth |
| --- | --- | --- |
| Endorheic share of land | 18–19% | about 20% |
| Hack's law exponent | 0.52–0.55 | 0.51 (HydroRIVERS, South America and Africa) |
| Lakes that drain to the sea | 0.9% of land | 0.3–1% (Earth without glacial history) |

**What does not match yet.** Compared with ETOPO 10′ (Antarctica and Greenland removed) on four 20 km world maps:

| Measure | This project | Earth |
| --- | --- | --- |
| Median land elevation | 134–270 m | 376 m |
| Land at 500–1,000 m | 5–9% | 19% |

The land is too flat because only orogens are uplifted.

**Other known limits:**
- Ranges are often one-sided: steep on one side, with a broad plain on the other. Continental collision thickens only the upper plate.
- Lowland plains have too many parallel channels; see the continent image.
- In the planning layer, some sediment-filled basins become dead-flat plates: inland basin floors (about 0.8 million km² on the 10,000 km test continent) and sea-level delta surfaces.
- 960 m windows keep many small closed pits, mostly where uplift changes quickly across a belt.
- Some plains show radial, star-shaped hills. The cause is not yet diagnosed.
- Some plateau edges show straight, rectangular steps from the broad-orogen solve.
- Each window is solved as its own region, with the sea and the window edge as fixed outlets. Neighbouring windows do not join seamlessly.
- The calibrated constants hold only at 960 m spacing.
- There is no CI yet, and the tests run on Windows only so far. Many modules have no test of their own. Most code comments are in Chinese.

## Work in progress

What I am working on now (December 2026). None of it is in the default output yet; each part becomes the default only after it passes the checks under [How it is built](#how-it-is-built).

- **Windows that agree with the world.** Plates and orogens are being moved into fixed world coordinates, so a window shows the same ranges as the world map and as its neighbours. This works now, but makes a window 75–93% slower. A world-fixed tile cache that gives byte-identical results is being tested to win the time back.
- **Trunk rivers.** The paths and long profiles of the main rivers will be decided once on the 12 km planning layer and frozen. The 960 m windows will only read them, so a big river continues across window edges.
- **Closed pits in windows.** Most pits come from uplift gradients, not from erosion. Simple fixes so far either left flat plates or buried mountains, so none has been adopted.
- **Detail below 960 m.** A small flow-matching model adds 90 m (later 30 m) detail on top of the 960 m heights and rivers. It is trained only on public-domain NASA elevation data (SRTM 90 m now, NASADEM 30 m next). The goal is CPU inference, so that it also runs without an NVIDIA GPU. A first generic model is trained and evaluated; it is not in this repository and not part of any default output.

## Roadmap

In rough order. The order changes when a step fails its checks.

1. **Trunk rivers** (above), then **960 m computation domains** that join at river confluences.
2. **Divide bands** between basins, with river capture decided once before the divide is fixed.
3. **World-fixed fields**: tectonics and terrain computed once on the generation area and fixed, with calibration on the real generated area.
4. **Hydrological domains** for a seamless infinite world (next section).
5. **Coupled planning-layer solver**: an implicit, stack-ordered stream-power update (Yuan et al. 2019) instead of the current operator splitting.
6. **Hills and low plateaus**: old, eroded mountain belts and broader mantle uplift, to fix the flat land. **Two-sided collision** thickening, to fix one-sided ranges.
7. **Determinism, saves and caches**: versioned products, cache invalidation, and stress tests on large areas.
8. **Weather**: daily rain from the climate, storms that move with the prevailing wind, floods routed on the river network.
9. **More landforms**: lithology, glacial U-valleys and cirques, and climate landforms (karst, dunes, loess, deltas, permafrost).

### Hydrological domains

An infinite world has no edge, so rivers must be computed piece by piece, and the result must not depend on which piece comes first. Two common answers both fail:

- **Fixed tiles** (for example super-cells with forced divides on the cell edges) are bounded and order-free, but the grid decides where the divides are.
- **Growing basins** from what is already generated lets divides follow the terrain, but the result can depend on the order of growth.

A **hydrological domain** combines the two. It is one large river system, from its sources to its end (a river mouth or a terminal lake), plus its zone of influence (floodplain and delta apron). Neighbouring domains may overlap. The plan:

1. **Skeleton.** On a smoothed tectonic field that depends only on world coordinates (60–80 km cells), every cell drains to a local low point or to the coast. Neighbouring macro-basins merge across low saddles in a fixed number of rounds: each basin picks its lowest saddle, and two basins merge only when they pick each other. That keeps the rule local and order-free. The prominence a saddle needs falls as the merged basin grows, and merging stops at a span of 6,000 km. Earth's largest basins span 3,000–4,100 km in a straight line (Nile about 4,100 km, Amazon about 3,300 km), so 6,000 km leaves room.
2. **Identity.** A domain that drains to the sea is named after the coarse cell of its main river mouth, and an inland one after its deepest cell. Whichever side generation comes from, it finds the same domain.
3. **Overlap and divides.** Two neighbouring domains share a ridge band. The divide inside the band is solved once at 12 km, used by both sides and then locked. River capture is decided in the band before the divide is locked, with a cap on the area that one capture can move. If the true divide leaves the band, it is cut at the band edge and the cut share is reported; for trunk rivers that share must be zero.
4. **Overflow.** An inland lake that overflows does not merge two domains. The upstream domain hands a point source (spill height, discharge, sediment) to the downstream one.
5. **Inside a domain.** Trunk river first, from source to end, then tributaries, from source to confluence.

Acceptance: byte-identical products for any exploration order and for shifted anchors; divide offset percentiles against one whole-continent solve; basins compared with HydroRIVERS. Open problem before this step: the planning-layer climate is solved over a whole area at once, so two overlapping domains would not get byte-identical rain. The climate has to become local first.

Status: design agreed, not implemented.

## Other modules

`terrain_pipeline/` also holds earlier modules: plate tectonics, mountain systems and island chains, climate and land-surface hydrology, rivers, lakes and deltas, water and sediment processes, and local 3-D landforms and geometry. Each has its own stated limits. A minimal example evolves a finite periodic plane at 10 km spacing for 12 steps and returns elevations in metres; paste it into a Python interpreter started at the repository root:

```python
from terrain_pipeline.tectonic import TectonicConfig, evolve

config = TectonicConfig(
    shape=(64, 64), cell_size_m=10_000, plate_count=6,
    world_seed=20260903, steps=12,
)
result = evolve(config)
print(result.elevation_m.shape)
```

`diffusion/` keeps the noise, condition fields and optional backend adapters the algorithms use. The CPU examples need no model. Terrain Diffusion inference needs a matching upstream implementation, PyTorch and a local model; the pyDeltaRCM backend needs `pyDeltaRCM==2.3.0`.

## How it is built

One person built this, with heavy use of AI coding assistants for design discussion, code and English text. A change becomes the default only after it passes measured checks:
- the default output must stay byte-identical, or the change is reviewed as a new baseline;
- Earth statistics;
- side-by-side images.

Training data for any learned part is limited to public-domain or openly licensed sources (currently only public-domain NASA elevation data).

## License

Apache License 2.0; see [LICENSE](LICENSE). Third-party credits are in [NOTICE](NOTICE).
