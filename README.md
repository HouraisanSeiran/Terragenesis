# Terragenesis

Terragenesis generates terrain from a single seed by simulating the processes that shape it:

- plate motion raises mountain belts;
- rivers cut valleys while the crust rebounds;
- a coarse planning layer solves the climate, decides which basins drain to the sea, and settles lakes and sediment fill by water balance.

It runs on the CPU and reads no stored maps or training data. The same seed gives byte-identical output on any machine.

<p align="center">
  <img src="docs/images/region-600km-summer.jpg" width="640" alt="A 600 km mountain region generated from one seed">
</p>
<p align="center"><sub>A 600 km mountain region in summer, generated from one seed. Styled with a separate map renderer that is not in this repository; <code>--png</code> writes a plain hillshade. · 600 km 山脉区域（夏），由一个种子生成；用另一个未公开的渲染工具做了风格化，本仓库 <code>--png</code> 输出的是素色晕渲。</sub></p>

<table>
  <tr>
    <td width="44%"><img src="docs/images/continent-rivers-lakes.jpg" alt="Continent-scale rivers and lakes"></td>
    <td width="56%"><img src="docs/images/detail-summer-autumn.jpg" alt="The same mountains in summer and autumn"></td>
  </tr>
  <tr>
    <td><sub>A continent about 10,000 km across: main rivers and lakes from the 12 km planning layer · 约 1 万 km 宽的大陆：12 km 规划层上的主要河流和湖泊</sub></td>
    <td><sub>The same mountains in summer (left) and autumn (right) · 同一片山区的夏（左）与秋（右）</sub></td>
  </tr>
</table>

## Quick start

Python 3.11 (the tested version). From the repository root:

```sh
python -m pip install -r requirements.txt
python -m terrain_pipeline.mountain_region --out mountain-demo --png
python -m terrain_pipeline.mountain_region --out seed-42 --seed 42 --png
```

- **Default seed.** The first run builds a 600 km × 600 km region at 960 m spacing. It takes about 2 minutes on a 16-core desktop. `mountain-demo/mountain-region.npz` should have SHA-256 `c2f9d68ba75f7c00…`.
- **Other seeds.** With any other seed, the program first searches the seed's 6,000 km planning core for a mountain window (about 1.5 minutes), then builds the region. That makes about 3 minutes in total.
- **Outputs.**
  - `mountain-region.npz`: `bed_m` elevation, `land` mask, `lake_id`;
  - `mountain-region.json`: statistics;
  - with `--png`, a hillshade.
- **Parallel workers.**
  - By default the program uses one worker process fewer than the logical cores, capped by available memory. On Windows it is also capped by the remaining commit limit, because every worker reserves about 1 GB when it loads numpy and scipy.
  - If a pool still runs out of memory, the program retries with fewer workers.
  - To choose yourself, set `TG_WORKERS=4` (or `TG_WORKERS=1` for serial). The worker count never changes the output.
- **Tests.** `python -m pip install pytest`, then `python -m pytest tests`.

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
- **Sediment.** Depressions fill with sediment, with mass conserved and isostasy included. The water left over becomes lakes and wetlands.

Modules whose names contain `candidate`, and the `plateau_*` modules, are experiments that are off by default.

## How it differs

- **World Machine, Gaea and similar tools** are node-based heightmap editors with erosion filters. You design the terrain. Terragenesis has no editor: plate motion decides where the ranges go, and one seed decides everything else.
- **mapgen4 and similar map generators** are fast and interactive. Elevation comes from noise and painting, and rivers follow that elevation. Terragenesis is much slower, but its rivers erode the terrain over time and the climate's runoff sets how fast they cut.
- **Learned generators**, such as diffusion models trained on DEMs, need training data and do not conserve water or sediment. Terragenesis uses process models with stated constants and needs no data.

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

The land is too flat because only orogens are uplifted. Hills and low plateaus are the next work.

**Other known limits:**
- Ranges are often one-sided: steep on one side, with a broad plain on the other.
- Lowland plains have too many parallel channels; see the continent image.
- In the planning layer, some sediment-filled basins become dead-flat plates: inland basin floors (about 0.8 million km² on the 10,000 km test continent) and sea-level delta surfaces.
- Some plains show radial, star-shaped hills. The cause is not yet diagnosed.
- Each window is solved as its own region, with the sea and the window edge as fixed outlets. Neighbouring windows do not join seamlessly. Infinite-world generation is in development.
- The calibrated constants hold only at 960 m spacing.
- There is no CI yet; `tests/` holds only a first unit test. Most code comments and the Chinese section below are in Chinese.

## How it is built

One person built this, with heavy use of AI coding assistants for design discussion, code and English text. A change becomes the default only after it passes measured checks:
- the default output must stay byte-identical, or the change is reviewed as a new baseline;
- Earth statistics;
- side-by-side images.

---

## 中文说明

面向世界地形生成的 Python 算法源码。包含板块构造、山系和岛链、气候与陆面水文、河湖与三角洲、水沙过程，以及局部三维地貌与几何表示。各模块有独立的适用边界；完整无限世界生成尚未通过端到端验收。

需要 Python 3.11。在仓库根目录运行：

```sh
python -m pip install -r requirements.txt
```

最小示例：在 10 km 格距的有限周期平面上演化 12 步，返回米制高程数组。将下段粘贴到从仓库根目录启动的 Python 解释器。

```python
from terrain_pipeline.tectonic import TectonicConfig, evolve

config = TectonicConfig(
    shape=(64, 64), cell_size_m=10_000, plate_count=6,
    world_seed=20260903, steps=12,
)
result = evolve(config)
print(result.elevation_m.shape)
```

`terrain_pipeline/` 是算法主体；`diffusion/` 保留算法依赖的噪声、条件场和可选后端适配。纯 CPU 示例不需要模型。使用 Terrain Diffusion 推理须自行准备匹配的上游实现、PyTorch 和本地模型；使用 pyDeltaRCM 后端须单独安装 `pyDeltaRCM==2.3.0`。完整工程的预览、游戏适配、历史数据和验收入口不在此发行范围。

### 山脉与区域地形（2026-11 更新）

`terrain_pipeline/pyramid_*.py` 是米制金字塔上的山脉与区域地形算法，按以下顺序组合使用：

1. 构造场：`pyramid_p2_broad_orogen`（宽平顶山带、山带间距与均衡回弹的大陆基底）、`skeleton_mountains`（世界锚定的弯曲山脊带）；
2. 瞬态河流下切：`pyramid_direct_transient`（隐式下切加有限差分扩散）、`pyramid_hash_tie_routing`（同高程按哈希定序，避免条纹）；
3. 稳态与分层侵蚀：`pyramid_erosion`、`pyramid_terrain_levels`；
4. 洼地处理：`pyramid_breach_only_repair`（只挖通、不填平）；
5. 岩性与冰川地貌（可选）：`pyramid_lithology`、`pyramid_glacial_relief`；
6. 径流降尺度：`pyramid_runoff_downscale`（Smith–Barstad 地形降水）。

名称带 `candidate` 的模块是默认关闭的试验选项。

#### 一条命令生成山脉区域

`terrain_pipeline/mountain_region.py` 把上面各步按现行基底的配方串起来：只用世界种子，依次生成板块与造山带网络、P2 构造场（含两次均衡反馈）、大陆基底（低地初始面加 2–50 km 起伏，让低地河网汇成树枝状；现行为基底 b3）、60 步瞬态河流下切（带均衡回弹）、碎石搬运和只挖通的洼地修复，不读任何预存数据。下切默认按上游平均径流加权（湿润山地切得更快，`--no-flow-erosion` 回到 b3）。在仓库根目录运行：

```sh
python -m terrain_pipeline.mountain_region --out mountain-demo --size-km 600 --png
```

输出 `mountain-region.npz`（`bed_m` 高程、`land` 陆地、`lake_id` 湖泊，960 m 格距）、统计 `mountain-region.json`，加 `--png` 时另存晕渲图（用 matplotlib，已在 `requirements.txt` 里）。

换种子：

```sh
python -m terrain_pipeline.mountain_region --out seed-42 --seed 42 --png
```

默认种子 20260903 用登记好的窗口，落在一条主山带上。换 `--seed` 而不给原点时，程序先在 6,000 km 见方的规划核心上用 20 km 粗网格算一遍构造场（约 1.5 分钟），挑陆地至少 60%、山最高的窗口；`--auto-origin` 对默认种子也这样找。也可以用 `--origin-x-m`、`--origin-z-m` 自己指定窗口左下角，窗口里没有陆地时会直接报错。每个种子的规划核心里陆地占 25–50%。参考耗时（Windows，默认设置）：600 km 约 2 分钟，换种子另加约 1.5 分钟找窗口；1000 km 约 4.5–5 分钟。

并行进程数：默认用逻辑核数减一，并按可用内存封顶；Windows 上还按剩余的提交内存封顶（每个工作进程载入 numpy、scipy 后约占 1 GB 提交内存）。进程池仍然内存不足时自动减半重试，最后退回单进程。可以用 `TG_WORKERS=4`（或 `TG_WORKERS=1` 单进程）自己指定；进程数不改变结果。

窗口作为独立区域求解：四周和海作固定出口，没有窗外的汇水流入。相邻窗口不能无缝拼接：板块和地壳厚度与窗口无关，但山脊线和抬升还依赖窗口范围，同一地点在不同窗口里可能差几十 km（正在修）。无限世界生成还在开发。标定常数只适用于 960 m 格距。

### 规划层：气候、河网与湖泊（2026-12 更新）

12 km 格距的规划层在大范围（实测 10,000 km 见方）上先定出气候、流域和湖泊，再交给 960 m 区域层。采用单向流程：地形先定，气候只算一次。

- 气候：`planning_climate`、`world_climate`、`climate_latitude`（纬度气压带）、`atmosphere_moisture_sweep`（水汽输送的扫掠解法，整球求解从约 43 分钟降到约 80 秒）、`climate_evaporation`、`climate_snow_melt`；
- 洼地和湖泊：`planning_one_way` 是入口。在原始地表上按水量平衡判内流或外流（`planning_inland`、`pyramid_closed_basins`）；外流洼地的出口按流量和地貌年龄挖开；洼地按"来沙 × 时间"填积，计入沉积均衡，泥沙全程守恒（`planning_basin_sediment`）；剩下的水按深浅分成湖泊和湿地；残余小坑再处理（`planning_residual_pools`）；
- 共用的河流下切更新：`stream_power`，规划层和 960 m 层用同一份；
- 低地起伏：`world_lowland_roughness`，只依赖世界坐标的带限分形场（波长 24–500 km），可选；
- 产品读写与调度：`planning_product`、`planning_flow`、`planning_scheduler`、`planning_construction`。

当前结果对照地球数据（在作者自己的规划层运行上测得，测量脚本和 HydroRIVERS 对照数据不在本仓库）：内流区约占陆地 18–19%（地球约 20%），Hack 指数 0.52–0.55（HydroRIVERS 南美、非洲 0.51），外流湖约占陆地 0.9%（无冰川历史的地球参照 0.3–1%）。还不像地球的地方：陆地整体偏平（陆地高程中位数 134–270 m，地球 376 m；500–1,000 m 只占 5–9%，地球 19%），山脉常常一侧陡、一侧是大平原，低地的平行河道偏多，部分被泥沙填满的盆地成了完全水平的平板（内流盆地底约 80 万 km²，另有海平面三角洲面），部分平原有放射状的星形小丘（原因还没查清）。`plateau_*`、`pyramid_hillslope_coupling`、`pyramid_multiflow`、`pyramid_time_steady` 和名称带 `candidate` 的模块是默认关闭的试验选项。

## License · 许可证

Apache License 2.0; see [LICENSE](LICENSE). Third-party credits are in [NOTICE](NOTICE). · 本仓库以 [Apache License 2.0](LICENSE) 发布，第三方致谢与说明见 [NOTICE](NOTICE)。
