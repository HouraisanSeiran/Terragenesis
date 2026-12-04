# Terragenesis 核心算法

<p align="center">
  <img src="docs/images/region-600km-summer.jpg" width="640" alt="A 600 km mountain region generated from one seed">
</p>
<p align="center"><sub>600 km 山脉区域（夏），由一个种子生成；风格化渲染 · A 600 km mountain region in summer, generated from one seed (stylized rendering)</sub></p>

<table>
  <tr>
    <td width="44%"><img src="docs/images/continent-rivers-lakes.jpg" alt="Continent-scale rivers and lakes"></td>
    <td width="56%"><img src="docs/images/detail-summer-autumn.jpg" alt="The same mountains in summer and autumn"></td>
  </tr>
  <tr>
    <td><sub>约 1 万 km 宽的大陆：12 km 规划层上的主要河流和湖泊 · A continent about 10,000 km across: main rivers and lakes from the 12 km planning layer</sub></td>
    <td><sub>同一片山区的夏（左）与秋（右） · The same mountains in summer (left) and autumn (right)</sub></td>
  </tr>
</table>

面向世界地形生成的 Python 算法源码。包含板块构造、山系和岛链、气候与陆面水文、河湖与三角洲、水沙过程，以及局部三维地貌与几何表示。各模块有独立的适用边界；完整无限世界生成尚未通过端到端验收。

**English summary.** Terragenesis is a physically based terrain generator in Python. From a single world seed it builds plate-driven mountain belts, runs river incision with isostatic rebound, solves a latitude-belt climate, and settles lakes, wetlands and sediment fill, all on CPU and without saved input data. A 600 km × 600 km region at 960 m resolution takes about 2 minutes and under 1 GB of memory. Statistics are checked against Earth data: Hack's law, basin-size distribution (HydroRIVERS) and the share of endorheic land. Any seed works: `python -m terrain_pipeline.mountain_region --out demo --seed 42 --png` first searches the seed's 6,000 km planning core for a mountain window (about a minute), then builds the region. Infinite-world generation is still in development. Licensed under Apache-2.0.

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

## 山脉与区域地形（2026-11 更新）

`terrain_pipeline/pyramid_*.py` 是米制金字塔上的山脉与区域地形算法，按以下顺序组合使用：

1. 构造场：`pyramid_p2_broad_orogen`（宽平顶山带、山带间距与均衡回弹的大陆基底）、`skeleton_mountains`（世界锚定的弯曲山脊带）；
2. 瞬态河流下切：`pyramid_direct_transient`（隐式下切加有限差分扩散）、`pyramid_hash_tie_routing`（同高程按哈希定序，避免条纹）；
3. 稳态与分层侵蚀：`pyramid_erosion`、`pyramid_terrain_levels`；
4. 洼地处理：`pyramid_breach_only_repair`（只挖通、不填平）；
5. 岩性与冰川地貌（可选）：`pyramid_lithology`、`pyramid_glacial_relief`；
6. 径流降尺度：`pyramid_runoff_downscale`（Smith–Barstad 地形降水）。

名称带 `candidate` 的模块是默认关闭的试验选项。

### 一条命令生成山脉区域

`terrain_pipeline/mountain_region.py` 把上面各步按现行基底的配方串起来：只用世界种子，依次生成板块与造山带网络、P2 构造场（含两次均衡反馈）、大陆基底（低地初始面加 2–50 km 起伏，让低地河网汇成树枝状；现行为基底 b3）、60 步瞬态河流下切（带均衡回弹）、碎石搬运和只挖通的洼地修复，不读任何预存数据。下切默认按上游平均径流加权（湿润山地切得更快，`--no-flow-erosion` 回到 b3）。在仓库根目录运行：

```sh
python -m terrain_pipeline.mountain_region --out mountain-demo --size-km 600 --png
```

输出 `mountain-region.npz`（`bed_m` 高程、`land` 陆地、`lake_id` 湖泊，960 m 格距）、统计 `mountain-region.json`，加 `--png` 时另存晕渲图（用 matplotlib，已在 `requirements.txt` 里）。

换种子：

```sh
python -m terrain_pipeline.mountain_region --out seed-42 --seed 42 --png
```

默认种子 20260903 用登记好的窗口，落在一条主山带上。换 `--seed` 而不给原点时，程序先在 6,000 km 见方的规划核心上用 20 km 粗网格算一遍构造场（约 1 分钟），挑陆地至少 60%、山最高的窗口；`--auto-origin` 对默认种子也这样找。也可以用 `--origin-x-m`、`--origin-z-m` 自己指定窗口左下角，窗口里没有陆地时会直接报错。每个种子的规划核心里陆地占 25–50%。参考耗时（Windows，默认设置，2026-12-04 实测）：600 km 约 1.6–2 分钟，1000 km 约 4.5–5 分钟；内存峰值约 1 GB 以内。

窗口作为独立区域求解：四周和海作固定出口，没有窗外的汇水流入。和完整工程 2000 km 全区域的结果相比，山带和海岸线一致，窗口边缘附近有小差异。标定常数只适用于 960 m 格距。

## 规划层：气候、河网与湖泊（2026-12 更新）

12 km 格距的规划层在大范围（实测 10,000 km 见方）上先定出气候、流域和湖泊，再交给 960 m 区域层。采用单向流程：地形先定，气候只算一次。

- 气候：`planning_climate`、`world_climate`、`climate_latitude`（纬度气压带）、`atmosphere_moisture_sweep`（水汽输送的扫掠解法，整球求解从约 43 分钟降到约 80 秒）、`climate_evaporation`、`climate_snow_melt`；
- 洼地和湖泊：`planning_one_way` 是入口。在原始地表上按水量平衡判内流或外流（`planning_inland`、`pyramid_closed_basins`）；外流洼地的出口按流量和地貌年龄挖开；洼地按"来沙 × 时间"填积，计入沉积均衡，泥沙全程守恒（`planning_basin_sediment`）；剩下的水按深浅分成湖泊和湿地；残余小坑再处理（`planning_residual_pools`）；
- 共用的河流下切更新：`stream_power`，规划层和 960 m 层用同一份；
- 低地起伏：`world_lowland_roughness`，只依赖世界坐标的带限分形场（波长 24–500 km），可选；
- 产品读写与调度：`planning_product`、`planning_flow`、`planning_scheduler`、`planning_construction`。

当前结果对照地球数据：内流区约占陆地 18–19%（地球约 20%），Hack 指数 0.52–0.55（HydroRIVERS 南美、非洲 0.51），外流湖约占陆地 0.9%（无冰川历史的地球参照 0.3–1%）。低地的平行河道还偏多，填积面的形状正在改进。`plateau_*`、`pyramid_hillslope_coupling`、`pyramid_multiflow`、`pyramid_time_steady` 和名称带 `candidate` 的模块是默认关闭的试验选项。

## 许可证

本仓库以 [Apache License 2.0](LICENSE) 发布。第三方致谢与说明见 [NOTICE](NOTICE)。
