# Terragenesis 核心算法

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

`terrain_pipeline/mountain_region.py` 把上面各步按现行基底的配方串起来：只用世界种子，依次生成板块与造山带网络、P2 构造场（含两次均衡反馈）、大陆基底（默认在远离山地的低地初始面上加 2–50 km 起伏，即基底 b2，让低地河网汇成树枝状；`--no-lowland-roughness` 回到原基底 b）、60 步瞬态河流下切（带均衡回弹）、碎石搬运和只挖通的洼地修复，不读任何预存数据。在仓库根目录运行：

```sh
python -m terrain_pipeline.mountain_region --out mountain-demo --size-km 600 --png
```

输出 `mountain-region.npz`（`bed_m` 高程、`land` 陆地、`lake_id` 湖泊，960 m 格距）、统计 `mountain-region.json`，加 `--png` 时另存晕渲图（需要 matplotlib）。默认种子和原点落在一条主山带上；换 `--seed` 或 `--origin-x-m`、`--origin-z-m` 可以看别处。参考耗时（Windows，2 线程）：600 km 约 2.3 分钟、进程树内存峰值约 0.6 GB；1000 km 约 5 分钟、约 0.7 GB。

窗口作为独立区域求解：四周和海作固定出口，没有窗外的汇水流入。和完整工程 2000 km 全区域的结果相比，山带和海岸线一致，窗口边缘附近有小差异。标定常数只适用于 960 m 格距。

## 许可证

本仓库以 [Apache License 2.0](LICENSE) 发布。第三方致谢与说明见 [NOTICE](NOTICE)。
