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

### 用 GPU 生成区域山脉和晕渲图

`mountain_region` 支持可选的 NVIDIA CUDA 12 后端。它加速地形生成中的高斯滤波和瞬态水流的下游节点选择，以及 PNG 写出前的坡度、光照和配色计算。板块网络、优先洪泛排序、顺序侵蚀及 PNG 的排版和编码由 CPU 处理。地形数组、坐标、湖泊标签和 PNG 的文件格式沿用 CPU 路径。

CPU 模式沿用 `requirements.txt`。需要 `--png` 时另外安装 Matplotlib。CUDA 模式需要兼容的 NVIDIA 驱动，以及可被 CuPy 找到的 CUDA 12 运行库、NVRTC 和头文件。安装步骤见 [Windows CUDA 组件](docs/mountain-gpu-benchmark.md#windows-的-cuda-组件)和 [CuPy 安装文档](https://docs.cupy.dev/en/v13.6.0/install.html)。

```sh
python -m pip install -r requirements.txt
python -m pip install matplotlib
# 仅在启用 CUDA 时安装
python -m pip install -r requirements-gpu.txt
python -m terrain_pipeline.mountain_region --out mountain-demo --size-km 600 --png --device cuda:0 --timings mountain-demo/device-timings.json
```

| `--device` | 行为 |
| --- | --- |
| `cpu` | 默认选项，直接使用 NumPy、SciPy 和 Numba，不加载 CuPy。 |
| `auto` | 单边至少 256 格时尝试第一张可见 CUDA 卡。更小的窗口直接用 CPU。这个阈值是启发式，实际收益取决于设备、地形及启动开销。 |
| `cuda` / `cuda:N` | 尝试第一张卡或指定可见设备编号，从 `0` 开始。可用于实测小窗口。 |

CuPy 缺失、设备不可用、显存不足或 CUDA 加载失败时，程序会在标准错误中打印原因，使用 CPU 完成受影响的计算。`--timings` 可选，记录最终设备、回退原因、初始化、编译或加载、传输、计算与 CuPy 分配器保留的显存。GPU 模式只覆盖 `mountain_region` 的上述环节。其它算法模块和 Terrain Diffusion 适配沿用各自的后端。

已在 Windows 11、Python 3.12 和 RTX 4070 Laptop GPU 上验证。下列命令使用同一套默认种子、原点和求解参数，分别记录端到端耗时、地形阶段、PNG 写出和内存，再比较高程、陆海与湖泊格点及 PNG 像素。

```sh
python -m unittest discover -s tests -v
python tools/benchmark_mountain.py --size-km 600 --device cpu --out bench/cpu-600
python tools/benchmark_mountain.py --size-km 600 --device cuda:0 --out bench/cuda-600
python tools/compare_mountain.py bench/cpu-600 bench/cuda-600
```

测试会跳过当前环境无法执行的 CUDA 用例。做性能比较前，检查 `device-timings.json` 的 `active_device` 和 `fallback_reason`。三个规模的实测、误差阈值和计时口径见 [山脉 GPU 基准报告](docs/mountain-gpu-benchmark.md)。

## 分块地形与跨块水文

以下命令生成一个有限沿海山地父区和两个 960 米地块，并验证接缝、跨块汇水、480 米局部细化、12 个月的径流与湖泊账目，以及入海口短时水沙事件。运行完成后可离线打开 `preview.html` 切换地形、河湖与降水，并逐点查询。

```sh
python -m pip install matplotlib
python -m terrain_pipeline.region_demo --out region-demo --require-coastal
python tools/benchmark_region_suite.py --out region-bench --query-product region-demo/region.npz
```

输出目录可使用一个新目录或已存在的空目录。将 `--device cuda:0` 加到生成或基准命令可测试已安装的 CUDA 后端。产物格式、兼容的扩散候选入口和实测范围见 [区域开发计划与验收](docs/region-development-plan.md)。

两个独立父区的验收可用下面的入口。它保存两个父区的原始地形、有限联合路由及跨区月流量交换，并对每个父区独立回放流量与湖泊账目。

```sh
python -m terrain_pipeline.region_parent_pair --out parent-pair
```

默认山脉地形带浅海和近岸地形过渡，历史海面可用 `--legacy-coast` 复现。预览只显示地块核心，原始高程仍包含缓冲。跨父区、海岸修复与真实扩散的复现说明见 [跨父区地形与水文](docs/cross-parent-water.md)。

## 许可证

本仓库以 [Apache License 2.0](LICENSE) 发布。第三方致谢与说明见 [NOTICE](NOTICE)。
