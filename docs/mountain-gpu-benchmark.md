# 区域山脉 GPU 基准

对照入口为 `python -m terrain_pipeline.mountain_region`。三个场景均使用 `world_seed=20260903`、原点 `(-599040, -6000000)` 米、960 米格距、两次均衡反馈、60 次瞬态积分、`--threads 2` 和 `--png`。窗口单边为 120、600 和约 1000 km，分别对应 125、625 和 1042 格。各窗口独立求解，面积及陆地占比会影响运行时间。

环境为 Windows 11、AMD Ryzen 9 7845HX、NVIDIA GeForce RTX 4070 Laptop GPU（8188 MiB，驱动 621.24）、Python 3.12.7、NumPy 1.26.4、SciPy 1.13.1、Numba 0.60.0、Matplotlib 3.10.0、CuPy 13.6.0，以及 CUDA 12.9 的运行库和 NVRTC。

选择 CuPy/CUDA 是因为实机驱动可运行 CUDA，现有 PyTorch 是 CPU 构建，区域生成的数据接口以 NumPy 数组为主。CuPy 能为少数热点按需传输数组，CPU 用户继续沿用现有依赖。

## 测量方法

- 在独立 Python 进程内顺序运行每个场景。`benchmark.json` 从导入项目模块开始计时，包含初始化、地形生成、NPZ/JSON 写出和 PNG 写出。Numba 与 NVRTC 有磁盘缓存，首次编译会改变耗时。表中为单次观测，适合判断这个环境下的量级。
- `device-timings.json` 分别记录 CUDA 初始化、显式内核加载、同步后的上传、计算与下载。接收节点的 CPU 边长预计算也单独记录。CuPy 自带的晕渲数组操作在第一次使用时还可能加载或编译内核，这部分计入晕渲计算。PNG 总时间包含 Matplotlib 导入、图像排版和编码。
- `peak_tree_rss_mib` 为采样到的进程树 RSS 最大值，`peak_rss_mib` 单列主进程。首轮目标采样间隔为 20 ms，第二轮改为 0.5 秒。GPU 内存为 CuPy 设备分配器保留的峰值估计，其范围包括缓存分配。CUDA 上下文等额外显存不计入。
- 原始 CPU 对照为 `c56c7e1`。`tools/benchmark_mountain.py --repo <原始检出目录> --size-km 600 --out bench/reference-600` 使用旧 CLI 运行它。添加 `--profile` 可另存 `profile.pstats`，有分析开销的运行用来定位热点。最终 CPU 与 CUDA 成对运行时使用相同的依赖和计时工具。

原始版本的首轮 CPU 记录如下。此轮采样主进程 RSS，之后的成对基准采样整棵进程树，且重新运行了 CPU 路径以匹配依赖配置和采样方式。

| 单边 | 端到端 | 地形生成 | PNG 写出 | 主进程峰值 RSS | 陆地占比 | 陆地高程 P95 / 最高点 |
| ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| 120 km | 24.44 s | 23.17 s | 0.93 s | 249 MiB | 15.77% | 4664.79 / 5726.45 m |
| 600 km | 64.71 s | 63.26 s | 1.13 s | 252 MiB | 91.03% | 4167.29 / 6036.83 m |
| 1000 km | 142.48 s | 140.92 s | 1.18 s | 464 MiB | 96.77% | 3729.23 / 5645.21 m |

## 路径和精度

600 km CPU 分析中，优先洪泛约 5.26 秒、下游节点选择约 3.57 秒、SciPy 高斯相关计算约 1.73 秒。基线完整 PNG 写出约 1.1 秒。GPU 处理互相独立的下游节点选择，保持网格、出口和哈希决胜规则。静态网格常驻设备，CPU 每步只传递洪泛高程和排序，再取回下游编号。依赖上游结果的洪泛、汇流累积和河道下切仍在 CPU 上执行。

高斯滤波沿用最近边界、4σ 半径和分轴计算，使用双精度累加并保持 CPU 各阶段的 `float32` 或 `float64` 输出类型。CUDA 关闭滤波的融合乘加，以维持 CPU 的累加语义。地形仍使用固定的 960 米格距、原有标定和单精度高程文件。晕渲沿用同一色表、对比拉伸与软光混合，地形分辨率和渲染画布尺寸沿用原设置。本测试评估的是 CPU 与 CUDA 的一致性，未用地面观测数据验证地貌精度提升。

`tools/compare_mountain.py` 的验收线为高程最大误差 ≤ 1 mm、RMSE ≤ 0.1 mm、陆海分类与湖泊标签逐格一致、8 位 PNG 单通道最大差值 ≤ 2 级且平均绝对差值 ≤ 0.02 级。种子和哈希方式不变，跨平台、驱动和依赖版本需重新比对。相同窗口的比较也应保持原点、格距、线程数和积分参数一致。

## 首轮成对实测

下表比较同一检出的 `cpu` 和 `cuda:0`。三次 CUDA 运行均无回退，每次均执行 80 次高斯滤波、61 次下游选择和 1 次 GPU 晕渲。加速比为 CPU 端到端耗时除以 CUDA 端到端耗时。

| 单边 | CPU 端到端 (s) | CUDA 端到端 (s) | 加速比 | 地形生成 CPU / CUDA (s) | PNG 写出 CPU / CUDA (s) | 进程树 RSS CPU / CUDA (MiB) | CuPy 分配器峰值 (MiB) |
| ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| 120 km | 21.98 | 22.83 | 0.96× | 19.15 / 18.25 | 1.83 / 1.43 | 201 / 406 | 3.3 |
| 600 km | 87.97 | 78.79 | 1.12× | 85.53 / 73.88 | 1.45 / 2.14 | 323 / 569 | 83.4 |
| 1000 km | 200.41 | 191.74 | 1.05× | 196.99 / 186.77 | 2.32 / 2.06 | 461 / 712 | 231.9 |

各阶段时间如下，单位为秒。三项 GPU 计算时间不含单列的传输。端到端还包括其余 CPU 工作、CPU 边长预计算和文件写出。模块导入与 CUDA 初始化分别计时。

| 单边 | 模块导入 CPU / CUDA | CUDA 初始化 | 显式内核加载 | CUDA 上传 / 下载 | 高斯计算 CPU / CUDA | 下游选择计算 CPU / CUDA | 晕渲计算 CPU / CUDA |
| ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| 120 km | 0.440 / 0.333 | 2.344 | 0.097 | 0.218 / 0.013 | 0.283 / 0.021 | 0.105 / 0.015 | 0.004 / 0.089 |
| 600 km | 0.362 / 0.270 | 1.965 | 0.079 | 0.188 / 0.110 | 3.802 / 0.394 | 3.654 / 0.038 | 0.065 / 0.284 |
| 1000 km | 0.324 / 0.304 | 1.887 | 0.093 | 0.447 / 0.428 | 9.530 / 0.707 | 14.078 / 0.129 | 0.256 / 0.126 |

120 km 的加速环节节省的时间不足以抵消 CUDA 初始化。600 和 1000 km 分别减少约 9.19 和 8.67 秒端到端时间，收益主要来自地形生成。600 km 的晕渲计算和整体 PNG 阶段比 CPU 慢，1000 km 的两项时间均更短。跨场景 P1/P2 的 CPU 耗时也会波动，表内端到端加速比采用实测总时间。

三组 CPU 与 CUDA 均得到 0 m 高程最大误差、0 m RMSE 和 0 m P99 误差，陆海、湖泊标签与 PNG 像素的不同数量均为 0。改造后的 CPU 输出也与原始 CPU 对照逐格、逐像素一致。计时字段会随运行变化。

CUDA 环境的 8 项单元测试均通过。未安装 CuPy 的环境通过 3 项 CPU 测试，并跳过 CUDA 测试类。用 `CUDA_VISIBLE_DEVICES=-1` 隐藏设备后，`--device cuda:0` 打印设备不可用的原因，120 km 全流程以 CPU 完成，输出与 CPU 对照逐格、逐像素一致。

## 第二轮优化

首轮 1000 km 的瞬态积分从 54.10 秒降至 30.90 秒，但 CUDA 那次运行在积分前多用了 14.97 秒，且 CUDA 初始化本身耗时 1.89 秒。全流程的实际收益也受板块与山脉生成、CPU 路由、地形求解和文件写出影响。单次观测的 CPU 阶段时间会波动。

用首轮 CUDA 源码复跑 1000 km 剖析，测到构建 Delaunay 网格 4 次合计 26.68 秒，稳态常规路由调用 33 次合计 16.72 秒，瞬态哈希洪泛调用 61 次合计 16.79 秒。剖析还显示高频 Windows 进程树采样在枚举进程上的累计开销较大。第二轮把 RSS 采样降为每 0.5 秒一次，报告独立采用相同采样方式的旧版与新版比较。剖析运行用来定位热点。

- P1 只生成后续分配抬升所需的山带包络和等级，并把同一套板块网络传给 P2。
- P2 的四次求解共用同一张只读 Delaunay 网格，出口和每轮的地形状态继续独立求解。
- 稳态常规路由复用仓库现有的数组优先队列，保留水位、节点编号和下游决胜规则。1000 km 原高程上的单函数测试，3 次热身后调用的均值从 0.568 秒降至 0.406 秒。填洼高程、访问顺序、排序和下游编号完全一致。
- 瞬态 CPU 路由每个窗口计算一次边长，复用到各个时间步。CUDA 路径仍在设备上执行下游选择。

1000 km 使用相同依赖、参数和 0.5 秒采样方式复测。两次 CUDA 均在 RTX 4070 Laptop GPU 上完成，无回退。各列时间单位为秒，地形生成包含列出的地形子阶段。

| 版本 / 设备 | 端到端 | 地形生成 | P1 | P2 和基底 | 瞬态积分 | CUDA 初始化 | PNG 写出 |
| --- | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| 首轮 / CUDA | 133.55 | 129.49 | 29.02 | 71.27 | 23.03 | 2.00 | 1.32 |
| 第二轮 / CPU | 108.27 | 106.16 | 14.07 | 45.48 | 40.33 | 0 | 1.32 |
| 第二轮 / CUDA | 94.54 | 91.50 | 13.51 | 49.05 | 23.94 | 1.23 | 1.18 |

新版 CUDA 比首轮同口径复跑少 39.01 秒，耗时降低 29.2%。新版 CUDA 比新版 CPU 少 13.73 秒，耗时降低 12.7%。最大收益位于积分前，CUDA 瞬态积分仍约 24 秒。两次 CUDA 的分配器峰值均为 231.9 MiB。采样到的进程树 RSS 为首轮 CUDA 977 MiB、第二轮 CPU 450 MiB、第二轮 CUDA 805 MiB。

两版 CUDA 和新版 CPU 的高程最大误差与 RMSE 都为 0 米，陆海掩膜、湖泊标签和 PNG RGB 像素逐项一致。包含等水位、等坡度和无出口分量回归的 10 项单元测试全部通过。第二轮端到端性能数据限于一个 1000 km 场景。

## Windows 的 CUDA 组件

已配置 CUDA 12 Toolkit 时，用 CuPy 安装文档中的 `CUDA_PATH` 指向对应目录。实测机器使用以下组件，装入 Python 环境即可提供运行库、头文件和 NVRTC。PowerShell 中的环境变量只作用于当前会话。[CuPy CUDA 安装说明](https://docs.cupy.dev/en/v13.6.0/install.html#working-with-custom-cuda-installation)

```powershell
python -m pip install -r requirements-gpu.txt 'nvidia-cuda-runtime-cu12==12.9.*' 'nvidia-cuda-nvrtc-cu12==12.9.*'
$nvrtc = python -c "from importlib.metadata import distribution; print(distribution('nvidia-cuda-nvrtc-cu12').locate_file('nvidia/cuda_nvrtc'))"
$runtime = python -c "from importlib.metadata import distribution; print(distribution('nvidia-cuda-runtime-cu12').locate_file('nvidia/cuda_runtime'))"
$env:CUDA_PATH = $nvrtc
$env:PATH = "$nvrtc\bin;$runtime\bin;$env:PATH"
python -m unittest discover -s tests -v
```

此实现的实机覆盖为一台 Windows 11 笔记本上的 CUDA 设备 0。Linux、其它 NVIDIA 型号和多设备选择尚未实测。AMD、Intel 和 Apple GPU 使用 CPU 路径。Terrain Diffusion 学习式推理和无限世界整条管线不在本次基准内。

## 变更文件

- [mountain_gpu.py](../terrain_pipeline/mountain_gpu.py) 实现 CUDA 运算、设备选择、回退和计时。
- [mountain_region.py](../terrain_pipeline/mountain_region.py) 接入运行参数与晕渲路径。[pyramid_p2_broad_orogen.py](../terrain_pipeline/pyramid_p2_broad_orogen.py)、[pyramid_direct_transient.py](../terrain_pipeline/pyramid_direct_transient.py) 和 [pyramid_hash_tie_routing.py](../terrain_pipeline/pyramid_hash_tie_routing.py) 接入生成热点。
- [mountain_ridges.py](../terrain_pipeline/mountain_ridges.py) 和 [regional_orogen_relief.py](../terrain_pipeline/regional_orogen_relief.py) 提供只生成所需栅格的入口。[pyramid_erosion.py](../terrain_pipeline/pyramid_erosion.py) 支持复用网格，[drainage.py](../terrain_pipeline/drainage.py) 复用数组优先队列。
- [test_mountain_gpu.py](../tests/test_mountain_gpu.py)、[benchmark_mountain.py](../tools/benchmark_mountain.py) 和 [compare_mountain.py](../tools/compare_mountain.py) 提供一致性测试、基准和输出比较。
- [requirements-gpu.txt](../requirements-gpu.txt) 提供可选依赖，[README.md](../README.md) 记录使用方法，本报告保存实测参数、耗时与误差。
