# D1 现状与未解决的问题

## 当前入口

D1 已有[分块拟合得到的起点](research/d1/d1-start-values.json)，还没有完成全阶段标定、写回、冻结和留出评估。D1.5 的移动端工作另见[路线图](d1.5-to-d2-roadmap.md)。下方的问题清单保留 2026-12-07 的历史测量，数值不能代表当前起点。

用训练数据预览起点或检查点，不改动数据文件。先做一次单曲线检查，再去掉两个筛选选项跑完整的训练报告。

```bash
uv run atlas validate kodak/tri-x-400 --start docs/research/d1/d1-start-values.json \
  --pair d-76 --only char-35mm-d76-08min -o out/preview
```

- 预览只把文件内的参数叠加到当前数据上，报告记录参数值的哈希。它不能与 `--run-id`、`--held-out`、`--after-unblinding` 合用。选择标定记录（默认最新）时，报告会先核对当前数据中的实际值，包括折入吸收系数的 `s_abs` 和由长厚比计算的直径。
- 密度误差从参考曲线左端密度加 0.10 处起算，包含交点和后续全部数字化点。光谱形状按 5 nm 间隔在参考跨度内的 420–650 nm 计分。颗粒度用抽样值，另列标准误差和期望值。MTF 用参考档周期条带（调制度 0.4），并报告 30 c/mm 以内与标定档小信号的最大差。完整报告因此会较慢。拟合网格和权重保持原样。
- 内部检查与计分项共用条带，按条件取所需显影时刻的并集。内部检查不计入状态。解盲后复算保留标定记录中的第一次结果，请给每次报告单独的输出目录。

## 训练复核

先看[训练残差总表与复现步骤](research/d1/training-residuals.md)。按 [11 个 pH 锚点](research/d1/stage-a.md)单独更新阶段 A 后，D-76 的密度和反差偏差明显增大，Tri-X 在 1/10,000 s 也达不到 0.80 的净密度。保留起点和阶段 A 两组参数供比较，联合检查显影动力学与胶片响应后再考虑写回。

- [Tri-X 两画幅的密度差](research/d1/trix-formats.md)和 [T-Max 片基与曲线形状](research/d1/tmax-density.md)
- [完整数值档位比较](d1.5-reference.md#full-profiles-at-the-saved-starts)和 [T-Max 颗粒度与密度](research/d1/tmax-granularity.md)
- [D-76 反差与搅动](research/d1/d76-contrast.md)、[MTF 尾段](research/d1/mtf.md)和[短曝光倒易律](research/d1/reciprocity.md)

## 在另一台机器上继续

```bash
uv sync
```

```bash
uv run pytest
```

```bash
uv run atlas check-data
```

- 默认测试约 10 分钟。慢测试默认跳过，按节点名单独跑，不要整套 `-m slow`：其中 24 MP 曝光的内存测试要 8 GB。
- 出验证报告要先装绘图依赖：`uv sync --group report`。
- 单条感光条带（约 20 级、一个显影时间、标定档）在 M4 Pro 上约 1.8–3.6 s，首次调用含建潜影查找表的时间。一条 Tri-X D-76 条带的 13 列雅可比约 24 s。
- 手调参数看曲线的做法见 `docs/research/d1/first-response-diagnosis.md` 第 5、7 节：用 `calibrate.parameters.LibraryOverlay` 覆盖参数，再调 `validate.sensitometer.sensitometric_strip`，不改任何文件。
- 标定入口是 `atlas calibrate`（可用 `--stages`、`--starts`、`--explore-iterations`、`--refine-iterations`、`--workers` 缩减），验证报告是 `atlas validate <胶片>`。

## 2026-12-07 的历史问题清单

### 1 曝光宽度不够（模型结构问题，标定解决不了）

把感光度和最大密度手调到位之后，模拟曲线中段斜率约 1.2，Kodak 的 Tri-X D-76 8 分钟曲线约 0.6；从趾部到饱和约 2 个 log H，Kodak 约 3.3 个。把粒径分布放到允许的最宽（σ_d = 0.7）也只到约 2.5 个，且最大密度掉到 1.45。

原因：同一粒径档内的颗粒感光度几乎相同，曝光宽度只来自粒径分档，而含银量集中在最大的三档。可能缺的机制（都没验证）：

- 同一粒径内颗粒之间的量子感光度离散；
- 乳剂由快慢组分混合或双层涂布；
- 潜影簇大小在 5 个原子处封顶（`cluster_cap`），高曝光下诱导期不再缩短。

相关代码：`src/darkroom_atlas/latent/chain.py`、`latent/table.py`、`emulsion/classes.py`；规格 §2.2、§2.0.2。只核查了 Tri-X 配 D-76 的 8 分钟一条曲线，T-Max 100 没看。

### 2 动力学常数的起始值和取值范围定错了

`data/chemistry/kinetics.yaml` 里所有显影剂用同一组占位值（`K_ads` 100、`lambda0` 0.01、`k_reg` 100），只是各自范围的中点。方程用的是电离的活性形态浓度；D-76 的 pH 下米吐尔只有 1.3 % 是活性的，对苯二酚约万分之一，所以表面覆盖率和再生都接近零。

- 让曲线像样所需的值：米吐尔 `K_ads` 约 1e4（上界）、`lambda0` 0.05–1、对苯二酚 `k_reg` 1e4（上界）、米吐尔 `k_des` 1e-3（下界）、`K_Br` 10–20（下界附近）。多个值顶在边界上，说明范围本身要改。
- 对苯二酚的 `K_ads` 上界 1e4 太小：要达到规格 §2.4.3 引用的覆盖率约 0.4，需要约 2e5。
- 不开对苯二酚再生时，最大密度被曝光区米吐尔耗尽卡在约 1.5，加涂银量也没用。
- 建议：起始值和范围按无量纲目标来定（覆盖率约 0.4、米吐尔诱导期约 8 s、再生比例接近 1），在参考条件下反推各常数，而不是给所有显影剂同一个数。

### 3 活度修正还是零，明胶内 pH 偏低

模型算出的 D-76 pH 是 8.14，文献实测 8.5。活性显影剂浓度因此低 2–5 倍。标定的第一阶段（pH 锚点）应当先做，再动动力学常数。

### 4 显影引擎的固定步长精度不达标

固定步长对自适应参考解的误差：标定档 2.7e-3 至 4.1e-3（规格上限 1e-3），图像档 6.3e-3 至 8.1e-3（上限 2e-3），显影银量差 0.026 g/m²（上限 0.007，折合密度约 0.015–0.02）。误差对最大步长是一阶的，产生在每次搅动停止后的头几步和静置阶段。最大步长减半加在搅动停止处重启步长，误差降到 1.4e-3，步数从 314 增到 554。把溶胀和槽液边界在步内线性化的做法在实际步长下更差，已撤回。

相关代码：`develop/schedule.py`、`develop/ensemble.py`、`develop/rosenbrock.py`；对应测试在 `tests/develop/test_ensemble_convergence.py`，标为预期失败并写明实测值。

### 5 慢

- 显影的化学网格固定 24 µm，且每个规范块按整块尺寸填充后计算，所以再小的画幅也要算满一整块：2 mm 见方的 Tri-X 配 D-76 实测 984 s。
- 24 MP 一帧估算约 21 分钟（D-76 小罐 7.5 分钟），未实测。
- 完整标定按规格估算 2–2.5 天（10 个进程）；实测单条带比规格假设慢 2–3 倍，这个估算偏乐观。

### 6 端到端出图：能跑通，但结果没有意义，内存预算没守住

2026-12-07 实测（M4 Pro，`--workers 2 --memory-gb 3`，输入 `tests/assets/sample.png`，64×96 像素）：

| 运行 | 墙上时间 | 显影步数 | 说明 |
|------|----------|----------|------|
| 夹具胶片与夹具流程（显影 60 s），默认 36 mm 画幅 | 1630–2308 s（三次） | 27 | 约 24 个规范块；同种子重跑、`--tile 64` 三次输出逐位相同 |
| Tri-X 400 配 D-76 原液小罐 6.75 分钟，`--long-edge-mm 2` | 984 s | 193 | 一个规范块，单进程 |

- **图像几乎没有显影。** 起始参数下输出的 16 位值在 6349–7217 之间，夹具那次看不到颗粒和邻接效应。规格 D1d 完成标准里的"有颗粒、有邻接效应"要等问题 1–2 解决后才谈得上。
- **内存预算没守住。** 每个显影工作进程的物理内存峰值约 2.5 GB，两个进程合计超过 `--memory-gb 3`；最大常驻集 5.7–6.6 GB（含可回收页）。另有约一半的墙上时间是系统时间，指向大量的内存分配与释放。相关代码：`blocks.py` 的 `workers_for_budget`、`develop/step.py`。
- **显影的诊断量没进运行记录。** 预计算的迭代次数、收敛量、步数都在 `state.meta["develop"]` 里，`.run.json` 没有记。
- 这次核查中发现并已修复一个缺陷：场景里有纯黑区域时，曝光场的 FFT 舍入会留下约 −1e-15 的负值，显影步骤拒绝负曝光，整帧报错（提交 2032a29）。

### 7 没有标定、没有验证

- 留出组合（T-Max 100 配 XTOL、HC-110、T-MAX 显影液）从未评估。留出评估只能在标定记录冻结后跑一次，`atlas validate --held-out` 会检查；训练代码读留出数据会抛 `LeakageError`。不要绕过。
- 达标阈值（规格 §8.3）是暂定值，要在看到第一份训练报告之后、冻结之前由项目所有者确认。
- MTF"尾段"的分界：规格正文写 Tri-X 约 10 c/mm、T-Max 约 19 c/mm，按规则在数字化曲线上算出来是约 24 和约 50 c/mm，代码按规则走。属于预注册内容，冻结前要定。
- 显微镜模式与统计模式的颗粒度对比只在替换的动力学常数下通过，按规格条件的那个测试保持跳过，等标定后再开。

### 8 规格与代码有漂移

实现过程中各任务报告了 332 条规格含糊或有误之处，以及各自的处理方式，没有回写进规格。全部收在 `docs/superpowers/specs/2026-11-21-d1-bw-chain-model-implementation-notes.json`（字段：任务、章节、问题、实际做法）。代码与规格不一致时，以代码和这份清单为准。

### 9 预期失败的测试

`tests/develop/test_ensemble_convergence.py`（3 处，问题 4）、`tests/develop/test_prepass.py`、`tests/grain/test_overlap.py`、`tests/latent/test_chain.py`、`tests/micro/test_cross_mode.py`、`tests/micro/test_develop.py`、`tests/optics/test_psf.py`、`tests/validate/test_metrics_sim.py` 各 1 处。每处的 `reason` 里写了实测数字。它们都是严格模式：一旦通过会报错，提醒去掉标记。

规格点名但仓库里不存在的测试有 9 个：`test_image_profile_uniform_patch`、`test_image_profile_edge`、`test_image_profile_mtf`、`test_resolution_independence`、`test_agitation_limits`、`test_moving_reaction_front`、`test_reaction_diffusion_effectiveness`、`test_surface_ph_drop_matches_buffer`、`test_strip_smooth_in_transport`。另有 `test_benchmark_image_path`（24 MP 外推）没有写。

### 10 小项

- 命令行还不能临时改配方。代码里有 `chemistry.solution.working_solution(..., overrides=...)`，没接到 `atlas run` 上；现在改配方要编辑 `data/developers/*.yaml` 或用 `--data` 指向另一套数据。
- 米吐尔与对苯二酚的活化能在规格里没有取值范围，只有正态先验。
- 胶片文件只能引用一条光谱敏感度曲线（现在引用 D = 0.3 那条）。
- Rodinal 的对氨基酚动力学取的是米吐尔的值（假设）；HC-110 2019 版和公开配方 D-76 没有参考数据，只能是预测。
- 35 级标定条带的计时测试在机器繁忙时测到 3.67 s，超过 2 s 的上限，需在空闲时重测。

## 建议的顺序

1. 改动力学常数的起始值和范围（问题 2），做 pH 锚点那一阶段（问题 3）。
2. 给颗粒群体加感光度离散的机制（问题 1），先只对 Tri-X 配 D-76 的四条特性曲线手调或小规模拟合，看反差和宽容度能否同时对上。
3. 能对上之后再处理引擎精度（问题 4），然后跑完整标定、出训练报告、确认阈值、冻结、做一次留出评估。

## 依据在哪

| 内容 | 文件 |
|------|------|
| 模型规格（方程、参数、标定方案、阈值） | `docs/superpowers/specs/2026-11-21-d1-bw-chain-model.md` |
| 规格在审阅后的改动 | 同目录 `...-changes.json` |
| 实现中报告的规格问题 | 同目录 `...-implementation-notes.json` |
| 几乎不显影的诊断与手调对照 | `docs/research/d1/first-response-diagnosis.md` |
| 已实现部分的方程与已知的不物理之处 | `docs/physics.md` |
| 文献与手册调研 | `docs/research/d1/` |
| 参考数据与提取工具 | `data/reference/`、`tools/digitize/` |
