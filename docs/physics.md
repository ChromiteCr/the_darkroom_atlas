# 物理模型与约定

这份文档记录模型用到的约定和方程，以及每一处不物理的地方。方程必须与代码一致；改代码时同步改这里。

第 1 节和第 3 节是 D0 的约定与物理；第 4 节记录 D1 的模块（颗粒分档、光传输与曝光、潜影、药液化学、内存设计、显影引擎、银像、停显定影水洗、颗粒、读出、感光仪与指标、标定与验证）；第 5 节是已知的不物理之处与现状。

## 1 约定

### 1.1 单位

| 量 | 单位 | 说明 |
|----|------|------|
| 波长 | nm | |
| 胶片面上的长度 | µm（代码里写 `um`） | 扩散长度、光晕半径、颗粒大小都用它 |
| 曝光量 | 每 µm² 每波段的光子数 | |
| 光通量 | 每 µm² 每秒每波段的光子数 | `Light.photon_flux` |
| 密度 | 以 10 为底的光学密度 | `D = -log10(T)` |
| 时间 | s | |
| 温度 | °C 或 K（代码里写 `C`、`K`） | |

单位字符串只用 ASCII：`um` `nm` `mm` `s` `min` `C` `K` `mL` `L` `g/L` `g/mol` `g/m2` `1`。

像素间距由画幅和像素数决定：

```
pixel_pitch_um = long_edge_mm * 1000 / max(H, W)
```

所有物理尺度都以 µm 表达，所以同一画面换一个像素数来算，物理结果不变，只是采样密度不同。

用到的常数（`units.py`）：普朗克常数 `h = 6.62607015e-34 J s`，光速 `c = 299792458 m/s`，阿伏伽德罗常数，气体常数，玻尔兹曼常数，以及最大光视效能 `K_m = 683 lm/W`。

### 1.2 光谱网格与"按波段积分"

默认网格是 380–780 nm、步长 5 nm，共 81 个波段，波段中心在 380、385、…、780 nm。

光谱量按"波段内已积分"存放：数组里的每个数是这个波段里的总量，不是每纳米的密度。因此对波长积分就是对最后一维求和，不需要再乘步长。从每纳米的表格数据（例如标准光源）转过来时，先重采样到波段中心，再乘以步长。

无量纲的光谱量（透射率、反射率、光谱敏感度、色匹配函数）在波段中心取值，不乘步长。

标准光源归一化为"理想白的亮度等于 1"：

```
sum_b( S_b * ybar_b ) = 1
```

其中 `S_b` 是光源在波段 `b` 的相对能量，`ybar_b` 是 CIE 1931 色匹配函数的 y 分量。

### 1.3 数组轴顺序

固定为 `(H, W, ..., band)`：前两维是画面的行和列，波段永远是最后一维。内部一律 `float64`。

### 1.4 状态与字段命名

乳剂的状态是 `EmulsionState`，其中的场用 `"<层 id>/<名字>"` 命名，例如 `y/exposure`。不属于任何一层的场用保留前缀 `frame/`。

状态不可变：每个操作返回新的状态，数组设为只读。状态里带着处理历史（每一步一条记录）。

### 1.5 随机数与可复现性

所有随机数都从 `rng.py` 取。一个随机数只由（种子、流名、像素的绝对行列坐标、尾部下标）决定，与画面怎样分块、各块以什么顺序计算无关。

实现：每个绝对行 `r` 有自己的 PCG64 发生器，种子为 `SeedSequence([seed, stream_key(seed, stream), r])`，其中 `stream_key` 是 `blake2b("{seed}:{stream}")` 的 8 字节摘要。只取发生器的原始 64 位输出，换算为 `[0, 1)` 上的均匀数：

```
u = (raw >> 11) * 2**-53
```

不使用 NumPy 的分布函数，所以数值不随 NumPy 版本变化。

横向比较不同胶片或显影液时，各组合用同一个种子，差异只来自物理。

每次运行写一份运行记录（`.run.json`），含输入与输出文件的哈希、所用数据文件的哈希、版本、种子、曝光参数和运行环境。数据文件包括材料、流程、药液、物种表，以及材料引用的每一个光谱曲线文件（`curve_files`，不论该材料的模型是否读取它）。

其中的 `recipe_hash` 由决定结果的内容算出。它不含创建时间 `created_utc`、运行环境 `environment`、git 提交 `git_commit`、分块大小 `tile_px`、进程数 `workers`（两者都不改变结果）、运行诊断 `diagnostics`（记的是这次运行怎么跑的：显影的步数、块数、预计算的遍数与收敛量、单块内存估计，不是要求了什么），也不含输入和输出文件的路径 `input.path`、`output.path`（两者的哈希保留）。数据文件的路径按相对数据库根目录的形式记录，并计入哈希：同一份数据放在两个检出目录里得到相同的 `recipe_hash`，但在库内移动或改名一个数据文件会改变它。两次运行的 `recipe_hash` 相同就应当得到相同的图像。

### 1.6 分块

大图可以分块计算。每个处理步骤的实现要声明它的横向作用范围 `interaction_range_um`，有三种取值：

| 取值 | 含义 | 分块方式 |
|------|------|----------|
| `0.0` | 逐点运算，像素之间互不影响 | 块之间不需要重叠 |
| 正数 | 影响范围有限（例如扩散、散射） | 块向外扩 `ceil(interaction_range_um / pixel_pitch_um)` 个像素，算完只取中间 |
| `None` | 全画面耦合（例如有限体积的药液槽） | 管线不分块，整幅交给该步骤，由它自己决定怎么算 |

要求：分块与不分块的结果逐位相同。

## 2 链路总览

| 环节 | 内容 | 状态 |
|------|------|------|
| 0 场景 → 光谱曝光 | RGB 还原为光谱；虚拟相机按胶片感光度测光 | D0 已实现 |
| 1 乳剂内的光传输 | 逐层光谱吸收、散射（点扩散函数）、片基内反射造成的光晕 | D1 已实现（第 4.2 节） |
| 2 潜影形成 | 颗粒按尺寸分档；光子吸收服从泊松分布；成核-生长模型，倒易律失效由此产生 | D1 已实现分档与潜影链（第 4.1、4.3 节），已接入显影 |
| 3 显影 | 由配方得到的反应-扩散：显影剂离子化、溴化物抑制、温度、pH 场、超加和性、搅动与药液耗尽 | D1 已实现（第 4.4、4.6 节）；参数是标定前的起始值，未标定 |
| 4 成像 | 黑白：银量 × 遮盖力 → 密度。彩色：成色、层间效应、色罩、反转 | 黑白 D1 已实现（第 4.7 节），彩色计划于 D2 |
| 5 停显、定影、漂白、水洗 | 一阶模型，作为真实步骤改变状态 | 停显、定影、水洗、干燥 D1 已实现（第 4.8 节），常数无参考数据；漂白计划于 D2 |
| 6 颗粒 | 全幅用泊松计数抽样；小块区域逐颗粒模拟（显微镜模式） | D1 已实现（第 4.9 节） |
| 7 出口 | 密度计、标准扫描、标准印相 | 密度计与标准扫描 D1 已实现（第 4.10 节），标准印相计划于 D3 |
| 验证 | 虚拟感光仪、指标、标定、验证报告 | 工具 D1 已实现（第 4.11、4.12 节）；尚未标定，没有任何组合被验证（第 5 节） |

D0 的管线已经按这条链路的形状搭好：`expose`、`process`、`readout` 三个操作，加上"材料的 `model` 字段选择物理模型"的注册表。D0 只注册了一个模型，即第 3.4 节的理想材料；D1 另注册了曝光模型 `bw-mechanistic`（第 4.2 节）。

底片读出的光谱透射率可以乘到一束光上（`Light.filtered`），再对下一种材料曝光。暗房印相因此复用同一套引擎。

## 3 D0 已实现的物理

### 3.1 RGB 还原为光谱

输入图像先变成线性 sRGB，再用 Mallett & Yuksel 2019 的三条基光谱还原为反射率：

```
R_b = r * B_b,red + g * B_b,green + b * B_b,blue
```

三条基光谱非负，在每个波段上相加等于 1，所以 `(1, 1, 1)` 给出处处为 1 的平直反射率。这样还原出的光谱在 D65 光源和 CIE 1931 观察者下的颜色等于原来的 sRGB 值，只差一处白点。

D0 测得的往返最大误差约为 `2.7e-4`，全部来自白点的差异：sRGB 标准把 D65 白点写成四舍五入的 xy = (0.3127, 0.3290)，读出矩阵按它算出；而网格上的 D65（CIE 表格光谱与色匹配函数按 5 nm 波段求和）白点是 xy = (0.312721, 0.329031)。所以理想白读回为 (1.000043, 1.000015, 0.999727)。改用网格自身的白点算矩阵，往返误差降到约 `3.5e-8`（见测试 `test_roundtrip_error_is_the_srgb_white_point`）。D0 保留标准矩阵。重采样不引入误差：默认网格的每个波段中心都是表格数据（色匹配函数、标准光源、基光谱）本身的取样点，重采样只是取值，不做插值。

实现上有一处调整：表格里的基光谱在各波段相加只精确到约 `1e-5`，代码把每个波段除以三者之和，使白色严格等于 1。

局限见第 5 节。

### 3.2 光度量到光子数

一个光子的能量：

```
E_b = h * c / lambda_b
```

场景的相对能量是反射率乘光源：`e_b = R_b * S_b`。由于光源已经归一化，理想白的 `sum_b(e_b * ybar_b) = 1`。

设比例系数 `k`（单位 J/µm²，对应相对能量为 1）。某个像素在胶片面上的光度曝光量是

```
H = K_m * 1e12 * k * sum_b( e_b * ybar_b )      [lux s]
```

`K_m = 683 lm/W`；`1e12` 是把每 µm² 换成每 m²。

曝光时间 `t` 内到达的光子通量（每 µm² 每秒每波段）：

```
Phi_b = k * e_b / ( E_b * t )
```

曝光量（光子数）是 `N_b = Phi_b * t`，与 `t` 无关：改曝光时间只改通量，不改曝光量。倒易律失效是胶片对通量的响应，从 D1 的潜影模型开始才会出现。

### 3.3 测光

虚拟相机决定 `k`，与原数码照片的拍摄参数无关。

平均测光（默认）：让全画面 `H` 的平均值等于

```
H_mean = (10 / S) * 2**ev      [lux s]
```

`S` 是胶片的感光度，`ev` 是曝光补偿。`H = 10 / S` 是设计文档从 ISO 2721 取的平均胶片面曝光量关系。这个常数决定了模拟出来的感光度是否对得上标称值，D1 标定感光度时要对照标准原文再核一次。

全黑画面（平均相对亮度低于 `1e-9`）无法测光，按 18% 灰处理。

固定曝光：直接指定理想白得到的曝光量 `H_white`，此时 `k = H_white / K_m * 1e-12`，感光度和曝光补偿不起作用。虚拟感光仪用这种方式。

### 3.4 理想材料

理想材料不是物理模型。它有三个感光层 `x`、`y`、`z`，光谱敏感度分别是 CIE 1931 的三条色匹配函数。

曝光：每层记录它收到的、按敏感度加权的能量

```
exposure_layer = sum_b( N_b * E_b * s_layer,b )      [J/um^2]
```

冲洗（`identity` 步骤）：`signal = exposure`，逐点。

读出（`ideal_colorimetric`）：

```
XYZ = signal / k
RGB_linear = M * XYZ
```

`M` 是 XYZ 到线性 sRGB 的矩阵，由 IEC 61966-2-1 的基色和 D65 白点算出（没有用通常印出来的四位小数版本，那一对矩阵互逆只精确到 `4e-5`；白点用的是标准里四舍五入的值，见 3.1 节）。

为什么这样能还原：场景光带着 `N_b * E_b = k * e_b`，所以三层的信号正好是 `k` 乘以场景在该光源下的 XYZ，与感光度、曝光补偿、曝光时间都无关。除以 `k` 就得到 XYZ，理想白的 `Y = 1`。

它检验了什么：光谱还原、光源归一化、色匹配函数、曝光对波段求和、读出矩阵。这些环节只要有一处不一致，图像就不会原样返回。

它不检验什么：绝对光度量。`k` 在相机里乘上、在读出时除掉；光子能量在相机里除掉、在理想模型里乘回。所以 `K_m`、µm² 与 m² 的换算、测光常数 `10 / S`、曝光时间，以及相机和模型共用的任何逐波段因子（例如写错的光子能量），在往返中都会整体抵消，图像照样原样返回（见测试 `test_roundtrip_is_blind_to_absolute_photometry`）。这些量由单元测试单独锚定：

- 光子能量：`test_photon_energy_555nm`，以及逐波段对照 `h * c / lambda` 的 `test_photon_energy_across_the_grid`；
- 光度换算：`test_luminous_exposure_anchor`（555 nm 处每 µm² 4090.7 个光子对应 1 lux s）；
- 测光：`test_average_metering_hits_iso` 和 `test_fixed_white_exposure`；
- 理想材料的 y 层与光度曝光量一致：`test_y_exposure_matches_luminous`。

它也不检验任何胶片物理。

## 4 D1 已实现的物理

这一节写 D1 的全部模块：颗粒分档、光传输与曝光、潜影、药液化学、内存设计（4.1 至 4.5），以及显影引擎、银像、停显定影水洗、颗粒、读出、感光仪与指标、标定与验证（4.6 至 4.12）。代码是实现了什么的依据；与规格不一致处写在文中，并汇总在第 5 节。

参数的来源类别沿用 D0 的四类：`datasheet`、`literature`、`fitted`、`assumed`。有两点要先说明，免得读错：

- **标定还没有做。** 表里标为 `fitted` 的参数，目前只是有先验区间、等着被拟合的量：本文写作时，`data/films/kodak/` 里的 `bw-mechanistic` 胶片文件对这些参数只给了 `assumed` 的起始值，没有一个值被标为 `fitted`；测试用的胶片在 `tests/fixtures/library/` 里。所以下面各节的数值结果检验的是实现与方程是否一致，不是对任何一款真实胶片的预测。
- **测试里的 pH 锚点是实现的回归，不是验证。** 它们来自设计期的手算（规格 §12），用来确认代码算的是文档写的方程。

### 4.1 颗粒尺寸分档

代码：`emulsion/classes.py`，入口 `size_classes(layer, n_classes=None)`，返回 `SizeClasses`（所有数组为只读 float64，长度 `K`）。

这一步做什么：把乳剂层的颗粒群体参数变成 `K` 个尺寸档，给出每档的单颗几何、单颗含银量和单位胶片面积上的个数。光传输（4.2）用它算吸收，潜影（4.3）用每档的直径和体积，后面的显影与颗粒统计也读同一个对象。

颗粒的等效圆直径（ECD）按个数服从对数正态分布，在 ±3σ 处截断后重新归一。在标准化对数直径上，用截断正态分布的 `K` 点高斯求积计算颗粒群体的平均值。

```
ln d ~ N(ln d_50, sigma_d^2)                       截断于 ±3 sigma
t = ln(d/d_50) / sigma_d                          标准化对数直径
d_c = d_50 * exp(sigma_d * t_c)                   求积节点对应的直径
E[f(t)] ≈ sum_c w_c f(t_c)                        w_c 为个数分数，c = 1 … K
```

`d_50` 是 ECD 的个数中位数（µm）。截去的个数分数是 0.27 %。在区间 [−3, 3] 上用 128 点 Gauss–Legendre 求积采样，权重乘以 exp(−t²/2) 后归一，按 Stieltjes 递推构造三对角 Jacobi 矩阵。其特征值为节点，归一化特征向量首分量的平方为权重。理论上可精确积分关于 t 的 2K−1 次及以下多项式。对直径的幂和完整显影响应另做[收敛检验](d1.5-reference.md#b04-grain-size-integration)。

这项改动取代原来的等宽对数直径分档及中点近似。黑白运行记录的 `model_settings.grain_rule` 为 `truncated-normal-gauss-v1`，标定记录的 `model_version` 为 `D1e-truncated-normal-gauss-v1`。理想材料没有颗粒，运行记录不变。

单颗几何（`cubic` 按 `conventional` 处理；`tabular` 是直径 `d_c`、厚度 `t_g` 的圆片）：

| 量 | conventional（球） | tabular（圆片） | 单位 |
|----|-------------------|-----------------|------|
| 体积 `V_c` | π d_c³ / 6 | π d_c² t_g / 4 | um³ |
| 表面积 `S_c` | π d_c² | π d_c² / 2 + π d_c t_g | um² |
| 投影面积 `A_c` | π d_c² / 4 | π d_c² / 4 | um² |

含银量、个数密度和干乳剂厚度：

```
M_AgX   = (1 - x_I) * 187.77 + x_I * 234.77                    [g/mol]
m_Ag,c  = 1e-12 * rho_AgX * V_c * 107.87 / M_AgX               [g，每颗粒中的银]
N_tot   = 1e-12 * m_Ag,coat / sum_c( w_c * m_Ag,c )            [um^-2]
nu_c    = w_c * N_tot                                           [um^-2，c 档的面密度]
L_e     = m_Ag,coat * (M_AgX / 107.87) / rho_AgX + m_gel / rho_gel     [um]
```

`x_I` 是碘化物摩尔分数；`rho_AgX` 单位 g/cm³（1 g/cm³ = 1e-12 g/um³）；`m_Ag,coat`、`m_gel` 单位 g/m²（1 g/m² = 1e-12 g/um²）；g/m² 除以 g/cm³ 正好得 µm。

代码里的常数：

| 常数 | 值 | 类别 | 说明 |
|------|----|------|------|
| `M_AG` | 107.87 g/mol | 原子量 | |
| `M_AGBR` | 187.77 g/mol | 由原子量算出 | |
| `M_AGI` | 234.77 g/mol | `assumed` | 由原子量算出 |
| `RHO_AGX` | 6.473 g/cm³ | `assumed` | AgBr 的密度，碘化物对密度的影响忽略 |
| `RHO_GELATIN` | 1.35 g/cm³ | `assumed` | 干明胶密度；规格没有给数值，这是它的 4.1 µm 算例背后的值 |
| `TRUNCATION_SIGMA` | 3 | `assumed` | 截断位置 |

档数 `K`（`grain.n_classes` 可被参数覆盖，范围 2 到 64）由离散化档位给出：`reference` 12，`calibration` 6，`image` 6（`models.bw.PROFILE_CLASSES`）。

| 符号 | 字段 | 单位 | 类别 | 说明 |
|------|------|------|------|------|
| d_50 | `grain.mean_diameter` | um | fitted | 待拟合；T-Max 按 (t_g, 长径比) 参数化 |
| σ_d | `grain.sigma_log` | 1 | fitted | 待拟合 |
| t_g | `grain.thickness` | um | fitted（仅 tabular） | 没有直接数据，待拟合 |
| x_I | `grain.iodide_fraction` | 1 | assumed | 缺省按 0（纯溴化银） |
| m_Ag,coat | `grain.silver_coverage` | g/m2 | fitted | 没有一手数据；它与其他参数的可辨识性问题见第 5 节 |
| m_gel | `gelatin_coverage` | g/m2 | assumed | |

限制情形与检验它们的测试：

| 测试 | 检验什么 |
|------|----------|
| `test_size_classes_conserve_silver` | `1e12 Σ ν_c m_Ag,c` 等于涂布量，相对差 ≤ 1e-12 |
| `test_layer_thickness_formula` | 1.75 g/m² 银加 4.84 g/m² 明胶得 L_e = 4.1 ± 0.05 µm |
| `test_dry_thickness_with_iodide` | 含碘时 L_e 随 `M_AgX` 变化 |
| `test_grain_rule_integrates_truncated_normal_moments` | 节点和权重对称，权重为正，检验 0 至 2K−1 阶矩 |
| `test_truncated_mass_is_0_27_percent` | 被截去的个数分数 |
| `test_grain_rule_conserves_volume_and_silver_at_widest_prior` | σ_d = 0.7 时核查两类颗粒平均体积与涂银量 |
| `test_grain_class_convergence_on_d76_training_strips` | 只改变档数，核查两种胶片的密度、反差指数与速度点 |
| `test_conventional_geometry`、`test_tabular_geometry`、`test_cubic_is_treated_as_conventional` | 单颗几何 |
| `test_fine_classes_approach_the_continuous_mean_volume` | 档数增加时平均体积收敛到连续分布的值 |
| `test_missing_iodide_counts_as_pure_bromide` | 没有碘化物字段时按 0 |

读写：不读写 `EmulsionState`；读 `EmulsionLayer` 的 `grain` 与 `gelatin_coverage`。

不物理之处：颗粒在分数深度上均匀分布；每档只用一个代表直径，档内的体积分布被丢掉；对数正态与 ±3σ 截断是假设；`cubic` 与 `conventional` 不区分；碘化物只改摩尔质量，不改密度，也不改感光性。

### 4.2 光传输与曝光

代码：`optics/stack.py`（`optical_stack`）、`optics/kubelka.py`（`depth_response`）、`optics/halation.py`（`halation_kernel`、`halation_fraction`）、`optics/psf.py`（`scatter_kernel`）、`optics/expose.py`（`exposure_fields`、`uniform_exposure`）、`models/bw.py`（曝光模型 `bw-mechanistic`，函数 `expose_bw`）。

这一步做什么：输入是胶片面上的光子曝光量 `N_b(x) = Φ_b(x) t_exp`（每 µm² 每波段的光子数），输出是每个深度单元 `z` 的两个吸收描述量。c 档颗粒在单元 `z` 吸收的平均光子数是它们的线性组合：

```
m_c,z(x) = V_c * e_V,z(x) + S_c * e_S,z(x)        [每颗粒的光子数]
e_V,z    [um^-3]：每单位卤化银体积吸收的光子数（本征吸收，体积项）
e_S,z    [um^-2]：每单位颗粒表面吸收的光子数（增感染料，表面项）
```

**吸收与散射系数。** 记 `E_ph,b = 1239.84 / lambda_b`（eV，波长以 nm 计），`nu_b = 1000 / lambda_b`（µm⁻¹）：

```
alpha_b = alpha_0                              E_ph,b >= E_0
alpha_b = alpha_0 * exp((E_ph,b - E_0)/E_U)    E_ph,b <  E_0          [um^-1]，Urbach 尾
s_b     = sum_j A_j * exp( -((nu_b - nu_j)/w_j)^2 / 2 )               [1]，染料吸收带
mu_a,b  = (sum_c nu_c V_c / L_e) * alpha_b + (sum_c nu_c S_c / L_e) * s_b     [um^-1]
K_b = 2 mu_a,b ,      S_b = S_550 * (550/lambda_b)^q_S                [um^-1]
```

`alpha`（体积项）只在 `alpha·d ≪ 1` 时成立，粗颗粒在蓝紫段的自遮蔽被忽略；`s`（表面项）是增感染料每单位颗粒表面的吸收截面。

**深度方向：两流（Kubelka–Munk）模型。** 乳剂内的光走几个微米就变成漫射光，与层厚相当，所以用两流近似。`s ∈ [0, L_e]` 是从上表面向下的深度，`I+`、`I-` 是向下、向上的漫射光子通量：

```
dI+/ds = -(K + S) I+ + S I-
dI-/ds =  (K + S) I- - S I+
I+(0)   = T_top * N + r_i * I-(0)          N：入射光子数
I-(L_e) = R_bot * I+(L_e) + J              J：从片基返回、自下表面进入的漫射光子数
R_top = ((n_gel - 1)/(n_gel + 1))^2 ,   T_top = 1 - R_top
r_i   = 1 - T_top / n_gel^2               明胶–空气界面对内部漫射光的反射（含全反射）
R_bot = max(0, 1 - (n_b / n_gel)^2)       乳剂–片基界面对向下漫射光的全反射部分
```

`n_b >= n_gel` 时没有全反射，`R_bot` 取 0（`test_interface_no_total_reflection_into_denser_base`）。

解析解有两种等价形式，按 `beta L_e` 切换：`beta = sqrt(K (K + 2S))`。`beta L_e > 1` 时用指数形式（`R_inf = S / (K + S + beta)`，所有指数项 ≤ 1，不会溢出）；`beta L_e <= 1` 时用 `u = I+ + I-`、`v = I+ - I-` 的双曲形式，它在 `K/S → 0` 和 `K = 0` 处依然良态（指数形式的两个模态在那里合并）。两种形式在切换点互相一致（`test_km_branches_agree_near_switch`）。各深度单元内的积分是解析的。

分别取 `(N, J) = (1, 0)` 与 `(0, 1)`，得到每个深度单元的标量通量 `psi = 2 (I+ + I-)` 的平均 `g+_b,z`、`g-_b,z`，以及进入片基的漫射光 `tau_b = (1 - R_bot) I+(L_e)`（`DepthResponse.plus`、`.minus`、`.into_base`）。单位吸收为 `mu_a * psi = K (I+ + I-)`；入射光的去向满足 `absorbed + escaped_top + into_base = T_top`。

**光晕。** 片基里的光线在片基–空气界面按 `n_b sin θ ≥ 1` 判断是否全反射。向下的朗伯漫射光从一点进入片基，在半径 `r = 2 t_b tan θ` 处返回乳剂，单位入射通量产生的返回辐照度为

```
H(r) = R(theta) * T_g(theta) * cos^4(theta) / (4 pi t_b^2)            [um^-2]
theta = arctan( r / (2 t_b) )
T_g(theta) = 10^( -2 (D_g + D_back) / cos(theta) )            两次斜穿灰染与背涂层
f_H = integral_0^(pi/2) 2 sin(theta) cos(theta) R(theta) T_g(theta) d theta         返回分数
```

`R(theta)` 是非偏振菲涅耳反射率（片基到空气），`theta ≥ arcsin(1/n_b)` 时为 1。只算一次返回（二次返回约为一次的 `f_H · R_inf`，灰片基下估计约 7 %，被忽略）。离散成像素核时，每像素用 8×8 超采样积分，跨过全反射半径 `r_c = 2 t_b tan(theta_c)` 的像素用 32×32；核截断在累计返回量达到 `(1 - 1e-3) f_H` 的半径 `R_H`，上限 3000 µm，不再归一，被截去的部分记入 `halation_truncated`。

**层内散射 PSF。** Frieser 指数线扩散函数对应的二维 PSF，`K0` 为第二类修正贝塞尔函数：

```
P(r)   = (1 - w_P) * delta(r) + w_P * K0(r/a_P) / (2 pi a_P^2)         [um^-2]
P^(nu) = 1 - w_P + w_P / (1 + (2 pi a_P nu)^2)                         nu：cycles/um
```

离散成像素核时，每像素 16×16 超采样，中心像素用等面积圆盘的解析式 `1 - (rho/a_P) K1(rho/a_P)`；K0 项截断在 `(R_P/a_P) K1(R_P/a_P) = 1e-4` 处（`R_P ≈ 10.66 a_P`），截断后归一到 `w_P`。

**组合与卷积。** 两个核都按光谱中性处理（PSF 与深度、波长无关；灰染与背涂层中性），所以先对每个像素做光谱投影，再卷积：

```
e_X,z = P ⊛ [ sum_b W+_X,z,b N_b ] + H ⊛ [ sum_b W-_X,z,b N_b ],      X ∈ {V, S}
W+_X,z,b = w^X_b * g+_b,z ,    W-_X,z,b = w^X_b * g-_b,z * tau_b ,    w^V = alpha,  w^S = s
```

低秩光（4.5 节）有 `R` 个系数通道，且 `R < 2 n_z` 时，改为先对 `R` 个系数通道做卷积再组合（`2R` 次卷积）；否则对 `4 n_z` 个投影通道做卷积。卷积在固定的规范块网格上用 FFT 计算：内块 512 像素（`BLOCK_PX`），晕边取 `ceil(max(R_H, R_P)/p)` 像素（`p` 为像素间距，且不小于任一核的半宽），FFT 尺寸 `next_fast_len(512 + 2 halo)` 对所有块相同，画幅以外补零。块内只用 FFT 与逐元素运算，所以结果与分块、进程数无关。

`uniform_exposure` 给出横向均匀曝光的一列结果（虚拟感光仪用）：`e_X,z = Σ_b N_b (W+ + f_H W-)`，用的是未截断的 `f_H`。均匀画幅内部与它之差，恰好是被截去的晕尾。

**曝光模型。** `bw-mechanistic` 的曝光（`models.bw.expose_bw`）：深度单元数 `n_z` 由离散化档位决定（`reference` 8、`calibration` 4、`image` 2，见 `develop/grid.py` 的 `PROFILE_LEVELS`），尺寸档数见 4.1 节；片基取 `RunContext.film_format`，缺省取材料的 `default_format`。

参数（字段在 `emulsion.optics.*` 与 `base.*`；类别是规格对将来胶片文件的规定，因为还没有这样的文件入库）：

| 符号 | 字段 | 单位 | 类别 | 说明 |
|------|------|------|------|------|
| n_gel | `emulsion.optics.gelatin_index` | 1 | assumed（未核实） | 缺省 1.54 |
| n_b | `base.refractive_index` | 1 | literature | 1.48（三醋酸纤维素，专利 US 6,398,371 B1） |
| t_b | `base.formats.<f>.thickness` | um | datasheet（T-Max）/ assumed（Tri-X 沿用旧乳剂） | |
| D_g | `base.formats.<f>.grey_density` | 1 | assumed | 对"135 与 120 的基雾差"的解释未核实 |
| D_back | `base.formats.<f>.backing_density` | 1 | assumed | 120 的防光晕背涂层 |
| α_0、E_0、E_U | `emulsion.optics.intrinsic_absorption.*` | um^-1、eV、eV | fitted | 待拟合 |
| A_j、ν_j、w_j | `emulsion.optics.dye_bands[j]` | 1、um^-1、um^-1 | fitted | 待拟合 |
| S_550 | `emulsion.optics.scattering_550` | um^-1 | fitted | 待拟合 |
| q_S | `emulsion.optics.scattering_exponent` | 1 | assumed | 缺省 1.0 |
| w_P、a_P | `emulsion.optics.psf_weight`、`psf_length` | 1、um | fitted | 将对手册 MTF 标定 |

另有常数：`PHOTON_ENERGY_EV_NM = 1239.84`；晕核超采样 8/32、截断份额 1e-3、半径上限 3000 µm；PSF 超采样 16、尾部质量 `PSF_TAIL = 1e-4`；块 `BLOCK_PX = 512`。这些是数值参数，不是物理量。

限制情形与测试：

| 测试 | 检验什么 |
|------|----------|
| `test_km_energy_balance`、`test_km_energy_balance_vanishing_absorption` | 能量守恒，相对误差 ≤ 1e-12（含吸收趋于 0） |
| `test_km_beer_lambert_limit` | `S → 0`、无界面反射时，吸收分数 = `1 - exp(-K L_e)` |
| `test_km_thick_layer_reflectance` | 极厚层的漫反射 → `R_inf` |
| `test_depth_response_balance_and_cells` | `absorbed + escaped_top + into_base = T_top`，且各深度单元可加 |
| `test_interface_reflectances_numbers`、`test_urbach_edge_is_continuous` | 界面反射率；Urbach 尾在 `E_0` 处连续 |
| `test_scatter_kernel_normalised` | PSF 核之和为 1 |
| `test_scatter_kernel_otf` | 离散核的传递函数与像素积分后的连续 OTF 之差 ≤ 2e-3 |
| `test_scatter_kernel_centre_pixel_disc`、`test_tail_radius_matches_spec` | 中心像素的圆盘公式；截断半径 |
| `test_halation_fraction_clear_base`、`test_halation_grey_base_numbers` | 透明片基的 `f_H` 与全反射份额 `1 - 1/n_b²`；灰片基 `f_H = 0.222`、`r_c = 234 µm` |
| `test_halation_kernel_truncation`、`test_halation_kernel_radius_cap`、`test_halation_otf_matches_kernel` | 核的截断与传递函数 |
| `test_low_rank_projection_matches_full` | 低秩路径与展开为全谱的路径相对差 ≤ 1e-12 |
| `test_expose_linear_in_light` | 光加倍则场加倍 |
| `test_expose_uniform_interior`、`test_uniform_frame_equals_uniform_exposure` | 均匀光时远离边缘处是常数，且等于一列的结果 |
| `test_photon_conservation` | 画幅内一块亮区，吸收的光子数守恒 |
| `test_halation_ring_position`、`test_edge_spread` | 点光源的光晕环落在 `2 t_b tan θ_c`；刃边响应等于两个核边缘分布的卷积 |
| `test_block_convolution_equals_global_fft`、`test_block_result_independent_of_alignment` | 分块卷积与整幅 FFT 一致 |
| `test_expose_independent_of_tiling_and_workers` | `tile_px` 与进程数不改变结果（逐位） |
| `test_expose_bw_fields_and_meta`、`test_profile_sets_depth_cells`、`test_film_format_selects_base` | 写出的字段与 `meta`；档位决定 `n_z`；画幅决定片基 |

`test_scatter_kernel_otf_vs_continuous`（核与未经像素积分的连续 `P^(nu)` 比较）被标为预期失败：像素孔径与混叠本身就带来约 1e-2 的差，规格字面的 2e-3 达不到，所以 `test_scatter_kernel_otf` 改为与像素积分后的连续 OTF 比较。

`EmulsionState` 读写：

| 读 | 写 |
|----|----|
| 光（`LightField`，见 4.5）、材料的乳剂层与片基 | `emulsion/exposure_volume`，`(H, W, n_z)`，um^-3 |
| | `emulsion/exposure_surface`，`(H, W, n_z)`，um^-2 |
| | `emulsion/residual_dye`，值 1.0 的广播视图 |
| | `meta["exposure"]`：`time_s`、`temperature_c`（23.0）、`n_z`、`profile`、`film_format`、`halation_fraction`、`halation_radius_um`、`halation_truncated`、`psf_radius_um`、`block_px`、`halo_px` |

`pipeline.expose` 另把 `light.meta` 存进 `meta["light"]`。23 °C 是 ISO 6 §5.3.1 的曝光环境，是固定值，不可调。

不物理之处：乳剂内按两流近似处理，准直入射光一进乳剂就视为漫射；PSF 与深度、波长无关；光晕只算一次返回；灰片基与背涂层中性；明胶折射率未核实；Tri-X 的光谱、MTF 数据来自旧乳剂；吸收的绝对水平与下一节的潜影效率 `η_0` 只以乘积进入模型，需要靠层吸收率的约束和深度效应区分（可辨识性问题，标定时处理）。

### 4.3 潜影

代码：`latent/chain.py`（`ChainParams`、`generator`、`cluster_distribution`）、`latent/table.py`（`latent_table`、`LatentTable`）。

这一步做什么：给定每颗粒平均吸收的光子数 `m`（4.2 节的 `m_c,z`）和曝光时间 `t_exp`，算每颗粒潜影团簇大小 `n` 的分布 `p(n | m)`。泊松吸收、复合损失、单原子衰减（低照度失效）和离子步骤阻塞（高照度失效）都在这个连续时间马尔可夫链里。

**链。** 每个颗粒跟踪两个位点：主位点 1 和一个汇总的竞争位点 2。状态 `(k1, k2)`，`k_s ∈ {0, …, n_cap}`（`n_cap = 5`，大于等于 5 并为一态，共 36 个状态）。电子到达潜影位点的速率

```
nu  = eta_c * m / t_exp ,    eta_c = eta_0 * (d_c / 1 um)^xi_eta
q1  = 1 / (1 + nu tau_i)                       到达主位点（离子步骤占用期间改去别处，M/M/1/1 阻塞）
q2  = (1 - q1) / (S_eff - 1)                   到达被跟踪的竞争位点
q_lost = (1 - q1)(S_eff - 2)/(S_eff - 1)       分散到其余位点，不改变状态

k_s -> k_s + 1    速率 nu q_s          k_s < n_cap
k_s = 1 -> 0      速率 1/tau_0 + rho_1 nu      单原子热衰减与空穴攻击
P(t_exp) = expm(Q t_exp) e_(0,0)
```

`S_eff = 2` 时没有丢失，退化为纯两位点模型。两个位点在给定 `nu` 与 `tau_0` 时互相独立，`Q` 是两个单位点生成元的 Kronecker 和，所以 36 状态的矩阵指数精确地等于两个单位点解的外积（`test_matches_36_state_expm`）。每个单位点的 `expm` 用缩放加泰勒级数再平方的方式计算，全部项非负，对很刚性的衰减速率也不会出现相消。

**陷阱深度分布。** 单原子寿命按颗粒固定，跨颗粒服从对数正态（Katz 要求准连续的陷阱深度分布）：

```
tau_0 = tau_0,med * exp(sigma_tau x),   x ~ N(0, 1)
p(n | m) = sum_q omega_q * p(n | m; tau_0(x_q))          概率论意义的 Gauss–Hermite 节点，sum omega = 1
```

`sigma_tau = 0` 或 `tau_0,med = ∞` 时只用一个节点。

**输出。** 曝光结束时每个颗粒的潜影大小取 `n = max(k1, k2)`。显影前的存放时间远长于 `tau_0`，单原子全部衰减，所以 `n = 1` 并入 `n = 0`（稳定团簇的退化不建模）。`cluster_distribution` 返回长 `n_cap + 1` 的向量，第 1 项恒为 0，其余各项之和为 1。可显影性不在这里判定：显影用整个分布算引发风险，所以不同显影液对"最小可显影团簇"的不同要求由显影动力学产生。

**颗粒间的效率离散（可选）。** 同一尺寸档、同一深度的颗粒收到的电子数也不相同。单个颗粒收到 `f eta_c m` 个电子，`ln f` 服从正态分布，标准差为 `sigma_eta`（字段 `efficiency_sigma`），`f` 的均值为 1。它代表两种离散：一是吸收的离散，即相同 ECD 下的厚度、取向和染料吸附量；二是增感的离散。档的平均保持不变，所以层吸收率的核算和档平均效率的上限 `eta <= 1` 都不受影响；单个颗粒高于平均，只是因为别的颗粒低于平均。离散存在的依据见 LAT 1.4：同一乳剂里最灵敏的颗粒只要 4 个以上吸收光子（Farnell & Chanter），而 D–logE 中点处平均要 10–27 个（Hailstone 等），最大一档的颗粒 50 % 可显影要 12 个（Broadhead & Hymers）。同一尺寸内离散有多宽，没有测量；取值范围 [0, 2] 是假设。

离散化：在 ±6 个标准差内取 97 个等距节点，权重为归一化的高斯权重，因子为 `exp(sigma_eta x − sigma_eta²/2)`，再除以它们的加权平均，使网格上的均值恰为 1。`p(n | m)` 是各节点的加权平均。`sigma_eta = 0` 或字段缺省时只有一个因子 1。`sigma_eta = 2` 时最上面的节点约为平均的 2 × 10⁴ 倍，查找表的电子数网格一直延伸到这里。（2026-12-08 改。此前的形式是单颗粒 `logit eta` 服从正态分布，`eta_c` 接近 1 时各节点都趋于 1，离散不起作用。）

**上限以上的团簇尺寸。** 链在 `n_cap` 处停止计数，但到达该位点的每个电子仍使团簇多一个原子，而显影的引发风险随团簇尺寸继续上升（4.6）。所以表还要回答"到了上限的颗粒，团簇有多大"。`sizes=True` 时，到达上限的颗粒按团簇的平均尺寸分到 13 个尺寸节点上（表的列数由 `n_cap + 1` 变为 `n_cap + 13`）：

```
n_j = n_cap r_j ,   r_j ∈ {1, 2^(1/3), 2, 4, …, 2^9, 2^(10−1/3), 2^10}
主位点到达上限的颗粒（概率 P1）：            <n> = n_cap + nu q1 T1 / P1 ,   T1 = ∫_0^t_exp P(k1 = n_cap) dt
主位点未到、竞争位点到达上限（概率 (1−P1) P2）：  <n> = n_cap + nu q2 T2 / P2
x = <n>/n_cap − 1 ,   r = 1 + x / √(1 + (x/x_max)²) ,   x_max = 2^10 − 1
```

`<n>` 的式子是恒等式：不设上限的链里 `E[(k − n_cap)+] = nu q ∫ P(k ≥ n_cap) dt`，右边的积分正是设了上限的链在上限处的停留时间 `T`，它与矩阵指数在同一次计算里得到（链块旁带一行积分行，各项同样非负）。`r` 的式子让平均尺寸平滑地趋于最后一个节点（5120 个原子），在节点范围内部等于 `1 + x`。一组颗粒的概率按 `ln r` 上的三次 B 样条权重分到相邻节点（结点相隔一个倍频程，两端为重结点）：权重非负、和为 1、二阶连续，节点上 `ln n` 的加权平均等于 `ln(n_cap r)`，`r = 1` 时全部落在第一个节点。对 `tau_0` 节点和效率节点的平均是线性的，先分配再平均。

这是近似：每组颗粒只保留团簇尺寸的条件平均值，组内的分布由样条权重代替。对幂律风险 `r^a`，权重的展宽使节点范围内部的平均风险偏高约 `a² (ln 2)² / 6`（`a = 2/3` 时约 3.6 %）；统计模式和显微镜模式读同一张表，标定也在这张表上做，所以这个偏差进了标定值，不造成两种模式之间的差别。

**查找表。** 每帧的 `t_exp` 固定，每个尺寸档建一张表：`log10 m` 在 [−6, 4] 上等距 201 个节点，存 `p(n | m)`。查表时在 `log10 m` 上用三次样条（not-a-knot）插值，表外取端点，负值截到 0 后重新归一；`m = 0` 取第一个节点。表只依赖胶片参数与 `t_exp`，与化学无关。表的缓存由调用者负责。

**倒易律失效如何产生。**

- 低照度失效：`nu tau_0` 与 1 可比时，第一个原子在第二个电子到达前衰减。单一 `tau_0` 时每十倍时间约需 1.3 档，比手册（约 1 档/十倍）陡；`sigma_tau` 取 1 至 3.5 把它压平。在胶片上失效主要移动趾部：成核前只损失约 `t/(N tau_0)` 个电子，趾部颗粒的团簇只有约 5–12 个原子，中间调颗粒有 50–350 个，而引发风险在 `n_sat` 以上按 `(n / n_sat)^a` 继续上升（4.6；`a = 0` 时两个判据的补偿几乎相同），所以较低密度需要更多补偿（标定中途的 Tri-X 参数 `tau_0` = 0.01 s、`sigma_tau` = 0 下，1 s 时净密度 0.10 处约 0.9 档，0.80 处约 0.1 档），反差上升，与 Kodak 长曝光减显影一致。只按阈值 `P(n ≥ 3)` 计的玩具群体结论相反，较高判据需要更多补偿（`test_lirf_raises_contrast` 检验的是这一点）。
- 高照度失效：`nu tau_i ≳ 1` 时电子分散到多个位点，形成多个亚可显影团簇；较高密度需要更多补偿，反差下降。`nu tau_i → ∞` 时各转移率趋于常数比例，失效饱和在 `m` 的 `S_eff − 1` 倍（`S_eff = 3` 时恰为 1 档），所以短于约 1e-5 s 的曝光不再继续失效。这个 `q1` 是平均场的估计式闭合，不是由位点状态推出的。

参数（`ChainParams`，字段在 `emulsion.latent.*`）：

| 符号 | 字段 | 单位 | 类别 | 说明 |
|------|------|------|------|------|
| η_0 | `efficiency` | 1 | fitted | 待拟合 |
| σ_η | `efficiency_sigma` | 1 | fitted（缺省 0） | 同档、同深度颗粒间电子产额的 `ln` 标准差，保持档的平均；范围 [0, 2] 为假设；规格的参数表里没有 |
| ξ_η | `efficiency_size_exponent` | 1 | assumed（缺省 0） | 档的效率随直径的指数 |
| τ_0,med | `tau0_median` | s | fitted | 允许 ∞（无衰减） |
| σ_τ | `tau0_sigma_ln` | 1 | fitted | 对数标准差 |
| τ_i | `ionic_time` | s | fitted | 微秒量级，来自回忆，不是测量 |
| S_eff | `competing_sites` | 1 | assumed（缺省 3） | ≥ 2 |
| ρ_1 | `hole_attack` | 1 | assumed（缺省 0） | |
| n_cap | `cluster_cap` | 1 | assumed（5） | ≥ 2 |
| T_exp | — | C | assumed（23） | 曝光温度，见 `meta["exposure"]` |

数值参数：表节点数 201，Gauss–Hermite 节点数 `quadrature` 缺省 9，效率节点 97 个（`EFFICIENCY_NODES`），尺寸节点覆盖 10 个倍频程（`SIZE_OCTAVES`，13 个节点）。

限制情形与测试：

| 测试 | 检验什么 |
|------|----------|
| `test_poisson_r_hit_limit` | `tau_0 = ∞`、`tau_i = 0`、`S_eff = 2`、`rho_1 = 0` 时，`P(n ≥ r)` 等于泊松 r 次命中公式，误差 ≤ 1e-10 |
| `test_probability_conservation` | 概率之和为 1 |
| `test_monotone_in_exposure` | `P(n ≥ r)` 随 `m` 不减 |
| `test_no_reciprocity_failure_without_decay_or_blocking` | 无衰减、无阻塞时分布与 `t_exp` 无关 |
| `test_single_site_nucleation_formula` | 三态链的双指数闭式解 |
| `test_lirf_raises_contrast`、`test_trap_depth_spread_flattens_lirf` | 玩具群体（阈值判据）中长曝光使较高判据的补偿增大；`sigma_tau` 压平低照度失效 |
| `test_hirf_asymptote` | `S_eff = 3`、`nu tau_i → 1e4` 时失效为 1 档 ± 0.02 |
| `test_hirf_lowers_contrast` | 短曝光使较高密度的补偿增大 |
| `test_efficiency_size_exponent` | 大颗粒的效率按 `xi_eta` 缩放 |
| `test_gauss_hermite_converged_small_spread` | `sigma_tau = 0.5` 时 9 节点与 21 节点之差 ≤ 1e-5 |
| `test_latent_table_interpolation` | 表中点的插值与直接计算之差 ≤ 1e-4 |
| `test_latent_table_deterministic`、`test_latent_table_build_time` | 逐位可复现；K = 6、201 节点、9 个求积点在一个核上不到 1 s |
| `test_site_saturation_gives_the_mean_size_of_the_uncapped_chain`、`test_sizes_match_the_uncapped_two_site_chain` | 停留时间给出的平均尺寸等于不设上限的链（上限取 160、1400 作参照）的条件平均 |
| `test_size_node_weights_are_clamped_cubic_b_splines`、`test_size_node_weights_are_a_partition_with_the_right_mean` | 权重与 SciPy 的 B 样条一致；非负、和为 1、`ln n` 的平均正确 |
| `test_sizes_leave_the_small_clusters_unchanged`、`test_sizes_follow_the_electron_count_and_clamp` | 上限以下的各列不变；无衰减时平均尺寸等于泊松条件平均，远超节点范围时全部落在最后一个节点 |
| `test_sizes_with_efficiency_spread_are_the_average_over_the_grains` | 有效率离散时，带尺寸的分布是各效率节点的加权平均 |
| `test_latent_table_with_sizes`、`test_latent_table_sizes_build_time` | 带尺寸的表：小团簇各列与不带尺寸的表一致，插值与直接计算之差 ≤ 2e-4，建表不到 1 s |

没有达到规格要求的一项：`test_gauss_hermite_converged` 要求 `sigma_tau ≤ 4` 时 9 节点与 21 节点之差 ≤ 1e-5，实测达不到（`sigma_tau` 为 1、2、3、4 时分别约 1.4e-4、5.9e-3、2.0e-2、3.5e-2；21 节点在 4 时本身离收敛也有约 9.4e-3），该测试被标为预期失败。原因是衰减的转折在 `x` 上只有约 `1/sigma_tau` 宽。后果：`sigma_tau` 较大时（标定里 `sigma_tau` 的先验上界到 4），9 个求积点给出的 `p(n | m)` 可能有百分之几的误差，这是个有待处理的数值缺陷。

`EmulsionState` 读写：这一步不读也不写状态字段。潜影分布不存为字段，它是曝光字段与 `t_exp` 的确定函数，显影步骤从 `emulsion/exposure_volume`、`emulsion/exposure_surface` 和 `meta["exposure"]["time_s"]` 现算（存下来 24 MP 需要约 46 GB）。

不物理之处：竞争位点的闭合是平均场式的估计；`sigma_tau` 与 `tau_i` 的物理值没有一手测量；显影前团簇不衰退；曝光温度固定；效率 `eta_c` 把电子–空穴复合、陷阱捕获等多个步骤合成一个数。

### 4.4 药液化学

代码：`chemistry/species.py`（`component_table`、`AcidBaseFamily`）、`chemistry/activity.py`（`conditional_pka` 等）、`chemistry/speciation.py`（`make_speciation`、`solve_ph`）、`chemistry/solution.py`（`working_solution`）。

这一步做什么：由药液文件的配方（每种配料的 g/L）、稀释和温度，算出工作液里各组分的总量、质子过量、离子强度和 pH。显影方程需要这些量，但它们本身与显影无关，所以单独成块。

**配料与组分。** `species.yaml` 有两类条目：配料（ingredient，配方里称量的东西，如 `sodium-sulfite`）和组分（component，溶液里输运的总量，如 `sulfite`＝SO₃²⁻＋HSO₃⁻＋H₂SO₃）。每种配料给出溶解后对各组分的贡献 `s_i,k`（mol/mol）、对质子总量的贡献 `tau_i`、Na⁺ 与 K⁺ 的个数和旁观离子电荷。每个组分带酸碱族（各质子化态的电荷与相对参考态的质子数、pK、温度律）、水中扩散系数 `D_w`（20 °C）、凝胶与水的扩散比 `r_gel`、活度类别和显影剂角色。`component_table` 另外追加两个内置伪组分：`toth`（质子过量，没有自己的扩散系数，通量由可动形态合成）和 `gelatin`（凝胶中不动的缓冲剂，G–NH₃⁺/G–NH₂，pK 取 `kinetics.gelatin.pka`，缺省 10.5）。Na⁺、K⁺、硫酸根等只进入离子强度，不输运。

质子过量：

```
TOTH = sum_f sum_j n_f,j [f, j] + [H+] - [OH-]
```

`n_f,j` 是族 `f` 的第 `j` 态相对参考态多出的质子数（硼砂 `B(OH)3` 为 0、`B(OH)4-` 为 −1，`HSO3-` 为 +1，等）。配料对 TOTH 的贡献等于它溶解后各态的 `n` 之和，例如 `Na2S2O5` → 2 `HSO3-`，`tau = +2`；硼砂 → 2 `B(OH)3` + 2 `B(OH)4-`，`tau = −2`；米吐尔硫酸盐 → 2 `MetH2+`，`tau = +2`。

**工作液。** 药液文件的基液（D-76、XTOL 为原液，HC-110 等为浓缩液）每种配料有 `w_i`（g/L）。稀释 `a+b` 的稀释分数 `f = a/(a+b)`，则

```
T_k   = f * sum_i (w_i / M_i) * s_i,k        [mol/L]，组分 k 的总量
TOTH  = f * sum_i (w_i / M_i) * tau_i        [mol/L]
m_cat = f * sum_i (w_i / M_i) * (n_Na,i + n_K,i)
```

`M_i` 是摩尔质量。直接称量的组分（如 `hydroquinone`）算作 `s = {自身: 1}`、`tau = 0`；它的参考态必须不带电，否则报错。`bromide`、`iodide`、`silver`、`sulfite` 在每个工作液里都有（总量可为 0），因为显影的源项与溶剂作用按名字读它们。`overrides` 可以替换某种配料的 g/L（干扰参数，如成品 D-76 的 B₂O₃）。没有酸碱族的组分的电荷，由含它的配料的电中性推出（`component_charges`）。

**活度。** 离子强度约 2 M 时 Davies 式失效，采用 SIT 形式，pH 取氢离子活度（玻璃电极惯例）：

```
log10 gamma_i = -z_i^2 * D(I) + eps_i * m_cat
D(I) = A(T) * sqrt(I) / (1 + b sqrt(I)),    b = 1.5
A(T)：在 0.5050（20 °C）与 0.5091（25 °C）之间对 T 线性插值、外推
```

对酸碱族第 `j` 步 `HA^z <=> A^(z-1) + H+`，混合（条件）常数把浓度比与氢离子活度联系起来：

```
pK'_f,j(T, I) = pK_f,j(T) + (2 z_HA - 1) * D(I) + d_eps_class * m_cat
pH = pK'_f,j + log10( [A] / [HA] )
[H+] = a_H / gamma_H ,    [OH-] = K_w / (a_H gamma_OH),     log10 gamma_H = log10 gamma_OH = -D(I)
```

`(2 z_HA − 1)` 来自 `log γ_A − log γ_HA`：`HSO3-`/`SO3^2-`（`z_HA = −1`）为 −3D，`B(OH)3`/`B(OH)4-` 为 −D，质子化胺为 +D。`d_eps_class` 按活度类别分四类：`sulfite`、`borate`、`organic`、`amine`，单位 kg/mol；`m_cat` 的单位在代码里按 mol/L 计，忽略了摩尔浓度与质量摩尔浓度的差别。

温度律（`AcidBaseFamily.pka`）：

```
van 't Hoff：pK(T) = pK(T_r) + dH / (R ln 10) * (1/T - 1/T_r),   T_r = 298.15 K
硼酸（Manov 等 1944）：pK(T) = 2237.94/T + 0.016883 T - 3.305
胺：pK(T) = pK(25 °C) + (dpK/dT) (T - 298.15)
pK_w：过 14.17（20 °C）与 14.00（25 °C）的 van 't Hoff 直线，dH_w ≈ 56.9 kJ/mol
```

有机显影剂的电离焓取 0：它们的温度效应并入显影的表观活化能，以免重复计算。

**形态分布与 pH。** 给定各族总量 `T_f` 与 `TOTH`，解一个标量方程：

```
F(pH) = sum_f T_f * nbar_f(pH) + [H+] - [OH-] - TOTH = 0
nbar_f(pH) = sum_j n_f,j * alpha_f,j(pH),    alpha 由 pK' 给出
beta = -dF/dpH = ln10 * ( sum_f T_f var_f(pH) + [H+] + [OH-] )     缓冲容量，mol/(L pH)
```

`var_f` 是族 `f` 的质子数在各态上的方差。`F` 对 pH 单调递减。求根用带区间保护的牛顿法（pH ∈ [0, 14.5]；牛顿步出界或收敛不够快时改为区间二分），容差 `|ΔpH| ≤ 1e-12`，最多 30 次，对所有单元向量化，每个单元收敛后即冻结，所以结果不依赖同批的其他单元。根在区间外时报错。

**离子强度。** `I = ½ Σ z_s² [s]`，求和包含阳离子、旁观离子、每个酸碱态、没有酸碱族的带电组分和水的离子。从 `I⁰ = m_cat` 起做定点迭代，直到 `|ΔI| < 1e-6 M`（IONIC_STRENGTH_TOL），最多 100 次，不收敛则报错。显影过程中 `I` 视为常数。

参数：

| 符号 | 来源 | 类别 | 说明 |
|------|------|------|------|
| A(T) | `kinetics.activity.debye_huckel_A_20C`、`_25C` | assumed | 0.5050、0.5091，回忆的标准值，待核对 |
| b | `kinetics.activity.sit_b` | assumed | 1.5，SIT 惯例 |
| Δε（四类） | `kinetics.activity.delta_eps.*` | 先验 N(0, 0.15²)，assumed | **本文写作时是占位值 0**，等标定阶段 A 用约 11 个 pH 锚点拟合 |
| pK_w | `activity.PKW_20C`、`PKW_25C` | assumed | 14.17、14.00，回忆值 |
| 各族 pK | `species.yaml` | 见下 | |
| D_w、r_gel | `species.yaml` | 见下 | 本节只存储，输运由显影步骤使用 |

`species.yaml` 里组分常数的来源（只列类别，具体出处与数值见该文件）：亚硫酸盐的 pK₁、pK₂ 与 ΔH 是 `literature`（Goldberg & Parker 1985）；硼酸 pK 是 `literature`（Manov 等 1944）；氢醌、对氨基苯酚、二乙醇胺、乙醇胺的 pK 是 `literature`；米吐尔的酚 pK、抗坏血酸的 pK、DTPA 与 HEDTA 的 pK 是 `assumed`；Dimezone S、菲尼酮（phenidone）、甲基菲尼酮共用的吡唑烷酮 pK 是 `assumed` 的占位值 8.5（若 `kinetics` 文件给出该类的 pK，则以它覆盖）；所有水中扩散系数 `D_w` 是 `assumed`（由回忆的离子扩散系数换算或估计）；凝胶扩散比 `r_gel` 里氢醌与米吐尔是 `literature`（Iwano），其余是 `assumed`（盐类取 0.5）。

限制情形与测试：

| 测试 | 检验什么 |
|------|----------|
| `test_speciation_ideal_limit`、`test_speciation_ideal_limit_textbook_form` | `I → 0`、Δε = 0 时，单一弱酸–共轭碱混合物的 pH 与 Henderson–Hasselbalch 解析式之差 ≤ 1e-10 |
| `test_buffer_titration` | TOTH 增加后 pH 的变化与 `∫ dTOTH/β` 的数值积分一致 |
| `test_toth_round_trip`、`test_charge_balance_residual`、`test_mass_balance` | 由形态分布重算的 TOTH 与输入一致；电荷与质量守恒 |
| `test_buffer_capacity_matches_numerical_derivative` | `β` 与 `−dF/dpH` 的数值导数一致 |
| `test_boric_acid_pka_temperature` | 20 °C 9.278 ± 0.001，25 °C 9.235 ± 0.001 |
| `test_van_t_hoff_sulfite`、`test_linear_law_amines`、`test_organic_agents_have_no_temperature_dependence` | 各温度律 |
| `test_d76_published_ideal_ph` | 理想溶液（`D = 0`、Δε = 0）D-76 公开配方 pH = 8.95 ± 0.02（手册估计 8.94） |
| `test_xtol_ideal_ph` | 理想溶液 XTOL 工作液 8.89 ± 0.02，A 部分（850 mL）11.04 ± 0.03 |
| `test_sit_debye_huckel_only` | 只保留 `D(I)` 项（Δε = 0）：D-76 公开配方 8.44 ± 0.02（实测约 8.5），XTOL 工作液 8.29 ± 0.02。这是实现的回归测试，不是验证 |
| `test_ionic_strength_d76` | D-76 公开配方 `I = 2.39 ± 0.03` M |
| `test_ionic_strength_is_a_fixed_point` | 返回的 `I` 是定点 |
| `test_dilution_raises_ph_in_sulfite_buffer` | 含 `D(I)` 时 XTOL 1+1 的 pH 高于原液 |
| `test_working_solution_conserves_mass`、`test_toth_and_cations` | 各配料换算后元素总量守恒；TOTH 与阳离子数的例子 |

XTOL 的理想溶液与 `D(I)` 数值是在 Dimezone S 不电离的读法下算的（手册当时没有它的 pK）；`species.yaml` 的占位 pK 8.5 会使 pH 更低（`test_placeholder_dimezone_pka_lowers_xtol_ph`），测试里把它的用量覆盖为 0 来对应那个读法。

`EmulsionState` 读写：这一步不读也不写状态；输入是 `Bath`、`Species` 表和 `KineticsFile`，输出是不可变的 `WorkingSolution`。

不物理之处：SIT 形式的 `A(T)`、`b`、pK_w 是回忆值；Δε 只由约 11 个 pH 锚点标定，缓冲容量在 D-76 的 pH 下对活度很敏感（设计期估计总 β 从 92 降到 33 mM/pH，其中亚硫酸盐从 81 降到 17），所以显影中的 pH 降直接受它支配；成品 D-76 的 pH 与 B₂O₃ 的用量之间有张力（只保留 `D(I)` 项时算得 8.17 至 8.32，低于测量的 8.5）；配方本身有不确定（HC-110 旧配方的数字为二手，T-MAX 的配料读法是假设）；多硼酸根忽略；离子强度在显影中不变；每个组分一个扩散系数，不用 Nernst–Planck，凝胶–液体分配系数取 1；空气氧化和补充液不建模。

### 4.5 内存设计

代码：`light.py`（`LowRankLight`）、`fieldstore.py`（`FieldStore`）、`blocks.py`、`state.py`（`FrameAssembler`、`EmulsionState.drop`）、`pipeline.py`（`segments`、`process`）。

问题：24 MP（6000×4000）下，`(H, W, 81)` 的 float64 光通量就有 15.6 GB，每拼一块就复制整个字段的做法随块数和画幅平方增长。下面几处改动把常驻内存和总代价压下来；它们不改变任何物理量。

**低秩光。** RGB 场景经 Mallett 基还原是线性的：

```
Phi_b(x) = sum_r C_r(x) * Q_r,b ,     r = 1 … R    （RGB 场景 R = 3）
```

`LowRankLight` 只存系数 `coefficients`（`(H, W, R)`，可与输入 RGB 数组共享）和基 `basis`（`(R, B)`，每单位系数每波段的光子通量），从不生成 `(H, W, B)`。`project(weights)` 返回 `(H, W, M)`，计算为 `coefficients @ (basis @ weights)`；`window(rows, cols)` 只在需要时生成一个块的全谱 `Light`；`filtered(transmittance)` 只改基。`Light` 与 `LowRankLight` 都满足协议 `LightField`，`pipeline.expose` 接受任一种；`scene_light(..., low_rank=True)` 返回 `LowRankLight`。检验：`test_low_rank_light_window_and_project`、`test_low_rank_light_memory`、`test_low_rank_light_filtered`、`test_expose_accepts_low_rank_light`。

**字段存储。** `FieldStore(root, ram_threshold_bytes=256 MiB)`：大小超过阈值（严格大于）且 `root` 不为 None 的字段分配为 `np.memmap(mode="w+")`；`freeze` 把它刷盘并以 `mode="r"` 重新打开，交给 `EmulsionState`；其余字段留在内存。映射文件名是 `<序号>-<字段名>.dat`，存储内的名字必须唯一，`release` 删除文件。只读的 `np.memmap` 在 `_frozen.readonly_array` 里被直接共享而不复制（可写映射仍被复制，因为别处可能改写它）。均匀字段（`residual_dye`）用 1×1 数组的 `np.broadcast_to` 视图，零字节。检验：`test_fieldstore_memmap_readonly_shared`、`test_readonly_array_copies_writable_maps`、`test_fieldstore_threshold_is_strict`、`test_fieldstore_release_and_close`。

**拼接器取代重复 paste。** `FrameAssembler`（`FieldSpec(key, trailing, dtype)`）为每个输出字段一次性分配（经 `FieldStore`），`write(key, inner, values)` 把块直接写进内块区域，`finish()` 检查每个像素恰好被写过一次（重叠的写入当场报错），冻结并返回只读字段；所有块写入同一个广播值的字段仍是广播视图，不分配内存。总代价 O(像素数)。`EmulsionState.paste` 保留为公开 API，每次调用复制整个字段，流水线不再用它；`EmulsionState.drop(*keys)` 删除字段。检验：`test_assembler_each_pixel_once`、`test_assembler_uniform_fields_stay_broadcast`、`test_assembler_uses_store_memmap`、`test_assembler_linear_cost`（按时间比较，机器负载高时可能偶发失败）、`test_drop_fields`。

**规范块。** `blocks.block_grid` 给出固定在画幅原点的正方形块网格：网格只由画幅形状、块大小和晕边决定，与 `RunContext.tile_px`、进程数、调度无关；每个块（包括边缘块）的补边后形状相同，使 FFT 尺寸和块内归约的形状固定；`padded_window` 在画幅外补零。`run_blocks(fn, blocks, workers)` 按块的顺序返回结果，`workers > 1` 时用新生成（spawn）的进程，且 BLAS 设为单线程，所以跨块的求和在任意进程数下逐位相同。检验：`test_block_grid_tiles_frame_once`、`test_block_grid_anchored_at_origin`、`test_run_blocks_order_and_identity_across_workers`。

**分段融合。** `pipeline.process` 把相邻的、作用范围有限的步骤（`interaction_range_um` 为有限数）合成一段：对每个块，从输入状态裁出窗口，依次执行段内所有步骤，只把段的最终字段写进拼接器；段的晕边是各步作用范围之和。作用范围为 `None`（全幅耦合，如显影）的步骤单独成段，拿到整幅状态。`pipeline.segments(proc, model)` 返回分段结果。检验：`test_segments`、`test_segment_fusion_equals_unfused`、`test_segment_halo_is_sum_of_ranges`、`test_fused_segment_writes_to_scratch_dir`。

**曝光的内存。** 曝光字段 `exposure_volume`、`exposure_surface`（各 `(H, W, n_z)`）经 `FieldStore` 映射到 `RunContext.scratch_dir` 下。多进程时，卷积源经临时 `.npy` 文件传给工作进程，各块结果返回主进程再写入拼接器。检验：`test_expose_workers_with_scratch_dir`、`test_expose_bw_small_fields_stay_in_ram`；慢速测试 `test_expose_24mp_within_memory_budget` 用 24 MP 的低秩光检查曝光阶段的峰值内存（追踪到的内存加映射文件）在 8 GB 以内。

设计估算（尚未实测）：整个黑白链路在 24 MP 下常驻内存约 5 至 6 GB，其中显影输出约 4.0 GB（每像素 21 个 float64）以内存映射存放；显影已经实现（4.6），但整条链路的内存没有在 24 MP 上实测，这一估算不能当作已经达到的指标；实测过的只有小画幅端到端运行，其主进程常驻内存约 5 GB，超过它被要求的 3 GB 预算，`--memory-gb` 没有约束住主进程。

状态：`EmulsionState` 的 `fields` 是只读数组（可为内存映射或广播视图），不改变语义。`RunContext` 的新字段 `film_format`、`profile`、`workers`、`memory_budget_gb`、`scratch_dir` 已接入运行器与运行记录：`film_format` 与 `profile` 记入运行记录并计入 `recipe_hash`（二者会改变结果），`workers` 记入但不计入哈希，临时目录的路径不写进运行记录。每次运行在输出目录下建自己的临时子目录，结束时删除，`--keep-scratch` 保留。

### 4.6 显影动力学与反应–扩散引擎

代码：`chemistry/kinetics.py`（`resolve_kinetics`、`surface_state`、`cluster_hazards`、`silver_saturation`、`positive_part`、`arrhenius_factor`）、`develop/grid.py`（`column_grid`）、`develop/ensemble.py`（`film_column_model`、`run_ensemble`）、`develop/rosenbrock.py`（`ros2_step`、`factor_columns`）、`develop/lateral.py`（`lateral_diffuse`）、`develop/schedule.py`（`step_schedule`、`agitation_periods`）、`develop/tank.py`、`develop/prepass.py`（`exposure_histogram`、`tank_prepass`、`prepass_check`）、`develop/step.py`（`develop_bw`、`develop_strip`、`presoak_bw`）。

这一步做什么：对每根深度柱（`n_z` 个溶胀乳剂单元、1 个保护层单元、`n_l` 个液体边界层单元，顶端是充分混合的槽液）积分各组分的竖直扩散、化学显影、卤化银溶解、溶液物理显影和横向扩散，得到每档颗粒的显影分数。显影剂在乳剂层里被消耗、溴化物在其中积累，局部耗尽、补偿和邻接效应都来自这一步的输运，没有单独的经验公式。

**引发。** 团簇大小为 `n` 的颗粒按风险率 `h_n λ̃_z(t)` 引发；`Λ_z` 是 `λ̃_z` 的时间积分。每个单元存 `Λ_z`（引发时钟）、`D_z`（溶解的卤化银）和核 `G、H、Q`（见下）。

```
λ̃_z = Σ_i λ0_i A_i(T) θ_i exp(−|z_i| (u_gel √(I_ref/I) + u_X θ_X))      [s^-1]
h_0 = h_fog;  h_n = h_fog + exp(−u_LI (n_sat − n)) exp(−ζ_s [SO₃²⁻]_bulk / (1 mol/L))   (2 ≤ n < n_sat);  h_n = h_fog + (n / n_sat)^a  (n ≥ n_sat)
F_c,z = Σ_n p_c,z(n) (1 − exp(−h_n Λ_z)),   dΛ_z/dt = λ̃_z
```

**灰雾通道对所有颗粒都起作用。** 规格 2.4.2 只让没有潜影的颗粒走灰雾通道（`h_0 = h_fog`），带潜影的颗粒只走潜影通道。拟合出的 `h_fog` 在 0.1 到 0.2，高于 2 个和 3 个原子的中心的阶梯值（`u_LI ≈ 1.5` 时为 0.011 和 0.05），于是带小潜影的颗粒反而比未曝光的颗粒显影慢，模拟曲线在趾部以下随曝光先降约 0.01 再升。灰雾中心与潜影中心是同一颗粒上互相独立的两个引发通道，风险应当相加，所以现在 `n ≥ 1` 的各项都加上 `h_fog`，`h_n` 对 `n` 单调不减。

**风险随团簇尺寸上升。** 规格 2.4.2 让风险在 `n_sat` 处饱和（`h_n = 1`）。这样曝光充足的颗粒，诱导期不再随曝光缩短，模拟的一族特性曲线随显影时间近似整体平移；Kodak 的 Tri-X 配 D-76 曲线则是趾部随时间增长得比肩部快得多（6 到 12 分钟，净密度在 log H = −2.6 处增到 4.3 倍，在 +0.2 处 1.7 倍）。现在 `n ≥ n_sat` 时风险按 `(n / n_sat)^a` 继续上升，`a` 是 `latent.size_exponent`，对所有显影液共用、参与标定；`a = 2/3` 相当于风险正比于致密银团簇的表面积，`a = 0` 回到规格的饱和形式。`n` 取潜影表的尺寸节点（4.3），所以核的团簇下标是 `n ∈ {0, 2, …, n_cap − 1}` 加 13 个尺寸节点，`N_n = 17`（`a = 0` 时表不带尺寸，`N_n = 5`）。`h_fog` 仍以 `n_sat` 个原子的中心的风险为 1 计量，这个参考值现在是可显影中心里最小的，所以 `h_fog` 的上界由规格的 0.1 放宽到 1。

**吸附（竞争 Langmuir–Hinshelwood，加 ETA 周转）。** `a_i = α_i,act(pH) C_i` 是活性形态浓度；E 取电子传递剂，R 取再生剂（角色 `eta`、`regenerator`、`single`）：

```
Ξ = 1 + Σ_E K_E a_E (1 + Φ_E) + Σ_R K_R a_R + K_Br [Br⁻] + K_I [I⁻]
θ_i = K_i a_i / Ξ ,   θ_X = (K_Br [Br⁻] + K_I [I⁻]) / Ξ
Φ_E = k_et,E / (k_des,E + Σ_R k_reg,R a_R) ,   g_E = Σ_R k_reg,R a_R / (k_des,E + Σ_R k_reg,R a_R)
κ̃_z = Σ_i k_et,i θ_i ,   f_i = k_et,i θ_i / κ̃_z
```

每个速率常数在 `resolve_kinetics` 中已乘该显影剂的 Arrhenius 因子 `A_i(T) = exp(−(Ea_i/R)(1/T − 1/T_r))`，`T_r = 293.15 K`（20 °C，不是 pK 用的 25 °C）；`K_Br(T)` 按 `ΔH_Br = −45 kJ/mol` 的 van 't Hoff 律变化，`K_I = iodide_ratio · K_Br`。对各显影剂求和写成固定顺序的逐元素循环，不用 BLAS 归约，所以一根柱的结果与同批的其他柱、线程数和内存对齐无关。

**生长与成员方程。** 已引发颗粒一阶显影；对一档颗粒群体求和后封闭，并且对潜影分布 `p_c,z(n)` 线性，所以柱只积分按团簇大小分解的核，成员（感光条带的一级、图像的一个像素）的 `X、Y、P` 在结束与各快照时刻由核合成：

```
κ_c,z = (ℓ_ref S_c / V_c) κ̃_z ,   ℓ_ref = 1 um
dG/dt = κ_c,z (E_n,z − G),   dH/dt = 2 κ_c,z (G − H),   dQ/dt = k_pd n_c,z S_c G C_Ag(I),z / C_tot,z
X_c,z = Σ_n p_c,z(n) G_c,z,n ,   Y_c,z = Σ_n p_c,z(n) H_c,z,n ,   P_z = Σ_c Σ_n p_c,z(n) Q_c,z,n ,   E_n,z = 1 − exp(−h_n Λ_z)
```

单元的化学只依赖成员面积加权平均的 `p̄`，所以一个单元有多少成员都只积分它自己的 `3·K·n_z·N_n` 个核状态。

**反应速率、溶解与化学计量**（`⟨·⟩` 为成员面积加权平均，`C⁺` 为光滑正部）：

```
C⁺ = ½ (C + √(C² + ε_c²)),   ε_c = 1e-9 mol/L                           (positive_part)
R_dev  = Σ_c C_c,z ⟨κ_c,z (F_c,z − X_c,z)⟩
C_sat  = C_sat,ref ([SO₃²⁻]⁺/0.1 M)^ν_s (1 mM / √([Br⁻]⁺² + (1e-5 M)²))^ν_b   (silver_saturation)
R_diss = k_diss a_undev max(C_sat − C_Ag(I), 0) ,   R_pd = k_pd ⟨a_dev⟩ C_Ag(I) ,   R_e = R_dev + R_pd
r_i = f_i R_e ,   Q̇ = ½ (Σ_E g_E r_E + Σ_R r_R) ,   Ė_ox = ½ (1 − g_E) r_E
R_sulf = σ_R Q̇ + σ_E Ė_ox ,   σ = [SO₃²⁻] / ([SO₃²⁻] + c_s) ,   c_s = 1e-4 mol/L
```

| 组分 | 源项 |
|------|------|
| ETA | −Ė_ox |
| 再生剂 | −Q̇ |
| `sulfite` | −R_sulf − n_lig R_diss + n_lig R_pd |
| `bromide` | +(1 − x_I) R_dev + R_diss |
| `iodide` | +x_I R_dev |
| `silver` | +R_diss − R_pd |
| `toth` | +R_e − R_sulf |
| `D_z` | +R_diss |

溶解式里的 `max` 在 Jacobian 里用 softplus 平滑（宽度 `1e-3 C_sat`）。脱氢抗坏血酸水解不建模；溶解对颗粒剩余卤化银的削减不反馈到显影，只计入守恒账。剩余卤化银按 `m_coat − Σ银 − 已溶解` 结算；定步长解在接近完全显影时可以略微越过终点，亏空在涂银量的 2e-3 以内时记为 0，更大的亏空抛 `FloatingPointError`，不悄悄裁掉。

**输运。** 竖直方向是有限体积、界面用厚度加权调和平均的 `D`；凝胶单元的 `D_k,gel(t) = r_k D_k(T, I) s(t)`，`s(t) = 1 − exp(−t ln2 / T_½)`（预湿后 `s ≡ 1`）；`D_k(T, I)/D_w(T_r) = (T/T_r)(η(T_r)/η(T)) / (1 + b_η I)`（`diffusion_factor`）。明胶族只进入凝胶单元的 TOTH 平衡、不输运，因此 `T_gel n̄_gel(pH)` 是一个局部缓冲池，使 pH 前沿以 `D/(1 + β_gel/β_mob)` 推进。TOTH 的通量由可动形态合成，横向项作用在可动质子量 `TOTH_mob = TOTH − T_gel n̄_gel(pH)` 上。底面零通量，凝胶与液体之间分配系数取 1。静置期顶端在 `δ_max` 处取槽液值（狄利克雷）；搅动期狄利克雷面移到 `δ_agit`，上段液体单元取槽液值、库存计入槽，搅动结束时以槽液值为初值重新参与求解。搅动期由 `agitation_periods` 给出（`inversion`、`lift` 为周期，`rotary`、`continuous`、`tray` 为全程，`stand` 只有初始段）。

```
dC_k,bulk/dt = −1e-15 (A_film / V_tank) J̄_k(t)                          (tank_coefficient, advance_bulk)
```

**离散化。** 三个档位（`develop.grid.PROFILE_LEVELS`；颗粒档数 `models.bw.PROFILE_CLASSES`；时间表 `develop.step.PROFILE_SCHEDULES`）：

| 档位 | `n_z` | `n_l` | 液体比 `r_l` | 颗粒档数 `K` | 时间表（h0 s，比，h_max s） |
|------|-------|-------|--------------|--------------|----------------------------|
| `reference` | 8 | 16 | 1.25 | 12 | 自适应，在标定档表上细分 |
| `calibration` | 4 | 8 | 1.4 | 6 | 0.05，1.4，3.0 |
| `image` | 2 | 4 | 2.0 | 6 | 0.1，1.6，5.0 |

液体分两段，`[0, δ_agit]` 取 `n_l // 2` 个单元，`[δ_agit, δ_max]` 取其余，段内几何递增，所以 `δ_agit` 恰好是单元界面。时间步用 Strang 分裂 `L(h/2) C(h) L(h/2)`：`L` 是横向扩散，在余弦（`neumann`，图像块）、傅里叶（`periodic`，条带）或差模（`pair`，小信号 MTF 柱对）空间里精确推进 `exp(−D k² τ)`；`C` 是一步 ROS2（`γ = 1 + 1/√2`，W 方法，近似 Jacobian 也保持二阶），核用 Schur 补消去，柱用自顶向下的块三对角（block-Thomas）求解，稠密块用手写的带选主元高斯消去，逐元素、不调 BLAS，所以逐位与批大小无关。时间表在 0 与每次搅动开始处重启于 `h0`，在搅动结束、快照时刻和终点只截断步长、不重启（时间表本身对所有柱、成员、预计算和图像块共用）。浓度不保正：记录 `min C_k / s_k`（`s_k = max(c_k,bulk(0), 1 mM)`），不裁剪、不拒步（自适应参考档除外）。某一步若越出化学能表示的范围（pH 求解无解，或块分解奇异），引擎抛 `DevelopmentDiverged` 并写明是哪一步；这只在离任何可用显影液都很远的参数点出现，标定把它当作一次失败的模拟（见 4.12）。

**全幅与药液槽耦合。** 图像在固定 24 µm 的化学单元（`CHEM_CELL_UM`，与像素间距无关）上显影，`BLOCK_CELLS = 256` 个单元为一个规范块（内块边长 6144 µm，锚定在画幅原点），块的晕边取 `ceil(halo_um / 24 µm)` 个单元，`halo_um` 按 3σ 横向液体扩散、以 `4.6 δ_max` 封顶。槽液耗尽只依赖全幅平均源项，由曝光直方图近似：

```
s = log10 m̄,   m̄ = (1/n_z) Σ_z Σ_c w_c (V_c e_V,z + S_c e_S,z)      64 个等宽箱 + 零曝光箱 (m̄ < 1e-6)
65 列精确耦合到槽 → 槽液轨迹与 J̄_zero → 各图像块在该轨迹下显影并累加通量
δ = max_b |M_b(c') − M_b(c)| / (M_b(c) + 0.3 g/m²) ≤ 1e-3     (prepass_check，最多重算两次)
M = Σ_c silver_c + silver_physical
```

感光条带（`develop_strip`）每级一根柱、与槽精确耦合（`coupled_columns`），每级 1 cm² 胶片。输出和元数据见 4.13；`develop` 步骤注册为 `interaction_range_um=None`（流水线不分块），内部分块，结果与 `tile_px`、进程数无关。

参数（来源类别）：

| 符号 | 字段（`data/chemistry/kinetics.yaml` 或胶片/药液文件） | 类别 |
|------|----------------------------------------------------|------|
| `k_et`、`K_ads`、`λ0`、`k_des`、`k_reg`、`pK_pyr` | `agents.<类>.*` | fitted（先验区间）；现为 `assumed` 占位：`k_et` 0.05、`K_ads` 100、`λ0` 0.01、`k_des` 0.1、`k_reg` 100、`pka` 8.5 |
| `Ea`（米吐尔、HQ） | `agents.*.activation_energy` | literature 61.8、67.5 ± 10 kJ/mol（Sugai & Furuichi 1953，无界）；其余显影剂 assumed 65，不拟合 |
| `K_Br`、`ΔH_Br`、`K_I/K_Br` | `halides.*` | `K_Br` fitted（占位 300 L/mol）；`ΔH_Br` literature −45 kJ/mol（Herz 1980）；`K_I/K_Br` assumed 30 |
| `u_gel`、`u_X`、`u_LI`、`ζ_s` | `barriers.*`、`latent.u_li`、`solvent.latent_attrition` | fitted（占位 2、5、1、1）；`I_ref = 1 mol/L` assumed |
| `n_sat` | `latent.n_sat` | literature 5（Ohzeki 1996） |
| `k_diss`、`C_sat,ref`、`ν_s`、`k_pd` | `solvent.*` | fitted（占位 1e-4 µm/s、1e-3 mol/L、1.0、1e-4 µm/s） |
| `ν_b`、`n_lig`、`c_s` | `solvent.*` | assumed 0.4、2、1e-4 mol/L |
| `δ_max`、`δ_agit` | `transport.*` | fitted（占位 300、50 µm，先验 200–500、20–100） |
| `T_½`、`b_η`、`D_H`、`D_OH` | `transport.*` | assumed 20 s、0.125 L/mol、8130 与 4600 µm²/s |
| `g_OH`、`pK_gel`、`pH_gel,0` | `gelatin.*` | literature 4.8e-4 mol/g（Iwano）；assumed 10.5、5.5 |
| `h_fog`、`α_sw`、`L_oc` | 胶片 `development.fog_hazard_ratio`、`swelling_ratio`、保护层厚度 | `h_fog` fitted（占位 1e-3）；`α_sw` assumed 3；`L_oc` assumed 1 µm |
| `ℓ_ref`、`ε_c`、softplus 宽度 | 代码常数 | assumed 1 µm、1e-9 mol/L、`1e-3 C_sat` |

限制情形与测试：

| 测试 | 检验什么 |
|------|----------|
| `test_lh_fractional_order` | 只有对苯二酚、无溴时 `∂ln κ̃/∂ln C = 1 − θ` |
| `test_no_bromide_limit`、`test_saturating_bromide`、`test_bromide_restrains` | 无溴极限；溴饱和时卤化物覆盖率趋于 1；溴使显影变慢（柱内版本在 tests/develop 的 test_ensemble 文件里） |
| `test_superadditivity_emerges` | 米吐尔与 HQ 合用的速率大于单用之和（`k_reg > 0`） |
| `test_arrhenius_scaling`、`test_halide_adsorption_follows_van_t_hoff` | 温度律 |
| `test_cluster_cap_below_n_sat`、`test_hazards_monotone_in_cluster_size`、`test_a_small_latent_image_never_develops_slower_than_fog` | 引发风险率的阶梯结构；灰雾通道相加，风险对团簇尺寸单调不减 |
| `test_diffusion_into_slab`、`test_rosenbrock_second_order`、`test_rosenbrock_l_stable` | 积分器：有限厚度级数解、二阶、L 稳定 |
| `test_block_thomas_matches_dense_solve`、`test_block_thomas_batch_bit_identical` | 块三对角求解与批大小无关 |
| `test_lateral_cosine_mode_exact_neumann`、`test_lateral_mass_conserved`、`test_lateral_toth_gel_bound_protons_stay` | 横向扩散精确、守恒；明胶结合质子不动 |
| `test_silver_conservation`、`test_component_conservation`、`test_tank_mass_balance` | 银、各组分与槽的守恒（`≤ 1e-12` 量级的相对差，见下） |
| `test_gel_equilibrium_no_toth_flux`、`test_immobile_buffer_retards_ph_front` | 明胶缓冲不产生 TOTH 通量；pH 前沿被固定缓冲拖慢 |
| `test_zero_exposure_fog_only`、`test_long_development_limit`、`test_presoak_removes_delay` | 未曝光只有雾；长时间显影极限；预湿去掉延迟 |
| `test_dry_film_bromide_free_start` | 干膜、无溴显影液开始时无 NaN |
| `test_kernel_reduction_exact`、`test_member_schur_elimination_exact`、`test_ensemble_vectorisation` | 核合成与成员消去精确；批向量化逐位 |
| `test_develop_independent_of_tiling_and_workers`、`test_uniform_frame_matches_strip`、`test_halo_convergence` | 分块、进程数无关；均匀画幅与条带一致；晕边收敛 |
| `test_inversion_kodak_small_tank`、`test_lift_large_tank`、`test_condition_step_counts` | 搅动期与时间表的步数 |
| `test_tank_prepass_check`（strict xfail） | 全幅预计算，见第 5 节 |

`EmulsionState` 读写：见 4.13。

不物理之处：生长律取一阶，没有自催化；`ℓ_ref S/V` 的比表面积缩放是 `assumed`；每个组分一个扩散系数，不用 Nernst–Planck；分配系数取 1；溶解对颗粒库存无反馈；全幅槽液耦合用直方图预计算，边缘外溢的溴化物不在预计算里（见第 5 节）。

### 4.7 银像

代码：`imaging/silver.py`（`imaging_constants`、`covering_powers`、`developed_areas_um2`、`silver_density`、`transmittance_factors`、`product_density`）。

这一步做什么：把显影后每档的银量变成谱透射率和密度。N 个面积为 `a` 的不透明颗粒随机放置时 `T = exp(−N a)`（Nutting），按档求和，遮盖力 `CP` 随粒径下降：

```
CP_c = CP_ref (d_c / d_ref)^(−β_CP),   d_ref = 1 um                           [1/(g/m²)]
a_c  = ln10 · 1e12 · CP_c · m_Ag,c                                            [um²]
D_Ag = Σ_c CP_c silver_c + r_CP CP_ref silver_physical
T_b  = 10^−[ D_base,b + D_Ag n_Ag,b + CP_hal halide + D_dye,b residual_dye ],   n_Ag,b = 1
D_Π  = −log10( Σ_b Π_b T_b / Σ_b Π_b )
```

银与卤化银都是光谱中性，所以密度可以拆成"逐像素的银与卤化物项"加"光谱项（片基与残留染料）"，不生成 `(h, w, B)` 数组。部分显影颗粒的有效面积取 `a_c x`，即遮盖力在显影中不变（`assumed`）。

| 符号 | 字段 `emulsion.development.*` | 类别 |
|------|-------------------------------|------|
| `CP_ref` | `covering_power` | fitted（占位 0.6，区间 0.3–1.0） |
| `β_CP` | `covering_power_size_exponent` | assumed 0.5 |
| `r_CP` | `physical_covering_ratio` | assumed 0.5 |
| `CP_hal` | `halide_density` | assumed 0.3，只在定影不足时起作用 |
| `D_dye,b` | `dye_density` | assumed 0 |
| `D_base` 的灰染料（135 灰片基）、120 背涂层 | 片基层 `formats.<画幅>.grey_density`、`backing_density` | Tri-X 135 的灰染料 fitted（占位 0.10，区间 0–0.2），T-Max 取 assumed 0.10；背涂层 0.5 在冲洗中去除，不计 |
| `D_base` 的无银胶片密度 | 片基层 `clear_density` | fitted（占位 0.075，区间 0–0.15）；缺省 0 |

`D_base = clear_density + grey_density`（`Material.base_density`）。`clear_density` 是冲洗后不含银、不含灰染料的胶片本身的密度：两个空气界面的反射（折射率 1.5 时约 0.035）加片基和明胶，对所有画幅相同；它只进读出，不进曝光时的光传输（灰染料两处都进）。规格 2.5.2 没有这一项，所以 120 画幅的零曝光密度只能来自灰雾；Kodak 的 Tri-X 120 曲线左端在 6 至 12 分钟是 0.16 至 0.21，按显影时间外推到零约 0.11，纯灰雾给不出这个常数项。两种画幅的左端一起定出 `clear_density` 和 135 的灰染料密度，所以 Tri-X 两个都拟合，只有一种画幅参考曲线的 T-Max 100 只拟合 `clear_density`。标准扫描的反相规则里减去的片基密度同样是 `D_base`。

限制情形与测试：

| 测试 | 检验什么 |
|------|----------|
| `test_nutting_linear_in_silver` | 无颗粒噪声时 `D_Ag` 对银量线性 |
| `test_covering_power_area_identity` | `0.4343 Σ ν_c a_c X_c = Σ CP_c silver_c` |
| `test_covering_power_law` | `CP_c` 的尺寸律 |
| `test_transmittance_factorisation` | 中性介质下 `T_b` 与波段无关，视觉密度等于 Type 2 密度 |
| `test_product_density_independent_of_window` | 像素的值与窗口无关 |
| `test_base_density_adds_the_clear_film_to_the_grey_dye` | `D_base` 等于无银胶片密度加该画幅的灰染料密度 |

`EmulsionState` 读写：读 `emulsion/silver`、`silver_physical`、`halide`、`residual_dye` 与片基层；不写（返回数组）。不物理之处：`D_Ag` 最接近漫射密度，所有标定都在漫射视觉密度上进行；`CP_ref` 与涂银量只以乘积决定最大密度，涂银量还决定银浓度与耗尽，标定中可能不可辨识。

### 4.8 停显、定影、水洗、干燥

代码：`develop/post.py`（`stop_update`、`stop_bw`、`fix_bw`、`wash_bw`、`dry_bw`）。

四个逐点一阶步骤，`interaction_range_um = 0`，真实改变状态。停显：显影剂在 `τ_s` 内被中和，`κ(t) = κ_c,end e^(−t/τ_s)`，无新的引发（`F` 不变），以 `K(t) = κ_c,end τ_s (1 − e^(−t/τ_s))` 为自变量有闭式解：

```
X = F − (F − X₀) e^(−K)
Y = F − 2 (F − X₀) e^(−K) + (F − 2 X₀ + Y₀) e^(−2K)
κ_c,end = (ℓ_ref S_c / V_c) · growth_rate
halide       ← halide · exp(−t / (f_fix τ_fix))                    定影
residual_dye ← residual_dye · exp(−t / τ_dye)                       定影；水洗用 τ_dye,w
fixer_residual ← 1（定影）；fixer_residual ← fixer_residual · exp(−t / τ_w)（水洗）
```

| 常数 | 字段 | 类别 |
|------|------|------|
| `τ_s` | `stop-acetic`、`stop-water` 浴文件的 `neutralisation_time`（2 s、15 s） | assumed |
| `τ_fix`、`τ_dye` | `fixer-thiosulfate` 的 `clearing_time_constant`、`dye_removal_time`（20 s、60 s） | assumed |
| `τ_w`、`τ_dye,w` | `water` 的 `wash_time_constant`、`wash_dye_time_constant`（120 s、300 s） | assumed |
| `f_fix` | 胶片 `development.fixing_factor`（Tri-X 1、T-Max 2） | assumed |

这些常数没有任何参考数据，D1 不验证它们，只保证"缩短或跳过有相应后果"。测试：`test_stop_y_closed_form`（与数值积分一致）、`test_stop_limits`、`test_stop_extra_development_monotone`、`test_fix_closed_form`、`test_wash_closed_form`、`test_skip_fix_leaves_halide_density`、`test_post_steps_pointwise_tiling`、`test_dry_records_only`。

`EmulsionState` 读写：停显读 `silver`、`silver_m2`、`initiated`、`growth_rate`，写 `silver`、`silver_m2`，删 `growth_rate`；定影写 `halide`、`residual_dye`、`frame/fixer_residual`；水洗写 `frame/fixer_residual`、`residual_dye`；每步在 `meta["post"]`（按步骤顺序的元组）追加一条记录。不物理之处：停显增加的显影银不从 `halide` 里扣除，所以停显之后 `silver + halide` 不再等于涂银量（规格只改 `silver` 与 `silver_m2`）；`growth_rate` 是深度平均，闭式解在各深度 `κ̃_z` 不同时只是规格规定的近似。

### 4.9 颗粒：统计模式与显微镜模式

代码：`grain/statistical.py`（`statistical_transmittance`、`grain_statistics`、`counted_classes`、`epsilon_variance`、`aperture_bias`）、`grain/overlap.py`（`boolean_excess_variance`、`kappa`）、`grain/poisson.py`（`poisson_inverse`）；`micro/grains.py`（`place_grains`）、`micro/develop.py`（`develop_patch`、`develop_grains`）、`micro/render.py`（`render_coverage`）、`micro/measure.py`（`aperture_transmittances`、`micro_granularity`）。

**统计模式（全幅）。** 每像素每档（`A_pix = p²`，`X_c = silver_c/(1e12 m_Ag,c ν_c)`）：

```
μ_c = ν_c A_pix F_c ,   x̄_c = X_c / F_c ,   ⟨x²⟩_c = Y_c / F_c
φ = r_CP CP_ref silver_physical / Σ_c CP_c silver_c ,   q_c = a_c (1 + φ) x̄_c / A_pix
计数档（p ≥ 4 r_c，r_c = √(a_c/π)）：N_c ~ Poisson(μ_c)；其余是均值档，只取 exp(−μ_c q_c)
T_pix = Π_计数 (1 − q_c)^N_c · Π_均值 exp(−μ_c q_c) · (1 + ε_pix)，截断到 [0, 1]
Var_count = T̄² (exp(Σ_计数 μ_c q_c²) − 1)
Var_bool  = (T̄²/A_pix) ∫ (exp(γ_mix(τ)) − 1) 2π τ dτ ,   γ_mix = Σ_c ν_c F_c γ(τ; r̃_c) ,   r̃_c = √(a_c (1+φ) ⟨x²⟩_c^½ / π)
Var(ε) = max(Var_bool − Var_count, 0) / (T̄² + Var_count) ,   ε = √Var(ε) z
b_ap = 1.15 r̃_eff / D_ap
```

均值是 Nutting 均值 `T̄ = exp(−Σ μ_c q_c) = 10^(−D_Ag)`，与银像（4.7）和显微镜模式一致。`γ` 的积分用 48 点 Gauss–Legendre。泊松计数由 `poisson_inverse` 从每像素一个均匀数得到（`μ ≤ 30` 查累积分布，`μ > 30` 用 Cornish–Fisher 展开）；随机数流 `grain/emulsion/<c>`（`c` 从 0 起）给第 c 档，`grain/emulsion/overlap` 给 `z`，键为（种子、流名、绝对像素），所以结果与窗口、分块无关。物理银使 `q_c ≥ 1` 的计数档在该像素降为均值档（记入 `demoted_pixels`，随机数仍抽取以保持流不变）。

**显微镜模式。** 小块（`MAX_PATCH_UM = 2000`）内显式放置每颗颗粒：

1. `place_grains`：每档颗粒按泊松过程放置（面密度 `ν_c`，分数深度均匀），4 µm 的微格（`MICRO_CELL_UM`）里的颗粒只由（种子、档、微格行、列）决定，与块的原点和大小无关。
2. `develop_patch`：同一块上跑显影引擎（`run_ensemble(record_cells=...)`），记录各深度单元的两个累计量 `Λ_z(t)` 与 `K_z(t) = ∫ κ̃_z dt`，记录点之间用单调 PCHIP 插值。
3. `develop_grains`：每颗颗粒按潜影表抽团簇大小 `n`（流 `micro/cluster`），引发时刻由 `h_n Λ_z(t₀) = E`、`E ~ Exp(1)` 求出（流 `micro/initiation`），显影分数 `x = 1 − exp(−(ℓ_ref S_c/V_c)(K_z(T) − K_z(t₀)))`。
4. `render_coverage`：已显影颗粒是面积 `a_c x (1 + φ)` 的圆盘，重叠只算一次（布尔模型）；`aperture_transmittances` 默认用格林公式精确算孔径内的未覆盖面积，给定 `pitch_um` 时在栅格上渲染（默认栅距 `p_r = min(r_min/4, 0.05 µm)`）。

| 符号 | 来源 | 类别 |
|------|------|------|
| `ν_c`、`F_c`、`X_c`、`Y_c`、`a_c` | 前面各阶段 | 没有新的自由参数 |
| `COUNTED_RADIUS_FACTOR = 4`、`APERTURE_BIAS_COEFFICIENT = 1.15`、`APERTURE_BIAS_WARNING = 0.05` | `grain/statistical.py` | 1.15 来自常半径的数值核对；其余是规格的约定，assumed |
| `DEFAULT_APERTURE_UM = 48` | `micro/measure.py` | literature（Kodak RMS 颗粒度定义的孔径） |

限制情形与测试：

| 测试 | 检验什么 |
|------|----------|
| `test_poisson_sampler_moments`、`test_poisson_sampler_deterministic` | 泊松逆变换的矩与可重复性 |
| `test_statistical_mean_is_nutting` | 均匀区平均透射等于 Nutting 值（含物理银） |
| `test_overlap_kappa_table`、`test_kappa_gauss_legendre_digits` | 常半径下复现 `κ(D)` 表（1.055、1.18、1.34、1.89、2.86、4.66） |
| `test_siedentopf_limit` | `D → 0` 时 `Var_bool/Var_Siedentopf → 1`；`test_siedentopf_limit_d001_tolerance` 为 strict xfail（第 5 节） |
| `test_statistical_tiling_invariance`、`test_statistical_independent_of_alignment`、`test_demotion_tiling_invariance` | 分块、对齐无关 |
| `test_micro_deterministic`、`test_patch_is_a_union_of_sub_patches` | 显微块的颗粒与原点、分块无关 |
| `test_per_grain_statistics_reproduce_ensemble_moments` | 逐颗粒统计复现集合矩 `F、X、Y` |
| `test_micro_mean_density_matches_nutting`、`test_micro_constant_radius_kappa` | 显微镜模式的均值与方差 |
| `test_micro_vs_statistical_granularity_test_kinetics` | 两种模式颗粒度之比；见第 5 节 |

`EmulsionState` 读写：统计模式读 `silver`、`initiated`、`silver_m2`、`silver_physical`，不写字段，在读出结果的 `meta["grain"]` 里记 `mean_only_classes`、`b_ap`、`effective_radius_um`、`aperture_um`、`truncated_fraction`、`truncated_pixels`、`pixels`、`demoted_pixels`；显微镜模式读同样的字段与潜影表，不写状态。不物理之处：`Var_bool` 是"大像素"极限，像素与盘可比时单个像素方差偏高、像素间相关不表示；`ε_pix` 补上计数漏掉的方差；显影分数分布取"已引发颗粒的两个矩"；显微镜模式的跨模式对照目前只在替换的动力学常数下通过。

### 4.10 读出与标准扫描

代码：`readout/densitometer.py`（`read_visual`、`read_type2`、`read_silver_density`、`aperture_average`）、`readout/products.py`（`visual_product`、`type2_product`、`scan_product`）、`readout/scan.py`（`read_scan`、`scan_inversion`、`base_density`）。

漫射透射密度按光谱乘积加权，`D_Π = −log10(Σ_b Π_b T_b / Σ_b Π_b)`：

| 设备 | `Π_b` | 类别 |
|------|-------|------|
| `densitometer_visual` | CIE 光源 A × CIE 1931 `ȳ` | literature |
| `densitometer_type2` | `10^P(λ_b)`，`P` 是过 ISO 5-3 表 2 五个锚点（360 nm 4.280、400 nm 4.916、430 nm 5.000、500 nm 3.993、540 nm 1.0）的 log 空间单调三次插值，`[380, 540] nm` 以外为 0 | 锚点 literature，插值 assumed |
| `scan_standard` | CIE D50 × `ȳ` | assumed（固定约定） |
| `silver_density` | 直接返回 `D_Ag` | 诊断 |

`aperture_um`（`None`：逐像素）给定时先对透射做圆孔平均再取对数，画幅边缘只计画幅内的像素；`grain=True` 用统计模式（4.9）而不是均值透射（密度计缺省 `False`，扫描缺省 `True`）。读出按 256 行分块，像素值与块无关。标准扫描的反相规则固定，对所有胶片和显影液相同，不随图像自适应：

```
D_net = D_scan − D_g(format)                         只减片基，不减灰雾
Y_out = 0.18 · 10^((D_net − D_ref) / G_ref),   G_ref = 0.56,   D_ref = 0.10 + G_ref log10(10/0.8) = 0.714
RGB = (Y_out, Y_out, Y_out)，线性 sRGB，交给 write_png16 截断到 [0, 1]
```

`D_ref` 的来历：ISO 速度点在基雾以上 0.10，平均测光的胶片面曝光量是 `10/S`、速度点曝光量是 `0.8/S`，以 Kodak 的目标 CI 0.56 从速度点外推（`assumed`）。不透明像素（`D_scan = inf`）或溢出的像素取 `Y_out = 1`。

测试：`test_visual_product_matches_iso_anchors`（log10(A·ȳ) 与 CAL 的 ISO 表值之差 ≤ 0.002）、`test_type2_anchors`、`test_neutral_film_equal_densities`、`test_aperture_average_on_transmittance`、`test_scan_inversion_fixed_point`（`D_net = D_ref` 时 `Y_out = 0.18`）、`test_scan_inversion_gradient_and_opaque`、`test_scan_is_seeded`。

`EmulsionState` 读写：读 `emulsion/silver` 等显影后字段、`frame/` 与 `meta["exposure"]["film_format"]`；不写状态，返回 `Readout`。不物理之处：几何是理想漫射（不模拟乳白玻璃的互反射）；银、片基、残留染料都按光谱中性处理，所以 Type 2 与视觉密度在模型里相等；扫描的反相规则是约定，不是任何扫描仪的真实响应。

### 4.11 虚拟感光仪与指标

代码：`validate/sensitometer.py`（`sensitometric_strip`、`sensitometric_batch`、`exposure_for_net_density`、`wedge_log_h`、`sensitometric_spectrum`、`lens_transmittance`）、`validate/conditions.py`（`Condition`）、`validate/metrics.py`（`iso_speed`、`average_gradient`、`contrast_index`、`chord_contrast_index`、`time_to_ci`、`ci_at_times`、`rms_granularity`、`mtf_effective_exposure`、`reciprocity`、`spectral_sensitivity`）。

**感光仪。** 光源是 ISO 感光测定日光 `S_b = D55_b τ_lens(λ_b)`（`τ_lens` 用 PCHIP 过 ISO 7589 的锚点，350 nm 0、380 nm 0.42、400 nm 0.74、440 nm 0.94、460–640 nm 0.97、690 nm 0.94，锚点 literature、插值 assumed），归一到 `Σ S ȳ = 1`；`1 lux·s` 的光子数 `N_b = 1e-12/683 · S_b/E_b`。曝光时间 1/50 s（`assumed`，F-9 的唯一明示值）；光楔 `log H` 等距 0.15（`WEDGE_STEP`），范围为参考曲线最左与最右点各外延 0.3，无参考时 `[−4, 1]`，外加一个零曝光片；每级一根深度柱、没有横向，光晕按未截断的 `f_H` 计；每级 1 cm² 胶片（`STEP_AREA_CM2`），全部级在一次与槽耦合的运行里显影，在每个显影时间取快照，分别接停显、定影、水洗，读均值视觉与 Type 2 密度（不加颗粒）。温度用 Kodak 原表 °F 的精确换算。求给定净密度的曝光（`solve_net_density`，颗粒度与 MTF 的工作点用它）先在缺省光楔 `[−4, 1]` 上夹住目标再做 4 次割线迭代；缺省光楔够不到的目标改用长光楔 `WEDGE_LONG = [−4, 3]` 再求一次（T-Max 100 在 D-76 390 s 下缺省光楔只到净密度 1.90，跨模式测试要 2.0），缺省光楔够得到的目标数值不变。

**指标**（曲线一律用一条单调 PCHIP 插值）：

```
D_min* = D_ref(x_left)，两侧在同一 x_left 取值（与 Kodak 曲线比较时）；CI(t) 与时间表用零曝光片
ISO 速度：D_bf + 0.10 处得 log H_m；ΔD = D(log H_m + 1.30) − D(log H_m)；显影系列上插值到 ΔD = 0.80
        S = 0.80/H_m ,  G_ISO = ΔD / 1.30
CI（Kodak H-740）：C = (x_C, D_min)；P₁、P₂ 是曲线上到 C 距离 0.2、2.2 的点；
        求 x_C 使 atan2(D₁−D_min, x₁−x_C) = atan2(D₂−D_min, x₂−x_C)（brentq）；CI = (D₂−D₁)/(x₂−x₁)
RMS 颗粒度 = 1000 σ_D（净密度 1.0、48 µm 孔径）
MTF：H(x) = H₀(1 + m cos 2πx/Λ)，m = 0.4，由有效曝光反查；MTF = 100 (a₁/a₀)/m
        标定中用小信号柱对：MTF(ν) = 100 (D_a − D_b)(ν) / (D_a0 − D_b0)，ε = 1e-3
倒易律：Δstops = log2(H(t)/H(t_ref)),  t_ref = 1/100 s
        H(t) 在该行的 Kodak 显影修正下求：显影时间 t_dev (1 + Δ%/100)（`development_percent`）；
        H(t_ref) 在标准显影下求；修正时间的割线与 H(t) 用同一显影；Δ% = 0 时与原定义逐位相同
        标定只读 Δstops（`development_change=False`），不模拟显影时间变化那一列的 CI 序列
光谱感光度：log S = −log10 E_b，E_b = N_b (h c/λ_b) 1e7 1e8 [erg/cm²]
```

**倒易律的显影修正。** Kodak 把曝光修正与显影修正作为一条处方印出（Tri-X：1e-5 … 100 s 依次 +20、+15、+10、0、0、−10、−20、−30 %；T-Max 100 没有显影列），所以每个光圈行在自己那一行的显影修正下模拟（`Observation.development_percent`，由 `tables.yaml` 的 `development_change_percent` 读入）。显影修正项本身仍是内部检查，这里只借用它的数值作为条件。标定（`_reciprocity_group`）与验证报告传入同一组百分比；报告的"倒易律与 Kodak 表"一节与 `csv/reciprocity.csv` 并列评分值（配对显影）与标准显影下的档数（只供参考），并注明每行用的显影修正。

无法计算的指标（曲线过短或过平、夹不住 `ΔD = 0.80`、失败的条带）返回 NaN，并经 `*_detail` 版本给出原因，从不抛出；格式错误的输入抛 `ValueError`。`exposure_for_net_density` 用固定四次割线迭代求给定净密度的曝光（不按容差提前停止，保证光滑）。颗粒度的拟合目标用统计模式的期望值而不是抽样值（抽样值对参数分段为常数）。

| 常数 | 值 | 类别 |
|------|----|------|
| `ISO_SPEED_POINT_RISE`、`ISO_LOG_H_RANGE`、`ISO_DELTA_D` | 0.1、1.3、0.8 | literature（ISO 6:1993） |
| `CI_INNER`、`CI_OUTER`、`CHORD_RISE`、`CHORD_LENGTH` | 0.2、2.2、0.1、2.0 | literature（Kodak H-740；弦近似为交叉检查） |
| `MTF_PERIOD_COLUMNS`、`MTF_EPSILON` | 32、1e-3 | assumed |
| `RECIPROCITY_REFERENCE_S` | 0.01 s | literature（Kodak 参考表在 1/1000–1/10 s 内无修正） |
| 罐体积、光晕返回 | 流程与罐文件 | assumed |

测试：`test_iso_speed_on_kodak_tri_x`、`test_ci_straight_line`、`test_ci_matches_report_on_tmax_d76`、`test_ci_nan_on_short_curve`、`test_dmin_star_same_operator`、`test_time_to_ci_interpolates_monotone_series`、`test_mtf_linear_system`、`test_mtf_periodic_exact`、`test_mtf_small_signal_limit`、`test_exposure_solve_target_independent`、`test_reciprocity_zero_stops_at_reference`、`test_reciprocity_paired_development`、`test_spectral_sensitivity_follows_dye_bands`、`test_strip_monotone_in_exposure`、`test_zero_patch_is_base_plus_fog`、`test_smoke_tri_x_d76_training_strip`。`test_granularity_expected_vs_sampled` 与 `test_mtf_small_signal_vs_periodic` 的情况见第 5 节。

不物理之处：在标定前的先验值下 Tri-X 配 D-76 的光楔最高净密度约 0.013，净密度 0.1、0.8、1.0 的目标够不到，需要这些密度的指标（ISO 速度、颗粒度、MTF 的 `H₀`）返回 NaN。

### 4.12 标定与验证状态

代码：`calibrate/parameters.py`（`parameter_specs`、`LibraryOverlay`）、`calibrate/objective.py`（`Objective`、`residuals`、`SensitometerSimulator`）、`calibrate/fit.py`（`calibrate`、`run_stage`、`fit_stage`）、`calibrate/identifiability.py`（`weighted_svd`、`loose_parameters`、`prior_dominated`、`profile_likelihood`）、`calibrate/writeback.py`（`write_back`）；`validate/splits.py`（`classify`、`build_registry`、`TrainingLibrary`、`LeakageError`）、`validate/reference.py`（`training_observations`、`within_check_observations`、`held_out_observations`）、`validate/report.py`（`validation_report`、`THRESHOLDS`）。

**训练、内部检查与留出。** 每个参考文件、表格行与子项有 id，`classify` 按显式规则把它归入四类之一（`TRAINING`、`WITHIN_CHECKS`、`HELD_OUT`、`UNUSED`），规则未覆盖的 id 抛 `KeyError`。训练读参考数据只通过 `TrainingLibrary`，任何非训练条目到达训练路径抛 `LeakageError`（`assert_trainable`）；留出观测的 `sigma = NaN`、`in_objective = False`，只在冻结的标定记录上评分。训练组合：Tri-X × D-76、XTOL、HC-110、T-MAX 显影液，T-Max 100 × D-76；留出组合：T-Max 100 × XTOL、HC-110、T-MAX 显影液；Rodinal、`hc-110-2019`、`d-76-published` 与两种胶片的组合仅预测，无参考数据。

**残差与权重**（`sim` 与 `ref` 为模拟值与参考值）：

```
r = √w (sim − ref)/σ                     数据行
σ_密度 = 0.025 √(15/6)（精确 0.03953），D < D_min*+0.1 的点权重 0.5
σ_CI = √(0.025² + σ_floor²) √(5/3)，σ_floor：Tri-X 0，T-Max 100 由两条训练 CSV 算出（约 0.018）
r_先验 = (θ − μ)/τ，r_罚 = max(0, A_550 − 0.6, 0.2 − A_550)/0.02，以及 d_50 = AR t_g 的 [0.6, 1.5] µm 单侧罚（尺度 0.02 µm）
非有限的模拟值取有界罚值 0.5/σ 并计数（n_penalised）
```

显影在某个参数点发散（`DevelopmentDiverged`）时，那一条条带的全部模拟值记为 NaN，于是按上式受罚，优化器退回去；其他错误照常中断。

参数变换：正的尺度参数用 `log10`，`(0, 1)` 内的分数用 `logit`，其余线性（`logit` 的两端取有限值：0 与 1 分别对应 `logit(1e-9)` 与 `logit(1 − 1e-9)`，拟合最多走到离端点 1e-9 处；否则顶到端点的拟合会写出恰为 0 或 1 的值，后面的阶段读不回来）；雅可比是步长 `1e-3`（变换单位）的两点差分，每列只重算读到该参数的观测：胶片参数只到该胶片的观测，药液配料量只到该药液，某一类显影剂的常数（`agents.<类>.*`）只到含这类显影剂的药液及其 pH 锚点（D-76 是米吐尔与对苯二酚，T-MAX 与 HC-110 是对苯二酚与吡唑烷酮类，XTOL 是吡唑烷酮类与抗坏血酸盐；一种药液里没有的显影剂，它的常数进不了这种药液的任何算式），其余动力学常数到全部观测。分阶段拟合（`scipy.optimize.least_squares`，TRF，`x_scale="jac"`，多起点用 Sobol 序列，探索用 `soft_l1`、精修用线性损失以保持 χ² 的含义）：

| 阶段 | 内容 |
|------|------|
| A | 11 个 pH 锚点拟合 3 个活度修正、3 个配料量与比色偏移。胺类活度修正按 §7.5 固定为 0，见[实测比较](research/d1/stage-a.md) |
| B | 每种胶片的光谱形状 |
| C | 每种胶片的胶片块（D-76 曲线、MTF 尾段、倒易律拟合行、T-Max 颗粒度 8） |
| D | 化学块与药液干扰参数，用全部训练组合，另加两种胶片的 D-76 MTF 尾段（邻接效应的幅度由化学量决定，所以化学块也要看到它） |
| E | C 与 D 的块坐标迭代，直到参数变化 < 0.1σ 且 χ² 相对变化 < 1e-3（最多 5 轮） |
| F | 可辨识性（加权 SVD、先验主导规则、剖面似然）；不可辨识或先验主导的参数固定在阶段 E 的值并标 `assumed`，重做 E |
| G | `write_back`（命令行 `atlas write-back`）写回数据文件并保存标定记录；训练报告交所有者确认阈值后，`freeze_record`（`atlas freeze`）冻结记录 |

可辨识性规则：加权雅可比 `W^(1/2) J` 的奇异值比 < 1e-3 的方向上分量 > 0.3 的参数为松散，数据标准差 `σ_data` 算出来不是有限值的参数也算松散；`σ_data > 0.5 τ_prior` 为先验主导；剖面似然 `Δχ² = 3.84`。阶段 F 固定参数并重做 E 之后的第二次分析只重算阶段 C 与 D 的块（E 只拟合这两类块，A 与 B 的值没有动，沿用第一次的结果）；重算的块在记录里的 θ、σ、奇异值、s²、χ² 与各项计数都取第二次分析的值，松散标记取两次的并集。写回时可辨识且非先验主导的参数标 `source: fitted`、写值与 `fit` 记录，否则标 `assumed`；`delta_cc` 不写回，`s_abs` 并入 `alpha0` 与染料带振幅，T-Max 的纵横比写成 `grain.mean_diameter = AR · grain.thickness`；每个改过的文件重新加载检查，失败则全部恢复；`atlas calibrate` 已经写在 `data/calibration/<run_id>.yaml` 的记录也在恢复之列（写回失败不会删掉它）。

**正态先验在写回后保留。** 写回前，正态先验以数据文件里的 `value` 为中心、`uncertainty` 为宽度。写回把这两个字段换成拟合值与拟合的不确定度，所以同时把原来的中心与宽度存进 `prior_mean`、`prior_sd`；`parameter_specs` 见到这两个字段就用它们。这样从写回后的文件再标定一次，先验不变。

**进程池与热启动。** `workers > 1` 时一次标定只开一个进程池（`worker_pool`），基点与雅可比各列的模拟都在池里算，每条条带一个任务，按上次耗时从长到短派发，结果按观测序号放回，与单进程逐位相同。`calibrate(..., start=...)`（命令行 `--start 文件`）是热启动：给定的值盖在数据文件之上作为每个拟合的起点，不再做多起点；先验仍取数据文件里的值。记录里写明每个拟合从哪里出发（`start_sampler: given`、`start_given`），没有被本次任何阶段拟合的给定值另记一条说明，因为写回不会写它们。阶段 E 里某一块的参数若已被阶段 F 全部固定，这一块跳过。迭代与轮次的预算可以在命令行缩小：`--explore-iterations`（默认 10）、`--refine-iterations`（默认 20）、`--max-rounds`（阶段 E，默认 5）、`--bc-rounds`（阶段 B 与 C 交替的次数，默认 2）、`--profile-limits`（阶段 F 的剖面似然个数，化学块与每个胶片块，默认 `4,6`）、`--profile-points`（默认 8）；默认值是规格 7.3 到 7.5 的预算，实际用的值写在记录每个阶段的 `optimizer` 里；与规格不同的预算另在记录的 `notes` 里写一条（`budget other than that of spec D1 7.3 to 7.5: ...`）。标定记录要到整次运行结束才写出；`calibrate(..., checkpoint=...)`（命令行 `--checkpoint 文件`）在阶段 A 到 E 的每一个拟合结束后，把此刻全部参数的值（`checkpoint_values`：已拟合的取拟合值，其余取起始值或数据文件的值）按 `--start` 能读的格式写进该文件（先写临时文件再改名，不会留下半个文件），运行中断时可以从最后一个检查点重新开始。检查点不是标定记录，不能写回。

**状态。** 每个胶片×显影液组合在该层级（训练或留出）的全部适用指标（`PAIR_METRICS`）在预注册阈值（`THRESHOLDS`）内才是 `validated`：

| 状态 | 规则 |
|------|------|
| `validated` | 至少一个指标得分，且无指标未通过 |
| `failed` | 有参考数据，且任一适用指标超出阈值或算不出（NaN 判失败，不跳过） |
| `predicted` | 层级为 `predicted`，没有参考数据 |
| `not_scored` | 没有任何指标得分；报告里按失败写入记录，不会被当成通过 |

训练组合的 `validated` 写作"validated（训练拟合）"，留出组合写作"validated（预测）"。预注册阈值（训练 / 留出）：密度 RMS 0.03 / 0.06（T-Max × T-MAX 显影液）、最大误差 0.08 / 0.15、`log H_m*` 0.05 / 0.10、CI RMS 0.03 与最大 0.05（训练）、每点 0.07（留出）、T-Max 颗粒度 `|G − 8| ≤ 1`、MTF 尾段 RMS ≤ 3 个百分点、光谱形状 RMS ≤ 0.05 log S、倒易律拟合行 ≤ ⅓ 档（只列代码里的 `THRESHOLDS`，这些是暂定值，要在第一份训练报告之后、冻结之前由所有者确认）。留出评估只做一次：`validation_report(..., held_out=True)` 要求标定记录 `frozen: true`，其注册表、阈值与指标代码的哈希（`registry_sha256`、`thresholds_sha256`、`metrics_code_sha256`）与提交都与当前检出一致且工作树干净，否则抛 `FreezeError`；评估后记录标 `held_out_evaluated`。

**冻结。** `freeze_record`（`atlas freeze`）要求工作树干净且已提交、记录里没有被罚的残差、记录里的值就是数据文件里的值（即已经写回），然后把 8.3 的阈值与组合–指标表、注册表哈希、指标代码哈希和当前提交写进记录并置 `frozen: true`。所有者对阈值的确认与跨模式测试在这一步之前，代码不检查。规格 8.4 第 4 步要求留出评估时"提交与记录一致、工作树干净"，但记录文件本身就在仓库里：冻结改写它，留出评估之后又改写它一次，它不可能属于它自己写明的那个提交。所以这两项检查都不计记录文件本身：工作树里除这份记录外没有改动，并且当前提交要么就是记录写明的提交，要么与它相比只有这份记录不同（`_git_state(ignore)`、`_changed_since`）。代码、数据和其他一切仍须与冻结时逐文件相同。这是对规格的修改。

测试：`test_split_registry_complete`、`test_classify_rejects_unregistered_ids`、`test_assert_trainable`、`test_training_library_filters_held_out`、`test_calibration_loader_refuses_held_out`、`test_held_out_requires_frozen_record`、`test_density_sigma_and_weights`、`test_ci_sigma`、`test_residuals_always_finite`、`test_forward_model_smooth`、`test_jacobian_matches_central_difference`、`test_stage_counts_match_spec`、`test_prior_dominated_rule`、`test_loose_parameters_rule`、`test_sigma_infinite_on_a_null_direction`、`test_writeback_marks_fitted`、`test_writeback_restores_files_on_failure`、`test_synthetic_recovery`、`test_pair_status_rule`、`test_nan_metric_fails_pair`、`test_held_out_refuses_mismatched_freeze`、`test_held_out_evaluates_once_and_marks_record`、`test_git_state_leaves_the_record_out`、`test_changed_since_leaves_the_record_out`、`test_check_freeze_accepts_a_later_commit_of_the_record_alone`、`test_freeze_record_writes_thresholds_hashes_and_commit`、`test_freeze_record_refusals_leave_the_record_open`。

`EmulsionState` 读写：不读不写状态；标定通过 `LibraryOverlay` 在内存里覆盖参数，不写磁盘，直到 `write_back`。

不物理之处：整套流程在这份文档写作时从未对真实数据跑过，见第 5 节；Carlton & Crabtree 的六个比色 pH 读数共用一个偏移，XTOL A 部分按 850 mL 单独计算，拟合时取 σ = 0.30。两种拟合下成品 D-76 和 XTOL 原液的 pH 偏差都超过 2σ；`PAIR_METRICS` 还没有按参考数据能否夹住 `ΔD = 0.80` 剪枝；MTF "尾段"按规则在数字化曲线上算出约 24（Tri-X）与约 50 c/mm（T-Max），规格正文写的是约 10 与 19 c/mm，代码按规则走。

**测试用的数据根。** 测试集不直接读 `data/` 里会被标定改写的值。`tests/conftest.py` 在会话开始时把 `data/` 拷到临时目录（不带 `calibration/`），再用 `tests/prior_data/` 里的六个文件（`chemistry/kinetics.yaml`、三种带拟合配料量的显影液、两种胶片；内容是任何标定之前的状态）覆盖同名文件，并把这个目录设为 `$DARKROOM_ATLAS_DATA`。这样检验机理的测试钉住的数字不随每次重新标定而变。检查数据文件本身的测试（`tests/data`，写回前后两种状态都成立）、跨模式闸门和 `test_packaged_film_develops_a_strip` 用 `packaged_root` 夹具读现在的 `data/`。胶片或显影液文件的结构改动要同时改 `tests/prior_data/` 里的对应文件。

### 4.13 各阶段读写的状态字段

| 阶段 | 读 | 写 |
|------|----|----|
| 颗粒分档（4.1） | 乳剂层参数 | 无（返回 `SizeClasses`） |
| 曝光（4.2） | `LightField`、材料 | `emulsion/exposure_volume`、`emulsion/exposure_surface`、`emulsion/residual_dye`、`meta["exposure"]` |
| 潜影（4.3） | 无（显影时由曝光字段与 `meta["exposure"]["time_s"]` 现算） | 无（返回 `LatentTable`） |
| 药液化学（4.4） | 药液、物种表、动力学文件 | 无（返回 `WorkingSolution`） |
| 预湿（4.6） | 无 | `frame/presoaked`（广播） |
| 显影（4.6） | `emulsion/exposure_volume`、`emulsion/exposure_surface`、`frame/presoaked`（缺省按干膜）、`meta["exposure"]` | `emulsion/silver`、`emulsion/initiated`、`emulsion/silver_m2`（`(H, W, K)`）、`emulsion/silver_physical`、`emulsion/halide`、`emulsion/growth_rate`（`(H, W)`）、`meta["develop"]`；删除并释放两个曝光字段 |
| 银像（4.7） | `silver`、`silver_physical`、`halide`、`residual_dye`、片基层 | 无（返回密度、透射率） |
| 停显（4.8） | `silver`、`silver_m2`、`initiated`、`growth_rate` | `silver`、`silver_m2`、`meta["post"]`；删除 `growth_rate` |
| 定影（4.8） | `halide`、`residual_dye` | `halide`、`residual_dye`、`frame/fixer_residual`、`meta["post"]` |
| 水洗（4.8） | `residual_dye`、`frame/fixer_residual`（若有） | `frame/fixer_residual`、`residual_dye`、`meta["post"]` |
| 干燥（4.8） | 无 | `meta["post"]` |
| 颗粒、读出、扫描（4.9、4.10） | 显影后的 `emulsion/*` 字段、`meta["exposure"]["film_format"]` | 无（返回 `Readout`，统计模式的记录在 `Readout.meta["grain"]`） |
| 感光仪、指标、标定、验证（4.11、4.12） | 材料与药液文件、参考数据（训练视图） | 无（只在 `write_back` 时写数据文件与标定记录） |

## 5 已知的不物理之处

- **RGB → 光谱的还原**。一组 RGB 值对应无穷多种光谱（同色异谱），原始场景是哪一种已经无从得知；基光谱法为每种颜色挑了一条平滑的光谱。胶片的光谱敏感度与人眼不同，所以真实场景里两种看上去一样、光谱不同的颜色，在胶片上可能不一样，这一点模拟不出来。直接输入光谱图像可以绕开这一步。
- **8 位输入**。8 位 sRGB/JPEG 已经被裁切和压缩到六七档亮度，负片的宽容度和高光表现体现不出来。
- **超出 1 的场景值**。场景线性数据里高于 1 的值按"反射率大于 1"处理，相当于光源或镜面高光，光谱形状仍由基光谱决定。
- **乳剂配方是商业机密**（D1 起）。胶片参数是对着手册曲线标定出来的。
- **部分专有显影液的配方是推算值**（D1 起）。
- **显影动力学常数大部分是标定值**（D1 起）。模型的结构是物理的，常数的可信度靠"保留组合"的预测误差来衡量：这些组合从不参与标定，只用来检验。

D1 已实现模块里的不物理之处（章节号指第 4 节）：

- **所有 `fitted` 参数现在都没有被拟合**（4.1 至 4.3）。颗粒分布、吸收、散射、PSF、潜影的参数只有先验区间；`data/films/kodak/` 里的 `bw-mechanistic` 文件只带 `assumed` 的起始值。D1 的测试用的是 `tests/fixtures/` 里的值，检验方程与代码一致，不检验与任何胶片的符合程度。
- **涂布银量没有一手数据**（4.1）。它不只与遮盖力以乘积进入最大密度，还决定每档的银浓度、单位密度释放的溴离子与消耗的显影剂；标定时若不可辨识，它的误差会被别的常数吸收。
- **颗粒群体的简化**（4.1）：对数正态加 ±3σ 截断；颗粒在深度上均匀分布；每档一个代表直径；不区分立方与球。
- **乳剂光学**（4.2）：两流近似，准直光入射后立即视为漫射；PSF 与深度、波长无关；光晕只算一次返回，片基灰染和背涂层视为中性，135 的灰染密度 0.10 与 120 的背涂层密度 0.5 是假设（对"135 与 120 的基雾差"的解释未核实）；明胶折射率未核实；Tri-X 的光谱、MTF 与颗粒度数据来自旧乳剂；吸收的绝对水平与潜影效率只以乘积进入模型，要靠层吸收率的约束与深度效应才能区分。核按一个微小的截断尾量截短（晕核 0.1 %，PSF 0.01 %）。
- **潜影链**（4.3）：高照度失效来自 `q1 = 1/(1 + nu tau_i)` 这个平均场式的估计闭合，不是由位点状态推出的，`nu tau_i → ∞` 时失效饱和在 `m` 的 `S_eff − 1` 倍，短于约 1e-5 s 的曝光不再继续失效；`tau_i`、`sigma_tau` 没有一手测量；显影前团簇不衰退；曝光温度固定为 23 °C；效率把多个微观步骤合成一个数；`sigma_tau` 较大时 9 个 Gauss–Hermite 节点不够收敛（`test_gauss_hermite_converged` 预期失败，见 4.3）。
- **药液化学**（4.4）：SIT 的 `A(T)`、`b`、pK_w 是回忆的标准值；四个 Δε 现在是占位值 0，将来只由约 11 个 pH 锚点拟合，缓冲容量对活度很敏感；成品 D-76 的 pH 与 B₂O₃ 用量之间有张力；吡唑烷酮的 pK 是占位值；`D_w` 全部是 `assumed`；每个组分一个扩散系数，不用 Nernst–Planck，不计明胶电荷对阴离子的 Donnan 排斥；离子强度在显影中不变；多硼酸根、空气氧化、补充液忽略。
- **内存设计**（4.5）：24 MP 下整个黑白链路 5 至 6 GB 的预算是设计估算，只有曝光阶段有测试；性能测试 `test_assembler_linear_cost` 按时间判断，机器负载高时可能偶发失败。

D1 第二批模块与整体现状（章节号指第 4 节）：

- **没有做过任何标定，没有任何组合被验证。** `data/films/kodak/` 的两个胶片文件、`data/chemistry/kinetics.yaml` 和各药液文件里没有一个 `source: fitted`，全是标定前的起始值（占位值，`note` 标 PLACEHOLDER）。按这些值模型几乎不显影：Tri-X 配 D-76 的光楔最高净密度约 0.013，T-Max 100 在 15 分钟显影内最高约 1.3，Tri-X 约 0.57（使用测试动力学时）。因此 4.11 里需要净密度 0.1 至 1.0 的指标（ISO 速度、颗粒度、MTF 的 `H₀`）在先验值下返回 NaN，14 个胶片×显影液组合的状态没有一个是 `validated`；留出组合从未评估。标定与验证的代码和测试用合成数据检验过（`test_synthetic_recovery`、`test_calibrate_reduced_run`、`test_held_out_evaluates_once_and_marks_record`），没有对真实 Kodak 数据跑过。
- **手调诊断（`docs/research/d1/first-response-diagnosis.md`）：** 把速度和最大密度手调到位之后，曲线中段斜率约 1.2（Kodak Tri-X D-76 8 分钟约 0.6），从趾部到饱和约 2 个 log H（Kodak 约 3.3 个）；原因是同一粒径档内的颗粒感光度几乎相同，曝光宽度只来自粒径分档。这是模型结构问题，标定解决不了（4.2 与 4.3 的限制）。动力学起始值与取值范围也要改：活性形态浓度很低（D-76 的 pH 下米吐尔约 1.3 % 活性，对苯二酚约 1e-4），需要的 `K_ads`、`k_reg` 顶在区间边界上。活度修正 `Δε` 现为 0，算出的 D-76 pH 是 8.14，文献实测 8.5。
- **预期失败（`xfail(strict=True)`）的测试及实测数字**（`tests/develop`、`tests/validate` 及其他处；通过时会报错，提醒去掉标记）：

| 测试 | 实测 | 限值 / 原因 |
|------|------|-------------|
| `test_fixed_schedule_vs_reference` | 固定步长对自适应解：标定档 `max|ΔX|` 4.1e-3（小罐）、2.7e-3（大罐），图像档 8.1e-3、6.3e-3 | 限值 1e-3、2e-3；误差对 `h_max` 一阶。2026-12-07 查过来源：把 Jacobian 换成数值差分的完整矩阵（含 TOTH 行对各组分的交叉项，解析式里没有），误差不变（4.3e-3），所以不是 Jacobian 近似造成的；静置中段单步的局部误差随步长的 2.7 次方变化，3 s 一步约占该步变化量的 0.8 %，是 ROS2 在每次搅动停止后的扩散瞬态上的截断误差，逐步同号累加。把时间表改成停止处重启、`h_max` 1.0 s、搅动期上限 0.5 s 可降到 9.2e-4，步数 2.24 倍，未采用 |
| `test_calibration_profile_vs_reference` | `|ΔM| = 2.6e-2 g/m²` | 限值 7e-3；同上 |
| `test_convergence_liquid` | `n_l` 16→32：`|ΔM| = 1.56e-3 g/m²`（3 步条带） | 限值 1.4e-3 |
| `test_tank_prepass_check` | 48×48 画幅：耦合块的槽液溴化物比预计算轨迹低 9 %（按 `s_k` 归一） | 限值 1e-2；横向扩散出画幅的溴化物经 `J̄_blk` 之外的单元离开槽，直方图预计算看不见 |
| `test_granularity_expected_vs_sampled` | 净密度 0.004 时约 41 % 的统计模式像素被截断到 `[0, 1]`，抽样 `G_rms` 1.09 对期望 `G_exp` 1.62 | 先验参数下净密度太低 |
| `test_siedentopf_limit_d001_tolerance` | `κ(0.01) = 1.0053`，`Var_bool/Var_count − 1` 约 0.53 % | 规格要求 ≤ 0.3 %，常半径下不可能 |
| `test_micro_vs_statistical_granularity_test_kinetics`（4 个参数化） | Tri-X 在先验参数下最高净密度约 0.57，T-Max 约 1.3 | 够不到 1.0 或 2.0，需标定后的胶片；按规格条件的 `test_micro_vs_statistical_granularity` 保持跳过 |
| `test_non_uniform_cell_histories_are_monotone` | 引擎在给定槽液轨迹下 `Λ_z` 与 `K_z` 在记录点之间微降（有横向耦合时 `Λ` 约 0.03，无则约 2e-5） | 规格称它们单调 |
| `test_gauss_hermite_converged`、`test_scatter_kernel_otf_vs_continuous` | 9 点 Gauss–Hermite 对 21 点的差在 `σ_τ = 4` 时 3.5e-2；像素积分核与连续 OTF 差 0.002–0.018 `w_P` | 见 4.2、4.3 |

  规格列出但仓库里没有的测试（这里不加代码格式，因为文档检查要求代码格式里的测试名必须存在）：test_image_profile_uniform_patch、test_image_profile_edge、test_image_profile_mtf、test_resolution_independence（图像档降阶对参考档的误差界）、test_agitation_limits、test_moving_reaction_front、test_reaction_diffusion_effectiveness、test_surface_ph_drop_matches_buffer、test_strip_smooth_in_transport。这几项的物理没有被直接检验。
- **固定 24 µm 的化学单元使小画幅与一个填充块一样贵**（4.6）：每个规范块按整块尺寸填充后计算，所以再小的画幅也要算满一整块；夹具胶片的端到端命令实测 32.5 分钟，24 MP 一帧估算约 21 分钟（未实测）；一条 Tri-X D-76 条带的 13 列雅可比约 24 s，完整标定按规格估算 2–2.5 天，而单条带实测比规格假设慢 2 至 3 倍，估算偏乐观。
- **Rodinal 与 HC-110（2019）是特定假设下的预测，不是验证**：`data/developers/rodinal.yaml` 由 ADOX 2024 年安全数据表的重量百分比区间取中点、乘假设的密度 1.2 kg/L 得到（配料量 `assumed`，区间取自区间端点乘 1.1–1.3 kg/L）；它的显影剂对氨基酚的全部动力学常数取米吐尔的值（`assumed`），Ea 取 65 kJ/mol，只在 `calibrate` 之外使用。`hc-110-2019.yaml` 的配料同样是 SDS 区间的中点（`assumed`，如 DEG、硼砂、KOH、溴化钠各占区间中点），没有参考数据。两者的组合状态是 `predicted`，没有阈值，不与任何 Kodak 曲线比较。
- **代码与规格的差别**（以代码为准；全部 332 条记在 `docs/superpowers/specs/2026-11-21-d1-bw-chain-model-implementation-notes.json`）：竞争吸附下 `k_reg = 0` 时两个显影剂合用严格小于单用之和（`Ξ` 共享位点），规格的"相等"版本在代码里只是 `θ` 之和的极限；`Φ_E` 的 Arrhenius 因子已并入速率常数；`h_n` 对 `n = 1` 没有规格定义；`K_Br` 的 `θ_Br,sat ≤ 0.18` 合理性检查在竞争 Langmuir 形式里对位点覆盖率不适用；停显后 `silver + halide ≠` 涂银量；MTF 尾段的频率按规则算出约 24 与 50 c/mm，不是规格正文的 10 与 19；密度残差的 `σ` 精确值 0.03953，规格写 0.040；`halo_um` 的 `t_q,max` 取搅动间隔，不是静置间隔；统计模式的 `meta["grain"]` 多出 `demoted_pixels`、`truncated_pixels` 等键；浴文件里停显、定影、水洗的常数用扁平字段名；只有一个 Carlton & Crabtree 结构化 pH 锚点。
- **阈值是暂定值，留出评估只能做一次**：阈值要在第一份训练报告之后、冻结之前由所有者确认；阈值与权重设定之前，作者已看过部分留出行（规格 7.6 的设计期暴露）。`atlas validate --held-out` 检查冻结，训练代码读留出数据会抛 `LeakageError`，不要绕过。
- **性能测试偶发失败**：`test_timing_35_step_calibration_strip` 在机器繁忙时测到 3.67 s，超过 2 s 的上限，需在空闲时重测。

以上各项在数据文件的来源标签和验证报告里都会体现。

## 6 参考文献

- T. H. James (ed.), *The Theory of the Photographic Process*, 4th ed., Macmillan, 1977.（潜影、显影动力学）
- J. C. Dainty, R. Shaw, *Image Science*, Academic Press, 1974.（颗粒度、Nutting 公式、MTF）
- G. Haist, *Modern Photographic Processing*, Wiley, 1979.（显影液化学）
- S. Anchell, B. Troop, *The Film Developing Cookbook*.（公开配方）
- A. Newson, J. Delon, B. Galerne, "A Stochastic Film Grain Model for Resolution-Independent Rendering", *Computer Graphics Forum*, 2017.（颗粒渲染）
- Zhang et al., 2023.（颗粒渲染的解析加速；完整条目没有核实，显微镜模式实现时没有用到它的算法，保留为待核）
- I. Mallett, C. Yuksel, "Spectral Primary Decomposition for Rendering with sRGB Reflectance", EGSR 2019.（D0 使用的光谱还原）
- W. Jakob, J. Hanika, "A Low-Dimensional Function Space for Efficient Spectral Upsampling", *Computer Graphics Forum*, 2019.（光谱还原）
- F. C. Williams, F. R. Clapper, "Multiple Internal Reflections in Photographic Color Prints", *JOSA*, 1953.（相纸反射密度）
- ISO 6:1993，黑白胶片感光度；ISO 2721，照相机自动曝光控制。（测光常数；曝光环境 23 °C 取自 ISO 6）
- R. N. Wolfe, E. W. Marchand, J. J. DePalma, *JOSA* **58**(9), 1245–1256 (1968).（用 Kubelka–Munk 两流理论分析细颗粒溴化银层的体积反射与透射；二手来源，只读到摘要）
- H. Frieser，指数线扩散函数；P. Nowak, "Modelling of the modulation transfer function of silver halide light-sensitive layer including DIR and DAR dye couplers", *Optica Applicata* **28**(2), 95 (1998).（PSF 的函数形式，Nowak 一文核实过；Frieser 1960 年原文的引用只来自二手来源）
- US 6,398,371 B1（Fuji Photo Film）。（三醋酸纤维素片基折射率 1.48）
- E. Katz, "On the Photographic Reciprocity Law Failure and Related Effects. I. The Low Intensity Failure", *J. Chem. Phys.* **17**(11), 1132 (1949).（需要准连续的陷阱深度分布；只读到摘要）
- R. K. Hailstone, J. French, R. De Keyzer, "Latent-image formation in tabular AgBr grains: experimental studies", *Imaging Sci. J.* **52**(3), 151 (2004); R. Hailstone, R. De Keyzer, "Latent-image formation in tabular AgBr grains: simulation studies", *Imaging Sci. J.* **52**(3), 164 (2004).（边缘陷阱深度，量子感光度；只读到摘要）
- R. N. Goldberg, V. B. Parker, "Thermodynamics of solution of SO₂(g) in water and of aqueous sulfur dioxide solutions", *J. Res. NBS* **90**(5), 341 (1985).（亚硫酸的 pK 与焓）
- H. Iwano, "The Rate of Penetration of Photographic Chemicals into Gelatin Layers (2): The Diffusion-retarding Factors in Gelatin", *J. Soc. Photogr. Sci. Technol. Japan* **33**(3), 143 (1970).（氢醌、米吐尔在凝胶中的扩散比）
- G. G. Manov, N. J. DeLollis, S. F. Acree, "Ionization constant of boric acid and the pH of certain borax-chloride buffer solutions from 0° to 60° C", *J. Res. NBS* **33**, 287 (1944).（硼酸 pK 的温度式）
- Kodak, *Kodak Professional Contrast Index*（H-740，2006）。（反差指数的 0.2/2.2 共线作图；第 9 页）
- ISO 5-3:1995，密度测量的光谱条件（Type 2 表 2 的五个锚点）；ISO 7589:1984，感光测定日光（`τ_lens` 锚点）。
- Sugai, Furuichi, *J. Fac. Sci. Hokkaido Univ.* Ser. II **4**(4), 253 (1953).（米吐尔、对苯二酚的显影活化能与诱导期）
- Ohzeki, *J. Imaging Sci. Technol.* **40**, 591 (1996).（≥ 5 个银原子的中心显影快；只读到摘要）
- Herz, *Croat. Chem. Acta* **53**(2), 313 (1980).（溴化物在 AgBr 上的吸附焓）
- Carroll, Hubbard (1934).（AgBr 在亚硫酸钠溶液中的溶解度；完整出处见 `data/chemistry/kinetics.yaml` 的注释）
- J. G. Verwer, E. J. Spee, J. G. Blom, W. Hundsdorfer (1999).（两级 W 方法 ROS2；完整出处没有核实）
- E. Raue 等 (2009).（剖面似然的可辨识性分析；完整出处没有核实）
- H. Nutting (1913).（颗粒遮盖的不透明盘模型；完整出处没有核实）
- IEC 61966-2-1，sRGB。
- CIE 1931 标准色度观察者；CIE 标准光源 D65、D50、A、E。
- Kodak、Ilford、Fujifilm 各胶片的技术数据手册（出版物编号以实际下载为准）。
