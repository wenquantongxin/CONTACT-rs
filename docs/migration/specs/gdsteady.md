# 规格：稳态滚动 GDsteady（G = 5）

- Fortran 来源（只读，上游 CONTACT 的 `src/`）：
  - `gdsteady.f90:9-606`（主循环），`:639-803`（`project_searchdir`），`:807-847`（`apply_trcbnd`），`:851-897`（`solve_elmtrc`），`:901-1042`（`compute_diagscaling`），`:1046-1462`（`perform_linesearch`）。下文不带文件名的行号都指 gdsteady.f90
  - `m_solvpt.f90:446-473`：停滞后由 SteadyGS 接续；`:2779-3308`（`plstrc`）
  - `m_stang.f90:128-217`：求解器选择
  - `contact_addon.f90:1205-1240`：参数的裁剪与检查
- 依赖：[steady_rolling.md](steady_rolling.md)（右端项、`plstrc`、TANG 循环、输出、rms、facnel）与 [convexgs.md](convexgs.md)（尾缘接触）。
- 方法来源：CONTACT 的 GDsteady，一种非线性梯度下降法。上游把它标为试验性的求解器。每一步同时更新全部单元，主要开销是两次弹性算子对全场的作用，适合 FFT 与 GPU。

## 1 问题与范围

GDsteady 与 SteadyGS 求解同一个稳态滚动问题，由调用方选用。

**范围**：T、F、P、I、L、M、K、dq、maxout 的取值与 steady_rolling.md 第 1 节相同，χ 取 0。

**由其他求解器处理的情形**（`tangential::RollingChoice`）：

| 情形 | 求解器 | Fortran |
|---|---|---|
| 尾缘列有接触单元 | ConvexGS，缺省松弛参数 | 相同 |
| χ = π | SteadyGS | 相同 |
| 前缘列有接触单元 | SteadyGS | 仍用 GDsteady，得到错误的解（LEDGER L-053） |

**不包括**：塑性、第三体层、灵敏度、随位置变化的影响系数。

## 2 公共 API（契约）

入口是 `RollingAlgorithm::GdSteady(GdParams)`，统计量在 `GdStats`。

- **缺省参数**：`GdParams::default()` 与 `GdParams::performance()` 相同，取上游性能测试（`perfc_test/tang_problm_*.inp`）的一组，也是 GPU 核固定采用的一组。上游 `solv_init` 的初值（m_hierarch_data.f90:1790-1799）使 3.4 节的缩放系数为零，对应的残差也为零，迭代会停在错误的解上，所以不用作缺省值。
- **参数检查**：粘着单元的缩放系数必须恒为正。d_cns ≥ d_ifc 且 d_lin ≥ d_ifc 时返回 `InvalidSolverParams`。
- **停滞**：3.7 节的四条判据都计入 `GdStats::stagnations`。

参数与 Fortran 的对应：

| Fortran | Rust |
|---|---|
| FDECAY ≥ 0.999 | `GdProjection::Trailing`（E_trl） |
| FDECAY ≤ 0.001 | `GdProjection::Down(k)`，k = max(1, nint(−FDECAY))（E_down） |
| 其余 | `GdProjection::Keep(FDECAY)`（E_keep） |
| BETATH、KDOWFB、D_IFC、D_LIN、D_CNS、D_SLP、POW_S | 同名字段 |

性能测试参数为 FDECAY = 1、BETATH = 0.05、KDOWFB = 1、D_IFC = 2、D_LIN = −1、D_CNS = 1、D_SLP = 2.6、POW_S = 1。

## 3 兼容语义

### 3.1 记号

沿用 steady_rolling.md 3.1 节。χ = 0，前缘在 ix 增大的一侧，i⁺ 是同一行中 ix + 1 处的单元。另外：

- g_i = μ·pn_i，摩擦界；θ_i = atan2(p_y, p_x)，n_i = (cos θ_i, sin θ_i)，t_i = (−sin θ_i, cos θ_i)；
- dp_i = p_i − p_{i⁺}，在整个网格上定义，接触区尾缘外的一列可以不为零；
- C = (1/G)·cs(0, 0)，单元对自身的影响系数，2×2；
- D_i，缩放系数，初值为 1；r_i，残差；
- A·x 表示 Σ_j (1/G)·cs(i−j)·x_j，只求接触单元上的值。

### 3.2 初始化（:139-237）

1. 由初值 p 求 dp；s = W + A·dp。
2. 求 D（3.4 节）与 r（3.5 节）。
3. itgd = 0，dif = 2，difid = 1，β = 1，changed = false。
4. 所有 |r| 分量小于 1e-12，并且 e ≤ 5·eps·max(1e-6, facnel·rms(p)) 时，dif = 0，不进入主循环。e 是 3.7 节的投影缺陷。

**有意偏离**：

- 第 4 步的后一个条件是 Rust 增加的。蠕滑率或缩放系数极小时，|r| 小于 1e-12 而面力还没有求解，Fortran 原样返回初值。
- 不进入主循环而传入的滑移单元不在库仑界上时，Fortran 原样返回初值，Rust 改由 SteadyGS 求解。

### 3.3 主循环（:239-491）

当（changed 或 dif > difid）且 itgd < maxgs 时执行：

1. itgd += 1。
2. **投影**：由 r 求搜索方向 dv 与 v，见 3.6 节。上一步 β ≤ BETATH，且上一步没有用后备投影时，本步改用 E_down(KDOWFB)。
3. q = A·dv。
4. **初始步长**：itgd = 1 时 α0 = Σ|r|²/Σ D·(r·q)；否则 α0 ← (α0 + α)/2。
5. **线搜索**得 α，见 3.8 节。β = α·‖D·q‖₂/‖r‖₂。r 全为零时 β 没有定义，取 0：这时 dv 与 q 也全为零，本步不改变面力，第 9 步得到 dif = 0 或舍入误差（Fortran 的 0/0 有同样的效果）。
6. **更新面力**：dp ← dp + α·dv，再按 3.6 节末的公式沿每一行由前缘向后求 p，并重算 dp、n、t、s。
7. **更新划分**：
   - 原为 H 且 |p| ≥ g − 1e-12：改为 S；
   - 原为 S：以 (S, p, s) 调用 `plstrc`（eps = 1e-6，ω = 1）得局部解 p°。若 n·s > 0 且（D ≥ 0.001 或局部解为 H），或 n·p°/g ≤ −0.5，改为 H。
   - 有单元改变时 changed = true。这里的 D 是上一步的值。
8. 按新的划分求 D 与 r。
9. **收敛量**：

   ```text
   f = 1（β ≥ 0.1），0.1/β（0.001 ≤ β < 0.1），100（β < 0.001）
   dif = facnel·rms(p_旧 − p_新)·f
   difid = eps·max(1e-6, facnel·rms(p))
   ```

   itgd = 1 时记 dif1 = dif。向 history 追加 (call, itgd, nadh, nslip, dif, difid)。

### 3.4 缩放系数（:901-1042）

**滑移单元**：以误差角 e = arg(−s) − arg(p) 衡量方向误差，角度归到 (−π, π]。

1. |e| ≤ 1e-6 时，把 p 的方向转过 0.1 rad，s 相应改变 C·Δp，重新求 e。
2. 以 (S, p, s) 调用 `plstrc`（eps = 1e-6，ω = 1）。局部解仍为 S 时，f = |arg(−s°) − arg(−s)|/|e|，D = D_SLP·f^POW_S。
3. 局部解转为 H，或第 1 步之后仍有 |e| ≤ 1e-6 时，按粘着单元处理。

**粘着单元**：k 是它与尾缘方向最近的非粘着单元之间的粘着单元数，按第 3 条处理的滑移单元取 k = −1。

```text
D* = max(D_CNS, D_IFC + k·min(0, D_LIN))    D_CNS < D_IFC
D* = min(D_CNS, D_IFC + k·max(0, D_LIN))    其他
D  = min(50·D_旧, D*)
```

D_LIN 与 D_CNS − D_IFC 异号时 D* = D_IFC，与库接口改写参数（contact_addon.f90:1214-1220）的效果相同。

**有意偏离：退化的滑移单元**。Fortran 在第 3 条的后一种情形下沿用前一个单元的局部解状态和 f，可能读到未赋值的变量；Rust 一律按粘着单元处理。

### 3.5 残差（:208-222，:425-439）

```text
粘着：r = −D·s
滑移：r = −D·(t·s)·t
```

### 3.6 投影（:639-847）

沿每一行由前缘向后处理。滑移单元都取 v = ν·t，ν = t·r，|ν| 不超过 1000·g；接触区外 v = 0。粘着单元按投影方法取：

| 方法 | v | dv |
|---|---|---|
| E_trl | v_{i⁺} + r_i | r_i |
| E_down(k) | v_{i⁺} + r_i − r_{i+k} | v_i − v_{i⁺} |
| E_keep(f) | f·v_{i⁺} + r_i | v_i − v_{i⁺} |

- 除 E_trl 的粘着单元外，dv_i = v_i − v_{i⁺}，包括接触区尾缘外的一列。
- E_down 中，i 与 i+k 之间（不含 i+k）有滑移单元或外部单元时，不减 r_{i+k}。

面力由 dp 与步长给出（`apply_trcbnd`）：

```text
p_i = p_{i⁺} + (dp_i + α·dv_i)
滑移单元，或 |p_i| ≥ g_i 时：p_i ← p_i·g_i/|p_i|
```

外部单元 p = 0。Fortran 把前缘列一律当作外部单元，Rust 只在前缘列没有接触时使用 GDsteady。

### 3.7 停止与停滞（:524-585）

主循环结束时，记

```text
conv = (dif/dif1)^{1/(itgd−1)}（itgd > 1 且 dif·dif1 > 0），1（其他）
c    = max(C₁₁, C₂₂)
res  = √(Σ_接触单元 |r|²/(2·ncon))/c
τ    = 5·difid/(1 − conv)（conv < 1 − 1e-12），5·difid（其他）
e    = max_接触单元 |p_i − Π_i(p_i − s_i/c)|，Π_i(v) = v·min(1, g_i/|v|)
```

e 是库仑条件的**投影缺陷**：单元 i 粘着（s_i = 0，|p_i| ≤ g_i）或滑移（p_i = −g_i·s_i/|s_i|）时，它的一项为零，否则约等于只改变这一个单元的面力来满足条件所需的改变量。它不含缩放系数 D。

以下任一条成立时为停滞：

1. itgd = maxgs 且 changed；
2. itgd = maxgs，dif > difid 且 conv > 1；
3. conv < 1 − 1e-12 且 res > τ；
4. **有意偏离**：主循环以收敛结束（changed 为假且 dif ≤ difid），而 e > 10τ。

前三条与 Fortran 相同。第 4 条针对 Fortran 不加提示就返回错误解的情形（LEDGER L-055），它们都是 dif 与 r 很小、面力却不满足库仑条件：

- 滑移单元的局部解几乎不改变滑移方向时，f 与 D 接近零。单元转为粘着后，D 每步至多增大 50 倍，在此期间 r = −D·s 也接近零。其余单元若在这几步内收敛，第 3 条看不出这个单元的面力是错的。
- 线搜索给出的步长小到不改变面力，dif = 0。这时 conv = 1，第 3 条不起作用。
- 缩放参数使 D 过小，例如 POW_S 远大于 1。

门槛 10τ 的依据：用性能测试参数与 T-D6 的随机参数求解 7.2 万个随机问题，不加第 4 条时，正确的解 e/τ 不超过 2.7，错误的解不低于 44。整车仿真中的 19 万个轮轨接触斑，正确的解 e/τ 最大为 5.0，出现在 1.5 万个接触单元的细网格上。

**停滞之后**：由 SteadyGS 从当前的面力与划分继续，`history` 与 `inner_iterations` 只计 SteadyGS（m_solvpt.f90:461-473）。

**未停滞而 itgd = maxgs、dif > difid** 时直接返回，converged = false。

### 3.8 线搜索（:1046-1462）

求 α 使 ρ(α) = Σ_i D_i²·|ŝ_i(α)|² 最小：

- 试探面力 p(α) 按 3.6 节末的公式求出，n(α)、t(α) 取它的方向。
- 粘着单元，以及 n(α)·s > 0 的滑移单元：ŝ = s + α·q。
- 其余滑移单元：ŝ = (s + α·q)·t(α)。
- 导数 ρ′(α) 由上游的公式给出，其中 dθ/dα = g·(v·t)/(max(1e-12, g²) + α²(v·t)²)，t 取上一步的方向。

试探点依次为：

1. α = 0；
2. α = 0.6·α0；
3. 尚无括区时向外延伸：第 3 点按两端的导数作割线，步长不超过已有间距的 3 倍；此后每次取 3 倍间距。向 α 增大的一侧延伸，除非表中第一点的 ρ 不大于最后一点。
4. 表中出现相邻三点、中间一点的 ρ 不大于两侧时，建立括区，此后用 Brent 法。抛物线步与黄金分割步（0.381966）的取舍、端点处的最小步长 tolx = 0.001·|x| + 1e-12 与上游相同。

相邻两个试探步长的相对变化小于 0.001 时停止，取最后一个试探步长；到 99 次时取表中 ρ 最小的一点。

**有意偏离**：99 次之内没有出现括区时，Fortran 终止进程；Rust 放弃本轮 GDsteady，由 SteadyGS 从本轮的初值求解，计入 `GdStats::line_failures`。面力、步长、β 或收敛量出现非有限值时同样处理。

### 3.9 位移算子

`GdParams::convolution` 选择直接求和或 FFT。两种算子只在舍入上不同。

### 3.10 GPU

`cuda/` 的核实现同一迭代，参数固定为性能测试的一组，卷积用 FFT。3.2 节第 4 步与 3.7 节的四条判据都要实现；投影缺陷只在主循环结束时求一次。停滞的问题交回主机（[GPU_SOLVERS.md](../../extensions/GPU_SOLVERS.md) 第 7 节）。r 全为零的问题可以算收敛，也可以交回主机。

## 4 错误契约

| 情况 | 结果 |
|---|---|
| 参数不在 `GdParams` 各字段说明的范围内，或违反第 2 节第 2 条 | `InvalidSolverParams` |
| 其他 | 与 steady_rolling.md 第 4 节相同 |

## 5 测试与质量要求

**模块内单元测试**覆盖投影与截断的递推、退化的滑移角，以及：

- 投影缺陷：粘着单元 s = 0 与 s ≠ 0，滑移单元方向正确、有偏差与相反，各得预期的值；
- 第 4 条判据：收敛时 e 超过 10τ 判为停滞，不超过则收敛，dif = 0 时也如此；到达迭代上限而未收敛时不用这一条；
- 3.2 节第 4 步：蠕滑率小到 |r| < 1e-12 时仍求出非零的面力，蠕滑率为零时不迭代；
- 缩放系数过小的参数（POW_S = 8）下，收敛的解与 SteadyGS 相同；
- 参数检查第 2 条；
- `default()` 等于 `performance()`。

**质量要求**：与 convexgs.md 第 5 节相同，另加 `cargo test -p contact-rs-cuda --features kernels`。

## 6 验收

数据在 `tests/data/gdsteady/`，由 `tools/fortran_ref/gen_gdsteady_golden.py` 生成，共 41 个算例、60 次运行，eps 取 1e-5、1e-8、1e-12：

| 组 | 内容 | 参照 |
|---|---|---|
| A | 性能测试参数；二维 Carter 条带，三维圆形、椭圆，从线性区到全滑移，dx/dy = 6，行内有空隙，滑移方向反转而缩放系数在 0.001 上下的单元 | GDsteady |
| B | 其他投影与缩放参数 | GDsteady |
| C | 迭代上限较小：停滞判据第 1、3 条，以及到上限返回 | GDsteady |
| W | 轮轨接触斑（module 1，S1002/UIC60）：踏面、两个斑、轮缘 | GDsteady |
| P | 纯纵向蠕滑的二维条带 | GDsteady |
| E | 接触触及前缘（L-053） | SteadyGS |
| S | 库的 GDsteady 不加提示就返回错误解的问题（L-055）：S1 至 S5 中转回粘着的单元缩放系数接近零，S6 的末步为零 | SteadyGS |

E、S 两组中，生成器核对了 GDsteady 与 SteadyGS 相差 2% 以上；其余各组两者一致。

**容差依据**：results.csv 的 pert 列是输入有 1 ulp 扰动时，库的面力相对于最大值的变化。

- 多数运行的 pert 在 1e-12 以下，步数不变，主机与库可以逐步对照。
- 少数运行中扰动改变了线搜索的分支，pert 达到 eps 的量级，容差随之放宽。
- 纯纵向蠕滑的条带（P 组）中，横向面力只是舍入误差，它的方向影响迭代路径，步数可以相差很多。加上 1e-8 的横向蠕滑率之后，同一问题可以逐步对照（A1 至 A3）。

主机的验收在 `tests/gdsteady_acceptance.rs`，T-D1 至 T-D4 对直接求和与 FFT 两种算子都要通过：

| 编号 | 内容 | 判据 |
|---|---|---|
| T-D1 | A、B（除 B4）、C、W 组，以库的 pn 与接触集作输入 | 单元状态、结束方式、E_down 步数、接续的 SteadyGS 扫描次数相同；步数在库受扰动时的范围内，eps = 1e-12 时允许再相差 3；面力、滑移、合力的相对差不超过 1e-11 + 3·pert；pert ≤ 1e-11 且未停滞的运行，dif ≥ 1e-9·difid/eps 的各步 (nadh, nslip) 与 dif 同日志 |
| T-D2 | P 组与 B4 | 单元状态、结束方式相同，相对差不超过 100·eps |
| T-D3 | E 组 | `unsupported` 为 1，相对差不超过 1e-11 |
| T-D4 | S 组 | 单元状态与库的 SteadyGS 相同，相对差不超过 100·eps，converged = true |
| T-D5 | A 组的 module 3 全路径：由几何与载荷求到输出 | 同 convexgs.md 的 T-V5 |
| T-D6 | 随机问题，一般、对称、条带三类，性能测试参数与随机参数；含已知的不加提示就出错的问题 | 收敛的解与 SteadyGS（eps = 1e-12）的相对差不超过 300·eps |

设备的验收在 `cuda/tests/library.rs`，要有 GPU：

| 编号 | 内容 | 判据 |
|---|---|---|
| T-D7 | A、W、C 组，以库的 pn 与接触集作输入，设备直接对照库 | C1、C2 交回主机；其余的单元状态相同，步数与相对差同 T-D1 |
| T-D8 | S1 至 S5，以及随机问题（性能测试参数） | 交回主机，或收敛且与 SteadyGS 的相对差不超过 300·eps |
