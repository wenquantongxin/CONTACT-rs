# 规格：FFT 卷积与初始接触估计 eldiv0（性能阶段，任务 C8）

- 版本：v1，2026-12-06，Claude 起草，交给用户的 Codex 线程实现（任务 C8）
- Fortran 来源（只读，`/home/yaoyao/Documents/myProjects/CONTACT/src/`）：
  - `m_aijpj.f90:712-1015`（`fft_VecAijPj`），`:1022-1119`（`opt_fft_size`），`:258-451`（`gf3_VecAijPj`：何时走 FFT、耦合平面为零时跳过、最后乘以 1/G）
  - `m_sdis.f90:818-1007`（`eldiv0`），调用处为 `m_sdis.f90:698-721`（I=0 且不用 Hertz 估计时）
- 依赖：
  - `fft` 模块（自写混合基 FFT）
  - specs/normal_normcg.md、specs/fft_precond.md、specs/tangential_shift.md v1.1、specs/steady_rolling.md v1.1
- 决策：D-022（性能阶段）

## 1 目标与范围

1. **FFT 卷积**：NormCG 与 TangCG 中的卷积由直接求和改为基于自写 FFT 的卷积，包括：
   - 矩阵向量乘；
   - FFT 预条件器的应用；
   - 滑移量 ss 和右端项中的耦合项。

   直接求和保留为可选的参照路径。
2. **SteadyGS 不变**：它的 AijPj 是逐元素求和，Fortran 也不用 FFT。本阶段不改算法，只要求不变慢。
3. **eldiv0**：移植为公开函数，供调用方得到与库相同的法向初始接触集，关闭 LEDGER L-034。
4. **性能目标**：见 3.4 节。

【运行】本机计时基线（AMD Ryzen 9 9950X3D，单线程；圆形接触，eps = 1e-8；Rust 为 release 构建、直接求和）：

| 网格 | Fortran 平移端到端 | Fortran 稳态滚动端到端 | Rust 法向 | Rust 平移 | Rust 稳态滚动 |
|---|---|---|---|---|---|
| 24×24 | 5.3 ms | 11.1 ms | 2.4 ms | 4.4 ms | 4.3 ms |
| 48×48 | 15.7 ms | 119 ms | 44 ms | 88 ms | 71 ms |
| 96×96 | 74.5 ms | 2.03 s | 0.80 s | 2.23 s | 1.90 s |
| 192×192 | 435 ms | 57.8 s | — | — | — |

- Fortran 的数字是库 `calculate` 调用本身的墙钟时间，含影响系数、法向和切向求解。
- Rust 的数字来自 `tests/perf_timing.rs`。

## 2 公共 API（契约）

```rust
// src/influence/ 增加：
/// 卷积的计算方式。Fft 对应 CONTACT 带 MKL 的生产路径（m_aijpj.f90:712-1015），
/// Direct 是逐项直接求和的参照路径。
#[derive(Clone, Copy, Debug, Default, PartialEq, Eq)]
pub enum Convolution { Direct, #[default] Fft }

// normal::SolverParams 增加字段 `pub convolution: Convolution`（Default 取 Fft）
// tangential::TangentialSolverParams 增加字段 `pub convolution: Convolution`（Default 取 Fft）
// SteadyRollingSolverParams 不变

// src/normal/ 增加：
/// eldiv0 的输入（m_sdis.f90:818-1007）
#[derive(Clone, Copy, Debug)]
pub struct ContactEstimate<'a> {
    pub grid: UniformGrid,
    pub h: &'a [f64],
    pub control: NormalControl,
    /// 组合剪切模量 G
    pub shear_modulus: f64,
    /// 组合泊松比 ν
    pub nu: f64,
    /// 二维（my = 1）力控制公式中的半径 rm。Fortran 按几何输入方式取值：
    /// 二次型（ibase = 1）为 0.5/max(1e-6, b1)；逐单元给出 h（ibase = 9）时为 1。
    /// my > 1 或压入控制时不用
    pub radius: f64,
}

/// 库在 I=0 时为 NormCG 估计的初始接触集。初始压力为零，配合
/// `InitialState { in_contact: &mask, pressure: &zeros }` 使用
pub fn estimate_initial_contact(input: &ContactEstimate) -> Result<Vec<bool>, NormalError>;
// NormalError 增加 InvalidEstimate：radius 不为正
```

- 已有的公共签名中，只有这两个结构体各增加一个字段。
- 加字段会使 tests/ 中的结构体字面量暂时无法编译，由我在验收时同步修改。你可以在本地临时修改以运行全部检查，但交付前要还原。

## 3 语义

### 3.1 FFT 卷积

对平面 (k, l)、输入场 v、目标集 T 计算：

```text
u_i = Σ_j cf(ix_i − ix_j, iy_i − iy_j, k, l)·v_j，   i ∈ T
```

多个平面的贡献先求和，最后统一乘以 1/G。这与 gf3_VecAijPj 先累加各 jk、再 `gf3_scal(ga_inv)` 的做法一致，也与现有直接求和的定义一致。

**变换区域**（m_aijpj.f90:774-801）：
- **目标集为接触单元时**（对应 AllInt）：取目标集与源集（输入非零的单元）的外接矩形。x 方向两侧各扩一列并截到网格内，y 方向不扩。若 1.1×矩形面积 > mx·my，改用全网格。
- **目标集为全部单元时**（对应 AllElm）：用全网格。
- 矩形为空时，输出全零（覆盖模式）或不变（累加模式）。

**变换尺寸**：
- 每个方向取 N = 2·good(m)，m 为矩形该方向的单元数；good(m) 是不小于 m 的最小 2^a·3^b·5^c。
- Fortran 的 opt_fft_size 还允许因子 7、11，选法不同只影响速度，不影响结果的定义。
- 零填充到 2·good(m) 后，循环卷积等于所需的线性卷积。

**系数布局**：
- cf 的平面以零偏移为中心放入 N_x×N_y 数组，偏移范围 [−min(good_x, mx), min(good_x, mx)−1]，y 方向同理，与 m_aijpj.f90:894-901 相同。
- 频谱按 (平面, N_x, N_y) 缓存，同一次求解中复用。
- NormCG 的有效集变化会改变外接矩形；尺寸变了才重算频谱。

**逐项为零的平面**：K = 0 时的 (1,3)、(2,3) 等平面直接跳过，贡献为精确的零。这对应 Fortran 的 `.not.nt_cpl`。

**精度要求**：每个目标的结果与精确和之差不超过 C·log₂(N_x·N_y)·ε·Σ_j |cf|·|v_j|。C 取一个小常数（例如 8），由单元测试对照直接求和验证。

**实现自由**：
- 把两个实值场打包成一个复数场同时变换；
- 用实数 FFT；
- 对 TangCG 的 2×2 块只做一次正变换、一次逆变换。

这些都由你决定，只要满足上面的定义和精度要求。

### 3.2 使用范围

`Convolution::Fft`（缺省）时，下列卷积改走 FFT：

| 求解器 | 卷积 |
|---|---|
| NormCG | 全部 matvec（接触单元和全部单元两种目标集）；FFT 预条件器的应用 |
| TangCG | T(v)；Pz(r)；ss = T(p) + ws；右端项的 usn（K ≠ 0 时） |

下列保持直接求和：
- T7 的 AijPj1：每次求解只算一次；
- SteadyGS 中的全部求和。

`Convolution::Direct` 必须给出与本任务之前逐位相同的结果。可以用固定输入的回归测试证明。

### 3.3 eldiv0（m_sdis.f90:818-1007）

逐项照 Fortran 计算。单精度常数照样复现：
- facpen = `0.60_f32 as f64`，reltol = `0.01_f32 as f64`。它们虽然声明为 real(kind=8)，初值却是单精度字面量。
- 指数 0.1、0.926 也是单精度字面量：`0.1_f32 as f64`、`0.926_f32 as f64`。

```text
hsmin = h[imin]，imin 是第一个取到最小值的下标（idmin）
Force(Fn)：      fnscal = Fn/G
Penetration(pen)：pentru = pen − hsmin，直接跳到最后一步

Force 且 my = 1（m_sdis.f90:858-893）：
    cdy = 0.35 − 0.05·(ln(dy) − ln(200))
    pentru = ((((fnscal/dy)·(1−ν))/0.6)/cdy / rm^(0.1_f32)) ^ (0.926_f32)

Force 且 my > 1（:894-991）：
    fac = ((1·0.75)·√π)·(1−ν)
    penmin = 0，ncnmin = 1，fnmin = 0
    penmax = (fac·fnscal)/√(dxdy)
    ncnmax = #{i : h_i − hsmin < facpen·penmax}
    fnmax = (penmax·√(dxdy·ncnmax))/fac
    iter = 0
    当 iter < 50 且 |fnmax − fnmin| > reltol·fnscal：
        iter += 1
        penmid = 0.5·(penmax + penmin)
        ncnmid = #{i : h_i − hsmin < facpen·penmid}
        fnmid = (penmid·√(dxdy·ncnmid))/fac
        若 fnmid < fnscal：(penmin, ncnmin, fnmin) = (penmid, ncnmid, fnmid)
        否则：(penmax, ncnmax, fnmax) = (penmid, ncnmid, fnmid)
    pentru = penmax

最后（:993-1005）：mask_i = (h_i − hsmin < facpen·pentru)
```

- dxdy = dx·dy。
- 计数与 dxdy 相乘时转为 f64。
- 压入量估计值和灵敏度（kin%pen、sens）不对外输出：力控制的 NormCG 会把 pen 置零（m_solvpn.f90:106）。

### 3.4 性能目标

用 `tests/perf_timing.rs`（release，单线程）在本机测量，与 1 节的 Fortran 计时对比：

| 项目 | 要求 |
|---|---|
| 96×96 上的 `solve_normal` 和 `solve_shift` | 各自比 `Convolution::Direct` 快至少 10 倍（硬性） |
| 96×96 和 192×192 上平移的端到端（影响系数、法向、平移三段相加） | 不超过 Fortran 的 3 倍（目标；达不到时报告实测值与瓶颈分析） |
| SteadyGS | 不比现在慢（±10%） |

可以优化 `fft` 模块本身的性能，例如迭代实现、更多专用蝶形、实数变换，但已有的 FFT 验收（tests/fft_acceptance.rs）必须照样通过。

## 4 错误契约

- **FFT 工作数组分配失败**：分别返回 `NormalError::InvalidGrid` 和 `TangentialError::InvalidGrid`，与预条件器的 GridTooLarge 处理一致。
- **`estimate_initial_contact` 的错误**：
  - h、G、ν、radius 或载荷不是有限值：`NonFiniteInput`；
  - h 的长度不等于 mx·my：`LengthMismatch`；
  - mx 或 my 为 0，dx 或 dy 不为正：`InvalidGrid`；
  - G 不为正：`NonPositiveModulus`；
  - 力控制时 Fn 不为正：`NonPositiveForce`；
  - radius 不为正：`InvalidEstimate`（新增）。

## 5 测试与质量要求（Codex 负责）

**模块内单元测试**，至少覆盖：

- FFT 卷积对照直接求和：
  - 随机场；
  - 网格包括 mx = 1、my = 1、素数尺寸（如 7×5、13×1）、矩形与全网格两种区域分支；
  - 零平面；
  - 累加与覆盖两种模式；
  - 满足 3.1 节的精度界。
- `Convolution::Direct` 的结果与改动前逐位相同（固定输入的回归）。
- eldiv0：
  - 二维公式、三维二分、压入控制三条路径；
  - 单精度常数（构造一个阈值恰好落在 0.6 与 0.60000002 之间的 h，验证掩码不同）；
  - 每个错误变体。

**计时**：运行 `tests/perf_timing.rs`。本地临时加上新字段即可，交付前还原。在报告中给出 24、48、96、192 四种网格在 Fft 与 Direct 两种方式下的耗时。Direct 在 192 上很慢，可以跳过。

**质量要求**：

- 交付时必须通过：`cargo fmt --check`、`cargo clippy --lib --bins --examples -- -D warnings`、`cargo test --lib`、`cargo doc --no-deps`。
- 不引入外部依赖。
- 单个文件不超过约 400 行。
- rustdoc 用中文，注明 Fortran 行号。

**文件分工**：`tests/`、`docs/`、`tools/` 由我负责，你不要修改（本地临时改动必须还原）。

## 6 验收（Claude 负责）

| 编号 | 内容 | 判据 |
|---|---|---|
| T-P1 | 现有全部验收测试（法向、平移、稳态滚动、FFT 等）在缺省的 Fft 卷积下 | 判据不变，全部通过 |
| T-P2 | Direct 与 Fft 对照：平移与法向的全部黄金算例 | 状态相同，迭代次数相差 ≤ 1，差值 ≤ 100·eps·尺度 |
| T-P3 | eldiv0：`tests/data/eldiv0/initial.csv` 的 38 行，由 `tools/fortran_ref/gen_eldiv0_golden.py` 从库日志提取 | 掩码的接触单元数等于库的初始接触数。以该掩码为初值，Rust NormCG 的迭代次数等于库的 itnorm，最终接触单元数、Fn 或 pen 在 100·eps 相对误差内 |
| T-P4 | 以 eldiv0 为初值的端到端：平移与稳态滚动的 r2 算例，加上截断的 S14（maxgs = 4）和 D10（maxgs = 10） | 恢复严格判据：\|Δpn\| ≤ 100·eps·pmax，\|Δq\| ≤ 100·eps·qmax，状态相同 |
| T-P5 | 计时 | 3.4 节的硬性要求；目标的达成情况写入验证档案 |
