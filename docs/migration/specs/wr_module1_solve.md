# 规格：module 1 的求解、总力与轮对高度迭代（module 1 第 3 步，任务 C12）

- 版本：v1.1，2026-12-07。v1 由 Claude 起草，交给用户的 Codex 线程实现（任务 C12），任务期间冻结；v1.1 为验收后的附录，见文末。
- 决策：D-027。依赖 C9–C11（`profile`、`spline`、`wheelrail`）及 `normal`（NormCG）、`tangential`（SteadyGS）、`influence`、`hertz`。
- 调研报告（只读，**主要依据**，详细到行号、公式和常数）：contact_Assist 的 `orchestration/step3-survey/`：
  - `patch_solve_forces.md`：接触斑求解、IPLAN = 4、力与力矩、库接口、.ref_out、迭代间热启动（第 9 节）；
  - `z_iteration.md`：z 迭代、幂律估计、Brent 变体、日志。
  - 几何部分仍以 `step2-survey/` 为准。
- Fortran 来源（只读，`/home/yaoyao/Documents/myProjects/CONTACT/src/`）：
  - 编排：`m_wr_totforce.f90:46-199`（`wr_contact`）、`:203-257`（`delete_empty_cps`）、`:531-598`（`estimate_chz_fsrel`）、`:602-756`（`solve_zshift_powerlaw`）、`:760-822`（`get_z_shift`、`set_z_shift`、`get_f_totz`）、`:883-1235`（`wr_contact_fz_brent`）；`m_wr_brentmeth.f90` 全部（`brent_its_has_chng_stiff` 是死代码）；
  - 一次评估：`m_wr_solvecp.f90:40-182`（`wr_contact_pos`）、`:226-626`（`wr_setup_cp`，其中 I 位 `:400-441`、IPLAN `:519-588`）、`:778-858`（`wr_solve_cp`）、`:1020-1122`（`cpatch_forces_moments`、`total_forces_moments`）；`m_wr_locatecp.f90:668-849`（`wr_connect_cps`）、`:853-1098`（`wr_update_allcps`）；
  - module 3：`m_scontc.f90:37-200`（`contac`）、`:356-552`（`panprc`）；`m_sdis.f90:30-75`（`init_curr_grid`）、`:433-477`（`set_norm_rhs`）、`:600-760`（`init_curr_data`）；`m_hierarch_data.f90:2447-2512`（`gd_resize_gridfunc`）；`m_grids.f90:414-512`（`grid_overlap`）；`m_solvpn.f90:25-470`（`normcg`）、`:935-997`（`normcg_matvec`）；`m_gridfunc.f90:494-538`（`eldiv_cpatches`）；`m_soutpt.f90:383-544`（`soutpt`）；
  - 库接口：`contact_addon.f90:4828-5013`（`cntc_getContactLocation`，第 15-17 项在 `:4942-4970`）、`:5305-5348`（`cntc_getContactForces`）、`:5352-5486`（`cntc_getGlobalForces`）、`:5490-5617`（面积、最大压力）、`:5702-5876`（`cntc_getFieldData`）。

## 1 目的与范围

在第 2 步的几何之上，把 module 1 补齐到"从型面与轮对状态得到总力"：

1. **给定轮对位置（N = 0）**：接触搜索 → 各接触斑的 h、压入量、蠕滑率（C10、C11）→ 各接触斑的法向求解（NormCG；子接触斑合并时按 IPLAN = 4 加权相互作用）与稳态滚动（SteadyGS）→ 每个接触斑的力、力矩与压力中心 → 总力与总力矩。对应 `wr_contact` 的 N = 0 分支：一次 `wr_contact_pos`，最后 `delete_empty_cps`。
2. **给定竖向力（N = 1，F = 0）**：按 `wr_contact_fz_brent` 迭代轮对高度 z，使轨道系竖向总力 F_z(tr) 等于给定值：
   - 幂律估计新 z，不适用时改用 Brent 变体；
   - 同一工况内，第 2 次及以后的求解以上一次评估的解为初值（热启动）；
   - 最后 `delete_empty_cps`。

**范围**：
- D = 2，T = 3，P = 2，F = 0，N = 0 或 1；
- L = 0 且 fstat = fkin；V = 0；
- M = 0：两体材料相同，C3 = 2 的弹性半空间影响系数，与第 1 步相同；
- MAXOUT = 1（Johnson 法：法向、切向各解一次）；G = 0；
- 每次调用一侧车轮（`Side`）；钢轨无变形：F ≠ 3 时 dy_defl = dz_defl = 0，kz_rail = 0；
- 工况之间不传递状态，相当于每个工况 I = 0。工况内各次评估之间的热启动在范围内。

**不在范围**：
- 工况之间的续算（I ≥ 1，`iestim_br = 1`）；
- F = 1、2、3（`wr_contact_fx_secant`、`wr_contact_fy_brent`）与钢轨柔性；
- 次表面应力、mat 文件、灵敏度；
- 共形接触与 `change_cref_pcog`、`aggregate_forces`（平面接触不调用）；可变型面、滚轮等第 2 步已排除的分支；
- x_force、x_locate 等调试输出（迭代轨迹改由 API 返回，见 2.3 节）。

## 2 公共 API（契约）

**不改动现有公开类型的字段**：`NormalProblem`、`SteadyRollingProblem`、`SearchParams` 等结构体会在 `tests/` 中以完整的结构体字面量构造，新增字段会使现有测试无法编译。新功能一律通过新类型、新函数提供。名称可以微调，以下功能必须公开。

### 2.1 `normal`：IPLAN = 4 的加权相互作用

```rust
/// 合并子接触斑的法向相互作用（IPLAN = 4，m_solvpn.f90:935-997）。
pub struct SubPatchInteraction<'a> {
    /// 每个单元的子斑编号，按网格顺序（x 最快）；0 表示不在任何子斑矩形内。
    pub label: &'a [usize],
    /// facsep[ip][jp]：子斑 ip+1 上的压力对子斑 jp+1 上位移的影响系数，对角为 1。
    pub facsep: &'a [Vec<f64>],
}

/// 与 solve_normal 相同，只是矩阵向量积按子斑加权：
/// 初始残差、q = A·v、内循环末全网格的 dd 三类乘积都用加权形式，预条件器不变。
pub fn solve_normal_subpatches(problem: &NormalProblem<'_>, sub: &SubPatchInteraction<'_>)
    -> Result<NormalSolution, NormalError>;
```

### 2.2 `tangential`：稳态滚动的初值

```rust
/// 稳态滚动的初值（I = 1；m_sdis.f90:700-751、m_stang.f90:332-333、m_solvpt.f90:2402-2417）。
pub struct SteadyRollingInitial<'a> {
    /// 各单元的初始状态；接触单元须为 Adhesion 或 Slip，并与 problem.in_contact 一致。
    pub state: &'a [ElementState],
    /// 初始切向面力。
    pub px: &'a [f64],
    pub py: &'a [f64],
}

pub fn solve_steady_rolling_from(problem: &SteadyRollingProblem<'_>, initial: &SteadyRollingInitial<'_>)
    -> Result<TangentialSolution, TangentialError>;
```

`solve_steady_rolling(p)` 的行为不变，应等于以"接触单元全为粘着、面力为零"为初值调用 `solve_steady_rolling_from`。

### 2.3 `wheelrail`：module 1 求解

```rust
/// 材料、摩擦与求解参数：M = 0 两体相同，L = 0 且 fstat = fkin，G = 0。
pub struct Module1Params {
    pub shear_modulus: f64,          // GG，两体相同
    pub poisson: f64,                // POISS，两体相同
    pub fstat: f64, pub fkin: f64,
    pub maxgs: usize, pub maxin: usize, pub maxnr: usize, pub maxout: usize, pub eps: f64,
    pub dqrel: f64,
}

/// 一侧车轮的 module 1 问题。N = 0 时 state.z 是给定的轮对高度；N = 1 时忽略 state.z，
/// 迭代从 z = 0 开始（同库的 I = 0）。
pub struct WheelRailProblem<'a> {
    pub side: Side,
    pub rail: &'a Profile, pub wheel: &'a Profile,
    pub track: TrackParams, pub wheelset: WheelsetParams,
    pub state: WheelsetState,
    pub search: SearchParams,
    pub params: Module1Params,
}

/// 一次接触斑求解的计数，与库日志一致（flow ≥ 3 时的 Norm、Tang 两行）。
pub struct SolverCounts {
    pub contact0: usize, pub exterior0: usize,           // NormCG 初始的接触、外部单元数
    pub contact: usize, pub exterior: usize, pub cg_iterations: usize,
    pub adhesion0: usize, pub slip0: usize,              // SteadyGS 初始的粘着、滑动单元数
    pub adhesion: usize, pub slip: usize, pub gs_iterations: usize,
}

/// 一个真实接触斑的解。场量与各量的符号、排列都按库的输出约定（左轮镜像回来，与 C10、C11 一致）。
pub struct PatchSolution {
    pub patch: ContactPatch,                 // 搜索结果
    pub geometry: PatchGeometry,             // h、pen、蠕滑率等
    pub pn: Vec<f64>, pub px: Vec<f64>, pub py: Vec<f64>,
    pub sx: Vec<f64>, pub sy: Vec<f64>,      // 同 cntc_getFieldData（已除以 dq）
    pub eldiv: Vec<u8>,                      // 0 外部、1 粘着、2 滑动（cntc_getElementDivision）
    pub contact_forces: [f64; 4],            // cntc_getContactForces：fn、tx、ty、mz
    pub global_forces: [f64; 24],            // cntc_getGlobalForces(icp)
    pub location: [f64; 43],                 // cntc_getContactLocation，含第 15-17 项压力中心
    pub areas: [f64; 3],                     // cntc_getContactPatchAreas：接触、粘着、滑动面积
    pub pmax: f64,                           // cntc_getMaximumPressure
    pub elastic_energy: f64,                 // .out 的 ELAST.EN.（J）
    pub frictional_power: f64,               // .out 的 FRIC.POWER（W）
    pub counts: SolverCounts,
}

/// 给定位置的一次计算结果（删除空接触斑之后）。
pub struct PositionSolution {
    pub patches: Vec<PatchSolution>,
    pub near_misses: Vec<NearMiss>,
    pub has_overlap: bool,
    pub gap_min: f64,
    pub global_forces: [f64; 24],            // cntc_getGlobalForces(icp = −1)
}

/// N = 0：给定位置（wr_contact 的 N = 0 分支）。
pub fn solve_at_position(problem: &WheelRailProblem<'_>) -> Result<PositionSolution, WheelRailError>;

/// 一个迭代点 z 是怎样得到的。
pub enum ZStep { Start, PowerLaw, Brent(BrentBranch) }
/// brent_set_xnew 的分支（m_wr_brentmeth.f90:659-864）。
pub enum BrentBranch {
    DoubleStep,        // 1.a
    ExtrapolateSlope,  // 1.b
    ExtrapolateTable,  // 1.c
    InverseQuadratic, SecantSlope, SecantBc, Linear,
    Bisection,         // 估值被拒绝
}
/// 幂律估计中一个接触斑或近失斑的项，量值同 x_force ≥ 2 的打印（m_wr_totforce.f90:654-658）。
pub struct PowerLawTerm {
    pub near_miss: bool, pub index: usize,   // 从 1 起
    pub alpha: f64,                          // sgn·delttr
    pub c: f64, pub fs: f64,                 // c_hz、fs_rel
    pub z_contact: f64,                      // z_shift + gap_min_i
}
/// 迭代表中的一个点（brent_its_add_iterate 的一次调用）。
pub struct ZIterate {
    pub k: usize,
    pub step: ZStep,
    pub is_complete: Option<bool>,           // 采用幂律时打印的 is_complete
    pub z: f64,                              // 表中的 x：k = 0 为推算的 z0，其余为评估的 z
    pub fz: f64,                             // 表中的 F = r + ftarg
    pub npatch: usize,                       // 该次评估的真实接触斑数（删除空斑之前）
    pub counts: Vec<SolverCounts>,           // 该次评估中各接触斑的求解计数，k = 0 为空
    pub power_law: Vec<PowerLawTerm>,        // 为得到该点而调用的 solve_zshift_powerlaw 的各项，k = 0 为空
}
pub enum ZStatus {
    Converged,
    ToleranceNotMet,   // fz_brent 的 −2，库层 CNTC_err_tol，仍有结果
    NoContact,         // "no overlap..." 分支，库返回 0
    ZeroForce,         // fz < 1e-9：无接触斑，z = 0
}
pub struct VerticalForceSolution {
    pub z: f64,                              // 最后一次评估的 z（cntc_getWheelsetPosition 第 3 项）
    pub solution: PositionSolution,          // 最后一次评估，删除空斑之后
    pub iterates: Vec<ZIterate>,             // 按 k 排列
    pub status: ZStatus,
    pub jump_detected: bool,
}

/// N = 1：给定竖向力 fz（N），迭代 z（wr_contact 的 N = 1、F = 0 分支）。
pub fn solve_vertical_force(problem: &WheelRailProblem<'_>, fz: f64)
    -> Result<VerticalForceSolution, WheelRailError>;

/// 错误：几何、法向、切向、Hertz 估计、输入无效、残差为 NaN（−1）、z 超过 1.1·R0（−4）等。名称自定。
pub enum WheelRailError { /* … */ }
```

另须公开一个与 `planform_mask` 同约定（库的行序）的子斑编号版本，例如 `planform_labels(frame, planform, side) -> Vec<usize>`。

## 3 必须照搬的细节（详见调研报告）

1. **内部右侧视图**【源码】。求解、力与力矩的汇总、幂律和 Brent 都在内部右侧视图中进行，只在输出时镜像（patch_solve_forces.md 6.9 节）。库的左右镜像状态的结果逐位对称（4 节），Rust 也须如此：左轮不要直接对库约定的 h 求解。
2. **每个接触斑的 module 3 问题**（patch_solve_forces.md 3 节；第 1 步规格 [wr_patch_replay.md](wr_patch_replay.md) 2、3 节）：
   - 给定压入量 pen = −min h，h 与蠕滑率取自 C11 的 `ContactPatch::geometry`；
   - 影响系数、NormCG（maxcg = maxgs，eps，FFT 卷积与预条件器）、SteadyGS（maxgs、maxin、eps）同第 1 步；
   - I = 0 的初始接触集用 eldiv0；
   - 自旋中心取 mref 在 mpot 中的坐标；μ = fstat（muscal，V = 0）。
   - 每个接触斑独立求解，接触斑之间没有弹性耦合；近失斑不求解。
3. **IPLAN = 4**（patch_solve_forces.md 5 节）：
   - nsub > 1 时生效；
   - 子斑编号按 nint 取整，后面的子斑覆盖前面的（m_gridfunc.f90:494-538），在当前网格上生成；
   - 矩形外 h = 1e30（C11 已做），`init_curr_data` 把 h > 1e29 的单元设为外部（I = 0、1 都做）；
   - 矩阵向量积为 u = Σ_ip S_ip ⊙ A·(M_ip ⊙ p)，按 ip 顺序逐个累加；
   - 预条件器、eldiv0、SteadyGS、soutpt 的位移都用完整的 A，不加权。
4. **力与输出量**（patch_solve_forces.md 6、7 节）：
   - soutpt：fntrue = dxdy·Σpn；fxrel、fyrel 先除以 (fntrue·muscal + 1e-20) 再乘回；|mztrue| < 0.5·eps·(muscal·fntrue + 1e-20) 时置 0；pmax；
   - elen 用全耦合位移；frpow 中 dt = dq/max(1e-10, veloc)；
   - `cpatch_forces_moments` 的 ftrk、ttrk（对钢轨型面标记原点）、fws、tws（对车轮型面标记原点）；合计按 icp 顺序相加；
   - 24 项总力、接触力和位置第 15-17 项的定义与镜像，见 7.1–7.3 节；
   - c_hz = fntrue/max(1e-9, pen)^1.5，fs_rel = fyrel·muscal。
5. **空接触斑**：只在 N = 0 的那次计算或 N = 1 的迭代结束后删除，判据为 ncon ≤ 0 且 fntrue ≤ 0，后面的编号前移（`delete_empty_cps`）。迭代过程中不删除。
6. **迭代间热启动**（patch_solve_forces.md 第 9 节；z_iteration.md 6.4 节）：
   - 新旧接触斑按 x、y 范围重叠对应，近失斑不参与，并要求网格步长相同；
   - T = 3 时一个新斑只接编号最小的旧斑；一个旧斑对应多个新斑时各得一份副本；
   - I 位的判定顺序：新斑 → 0；网格步长不同 → 0；|Δnpot| > 0.4·min(npot) → 0；上一次评估刚求解过 → 1。
     - k = 0 只做几何，所以 k = 1 一律冷启动，从 k = 2 起才可能热启动。
   - 旧解按两次网格首单元中心之差的整数下标平移、截断，新增单元为外部、零值（`grid_overlap`）。
   - 法向初值为旧接触集与旧压力，外部单元压力清零；滑动单元的切向面力缩放到 μ·pn_old。
   - 切向初值为旧的粘着/滑动区和旧切向力：NormCG 新加入的单元为粘着，被移出的单元为外部，外部单元面力清零（m_scontc.f90:455-465）。
7. **z 迭代**（z_iteration.md 第 2–5 节、10.1 节）：
   - **k = 0**：在 z = 0 只做几何（R = 3）：不算 h，不求解，`set_planar_potcon` 不做 npot 缩减。z0 = 0 + 网格全局最小间隙（`SearchResult::gap_min`）。
   - **N = 1 的搜索**：只做横向包围盒检查，不做 N = 0 的竖向检查。在 crate 内加标志实现，公开的 `contact_search` 行为不变。
   - **幂律**：
     - 新斑、近失斑和 fntrue = 0 的斑用 Hertz 估计 C：调用 `hertz3d`，给定力 10 kN，e_star = ga/(1−ν)，epshz = eps，曲率 a1、b1；
     - fs_rel = fstat·sin δ；
     - Newton 最多 20 步，容差 1e-3 N；
     - use_pow、is_complete、was_complete 的规则，以及小步长保护 1.1·tol_zk；
     - NaN 改为返回错误。
   - **迭代表**：排序与指针规则、括区（严格异号）、跳变检测；`brent_set_xnew` 的 1.a/1.b/1.c、逆二次插值 → 带斜率的割线（k ≤ 2）→ b/c 割线 → a/b 线性插值，五个拒绝条件，used_bisec 只在 case 3 更新；表长 100。
   - **停止**：|r_b| < tol_fk = max(1e-12·dfk, eps·ftarg)，或 |x_b − x_a| < eps，或 k ≥ maxnr，或出错，或检测到跳变。两个容差都未满足时状态为 ToleranceNotMet。z > 1.1·R0 返回错误，不再评估。
   - **最终结果**取最后一次评估，不一定是最优点。
   - **has_contact 只看第 1 个接触斑**（fntrue ≥ 1e-6，m_wr_totforce.f90:1070-1074）。这是疑似缺陷（z_iteration.md D1），兼容实现照搬，结果为 NoContact。
8. **车轮俯视图**：Fortran 在第一次搜索时把俯视图持久写进车轮样条，Rust 只作用于每次搜索的副本（C11）。第 2 步实测：收敛 z 处 N = 0 与 N = 1 最后一次评估的几何逐位相同。若 T-M3 中出现与此有关的第一个分歧，请在报告中指出。
9. **单精度字面量与运算细节**沿用已有实现：eldiv0 的 facpen，SteadyGS 的 facnel。本路径新增的只有 `**(1.5)`，即 1.5 本身。

## 4 验收（Claude 编写，`tests/wr_module1_acceptance.rs`，验收时加入）

**参照数据**由 `tools/fortran_ref/gen_wr_solve_golden.py` 生成：
- 状态与第 2 步相同：mbench 42、sweep 82、sep 42，共 166 个；
- 每个状态在独立进程中运行两次（eps = 1e-5，I = 0，test_mbench.f90 的设置）：
  - `n1/`：N = 1，Fz = 10 kN，flow = 4、x_force = 3；
  - `n0/`：N = 0，z 取 n1 收敛的值。
- 文件：
  - `states.csv`：输入、最终 z、24 项总力；
  - `patches.csv`：每个接触斑的网格、压入量、蠕滑率、接触力、面积、最大压力、24 项接触斑总力、43 项位置；
  - `fields.csv`：逐单元 h、mu、pn、px、py、sx、sy、eldiv；
  - `history.csv`：每次求解的计数，以及其后迭代点的 z、Fz（8 位有效数字）；
  - 仅 n1 有 `brent.csv`（每个迭代点的来源与 Brent 分支、is_complete、z、Fz、np，取自最终的 8 位迭代表）和 `powerlaw.csv`（每次幂律估计的各项）。
- 仓库内子集：`tests/data/wr_solve/{mbench,sweep,sep}/`。mbench 取 L01、L11、R11、R21，sweep 取 L-5.0、R5.0，sep 取 S6.50b；fields 只保留接触单元。
- 完整数据：contact_Assist 的 `runs/wr_solve_full/{mbench,sweep,sep}/`，用环境变量 `CONTACT_WR_SOLVE_DIR` 指向上级目录。
- 官方参考：`tests/data/wr_official/`，由 `tools/fortran_ref/parse_ref_out.py` 从 CONTACT 的 `examples/mbench_a22_{left,right}.ref_out` 转出，数值保留打印原样。

**已确认的事实【运行】**：
- **本机库与官方参考一致**：在 42 个官方工况上，所有打印量与库值之差都不超过末位半个单位，最紧的是 L01 的 FS（253.64994 印为 253.6）。184 行 "k, NR" 中，z_ws、Fz 逐字相同。只有 L13、L17、R13、R17 末次迭代的 dFz/dz 在第 4 位不同，原因是收敛后 Δz 极小，ΔF/Δz 放大了舍入差。官方 .inp 的每个工况都是 I = 0：第 2 行起控制字是 G = 1，不是 I。所以官方结果等同于逐工况独立计算。
- **左右镜像**：sweep 组 32 对镜像状态，库的 z 与 24 项总力的绝对值逐位相同，n0、n1 皆然。
- **x_force = 3 只增加打印**：L01、R11 的最终 z 与 24 项总力都与 x_force = 0 时逐位相同。
- **数据覆盖**：
  - IPLAN = 4 的合并接触斑：R11、R5.0、L-5.0；
  - 两个分离接触斑：sep 组 3 个状态；
  - 737 个迭代点中，幂律 272 个；Brent 299 个，其中逆二次插值 13、带斜率的割线 59、b/c 割线 129、线性插值 23、外推（1.b/1.c）75；
  - 没有二分、1.a 和跳变。

| 编号 | 内容 | 判据（暂定，交付后按实测标定） |
|---|---|---|
| T-M1 | N = 0：全部 166 个状态（仓库子集 7 个） | 离散结果相同：接触斑数、mx、my、eldiv，以及 history 中 k = −1 行的计数。连续量：pn、px、py 最大差 ≤ 1e-9·max pn；sx、sy ≤ 1e-8·max(\|sx\|, \|sy\|)；接触力 ≤ 1e-9·fn（mz 取 1e-9·fn·10 mm）；24 项力与总力中，力 ≤ 1e-9·1e4 N，力矩 ≤ 1e-9·1e4 N·1000 mm；位置第 15–17 项 ≤ 1e-9 mm；面积相同；pmax ≤ 1e-9·pmax |
| T-M2 | IPLAN = 4：R11、R5.0、L-5.0（T-M1 的一部分，单独报告） | 同 T-M1 |
| T-M3 | N = 1：全部 166 个状态（仓库子集 7 个） | 迭代点个数相同。每个 k：来源与 Brent 分支相同（1.b、1.c 都记作外推），is_complete 相同，npatch 相同，各接触斑的计数与 history 相同；z、Fz 与 8 位打印值之差不超过末位半个单位；幂律各项的个数、种类、编号相同，数值与打印值之差不超过末位半个单位。最终 z 差 ≤ 1e-10 mm；最终各量同 T-M1，与 n1 数据比较 |
| T-M4 | 官方算例：42 个工况，即 mbench 组的状态（仓库子集只有 L01、L11、R11、R21） | 每个工况的迭代点个数相同，每行的 z_ws（f12.4）、Fz（4 位有效数字）与打印值之差不超过末位半个单位。最终量与打印值之差也不超过末位半个单位：z_ws、六项总力、参考点 9 项、蠕滑率与 χ、dq、veloc、FN、FX、FS、MN、ELAST.EN.、FRIC.POWER、FN/G、两项摩擦比、APPROACH、PMAX；FX、FS 及摩擦比按库的 filt 规则先置零。NPOT、NCON、NADH、NSLIP 相同 |
| T-M5 | 左右镜像：sweep 组 32 对（仓库子集只有 L-5.0 与 R5.0 一对） | N = 0、N = 1 的 z 与 24 项总力的绝对值逐位相同 |
| T-M6 | 回归 | 第 1、2 步及之前的全部测试照样通过 |

缺省的 `cargo test` 用仓库子集（调试构建下约一两分钟）；完整数据用 `CONTACT_WR_SOLVE_DIR` 指定，建议 `--release`。报告中请给出完整数据上各判据的实测最大差。离散结果若有不符，先找到第一个分歧点：哪个状态、哪个迭代点、哪个接触斑、哪一项。

## 5 交付要求

- 只修改 `src/`；验收测试由 Claude 在验收时加入。
- 不改 `tests/`、`tools/`、`docs/`，不运行生成器。
- 已有公开类型的字段不变（见第 2 节开头）。
- 每个公开项写中文 rustdoc，注明 Fortran 位置。
- 有意的偏离逐条写进报告的 `deviations_from_spec`。
- 若顺便测得 Rust 与库的计算时间，可写进报告，不作要求。

## 附录 v1.1（C12 验收后，2026-12-07）

1. **标定后的判据**【运行】。实测值取自完整数据：166 个状态、169 个真实接触斑、315,786 个单元、737 个迭代点；release 构建下验收测试用时 4.5 s。

   | 编号 | 判据 | 实测最大 |
   |---|---|---|
   | T-M1 | 离散结果完全相同，不变。pn、px、py ≤ 1e-9·max pn，不变。sx、sy 改为 ≤ 1e-9·max(\|sx\|, \|sy\|)（原 1e-8）。接触力、24 项力与总力、位置第 15–17 项、pmax 不变；面积相同 | 离散结果全部相同；pn/px/py 1.55e-10（L02）；sx/sy 4.5e-11；fn 1.27e-10、tx 1.8e-11、ty 3.3e-11（S6.50b）；24 项力 1.5e-11·1e4 N，力矩 9.0e-13·1e7 N·mm；位置 2.8e-12 mm；面积逐位相同 |
   | T-M2 | 同 T-M1 | R11 的 pn/px/py 2.6e-11；R5.0、L-5.0 1.8e-13 |
   | T-M3 | 迭代点与计数完全相同，打印值在末位半个单位内，不变。最终 z 改为 ≤ 5e-11 mm（原 1e-10） | 737 个迭代点的来源与 Brent 分支、583 次求解的十项计数、630 个幂律项全部相同；打印比最大 0.9999（舍入边界附近，仍取同一打印值）；最终 z 7.4e-13 mm（R14）；最终各量同 T-M1 量级 |
   | T-M4 | 不变 | 42 个工况、184 行迭代、42 个接触斑全部在打印精度内，最大 0.9987 个半单位（L01 的 FS，库自身为 0.9987） |
   | T-M5 | 不变 | 33 对（含 y = 0）z 与 24 项总力的绝对值逐位相同，N = 0、N = 1 皆然 |
   | T-M6 | 不变 | 全部测试通过：154 项，另有 1 项计时测试按约定忽略 |

2. **标定依据**：
   - **场量与力**：误差来自几何输入。Codex 的回放（`orchestration/C12/replay.json`）在 L02、R21、S6.50b 上只把 h 与 pen 换成库的值，max|Δpn|/pmax 依次从 1.55e-10、3.9e-11、1.46e-10 降到 1.2e-13、9.2e-14、3.1e-15，NormCG 迭代次数不变。
     - 这三处 h 的差约 1e-13 mm，相当于每 mm 的 h 差引起约 5e5 N/mm³ 的压力差。
     - T-S3 允许 h 差到 1e-12 mm，为实测的 4.3 倍，对应的压力差约 7e-10·pmax，所以保留 1e-9。
     - 滑移量是同一组解的导出量，取同一判据。
   - **最终 z**：力的判据 1e-9·1e4 N，除以数据中最小的 dFz/dz（约 2.5e5 N/mm，R17），得 4e-11 mm，取 5e-11。
3. **接受的偏离**：
   - **有效摩擦系数**：μ 取 max(1e-6, fstat)，与库的常数摩擦入口相同（contact_addon.f90:1825-1829）。参照数据的 μ = 0.3，不受影响。
   - **首次估值的高度检查**：z > 1.1·R0 的检查也用于 k = 1 的估值。Fortran 只在 k ≥ 2 检查（m_wr_totforce.f90:1186），k = 1 越界时照样评估。只改变出错的时机。
   - **几何起步**：首次评估有横向重叠但没有任何接触斑或近失斑时，幂律不可用，z 取 max(0, z0 + 0.001)，与 Fortran 相同（:1038-1057）。轨迹中记为 ZStep::Start。
   - **其他出错路径**：
     - 热启动时新旧网格的步长不等或起点不是整数倍，Fortran 报 3006 并给该斑置空解（m_scontc.f90:64-69）；Rust 返回错误。set_planar_potcon 使网格起点总是步长的整数倍，正常路径不会触发。
     - 迭代表超过 100 点时 Rust 返回错误（L-043）。
     - 残差为 NaN 时 Rust 返回错误；Fortran 记 −1 并继续插入（m_wr_brentmeth.f90:258-262）。
4. **调研中有一处与源码不符**：小步长保护在 zn = zc 时向下移，即取 zc − 1.1·tol_zk（m_wr_totforce.f90:742-748）；z_iteration.md 3.5 节写的"向上移"不对。Rust 按源码实现。
