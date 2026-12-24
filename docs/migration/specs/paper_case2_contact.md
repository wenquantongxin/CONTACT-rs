# 规格：论文算例 2 的 CONTACT 一侧——Hertz 模式、按接触斑给定法向力、磨耗输出

- 依赖 module 1 求解（[wr_module1_solve.md](wr_module1_solve.md)）以及 `hertz`、`normal`、`tangential`、`influence`。
- 论文：Vollebregt, Weidemann, Kienberger, *Use of "CONTACT" in multi-body vehicle dynamics and profile wear simulation: initial results*, IAVSD 2011。第 2.3 节和图 2 是接口，第 4 节和图 3–6 是算例 2 的结果。
- Fortran 来源（只读，上游 CONTACT 的 `src/`）：
  - Hertz 模式：`contact_addon.f90` 的 `cntc_setHertzContact`；`m_hertz.f90:30-92`（`hzsol`）；`m_hierarch_data.f90:1941-2011`（`potcon_hertz`）；`m_scontc.f90:81-161`；`m_sdis.f90` 的 `set_norm_rhs`（IBASE = 1）。
  - module 3 单接触斑：`m_scontc.f90:37-200`（`contac`）、`:356-552`（`panprc`）；`m_sdis.f90:818-1007`（`eldiv0`，含给定力分支）；`m_soutpt.f90:383-544`（`soutpt`）。
  - 输出：`contact_addon.f90` 的 `cntc_getMaximumTraction`、`cntc_getFieldData`（`fld_wx`、`fld_wy`，:5814-5821）。
- SIMPACK 文档（RE 83 的结果通道，`spckele-c-lib-rss-083-rsc.htm`）：τ_max 为接触斑内（纯弹性）切应力的最大值；磨耗数为"creepages 与 traction forces 在接触 x、y 方向上的点积，逐单元计算后求和"，单位 N。

## 1 目的与范围

论文算例 2 的每张图都对比三种解：SIMPACK 的等效弹性加 FASTSIM、CONTACT Hertz 模式、CONTACT 非 Hertz 模式。CONTACT-rs 已能由 module 1 给出非 Hertz 解（wr_module1_solve）。本规格补齐另外几项：

1. **Hertz 模式**（module 3）：
   - 由椭圆的 Hertz 几何生成潜在接触区：IPOTCN = −1（曲率 a1、b1）、−2（曲率 a1 与椭圆率 aa/bb）、−3（半轴 aa、bb，论文用的方式）；
   - 按固定单元数 mx×my 与放大系数 scale 生成网格，h 取二次型；
   - 给定法向力（N = 1）或压入量（N = 0），再做稳态滚动（T = 3）。
2. **按接触斑给定法向力**：在 module 1 给定位置时求出的每个接触斑几何（网格、h、蠕滑率、IPLAN）上，改为给定该斑的法向力求解。
   - 这相当于 RE 83 对每个接触斑调用 module 3 并给定法向力，只是几何改由 module 1 给出（SIMPACK 不导出 h，见 SIMPACK_COUPLING.md 8.2 节）；
   - 论文图 3 右上和图 4–6 都是给定法向力的结果。
3. **输出补充**：
   - 逐单元的刚性滑移 wx、wy；
   - 最大剪应力；
   - RE 83 定义的磨耗数；
   - 沿横向逐行的两种磨耗密度，供图 6 一类的分布图。

为此新增 **module 3 单接触斑入口** `module3::solve_patch`，输入为以下二者之一：
- 显式网格加逐单元 h（IPOTCN = 3、IBASE = 9，即 RE 83 的非 Hertz 用法）；
- Hertz 几何（第 1 项）。

第 2 项在 module 1 内部复用这一入口的求解与输出。

**范围**：B = 0（全弹性解），P = 2，I = 0，T = 3，F = 0，L = 0 且 fstat = fkin，M = 0（两体相同），G = 0，MAXOUT = 1，N = 0 或 1，χ 取 0 或 π。

**不在范围**：
- IPOTCN = −4、−5（二维、矩形 Hertz）、−6（SDEC）；
- B ≠ 0 的近似法向（KPEC、ANALYN）与 FASTSIM；
- T = 0、1、2；
- 工况续算、次表面应力；
- 接触区触及尾缘时改用 ConvexGS，由 [convexgs.md](convexgs.md) 规定（参照数据都不触发）。

## 2 公共 API（契约）

**不改动现有公开类型的字段**：`NormalProblem`、`SteadyRollingProblem`、`SearchParams`、`WheelRailProblem`、`Module1Params` 都会在 `tests/` 中以完整的结构体字面量构造。允许给只由库构造、测试只读取的输出类型增加字段，例如 `PatchSolution`。

### 2.1 新模块 `module3`：单接触斑

```rust
/// 潜在接触区与未变形距离。
pub enum PotentialContact<'a> {
    /// IPOTCN = 3、IBASE = 9：首单元中心 (xc1, yc1)、步长与逐单元 h（x 最快）。
    Grid { grid: UniformGrid, xc1: f64, yc1: f64, h: &'a [f64] },
    /// IPOTCN = −1、−2、−3：Hertz 几何、单元数与放大系数（cntc_setHertzContact）。
    Hertz { geometry: HertzGeometry, mx: usize, my: usize, scale: f64 },
}
pub enum HertzGeometry {
    Curvatures { a1: f64, b1: f64 },     // −1
    Ellipticity { a1: f64, aob: f64 },   // −2
    SemiAxes { aa: f64, bb: f64 },       // −3
}

pub struct PatchProblem<'a> {
    pub potential: PotentialContact<'a>,
    pub control: NormalControl,          // Penetration(pen) 或 Force(fn)
    pub creepage: Creepage,              // cksi、ceta、cphi，自旋中心为网格坐标原点
    pub veloc: f64,                      // mm/s
    pub chi: f64,                        // 0 或 π；dq 由 SteadyGS 取 dx
    pub shear_modulus: f64, pub poisson: f64,
    pub fstat: f64, pub fkin: f64,
    pub maxgs: usize, pub maxin: usize, pub maxout: usize, pub eps: f64,
}

/// cntc_getHertzContact 的第 1–7、10 项。
pub struct HertzValues { pub a1: f64, pub b1: f64, pub aa: f64, pub bb: f64,
                         pub rho: f64, pub cp: f64, pub scale: f64, pub aob: f64 }

/// 磨耗数与两种磨耗密度（第 3 节第 4 条）。
pub struct Wear {
    pub number: f64,                     // RE 83 的磨耗数（N）
    pub row_y: Vec<f64>,                 // 各行中心的横向坐标（mm）
    pub creep_density: Vec<f64>,         // 各行的蠕滑功密度（N/mm）
    pub slip_density: Vec<f64>,          // 各行的滑移功密度（N/mm）
}

/// 与 wr_module1_solve 的 SolverCounts 相同（wheelrail::SolverCounts 重新导出本类型）。
pub struct SolverCounts { /* contact0 … gs_iterations */ }

pub struct PatchResult {
    pub grid: UniformGrid, pub xc1: f64, pub yc1: f64,   // 同 cntc_getPotContact
    pub hertz: Option<HertzValues>,
    pub h: Vec<f64>,
    pub pen: f64,                        // 给定或求得的压入量
    pub contact_forces: [f64; 4],        // fn、tx、ty、mz，同 cntc_getContactForces
    pub pn: Vec<f64>, pub px: Vec<f64>, pub py: Vec<f64>,
    pub sx: Vec<f64>, pub sy: Vec<f64>,  // ss/dq
    pub wx: Vec<f64>, pub wy: Vec<f64>,  // 刚性滑移/dq，同 fld_wx、fld_wy
    pub eldiv: Vec<u8>,
    pub pmax: f64, pub ptmax: f64,
    pub areas: [f64; 3],
    pub elastic_energy: f64, pub frictional_power: f64,
    pub wear: Wear,
    pub counts: SolverCounts,
}

pub fn solve_patch(problem: &PatchProblem<'_>) -> Result<PatchResult, PatchError>;
```

module 3 没有左右之分，输出即 CONTACT 单位制下的库约定，与 `cntc_module3.py` 读到的相同。

### 2.2 `wheelrail`：按接触斑给定法向力，及新增输出

```rust
/// 在 problem.state 给定的位置上搜索接触斑，第 i 个真实接触斑（库的编号）给定法向力 forces[i]（N）。
/// 接触斑数与 forces.len() 不符时返回错误。
pub fn solve_at_position_with_patch_forces(problem: &WheelRailProblem<'_>, forces: &[f64])
    -> Result<PositionSolution, WheelRailError>;
```

`PatchSolution` 增加以下字段，`solve_at_position`、`solve_vertical_force` 也要填写：
- `approach: f64`：求解所用的压入量。给定位置时等于 `geometry.pen`；给定法向力时为求得的值；
- `wx`、`wy: Vec<f64>`：库约定，左轮行序倒置、wy 乘 sgn；
- `ptmax: f64`；
- `wear: Wear`：按库约定的行序与 y。

## 3 必须照搬的细节

1. **Hertz 模式**：
   - **Hertz 量**（`hzsol`，m_hertz.f90:30-92）：
     - e_star = ga/(1 − ν)，ga、ν 是组合常数；
     - −1、−3 调用 Rust 已有的 `hertz3d`，−2 调用 `hertz3d_from_aspect`；
     - epshz 取单精度字面量 1e-9，即 9.99999971718e-10，只有 −1、−2 的二分用到；
     - N = 1 用给定的 Fn，N = 0 用给定的 pen；
     - aob = aa/bb（aa、bb 都 ≤ tiny 时为 1）。
   - **网格**（`potcon_hertz` + `potcon_fill`，m_hierarch_data.f90:1997-2009、1877-1909）：
     - mx、my 先按 nint 取整，再取 max(1, ·)；
     - xl = −(scale·max(1e-9, aa))，xh = −xl，dx = (xh − xl)/mx，xc1 = xl + 0.5·dx；y 方向同理；
     - 单元中心 x_i = xc1 + i·dx（i 从 0 起）。
     - 按这一写法和运算顺序，48 个算例的 dx、dy、xc1、yc1 都与库逐位相同【运行】。不要改写成对称形式。
   - **h**（`set_norm_rhs`，IBASE = 1，m_sdis.f90:345-356）：h = a1·x² + b1·y²，按 fl(fl(a1·fl(x·x)) + fl(b1·fl(y·y))) 计算，不用 FMA。pen 不进入 h。
   - **初值**（`init_curr_data`，m_sdis.f90:643-711）。Hertz 模式不调用 eldiv0，改用 Hertz 椭圆压力：
     - pnmax = (3·Fn)/(((2·π)·aa)·bb)，π = 4·atan(1)；Fn 在 N = 1 时为给定值，N = 0 时为 hzsol 求得的 Hertz 力；
     - pnfac = (1 − (x/aa)²) − (y/bb)²，pn = pnmax·√max(0, pnfac)；
     - pn > 1e-20 的单元为接触（1e-20 是单精度字面量，约 9.99999968e-21），其余为外部；
     - 以此作为 NormCG 的初值（`InitialState`）。N = 1 时 NormCG 按 Fn/fk 缩放，Rust 已有。
   - **输出**：
     - N = 1 时 pen 为 NormCG 的数值解，N = 0 时 fn 为数值解；
     - `hertz` 给出 hzsol 求得的 a1、b1、aa、bb、rho、cp、scale、aob，与 cntc_getHertzContact 相同。
   - **切向**：dq = dx；自旋中心为椭圆中心，即网格坐标原点。
   - **尾缘护带**：尾缘列有接触单元时，Fortran 与 Rust 都改用 ConvexGS，见 [convexgs.md](convexgs.md)。本规格的参照数据均留有足够护带，尾缘列无接触。
   - **有意的偏离：输入检查**。以下情形一律返回错误：
     - Fn ≤ 0（N = 1）。Fortran 得到 NaN；
     - pen ≤ 0（N = 0）。Fortran 在 −3 时把 pen 钳到 1e-9 mm，在 −1 时得到空接触；
     - mx、my 小于 1；scale、半轴、曲率不是有限正数。

     Rust 的 `hertz3d` 已对前两种报错（LEDGER L-047、L-048）。
   - **控制位**：只支持 B = 0、P = 2、I = 0、M = 0、K = 0，所以不必复现库入口缺少组合检查的问题（LEDGER L-046、L-047）。
2. **module 3 单接触斑**（显式网格与 Hertz 共用）：
   - 与接触斑回放相同（[wr_patch_replay.md](wr_patch_replay.md) 2、3 节）：影响系数、NormCG（maxcg = maxgs）、SteadyGS（maxgs、maxin），FFT 卷积与预条件，冷启动；
   - N = 1 的初始接触估计走 eldiv0 的给定力分支：二维（ny = 1）用几何半径，三维对压入量二分（m_sdis.f90:818-1007，Rust 已有）；
   - 自旋中心为网格坐标原点；
   - μ = max(1e-6, fstat)，同 wr_module1_solve。
3. **module 1 按接触斑给定法向力**：
   - 几何、网格、蠕滑率、IPLAN = 4 的加权相互作用都与 `solve_at_position` 相同，只是每个接触斑改为 N = 1；
   - 合并的子接触斑按整个合并斑给定一个力；
   - 力与力矩、库约定的输出、空斑删除同 wr_module1_solve；
   - 所给的力不是有限正数时返回错误。
4. **输出**（module 3 与 module 1 相同，以下各量按库的输出约定）：
   - **wx、wy**：切向右端项 hs1 的 x、y 分量除以 dq，即 cntc_getFieldData 的 fld_wx、fld_wy（含自旋项与 dq/6 项）；
   - **ptmax**：在全部单元上取 √(px² + py²) 的最大值（cntc_getMaximumTraction）；
   - **磨耗数**：W = Σ (px·wx + py·wy)·dx·dy；
   - **磨耗密度**，按网格行 j（横向位置）：
     - 蠕滑功密度 c_j = Σ_i (px·wx + py·wy)·dx，满足 Σ_j c_j·dy = W；
     - 滑移功密度 s_j = −Σ_i (px·sx + py·sy)·dx，满足 Σ_j s_j·dy = −frictional_power·1000/veloc；
     - row_y 为各行中心的横向坐标（yc1 + j·dy，库约定）。

   两种密度的区别在粘着区：c_j 在粘着区也不为零，s_j 只在滑动区不为零。【运行】用库的场量核对了：Σ s_j·dy 换算的摩擦功率与 42 个官方工况的 FRIC.POWER 一致到末位半个单位；W 与 −Σ s_j·dy 在 R11、R21 上相差不到 1%，在 L01（大部分粘着）上相差 24%。

## 4 验收（`tests/paper_case2_acceptance.rs`）

参照数据（各文件头有来源说明）：

| 数据 | 生成器 | 内容 | 仓库子集 | 完整数据（`$CONTACT_WORK/runs/`） |
|---|---|---|---|---|
| Hertz 模式 | `gen_hertz_patch_golden.py` | 50 个算例。42 个取 A-2.2 接触斑的蠕滑率与速度，再配 IPOTCN、法向条件、网格与 scale 的循环表；另加大自旋、全滑动、χ = π、小椭圆、长椭圆、宽椭圆各 1 个；以及两个上游样例：examples/fastsim.inp 第 1 例、src/test_caddon.f90 的 RE 1，各用自己的 maxgs、maxin、eps（cases.csv 中的列）。两个样例与上游参考一致：fastsim 的压入量 0.09266 mm、接触单元 1276 个、ItCG 7 次；caddon 的法向力 42083.1 N，最大压力 675.4，最大剪应力 202.1【运行】 | `tests/data/hertz_patch/`（12 个算例，只含接触单元） | `hertz_patch_full/`（含全部单元与 h） |
| 按接触斑给定法向力 | `gen_patch_force_golden.py` | 库的 module 3 在库的 module 1 接触斑数据（N = 0）上给定法向力，取原法向力的 0.8 与 1.25 倍；合并斑跳过；共 332 次 | `tests/data/patch_force/{mbench,sep}/` | `patch_force_full/{mbench,sweep,sep}/` |
| module 1 的新输出 | `gen_wr_solve_golden.py`（已加 wx、wy、ptmax） | 同 wr_module1_solve | `tests/data/wr_solve/` | `wr_solve_full/` |

完整数据用环境变量 `CONTACT_HERTZ_PATCH_DIR`、`CONTACT_PATCH_FORCE_DIR`、`CONTACT_WR_SOLVE_DIR` 指定。

| 编号 | 内容 | 判据（暂定，按实测标定，见附录） |
|---|---|---|
| T-Z1 | Hertz 模式的网格与 Hertz 量 | mx、my 相同；xc1、yc1、dx、dy 相对差 ≤ 1e-14；a1、b1、aa、bb、rho、cp、aob 相对差 ≤ 1e-13；完整数据上 h 的差 ≤ 1e-14·max h |
| T-Z2 | Hertz 模式的解 | eldiv 与十项计数相同；pn、px、py ≤ 1e-11·pmax；sx、sy ≤ 1e-10·max(\|sx\|, \|sy\|)；N = 1 时 pen、N = 0 时 fn 的相对差 ≤ 1e-11；tx、ty、mz 以 fn 为尺度 ≤ 1e-11；pmax、ptmax 相对差 ≤ 1e-11；面积相同 |
| T-F1 | module 3 显式网格、给定法向力：以库的 module 1 接触斑数据为输入 | 同 T-Z2 |
| T-F2 | module 1 按接触斑给定法向力：Rust 从型面与轮对状态出发，力取 T-F1 同样的值 | 接触斑数与网格相同；eldiv 与计数相同；pn、px、py ≤ 1e-9·pmax；approach 相对差 ≤ 1e-9；接触力同 wr_module1_solve 的 T-M1。合并斑（R11、R5.0、L-5.0）库无参照，改查自洽：以 module 1 在 N = 0 时求得的法向力为给定力时，approach 与几何压入量之差 ≤ 1e-4·pen，pn 之差 ≤ 1e-4·pmax |
| T-O1 | wx、wy | 与库的场量之差：module 3（T-Z、T-F1）≤ 1e-14；module 1（n0、n1 与 T-F2）≤ 1e-12 |
| T-O2 | ptmax | 同所在测试的 pmax 判据 |
| T-O3 | 磨耗数与磨耗密度 | 与用库的场量按第 3 节公式复算的值相比，相对差 ≤ 1e-9（以 Σ\|px·wx\| + \|py·wy\| 乘 dA 或相应的滑移量为尺度）；Σ c_j·dy 与 W、Σ s_j·dy 与 −frictional_power·1000/veloc 的相对差 ≤ 1e-12 |
| T-O4 | 官方算例 | 由 Rust 的 Σ s_j·dy 换算的摩擦功率与 42 个工况的 FRIC.POWER 打印值之差不超过末位半个单位 |
| T-R | 回归 | 全部既有测试照样通过 |

完整数据上各判据的实测最大差见附录。离散结果若有不符，先找到第一个分歧点。

## 5 测试与质量要求

- 已有公开类型的字段不变（见第 2 节开头）；`wheelrail::SolverCounts` 的路径须保留；
- 每个公开项写中文 rustdoc，注明 Fortran 位置；
- 有意的偏离逐条记入第 3 节与附录第 3 条。

## 附录：验收标定与补充

1. **标定后的判据**【运行】。实测值取自完整数据：
   - Hertz 模式 50 个算例，56,279 个单元；
   - module 3 显式网格给定法向力 332 次；
   - module 1 按接触斑给定法向力 332 个接触斑解；
   - module 1 的新输出 338 个接触斑解，即 166 个状态的 N = 0 与 N = 1；
   - 42 个官方工况。

   release 构建下验收测试用时 15 s。判据全部沿用第 4 节的暂定值，只把两处说法写确切。

   | 编号 | 判据 | 实测最大 |
   |---|---|---|
   | T-Z1 | 不变 | mx、my 全部相同；xc1、yc1、dx、dy 4.1e-16（L16）；Hertz 量 6.3e-16（L04）；h 7.4e-16·max h（L16） |
   | T-Z2 | 不变。"面积相同"写确切为：三类单元数完全相同，三项面积的相对差 ≤ 1e-14，与 wr_module1_solve 的验收测试相同 | eldiv 与十项计数全部相同；pn/px/py 3.1e-13·pmax（long）；sx/sy 1.8e-13；给定力时 pen 2.4e-15（L16），给定压入量时 fn 1.3e-15（L18）；tx、ty、mz 以 fn 为尺度不超过 7.3e-16；pmax 8.2e-15，ptmax 1.9e-14；150 项面积中 17 项差 1–5 ulp，相对差最大 6.6e-16 |
   | T-F1 | 同 T-Z2 | 离散结果全部相同；pn/px/py 9.1e-13（S7.50b ×1.25）；sx/sy 6.7e-13；pen 2.0e-15；pmax、ptmax 9.5e-14；面积逐位相同 |
   | T-F2 | 不变 | 接触斑数、网格、eldiv 与计数全部相同；pn/px/py 1.7e-10·pmax（L02 ×0.8）；approach 4.9e-12（S5.00b ×0.8）；接触力 2.9e-13·fn；pmax、ptmax 6.3e-11。合并斑自洽：approach 6.3e-8·pen（L-5.0），pn 1.7e-5·pmax（R11） |
   | T-O1 | 不变 | module 3：T-F1 逐位相同，T-Z 1.0e-17；module 1：5.5e-15 |
   | T-O2 | 不变 | T-Z、T-F1 见上；T-F2 6.3e-11；module 1 的 N = 0、N = 1 为 7.8e-11（S6.50b） |
   | T-O3 | 不变。尺度写确切为整个接触斑的绝对功：磨耗数与蠕滑功密度取 Σ(\|px·wx\| + \|py·wy\|)·dA，滑移功密度取 Σ(\|px·sx\| + \|py·sy\|)·dA；逐行密度的差先乘 dy 再除以尺度 | T-Z 4.3e-15；T-F1 1.8e-14；T-F2 1.0e-11；module 1 1.3e-10（S6.50b）；两个恒等式 3.7e-15 |
   | T-O4 | 不变 | 42 个工况全部在末位半个单位内，最大 0.95 个半单位（L19） |
   | T-R | 不变 | 全部既有测试通过；module 1 求解（wr_module1_solve）的完整回归与其附录中的实测值逐项相同 |

2. **标定依据**：
   - **面积**：
     - 库的面积是 f32(单元数)·dx·dy（contact_addon.f90:5517-5519），Rust 照此计算。T-F1 与 module 1 的网格与库逐位相同，面积也逐位相同。
     - Hertz 模式的网格由半轴生成。Rust 的 hertz3d 按设计原则用独立的 Carlson 椭圆积分，半轴与库差几个 ulp，于是 dx 差 1 ulp，面积差 1–5 ulp。
     - 诊断实验改用库的半轴重建网格后，50 个算例的网格与面积全部逐位相同。
     - 所以单元数要求完全相同，面积取 wr_module1_solve 验收测试的 1e-14。
   - **磨耗密度的尺度**：第 4 节所说的尺度即整斑尺度。逐行各自归一不适合作判据：
     - 边缘行的功只占全斑的 1e-5 左右，几何输入的差（wr_module1_solve 规格附录第 2 条，h 约 1e-13 mm）在那里被放大；
     - 例如 R07 ×1.25 的横向第 7 行（iy = 6）只占全斑滑移功的 1.5e-5，滑移功密度差 1.6e-11 N/mm；换用库的几何后降到 3.3e-16 N/mm；
     - 若按逐行归一，T-F2 最大为 8.1e-9，N = 0、N = 1 最大为 2.2e-9。
   - **T-O4**：0.95 个半单位接近 1，由打印舍入决定。Rust 的摩擦功率与库相差 1e-11 量级，打印值则是库值舍入到 4 位有效数字。

3. **接受的偏离与规格的更正**：
   - **eldiv0 给定力分支的运算次序**按本机生产库实现（以二进制为准，与 L-038 同类，见 L-045）。反汇编 `contact_addon_linux64.so` 的 `m_sdis_mp_eldiv0_` 核实了以下几点：
     - fac 按 C − ν·C 计算，C = 0.75·√π 折叠为常数 1.329340388179137；
     - penmax = fac·fnscal/√dxdy；初始上界处 fnmax = penmax·√(dxdy·ncnmax)/fac，与源码次序相同；
     - 循环外先求 1/fac，循环内 fnmid = (penmid·(1/fac))·√(dxdy·ncnmid)。

     这一次序在平局时决定二分的分支。前 k 次 penmid 都偏大时 penmid = penmax/2^k；若此时计数恰为 4^k，fnmid 在精确算术下正好等于 fnscal。L06 ×1.25 的第 5 次即如此，计数为 1024：
     - 源码次序得 fnmid = fnscal，于是降上界；
     - 生产库次序得 fnscal − 1 ulp，于是升下界。

     只有后者与库的初始接触数 1027 一致。改动后 eldiv0 的回归测试（fft_convolution）全部通过。
   - **IPOTCN = −2 的 aob**：第 3 节第 1 条写的 aob = aa/bb 不适用于 −2。
     - 库保留输入的半轴比（m_hertz.f90:76-82，cntc_getHertzContact），Rust 照此实现；
     - 若改为 aa/bb，与库的相对差为 6.5e-9；
     - −1、−3 仍由两条半轴计算。
   - **输入下限**：按库的 setter（cntc_setHertzContact，单位 mm），曲率不小于 1e-12，半轴、半轴比、scale 不小于 1e-6。在此之前先检查输入为有限正数，否则返回错误。
   - **二维给定力的半径**：显式 h（IBASE = 9）在 eldiv0 的二维分支中取 rm = 1 mm（m_sdis.f90:868-876）。
     - module 1 求解曾传入名义滚动半径；
     - 但 module 1 原先只用压入量控制，三维接触斑也不用这个半径，所以没有影响。
   - **左轮的按斑给力**：在导出网格（库的输出坐标）中冷启动并求解，自旋中心为网格原点，与 RE 83 回放相同，SteadyGS 的横向扫描顺序因此与库一致。N = 0、N = 1 两个入口仍在内部右侧视图中热启动，行为与 wr_module1_solve 相同。

4. **材料常数的组合**（L-051）：
   - 库在 setter 与 `contac` 中都调用 combin_mater（contact_addon.f90:1465，m_scontc.f90:73）。module 1 也经 `contac` 求解（m_wr_solvecp.f90:808），轮对高度迭代的幂律估计同样用组合后的 ga、nu（m_wr_totforce.f90:422、554）。
   - **二进制的实际算法**【运行】：编译器把 ν/G 改成了乘以同一个倒数，与 L-038 同类。两体相同时为

     ```text
     r  = 1/G
     ga = 2/(r + r)
     nu = ga·(ν·r + ν·r)/2
     ```

     参照数据 `tests/data/material/combin_mater.csv` 由 `tools/fortran_ref/gen_combin_mater_golden.py` 生成，共 1503 组，经 cntc_getParameters itask 2 读回，全部与上式逐位相同；按源码写法 ν/G 计算则有 251 组不同。其中 16 组在 calculate 之后再读回，与 setter 的结果相同。
   - **取值的变化**：全部样本中 ga 都等于 G。ν 在 1503 组中有 366 组改变 1 ulp，其中 [0.2, 0.35] 内的 500 组随机样本有 104 组。ν = 0.28、0.3 在 G = 82000 与 82031.25 时都不变，所以已有的参照数据和论文算例不受影响。
   - **实现**：
     - 新增公开函数 `module3::combined_material(shear_modulus: f64, poisson: f64) -> (f64, f64)`，按上式的运算次序返回 (ga, nu)；
     - `Settings::new` 先校验原始输入，再存入组合值，module 3 与 module 1 共用；`solve_patch` 中原有的组合改为经由它；
     - module 1 幂律估计中的 e_star 取组合值；其余用到 G、ν 的地方同样取组合值。
   - **验收**（`tests/material_acceptance.rs`）：

     | 编号 | 内容 | 判据 |
     |---|---|---|
     | T-C1 | `combined_material` 对 1503 组参照数据 | ga、nu 逐位相同 |
     | T-C2 | module 1：G = 82000 时，库把 ν* = 0.282 组合成 ν′ = 0.28200000000000003，ν′ 是不动点；分别以 ν*、ν′ 求解 L01、R11 | N = 0 与 N = 1 的全部输出逐位相同 |
     | T-C3 | module 3：同一对 ν，Hertz 模式与显式网格各一例 | 全部输出逐位相同 |
     | T-C4 | 回归 | 已有测试全部通过；`examples/paper_case2` 的 results.csv 与修正前逐字相同 |

     实测【运行】：T-C1 的 1503 组逐位相同；T-C2 的 L01、R11 在 N = 0 与 N = 1 下逐位相同；T-C3 两例逐位相同；T-C4 论文算例的 29 份输出 CSV 修正前后逐字相同。
