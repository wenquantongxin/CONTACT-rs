# 规格：稳态滚动 ConvexGS（G = 2 与尾缘接触）

- Fortran 来源（只读，上游 CONTACT 的 `src/`）：
  - `m_solvpt.f90:1947-2322`（`cnvxgs`），`:2779-3308`（`plstrc`）。下文不带文件名的行号都指 m_solvpt.f90
  - `m_stang.f90:128-217`：尾缘计数、求解器选择与松弛参数
  - `m_visc.f90:205-360`（`sgencr`）：影响系数 cs、cv 与 csv
  - `m_leadedge.f90:92-394`（`sxbnd`、`subnd`）：前缘修正，dq = dx 时不起作用，见 3.1 节
  - `m_aijpj.f90:97-254`（`gf3_AijPj`）
  - `m_gridfunc.f90:437-490`（`eldiv_count_atbnd`），`contact_addon.f90:3892-3900`：潜在接触区边界上的接触单元数
- 依赖：[steady_rolling.md](steady_rolling.md)（右端项、`plstrc`、TANG 循环、输出、rms、facnel）与 [inflcf_elastic.md](inflcf_elastic.md)（带平移的影响系数）。
- 方法来源：CONTACT 的 ConvexGS，即以面力为未知量、逐单元处理库仑约束的非线性块 Gauss-Seidel 法。

## 1 问题与范围

ConvexGS 与 SteadyGS 求解同一个稳态滚动问题。Fortran 在两种情形下使用它：

1. **指定使用**（G = 2）：松弛参数由调用方给出；
2. **尾缘接触**：接触区触及潜在接触区的尾缘列时，SteadyGS（G = 0、3、4）与 GDsteady（G = 5）都由它代替。G = 0、4、5 时松弛参数取缺省值；G = 3 时保留调用方给出的松弛参数（m_stang.f90:191-217），在 Rust 中相当于直接选择 `ConvexGs` 并给出这两个参数。SteadyGS 要把面力差传到尾缘外的一列，所以需要尾缘护带；ConvexGS 直接对面力求和，不需要。

**范围**：T、F、P、I、L、M、K、χ、dq、maxout 的取值与 steady_rolling.md 第 1 节相同。求解器为 ConvexGS：

| 情形 | 条件 | (omegah, omegas) |
|---|---|---|
| 指定使用 | 调用方选择 ConvexGS | 调用方给定，均为有限值且在闭区间 [0.001, 1.9] 内 |
| 尾缘接触 | `SteadyGs` 或 `GdSteady`，且尾缘列有接触单元 | ncon ≤ 25 为 (1.0, 1.0)，否则 (0.5, 0.5) |

**不包括**：
- G = 2 时的其他滚动方向和 dq ≠ dx；
- T = 1、2 的 ConvexGS：平移与瞬态滚动缺省用 TangCG；
- 塑性、第三体层、灵敏度；
- 速度相关摩擦。

## 2 公共 API（契约）

```rust
pub mod tangential {
    pub enum RollingAlgorithm {
        // 已有：SteadyGs（缺省）、GdSteady(Convolution)
        /// 全程使用 ConvexGS（G = 2）。松弛参数须为有限值且在闭区间 [0.001, 1.9] 内。
        ConvexGs { omegah: f64, omegas: f64 },
    }

    pub enum TangentialError {
        // 删去 TrailingEdgeContact：尾缘接触改由 ConvexGS 求解
        /// 影响系数带有平移，或不是弹性核
        InfluenceNotPlain,
        // 其余不变
    }
}

pub mod module3 {
    pub struct SolverCounts {
        // 已有字段不变
        /// 潜在接触区边界上的接触单元数，非零表示潜在接触区可能偏小
        pub edge_contacts: usize,
    }

    pub struct PatchResult {
        // 已有字段不变
        /// 法向迭代在步数上限内达到容差
        pub normal_converged: bool,
        /// 切向迭代在扫描与轮数上限内达到容差，单元划分稳定
        pub tangential_converged: bool,
    }
}
```

- `solve_steady_rolling`、`solve_steady_rolling_from`、`module3::solve_patch`、`wheelrail` 的各入口签名不变。尾缘有接触时，它们从返回 `TrailingEdgeContact` 改为返回 ConvexGS 的解。
- `solve_steady_rolling_with_algorithm` 与 `ContactWorkspace::algorithm` 接受新的变体。
- 选择 `GdSteady` 而尾缘有接触时，用尾缘接触情形的 ConvexGS 求解，`GdStats::unsupported` 与 `GdStats::fallbacks` 各加一。`fallbacks` 的说明改为"转入其他求解器的总次数"。前缘接触与 χ = π 仍按原有规则改用 SteadyGS。
- `inner_iterations`、`history` 对 ConvexGS 记录扫描。
- **未收敛**：到达上限时，module 3 与 module 1 的各入口仍返回 `Ok` 和当时的解，由 `PatchResult::normal_converged`、`tangential_converged` 说明是否收敛。按型面标记的入口与 C 接口把未收敛当作失败。
- `SolverCounts::edge_contacts` 对 module 3 与 module 1 都给出。`wheelrail::PatchLoads::edge_contacts` 与它取同一个计数。
- **批设备**：尾缘有接触的切向问题，以及工作区选择 `ConvexGs` 时的切向问题，不交给 `BatchDevice`，都在主机上求解。法向问题照常交给设备。这样，求解器的选择与有没有设备、是哪种设备无关。
- **C 接口**：函数与结构体不变。尾缘有接触的车轮从报错变为正常返回；未达到容差时照旧报错。边界上的接触单元数不作为失败码。

## 3 兼容语义

### 3.1 影响系数（m_visc.f90:205-360）

```text
xs = cos(χ)·dq，ys = sin(χ)·dq
cs = 弹性核，平移 (0, 0)
cv = 弹性核，平移 (xs, ys)
csv(ix, iy, k, l) = cs(ix, iy, k, l) − cv(ix, iy, k, l)，k, l ∈ {1, 2}
```

- cs 即输入的影响系数。cv 用同一泊松比、同样的矩阵尺寸和间距另算，泊松比由 `InfluenceMatrix::plain_elastic_poisson` 取得，取不到时返回 `Err(InfluenceNotPlain)`。
- cv 按平移后的坐标用解析公式求出，不用 cs 的下标平移代替：下标平移到不了最外一列，接触区占满整行时会出错。
- m_visc.f90:140 的 `use_dq_scaling` 为 `.false.`，所以缩放因子 facdq = 1。
- **前缘修正不起作用**：ConvexGS 把前缘放在末个接触单元之后 1.0·dx 处，单元走过一步时在接触区内的比例为 facdt = min(1, dx/dq)。dq = dx 时 facdt = 1，没有单元使用前缘方程（1b），所以不需要 `sxbnd`、`subnd`。

χ 恰为 0 或 π 时，离散方程因此与 SteadyGS 相同：s = W + Σ csv·p 与 s = W + Σ cs·dp 只差求和的写法。χ 偏离 0 或 π 而在 0.01 rad 以内时，两种求解器都接受，但方程不同：ConvexGS 按实际的 χ 平移弹性核，SteadyGS 的 dp 只沿本行移动一列。Fortran 也是如此。

### 3.2 求解器选择（m_stang.f90:128-184）

记 T 为尾缘列有接触单元的情形，尾缘列 ixsta 的定义见 steady_rolling.md 3.1 节。按下列顺序判断：

1. 空接触集：返回零解；
2. 选择 `ConvexGs`：用给定的松弛参数求解；
3. T 成立：用缺省松弛参数的 ConvexGS 求解；
4. 其余：按所选算法求解，与现有实现相同。

每一轮 TANG 调用都用同一个求解器：T 只取决于固定的接触集。判断放在一个共用函数里，切向入口与把问题交给批设备之前都用它。

### 3.3 扫描（:1998-2322）

**状态**：面力 p、单元状态、滑移 ss，以及本次调用的扫描计数。首次调用从初值开始，后续调用沿用。

**次序**（:1998-2010）：接触单元按全网格下标递增编号。|χ| < 0.01 时从首个走到末个，|χ − π| < 0.01 时从末个走到首个，因此 χ = π 时行也按 iy 递减处理。两种情形下，每行都从尾缘走向前缘。

**自身系数**（:2041-2044）：coef_kl = fl(fl(1/G)·csv(0, 0, k, l))。

**初始化**：facnel、itgs、dif、difid 与 steady_rolling.md 3.4 节相同。

**主循环**：当 dif ≥ difid 且 itgs < maxgs 时执行，另见本节末的几处偏离。

1. itgs += 1，dif = 0。
2. 按上述次序处理每个接触单元 i。当 itgs ≤ 1000，或 itgs 为偶数，或 i 当前为 H 时：

   ```text
   s_k = W_ik + AijPj(i, k, p)，k ∈ {1, 2}
   AijPj(i, k, p) = fl(1/G) · Σ_jy Σ_{l=1,2} Σ_jx csv(ix−jx, iy−jy, k, l)·p_{(jx,jy),l}
   ```

   - 求和的行范围与累加顺序同 steady_rolling.md 3.4 节的 AijPj。用到的是当前的 p，包括本轮已更新的单元。
   - 以 (p_i, 状态_i, s, coef, omegah, omegas) 调用 `plstrc`，得到新的面力 pr、状态和 s。
   - dif = fl(fl(dif + (p_i1 − pr1)²) + (p_i2 − pr2)²)，然后 p_i ← pr，ss_i ← s。

   其余的单元（第 1000 次之后奇数次扫描中的滑移单元）保持不变。

3. 全部接触单元按当前状态计数，包括本次跳过的单元。
4. dif = √(dif/(2·ncon))，difid = eps·max(1e-6, facnel·rms(p))。若 itgs = 1，记 dif1 = dif。
5. 向 history 追加 (call, itgs, nadh, nslip, dif, difid)。

**退出**（:2280-2300）：conv、err、info 的定义与 steady_rolling.md 3.4 节相同，包括单精度的 0.997。

**有意偏离：跳过滑移单元的扫描**。Fortran 只按本次更新过的单元计算 dif。第 1000 次之后的奇数次扫描不更新滑移单元，全部单元都在滑移时 dif = 0，没有求解就报告收敛（LEDGER L-058）。Rust 在这种扫描结束时另求 dif_S，即各个被跳过的单元上一次更新的改变量，按同一公式求均方根；dif_S ≥ difid 时不结束迭代。`history` 仍记录本次扫描的 dif。

**有意偏离：很小的松弛参数**。dif 是松弛之后的改变量，与松弛参数成正比，停止时的误差约为 eps 的 10/ω 倍。ω 很小时，离解还很远 dif 就小于 difid，Fortran 照样报告收敛（LEDGER L-060）。Rust 在判断是否收敛的各处（主循环的条件、上一条的 dif_S 与 `converged`）都以 difid·min(1, ω/0.1) 作门槛，ω = min(omegah, omegas)。两个参数都不小于 0.1 时与 Fortran 相同，`history` 仍记录 difid。松弛参数更小时，角度的增量会在加法中舍入为零，任何门槛都不起作用，所以小于 0.001 的值不接受。松弛参数接近 2 时，与局部解方向相反的面力转过将近一整圈，几乎回到原处，改变量同样很小，所以大于 1.9 的值也不接受。

**有意偏离：很长的接触区**。门槛再乘[稳态滚动规格第 3.4 节](steady_rolling.md#34-steadygs2326-2755)定义的长接触段系数。

**有意偏离：收敛时核对累积修正**。上述条件全部满足后按[稳态滚动规格第 3.4 节](steady_rolling.md#收敛时核对累积修正)核对，c 仍取 cs 的自身系数。第 1000 次之后跳过的单元沿用上一次更新前的 p_i、s_i。未通过就继续扫描，到 maxgs 仍未通过则 converged = false。

### 3.4 TANG 循环与输出

与 steady_rolling.md 3.6 节相同，把其中的 SteadyGS 换成 ConvexGS。发散（info = 3）时只报告 converged = false。

### 3.5 潜在接触区边界上的接触单元数（m_gridfunc.f90:437-490）

Fortran 求解成功时，`cntc_calculate` 以正的返回值给出这个数。设网格为 mx × my：

- mx ≥ 3 时逐行检查，否则只检查首行和末行；
- 被检查的行若是首行或末行，且 my ≥ 3，则计入该行全部接触单元；否则只计入该行首、末两列的接触单元；
- 只有一行、一列时，同一单元只计一次。

mx < 3 时中间各行、my < 3 时中间各列不在检查之列，因此窄网格上这个数为零不说明尾缘没有接触。求解器的选择另按 3.2 节的 T 判断。

## 4 错误契约

在 steady_rolling.md 第 4 节的基础上：

| 情况 | 结果 |
|---|---|
| 尾缘列有接触单元 | 由 ConvexGS 求解，不再是错误 |
| omegah、omegas 任一非有限或在闭区间 [0.001, 1.9] 外 | `InvalidSolverParams` |
| K≠0，即 (1,3)、(2,3) 平面不全为零 | `CouplingNotSupported`，与所用求解器无关 |
| 使用 ConvexGS 而影响系数带平移，或不是弹性核 | `InfluenceNotPlain` |

**有意偏离**。Fortran 把 omegah、omegas 的下限静默取为 1e-20（contact_addon.f90:1178-1179）。Rust 按上表拒绝非法输入，原因见第 3.3 节。

## 5 测试与质量要求

**模块内单元测试**，至少覆盖：

- χ = π 时按下标递减处理，结果等于 χ = 0 问题的点对称镜像；
- 行求和与逐项求和逐位相同，包括含空行、行内有空隙和接触区占满整行的网格；
- 第 1000 次扫描之后跳过滑移单元，计数仍包含它们；全部单元滑移而没有收敛时，不因跳过而报告收敛；
- 单格滑移热启动时，分别用第 1 扫和第 1001 扫检验小松弛参数收紧的门槛与跳扫时的上次改变量。两例均达到扫描上限，返回未收敛；
- 从滑移的解热启动到零蠕滑，1、2、4 个接触单元均恢复粘着，解有限。单格另取横向蠕滑率 1e-200，核对微小非零响应；
- 尾缘接触情形的两档松弛参数；
- `GdSteady` 遇尾缘接触时的解与缺省算法逐位相同，并记入统计；
- 成批求解时，尾缘有接触的切向问题和选择 `ConvexGs` 的切向问题没有交给设备，法向问题照常交出，结果与逐个求解逐位相同；
- 新的错误；
- `edge_contacts` 在一行、两列和一般网格上的计数。

**性能**：每次扫描的计算量与 SteadyGS 同级。行求和沿用 SteadyGS 的成组计算方式：扫描一行时，其他行的面力不变。

**质量要求**：`cargo fmt --check`、`cargo clippy --workspace --all-targets -- -D warnings`、`cargo test --workspace`、`cargo doc --no-deps` 全部通过；不引入外部依赖；rustdoc 用中文，注明 Fortran 行号。

## 6 验收（`tests/convexgs_acceptance.rs`）

以下各项按所列算例验收。全滑移长条的误差口径、极小面力的绝对误差限和 L-065 至 L-068 的四例回归见[稳态滚动规格第 6.1 节](steady_rolling.md#61-稳态滚动的精度边界)。

数据在 `tests/data/convexgs/`，由 `tools/fortran_ref/gen_convexgs_golden.py` 生成，共 20 个算例、25 次运行：

- A 组：G = 2，尾缘有护带，其中 A7 的滚动方向 χ = 0.009；
- B 组：G = 0，尾缘有接触：恰好触及、被截断、二维条带、ncon ≤ 25、占满网格、两个分开的接触区、达到扫描上限；
- C 组：scale = 1 的 Hertz 网格；
- D 组：超过 1000 次扫描，以及 omega = 1.5 时发散。

读表时核对算例、运行和单元坐标的唯一性，坐标须在网格内。按场数据统计的粘滑单元数须等于 `nadh`、`nslip`，扫描记录数须等于 `nhist`。每轮从 1 连续编号，各次扫描的粘滑单元总数须与接触单元数相同。

B、C 两组中，生成器还核对了 G = 2（松弛参数取缺省值）与 G = 5 的结果同 G = 0 逐位相同。

**容差依据**：输入有 2⁻⁵² 的相对扰动（一到两个 ulp）时，Fortran 自身的解最多变化 3.4e-14·qmax，单元状态从未改变（发散的 D2 除外，为 4.9e-12·qmax）。

参考尺度 qmax 取库面力各分量绝对值的最大值。smax 取库滑移各分量绝对值的最大值与 max(|cksi|, |ceta|) + L·|cphi| 中的较大者，L 为网格半对角线。

| 编号 | 内容 | 判据 |
|---|---|---|
| T-V1 | 用 Fortran 的 pn 与接触集作输入（A、B、C 组） | 单元状态、TANG 轮数、扫描次数与每次扫描的 (nadh, nslip) 相同。逐扫比较 dif 与 difid，各允许日志值的 0.6% 加 1e-11·qmax。面力、滑移的分量差分别 ≤ 1e-11·qmax、1e-11·smax。力分量差 ≤ 1e-11·μFn，\|ΔMz\| ≤ 1e-11·μFn·L。库把小于 0.5·eps·μFn 的力矩输出为零，参照为零时力矩容差另加 0.5·eps·μFn |
| T-V2 | 发散算例 D2：每次调用都达到扫描上限，TANG 循环多轮重新求解 | 8 轮共 96 次扫描，轮次、轮内序号和粘滑计数逐条与日志相同，converged = false，\|Δq\| ≤ 1e-9·qmax |
| T-V3 | 与 SteadyGS 互校，不依赖 Fortran：随机接触集，5 至 34 列，尾缘有护带，两种方向，eps = 1e-12 | 单元状态相同，\|Δq\| ≤ 1e-9·qmax |
| T-V4 | 尾缘有接触的问题在尾缘外补一列空单元后用 SteadyGS 求解 | 同 T-V3 |
| T-V5 | module 3 全路径（B、C 两组）：由几何与载荷求到输出 | 接触集与单元状态相同；压力、法向力与压入量的相对差不超过 1e-9；切向力与力矩同 T-V1，面力另加 2μ·\|Δpn\|；两个收敛标志与实际相符；`edge_contacts` 等于库的返回值 |
| T-V6 | 入口与算法选择 | `GdSteady` 与缺省算法逐位相同；`ConvexGs { 0.5, 0.5 }` 在 ncon > 25 时与缺省算法逐位相同；非法松弛参数返回 InvalidSolverParams，带平移的影响系数返回 InfluenceNotPlain，K≠0 返回 CouplingNotSupported |
| T-V7 | module 1 按接触斑给定法向力，使接触区触及尾缘 | 两个收敛标志为真，法向力等于给定值，切向力不超过 μN，`edge_contacts` > 0；迭代上限取 40 与 3 时，未收敛的状态传到 `PatchSolution` |
| T-V8 | 库不加提示就出错的情形（L-058 至 L-060、L-062）：全部单元滑移时跳过扫描；滑移的解作初值而自由滑移为零或平方下溢；松弛参数很小；2,048 列的接触从反向蠕滑的解热启动 | 第一种不报告收敛，松弛参数为 1 时与库的正确解相同；第二种收敛到零面力；第三种收敛的解与松弛参数为 1 时相差不超过 300·eps·qmax；第四种不在离解很远时报告收敛 |
| T-V9 | T-R7 的问题：接触区触及尾缘，由缺省入口自动改用 ConvexGS；首尾留空列，指定使用 ConvexGS（L-063） | 两种入口分别按 [T-R7](steady_rolling.md#61-稳态滚动的精度边界) 验收，包括热启动首扫、Fx、Fy、Mz 的独立参照、接触集和面力积分 |

**D1**：松弛参数为 0.015。库在第 1939 次扫描后停止，这次扫描跳过了滑移单元，而它们上一次的改变量还是 difid 的 52 倍。Rust 按 3.3 节继续到收敛。T-V1 对 D1 核对前 1939 次扫描；面力、滑移与库相差不超过 1e-8，合力与力矩不超过 5e-11；与 SteadyGS 相差分别不超过 5e-10 与 5e-12。
