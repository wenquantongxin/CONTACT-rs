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
2. **尾缘接触**：接触区触及潜在接触区的尾缘列时，SteadyGS（G = 0、3、4）与 GDsteady（G = 5）都由它代替，松弛参数取缺省值。SteadyGS 要把面力差传到尾缘外的一列，所以需要尾缘护带；ConvexGS 直接对面力求和，不需要。

**范围**：T、F、P、I、L、M、K、χ、dq、maxout 的取值与 steady_rolling.md 第 1 节相同。求解器为 ConvexGS：

| 情形 | 条件 | (omegah, omegas) |
|---|---|---|
| 指定使用 | 调用方选择 ConvexGS | 调用方给定 |
| 尾缘接触 | 其他算法，且尾缘列有接触单元 | ncon ≤ 25 为 (1.0, 1.0)，否则 (0.5, 0.5) |

**不包括**：
- G = 2 时的其他滚动方向和 dq ≠ dx；
- T = 1、2 的 ConvexGS：平移与瞬态滚动缺省用 TangCG；
- 塑性、第三体层、灵敏度；
- 速度相关摩擦。

## 2 公共 API（契约）

```rust
pub mod tangential {
    pub enum RollingAlgorithm {
        // 已有：SteadyGs（缺省）、GdSteady(GdParams)
        /// 全程使用 ConvexGS（G = 2）。松弛参数须为有限正数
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
}
```

- `solve_steady_rolling`、`solve_steady_rolling_from`、`module3::solve_patch`、`wheelrail` 的各入口签名不变。尾缘有接触时，它们从返回 `TrailingEdgeContact` 改为返回 ConvexGS 的解。
- `solve_steady_rolling_with_algorithm` 与 `ContactWorkspace::algorithm` 接受新的变体。
- 选择 `GdSteady` 而尾缘有接触时，用尾缘接触情形的 ConvexGS 求解，`GdStats::unsupported` 与 `GdStats::fallbacks` 各加一。`fallbacks` 的说明改为"转入其他求解器的总次数"。前缘接触与 χ = π 仍按原有规则改用 SteadyGS。
- `inner_iterations`、`history` 对 ConvexGS 记录扫描。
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

离散方程因此与 SteadyGS 相同：s = W + Σ csv·p 与 s = W + Σ cs·dp 只差求和的写法。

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

**主循环**：当 dif ≥ difid 且 itgs < maxgs 时执行。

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

### 3.4 TANG 循环与输出

与 steady_rolling.md 3.6 节相同，把其中的 SteadyGS 换成 ConvexGS。发散（info = 3）时只报告 converged = false。

### 3.5 潜在接触区边界上的接触单元数（m_gridfunc.f90:437-490）

Fortran 求解成功时，`cntc_calculate` 以正的返回值给出这个数。设网格为 mx × my：

- mx ≥ 3 时逐行检查，否则只检查首行和末行；
- 被检查的行若是首行或末行，且 my ≥ 3，则计入该行全部接触单元；否则只计入该行首、末两列的接触单元；
- 只有一行、一列时，同一单元只计一次。

## 4 错误契约

在 steady_rolling.md 第 4 节的基础上：

| 情况 | 结果 |
|---|---|
| 尾缘列有接触单元 | 由 ConvexGS 求解，不再是错误 |
| omegah、omegas 不是有限正数 | `InvalidSolverParams` |
| K≠0，即 (1,3)、(2,3) 平面不全为零 | `CouplingNotSupported`，与所用求解器无关 |
| 使用 ConvexGS 而影响系数带平移，或不是弹性核 | `InfluenceNotPlain` |

有意偏离：Fortran 把 omegah、omegas 的下限静默取为 1e-20（contact_addon.f90:1176-1177），Rust 对非正值返回错误。

## 5 测试与质量要求

**模块内单元测试**，至少覆盖：

- χ = π 时按下标递减处理，结果等于 χ = 0 问题的点对称镜像；
- 行求和与逐项求和逐位相同，包括含空行、行内有空隙和接触区占满整行的网格；
- 第 1000 次扫描之后跳过滑移单元，计数仍包含它们；
- 尾缘接触情形的两档松弛参数；
- `GdSteady` 遇尾缘接触时的解与缺省算法逐位相同，并记入统计；
- 成批求解时，尾缘有接触的切向问题和选择 `ConvexGs` 的切向问题没有交给设备，法向问题照常交出，结果与逐个求解逐位相同；
- 新的错误；
- `edge_contacts` 在一行、两列和一般网格上的计数。

**性能**：每次扫描的计算量与 SteadyGS 同级。行求和沿用 SteadyGS 的成组计算方式：扫描一行时，其他行的面力不变。

**质量要求**：`cargo fmt --check`、`cargo clippy --workspace --all-targets -- -D warnings`、`cargo test --workspace`、`cargo doc --no-deps` 全部通过；不引入外部依赖；rustdoc 用中文，注明 Fortran 行号。

## 6 验收（`tests/convexgs_acceptance.rs`）

数据在 `tests/data/convexgs/`，由 `tools/fortran_ref/gen_convexgs_golden.py` 生成，共 19 个算例、24 次运行：

- A 组：G = 2，尾缘有护带；
- B 组：G = 0，尾缘有接触：恰好触及、被截断、二维条带、ncon ≤ 25、占满网格、两个分开的接触区、达到扫描上限；
- C 组：scale = 1 的 Hertz 网格；
- D 组：超过 1000 次扫描，以及 omega = 1.5 时发散。

B、C 两组中，生成器还核对了 G = 2（松弛参数取缺省值）与 G = 5 的结果同 G = 0 逐位相同。

**容差依据**：1 ulp 输入扰动下，Fortran 自身的解最多变化 3.4e-14·qmax，单元状态从未改变（发散的 D2 除外，为 4.9e-12·qmax）。

| 编号 | 内容 | 判据 |
|---|---|---|
| T-V1 | 用 Fortran 的 pn 与接触集作输入（D2 除外的全部运行） | 单元状态逐个相同；每次扫描的 (nadh, nslip) 与日志相同；dif 的比较同 T-R1；\|Δq\| ≤ 1e-11·qmax；滑移单元的 sx、sy \|Δ\| ≤ 1e-11·smax；力 \|ΔF\| ≤ 1e-11·μFn，力矩 \|ΔMz\| ≤ 1e-11·μFn·L，L 为网格的半对角线 |
| T-V2 | 发散算例 D2：每次调用都达到扫描上限，TANG 循环多轮重新求解 | 各轮逐次扫描的计数与日志全部相同，converged = false，\|Δq\| ≤ 1e-9·qmax |
| T-V3 | 与 SteadyGS 互校，不依赖 Fortran：随机接触集，尾缘有护带，两种方向，eps = 1e-12 | 单元状态相同，\|Δq\| ≤ 1e-9·qmax |
| T-V4 | 尾缘有接触的问题在尾缘外补一列空单元后用 SteadyGS 求解 | 同 T-V3 |
| T-V5 | module 3 全路径（B、C 两组）：由几何与载荷求到输出 | 接触集与单元状态相同；力与压入量、面力的容差同 T-R2；`edge_contacts` 等于库的返回值 |
| T-V6 | 入口与算法选择 | `GdSteady` 与缺省算法逐位相同；`ConvexGs { 0.5, 0.5 }` 在 ncon > 25 时与缺省算法逐位相同；非法松弛参数返回 InvalidSolverParams，带平移的影响系数返回 InfluenceNotPlain，K≠0 返回 CouplingNotSupported |
| T-V7 | module 1 按接触斑给定法向力，使接触区触及尾缘 | 求解收敛，法向力等于给定值，切向力不超过 μN，`edge_contacts` > 0 |
