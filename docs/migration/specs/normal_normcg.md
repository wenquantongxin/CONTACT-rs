# 规格：法向接触求解 NormCG（C 层第二步）

- 版本：v1，2026-12-06，Claude 起草，交给用户的 Codex 线程实现（任务 C4）
- Fortran 来源（只读）：
  - `/home/yaoyao/Documents/myProjects/CONTACT/src/m_solvpn.f90:25-470`（`normcg`），下文的行号都指这个文件
  - 调用方 `m_snorm.f90:31-241`（`snorm`）
  - 矩阵向量乘 `m_aijpj.f90`（`gf3_VecAijPj`、`gf3_AijPj`）
  - 网格函数 `m_gridfunc.f90`（`gf3_dot`、`gf3_rms`、`gf3_proj_avg`、`gf3_sum`）
- 依赖：[specs/inflcf_elastic.md](inflcf_elastic.md)，本步用到 `InfluenceMatrix` 的 (3,3) 分量。
- 方法来源：Vollebregt (2014), *J. Comput. Phys.* 257，即带有效集的共轭梯度法（Polak–Ribière）。

## 1 问题与范围

在 mx×my 的均匀网格（单元中心）上求解无摩擦法向接触问题。

**给定**：
- 未变形距离 h（正值为分离，负值为贯入）
- 影响系数 A = cf(·,·,3,3)/G
- 控制方式：压入量 pen，或总法向力 Fn

**求解**：
- 压力 p ≥ 0
- 接触单元集
- 力控制时求 pen，压入控制时求 Fn

**离散互补条件**：
- 接触单元：h + A·p − pen = 0，p ≥ 0
- 外部单元：h + A·p − pen ≥ 0，p = 0
- 力控制时还要求 dx·dy·Σp = Fn

**范围**：对应 Fortran 中 `normcg` 在以下取值时的执行路径：
- `use_fftprec = .false.`（不用预条件器）
- `is_sens = .false.`
- `geom%iplan ≠ 4`（单接触斑）

矩阵向量乘用**直接求和**，对应 Fortran 不带 MKL 编译时的代码路径。

**另外复现 `snorm` 中的两步**：
- 进入求解前把外部单元的压力置零（m_snorm.f90:116-123）；
- 压入控制时由 dx·dy·Σp 算出 Fn（m_snorm.f90:185）。

**不包括**：
- 切向耦合项 htang（无摩擦）
- 柔性层（`normcg_flx`）
- 灵敏度
- FFT

## 2 公共 API（契约）

验收测试按此编写，名称不得改动。

```rust
// src/lib.rs 增加 pub mod normal;
pub mod normal {
    use crate::influence::InfluenceMatrix;

    #[derive(Clone, Copy, Debug, PartialEq)]
    pub struct UniformGrid { pub mx: usize, pub my: usize, pub dx: f64, pub dy: f64 }

    #[derive(Clone, Copy, Debug, PartialEq)]
    pub enum NormalControl { Penetration(f64), Force(f64) }

    #[derive(Clone, Copy, Debug, PartialEq)]
    pub struct SolverParams { pub maxcg: usize, pub eps: f64 }

    /// 初始估计（对应 IESTIM 继承的单元划分和压力）
    #[derive(Clone, Copy, Debug)]
    pub struct InitialState<'a> { pub in_contact: &'a [bool], pub pressure: &'a [f64] }

    #[derive(Clone, Copy, Debug)]
    pub struct NormalProblem<'a> {
        pub grid: UniformGrid,
        /// 未变形距离，长度 mx*my，下标 i = ix + mx*iy（x 方向最快，与 Fortran 的 ii 一致）
        pub h: &'a [f64],
        /// 必须用相同的 dx、dy 计算，且 mx、my 不小于 grid 的对应值
        pub influence: &'a InfluenceMatrix,
        /// 组合剪切模量 G，位移 = cf·p/G
        pub shear_modulus: f64,
        pub control: NormalControl,
        pub solver: SolverParams,
        /// None 表示全部为外部单元、压力为零
        pub initial: Option<InitialState<'a>>,
    }

    #[derive(Clone, Debug, PartialEq)]
    pub struct NormalSolution {
        pub pressure: Vec<f64>,
        pub in_contact: Vec<bool>,
        pub pen: f64,
        pub fn_total: f64,
        pub iterations: usize,
        /// 末次的 rms_upd，即 Fortran 输出的 err
        pub err: f64,
        /// 退出时满足了 !lchanged && rms_upd <= eps*rms_xk
        pub converged: bool,
    }

    pub fn solve_normal(problem: &NormalProblem) -> Result<NormalSolution, NormalError>;

    /// 实现 Display 和 std::error::Error
    #[derive(Clone, Debug, PartialEq)]
    pub enum NormalError { /* 见第 4 节 */ }
}
```

`InfluenceMatrix` 需要 dx、dy 的访问方法时可以补充，但不能改动已有的公共签名。

## 3 兼容语义（逐行复现 normcg，:25-470）

### 3.1 记号

- npot = mx·my，dxdy = dx·dy，tiny = 1e-20。
- 两种单元状态：接触（Fortran 中 el ≥ Adhes）和外部（Exter）。

### 3.2 集合运算

运算顺序都按单元下标 0..npot 递增。

| 运算 | 定义 |
|---|---|
| dot(a,b) | 对接触单元求 Σ a·b |
| rms(v) | √(Σ v² / n)，只对接触单元求和，n 为接触单元数；n=0 时按 Fortran 的处理（见 m_gridfunc.f90:1467 起） |
| proj_avg(v) | 只对接触单元减去均值 |
| sum_all(p) | 对全部单元求 Σ p |

### 3.3 矩阵向量乘 matvec(S, v)

对集合 S 中的单元 i 计算：

```text
q_i = (1/G) · Σ_j cf(ix_i−ix_j, iy_i−iy_j, 3, 3) · v_j
```

- S 可以是"接触单元"或"全部单元"，不在 S 中的单元保持 q 原值不变。
- 求和只需遍历 v 非零的单元，结果不受遍历方式影响；按行累加即可（参见 m_aijpj.f90:139-164）。

### 3.4 初始化

```text
numinn = 3 (npot ≤ 150)；2 (npot ≤ 400)；否则 1
初始状态：来自 initial，或全部为外部单元、压力为零；外部单元压力置零（snorm 的做法）
Force：pen = 0
rhs_i = pen − h_i（全部单元）
hsmin = min h（全部单元）
```

**零接触的提前返回**：Penetration 且 hsmin − pen ≥ 0 时，返回零压力、全部外部、iterations = 0、err = 0、Fn = 0、converged = true。

**接触集为空时的初始选择**：若 ncon ≤ 0：

```text
hsmax = max h
htrsh = hsmin + 0.1·max(hsmax − hsmin, 1e-10)
h_i < htrsh 的单元置为接触单元
```

**Force 的初值缩放**：

```text
fk = dxdy·sum_all(p)
若 |fk| < 1e-3·Fn：接触单元 p = Fn/(dxdy·ncon)
否则：接触单元 p ·= Fn/fk
```

**初始残差**：

```text
res = 0（全部单元）
接触单元 res = rhs − matvec(接触单元, p)
Force：proj_avg(res)
rz2 = 0，itcg = itinn = itchg = 0，rms_xk = 1，rms_upd = 2·eps·rms_xk，lchanged = false
v、r_prv、dd 初值为 0
```

### 3.5 主循环（:192-422）

当 `(lchanged || rms_upd > eps·rms_xk) && itcg < maxcg` 时，每轮执行：

**更新方向和压力**：

1. itcg += 1，itinn += 1。
2. z = res（全部单元，不用预条件器）。Force 时 proj_avg(z)。
3. rz1 = rz2，rz2 = dot(z, res)。
4. 若 itcg ≤ 1 或 rz1 < tiny：接触单元 v = z；否则：

   ```text
   rrprv = dot(z, r_prv)
   beta = max(0, (rz2 − rrprv)/max(tiny, rz1))
   接触单元 v = beta·v + z
   ```

5. Force 时 proj_avg(v)。
6. q = matvec(接触单元, v)。Force 时 proj_avg(q)。
7. rv = dot(res, v)，vav = dot(q, v)。
   - 若 |vav| > 1e-32 且 ncon == 1：alpha = rv/vav；
   - 否则 alpha = rv/max(tiny, vav)。
8. 接触单元 p += alpha·v。
9. rms_upd = |alpha|·rms(v)。itcg == 1 时记 rms_upd1 = rms_upd。
10. 若 itcg ≤ 3 或 itcg % 10 == 0：rms_xk = rms(p)。
11. r_prv = res（全部单元）。

**12a. 内层分支**：若 itinn < numinn 且 rms_upd ≥ eps·rms_xk，则接触单元 res −= alpha·q，本轮结束。

**12b. 有效集检查分支**：否则执行以下步骤。

1. 负压移出：接触单元中凡 p < 0 者，改为外部单元，p = 0，ncon −= 1，lchg_negpn = true。
2. 若 ncon ≤ 0：hsmin = min h；h_i ≤ hsmin + 1e-5 的单元置为接触单元，p = 0，lchg_negpn = true。这里的 1e-5 是带单位的绝对常数。
3. 力重新缩放：若为 Force 且 lchg_negpn：

   ```text
   fk = dxdy·sum_all(p)
   若 |fk| < 1e-3·Fn：接触单元 p = 1；fk = sum_all(p)   // 注意此处不乘 dxdy，照样复现，见 LEDGER L-024
   接触单元 p ·= Fn/fk
   ```

4. 计算全部单元的 dd：

   ```text
   dd = matvec(全部单元, p) − rhs
   ```

5. Force 时：

   ```text
   davg = Σ_接触 dd / ncon     // 在投影之前计算
   proj_avg(dd)               // 只改接触单元
   ```

6. 残差重置：res = 0（全部单元）；接触单元 res = −dd。
7. 外部贯入并入：外部单元中凡 dd_i − davg < 0 者，改为接触单元，ncon += 1，res_i = −(dd_i − davg)，lchg_intpen = true。davg 不是 Force 时为 0。
8. 外部单元的 v 置零。
9. itinn = 0；lchanged = lchg_intpen || lchg_negpn；若 lchanged，itchg += 1。

### 3.6 收尾（:423-460）

1. Force 时 pen = davg。
2. 计算收敛率：

   ```text
   conv = 1
   若 rms_upd·rms_upd1 > 0 且 itcg > 1：conv = exp(ln(rms_upd/rms_upd1)/(itcg−1))
   ```

3. 发散判定：若 rms_upd > rms_xk 且 conv > 1 且 itcg ≥ maxcg，Fortran 调用 abort_run（进程终止）。Rust 返回 `Err(NormalError::Diverged { .. })`。
4. 输出：
   - err = rms_upd；
   - iterations = itcg；
   - converged = !(lchanged || rms_upd > eps·rms_xk)。达到 maxcg 但未发散时，Fortran 静默返回，Rust 通过这个标志报告。
5. Penetration 时 fn_total = dxdy·sum_all(p)；Force 时 fn_total = Fn。

### 3.7 算术约定

与前两个规格相同：不用 FMA，循环顺序按单元下标递增，tiny = 1e-20。

这一步的验收在**解的层面**进行。本机 Fortran 二进制的矩阵向量乘用的是 MKL FFT，不可能做到逐位一致。所以运算顺序只需合理，无需逐位追随。

## 4 错误契约

以下情况返回 Err：

| 情况 | 错误 |
|---|---|
| 任一浮点输入不是有限值（含 h、初始压力） | `NonFiniteInput` |
| h 或初始状态的长度不等于 mx·my | `LengthMismatch` |
| mx 或 my 为 0，dx 或 dy 不为正 | `InvalidGrid` |
| influence 的 mx、my 小于 grid 的对应值，对应 Fortran :311-315 的 abort | `InfluenceGridTooSmall` |
| shear_modulus 不为正 | `NonPositiveModulus` |
| eps 不在 (0,1) 内，或 maxcg 为 0 | `InvalidSolverParams` |
| Force 时 Fn 不为正 | `NonPositiveForce`（Fortran 未检查，属有意偏离） |
| 3.6 节的发散情形 | `Diverged { iterations, rms_upd, rms_xk }` |

压入控制允许任意有限的 pen。pen 很小时走 3.4 节的零接触提前返回。

## 5 测试与质量要求（Codex 负责）

**模块内单元测试**，至少覆盖：

- 零接触提前返回；
- numinn 的三个档位；
- Force 与 Penetration 互为往返：先用 Force 求出 pen，再以该 pen 做 Penetration，压力相同，误差在 eps 量级以内；
- 有效集的移出和并入（构造一个负压单元、一个外部贯入单元）；
- 解满足离散互补条件；
- maxcg 很小时 converged = false；
- 每个错误变体。

**质量要求**：

- 以下命令全部通过：`cargo fmt --check`、`cargo clippy --all-targets -- -D warnings`、`cargo test`、`cargo doc --no-deps`。
- 不引入外部依赖。
- 单个文件不超过约 400 行。
- rustdoc 用中文，注明对应的 Fortran 行号。
- 单元测试使用小网格（不超过 24×24），debug 构建下也能很快跑完。

**文件分工**：`tests/`、`docs/migration/`、`tools/` 由 Claude 负责，你不要修改。
