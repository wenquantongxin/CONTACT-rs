# 规格：稳态滚动 SteadyGS（Carter 与三维稳态滚动）

- Fortran 来源（只读，上游 CONTACT 的 `src/`）：
  - `m_solvpt.f90:2326-2755`（`stdygs`），`:2779-3308`（`plstrc`），`:2759-2775`（`elmtrc`）。下文不带文件名的行号都指 m_solvpt.f90
  - `m_stang.f90:28-517`：求解器选择 :153-184，松弛参数 :191-217，TANG 循环 :369-517
  - `m_sdis.f90:140-202`（`check_roll_stepsize`，dq = dx），`:497-583`（`set_tang_rhs`，含 1/6 偏移）
  - `m_leadedge.f90:92-332`（`sxbnd`；SteadyGS 下前缘放在末个接触单元之后 2·dx，因而接触单元的 facdt 都等于 1）
  - `m_aijpj.f90:97-254`（`gf3_AijPj`），`m_gridfunc.f90:580-637`（`areas`）
- 依赖：[specs/tangential_shift.md](tangential_shift.md)。复用其中的 `ElementState`、`TangentialSolution`、T5/T7、`AijPj1`、rms、facnel 等定义。
- 方法来源：CONTACT 的 SteadyGS，即按滚动方向逐行扫描、以面力差 dp 为未知量的非线性块 Gauss-Seidel 法。算法细节以源码为准。

## 1 问题与范围

稳态滚动：物体以蠕滑率 ξ = cksi、η = ceta 和自旋 φ = cphi（rad/mm）滚过接触区，滚动方向 χ 为 0 或 π。法向解给定，求切向面力、滑移量和粘滑划分。

- 每走一步 dq，刚体滑移为 W·dq。
- 弹性位移差在前后两个时刻之差为 u(x) − u(x + dq·e_χ)，其中 e_χ 是滚动方向的单位向量。
- 离散后用面力沿滚动方向的差 dp 表示，见 3.4 节。

**范围**：对应 Fortran 在以下取值时的执行路径。

| 数字/参数 | 取值 | 说明 |
|---|---|---|
| T | 3 | 稳态滚动 |
| F | 0 | 蠕滑率给定 |
| P | 2 | 无前一时刻 |
| I | 0 | 切向面力初值为零，接触单元全部为粘着 |
| L | 0 | 库仑摩擦，μ = fstat |
| M | 0 | 纯弹性。plstrc 中的塑性分支对 M=0 没有作用，见 3.5 节 |
| G | 0 | 求解器为 SteadyGS（m_stang.f90:164-165），松弛参数按 :191-217 取缺省值 |
| K | 0 | 两体材料相同。K≠0 时右端还有一项 uvn，要用平移后的影响系数 cv，不在本规格范围内，返回错误 |
| χ | 0 或 π | 与之相差 0.01 rad 以内即可 |
| dq | dx | SteadyGS 强制取 dx（check_roll_stepsize） |
| maxout | 1 | 不做 Panagiotopoulos 往复 |

**不包括**：
- ConvexGS：接触区触及尾缘列时，Fortran 与 Rust 都改用它（m_stang.f90:179-184），见 [convexgs.md](convexgs.md)；
- GDsteady（G=5），见 [gdsteady.md](gdsteady.md)；
- 固定松弛参数（G=3）；
- 力控制；
- 塑性、第三体层；
- 速度相关摩擦；
- K≠0。

## 2 公共 API（契约）

```rust
pub mod tangential {
    // 已有类型保持不变，以下两处改名：
    //   TangCgIteration → TangentialIteration（字段不变；对 SteadyGS，iteration 是扫描序号）
    //   TangentialSolution::cg_iterations → inner_iterations（各次内层求解的迭代数之和）

    /// 蠕滑率（无量纲）和自旋（rad/mm）
    #[derive(Clone, Copy, Debug, PartialEq)]
    pub struct Creepage { pub cksi: f64, pub ceta: f64, pub cphi: f64 }

    #[derive(Clone, Copy, Debug, PartialEq)]
    pub struct SteadyRollingSolverParams {
        /// SteadyGS 单次调用的扫描次数上限（Fortran 的 maxgs）
        pub maxgs: usize,
        /// TANG 循环的次数上限（maxin）
        pub maxin: usize,
        pub eps: f64,
    }
    // Default：maxgs 999，maxin 20，eps 1e-5（solv_init）

    #[derive(Clone, Copy, Debug)]
    pub struct SteadyRollingProblem<'a> {
        pub grid: UniformGrid,
        pub x0: f64,
        pub y0: f64,
        /// 未平移的影响系数 cs（xshift = yshift = 0）。K 必须为 0
        pub influence: &'a InfluenceMatrix,
        pub shear_modulus: f64,
        pub normal_pressure: &'a [f64],
        pub in_contact: &'a [bool],
        pub friction: f64,
        pub creepage: Creepage,
        /// 滚动方向（rad），须在 0 或 π 的 0.01 以内
        pub chi: f64,
        pub solver: SteadyRollingSolverParams,
    }

    pub fn solve_steady_rolling(problem: &SteadyRollingProblem)
        -> Result<TangentialSolution, TangentialError>;

    // TangentialError 增加两个变体，见第 4 节：
    //   InvalidRollingDirection, CouplingNotSupported
}
```

- 两处改名同时适用于 `solve_shift`。
- 输出 `sx`、`sy` 的定义统一为 **ss/dq**，即相对滑移。平移问题 dq = 1，所以 `solve_shift` 的结果不变。
- 稳态滚动按 Fortran 输出层的算法计算：fl(fl(1.0/dq)·ss)，只在滑移单元非零。

## 3 兼容语义

### 3.1 记号

沿用 tangential_shift.md 3.1 节：npot、ncon、C、坐标 x_i、y_i、cf、rms、facnel（单精度）、count()。另外：

- **dq = dx**。
- **(ixsta, ixinc, ixend)**：|χ| < 0.01 时为 (0, +1, mx−1)，|χ−π| < 0.01 时为 (mx−1, −1, 0)。ixsta 是尾缘列，ixinc 是滚动方向，ixend 是前缘列。
- **单元状态**：E、H、S。Fortran 的 Plast 状态只在 3.5 节的元素求解中作为过渡出现，最终不会留下。
- **前一单元**：i 的"前一单元"是同一行中 ix − ixinc 处的单元，记为 i−；"后一单元"是 ix + ixinc 处的单元，记为 i+。

### 3.2 前置检查（m_stang.f90:131-184,191-217）

1. **尾缘护带**：任一行的 ixsta 列单元属于 C 时，改用 ConvexGS 求解，按 [convexgs.md](convexgs.md) 执行。
2. **滚动方向**：χ 不在 0 或 π 的 0.01 以内时，返回 `Err(InvalidRollingDirection)`。Fortran 会把 χ 静默改为 0（m_sdis.f90:160-174），这是有意偏离，见 LEDGER L-035。
3. **耦合**：影响系数的 (1,3)、(2,3) 平面不全为零（K≠0）时，返回 `Err(CouplingNotSupported)`。
4. **松弛参数**：

   | 条件 | (omegah, omegas) |
   |---|---|
   | ncon ≤ 25 | (1.0, 1.0) |
   | dx/dy ≤ 5 | (0.9, 1.0) |
   | dx/dy ≤ 15 | (0.8, 0.8) |
   | 其他 | (0.8, 0.6) |

   条件按表中顺序依次判断，dx/dy 以 f64 计算后比较。

### 3.3 右端项（m_sdis.f90:531-579，m_stang.f90:829-928）

```text
xofs = fl(fl(cos(χ)·dq)·(1.0/6.0))，yofs = fl(fl(sin(χ)·dq)·(1.0/6.0))
x′ = fl(x_i + xofs)，y′ = fl(y_i + yofs)
W_ix = fl(dq · fl(fl((−y′)·cphi) + cksi))
W_iy = fl(dq · fl(fl(x′·cphi) + ceta))
```

- 只对 C 中的单元计算，其余为 0。
- 用到的 cos、sin 就是 f64 的 cos(χ)、sin(χ)。χ = π 时 sin 不为零，照样使用。
- 生成器已核对：库内的 fld_wx = fl(fl(1/dq)·(−fl(dq·u_x))) 与此逐位相同（23 个算例、两次运行，只计接触单元）。
- K=0 时 usn = uvn = 0；P=2 时 uvt = 0。所以 ws = W。

### 3.4 SteadyGS（:2326-2755）

**状态**：
- 面力 p（第一次调用时为 0，后续调用沿用）；
- 单元状态（第一次调用时 C 全为 H）；
- dp、ss，以及本次调用的扫描计数。

**行范围**：(row1st, rowlst) 由 C 按 `areas` 的规则确定，与 tangential_shift.md 3.4 节的 AijPj1 相同。由于 C 不变，它也不变。

**初始化**（:2402-2446）：

1. 对全部单元：
   - 若 ix ≠ ixend：dp_i = p_i − p_{i+}；
   - 否则 dp_i = p_i。

   第一次调用时 dp 全为 0。

2. facnel = `((npot as f32)/(ncon as f32)).sqrt() as f64`（:2442，单精度）。
3. itgs = 0，dif = 2，difid = 1。

**主循环**：当 dif ≥ difid 且 itgs < maxgs 时执行（:2450，注意是 ≥）。很长的接触区另见本节末。

1. itgs += 1，dif = 0，nadh = nslip = 0。

2. **逐元素处理**：对每一行 iy = 0..my−1，ix 从 ixsta 起按 ixinc 走到 ixend，处理 C 中的单元 i：

   1. **找起点 jx**（:2476-2481）：
      - 从 ix − ixinc 开始，只要该处为 H 且 jx ≠ ixsta，就继续后退一格；
      - 停在第一个非 H 单元处，或停在 ixsta。
   2. **系数**（:2485-2489）：k, l ∈ {1,2}：

      ```text
      coef_kl = fl(fl(1/G) · fl(cf(0,0,k,l) − cf(jx−ix, 0, k, l)))
      ```

      这里乘的是预先算好的 1/G（Fortran 的 ga_inv）。
   3. **当前滑移**（:2501-2502）：k ∈ {1,2}：

      ```text
      s_k = ws_ik + AijPj(i, k, dp)
      AijPj(i, k, dp) = fl(1/G) · Σ_jy ( Σ_{l=1,2} rowsum(jy, l) )
      rowsum(jy, l) = Σ_{jx = max(0, row1st(jy)−1) .. min(mx−1, rowlst(jy)+1)} cf(ix−jx, iy−jy, k, l)·dp_{(jx,jy),l}
      ```

      - 累加顺序：先对 jy，再对 l，最后对 jx。即每个 (jy, l) 先求出 rowsum，再累加到 partsum。
      - 最后乘以 1/G，得到 0 + partsum·(1/G)。
      - 这与 tangential_shift 的 T(v) 不同：这里只用到 dp，而且按行范围求和。
   4. **元素求解**：pr = (p_ix, p_iy)，state_i 作初始状态。按 3.5 节求得新的 pr、状态和 s。
   5. 按新状态计数：H 计入 nadh，S 计入 nslip。
   6. **更新量**（:2558）：dif = fl(fl(dif + (pr1 − p_ix)²) + (pr2 − p_iy)²)。
   7. **差分更新**（:2568-2575）：
      - dp_ix ← fl(fl(dp_ix + pr1) − p_ix)，y 分量同样；注意是先加 pr 再减旧值；
      - p_i ← pr；
      - ss_i ← s（3.5 节返回的 s）。
   8. **向尾缘传播**（:2590-2609）：jx 从 ix − ixinc 起，按 −ixinc 走到 ixsta（含两端），对单元 j：
      - j 为 H：
        - p_j = p_{j+} + dp_j，逐分量；
        - ptabs = √(px² + py²)，ptbnd = μ·pn_j；
        - 若 ptabs > ptbnd：p_j ← fl(fl(p_j·ptbnd)/ptabs)，dp_j = p_j − p_{j+}。
      - j 为 S：dp_j = p_j − p_{j+}。
      - j 为 E 且 j+ 属于 C：dp_j = −p_{j+}。
      - 其余情况不变。

      Fortran 这里的 ptbnd 是 min(μ·pn, taucs)。M=0 时，凡是用到它的单元，taucs 都已在本轮被 plstrc 置为 1e20，所以等于 μ·pn。upls、uplv、taucs 的其余更新对 M=0 没有作用，不实现。

3. **收敛量**（:2638-2640）：

   ```text
   dif = √(dif/(2·ncon))
   difid = eps·max(1e-6, facnel·rms(p))
   ```

   若 itgs == 1，记 dif1 = dif。

4. **记录**：向 history 追加 (call, itgs, nadh, nslip, dif, difid)。

**退出**（:2712-2735）：

```text
conv = 1
若 dif·dif1 ≠ 0 且 itgs > 1：conv = exp(ln(dif/dif1)/(itgs−1))
err = dif
info = 0
若 itgs ≥ maxgs：info = 1；若同时 conv > 0.997：info = 2；若同时 conv > 1：info = 3
```

**有意偏离：很长的接触区**。一行有 N 个连续的接触单元时，粘滑边界与修正逐格向后移动，需要的扫描次数随 N 增长，每次的改变量随 N 减小，dif 很小不说明离解很近（LEDGER L-062）。Rust 在主循环的条件与 `converged` 中以 difid·min(1, 512/N) 作门槛，N 是各行中连续接触单元数的最大值。N ≤ 512 时与 Fortran 相同，`history` 仍记录 difid。

#### 收敛时核对累积修正

**有意偏离**。dif 只计各单元自己的修正，漏掉第 8 步传给后面粘着单元的部分。同号的小修正沿一行累积几百个单元，面力就可能相差很多（LEDGER L-061 至 L-063）。SteadyGS 满足原停止条件后再核对累积修正。未通过就继续扫描，到 maxgs 仍未通过则 converged = false。

```text
c   = max(C₁₁, C₂₂)，C = (1/G)·cs(0, 0)
δ_i = p_i − Π_i(p_i − s_i/c)，Π_i(v) = v·min(1, g_i/|v|)，g_i = μ·pn_i
b_i = a_{i+}；i+ 不是接触单元时为零
a_i = δ_i + b_i，                                i 没有明显滑移
a_i = δ_i + g_i/(g_i + |s_i|/c)·(b_i·t_i)·t_i，  i 明显滑移，t_i 是与 p_i 垂直的单位向量
ε   = min(eps, 2e-5)
通过：max_i |a_i| ≤ 150·ε·max(1e-6, q)，√(Σ_i |a_i|²/(2·ncon)) ≤ 40·ε·max(1e-6, facnel·rms(p))，
      并且 |Σ_i a_i| ≤ 25·ε·Σ_i g_i
```

- p_i、s_i 是本次扫描中该单元更新之前的面力与滑移，即传给 `plstrc` 的值；q 是更新之后各接触单元面力两个分量的最大绝对值，rms(p) 同第 3 步。
- δ_i 是按自身影响系数 c 换算成面力的库仑投影残差，下称修正。满足粘着或滑移条件时 δ_i 为零。改变 p_i 还会影响相邻单元的 dp 与滑移。a_i 沿滚动方向由前缘向后累积，估计这一行的面力误差。Σa_i 与 Σg_i 分别乘以单元面积，得到合力误差的估计向量与摩擦力上限。真实合力差仍可能超出[第 6.1 节](#61-稳态滚动的精度边界)的验收目标（L-067）。
- [标定样本](../dossiers/gdsteady.md#收敛核对的标定)用 A∞、A₂、A_F 表示上述峰值、均方根与合力三项的归一化值。归一化时用各项左端分别除以 ε·max(1e-6, q)、ε·max(1e-6, facnel·rms(p)) 和 ε·Σg_i。
- 明显滑移指状态为 S 且 |s_i|/c > 150·ε·max(1e-6, q)。这样的单元面力停在摩擦界上，只能转向，所以只传 b_i 沿 t_i 的分量。前一单元的面力改变 b_i，使本单元的滑移改变约 c·b_i，面力随滑移转向，改变量是 b_i 的切向分量乘以 g_i/(g_i + |s_i|/c)。滑移很大时几乎不传，滑移很小时几乎全传：整行刚好都在滑移时，每个单元的方向只差一点，累积起来可以差很多。p_i = 0 时不传。滑移更小的 S 单元分不清是否真在滑动，按粘着处理，两个分量都传。
- eps 大于 2e-5 时仍按 2e-5 核对。收紧 eps 的实测效果见 [GDsteady 档案的扁单元样本](../dossiers/gdsteady.md#扁单元的局部面力)。
- 任一量不是有限值时不通过。
- 这项核对看面力，不看粘滑划分：许多单元的面力同时贴近摩擦界时，状态仍可能标错（LEDGER L-064）。

### 3.5 元素求解 plstrc，M=0（:2779-3308）

**输入**：
- pr = (pr1, pr2)、pn、μ、状态 el、coef、s；
- eps、omegah、omegas。

**准备**：

```text
pold = (pr1, pr2)
g = μ·pn                       // Fortran 的 trc_bound = mus*pr(3)
si0_1 = fl(fl(s1 − fl(c11·pr1)) − fl(c12·pr2))
si0_2 = fl(fl(s2 − fl(c21·pr1)) − fl(c22·pr2))
```

**尝试循环**：itry 从 1 起，最多 4 次。violat 初值为 1，仍为 1 时继续下一次尝试。

**H 分支**（:2912-2991）：

```text
detinv = 1/fl(fl(c11·c22) − fl(c12·c21))
dp1 = fl(fl(fl(−c22·s1) + fl(c12·s2))·detinv)     // 用输入的 s，不是 si0
dp2 = fl(fl(fl(c21·s1) − fl(c11·s2))·detinv)
pr = pold + omegah·dp                              // 逐分量 fl(pold + fl(omegah·dp))
pabs2 = √(pr1² + pr2²)
```

- 若 pabs2 ≤ g：violat = 0。
- 否则令 pabs1 = √((pold1+dp1)² + (pold2+dp2)²)：
  - 若 pabs1 ≤ g：pr ← fl(fl(pr·g)/pabs2)，violat = 0；
  - 否则 violat = 1。
- 无论哪种情况，最后都计算：

  ```text
  si_k = fl(fl(si0_k + fl(c_k1·pr1)) + fl(c_k2·pr2))
  ```

**S 分支**（:2993-3166）：

1. violat = 0。

   **有意偏离**：算得的 |si0| 为零时，包括分量极小而平方下溢的情形，滑移方向没有定义，Fortran 在下一步得到 0/0（LEDGER L-059）。Rust 令 violat = 1，直接转入下一次尝试，由 H 分支得到粘着解。
2. 初值：

   ```text
   sabs = √(si0_1² + si0_2²)
   pr_k = fl(fl(−g·si0_k)/sabs)
   si 按 H 分支末尾的公式计算
   fk1 = fl(fl(pr2·si1) − fl(pr1·si2))
   fk2 = fl(fl(fl(pr1²) + fl(pr2²)) − fl(g²))
   ```

3. **Newton 迭代**：当 itnr == 0，或 itnr < 10 且 |fk1| + |fk2| ≥ fl(fl(1e-4·eps)·g) 时：

   ```text
   itnr += 1
   g11 = −2·c21·pr1 − si0_2 + (c11 − c22)·pr2
   g12 =  2·c12·pr2 + si0_1 + (c11 − c22)·pr1
   g21 = 2·pr1，g22 = 2·pr2
   det = g11·g22 − g12·g21
   若 det == 0：itnr = 10，保留 pr
   否则：
      d1 = −(g22·fk1 − g12·fk2)/det
      d2 = −(−g21·fk1 + g11·fk2)/det
      pr += d
   按初值步骤的公式重算 si、fk1、fk2
   ```

   各式按 Fortran 书写顺序从左到右计算，见 :3042-3045、:3055、:3065-3066。

4. **方向松弛**（:3113-3120）：

   ```text
   a0 = atan2(pold2, pold1)，a1 = atan2(pr2, pr1)
   da = a1 − a0；若 da < −π：da += 2π；若 da > π：da −= 2π
   a1 = a0 + omegas·da
   pr = (g·cos a1, g·sin a1)
   ```

5. **方向检查**（:3162-3166）：
   - 若 |pr1| > |pr2|：pr1·si1 > 0 时 violat = 1；
   - 否则：pr2·si2 > 0 时 violat = 1。

   这里的 si 是松弛前最后一次 Newton 迭代算出的值，Fortran 不在松弛后重算。

**P 分支**（:3175-3271）：M=0 时它总是得到 violat = 1。它对 pr、si、dupl 的改动都会被下一次尝试覆盖，所以 Rust 可以直接视为"violat = 1，无其他作用"。

**状态转移**（:3276-3290）：若 itry ≤ 3 且 violat == 1：
- H → S；
- S → P；
- P → H。

因此：
- 从 H 出发的尝试序列为 H、S、P、H；
- 从 S 出发为 S、P、H、S；
- 第 4 次尝试的结果无论是否违反约束都会保留。

**输出**：s ← 最后执行的那个分支的 si；状态取最后的 el；pr 取最后的值。

### 3.6 TANG 循环与输出

TANG 循环与 tangential_shift.md 3.4 节相同。区别有三点：

1. 内层求解改为 SteadyGS，返回 (itgs, err, info)；
2. 若 info ≥ 3，记录发散；
3. T7 之后若 info > 0，则 zready = true（m_stang.f90:511）。

Fortran 在 info ≥ 3 时把 ittang 置为 −1。T5 若又改变了集合，循环还会继续，计数器从 −1 起算。这个边角行为不复现：Rust 照常计数，只报告 converged = false。

**输出**：
- px、py、state、fx、fy、mz 同 tangential_shift.md 3.5 节；
- sx、sy 按第 2 节的定义；
- inner_iterations = 各次 SteadyGS 的 itgs 之和；
- converged = zready && 末次 SteadyGS 满足 dif < difid（很长的接触区用 3.4 节末的门槛），并通过 3.4 节末的核对。恰好在 maxgs 时收敛的情形算作收敛；这时 Fortran 的 info = 1，只影响 TANG 循环的 zready。

**空接触集**：返回零解，与平移问题相同。

## 4 错误契约

在 tangential_shift.md 第 4 节的基础上：

| 情况 | 错误 |
|---|---|
| χ 不在 0 或 π 的 0.01 以内，或不是有限值 | `InvalidRollingDirection`（非有限值时也可以返回 NonFiniteInput） |
| (1,3)、(2,3) 平面不全为零 | `CouplingNotSupported` |
| maxgs、maxin 为 0，或 eps 不在 (0,1) | `InvalidSolverParams` |

## 5 测试与质量要求

**模块内单元测试**，至少覆盖：

- plstrc 的 H、S 分支，以及两条四步尝试序列（H、S、P、H 和 S、P、H、S），包括第 4 次尝试仍违反约束的情形；
- 方向松弛跨越 ±π 时的角度回绕；
- 起点 jx 的查找：经过一串粘着单元回退到滑移单元、外部单元，或回退到 ixsta；
- 传播循环的四种情形；
- χ = π 时得到 χ = 0 结果的镜像（构造关于 x 对称的网格）；
- 四档松弛参数的选择；
- 很长的接触区：N 取连续的接触单元数，遇行内空隙重新计数；N = 512 时门槛不变，N = 513 时按比例收紧；SteadyGS 与 ConvexGS 都如此；
- 累积修正的核对：a 在行内空隙与换行处重新开始；明显滑移的单元只传切向分量，并乘以 g/(g + |s|/c)，p = 0 时不传，它后面的粘着单元接着累积；滑移很小的 S 单元两个分量都传；异号的修正抵消；三个门槛恰好满足与刚超过，其中有只超过合力一条的情形；eps 大于 2e-5 时用 2e-5；χ = π 时方向相反；不通过时继续扫描，到上限时 converged = false；非有限值不通过；
- 每个新的错误变体；
- 改名后 `solve_shift` 的结果不变。

**质量要求**：

- 以下命令全部通过：`cargo fmt --check`、`cargo clippy --all-targets -- -D warnings`、`cargo test`、`cargo doc --no-deps`。
- 不引入外部依赖。
- 单个文件不超过约 400 行。
- rustdoc 用中文，注明 Fortran 行号。

## 6 验收（`tests/rolling_acceptance.rs`）

数据在 `tests/data/rolling/`，由 `tools/fortran_ref/gen_roll_golden.py` 生成：
- 23 个算例：二维 Carter 条带（三种网格）、三维圆形和椭圆、覆盖四档松弛参数的算例、Kalker 线性区算例、未收敛算例、触及尾缘的算例；
- 每个算例两次运行：r1 的 eps = 1e-8，r2 的 eps = 1e-12。

**容差依据**：2⁻⁵² 的相对输入扰动下，Fortran 自身的解最多变化 2.0e-13·qmax（r1）和 2.3e-13·qmax（r2），单元状态从未改变。沿用 100·eps 的规则，与 NormCG、TangCG 相同。

| 编号 | 内容 | 判据 |
|---|---|---|
| T-R1 | 用 Fortran 的 pn 和接触集作输入（除 G1 外有法向场数据的全部运行） | 单元状态逐个相同；inner_iterations 相差 ≤ 1；每次扫描的 (nadh, nslip) 与日志相同；dif 只在 dif ≥ 1e-6·difid/eps 时比较，允许 0.6% 加 100·eps·qmax；\|Δq\| ≤ 100·eps·qmax；滑移单元的 sx、sy（即 ss/dq）\|Δ\| ≤ 100·eps·smax（smax 取 Fortran 输出与 W/dq 的较大者）；力与力矩同 [T-T1](tangential_shift.md#6-验收teststangential_acceptancers) |
| T-R2 | 端到端，r2。Rust NormCG（无初值）的结果送入 SteadyGS，取 maxgs = 999 的算例 | 粘滑计数相同，扫描次数相差 ≤ 1，力与力矩同 T-R1。有参照场时逐格核对接触集和单元状态，max\|Δpn\| ≤ 1000·eps·pmax，max\|Δq\| ≤ 100·eps·qmax + 2·μ·max\|Δpn\| |
| T-R3 | 独立的库仑条件：测试中另写一份按 dp 定义的滑移计算 | 滑移区 \|\|q\|−μpn\| ≤ 8ε·μpn；粘着区 \|q\| ≤ μpn·(1+8ε)；滑移方向和粘着区残差不劣于 Fortran 解在同一方法下的值（2 倍加 1e-12 的下限） |
| T-R4 | 解析参照：Carter（二维）、Kalker 线性理论 C11、C22、C23（ν=0.25 的圆形接触） | 偏离解析值不超过 Fortran 的偏离 + 100·eps；Carter 偏离随网格加密不增；C11 在 48×48 上比 24×24 更接近表值 |
| T-R5 | 边界与错误路径 | G1 的接触区触及尾缘，改用 ConvexGS 后力与力矩同 [T-T1](tangential_shift.md#6-验收teststangential_acceptancers)，粘滑计数与库相同；χ = 1 返回 InvalidRollingDirection；K≠0 返回 CouplingNotSupported |
| T-R6 | 2,048 列的单行接触，eps = 1e-3，冷启动 | 收敛，面力与 eps = 1e-9 的解相差不超过 100·eps·qmax |
| T-R7 | 512 个单元的单行接触刚好全部滑移，由纯纵向蠕滑的解热启动，横向蠕滑率约为纵向的 6%，eps = 1e-3 与 1e-5 | 收敛，热启动的首扫 dif 小于冷启动参照的首扫 dif。面力、合力与力矩按[第 6.1 节](#61-稳态滚动的精度边界)验收。参照的 Fx、Fy、Mz 与独立转角方程的解对照。初值、参照与受测解都核对场的长度、有限性、接触集及面力积分，受测解与参照的粘滑划分相同 |

### 6.1 稳态滚动的精度边界

T-R7、T-V9、T-D12 与 T-D13 共用以下验收口径。限值用于各自的样本，求解时[核对的估计量](#收敛时核对累积修正)与这里直接对照参照解得到的误差分开统计。

- 面力差取各单元两个分量的最大绝对差，限值为 min(300·eps, 0.02)·qmax。qmax 取参照面力两分量绝对值的峰值。**qmax 低于 1e-6 MPa 时按绝对误差验收**，直接用 MPa 给出该算例的限值。
- 合力差取两个分量之差组成的向量的模。力矩差取 Mz 之差的绝对值，T-R7、T-V9 除以接触区半长，T-D12、T-D13 除以网格半对角线。合力差与折算力矩差的限值均为 min(30·eps, 1e-3)·μFn。

[四例回归](../../../tests/rolling_limits.rs)以冷启动 SteadyGS（eps = 1e-11）为参照。四例都要收敛，面力积分与返回的合力、力矩一致。表中两列限值按[台账](../LEDGER.md)中向上取整的数值核对，合力差以 μFn 为单位。

| 条目 | 输入 | 面力差限值 | 合力差限值 |
|---|---|---|---|
| L-065 | GDsteady，扁单元多行接触，冷启动 | 0.00352·qmax | 1.49e-6 |
| L-066 | ConvexGS，扁单元多行接触，横向蠕滑减小后热启动 | 0.00490·qmax | 1.44e-5 |
| L-067 | ConvexGS，近不可压材料的全滑移长条，热启动 | 2.33e-4·qmax | 3.14e-4 |
| L-068 | GDsteady，单个受压单元，极小非零横向蠕滑 | 1.43e-9 MPa | 5.29e-12 |

每例再分别保持原 eps 改用 SteadyGS、保持原算法改用 eps = 1e-6。前三例按原 eps = 1e-5 的目标验收，面力差 ≤ 0.003·qmax，合力差 ≤ 0.0003·μFn。末例原 eps = 1e-3，规避后要求面力差 ≤ 1e-12 MPa，合力差 ≤ 1e-14·μFn。

整车仿真中的轮轨接触斑用纵横等步长网格。扁单元上需要局部面力时，尾缘有空列可用 SteadyGS，否则宜将 eps 收紧至 2e-5 以下，例如 1e-6，并检查收敛标志。网格步长比不参与求解器选择。

## 附录：验收标定与补充

T-R2 的端到端比较要计入法向初值不同带来的偏差。原先法向与切向都按各自峰值的 100·eps 比较，现行判据见第 6 节验收表。

**标定依据**【运行】
- 端到端时，库的法向求解从 eldiv0 的估计出发，`solve_normal(initial: None)` 从 NormCG 自己的初值出发（L-034），两者停在 eps 处的压力不同。
- 用 Fortran 直调 normcg 从空集冷启动作对照：它与 Rust 只差 ≤ 5e-14·pmax；而它与库接口的结果，在三种 Carter 条带上相差 1.0e-10 至 1.3e-10·pmax（eps=1e-12）。三维网格上的同类差值不超过 1.2e-11·pmax。
- 1000·eps 相对 Fortran 自身的这一差值留约 8 倍余量。
- 滑移单元 q = μ·pn·方向，法向差按 μ 直接传入面力；粘着区也会随之重新分配，所以取 2 倍。
- 实测 |Δq|/(μ·max|Δpn|) 在 0.54 至 1.00 之间，最多占限值的 34%。

**隔离验证**：
- 给定同一份法向压力时（T-R1 和补充核查），面力差不超过 2.9e-13·qmax；
- 把 eldiv0 的掩码作为初值传入 Rust 后，C2/r2 的差从 1.05e-10 降到 2.9e-14·qmax。
