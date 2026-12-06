# 规格：切向平移问题 TangCG（切向阶段第一步，Cattaneo）

- 版本：v1.1，2026-12-06。v1 由 Claude 起草，交给用户的 Codex 线程实现（任务 C6）；v1.1 为验收后的附录，见文末
- Fortran 来源（只读，`/home/yaoyao/Documents/myProjects/CONTACT/src/`）：
  - `m_solvpt.f90:1342-1943`（`tangcg`），本规格的主体，下文不带文件名的行号都指这个文件
  - `m_stang.f90:28-739`（`stang`：求解器选择 :153-184，TANG 循环 :369-517），`:742-944`（`stang_rhs`）
  - `m_solvpt.f90:50-375`（`solvpt`，F=0 路径只有 :107 和 :126-127），`:379-480`（`tang_solver`）
  - `m_sdis.f90:497-583`（`set_tang_rhs`，刚体平移），`m_scontc.f90:356-552`（`panprc`，先法向后切向）
  - `m_aijpj.f90`：`gf3_AijPj`（:97-254）、`gf3_VecAijPj`（:258-451）、`fft_makePrec`（:457-708）
  - `m_gridfunc.f90`：`areas`（:580-637）、`gf3_sum`（:1286）、`gf3_dot`（:1374）、`gf3_rms`（:1467）
  - `m_soutpt.f90:445-498`（总力、力矩、滑移量输出）
- 依赖：
  - [specs/inflcf_elastic.md](inflcf_elastic.md)：用到 (1,1)、(1,2)、(2,1)、(2,2) 分量，K≠0 时还用 (1,3)、(2,3)
  - [specs/fft_precond.md](fft_precond.md)：本步把同一算法推广到 (1,1)、(2,2) 平面
  - [specs/normal_normcg.md](normal_normcg.md)：复用 `UniformGrid`、`Preconditioner`
- 方法来源：CONTACT 的 TangCG（非线性共轭梯度，内外层迭代，FFT 预条件器）。算法细节以源码为准。

## 1 问题与范围

法向解给定，求切向面力。

**给定**：
- 法向压力 pn 和接触单元集 C（来自法向求解）
- 库仑摩擦系数 μ（常数）
- 刚体平移 cksi、ceta（mm）和绕原点的转角 cphi（rad），即物体 1 相对物体 2 的平移
- 影响系数，组合剪切模量 G

**求解**：
- 切向面力 q = (px, py)
- 把 C 分为粘着区 H 和滑移区 S
- 滑移量 s = (sx, sy)

**离散条件**（i ∈ C）：

```text
s_i = W_i + usn_i + (1/G)·Σ_j A(i−j)·q_j          A 为 2×2 块 cf(·,·,k,l)，k,l ∈ {1,2}
H：s_i = 0，|q_i| ≤ μ·pn_i
S：|q_i| = μ·pn_i，q_i 与 s_i 反向
外部单元：q = 0
```

W 是刚体平移场，usn 是法向压力引起的切向位移差（K=0 时为零），定义见 3.2 节。

**范围**：对应 Fortran 在以下取值时的执行路径。

| 数字/参数 | 取值 | 含义 |
|---|---|---|
| T | 1 | 平移（shift），dq = 1，无前缘修正（facdt = 1） |
| F | 0 | 平移量给定，solvpt 只调用一次 tang_solver |
| P | 2 | 无前一时刻：pv = 0，uvn = uvt = 0 |
| I | 0 | 切向面力初值为零，C 中单元全部为粘着 |
| L | 0 | 库仑摩擦，μ = fstat |
| M | 0 | 纯弹性，无第三体层、无塑性 |
| G | 0 | 求解器为 TangCG（m_stang.f90:170-171） |
| maxout | 1 | 法向与切向只算一遍，不做 Panagiotopoulos 往复 |

**预条件器**：生产路径（带 MKL 编译，`use_fftprec = (M ≠ 1)`）用 FFT 预条件器，即 `Preconditioner::Fft`。`Preconditioner::None` 对应不带 MKL 的编译路径，作为选项保留。

**矩阵向量乘**：仍用直接求和，与 C4、C5 一致。

**不包括**：
- 滚动（T=2、3）
- 力控制（F=1、2）的 Newton 迭代
- 速度相关摩擦（L≥2）
- 塑性
- 灵敏度
- Panagiotopoulos 往复（maxout>1）
- 前一时刻状态（P=0、1，加载卸载序列）
- FFT 卷积

## 2 公共 API（契约）

验收测试按此编写，名称不得改动。

```rust
// src/lib.rs 增加 pub mod tangential;
pub mod tangential {
    use crate::influence::InfluenceMatrix;
    use crate::normal::{Preconditioner, UniformGrid};

    /// T=1 的刚体平移：物体 1 相对物体 2 平移 (cksi, ceta)（mm），绕原点 x=y=0 转 cphi（rad）
    #[derive(Clone, Copy, Debug, PartialEq)]
    pub struct RigidShift { pub cksi: f64, pub ceta: f64, pub cphi: f64 }

    #[derive(Clone, Copy, Debug, PartialEq)]
    pub struct TangentialSolverParams {
        /// TangCG 单次调用的迭代上限（Fortran 的 maxgs）
        pub maxcg: usize,
        /// TANG 循环的次数上限（Fortran 的 maxin）
        pub maxin: usize,
        pub eps: f64,
        pub preconditioner: Preconditioner,
    }
    // Default：maxcg 999，maxin 100，eps 1e-5，preconditioner Fft（m_hierarch_data.f90 的缺省值）

    #[derive(Clone, Copy, Debug)]
    pub struct ShiftProblem<'a> {
        pub grid: UniformGrid,
        /// 单元 (0,0) 的中心坐标；单元 (ix,iy) 的中心为 x = x0 + ix·dx，y = y0 + iy·dy
        pub x0: f64,
        pub y0: f64,
        /// 间距须与 grid 一致，mx、my 不小于 grid 的对应值
        pub influence: &'a InfluenceMatrix,
        /// 组合剪切模量 G
        pub shear_modulus: f64,
        /// 法向压力，长度 mx*my，下标 i = ix + mx*iy
        pub normal_pressure: &'a [f64],
        /// 接触单元集，长度 mx*my
        pub in_contact: &'a [bool],
        /// 库仑摩擦系数 μ
        pub friction: f64,
        pub shift: RigidShift,
        pub solver: TangentialSolverParams,
    }

    #[derive(Clone, Copy, Debug, PartialEq, Eq)]
    pub enum ElementState { Exterior, Adhesion, Slip }

    /// TangCG 每次迭代结束时的记录，对应 flow≥5 时 Fortran 打印的一行（:1813-1823）
    #[derive(Clone, Copy, Debug, PartialEq)]
    pub struct TangCgIteration {
        /// 第几次调用 TangCG（TANG 循环的轮次，从 1 起）
        pub call: usize,
        /// 本次调用内的迭代序号 itcg（从 1 起）
        pub iteration: usize,
        pub adhesion: usize,
        pub slip: usize,
        /// |dPt(k)|，即该时刻的 dif
        pub dif: f64,
        /// Eps|Pt|，即该时刻的 difid
        pub difid: f64,
    }

    #[derive(Clone, Debug, PartialEq)]
    pub struct TangentialSolution {
        pub px: Vec<f64>,
        pub py: Vec<f64>,
        pub state: Vec<ElementState>,
        /// 滑移量（mm），只在滑移单元非零，与 Fortran 输出一致（m_soutpt.f90:488-498）
        pub sx: Vec<f64>,
        pub sy: Vec<f64>,
        /// dxdy·Σpx、dxdy·Σpy（N）
        pub fx: f64,
        pub fy: f64,
        /// −dxdy·Σ(px·y) + dxdy·Σ(py·x)（N·mm）
        pub mz: f64,
        /// 各次 TangCG 调用的迭代数之和（Fortran 的 itgs，日志中的 ItCG）
        pub cg_iterations: usize,
        /// TANG 循环的轮次（Fortran 的 ittang）
        pub tang_iterations: usize,
        /// 末次 TangCG 调用的 err（即退出时的 dif）
        pub err: f64,
        /// TANG 循环正常结束（未达 maxin）且末次 TangCG 满足停止判据（未达 maxcg）
        pub converged: bool,
        pub history: Vec<TangCgIteration>,
    }

    pub fn solve_shift(problem: &ShiftProblem) -> Result<TangentialSolution, TangentialError>;

    /// 实现 Display 和 std::error::Error
    #[derive(Clone, Debug, PartialEq)]
    pub enum TangentialError { /* 见第 4 节 */ }
}

// src/influence/ 增加：
/// TangCG 用的 (1,1)、(2,2) 平面 FFT 预条件器（fft_makePrec(1,cs,1,ms) 与 (2,cs,2,ms)）。
/// 每个平面的算法与 fft_preconditioner 的 (3,3) 平面完全相同，其余七个平面为零。
pub fn fft_preconditioner_tangential(cs: &InfluenceMatrix, shear_modulus: f64)
    -> Result<InfluenceMatrix, InfluenceError>;
```

- 已有的 `fft_preconditioner` 结果必须逐位不变。可以把逐平面的计算抽成内部函数共用。
- `InfluenceMatrix` 需要新的访问方法时可以补充，但不能改动已有的公共签名。

## 3 兼容语义

### 3.1 记号与集合运算

- npot = mx·my，dxdy = dx·dy，ncon = |C|，G = shear_modulus。
- 单元 i ↔ (ix, iy)，i = ix + mx·iy，所有循环按 i 递增。
- 坐标：x_i = x0 + (ix as f64)·dx，y_i = y0 + (iy as f64)·dy，不用 FMA。
  - 生成器已核对：库内的刚体平移与按此坐标算出的值逐位相同。
- cf(Δx, Δy, k, l) 是 `InfluenceMatrix::get` 的值（未除以 G），l 为面力分量。
- 状态：E（外部）、H（粘着）、S（滑移），C = H ∪ S。
- g_i = μ·pn_i（Fortran :1456-1459，`mu%vt(ii) * ps%vn(ii)`），对全部单元。
- 外部单元的 q、v、z、r、s 始终为零。下列运算可以只遍历 C，求和顺序按 i 递增。

| 运算 | 定义 | Fortran |
|---|---|---|
| T(v)_i,k | 对 i ∈ C、k ∈ {1,2}：(1/G)·Σ_j Σ_{l=1,2} cf(ix_i−ix_j, iy_i−iy_j, k, l)·v_j,l | `VecAijPj(igs,AllInt,·,ikTANG,·,jkTANG,cs)` |
| Pz(r)_i,k | 对 i ∈ C、k ∈ {1,2}：(1/G)·Σ_j M(ix_i−ix_j, iy_i−iy_j, k, k)·r_j,k；M 由 `fft_preconditioner_tangential` 给出 | :1527-1528 |
| dot(a,b) | (Σ_i a_ix·b_ix) + (Σ_i a_iy·b_iy)：先求完 x 分量，再加 y 分量 | `gf3_dot(AllElm,…,ikTANG)` |
| rms(v) | √((Σ_i v_ix² + Σ_i v_iy²) / (2·npot))，分母是 2·npot 而不是 ncon | `gf3_rms(AllElm,…,ikTANG)` |
| facnel | `((npot as f32) / (ncon as f32)).sqrt() as f64`，**单精度**，见 LEDGER L-031 | :1452 |
| count() | (nadh, nslip) = H、S 的单元数 | `eldiv_count` |

### 3.2 右端项（stang_rhs，m_stang.f90:829-928；set_tang_rhs，m_sdis.f90:556-579）

对 i ∈ C：

```text
W_ix = (−y_i)·cphi + cksi                       // 逐位按此运算顺序，见下
W_iy = x_i·cphi + ceta
usn_i,k = (1/G)·Σ_j cf(ix_i−ix_j, iy_i−iy_j, k, 3)·pn_j     k ∈ {1,2}
ws_i,k = W_i,k + usn_i,k
```

**W 的运算顺序**：Fortran 先算 hs = −dq·(…)，再取 wsrig = −facdt·hs，两次都乘以 1，正负号翻转是精确的。所以 W_ix = fl(fl((−y)·cphi) + cksi)，W_iy = fl(fl(x·cphi) + ceta)，生成器已逐位核对。

**usn 项**：
- K = 0 时 (k,3) 分量全为零，usn = 0。Fortran 此时直接跳过这一项（`.not.nt_cpl`）。
- Rust 可以在耦合平面全零时跳过，结果相同。
- uvn、uvt 在 P=2 时为零，不出现。

C 之外 ws = 0。

### 3.3 TangCG（:1342-1943）

TangCG 的状态有 q（即 ps 的切向分量）、单元状态、ss。

**进入时**：
- 第一次调用：q = 0，C 中单元全部为 H。
- 后续调用：沿用上一轮 TANG 循环留下的 q 和状态。

**初始化**：

1. **自身项检查**（:1419-1427）：若 max(|cf(0,0,1,2)|, |cf(0,0,2,1)|) > `1e-8_f32 as f64`·min(cf(0,0,1,1), cf(0,0,2,2))，返回 `Err(NonDiagonalSelfTerm)`。Fortran 在此 abort。
2. **预条件器开关**：`use_fftprec = (preconditioner == Fft)`。若开启，构造 M = `fft_preconditioner_tangential(cs, G)`。Fortran 每次调用都重建，Rust 可以只建一次。
3. `facnel` 按 3.1 节计算。(nadh, nslip) = count()。
4. 计数器和停止量：

   ```text
   itcg = 0，dif = 2，difid = 1，it_inn = 0，difinn = 0，lchanged = false
   ```

5. **方向向量**（:1475-1481）：对全部单元：

   ```text
   θ_i = atan2(q_iy, q_ix)
   n_i = (cos θ_i, sin θ_i)
   t_i = (−n_iy, n_ix)
   ```

   必须照此用 atan2、cos、sin 计算，不得改写为 q/|q|。

6. **初始滑移量**（:1485-1488）：ss = 0（全部单元）；对 i ∈ C：ss_i = T(q)_i + ws_i。
7. **初始残差**（:1494-1503）：r = −ss（全部单元）。对 i ∈ S：r_i ← t_i·(t_i·r_i)，其中 t·r 按 `t_x·r_x + t_y·r_y` 计算。

**主循环**：当 `(lchanged || dif > difid) && itcg < maxcg` 时执行（:1507）。

1. itcg += 1，it_inn += 1。

2. **关闭预条件器**（:1518-1522）：仅当 use_fftprec 为真时检查：

   ```text
   若 nslip > 3·nadh 且 my > 1：use_fftprec = false
   若 itcg ≥ maxcg/2（整数除法）：use_fftprec = false
   若此时 use_fftprec 变为 false：lchanged = true
   ```

   一旦关闭，在本次调用中不再开启。

3. **预条件残差**（:1526-1532）：若 use_fftprec，z = Pz(r)；否则 z = r。

4. **对角缩放**（:1538-1547）：对全部单元：

   ```text
   若 i ∈ S：
      snrm = −ss_ix·n_ix − ss_iy·n_iy
      z_ix ← z_ix / (cf(0,0,1,1) + G·snrm/g_i)
      z_iy ← z_iy / (cf(0,0,2,2) + G·snrm/g_i)
   否则：
      z_ix ← z_ix / cf(0,0,1,1)
      z_iy ← z_iy / cf(0,0,2,2)
   ```

   - 运算顺序：snrm = fl(fl(−ss_x·n_x) − ss_y·n_y)；分母为 cf + fl(fl(G·snrm)/g)。
   - cf(0,0,·,·) 是未除以 G 的系数。

5. **投影**（:1552-1558）：对 i ∈ S，z_i ← t_i·(t_i·z_i)。

6. **搜索方向**（:1562-1590）：
   - 若 itcg ≤ 1 或 lchanged：v = z。
   - 否则：

     ```text
     zq = dot(z, q)，vq = dot(v, q)     // q 是上一轮的 A·v
     若 |zq| < 1e-60 或 |vq| < 1e-6·|zq|：beta = 0
     否则：beta = −zq/vq
     v ← beta·v + z                     // 先缩放后相加：v = fl(beta·v) + z
     ```

7. **q = A·v**（:1595-1615）：
   - 先算 qv = T(v)。
   - 对 i ∈ S 先投影：qv_i ← t_i·(t_i·qv_i)。
   - 再对 i ∈ S 修正：

     ```text
     sn = (n_ix·ss_ix + n_iy·ss_iy) / g_i
     qv_i ← qv_i − sn·v_i
     ```

   - 外部单元 qv = 0。
   - 下文把这个 qv 记作 q。这里的 q 是方向更新量，不是面力；面力在本节以外的地方也写作 q，按上下文区分。

8. **步长**（:1623-1636）：

   ```text
   rv = dot(r, v)，vq = dot(v, q)
   若 |rv| < 1e-60：alpha = 0
   否则若 |vq| < 1e-6·|rv|：alpha = 1
   否则：alpha = rv/vq
   ```

9. **更新面力**（:1675-1686）：
   - pold = 面力（全部单元）。
   - 对 i ∈ C：面力 ← 面力 + alpha·v（`gf3_axpy`：p_i + alpha·v_i）。
   - 对 i ∈ S，拉回到摩擦边界：

     ```text
     ptabs = √(px² + py²)
     px ← px·g/ptabs，py ← py·g/ptabs     // 先乘后除：fl(fl(px·g)/ptabs)
     ```

10. **更新量**（:1692）：dif = fl(alpha·facnel)·rms(v)。difinn += dif。

11. **停止阈值**（:1710-1720）：若 itcg ≤ 5 或 itcg % 5 == 1：

    ```text
    ptang = facnel·rms(面力)
    difid = eps·max(1e-6, ptang)
    trsinn = (0.01_f32 as f64)·ptang          // 单精度字面量，见 L-031
    ```

12. **约束检查**（:1728-1807）：若 it_inn ≥ 4 或 dif ≤ difid 或 difinn > trsinn，则：

    1. lchanged = false。
    2. **粘着转滑移**（:1742-1762）：对 i ∈ H 按 i 递增：
       - ptabs = √(px² + py²)；
       - 若 ptabs > g_i：改为 S，面力按 9 的公式拉回边界，lchanged = true。
    3. **重算滑移量**（:1767-1769）：对 i ∈ C，ss_i = T(面力)_i + ws_i。
    4. **滑移转粘着**（:1774-1793）：对 i ∈ S，若 ss_ix·px + ss_iy·py > 0（先乘后加，按 x 再 y），改为 H，lchanged = true。
    5. **更新量重算**（:1797-1798）：dif = facnel·rms(pold − 面力)，其中 pold 取第 9 步保存的值。
    6. it_inn = 0，difinn = 0。若 lchanged，(nadh, nslip) = count()。

13. **记录**：记 itcg == 1 时的 dif 为 dif1（只用于收敛率，可不实现）。向 history 追加 (call, itcg, nadh, nslip, dif, difid)，取值为本步结束时的值。

14. **准备下一轮残差**（:1827-1881）：若 `(lchanged || dif > difid) && itcg < maxcg`：
    - 若 it_inn == 0（本轮刚做过约束检查）：
      1. 对全部单元按第 5 步重算 θ、n、t；
      2. r = −ss（全部单元）；
      3. 对 i ∈ S：r_i ← t_i·(t_i·r_i)。
    - 否则：对 i ∈ C，r ← r − alpha·q（`gf3_axpy`）。

**退出**：
- err = dif。
- 本次调用 converged_call = !(lchanged || dif > difid)。
- Fortran 在达到 maxcg 时只打印信息、不中止，Rust 同样不返回错误。

### 3.4 TANG 循环（m_stang.f90:369-517）

```text
ittang = 0，itgs = 0，zready = false
当 !zready 且 ittang < maxin：
   ittang += 1，zready = true
   调用 TangCG（call = ittang）→ (itcg, err)；itgs += itcg
   errpt = err

   // T5-T6（:428-452）
   tol = √2·errpt
   对 i ∈ H（按 i 递增）：
      pabs = √(px² + py²)
      若 pabs ≥ g_i + tol：
         改为 S
         px ← fl(fl(fl(px·μ)·pn_i)/pabs)，py 同理    // 注意与 TangCG 的 px·g/ptabs 结合顺序不同
         newins += 1
   若 newins ≠ 0：zready = false

   // T7-T8（:457-513），仅当 zready
   若 zready：
      ic = (max(1, mx/2) − 1) + mx·(max(1, my/2) − 1)      // 0 起的下标，整数除法
      tol1 = fl(errpt·2)·|AijPj1(ic, 1)|，tol2 = fl(errpt·2)·|AijPj1(ic, 2)|
      对 i ∈ S（按 i 递增）：
         ww  = ss_ix·px + ss_iy·py
         tol = tol1·|px| + tol2·|py| + errpt·(|ss_ix| + |ss_iy|)
         若 ww > tol：改为 H，newadh += 1
      若 newadh ≠ 0：zready = false
```

**AijPj1(ic, k)** 是 `gf3_AijPj(ic, k, ones, k, cs)`（m_aijpj.f90:139-164,235-237），即全 1 面力在单元 ic 处产生的位移：

```text
对 jy = 0..my−1：
   (first, last) = areas 的行范围（m_gridfunc.f90:580-637）：
      first = 行内第一个 C 单元的 ix；该行无 C 单元时 first = mx−1
      last  = 行内最后一个 C 单元的 ix；该行无 C 单元时 last = −1
   rowsum = Σ_{jx = max(0, first−1) .. min(mx−1, last+1)} cf(ix_c − jx, iy_c − jy, k, k)
   partsum += rowsum
AijPj1 = partsum·(1/G)
```

空行在 mx ≤ 2 时仍会累加一项。照样复现。

**收尾**：
- tang_iterations = ittang，cg_iterations = itgs。
- converged = zready && converged_call（末次调用）。
- !zready 时 Fortran 置 ittang = −1 并报 "MaxIn reached"，Rust 只报告 converged = false。
- solvpt 中 F=0 的其余步骤只是复制和清零灵敏度，没有数值作用（solvpt :107、:361-366）。

### 3.5 输出（m_soutpt.f90:445-498）

| 输出 | 定义 |
|---|---|
| fx、fy | dxdy·Σ_i px_i（按 i 递增，全部单元）。Fortran 实际输出 fxrel·(μ·Fn + 1e-20)，其中 fxrel = dxdy·Σpx/(μ·Fn + 1e-20)，这一往返带来至多 2 ulp 差，Rust 不复现 |
| mz | −(dxdy·Σ px_i·y_i) + dxdy·Σ py_i·x_i。Fortran 在 \|mz\| < 0.5·eps·μ·Fn 时输出 0，Rust 不复现，见 L-032 |
| sx、sy | i ∈ S 时取末次 ss，其余单元为 0 |
| state | E/H/S |

**空接触集**（ncon = 0，对应 panprc 调用 stang_empty）：
- 返回全零的面力、滑移量和力；
- 全部为 Exterior；
- cg_iterations = tang_iterations = 0，err = 0，converged = true，history 为空。

### 3.6 算术约定

- 不用 FMA，按单元下标递增循环。
- 单精度常量只有 3.1 节的 facnel、主循环第 11 步的 0.01 和初始化第 1 步的 1e-8，其余都是双精度。
- 验收在**解的层面**进行。理由与 C4、C5 相同：本机 Fortran 的矩阵向量乘、ddot、daxpy、dnrm2 都走 MKL（FFT 卷积、向量化求和），不可能逐位一致。运算顺序只需合理。但 3.3、3.4 节点名的结合顺序要照写，它们影响约束判定的边界情形。

## 4 错误契约

以下情况返回 Err：

| 情况 | 错误 |
|---|---|
| 任一浮点输入不是有限值（G、μ、eps、x0、y0、平移参数、pn），或计算中要用到的系数平面含非有限值 | `NonFiniteInput` |
| normal_pressure 或 in_contact 的长度不等于 mx·my | `LengthMismatch` |
| mx 或 my 为 0、dx 或 dy 不为正，或与 influence 的间距不一致 | `InvalidGrid` |
| influence 的 mx、my 小于 grid 的对应值 | `InfluenceGridTooSmall` |
| G 不为正 | `NonPositiveModulus` |
| eps 不在 (0,1) 内、maxcg 或 maxin 为 0，或预条件器无可表示的逆核 | `InvalidSolverParams` |
| μ 不为正 | `InvalidFriction`（有意偏离：μ=0 时 Fortran 的 g=0 会造成除零，见 L-033） |
| 某个接触单元的 pn 不为正 | `InvalidPressure`（有意偏离，原因同上） |
| 自身项的非对角块非零（3.3 节初始化第 1 步） | `NonDiagonalSelfTerm` |

外部单元的 pn 不参与计算，也不检查其符号，但必须是有限值。

## 5 测试与质量要求（Codex 负责）

**模块内单元测试**，至少覆盖：

- 零平移：面力为零，全部粘着，1 次迭代；
- 对称性：在对称网格上只给 cksi 时，px 关于 x、y 都对称，py 关于 y 反对称；
- 远超 δ* 时全部滑移，|q| = μ·pn；
- maxcg 很小时 converged = false；
- TANG 循环的 T5 和 T7 分支：可以直接对内部函数构造违反约束的状态来触发，因为 Fortran 基线中这两个分支从未触发；
- `fft_preconditioner_tangential` 的循环卷积恒等式（仿照 (3,3) 平面的测试），以及 `fft_preconditioner` 结果逐位不变；
- Fft 与 None 两种预条件器给出相同的单元状态，面力差在 eps 量级；
- 每个错误变体。

**质量要求**：

- 以下命令全部通过：`cargo fmt --check`、`cargo clippy --all-targets -- -D warnings`、`cargo test`、`cargo doc --no-deps`。
- 不引入外部依赖。
- 单个文件不超过约 400 行。
- rustdoc 用中文，注明对应的 Fortran 行号。
- 单元测试使用小网格（不超过 24×24），debug 构建下也能很快跑完。

**文件分工**：`tests/`、`docs/migration/`、`tools/` 由 Claude 负责，你不要修改。

## 6 验收（Claude 负责，tests/tangential_acceptance.rs）

数据在 `tests/data/tangential/`，由 `tools/fortran_ref/gen_tang_golden.py` 通过库接口生成：
- 14 个平移算例，6 个法向问题；
- 每个算例两次运行：r1 的 eps = 1e-8，r2 的 eps = 1e-12。

**容差依据**：生成器对每次运行做了 1 ulp 的输入扰动（h 两组随机符号，以及平移参数）。Fortran 自身解的最大变化：
- r1 为 4.5e-8·qmax（S4，其余在 3e-14 以内）；
- r2 为 3.5e-12·qmax；
- 所有扰动下单元状态都不变。

所以沿用 C4 的规则：状态相同，差值 ≤ 100·eps·尺度。

| 编号 | 内容 | 判据 |
|---|---|---|
| T-T1 | 用 Fortran 的 pn 和接触集作输入，求解所有存有场数据的算例与运行 | 单元状态逐个相同；cg_iterations 相差 ≤ 1；tang_iterations 相同；history 在共同的迭代范围内 (nadh, nslip) 逐项相同，dif 与日志值相差 ≤ 0.6%（日志保留三位有效数字）+ 100·eps·qmax；\|Δq\| ≤ 100·eps·qmax；滑移单元 \|Δs\| ≤ 100·eps·max(smax, Wmax)；fx、fy ≤ 100·eps·μ·Fn；mz ≤ 100·eps·μ·Fn·R（R 为接触区坐标的最大绝对值；Fortran 输出 0 时，Rust 的 \|mz\| 只需 ≤ 0.5·eps·μ·Fn 加此容差） |
| T-T2 | 端到端，r2：Rust NormCG（力控制，无初值，FFT）的结果送入 solve_shift | 接触集相同，\|Δpn\| ≤ 100·eps·pmax，其余同 T-T1。S13（48×48）只比较力和状态计数 |
| T-T3 | 独立的库仑条件：测试中另写直接卷积，重算 s = ws + A·q | 外部单元 q 精确为零；滑移区 \|\|q\| − μpn\| ≤ 8ε·μpn，q 与 s 的夹角余弦和粘着区残差 \|s\| 不劣于 Fortran 解在同一方法下的值（2 倍余量加 1e-12 的下限）；粘着区 \|q\| ≤ μpn·(1 + 8ε) |
| T-T4 | Mindlin 解析关系 \|Fx\|/(μFn) = 1 − (1 − δ/δ*)^{3/2}（S1-S5、S9 用 Fortran pn；S13 端到端） | Rust 偏离解析值不超过 Fortran 的偏离 + 100·eps；24×24 网格上相对偏离 ≤ 1e-3（Fortran 实测 ≤ 7.6e-4）；48×48 的偏离小于 24×24 |
| T-T5 | Preconditioner::None 与 Fft 自洽（S2、S6、S10） | 状态相同，\|Δq\| ≤ 100·eps·qmax，T-T3 的判据同样满足 |

## 附录 v1.1（2026-12-06，C6 验收后）

本附录在 C6 完成后加入，不改变第 3 节的兼容语义。

1. **勘误：maxin 的缺省值**。第 2 节写的 "maxin 100（m_hierarch_data.f90 的缺省值）" 有误。Fortran 的 `solv_init`（m_hierarch_data.f90:1782）给的是 maxin = 20。`TangentialSolverParams::default()` 改为 maxin 20，由后续任务 C6b 修改。黄金数据通过库接口显式传入 maxin = 100，不受影响。

2. **T-T1 中 history 的 dif 比较**只在 dif ≥ 1e-6·difid/eps 的迭代上进行，即更新量不小于 1e-6·|Pt|。(nadh, nslip) 仍逐步比较。
   - 依据【运行】：C6 报告中，Codex 对 S4/r2 实跑 Fortran 扰动。cksi 改变 1 ulp 后，第 30、31 步的 dif 就越出日志三位有效数字的范围；另一组 h 扰动连第 28 步也越出。
   - 结论：接近收敛时的 dif 对舍入不稳定，不能作为逐步对照量。

3. **T-T5 的库仑判据**只取绝对部分：
   - 滑移区 ||q| − μpn| ≤ 8ε·μpn；
   - 粘着区 |q| ≤ μpn·(1 + 8ε)；
   - 外部单元面力为零。

   "不劣于 Fortran" 的相对判据要以同一预条件路径的 Fortran 解为参照，库接口基线只有 FFT 路径。
   - Codex 另用 ifx 编译了不带 WITH_MKLFFT 分支的原 TangCG（C6 报告目录中的 plain_driver）。
   - 它在 S2、S6 的 r1 上的粘着残差和滑移方向偏差，与 Rust 的 None 路径同量级，同样超出以 FFT 解为参照的界。

4. **T-T2 只覆盖 maxgs = 999 的算例**。
   - 库在 I=0 时先用 eldiv0 估计接触集，再进入 NormCG；`solve_normal(initial: None)` 则用 NormCG 自己的初始选集。
   - 两条路径在收敛后一致，在截断迭代（S14，maxgs = 4）时不同，见 LEDGER L-034。
