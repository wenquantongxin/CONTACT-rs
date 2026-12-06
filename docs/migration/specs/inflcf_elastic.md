# 规格：弹性影响系数（分片常数单元，C 层第一步）

- 版本：v1（2026-12-06），由 Claude 起草，交给用户的 Codex 线程实现（任务 C3）
- Fortran 来源（只读）：`/home/yaoyao/Documents/myProjects/CONTACT/src/m_visc.f90:431-607`，例程 `elascf_pcwcns`。下文行号均指该文件。
- 相关文档：[PROTOCOL](../PROTOCOL.md)、[DECISIONS](../DECISIONS.md)（D-010 规定以二进制行为为准）、[Hertz 规格](hertz3d.md)（同类做法的范例）

## 1 物理含义

均匀网格上的单元 (jx,jy) 承受单位面力（压力或切向力）时，单元 (ix,iy) 中心处会产生两体的相对位移。影响系数 `cf(ix−jx, iy−jy, ik, jk)` 就是这个位移。

- **分量编号**：1=x（滚动方向），2=y，3=z（法向）。
- **ik**：位移分量。
- **jk**：面力分量。
- **量纲**：长度。实际位移等于 cf·p/G，其中 G 是组合剪切模量。
- **积分核**：以下各式是在单元面积上积分的 Boussinesq/Cerruti 点力解，组合两体后得到。记 u = x_obs−ξ，v = y_obs−η，r = √(u²+v²)。

| 分量 | 名称 | 积分核（对单元面积积分） |
|---|---|---|
| (3,3) | A^wz | (1−ν)/π · 1/r |
| (1,1) | A^ux | 1/π · [(1−ν)/r + ν·u²/r³] |
| (2,2) | A^vy | 1/π · [(1−ν)/r + ν·v²/r³] |
| (2,1) = (1,2) | A^vx | ν/π · u·v/r³ |
| (1,3) = −(3,1) | A^uz | −K/π · u/r² |
| (2,3) = −(3,2) | A^vz | −K/π · v/r² |

- **K**：Kalker 差异参数，由 `combin_mater` 计算。
- **ν**：组合泊松比。

Claude 已逐项推导核对，Fortran 中的角点闭式公式就是上面这些积分。

## 2 公共 API（契约）

验收测试按此契约编写，名称不得改动。

```rust
// src/lib.rs 增加 pub mod influence;
pub mod influence {
    #[derive(Clone, Copy, Debug, PartialEq)]
    pub struct ElasticParams { pub ak: f64, pub nu: f64 }        // K 与 ν（组合值）

    #[derive(Clone, Copy, Debug, PartialEq)]
    pub struct GridSpec { pub mx: usize, pub my: usize, pub dx: f64, pub dy: f64,
                          pub xshift: f64, pub yshift: f64 }

    #[derive(Clone, Debug, PartialEq)]
    pub struct InfluenceMatrix { /* 私有字段 */ }
    impl InfluenceMatrix {
        pub fn mx(&self) -> usize;
        pub fn my(&self) -> usize;
        /// ix ∈ [−mx, mx−1]，iy ∈ [−my, my−1]，ik、jk ∈ 1..=3（沿用 Fortran 的 1 起编号）
        pub fn get(&self, ix: isize, iy: isize, ik: usize, jk: usize) -> f64;
        /// 按 Fortran 列主序 cf(−mx:mx−1, −my:my−1, 1:3, 1:3) 排列的全部数据
        pub fn as_fortran_slice(&self) -> &[f64];
    }

    /// 对应 elascf_pcwcns（m_visc.f90:431-607）
    pub fn elastic_piecewise_constant(params: ElasticParams, grid: GridSpec)
        -> Result<InfluenceMatrix, InfluenceError>;

    /// 实现 Display 和 std::error::Error
    #[derive(Clone, Debug, PartialEq)]
    pub enum InfluenceError { /* 见第 4 节 */ }
}
```

`get` 的下标越界时应 panic，并给出清楚的信息。

## 3 兼容语义：逐行复现

**常量**（:455-460）

```text
e1 = (1−ν)/π，e2 = 1/π，e3 = ν/π
tolx = dx·1e-10，tolx2 = dx·1e-20
```

**初始化**：数组全部置零（:464-472）。

**行起点**（:476-477）：iy0 = −my；但当 my == 1 时，iy0 = 0。这时 iy = −1 这一行保持为零（二维问题的 FFT 预条件器要求如此）。

**角点坐标**（:485-491），对 iy ∈ [iy0, my]、ix ∈ [−mx, mx]：

```text
x = ix·dx + xshift − 0.5·dx      // Fortran 写作 real(ix)*dx + xshft − 0.5d0*dx，按左结合顺序书写
y = iy·dy + yshift − 0.5·dy
r = sqrt(x*x + y*y)
```

**A^vx**（:497-505），对 iy ∈ [iy0, my−1]、ix ∈ [−mx, mx−1]，按以下顺序逐项累加：

```text
cf(·,·,2,1) −= e3·r(ix,iy)
cf(·,·,2,1) += e3·r(ix,iy+1)
cf(·,·,2,1) += e3·r(ix+1,iy)
cf(·,·,2,1) −= e3·r(ix+1,iy+1)
```

**耦合项**（:507-547），仅当 |ak| ≥ 1e-6 时计算。|ak| < 1e-6 时，(1,3)、(2,3)、(3,1)、(3,2) 全部保持为零。这与 Fortran 一致，即使 ak 非零也照此处理。

1. 对 iy ∈ [iy0, my]、ix ∈ [−mx, mx] 先计算三个辅助量：

   ```text
   alr  = ln(r)
   atyx = atan(y/(x + tolx2))
   atxy = atan(x/(y + tolx2))
   ```

2. 用四个角点按 −、+、+、− 的顺序逐项累加：

   ```text
   cf(1,3) ∓= (e2·ak)·(y·alr + x·atyx)
   cf(2,3) ∓= (e2·ak)·(x·alr + y·atxy)
   ```

   角点依次为 (ix,iy)、(ix,iy+1)、(ix+1,iy)、(ix+1,iy+1)。

**对数项**（:551-569）：

- xly2y1：对 iy ∈ [iy0, my−1]、ix ∈ [−mx, mx]：
  - 若 min(|y(ix,iy)+r(ix,iy)|, |y(ix,iy+1)+r(ix,iy+1)|) < tolx，取 0；
  - 否则取 x(ix,iy)·ln((y(ix,iy+1)+r(ix,iy+1))/(y(ix,iy)+r(ix,iy)))。
- ylx2x1：对 iy ∈ [iy0, my]、ix ∈ [−mx, mx−1]：
  - 若 min(|x(ix,iy)+r(ix,iy)|, |x(ix+1,iy)+r(ix+1,iy)|) < tolx，取 0；
  - 否则取 y(ix,iy)·ln((x(ix+1,iy)+r(ix+1,iy))/(x(ix,iy)+r(ix,iy)))。

**主项**（:571-591），对 iy ∈ [iy0, my−1]、ix ∈ [−mx, mx−1]，每个分量分两步累加：

```text
cf(3,3) −= e1·(xly2y1(ix,iy) + ylx2x1(ix,iy))
cf(3,3) += e1·(xly2y1(ix+1,iy) + ylx2x1(ix,iy+1))

cf(1,1) −= (e1·xly2y1(ix,iy) + e2·ylx2x1(ix,iy))
cf(1,1) += (e1·xly2y1(ix+1,iy) + e2·ylx2x1(ix,iy+1))

cf(2,2) −= (e1·ylx2x1(ix,iy) + e2·xly2y1(ix,iy))
cf(2,2) += (e1·ylx2x1(ix,iy+1) + e2·xly2y1(ix+1,iy))
```

**对称关系**（:595-601），对 iy ∈ [iy0, my−1]：

```text
cf(3,1) = −cf(1,3)
cf(3,2) = −cf(2,3)
cf(1,2) = cf(2,1)
```

**算术约定**：与 Hertz 规格相同。

- 不用 FMA，乘除按左结合顺序书写。
- `ln`、`atan`、`sqrt` 用 Rust 标准库。
- x² 写成 x*x。

**以二进制为准**（D-010）：Claude 会用 Fortran 驱动程序实测二进制的结果。如发现二进制与源码不一致，另写附录说明，你不需要自行反汇编。

## 4 错误契约

以下情况返回 Err：

- 任一浮点输入不是有限值 → `NonFiniteInput`
- mx == 0 或 my == 0 → `EmptyGrid`
- dx 或 dy 不为正 → `NonPositiveSpacing`

ν 和 K 不做范围检查，与 Fortran 一致，只要求是有限值。数组大小为 (2mx)·(2my)·9；如果超出 usize 范围或无法分配，返回 `GridTooLarge`。

## 5 已知的 Fortran 边界行为（只需复现，不必修正）

- 若某个角点恰好有 x = y = 0（xshift = 0.5·dx 且 yshift = 0.5·dy 时会出现），则 alr = −∞。|ak| ≥ 1e-6 时，y·alr 会得到 NaN。兼容模式照样计算，Claude 会实测确认后决定是否另作处理。
- 半格平移（xshift = 0.5·dx）会让观测点落在单元边界上，这时由上面的 tolx 规则处理。

## 6 测试与质量要求（Codex 负责）

**模块内单元测试**，至少覆盖：

- 对称赋值：(1,2)=(2,1)，(3,1)=−(1,3)，(3,2)=−(2,3)。
- ak = 0 或 |ak| < 1e-6 时，耦合项为零。
- my = 1 时 iy = −1 这一行为零。
- 无平移时的空间对称性：A^wz、A^ux、A^vy 在 ix→−ix 和 iy→−iy 下对称（注意数组的下标范围不对称），A^vx 反对称。
- 正方形自身项的闭式值：A^wz(0,0) = (1−ν)/π · 4·ln(1+√2)·dx。
- 每个错误变体。

**质量要求**：

- 以下命令全部通过：`cargo fmt --check`、`cargo clippy --all-targets -- -D warnings`、`cargo test`、`cargo doc --no-deps`。
- 不引入外部依赖。
- 单个文件不超过约 400 行。
- rustdoc 用中文，每个公共项注明对应的 Fortran 行号。

**文件分工**：`tests/`、`docs/migration/`、`tools/` 由 Claude 负责，你不要修改。
