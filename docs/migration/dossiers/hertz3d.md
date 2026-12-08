# 验证档案：Hertz 三维核

**结论**：55 个 hzcalc3d 工况的各输出与 Fortran 相差不超过 6 ulp，其中 27 例逐位相同，40 个曲率分支工况的二分判定序列全部相同。独立实现的椭圆积分与 mpmath 相差不超过 2.78 ulp，比 Fortran 更准。

- 对应的 Rust 模块：`contact_rs::hertz`
- 对应的 Fortran 例程：`m_hertz.f90` 中的 `ellip_bd`、`eli`、`bisec`、`hzcalc3d`、`elliptic_to_curv`
- 规格：[specs/hertz3d.md](../specs/hertz3d.md)
- 验收测试：`tests/hertz3d_acceptance.rs`
- 数据：`tests/data/hertz3d/`，由 `tools/fortran_ref/gen_hertz_golden.py` 生成。可用 `--out-dir` 重新生成并逐字比对。
- 复现：这些证据已经只凭仓库文档独立复现过一次。

本档案回答"为什么算得对"。证据分为【源码】【运行】【计算】【推断】四类。

## 1 问题定义

| 项 | 内容 |
|---|---|
| 给定量 | 组合弹性模量 E\* = G/(1−ν)<br>几何量二选一：组合曲率 A1、B1（IPOTCN=−1），或接触椭圆半轴 aa、bb（IPOTCN=−3）<br>载荷二选一：法向总力 Fn（N=1），或压入量 pen（N=0）<br>二分容差 epshz |
| 求解量 | 另一组几何量（半轴或曲率）、pen 或 Fn、cp = √(aa·bb)、rho = 2/(A1+B1)<br>派生量：aob = aa/bb，p0 = 1.5·Fn/(π·aa·bb) |
| 单位 | 只要求单位自洽，CONTACT 默认 mm、N、N/mm²<br>例外：TINY = 1e-20（1/mm）和 PENMIN = 1e-9（mm）带单位 |
| 坐标 | x 为滚动方向，y 为横向；曲率较大的方向对应较短的半轴 |
| 控制方式 | IPOTCN=−1/−3 与 N=0/1 两两组合<br>IPOTCN=−2：给定 A1 和 aob，迭代求 B1 |
| 适用范围 | 曲率和半轴都须为正。长短轴比的上限取决于二分容差，见第 4 节 |

## 2 实现选择

1. **椭圆积分独立实现**：用 Carlson R_F/R_D 计算，B = mc·R_D(0,1,mc)/3，D = R_D(0,mc,1)/3（DLMF 19.25.1）。没有翻译 Fukushima 的 `ellip_bd`；只保留它的两个端点约定。
2. **兼容模式**：二分的结构、判定用的乘积形式、各表达式的运算顺序都与 Fortran 相同。
3. **以二进制行为为准**：二进制里的 `eli` 实际计算的是 mc·D/B，源码写的是 (E−B)/B（L-018）。
4. **错误契约**：非法输入返回 `Err`（见第 6 节）。

## 3 证据

### 3.1 基线身份【运行】

用本地构建运行 fastsim、tractcurv、cattaneo 三个示例，都复现了上游 ref_out。差异只有两类：
- 版本串、线程数和计时表；
- cattaneo 中一个约 1e-20 的噪声量。

详见 [BASELINE](../BASELINE.md)。

### 3.2 椭圆积分（H0）【运行】

| 比较 | 点数 | 最大偏差 |
|---|---|---|
| Rust `assoc_bd` 对 mpmath（50 位） | 150 | B 1 ulp，D 1 ulp |
| Rust `assoc_bd` 对 mpmath（补充核查，85 位） | 171,725 | 2.78 ulp |
| Rust 对 Fortran `ellip_bd` | 150 | B 4 ulp，D 3 ulp |
| Fortran 对 mpmath | 150 | B 9 ulp（渐近分支，L-016），D 3 ulp |
| Rust `eli` 对 Fortran | 22 | eli 0.5ε（绝对误差），K 2 ulp，E 1 ulp |

结论：Rust 的椭圆积分比 Fortran 更准，两者之差不超过 4 ulp。

### 3.3 hzcalc3d（H1–H6，55 例）【运行】

- **二分路径**：40 个曲率分支工况的判定序列全部与 Fortran 相同。Fortran 一侧的序列是用 Python 调用 Fortran 的 `eli` 回放得到的，每例都用 Fortran `bisec` 返回的末点核对过。另外 15 例属于半轴分支，不做二分。
- **算术精度（T3'，不依赖 Fortran）**：与"同一组 double 中间量下的精确公式值"相比，Rust 最大偏差为 pen 6 ulp，其余不超过 4 ulp；Fortran 最大也是 6 ulp。
- **与 Fortran 的差**：27 例的 8 个输出逐位相同。其余各量的最大差为：a1 2、b1 1、aa 2、bb 2、cp 2、pen 3、fn 6、rho 2 ulp，都在 T1 限值（16 ulp）以内。
- **对精确真值**：每个输出都落在 1.05·band + 32ε 之内，"实际误差/容差"的最大比值为 0.952（bb、pen）。
- **Fortran 的自检结果**：
  - 对"同一组 double 中间量下的精确值"，Fortran 不超过 6 ulp；
  - Fortran 对真值的最大比值为 0.99998，说明二分误差几乎用满了理论上界。
- **覆盖范围**：
  - 圆形，两个分支 × 两种控制方式；
  - 上游锚定算例（fastsim、tractcurv）和一个轮轨典型工况；
  - 近圆阶梯 δ = 1e-2 至 1e-14；
  - 极扁阶梯 y = 1e-1 至 1e-8，各配三种 epshz（1e-9、1e-6、1e-5）；
  - 半轴分支长短轴比 10 至 1e4。

### 3.4 独立关系（H3）

| 关系 | Rust【运行】 | Fortran【运行】 | 发现哪类错误 |
|---|---|---|---|
| 圆形闭式解 a = (3Fn/(8A·E\*))^(1/3) | 在误差带内 | 在误差带内 | 常数因子、E\* 定义、A=1/(2R) 约定 |
| 交换 a1↔b1 或 aa↔bb | 逐位对称 | 逐位对称 | 轴向映射 |
| Fn×8：半轴×2、pen×4、p0×2 | ≤ 8 ulp；k、K、E 逐位不变 | 1 ulp | 指数、非齐次项（发现不了常数因子） |
| 单位从 mm 换成 m | ≤ 16 ulp | pen 8 ulp | 隐藏的带单位常数 |
| N=1 → N=0 往返 | ≤ 8 ulp | 1 ulp | 两套公式不一致 |
| −1 分支 → −3 分支往返 | ≤ 4·band | a1 相对差 2.0e-10 | 两个分支不一致，以及二分残差 |

### 3.5 IPOTCN=−2（elliptic_to_curv）【运行】

- **迭代次数**：5 例全部与 Fortran 相同（8、9、2、101、101）。
- **A1（tractcurv）**：b1、aa、bb、rho、cp 都复现了 ref_out 的 4 位有效数字。
- **A4、A5**：Rust 和 Fortran 都跑满 101 次仍未收敛（L-020）。Rust 通过 `converged=false` 明确报告；Fortran 不报告。

### 3.6 Fortran 二进制与源码的差异（L-018）

本地二进制（ifx -O3，fast=1）把源码 `(ell_e − ell_b)/ell_b` 化简成了 mc·D/B：
- 【运行】17 个点全部与 mc·D/B 逐位一致。
- 若照源码实现，极扁半轴工况的 a1 会与 Fortran 差出 580 万 ulp。
- 按二进制的行为实现后，与 Fortran 的差不超过 2 ulp，同时还消除了 3 例近圆工况的判定翻转。

## 4 适用范围与已知限制

二分在 k 上按绝对宽度结束，残差 |Δk| ≤ 2⁻ⁿ。由此 g = aa/bb 的相对误差约为 (k/g²)·2⁻ⁿ【计算】：

| y = 小曲率/大曲率 | g | epshz=1e-9 | 1e-6 | 1e-5 |
|---|---|---|---|---|
| 0.5 | 0.631 | 1.8e-9 | 1.9e-6 | 1.5e-5 |
| 0.1 | 0.222 | 1.8e-8 | 1.9e-5 | 1.5e-4 |
| 1e-2 | 0.0550 | 3.1e-7 | 3.2e-4 | 2.5e-3 |
| 1e-3 | 0.0147 | 4.3e-6 | 4.4e-3 | 3.5e-2 |
| 1e-4 | 0.00412 | 5.5e-5 | 失效 | 失效 |

- **饱和**：k 最大只能取 1−2⁻ⁿ，因此长短轴比有上限。epshz=1e-9 时约为 23170，y < 1.9e-8 时结果不再随输入变化；1e-6 时约为 724；1e-5 时约为 256。
- **各调用路径的 epshz**：
  - hzsol：1e-9（单精度字面量）
  - KPEC/ANALYN：1e-6
  - 轮轨模块：用户设定的求解容差，示例中为 1e-5
- **近圆**：aa/bb 本身是准确的。但偏差 aa/bb−1 的相对精度在 δ < 1e-10 后开始下降（L-017），所以近圆工况的容差应施加在 aa/bb 上，而不是 aa/bb−1 上。
- **−2 路径**：外层容差为 10·epshz，低于内层的噪声底，aob 偏离 1 较多时可能永远无法收敛（L-020）。
- **隐藏单位常数**：TINY、PENMIN 只在接近零的输入下起作用。

## 5 各比较量的容差依据

| 比较 | 容差 | 依据 |
|---|---|---|
| assoc_bd 对 mpmath | ≤ 4 ulp | 规格目标；实测最大 1 ulp（150 点），补充核查最大 2.78 ulp |
| assoc_bd 对 Fortran | ≤ 16 ulp | Fortran 自身最多偏离 9 ulp，加上 Rust 的 4 ulp |
| eli 对 mpmath / Fortran | 8ε / 16ε（绝对） | eli 的舍入误差以绝对量计，约 1ε |
| K、E 对 mpmath / Fortran | 8 / 16 ulp | B、D 的误差经一次加法传递 |
| hzcalc3d 对 Fortran，判定相同（T1） | ≤ 16 ulp | Fortran 算术链不超过 6 ulp（实测），再加上椭圆积分的差 |
| hzcalc3d 对真值（T2/T3） | 1.05·band + 32ε | band 由 mpmath 逐例计算：二分步长（含 eli 舍入造成的根偏移）加 mc 舍入。极扁的半轴分支中，仅 mc 舍入就会让 a1 偏离约 1.5e-8，所以不能用固定 ulp 限值 |
| hzcalc3d 对同一组中间量下的精确值（T3'） | ≤ 8 ulp | Fortran 实测最大 6 ulp；Rust 实测最大 6 ulp |
| 交换对称 | 0（逐位） | Fortran 实测逐位对称 |
| 载荷齐次、N 往返 | ≤ 8 ulp | Fortran 实测 1 ulp |
| 单位缩放 | ≤ 16 ulp | Fortran 实测 pen 为 8 ulp |
| −1 → −3 分支往返 | ≤ 4·band | y 对 g 的局部幂次约 1.5，乘以两个半轴误差之和 |
| −2 路径，收敛工况 | 相对 1e-7 | 两边都满足 1e-8 的收敛容差，b1 的灵敏度约 1.5 |
| −2 路径，未收敛工况 | 相对 1e-6，且收敛状态相同 | 两边都停在内层噪声底附近，约 1e-7 |
| 对 ref_out | 相对 5e-4 | 输出格式为 G12.4 |

## 6 非法输入：Fortran 行为与 Rust 契约

| 输入 | Fortran【运行】 | Rust |
|---|---|---|
| a1=0 | 静默返回长短轴比 23170 的椭圆（库模式下看不到 ERROR） | `CurvatureTooSmall` |
| a1<0<b1 | `stop`（整个进程退出） | `CurvatureTooSmall` |
| a1、b1 都为负 | `stop` | `CurvatureTooSmall` |
| 曲率分支，Fn<0 | 按 0 处理，返回零接触 | `NegativeForce` |
| 曲率分支，Fn=0 | 零接触 | 零接触（Ok） |
| 曲率分支，pen<0 | 零接触 | 零接触（Ok），pen 原样返回 |
| 半轴分支，0<pen<PENMIN | 钳到 PENMIN | 钳到 PENMIN（Ok），trace 中标记 |
| 半轴分支，pen=0 | 钳到 PENMIN，得到 a1≈9e-12 | `NonPositivePenetration` |
| 半轴分支，Fn=0 | rho=Inf | `NonPositiveForce` |
| aa=0 | NaN | `NonPositiveSemiAxis` |
| epshz≥1 | x 未初始化，实测被当成圆形计算 | `InvalidTolerance` |
| E\*=0 | Inf | `NonPositiveModulus` |
| 任一输入为 NaN 或 Inf | 未测 | `NonFiniteInput` |
