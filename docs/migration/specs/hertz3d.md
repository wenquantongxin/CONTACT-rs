# 规格：Hertz 三维核（校准阶段 B 层）

- 版本：v1，2026-12-06，Claude 起草，交由 Codex 实现
- Fortran 来源（只读参照）：`/home/yaoyao/Documents/myProjects/CONTACT/src/m_hertz.f90`，下文行号均指该文件，另注明者除外
- 相关：[PROTOCOL](../PROTOCOL.md)、[DECISIONS](../DECISIONS.md)、[LEDGER](../LEDGER.md)

## 1 范围

实现以下例程的 Rust 等价物：

- `ellip_bd`：独立实现，见第 4 节
- `eli`
- `bisec`
- `hzcalc3d`：IPOTCN=-1 和 -3 两个分支，各配 N=0 和 N=1 两种控制方式
- `elliptic_to_curv`：IPOTCN=-2，属第二步，见第 6 节

本阶段不实现：`hzsol` 的结构体胶水代码、`potcon_hertz`、`hzcalc2d`、`simpflex`、`linrol`、`shen`、KPEC/ANALYN，以及轮轨模块中的调用方。

## 2 单位与约定

内核本身不绑定单位制，只要求单位自洽。CONTACT 默认使用 mm、N、N/mm²。

例外是两个带单位的常数，沿用 Fortran 的取值：

- `TINY = 1e-20`：曲率下限判据（`m_globals.f90:36`），按 1/mm 理解
- `PENMIN = 1e-9`：-3 分支在 N=0 时 pen 的下限（`:289`），按 mm 理解

约定：

- x 为滚动方向，y 为横向。
- A1、B1 是组合曲率，例如 A1 = 1/(2·Rx1) + 1/(2·Rx2)（用户手册 eq:a1_b1）。
- `e_star = G/(1−ν)`，其中 G、ν 是组合材料常数（`m_hierarch_data.f90:1601-1602`）。
- `rho = 2/(A1+B1)`，`cp = sqrt(aa·bb)`。
- 曲率较大的方向，半轴较短。

## 3 公共 API（契约）

验收测试按此编写，名称和签名不得改动。

```rust
// src/lib.rs 顶部加 #![forbid(unsafe_code)]，并声明 pub mod hertz;
pub mod hertz {
    pub mod elliptic {
        /// 返回 (B(m), D(m))，其中 m = 1 - mc，mc ∈ [0, 1]
        pub fn assoc_bd(mc: f64) -> (f64, f64);
        pub fn carlson_rf(x: f64, y: f64, z: f64) -> f64;
        pub fn carlson_rd(x: f64, y: f64, z: f64) -> f64;
    }

    pub const TINY: f64 = 1.0e-20;
    pub const PENMIN: f64 = 1.0e-9;
    /// m_hertz.f90:43 写的是默认实型字面量 1e-9
    pub const EPSHZ_HZSOL: f64 = 1.0e-9_f32 as f64;
    /// m_snorm.f90:786, 881, 931
    pub const EPSHZ_SNORM: f64 = 1.0e-6;

    #[derive(Clone, Copy, Debug, PartialEq)]
    pub struct EllipticTriple { pub eli: f64, pub ellipk: f64, pub ellipe: f64 }
    pub fn eli(k: f64) -> EllipticTriple;

    #[derive(Clone, Debug, PartialEq)]
    pub struct BisectionTrace { pub x: f64, pub iterations: u32, pub decisions: Vec<bool> }
    pub fn bisect_modulus(y: f64, epshz: f64)
        -> Result<(EllipticTriple, BisectionTrace), HertzError>;

    #[derive(Clone, Copy, Debug, PartialEq)]
    pub enum Geometry { Curvatures { a1: f64, b1: f64 }, SemiAxes { aa: f64, bb: f64 } }

    #[derive(Clone, Copy, Debug, PartialEq)]
    pub enum NormalLoad { Penetration(f64), Force(f64) }

    #[derive(Clone, Copy, Debug, PartialEq)]
    pub struct Hertz3dInput {
        pub e_star: f64,
        pub epshz: f64,
        pub geometry: Geometry,
        pub load: NormalLoad,
    }

    #[derive(Clone, Copy, Debug, PartialEq)]
    pub struct Hertz3dSolution {
        pub a1: f64, pub b1: f64, pub aa: f64, pub bb: f64,
        pub pen: f64, pub fn_total: f64, pub cp: f64, pub rho: f64,
    }
    impl Hertz3dSolution {
        /// 按 hzsol 的规则（:77-83）：aa<=TINY 且 bb<=TINY 时返回 1，否则返回 aa/bb
        pub fn aspect_ratio(&self) -> f64;
        /// 1.5*fn_total/(PI*aa*bb)；aa 或 bb 为 0 时返回 0
        pub fn max_pressure(&self) -> f64;
    }

    #[derive(Clone, Debug, PartialEq)]
    pub struct Hertz3dTrace {
        pub y: f64, pub k: f64, pub ellipk: f64, pub ellipe: f64,
        pub g: f64, pub sqrtg: f64, pub zbla: bool,
        pub penetration_clamped: bool,
        /// 仅曲率分支为 Some
        pub bisection: Option<BisectionTrace>,
    }

    pub fn hertz3d(input: &Hertz3dInput) -> Result<Hertz3dSolution, HertzError>;
    pub fn hertz3d_traced(input: &Hertz3dInput)
        -> Result<(Hertz3dSolution, Hertz3dTrace), HertzError>;

    /// 第 6 节
    #[derive(Clone, Copy, Debug, PartialEq)]
    pub struct AspectSolve { pub solution: Hertz3dSolution, pub iterations: u32, pub converged: bool }
    pub fn hertz3d_from_aspect(e_star: f64, epshz: f64, a1: f64, aob: f64, load: NormalLoad)
        -> Result<AspectSolve, HertzError>;

    /// 实现 Display 和 std::error::Error；变体见第 5 节
    #[derive(Clone, Debug, PartialEq)]
    pub enum HertzError { /* … */ }
}
```

允许增加私有模块和内部辅助函数。不得增加外部依赖：`[dependencies]` 和 `[dev-dependencies]` 保持为空。

## 4 椭圆积分：独立实现，不翻译 Fukushima 代码

Fortran 的 `ellip_bd`（:504-1005）署名 T. Fukushima，许可情况不明。禁止逐行翻译它，也禁止抄写它的系数表。同样不要抄 GSL（GPL）、Numerical Recipes、Boost、Cephes 等现成代码。请按数学定义独立实现：

- 公式：B(m) = mc·R_D(0, 1, mc)/3，D(m) = R_D(0, mc, 1)/3，K = B + D。依据 DLMF 19.25.1，已用 mpmath 40 位验证。
- 算法：R_F、R_D 用 Carlson 复制算法（Carlson 1995, *Numer. Algorithms* 10:13–26；DLMF §19.36(i)），截断误差控制在 f64 舍入以下。rustdoc 中写明出处。
- 与 Fortran 语义保持一致的特殊情形：
  - m = 1 − mc < 1.11e-16 时，直接返回 (π/4, π/4)。这样 eli(0) 恰好等于 1。
  - mc < 1.11e-32 时，按 mc = 1.11e-32 计算。这对应 Fortran 的 Inf 保护（:590）。
- 不实现 Fortran 的 SAVE 缓存（:528、573、584）。`assoc_bd` 必须是纯函数。

精度目标：mc ∈ [0, 1] 范围内相对误差 ≤ 4 ulp。验收测试会与 mpmath 对照。

## 5 hzcalc3d 的兼容语义

"兼容模式"是指算法结构、表达式和运算顺序都与 Fortran 一致，这样差分测试才能用紧容差。

### eli(k)（:468-473）

mc = 1 − k·k；(B, D) = assoc_bd(mc)；K = B + D；E = B + mc·D；eli = (E − B)/B。

注意：计算 E 时用原始的 mc，不用钳位后的值。

### bisect_modulus(y, epshz)（bisec 在 :387-443，调用处在 :315）

```text
xl = 0; xr = 1
elr = eli(xr); ell = eli(xl)            // 先算 xr，再算 xl
while |xr - xl| > epshz:
    if (y - elr)*(y - ell) > 0: return Err(BracketLost)   // Fortran 在此调用 abort_run（即 stop）
    x = (xl + xr)/2; elx = eli(x)
    if (y - elr)*(y - elx) <= 0: xl = x; ell = elx; decisions.push(true)
    else:                        xr = x; elr = elx; decisions.push(false)
返回 eli(x) 的三元组，trace.x = x，trace.iterations = 循环次数
```

- 判定必须写成乘积形式，才能和 Fortran 的下溢行为一致。
- epshz 不在 (0, 1) 内时，在进入二分之前报错。
  - v1.2 勘误：原文写的是"Fortran 在这种情况下循环一次都不执行"，这只对 epshz ≥ 1 成立。初始区间宽度为 1，所以 epshz ≥ 1 时循环不执行，x 未定义。
  - epshz ≤ 0 时循环会执行，但中点舍入停滞后可能永远不结束（L-019）。此条由 C2 指出。

### 曲率分支（IPOTCN=-1，:296-342）

```text
zbla = b1 <= a1; y = if zbla { b1/a1 } else { a1/b1 }
(trip, bis) = bisect_modulus(y, epshz)?; k = bis.x; K = trip.ellipk; E = trip.ellipe
g = max(1e-40, 1 - k*k).sqrt(); sqrtg = g.sqrt(); rho = 2/(a1 + b1)
Force(F):        cp  = ((3*max(0,F)*rho*E) / (4*PI*e_star*sqrtg)).powf(1.0/3.0)
                 pen = 2*(cp*sqrtg)*(cp*sqrtg)*K / (rho*E)
Penetration(p):  cp  = ((max(0,p)*rho*E) / (2*K*(sqrtg*sqrtg))).sqrt()
                 F   = 4*PI*(cp*cp*cp)*e_star*sqrtg / (3*rho*E)
zbla 为真: aa = cp*sqrtg, bb = cp/sqrtg；否则 aa = cp/sqrtg, bb = cp*sqrtg
```

### 半轴分支（IPOTCN=-3，:343-381）

```text
zbla = bb <= aa; g = if zbla { bb/aa } else { aa/bb }
sqrtg = g.sqrt(); k = (1 - g*g).sqrt(); trip = eli(k); y = trip.eli; cp = (aa*bb).sqrt()
Force(F):        rho = 4*PI*(cp*cp*cp)*e_star*sqrtg / (3*F*E)
                 pen = 2*(cp*sqrtg)*(cp*sqrtg)*K / (rho*E)
Penetration(p):  p' = max(p, PENMIN)；若发生钳位，trace.penetration_clamped = true
                 rho = 2*(cp*sqrtg)*(cp*sqrtg)*K / (p'*E)
                 F   = 4*PI*(cp*cp*cp)*e_star*sqrtg / (3*rho*E)
apb = 2/rho; ama = apb/(y + 1); ami = y*ama
zbla 为真: a1 = ami, b1 = ama；否则 a1 = ama, b1 = ami
```

### 算术约定

- Fortran 的 `x**2`、`x**3` 写成连乘。
- `**(1d0/3d0)` 写成 `powf(1.0/3.0)`，不要改用 `cbrt`。
- 乘除按 Fortran 的左结合顺序书写。
- 不使用 FMA（`mul_add`）。
- π 取 `std::f64::consts::PI`，它与 Fortran 的 `4d0*atan(1d0)` 相同。

### 输出

作为输入给定的量原样返回：

- 曲率分支返回输入的 a1、b1。
- 半轴分支返回输入的 aa、bb。
- Force 控制时 `fn_total = F`。
- Penetration 控制时 pen 取输入值；半轴分支若发生钳位，pen 取 PENMIN。

### 错误契约

这是对 Fortran 行为的有意偏离，记为 DECISIONS 中的 D-004。按以下顺序检查，命中即返回 Err：

1. 任一输入不是有限值 → `NonFiniteInput { name, value }`
2. `e_star <= 0` → `NonPositiveModulus`
3. epshz 不满足 `0 < epshz < 1` → `InvalidTolerance`
4. 曲率分支，`min(a1, b1) < TINY` → `CurvatureTooSmall`
   - Fortran 的行为：
     - a1=0：继续计算，得到饱和的极扁椭圆（长短轴比约 23170）；库模式下 stdout 上看不到 ERROR 信息。
     - 一正一负：执行 stop。
     - 两者都为负：y>1 时执行 stop；两者相等时得到 NaN。
     - 以上为【运行】结果，修正了 v1 规格中"两者都为负时得到 NaN"的推断。
5. 半轴分支，aa、bb 不全为正 → `NonPositiveSemiAxis`
6. 曲率分支 + Force，F < 0 → `NegativeForce`
   - Fortran 把 F 当作 0 处理。
   - F == 0 是合法输入，返回零接触解：cp = pen = aa = bb = 0。
7. 半轴分支 + Force，F <= 0 → `NonPositiveForce`
   - Fortran 此时 rho 为 Inf 或负值。
8. 半轴分支 + Penetration，p <= 0 → `NonPositivePenetration`
   - Fortran 把 p 钳到 PENMIN。

曲率分支 + Penetration 且 p <= 0 是合法输入：物理上两体分离，返回零接触解，pen 原样返回。

`BracketLost` 对合法输入不应出现，保留为内部错误。

### 附录 v1.1（2026-12-06）：eli 改为 mc·D/B

源码 :473 写的是 `eli = (ell_e - ell_b)/ell_b`，但本地二进制把它化简成了 mc·D/B。该二进制由 ifx 以 -O3 编译，默认浮点模型 fast=1 允许做这类值不安全的代数化简。

- 发现：Codex 在 C1 中通过反汇编和运行发现。
- 核实：Claude 用 ctypes 在 17 个 k 值上核实【运行】。Fortran 的 `eli` 在 17 个点上全部等于 mc·D/B；在两种写法结果不同的 15 个点上，它从不等于源码的写法。

因此兼容对象改为二进制的实际行为：

```text
eli = mc*D/B      // K = B + D 和 E = B + mc*D 不变
```

这种写法还避免了极扁椭圆下 (E−B)/B 的相消。见 DECISIONS D-010、LEDGER L-018。

## 6 第二步：elliptic_to_curv（IPOTCN=-2，:96-214）

`hertz3d_from_aspect` 逐行复现 Fortran 的流程：

1. 设 `epsaob = 10*epshz`，b1 的初值取 a1。
2. 扩展区间：若 aa/bb > aob，b1 逐次减半；否则 b1 逐次加倍。条件是 iter ≤ 100。
3. regula falsi 迭代：`b1 = b1low + (aob − aoblow)/((aobhigh − aoblow)/(b1high − b1low))`，直到 `|aa/bb − aob| <= epsaob*aob` 或 iter > 100。

补充规则：

- 每次内部调用都走曲率分支。
- aa 和 bb 都小于 TINY 时（空接触，:125-128），直接返回。
- `converged` 字段报告是否满足容差。Fortran 不报告这一项。
- aob <= 0 或不是有限值 → 返回 Err。

## 7 测试与质量要求（Codex 负责的部分）

- 模块内单元测试（`#[cfg(test)]`）需覆盖：
  - 每个分支
  - 每个错误变体
  - 圆形闭式解
  - 交换对称
  - 载荷齐次（Fn×8）
  - N=0 与 N=1 往返
- 随机样本用测试内自写的确定性 PRNG（例如 SplitMix64），固定种子，不引入 proptest。
- 以下命令全部通过：
  - `cargo fmt --check`
  - `cargo clippy --all-targets -- -D warnings`
  - `cargo test`
  - `cargo doc --no-deps`
- 单个文件不超过约 400 行。
- rustdoc 用中文，与 `src/lib.rs` 现有风格一致。每个公共项注明对应的 Fortran 例程和行号。
- `tests/`、`docs/migration/`、`tools/` 由 Claude 负责，Codex 不要修改。
