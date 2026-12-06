# 规格：自写 FFT 与 NormCG 的 FFT 预条件器（C 层第三步，任务 C5）

- 版本：v1（2026-12-06），由 Claude 起草；用户已同意自写 FFT（D-017）
- Fortran 来源（只读）：
  - `/home/yaoyao/Documents/myProjects/CONTACT/src/m_aijpj.f90:457-708`（`fft_makePrec`）
  - `m_solvpn.f90:205-212`（预条件残差 z = M·res）
  - `m_aijpj.f90:712-1015`（`fft_VecAijPj`，仅供参考）
- 依赖：specs/normal_normcg.md（C4）、specs/inflcf_elastic.md（C3）

## 1 目标

让 Rust 的 NormCG 能走 CONTACT 的生产路径，也就是带 FFT 预条件器的那条。

实测（LEDGER L-027）：不用预条件器时，NormCG 的残差停在约 1e-8；用了预条件器，十几次迭代就能收敛到 1e-16。

矩阵向量乘在本步仍用直接求和。FFT 卷积留到性能阶段再做。

## 2 FFT 模块 `contact_rs::fft`

- **长度**：支持任意长度 n ≥ 1。
- **算法**：混合基 Cooley–Tukey，对 2、3、4、5 做专门的蝶形运算；其他素因子 p 用 O(p²) 的直接 DFT。
- **来源**：按教科书算法独立实现，不抄现有库的代码。rustdoc 写明算法来源，例如 Cooley & Tukey 1965，或 Van Loan《Computational Frameworks for the FFT》。
- **复数类型**：自定义 `Complex64`（re、im），不引入依赖。
- **一维接口**：正变换和逆变换。逆变换不做 1/n 缩放，由调用方负责，并在文档中写明。
- **二维接口**：按行、列分别变换，数组为 nx×ny，行主序，x 变化最快。
- **精度目标**：与 O(n²) 的直接 DFT 相比，‖FFT(x) − DFT(x)‖∞ ≤ 8·log2(n)·ε·‖x‖₁。往返误差 ‖IFFT(FFT(x))/n − x‖∞ ≤ 8·log2(n)·ε·‖x‖∞。

## 3 预条件器 `contact_rs::influence::fft_preconditioner`

```rust
/// 对应 fft_makePrec（m_aijpj.f90:457-708），只处理 (3,3) 分量。
/// 返回的矩阵与输入的 mx、my 相同；(3,3) 分量为 G²·ms，其余分量为 0。
pub fn fft_preconditioner(cs: &InfluenceMatrix, shear_modulus: f64)
    -> Result<InfluenceMatrix, InfluenceError>;
```

**计算步骤**（按源码逐步复现，数学上等价即可，不要求逐位一致）：

1. 取 nx = 2·mx，ny = 2·my。建立零数组 a[nx×ny]，对 ix ∈ [−mx, mx−1]、iy ∈ [−my, my−1] 赋值：

   ```text
   a[(ix+mx) + nx·(iy+my)] = cf(ix, iy, 3, 3)
   ```

   这样偏移 (0,0) 位于数组中心 (mx, my)，与 Fortran 的 iof1 写法一致。

2. 正变换：Â = FFT2(a)。

3. 逐点取倒数：M̂ = 1/Â。若某个频率的 Â 为 0，返回 `Err(SingularSpectrum)`；Fortran 此时会得到 Inf。

4. 逆变换并缩放：ms = Re(IFFT2(M̂))/(nx·ny)。Fortran 用的是实数逆变换，这里虚部应为舍入噪声，可在 debug 构建中断言其量级。

5. 截回并缩放：m(ix, iy, 3, 3) = G²·ms[(ix+mx) + nx·(iy+my)]。

## 4 NormCG 的预条件路径

`normal::SolverParams` 增加字段 `preconditioner: Preconditioner`：

```rust
pub enum Preconditioner { None, Fft }
```

默认值取 `Fft`，与 CONTACT 带 MKL 编译时一致。

当取 `Fft` 时：

- 在 `solve_normal` 开始时，由 problem.influence 和 G 构造 M。
- 主循环第 2 步改为：

  ```text
  z_i = (1/G)·Σ_j m(i−j, 3, 3)·res_j       // 只对接触单元计算
  ```

  外部单元的 z 保持为 0。这对应 VecAijPj(igs, AllInt, z, …, ms)，其中 ms%ga_inv = 1/G。

- 其余步骤与 C4 规格完全相同。Force 时同样对 z 做 proj_avg。

C4 的公共 API 只增加 `preconditioner` 这一个字段，其余不变。

## 5 验收方式（Claude 负责）

- **对照 Fortran iprec=1**（驱动程序 drv_normcg，数据为 tests/data/normal 中的 f1_* 和 f2_*/fields_tight.csv）：
  - 接触集相同；
  - 迭代次数相差不超过 1；
  - |Δp| ≤ 100·eps·pmax。按 C4 的教训，在 eps 处停止的迭代解对舍入敏感，见 dossiers/normal_normcg.md 第 3 节。
- **互补条件残差**（不依赖 Fortran）：eps=1e-12 时，接触区 |h+u−pen| ≤ 1e-11·pen。Fortran 生产路径实测为 4e-14·pen。
- **FFT 自检**：与直接 DFT 对照、Parseval 恒等式、δ 函数和常数输入，覆盖 n = 1、2、3、5、7、12、30、41、82、97、128、210 这些长度。

## 6 质量要求

与 C3、C4 相同：fmt、clippy、test、doc 全部通过；不引入依赖；单个文件不超过约 400 行；rustdoc 用中文。

**文件分工**：只修改 `src/`，`tests/`、`docs/`、`tools/` 由 Claude 负责。
