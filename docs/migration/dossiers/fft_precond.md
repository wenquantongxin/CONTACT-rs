# 验证档案：自写 FFT 与 NormCG 的 FFT 预条件器

**结论**：带 FFT 预条件器的 NormCG 与 Fortran 生产路径在 eps=1e-8 和 1e-12 两档下迭代次数全部相同，接触集逐单元相同，压力差不超过 6.5e-14·pmax；eps=1e-12 时接触区间隙不超过 1.27e-12·pen，L-027 由此解决。自写 FFT 的误差最多用到容差的 7.5%。

- Rust 代码：
  - `contact_rs::fft`（`src/fft/`）
  - `contact_rs::influence::fft_preconditioner`
  - `normal::Preconditioner::Fft`，默认启用
- Fortran 源：
  - `m_aijpj.f90:457-708`（`fft_makePrec`，内部调用 MKL DFTI）
  - `m_solvpn.f90:205-212`
- 规格：[specs/fft_precond.md](../specs/fft_precond.md)。依据的设计原则：自写 FFT，不引入外部依赖（见 [README](../README.md#设计原则)）。
- 验收测试：
  - `tests/fft_acceptance.rs`，3 项
  - `tests/normal_acceptance.rs` 中的 T-N3 与机器精度检查

## 1 FFT【运行】

参照用测试文件内独立编写的直接 DFT：角度按 (j·k mod n) 精确约化，求和用 Kahan 补偿。

**一维**：共 26 种长度，含素数 41、97，以及 1000、1024。正、逆变换的误差都不超过容差 8·log2(n)·ε·‖x‖₁，最大只占容差的 7.5%。往返误差和 Parseval 关系也满足。

**二维**：共 8 种形状，含 48×36 和 82×1。

**另一组独立自检**：66 组输入，参照为 70 位精度的直接 DFT，最大误差 1.44e-14，约占限值的 5%。

## 2 预条件器

做法与 Fortran 相同：

1. 把 (3,3) 平面以 (mx,my) 为零偏移，放进 2mx×2my 的周期数组；
2. 做 FFT，逐频率取倒数，再做逆 FFT 并除以 nx·ny；
3. 截回原下标范围，乘以 G²。

Rust 用复数 FFT，Fortran 用 MKL 的实数 FFT，两者只在舍入上有差别。

## 3 带预条件器的 NormCG【运行】

**对照 Fortran 生产路径**（iprec=1，即 MKL 预条件器加 FFT 卷积）：

- eps=1e-8 和 1e-12 两档下，各工况的迭代次数完全相同：

  | eps | 各工况迭代次数 |
  |---|---|
  | 1e-8 | 19、17、12、16、10、9、0 |
  | 1e-12 | 22、19、13、20、11、10、0 |

- 接触集逐单元相同。
- 压力差 \|Δp\|/pmax ≤ 6.5e-14，pen 的相对差 ≤ 3.3e-16。

**不依赖 Fortran 的检查**：eps=1e-12 时，接触区间隙 \|gap\|/pen 最大为 1.27e-12（N1_n12），其余不超过 4.8e-13。不用预条件器时这个量约为 1e-8，所以 L-027 已经解决。

## 4 容差依据

| 比较 | 容差 | 依据 |
|---|---|---|
| FFT 对直接 DFT | 8·log2(n)·ε·‖x‖₁ | 规格目标；实测最多用到 7.5% |
| 对 F1、F2（T-N3） | 迭代次数相差 ≤ 1；接触集相同；\|Δp\| ≤ 100·eps·pmax | 与 T-N1 相同：在 eps 处停止的迭代解对舍入敏感。实测迭代次数全部相同，差值不超过 6.5e-14 |
| 机器精度检查 | 接触区 \|gap\| ≤ 1e-11·pen | Fortran 实测为 4e-14·pen；Rust 实测最大 1.27e-12·pen |
