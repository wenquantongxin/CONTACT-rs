# 验证档案：法向接触求解 NormCG（v1，不用预条件器）

- Rust：`contact_rs::normal::solve_normal`（`src/normal/`）。由 Codex 在用户线程中实现（任务 C4），Claude 审阅。
- Fortran：`m_solvpn.f90:25-470`（`normcg`），在 `use_fftprec=.false.`、`is_sens=.false.`、`iplan≠4` 的配置下；另含 `snorm` 中的前后处理。
- 规格：[specs/normal_normcg.md](../specs/normal_normcg.md) v1
- 验收：`tests/normal_acceptance.rs`（3 项）
- 数据：`tests/data/normal/`，由 `tools/fortran_ref/gen_normal_golden.py` 生成
- Fortran 驱动程序：`tools/fortran_ref/drivers/drv_normcg.f90`，直接调用编译后的 normcg

## 1 问题定义

均匀网格上的无摩擦法向接触问题。

- **给定**：
  - 未变形距离 h；
  - 影响系数 (3,3) 分量与 G；
  - 压入量 pen，或总力 Fn；
  - 求解参数 eps、maxcg。
- **求解**：压力 p、接触集、pen 或 Fn。
- **离散互补条件**：
  - 接触单元：h + A·p − pen = 0，且 p ≥ 0；
  - 外部单元：h + A·p − pen ≥ 0，且 p = 0。

## 2 证据【运行】

### 2.1 对照 Fortran，同一算法（iprec=0）

共 8 例：

- **结构**：8 例的迭代次数全部相同，接触集逐单元相同，共 2468 个单元。
- **压力差**（相对 pmax）：7 例不超过 2.3e-13；N1_n24 为 1.29e-9。
- **pen 相对差**：不超过 3.4e-12。

Codex 另做的对照：13 个常规与边界工况，包括单单元、单行、平面、numinn 的各个阈值、迭代上限、大偏置。结果是结构完全一致，压力差不超过 3.4e-14。

### 2.2 对照 Fortran 生产路径（iprec=1，带 FFT 预条件器）

eps=1e-8 时：

- 接触单元数相同；
- pen 相对差不超过 1e-7；
- 两条 Fortran 路径之间本身就相差约 1e-6。

### 2.3 不依赖 Fortran 的检查

- **互补条件残差**：用测试中独立编写的直接卷积计算位移，检查 Rust 的解。
  - 接触区：|h+u−pen| ≤ 1e-6·pen；
  - 外部区：间隙不小于 −1e-6·pen；
  - 接触单元 p ≥ 0；外部单元 p = 0；
  - 合力误差不超过 1e-9·Fn。
- **与 Hertz 解比较**：圆形工况的 pen 与 Rust Hertz 核的解析值之差：

  | n | Rust 相对误差 |
  |---|---|
  | 12 | 2.45e-4 |
  | 18 | 6.08e-4 |
  | 24 | 4.50e-4 |

  粗网格上误差不单调，原因是接触边缘相对网格的位置不同。网格加密时的单调收敛已由 Fortran 测得，生产路径下 n=20、40、80 依次为 3.9e-4、1.4e-4、2.1e-5。

## 3 容差依据

| 比较 | 容差 | 依据 |
|---|---|---|
| 对 F0（T-N1） | 接触集、迭代次数相同；\|Δp\| ≤ 100·eps·pmax；pen ≤ 100·eps | 扰动实验【运行】：h 扰动 1 ulp 后，Fortran 自身的解最多变化 9.4e-7·pmax（n=12）。所以两个同样正确的实现，可以停在相差约 100·eps 的迭代点上 |
| 对 F1（T-N2） | 接触单元数相同；pen ≤ 1e-7 | 两条 Fortran 路径实测相差 1.18e-6 |
| 互补条件 | 接触区 \|gap\| ≤ 1e-6·pen | 不用预条件器时残差停在约 1e-8·pen（L-027） |
| Hertz | pen 误差 < 1e-3 | 粗网格的离散误差 |

**修订记录**：T-N1 原定为 1e-9，推理依据是"CG 前向稳定，约 40 次迭代只放大到 1e-12"。N1_n24 的实测差 1.29e-9 超出了这个限值，扰动实验随后证明那个推理不成立，于是按实测修订（见 LOG_LAYER_C）。

## 4 已知限制（继承自 Fortran）

- **L-027**：不用预条件器时，残差停在约 1e-8，eps 设得再小也压不下去。下一步（C5）补上 FFT 预条件器。
- **L-024**：力几乎全部被移出后的重新缩放漏乘了 dxdy。
- **L-025**：迭代发散时 Fortran 直接 `stop`；Rust 改为返回 `Err(Diverged)`。达到上限但未发散时，Rust 用 `converged=false` 报告。
- **L-026、L-028、L-029**：带单位的绝对常数、大偏置下初始选集为空、单精度字面量。
