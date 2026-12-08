# 迁移工作区

CONTACT 的 Fortran 代码按"数值核"逐个移植到 Rust。每个核都经过三个环节：先写规格，再按规格实现，最后与 Fortran 做差分对照，并用独立参照验收。

| 文件 | 内容 |
|---|---|
| [specs/](specs/) | 各个核的实现规格：接口、须照搬的细节、验收判据，以及验收后的附录 |
| [dossiers/](dossiers/) | 各个核的验证档案，说明为什么算得对 |
| [LEDGER.md](LEDGER.md) | 台账：Fortran 中的潜在缺陷、改进机会，以及 Rust 与 Fortran 的分歧 |
| [BASELINE.md](BASELINE.md) | Fortran 基线的身份信息和调用方法 |
| [SIMPACK_COUPLING.md](SIMPACK_COUPLING.md) | 论文分析：CONTACT 如何接入 SIMPACK（IAVSD 2011），以及论文算例 2 的复现 |
| [CALIBRATION_REPORT.md](CALIBRATION_REPORT.md) | 校准阶段报告：基础设施与 Hertz 三维核 |
| [LAYER_C_REPORT.md](LAYER_C_REPORT.md) | C 层报告：影响系数、法向接触与 FFT 预条件器 |
| [TANG_REPORT.md](TANG_REPORT.md) | 切向阶段报告：平移问题与稳态滚动 |
| [PERF_REPORT.md](PERF_REPORT.md) | 性能阶段报告：FFT 卷积与 eldiv0 |

仓库只带各核的最小回归子集。完整数据集、调研报告和中间结果放在仓库外的本地工作目录，文中记为 `$CONTACT_WORK`，不随仓库发布；完整数据可用 `tools/fortran_ref/` 的生成器重新生成。生成器读取以下环境变量：

- `CONTACT_DIR`：Fortran CONTACT 仓库的本地检出，含编译好的 `bin/contact_addon_linux64.so`；
- `ONEAPI_ENV`：提供 Intel 运行时库的 conda 环境，见 [BASELINE.md](BASELINE.md)；
- `CONTACT_WORK`：报告与完整数据的输出目录。

## 验证方法

### 基线标识

Fortran 基线不用提交号或哈希标识，而用版本串、编译器及编译参数、导出接口，以及能否复现上游参考输出来标识，见 [BASELINE.md](BASELINE.md)。

### 证据标注

文档中把每条结论标为以下几类之一：

- 【源码】：读源码或手册所得；
- 【运行】：实际运行所得；
- 【计算】：独立计算所得，例如用 mpmath；
- 【推断】：尚未验证。

个别文档另有按来源细分的标注，例如【论文】【文档】，含义在该文档开头说明。

### 容差

每个比较量都写明容差及依据。各核的判据见其规格第 4 节，验收后按实测标定的值见规格附录。下表是校准阶段（Hertz 三维核）定下的几类容差，后续规格沿用这一口径：

| 编号 | 场景 | 容差 |
|---|---|---|
| T1 | Rust 与 Fortran 的二分判定序列相同 | 各输出相对差 ≤ 16 ulp（暂定，用实测标定） |
| T2 | 判定序列不同 | 落在 mpmath 给出的二分误差带内，并记录第一个翻转点 |
| T3 | 与"精确输入的物理解"（mpmath 的 t_\*）对照 | 相对误差 ≤ 1.05·band + 32ε。band 由 mpmath 逐例计算：曲率分支计入二分步长 2⁻ⁿ 及 eli 舍入造成的根偏移，两个分支都计入 mc 在双精度下约 2ε 的舍入。说明：极扁的半轴分支中，仅 mc 的舍入就会让 a1 偏离 t_\* 约 1.5e-8，所以这里不能用固定的 ulp 限值 |
| T3' | 与"同一组 double 中间量下的精确公式值"（a_\*）对照 | ≤ 8 ulp。这一项单独验证算术精度，不依赖 Fortran。依据：Fortran 对 a_\* 实测最大 6 ulp |
| T4 | 与上游 ref_out 对照 | 相对 5e-4（ref_out 用 G12.4 格式，只有 4 位有效数字） |
| T5 | 内部关系 | 交换输入：逐位相等（Fortran 实测：两个分支都逐位相等）<br>载荷齐次：≤ 8 ulp（Fortran 实测 1 ulp）<br>单位缩放：≤ 16 ulp（Fortran 实测 pen 为 8 ulp）<br>N=0/N=1 往返：≤ 8 ulp（Fortran 实测 1 ulp）<br>分支往返：不超过 4 倍二分误差带 |

### 分歧处理

1. 保留最小复现输入。
2. 找出最早出现分歧的中间量。
3. 同一处分歧最多修复 3 轮；仍无法解释时记入 [LEDGER](LEDGER.md) 并暂停推进，不带着未解释的分歧继续。

## 设计原则

- **兼容模式**：算法结构、判定方式和表达式的运算顺序都与 Fortran 相同。
- **以二进制为准**：编译后的二进制与源码的行为不一致时，兼容对象是二进制的实际行为，差异写进规格附录和台账。例如 ifx 把 `eli` 中的 (E−B)/B 化简成了 mc·D/B（LEDGER L-018），把除以 1000 改成了乘以倒数（L-038）。
- **独立的椭圆积分**：用 Carlson 的 R_F、R_D 实现，不翻译 Fortran 中 Fukushima 的 ellip_bd。
- **错误契约**：非法输入用 `Result` 拒绝，不像 Fortran 那样得到 NaN、死循环或终止进程。这是对 Fortran 的有意偏离，清单见各规格。
- **不引入外部依赖**：FFT 自行实现；属性测试用固定种子的自写伪随机数。
