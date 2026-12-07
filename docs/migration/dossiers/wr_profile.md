# 验证档案：SIMPACK 型面与样条（module 1 第 2 步，任务 C9、C9b）

- **对象**：`spline` 模块（分段三次样条及其查询）、`profile` 模块（SIMPACK 型面的读取、处理与轨距点）。由 Codex 在用户线程中实现（C9、C9b），Claude 审阅。
- **Fortran**：见规格开头所列位置；调研报告在 contact_Assist 的 `orchestration/step2-survey/profiles.md`。
- **规格**：[specs/wr_profile.md](../specs/wr_profile.md) v1.1
- **验收**：`tests/wr_profile_acceptance.rs`，T-PF1 至 T-PF5
- **数据**：`tests/data/wr_profile/`，由 `tools/fortran_ref/gen_profile_golden.py` 生成。cntc_setProfileInputFname 之后直接用 cntc_getProfileValues 读回，不经过 calculate。
- **状态**：2026-12-07 全部通过，本地分支 `module1`。

## 1 内容

- **算例**：两个 MBench 型面（钢轨 UIC60、车轮 S1002）和 24 个合成 SIMPACK 文件。合成文件由粗化的 MBench 点集逐项改动而来，覆盖：
  - 去重、近点的保留与删除（含 point.dist.min 缺省为 1e-4 的情形）；
  - zig-zag、折点，以及"相隔一个点补一个分段点"的规则；
  - 大角弧长修正、y 截断、z 截断、平移、米制单位、自动反序、缩放（含 sclfac ≤ 5e-4）；
  - spline.end 的两种出现方式；
  - 7 种错误码：100、112、182、211、212、241、323。
- **对照的量**：
  - 节点上，以及每段两个采样点、0.5 mm 等距采样上的 s、y、z、倾角；
  - 钢轨的轨距点（itask 3 的 6 个值）。

## 2 证据

### 2.1 对照库【运行】

| 项目 | 结果 |
|---|---|
| 错误码、节点数（26 个算例） | 全部一致 |
| 节点坐标、弧长 s、采样位置、采样值 y 与 z | 全部逐位相同 |
| 轨距点（16 个钢轨算例，每例 6 个值） | 全部逐位相同 |
| 倾角 | 最大 0.6 ulp(π) |

**倾角的差异**：Rust 用标准库的 atan2，库用 Intel SVML 的 atan2。Codex 用同一组导数分别调用这两种实现，逐一复现了两边的全部 5908 个角度（contact_Assist `orchestration/C9/math-probe.log`）。

### 2.2 二进制行为【运行】

- 单位换算按库的实际行为乘以倒数，即 (1000·v)·0.001，见 LEDGER L-038。
- Codex 对照编译产物，按 ifx 的运算重组次序实现了以下几处，相同输入下结果逐位一致（`orchestration/C9/*_asm.txt`）：
  - 弧长零点的"基值加增量"；
  - 大角窗口协方差对角之差；
  - Q 矩阵的倒数；
  - LDLᵀ 的平方项；
  - 右端项的加法次序；
  - 段末斜率；
  - Newton 中先减目标值再做 Horner。
- 另以同一组 s、y、z 直接调用库的 `ppspline_make_simple_sec_intpol`：UIC60 的 495 个节点、rail_close_key0 的 126 个节点上，样条系数与 Rust 逐位相同（`orchestration/C9/coeff-probe.log`、`orchestration/C9b/` 下的连续性核查）。

### 2.3 独立检查【计算】（T-PF5）

- 节点处插值准确（末节点除外，它由上一段多项式求值）。
- 分段内部节点处导数连续：
  - 斜率残差不超过 16ε·(|f|max/h + |a1|)，h 取节点两侧两段中较短的一段。实测最大 3.8e-10，出现在 UIC60 末端 h = 1.9e-5 mm 处；
  - 曲率残差不超过 1.2e-16·max|2a2|。
- 各分段两端二阶导数为零。
- 无大角修正时，s 的差等于弦长，相差不超过 8 ulp。
- 合成算例之间的关系成立：
  - 去重后与基准相同；
  - 缩放 2 倍、平移、截断后的坐标关系成立；
  - 设计的 45° 角是折点；相邻的 70°、20° 转角不是折点；
  - 整行注释中的 spline.end 不结束读取。

### 2.4 发现的 Fortran 缺陷【源码】

- **L-039**：`solve_cubic_newton` 的二次退化分支中，当极值落在区间内时没有给 df_ds 赋值，Newton 首步要用它。Rust 取起点处的多项式导数。
- **L-040**：段数少于 23 时，`get_average_heading` 不给平均走向赋值。Rust 在已有节点上取 22 点窗口计算。

两处都由 Codex 首先指出，Claude 读源码核实。现有数据都没有触发。

## 3 容差依据

见规格附录 v1.1：
- 除倾角外，要求逐位相同；
- 倾角 ≤ 2 ulp(π)，来源是 atan2 的实现差异；
- T-PF5 的判据按舍入的放大机理设定。

## 4 适用范围与已知限制

- **只支持插值样条**：λ = 0、ismooth = 0。平滑样条返回 NotSupported。
- **不支持的输入**：Miniprof 等其它格式、可变型面、按数值传入型面的接口。
- **俯视图**（`spline_add_topview`）在 C11 实现。
- **偏离**：
  - abort_run 一律改为返回错误；没有库错误码的 Rust 错误用 −1；
  - 码 121 在已知种类上不单独返回，库同样如此。
- **规格错误**：v1 的 spline.end 规则写错，C9b 按 v1.1 更正。
