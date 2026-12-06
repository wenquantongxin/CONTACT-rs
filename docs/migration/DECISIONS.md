# 决策记录

状态分三种：

- **已确认**：用户已确认
- **暂定**：Claude 按推荐做法先行，在闸门评审时交用户确认
- **已执行**：属于环境操作，已经完成

| 编号 | 决策 | 理由 | 状态 |
|---|---|---|---|
| D-001 | 校准阶段范围：A 层基础设施加 B 层 Hertz 核（hzcalc3d 的两个分支各配两种控制方式）；elliptic_to_curv 作为第二步 | 先测出实际工作量和分歧率，再定后续节奏 | 已确认（2026-12-06，用户回复"开始校准阶段"） |
| D-002 | 第一版采用兼容模式：算法结构和表达式顺序与 Fortran 相同，epshz 作为参数传入 | 差分测试可以用紧容差；改进留到之后单独做 | 暂定 |
| D-003 | 椭圆积分独立实现（Carlson R_F/R_D），不翻译 Fukushima 的 ellip_bd | ellip_bd 的许可在仓库内无法确认 | 暂定 |
| D-004 | 错误契约：用 `Result` 拒绝非法输入（清单见 specs/hertz3d.md 第 5 节），作为对 Fortran 的有意偏离 | Fortran 在这些情况下会继续计算、`stop` 或产生 NaN | 暂定 |
| D-005 | 不引入外部依赖；属性测试用固定种子的自写 PRNG | Codex 在沙箱内无网络；依赖越少，来源审查越简单 | 暂定 |
| D-006 | rustdoc 用中文 | 沿用 `src/lib.rs` 现有风格 | 暂定 |
| D-007 | Fortran 参照脚本和 mpmath 参照脚本放进仓库的 `tools/`；运行产物放 contact_Assist | 黄金数据要能重新生成 | 暂定 |
| D-008 | 在 contact_Assist 的 Rust 工具链中安装 clippy 和 rustfmt 组件 | Google skill 的质量门槛要求 0 个 clippy 警告 | 已执行（2026-12-06） |
| D-009 | Codex 以 `-s workspace-write` 运行，比用户默认的 danger-full-access 更严 | 限定可写范围 | 暂定 |
| D-010 | 二进制行为与源码不一致时，兼容对象是**二进制的实际行为**；差异写进规格附录和台账 | 差分基线就是这个二进制。实例：`eli` 被编译器化简为 mc·D/B（L-018） | 暂定 |
| D-011 | 二分在相邻浮点数之间已没有可用中点时提前结束，Codex 偏离 1。Fortran 在这种情况下会死循环 | 只在 epshz 小于浮点间距时触发，避免挂起 | 暂定 |
| D-012 | 任务运行期间冻结规格，改动另写成附录。规格只在任务之间修改 | C1 运行中修改规格，导致 Codex 中途重读 | 暂定 |
| D-013 | 后续 Codex 任务改由用户的"🦀 Rust重构CONTACT"线程接手。派发方式：`codex queue --thread … --resume`。完成信号：Codex 把 JSON 报告写到 contact_Assist/orchestration/<任务>/report.json | 让用户能在 Codex 应用里直接看到工作过程 | 已确认（2026-12-06，用户："交由我的线程接手"） |
