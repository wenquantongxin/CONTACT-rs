# 迁移工作区

CONTACT 的 Fortran 到 Rust 迁移按"数值核"逐个推进。每个核都要经过三个环节：先写规格，再按规格实现，最后与 Fortran 做差分对照，并用独立参照验收。

| 文件 | 内容 |
|---|---|
| [PROTOCOL.md](PROTOCOL.md) | Claude 与 Codex 的分工、文件所有权、提交规则、容差政策 |
| [DECISIONS.md](DECISIONS.md) | 决策记录，列明哪些已确认、哪些暂定 |
| [LEDGER.md](LEDGER.md) | 台账，记录潜在缺陷、改进机会和分歧 |
| [BASELINE.md](BASELINE.md) | Fortran 基线的身份信息和调用方法 |
| [CALIBRATION_LOG.md](CALIBRATION_LOG.md) | 校准阶段的时间线和工作量记录 |
| [CALIBRATION_REPORT.md](CALIBRATION_REPORT.md) | 校准阶段的闸门报告：结论、卡点、待决事项 |
| [LOG_LAYER_C.md](LOG_LAYER_C.md) | C 层时间线 |
| [LAYER_C_REPORT.md](LAYER_C_REPORT.md) | C 层闸门报告 |
| [LOG_TANG.md](LOG_TANG.md) | 切向阶段时间线 |
| [TANG_REPORT.md](TANG_REPORT.md) | 切向阶段闸门报告 |
| [LOG_PERF.md](LOG_PERF.md) | 性能阶段时间线 |
| [PERF_REPORT.md](PERF_REPORT.md) | 性能阶段闸门报告 |
| [SIMPACK_COUPLING.md](SIMPACK_COUPLING.md) | 论文分析：CONTACT 如何接入 SIMPACK（IAVSD 2011），以及对 ORVD 接入层级的含义 |
| [specs/](specs/) | 各个核的实现规格 |
| [dossiers/](dossiers/) | 各个核的验证档案，说明"为什么算得对" |
