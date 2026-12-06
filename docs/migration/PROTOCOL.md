# 协作协议：Claude 主控，Codex 实现

## 角色

- **Claude**：负责规格、Fortran 基线、独立参照（mpmath）、验收测试、审阅、提交和阶段报告。
- **Codex**：按规格实现 Rust 代码，并编写模块内单元测试。
- 同一个核的实现和验收不由同一方编写。

## 文件所有权

- Codex 负责：`src/`、`Cargo.toml`
- Claude 负责：`docs/migration/`、`tools/`、`tests/`（含 `tests/data/`）、`AGENTS.md`

如需修改对方负责的文件，须在报告中说明理由。

## 分支与提交

- 校准阶段的工作放在本地分支 `calibration`。
- 只有 Claude 提交，且只提交到本地，不推送到 GitHub。
- 是否合并进 main，由用户在闸门评审时决定。

## NO SHA

不得用 SHA、哈希、摘要或 Git 提交号来标识基线、工件，或判断兼容性（详见 `~/.codex/AGENTS.md`）。

基线用以下信息标识：版本串、编译器及编译参数、导出接口、可复现的参考输出。

## 证据标注

文档中把每条结论标为以下四类之一：

- 【源码】：读源码或手册所得
- 【运行】：实际运行所得
- 【计算】：独立计算所得
- 【推断】：尚未验证

## 容差

每个比较量都要写明容差及依据。

| 编号 | 场景 | 容差 |
|---|---|---|
| T1 | Rust 与 Fortran 的二分判定序列相同 | 各输出相对差 ≤ 16 ulp（暂定，用实测标定） |
| T2 | 判定序列不同 | 落在 mpmath 给出的二分误差带内，并记录第一个翻转点 |
| T3 | 与"精确输入的物理解"（mpmath 的 t_\*）对照 | 相对误差 ≤ 1.05·band + 32ε。band 由 mpmath 逐例计算：曲率分支计入二分步长 2⁻ⁿ 及 eli 舍入造成的根偏移，两个分支都计入 mc 在双精度下约 2ε 的舍入。说明：极扁的半轴分支中，仅 mc 的舍入就会让 a1 偏离 t_\* 约 1.5e-8，所以这里不能用固定的 ulp 限值（2026-12-06 根据 C2 的意见修订，原写法与测试不一致） |
| T3' | 与"同一组 double 中间量下的精确公式值"（a_\*）对照 | ≤ 8 ulp。这一项单独验证算术精度，不依赖 Fortran。依据：Fortran 对 a_\* 实测最大 6 ulp |
| T4 | 与上游 ref_out 对照 | 相对 5e-4（ref_out 用 G12.4 格式，只有 4 位有效数字） |
| T5 | 内部关系 | 交换输入：逐位相等（Fortran 实测：两个分支都逐位相等）<br>载荷齐次：≤ 8 ulp（Fortran 实测 1 ulp）<br>单位缩放：≤ 16 ulp（Fortran 实测 pen 为 8 ulp）<br>N=0/N=1 往返：≤ 8 ulp（Fortran 实测 1 ulp）<br>分支往返：不超过 4 倍二分误差带 |

## 分歧处理

1. 保留最小复现输入。
2. 找出最早出现分歧的中间量。
3. 同一处分歧最多修复 3 轮。仍无法解释时，记入 [LEDGER](LEDGER.md) 并上报用户，不带着未解释的分歧继续推进。

## 通信通道

- 从 2026-12-06 起（D-013），Claude 用 `codex queue --thread <用户线程> --message … --resume` 把任务投进用户的 Codex 线程，用户可以在应用里直接看到执行过程。
- 每个任务的说明写明背景、文件所有权和完成信号。Codex 完成后把报告写到 `contact_Assist/orchestration/<任务>/report.json`，字段沿用同目录的 schema.json。Claude 在后台等待这个文件出现。
- 校准阶段早期（C1、C1b）曾改用 `codex exec` 非交互会话执行，用户在自己的线程里看不到，此后不再采用。

## 文件存放

- 运行产物、编译产物、大体量数据：放在 `/media/yaoyao/新加卷/TeamProjects/mk/contact_Assist`。
- 来源明确、可公开复现的最小回归数据：放在 `tests/data/`。

## 环境

- Rust：`source /media/yaoyao/新加卷/TeamProjects/mk/contact_Assist/activate-rust.sh`。这会把 CARGO_HOME、RUSTUP_HOME、CARGO_TARGET_DIR 都设到 contact_Assist 下。
- Fortran 运行时：设置 `LD_LIBRARY_PATH=/home/yaoyao/anaconda3/envs/contact-oneapi/lib`。
- Fortran 源码 `/home/yaoyao/Documents/myProjects/CONTACT` 只读，不修改。
