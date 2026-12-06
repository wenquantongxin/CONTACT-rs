# 切向阶段时间线

时间为本机 PST，格式与 [LOG_LAYER_C](LOG_LAYER_C.md) 相同。阶段目标见 D-019：依次做 Cattaneo 平移、Carter 二维稳态滚动、三维稳态滚动，工作在本地分支 `layer-c-tang` 上进行。

| 时间 | 角色 | 事件 |
|---|---|---|
| 2026-12-06 11:28 前 | 用户 | 同意进入切向阶段，按 Cattaneo → Carter → 三维稳态滚动的顺序推进（D-019） |
| 2026-12-06 11:28–11:36 | Claude | 建立 module 3 的库接口基线 `tools/fortran_ref/cntc_module3.py`，每个算例在独立子进程中运行。上游 python_intfc 有两处缺陷（L-030），其中 setundeformeddistc 会静默丢弃二维数组，是读回 fld_h 时发现的。首个 Cattaneo 序列与 Mindlin 解相差约 0.05% |
| 2026-12-06 11:36–11:50 | Claude | 通读 TangCG、TANG 循环、stang_rhs、set_tang_rhs、panprc 和输出层。确认 G=0、T=1 的路径是先 NormCG，再在 TANG 循环中调用 TangCG，TangCG 对 x、y 块使用 FFT 预条件器。发现三处默认单精度（facnel、0.01、1e-8，L-031），以及输出层的舍入处理（L-032）和 g=0 时的除零（L-033） |
| 2026-12-06 11:40–11:52 | Claude | 基线脚本增加迭代日志（flow=6）、刚体平移场 wx/wy 和组合材料常数。生成器 `gen_tang_golden.py` 覆盖 14 个算例、6 个法向问题，每例两次运行（eps=1e-8 和 1e-12），共 9 秒。核对结果：日志级别不影响结果（逐位相同）；刚体平移与公式逐位相同；同一法向问题在各算例中的压力逐位相同；接触区不触及网格边界。1 ulp 扰动实验中，Fortran 自身的解最多变化 4.5e-8·qmax（r1，S4）和 3.5e-12·qmax（r2），单元状态从未改变。据此沿用 C4 的规则：状态相同，差值 ≤ 100·eps |
| 2026-12-06 11:55 | Claude → 用户线程 | 提交规格 `specs/tangential_shift.md`、黄金数据、Mindlin 参照，投递任务 C6。验收测试在 contact_Assist 起草 |
| 2026-12-06 11:55–12:12 | Codex（用户线程） | C6 完成，用时 17 分钟，状态 partial。实现 `src/tangential/`，含 6 项单元测试，并新增 `fft_preconditioner_tangential`；法向预条件器的结果逐位不变（76,680 个系数）。它自行对照全部 16 次存场运行，单元状态、迭代次数和 299 步粘滑计数全部相同。另做了几项诊断：用 ifx 单独编译不带 MKL 分支的原 TangCG，与 Rust 的 None 路径对照；查明 S14 端到端差异来自 eldiv0；用 Fortran 自身的扰动说明 S4/r2 的后期 dif 不稳定。之所以标 partial，是因为我在规格第 6 节写的三条判据过严，它逐条给出了证据。它还指出 maxin 的缺省值是 20 而不是 100 |
| 2026-12-06 12:12–12:15 | Claude | 检查改动范围：只改了 src/ 下 8 个文件，Fortran 仓库未动。逐段审阅 cg.rs、operators.rs、solve.rs，与规格第 3 节一致：单精度常数、atan2/cos/sin、两种拉回的结合顺序、约束检查顺序、残差刷新条件、预条件器关闭规则、T5/T7 的容差、AijPj1 的空行规则。验收测试首轮即全部通过，只修了测试文件里的两处 clippy 提示。随后按 Codex 的证据，把 history 的 dif 比较限定在更新量 ≥ 1e-6·\|Pt\| 的迭代上。全套检查在 pipefail 下通过：fmt、clippy、52 项单元测试、26 项集成测试、doc |
| 2026-12-06 12:15–12:16 | Claude | 提交实现与验收测试。规格升为 v1.1，附录写明 maxin 勘误和三条判据的修订；登记 L-034（eldiv0 初值） |
| 2026-12-06 12:16 | Claude → 用户线程 | 投递 C6b：把 maxin 的缺省值改为 20 |
| 2026-12-06 12:16–12:19 | Codex（用户线程） | C6b 完成，状态 done：maxin 的缺省值改为 20，rustdoc 注明四个缺省值的 Fortran 出处，相应单元测试同步修改 |
| 2026-12-06 12:20 | Claude | 复核 diff，与附录 v1.1 第 1 条一致；全套检查重跑通过，78 项测试。提交，切向阶段第一步（Cattaneo）完成 |
| 2026-12-06 12:20–12:27 | Claude | 研究稳态滚动：sgencr（cs、cv、csv 的构造）、SteadyGS、plstrc、sxbnd、check_roll_stepsize。结论如下。SteadyGS 只用 cs 和面力差 dp，dq 强制为 dx，接触单元的 facdt 都是 1。M=0 时 plstrc 的塑性分支总是违反约束，且没有残留作用。CONTACT 内嵌了 Kalker 表 E.3，但验收采用文献表值（ν=0.25，圆形，无需插值），不用 CONTACT 的插值代码。二维与三维走同一条 SteadyGS 路径，于是合为一个任务（D-020） |
| 2026-12-06 12:20–12:30 | Claude | 基线脚本增加 χ、dq 和 SteadyGS 的迭代计数。生成器 `gen_roll_golden.py` 覆盖 23 个算例，含 Carter 条带的三种网格、四档松弛参数、Kalker 线性区、χ=π、未收敛和触及尾缘的算例，共 18 秒。核对结果：刚体滑移与公式逐位相同（包括 χ=π）；日志级别不影响结果；1 ulp 扰动下 Fortran 自身的变化 ≤ 2.3e-13·qmax。Carter 力比随网格加密依次为 0.6480、0.6423、0.6421，解析值 0.6400，剩余的 0.3% 来自有限长条带【此推断后经核查不成立，见 12:50–12:52 的更正】。C11 依次为 4.29、4.18，表值 4.12。首轮有三处几何不当：两个 dx/dy 算例触及 y 向边界，k≤25 的算例触及尾缘，已调整 |
| 2026-12-06 12:30 | Claude → 用户线程 | 提交规格 `specs/steady_rolling.md`、黄金数据和 Carter、Kalker 参照，投递任务 C7。验收测试在 contact_Assist 起草 |
| 2026-12-06 12:31–12:46 | Codex（用户线程） | C7 完成，用时 15 分钟，状态 partial。实现 `solve_steady_rolling`（rolling.rs、sweep.rs、element.rs），新增 11 项单元测试，并按规格改名。它的自行对照结果：以 Fortran 法向解为输入的 33 次运行，迭代次数全部相同，1,227 次扫描的粘滑计数全部相同，面力差 ≤ 2.9e-13·qmax；改名前后平移求解的 46 次输出逐字节相同。标 partial 的原因是 T-R2 在 6 个 Carter 算例上超限（最大 1.37e-10，限值 1e-10）。它用 Fortran 直调 normcg 和 eldiv0 初值两项诊断，把原因定位到法向求解的起点（L-034）：给定同一压力时全部通过，用 eldiv0 初值时 C2/r2 降到 2.9e-14 |
| 2026-12-06 12:46–12:50 | Claude | 检查改动范围：只改了 src/tangential 下 9 个文件，Fortran 仓库未动。逐段审阅 element.rs、sweep.rs、rolling.rs、dp 滑移算子和输出，与规格第 3 节一致；Codex 还注意到 0.997 也是单精度字面量。验收：T-R1、T-R3、T-R4、T-R5 首轮通过；T-R2 复现了同样的超限，其中法向差 1.03e-10·pmax 超过原定的 100·eps，切向差恰为 μ 乘以法向差。按实测修订 T-R2（规格附录 v1.1）：法向差限为 1000·eps·pmax，面力差限为 100·eps·qmax + 2·μ·max\|Δpn\|，修订后最多占限值的 34%。全套检查在 pipefail 下通过，共 94 项测试 |
| 2026-12-06 12:50–12:52 | Claude | 更正一处推断：我曾把 Carter 剩余的 0.3% 偏离归因于条带长度有限。在库上把 dy 改为 2000、20000（Fn 按比例放大），偏离不变，推断不成立。继续加密到 dx=0.005、0.0025，偏离依次为 1.6e-3、8.1e-4，是一阶收敛，粘着区宽度 a′/a=0.600 与 Carter 解相同，因此是离散误差。验证档案按此写明 |
| 2026-12-06 12:52–13:00 | Claude | 编写切向阶段闸门报告 `TANG_REPORT.md`；台账 L-031 补记 SteadyGS 中的单精度 0.997 |
