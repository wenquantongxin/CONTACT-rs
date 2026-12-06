# 性能阶段时间线

时间为本机 PST，格式与 [LOG_TANG](LOG_TANG.md) 相同。阶段目标见 D-022：NormCG、TangCG 的卷积改用自写 FFT，并与 Fortran 比较耗时；附带移植 eldiv0。工作在本地分支 `perf` 上进行。

| 时间 | 角色 | 事件 |
|---|---|---|
| 2026-12-06 13:03 前 | 用户 | 同意做性能阶段；同意把 `layer-c-tang` 合并到本地 main；"任务可以按需合并"（确认 D-020） |
| 2026-12-06 13:03–13:04 | Claude | 把 `layer-c-tang` 快进合并到 main，新建分支 `perf`，记录 D-021、D-022 |
| 2026-12-06 13:04–13:13 | Claude | 研究 fft_VecAijPj：变换区域取外接矩形（x 向两侧各扩一列），尺寸由 opt_fft_size 决定，系数频谱按平面和尺寸缓存。研究 eldiv0：二维用拟合公式，三维对压入量二分，又有几处默认单精度（facpen、reltol 和两个指数）。基线脚本增加 calculate 的墙钟计时和初始法向接触数。测得计时基线（单线程，圆形接触）：Fortran 平移端到端在 24、48、96、192 网格上为 5.3 ms、15.7 ms、74.5 ms、435 ms，稳态滚动为 11.1 ms、119 ms、2.03 s、57.8 s；Rust 直接求和在 96×96 上法向 0.80 s、平移 2.23 s，稳态滚动 1.90 s，与 Fortran 持平。生成 eldiv0 对照数据（38 行） |
| 2026-12-06 13:13–13:14 | Claude → 用户线程 | 提交规格 `specs/fft_convolution.md`，投递任务 C8。验收测试在 contact_Assist 起草 |
