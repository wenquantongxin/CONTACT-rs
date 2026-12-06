# 台账：潜在缺陷、机会、分歧

条目类别：

- latent_bug：潜在缺陷
- safety：安全或稳健性
- accuracy：精度
- hygiene：代码卫生
- limits：适用范围
- divergence：Rust 与 Fortran 的分歧

证据标注沿用 [PROTOCOL](PROTOCOL.md) 中的四类。行号未注明文件的，均指 `CONTACT/src/m_hertz.f90`。

| 编号 | 类别 | 内容 | 证据 | Rust 处理 |
|---|---|---|---|---|
| L-001 | safety | `bisec` 发生越界时调用 `abort_run`，而 `abort_run` 就是 `stop`（`m_licensing.f90:141-148`）。在库模式下，这会终止宿主进程 | 【源码】:412-416 | 返回 `Err(BracketLost)` |
| L-002 | latent_bug | `ellip_bd` 的 SAVE 缓存没有声明为 threadprivate，宿主多线程调用库时可能发生数据竞争 | 【源码】:528、573、584；`m_global_data.f90:70`<br>【推断】未复现 | 写成纯函数，不加缓存 |
| L-003 | hygiene | `hzsol` 的 epshz 写成默认实型字面量 1e-9，实际值为 9.99999971718e-10 | 【源码】:43<br>【运行】ctypes 读出的值 | 提供常量 `EPSHZ_HZSOL`。对二分次数没有影响：两种值下都是 30 次 |
| L-004 | latent_bug | `elliptic_to_curv` 迭代到 100 次上限时不报警 | 【源码】:145、166、186 | `AspectSolve.converged` 字段报告是否收敛 |
| L-005 | safety | -1 分支在曲率小于 tiny 时只打印 ERROR，然后继续计算 | 【源码】:300-304 | 返回 `Err(CurvatureTooSmall)` |
| L-006 | hygiene | -3 分支在 N=0 时把 pen 静默钳到 penmin = 1e-9 mm。这是一个带单位的隐藏常数 | 【源码】:289、364 | 钳位行为保留，在 trace 中标记 |
| L-007 | limits | 二分按 k 的绝对宽度结束，极扁椭圆的精度因此受限；k 最大取到 1−2⁻ⁿ，长短轴比存在上限：n=30 时约 23170，n=20 时约 724，n=17 时约 256 | 【计算】mpmath | 见核档案 |
| L-008 | hygiene | `eli` 中 `if (.true.)` 的 else 分支（旧 Hastings 近似）是死代码 | 【源码】:474-498 | 不移植 |
| L-009 | hygiene | 库入口 `cntc_setHertzContact` 对输入做钳位（a1、b1 ≥ 1e-12，aa、bb ≥ 1e-6），.inp 入口没有 | 【源码】`contact_addon.f90:1980-2101` | 本阶段不涉及 |
| L-010 | accuracy | 精确圆形工况（A1=B1）下，aa 与 bb 各偏离 cp 1 ulp，并不逐位相等。原因是二分的末点 x≈8.4e-9，使 1−x² 舍入为 1−2⁻⁵³，于是 g = sqrtg = 1−2⁻⁵³。此条推翻了此前"圆形工况 aa=bb 逐位相等"的推断 | 【运行】ctypes：A1=B1=1/920，Fn=10 kN，aa=3.1173046428637283，bb=3.117304642863729，cp=3.1173046428637288 | 验收容差按此设定 |
| L-011 | accuracy | -3 分支先算 k=√(1−g²)，`eli` 内部再算 mc=1−k²。极扁椭圆下 mc 有约 ε/g² 的相对误差 | 【源码】:354、469<br>【推断】误差量级 | 兼容模式下照样复现 |
| L-012 | hygiene | 上游 ref_out 只有 4 位有效数字；上游回归测试靠 tkdiff 目视比对 | 【源码】`testbank/run_tests.pl:104-113` | 自建结构化比对 |
| L-013 | safety | 两个曲率都为负时，Fortran 执行 stop（y=b1/a1>1 导致越界），而不是得到 NaN；只有两者相等时才是 NaN。此条修正了 L-005 对应规格中的推断 | 【运行】invalid_cases I3：`ELR,Y,ELL: 0.000 2.000 1.000` | `Err(CurvatureTooSmall)` |
| L-014 | safety | 库模式下 a1=0 时看不到 ERROR 信息（write_log 没有输出到 stdout），结果是饱和的极扁椭圆：aa=2823.4，bb=0.1219，长短轴比 23170，错误完全静默 | 【运行】invalid_cases I1 | `Err(CurvatureTooSmall)` |
| L-015 | latent_bug | epshz≥1 时 bisec 的循环不执行，x 未初始化。本次实测 x 恰好取到 0，于是 a1≠b1 的输入被当成圆形来计算（aa=bb=cp），结果静默出错，属于未定义行为 | 【运行】invalid_cases I11 | `Err(InvalidTolerance)` |
| L-016 | accuracy | Fortran 的 ellip_bd 在 mc∈[1.11e-32, 1.11e-16) 使用渐近分支，取 B=1，在 mc≈1.11e-16 处偏离真值 9 ulp | 【运行】elliptic_bd.csv，mc_edge_1.11e-16_lo | Carlson 实现不受影响 |
| L-017 | accuracy | 近圆工况下，(aa/bb−1)/δ 在 δ≥1e-10 时等于 2/3；δ=1e-12 时为 0.6679，δ=1e-14 时为 0.6883。原因是二分在 k 上的绝对容差限制了偏离量 aa/bb−1 的相对精度，而 aa/bb 本身是准确的 | 【运行】cases.csv H5 | 容差加在 aa/bb 上 |
