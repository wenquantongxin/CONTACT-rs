# 台账：潜在缺陷、机会、分歧

条目类别：

- latent_bug：潜在缺陷
- safety：安全或稳健性
- accuracy：精度
- hygiene：代码卫生
- limits：适用范围
- divergence：Rust 与 Fortran 的分歧
- defect：已确认的缺陷，Fortran 在此读到未定义的值或除以零
- gap：库接口没有提供、需在 Rust 侧补齐的数据或功能

证据标注见 [README](README.md#证据标注)。行号未注明文件的，均指 `CONTACT/src/m_hertz.f90`。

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
| L-009 | hygiene | 库入口 `cntc_setHertzContact` 对输入做钳位（a1、b1 ≥ 1e-12，aa、bb ≥ 1e-6），.inp 入口没有 | 【源码】`contact_addon.f90:1980-2101` | Hertz 三维核（hertz3d）不做钳位；module 3 的 Hertz 入口按库入口的下限处理（specs/paper_case2_contact.md 附录第 3 条） |
| L-010 | accuracy | 精确圆形工况（A1=B1）下，aa 与 bb 各偏离 cp 1 ulp，并不逐位相等。原因是二分的末点 x≈8.4e-9，使 1−x² 舍入为 1−2⁻⁵³，于是 g = sqrtg = 1−2⁻⁵³。此条推翻了此前"圆形工况 aa=bb 逐位相等"的推断 | 【运行】ctypes：A1=B1=1/920，Fn=10 kN，aa=3.1173046428637283，bb=3.117304642863729，cp=3.1173046428637288 | 验收容差按此设定 |
| L-011 | accuracy | -3 分支先算 k=√(1−g²)，`eli` 内部再算 mc=1−k²。极扁椭圆下 mc 有约 ε/g² 的相对误差 | 【源码】:354、469<br>【推断】误差量级 | 兼容模式下照样复现 |
| L-012 | hygiene | 上游 ref_out 只有 4 位有效数字；上游回归测试靠 tkdiff 目视比对 | 【源码】`testbank/run_tests.pl:104-113` | 自建结构化比对 |
| L-013 | safety | 两个曲率都为负时，Fortran 执行 stop（y=b1/a1>1 导致越界），而不是得到 NaN；只有两者相等时才是 NaN。此条修正了 L-005 对应规格中的推断 | 【运行】invalid_cases I3：`ELR,Y,ELL: 0.000 2.000 1.000` | `Err(CurvatureTooSmall)` |
| L-014 | safety | 库模式下 a1=0 时看不到 ERROR 信息（write_log 没有输出到 stdout），结果是饱和的极扁椭圆：aa=2823.4，bb=0.1219，长短轴比 23170，错误完全静默 | 【运行】invalid_cases I1 | `Err(CurvatureTooSmall)` |
| L-015 | latent_bug | epshz≥1 时 bisec 的循环不执行，x 未初始化。本次实测 x 恰好取到 0，于是 a1≠b1 的输入被当成圆形来计算（aa=bb=cp），结果静默出错，属于未定义行为 | 【运行】invalid_cases I11 | `Err(InvalidTolerance)` |
| L-016 | accuracy | Fortran 的 ellip_bd 在 mc∈[1.11e-32, 1.11e-16) 使用渐近分支，取 B=1，在 mc≈1.11e-16 处偏离真值 9 ulp | 【运行】elliptic_bd.csv，mc_edge_1.11e-16_lo | Carlson 实现不受影响 |
| L-017 | accuracy | 近圆工况下，(aa/bb−1)/δ 在 δ≥1e-10 时等于 2/3；δ=1e-12 时为 0.6679，δ=1e-14 时为 0.6883。原因是二分在 k 上的绝对容差限制了偏离量 aa/bb−1 的相对精度，而 aa/bb 本身是准确的 | 【运行】cases.csv H5 | 容差加在 aa/bb 上 |
| L-018 | divergence | 二进制与源码不一致：ifx -O3（fast=1）把 `(ell_e-ell_b)/ell_b` 化简成 mc·D/B。按源码写的 Rust 在极扁半轴工况与 Fortran 的差距达到：aa/bb=1e4 时 a1 相差 580 万 ulp（约 1.3e-9）；aa/bb=10 时相差 28 ulp | 【运行】反汇编；在 17 个点上核实；验收 H6_semi_* | 以二进制为准，改为 mc·D/B |
| L-019 | latent_bug | epshz 小于根附近的浮点间距时，中点舍入回端点，`bisec` 的循环永远不会结束 | 【源码】:408-437<br>【推断】没有实际运行（会挂起） | 有意偏离：提前结束 |
| L-020 | latent_bug | `elliptic_to_curv` 在 aob=0.1（A4）和 aob=10、N=0（A5）时跑满 101 次仍未收敛，静默返回，相对误差 5.3e-8，超过容差 1e-8。原因：外层容差 10·epshz≈1e-8 低于内层 hzcalc3d 的 aa/bb 精度。g≈0.1 时二分误差约 1e-7，所以外层永远达不到 | 【运行】aspect_cases.csv（Fortran hzcalc3d 加外层复刻） | Rust 如实报告 `converged=false`；验收按 Fortran 的收敛状态比较 |
| L-021 | accuracy | `elascf_pcwcns` 的 tolx 置零规则（m_visc.f90:551-569）：当 y+r（或 x+r）小于 tolx=1e-10·dx 时，把 x·ln(…) 项置零。若 x 恰好为 0，置零就是正确的极限；但 y+r≈x²/(2\|y\|)，所以只要 \|x\| 小到约 √(2\|y\|·tolx)≈1e-5·dx 就会触发，而此时被丢掉的量约为 \|x\|·ln(1/x²)。实测：平移 0.5·dx·(1+1e-6) 时，系数偏离真值 4.6e-6（相对 7e-6）；按上式推算，平移落在半格位置附近约 1e-5·dx 范围内时误差最大约 1e-4 | 【运行】inflcf G5，数值积分对照<br>【计算】量级 | 兼容实现照样复现。改进方案：y<0 时用 y+r = x²/(r−y) 稳定计算，不再置零 |
| L-022 | latent_bug | 观测点恰好落在单元角点（xshift=0.5·dx 且 yshift=0.5·dy）且 \|K\|≥1e-6 时，r=0 导致 y·ln r = 0·(−∞) = NaN。角点周围 4 个单元的 4 个耦合分量全部为 NaN，而真值有限（y·ln\|y\| 的极限是 0） | 【运行】inflcf G6：16 个 NaN 条目 | 兼容实现照样复现 NaN。改进时取极限值 0 |
| L-023 | accuracy | \|K\|<1e-6 时耦合项被直接丢弃（m_visc.f90:507），这是性能上的捷径。实测：K=5e-7 时被丢掉的耦合系数最大为 1.6e-7 | 【运行】inflcf G8 | 兼容实现照样复现 |
| L-024 | latent_bug | NormCG 在力控制下的重新缩放（m_solvpn.f90:337-343）：移出负压单元后，若剩余力 \|fk\| < 1e-3·Fn，则把接触单元压力全部设为 1，再按 `fk = gf3_sum(...)` 缩放。这里漏乘了 dxdy，缩放后的总力变成 dxdy·Fn，而初始化分支（:153）是正确的。之后的均值投影会保持 Σp 不变，所以除非后面又发生有效集变化并按正确公式重新缩放，否则总力一直是错的 | 【源码】<br>【推断】能否触发未实测；只在力几乎全部移出时发生 | 兼容实现照样复现；改进时修正 |
| L-025 | safety | NormCG 达到 MaxCG 且判定为发散时调用 abort_run，即 `stop`；达到 MaxCG 但未发散时静默返回，不报告未收敛 | 【源码】:449-455 | 发散时返回 `Err(Diverged)`；未收敛由 `converged` 字段报告 |
| L-026 | hygiene | NormCG 中两个带单位的绝对常数：1e-5（接触集为空时，从 h ≤ hsmin+1e-5 中选单元，单位 mm）；1e-10（htrsh 的下限） | 【源码】:304、:123 | 照样复现 |
| L-027 | accuracy | 【已解决：Rust 默认开启 FFT 预条件器（specs/fft_precond.md）后，残差达到 1e-12 量级】不用预条件器时（即 Fortran 不带 MKL 的路径，也是 Rust 关闭预条件器时的路径），NormCG 的残差停在约 1e-8（相对 pen）的水平。例如 24×24 网格、力控制：eps=1e-8 时 26 次迭代；eps=1e-10 时 611 次；eps≤1e-12 时跑满 999 次仍不收敛，接触区残差 2e-10。带 FFT 预条件器时 13 次就收敛到 8e-16 | 【运行】drv_normcg 的 iprec=0/1，残差用 Fortran 自己的影响系数独立核算 | 不带预条件器的 NormCG 按 eps=1e-8 验收；FFT 预条件器自行实现，不引入外部依赖（specs/fft_precond.md） |
| L-028 | latent_bug | NormCG 力控制下的初始选集（m_solvpn.f90:117-127）：若 h 有很大的公共偏置，例如全部为 1e8，则 hsmin + 0.1·max(range, 1e-10) 在双精度下舍入回 hsmin，严格小于的判据一个单元也选不出来。第一轮迭代的两个 RMS 都是 0，于是跳过有效集检查，结果是正的 Fn 输入却得到零压力，并且静默返回。它与 L-024 是不同的触发点 | 【运行】用 Rust 和 Fortran 两边复现 | 兼容实现照样复现；改进时可改为相对阈值 |
| L-029 | hygiene | m_solvpn.f90:163、345 中的 `1e-3` 是默认单精度字面量，实际值为 0.0010000000474974513 | 【运行】用 ifx 单独编译确认 | 兼容实现照样复现（`1e-3_f32 as f64`） |
| L-030 | latent_bug | 上游 Python 接口 `python_intfc` 有两处缺陷：(a) `cntc_getfielddata` 对 magic-number 字典用属性访问（`CNTC.fld_crefy`），一调用就抛 AttributeError；(b) `cntc_setundeformeddistc` 用 `len(prmudf)` 计算 nparam，传入文档允许的 (my,mx) 二维数组时只得到行数。库会拒绝这次调用并沿用默认的 h=x²+y²，Python 端不报错，后续计算静默出错 | 【运行】库日志："method IBASE=9 needs 16 parameters"；读回 fld_h 后发现它就是 x²+y² | 基线脚本 `tools/fortran_ref/cntc_module3.py` 直接调用 C 函数，并传入一维数组绕过；兼容 Rust 实现不涉及 |
| L-031 | hygiene | TangCG 中有三处默认单精度：m_solvpt.f90:1452 的 `facnel = sqrt(real(npot)/real(ncon))`（`real()` 未指定 kind，除法和开方都在单精度下进行）；:1719 的 `trsinn = 0.01 * ptang`，字面量实际为 0.009999999776482582；:1420 自身项检查中的 `1e-8`。CnvxGS、SteadyGS 的 facnel（:2063、:2442）写法相同；SteadyGS 判定 info 时的 `0.997`（:2734）也是单精度字面量（移植稳态滚动时发现）。facnel 同时乘在 dif 和 ptang 上，两者之比不受影响，但会改变输出的 err，并在 ptang < 1e-6 的分支中改变停止判据 | 【源码】与 L-029 同类 | 兼容实现照样复现（`as f32` 运算后转回 f64），见 specs/tangential_shift.md 3.1 节 |
| L-032 | hygiene | 输出层（m_soutpt.f90:452-473）：fx、fy 经 fxrel·(μFn + 1e-20) 往返计算，比 dxdy·Σpx 至多差 2 ulp；\|Mz\| < 0.5·eps·μFn 时输出 0 | 【源码】 | Rust 直接返回求和值，不复现这两点；验收按 specs/tangential_shift.md 第 6 节处理 |
| L-033 | safety | 切向求解以 g = μ·pn 为摩擦边界，并在滑移单元除以 g（m_solvpt.f90:1541、1611）。μ = 0，或接触单元的 pn = 0 时出现除零，结果为 NaN 或无穷，Fortran 不检查 | 【源码】 | Rust 返回 InvalidFriction、InvalidPressure（有意偏离）。正常的法向解不会出现这种情况：14 个基线算例中接触单元的最小 pn 为 1.77 |
| L-034 | divergence | 【已解决：移植 eldiv0 为 `normal::estimate_initial_contact`（specs/fft_convolution.md）后，以其掩码为初值的端到端与库相差 ≤ 1.5e-13，截断算例也逐单元一致】库的 I=0 路径在 NormCG 之前调用 eldiv0（m_scontc.f90:158-164，m_sdis.f90:713-721），以它估计的接触集作初值；本例开始时有 432 个接触单元。`solve_normal(initial: None)` 用 NormCG 自己的空集初始化（m_solvpn.f90:135-154）。两者在收敛后一致到 eps 的量级：三维网格上 eps=1e-12 时切向面力差 ≤ 2e-11·qmax；Carter 条带（my=1）上两种起点的法向压力相差 1.0e-10 至 1.3e-10·pmax，切向差等于 μ 乘以法向差（specs/steady_rolling.md）。截断时则不同：maxgs=4 时第 4 步分别有 384 和 400 个接触单元，切向状态有 36 处不同 | 【运行】用 Module 3、Fortran 直调 normcg 和 Rust 三方复现；把 eldiv0 的掩码作为 InitialState 传入 Rust 后，切向状态、迭代次数和 history 都对上 | 移植 eldiv0；需要逐位复现库的截断行为时，由调用方传入初值 |
| L-035 | divergence | 稳态滚动用 SteadyGS 时，χ 若不在 0 或 π 附近（相差超过 0.01 rad），check_roll_stepsize（m_sdis.f90:160-174）只打印警告，就把 χ 改为 0 继续计算；dq 也被强制改为 dx | 【源码】 | Rust 对 χ 返回 InvalidRollingDirection（有意偏离，避免静默改变问题）；dq 则按 Fortran 取 dx |
| L-036 | hygiene | eldiv0（m_sdis.f90:832）中 `real(kind=8), parameter :: facpen = 0.60, reltol = 0.01` 虽声明为双精度，初值却是单精度字面量，实际值为 0.6000000238418579 和 0.009999999776482582；二维公式中的指数 `**0.1`、`**0.926`（以及灵敏度中的 `**0.08`）同为单精度。facpen 直接决定初始接触掩码的阈值 | 【源码】与 L-029、L-031 同类 | 兼容实现照样复现（specs/fft_convolution.md 3.3 节） |
| L-037 | gap | module 1 把相距较近的子接触斑合并成一个计算接触斑时，设 IPLAN = 4：平面形状之外的单元取 h = 1e30，法向矩阵向量积中跨子接触斑的影响乘以 facsep（m_wr_solvecp.f90:519-585，m_sdis.f90:466-473，m_solvpn.f90:927-996）。子接触斑的矩形 xylim 和系数 facsep 由 module 1 的接触搜索给出，库接口不提供 | Manchester A-2.2 右轮第 11 个状态按普通 module 3 重算：接触单元 348 对 389，Fn 差 4.8%，两档 eps 下相同（dossiers/wr_patch_replay.md 2.3 节） | wr_patch_replay 排除这类接触斑（T-W4 列出）。已解决：wr_module1_solve 实现了 IPLAN = 4，R11 等 3 个合并接触斑与库一致到 2.6e-11·pmax（T-M2） |
| L-038 | divergence | SIMPACK 型面的单位换算在源码中为 ((sclfac·1000)·v)/units.len.f（m_profile.f90:1360-1363），但库的实际结果等于乘以倒数：((sclfac·1000)·v)·(1/units.len.f)。ifx 在 -O3、缺省 fp-model 下把除以 1000 改成了乘以 0.001 | MBench 节点与 (1000·v)·0.001 逐位相同：钢轨 990/990、车轮 798/798；与源码写法只有 830/990、688/798 相同（tools/fortran_ref/cntc_module1.py 的 profile 模式） | 以二进制为准（specs/wr_profile.md 3 节第 1 条） |
| L-039 | defect | `solve_cubic_newton` 的二次退化分支（\|c3\| < tiny_c3）中，若极值落在 [s0, s4] 内，两个起点分支都只设了 sl 和 f_s，没有给 df_ds 赋值（m_spline_def.f90:1013-1033），而 Newton 首步要用它（:1108-1109）。Fortran 在这里读到未定义的值 | 【源码】移植型面模块时发现 | Rust 取所选起点处的多项式导数（specs/wr_profile.md 附录第 4 条，接受的偏离第 2 项）。MBench 与合成数据上与库一致 |
| L-040 | defect | 大角修正中的 `get_average_heading` 在段数少于 2·kmax+3 = 23 时直接返回，没有给平均走向 (ty_avg, tz_avg) 赋值（m_grids_sub.f90:194-200），调用处随即用它计算 cos_tavg（:106-113）。短型面一旦需要大角修正，Fortran 的结果就没有定义 | 【源码】移植型面模块时发现 | Rust 在已有节点上截取同样的 22 点窗口计算走向（specs/wr_profile.md 附录第 4 条，接受的偏离第 3 项）。参照数据的 rail_bigangle 有足够节点，不触发 |
| L-041 | defect | 接触搜索的两处边界缺陷：(1) 三点抛物线拟合 ymin = −b/(2a) 在二次项 a = 0 时除以零（m_wr_locatecp.f90:5163-5170）；(2) 局部极小超过 len_locmin = 1000 个后，nummin 继续增加，下标却不再保存（:5321-5331），之后按 nummin 循环会读到未写入的项 | 【源码】移植接触搜索时发现 | Rust 分别保留采样点、返回 TooManyMinima（specs/wr_contact_search.md 附录第 3 条，接受的偏离）。参照数据都不触发 |
| L-042 | defect | N = 1 的 z 迭代在 k = 1 之后只看第 1 个接触斑判断是否有接触：has_contact = allcps(1) 的 fntrue ≥ 1e-6（m_wr_totforce.f90:1070-1074），注释掉的写法用的是总力 ftrk%z。若最外侧的第 1 个接触斑不承载而其他接触斑承载，迭代会走"no overlap"分支提前结束，返回 ierror = 0，竖向力不等于给定值 | 【源码】；触发条件【推断】，166 个状态都未触发 | 兼容实现照搬，Rust 返回 ZStatus::NoContact |
| L-043 | defect | Brent 迭代表长度固定为 100（m_wr_totforce.f90:891），brent_its_add_iterate 不检查容量（m_wr_brentmeth.f90:276-291）。MAXNR ≥ 100 且不收敛时会写入 itdata(101) | 【源码】 | Rust 返回 TableFull 错误（specs/wr_module1_solve.md 附录第 3 条，接受的偏离） |
| L-044 | defect | .out 文件在 O ≥ 4 时打印的左轮总力矩，镜像的是 My（m_wr_output.f90:450-455）；库接口镜像的是 Mx、Mz（contact_addon.f90:5457-5466）。力矩是赝矢量，y → −y 时应为 (−Mx, My, −Mz)，库接口是对的 | 【源码】 | Rust 按库接口输出；不写 .out，不受影响 |
| L-045 | divergence | eldiv0 给定力分支（三维）在本机生产库中的运算次序与源码不同（m_sdis.f90:895-968）：fac 按 C − ν·C 计算（C = 0.75·√π），循环外先求 1/fac，循环内 fnmid = (penmid·(1/fac))·√(dxdy·ncnmid)。前 k 次 penmid 都偏大时 penmid = penmax/2^k，若此时计数恰为 4^k，fnmid 在精确算术下等于 fnscal，二分的分支由舍入决定。L06 ×1.25 的第 5 次即如此（计数 1024）：源码次序降上界，生产库次序升下界，初始接触数分别为 1024 与 1027（库为 1027） | 【运行】反汇编 contact_addon_linux64.so 的 m_sdis_mp_eldiv0_；逐次记录二分轨迹 | 以二进制为准（specs/paper_case2_contact.md 附录第 3 条），与 L-038 同类 |
| L-046 | latent_bug | Hertz 模式中 check_case（m_scontc.f90:64）先于 hzsol 与 potcon_hertz（:81-87）执行，检查网格步长（:294-319）与影响系数（:324-341）时用的是上一次的 potcon_inp：(a) P ≠ 2 或 I ≠ 0 时查不出网格变化，随后在 init_curr_grid 中经 eldiv_resize 调用 `stop`，宿主进程被终止；(b) C3 = 0 时检查放行，静默沿用旧网格的影响系数 | 【源码】；后果【推断】 | Rust 的 Hertz 模式只支持冷启动（P = 2、I = 0），每次重算影响系数（specs/paper_case2_contact.md） |
| L-047 | safety | 库的 Hertz 入口缺少 m_sinput.f90:183-230 那样的组合检查：(a) −1 至 −3 不重置 ic%bound，之前调用 −4、−5 留下的 B = 2 会使法向问题被静默跳过；(b) −6 不设 B = 4，也不调用 hzsol，h 取自陈旧的 prmudf，缺省为 x² + y²；(c) −4、−5 在 N = 0 时 hzsol 调用 `stop`（m_hertz.f90:51-54）；(d) −3 在 N = 0 且 pen ≤ 0 时把 pen 钳到 1e-9 mm 并写回（钳位本身见 L-006） | 【源码】 | Rust 只支持 −1 至 −3，控制位 B = 0、P = 2、I = 0、M = 0、K = 0；pen ≤ 0 返回错误（有意偏离，specs/paper_case2_contact.md 第 3 节第 1 条） |
| L-048 | safety | Hertz 模式 N = 1 时不检查 Fn ≤ 0：−3 时 ρ = Inf，a1 = b1 = 0，h ≡ 0，初值 ps ≡ 0；NormCG 按 htrsh 把所有单元选入接触（m_solvpn.f90:142-154），随后 fk = 0，ps 乘以 Fn/fk = 0/0 = NaN（:162-171）。−1 时 init_curr_data 中 pnmax = 0/0（m_sdis.f90:651）。Fn < 0 得到负曲率 | 【源码】；后果【推断】，未运行 | Rust 返回 InvalidInput（specs/paper_case2_contact.md 第 3 节第 1 条） |
| L-049 | hygiene | check_case 的笔误：`abs(p0%dy-p1%dy).ge.1d-6*min(p0%dy, p0%dy)`（m_scontc.f90:295，m_sinput.f90:1324 同），应为 min(p0%dy, p1%dy)。p0 为 potcon_cur，即上一次的网格，所以实际判据是 1e-6·旧 dy | 【源码】 | 兼容实现照搬：module 1 的热启动用 1e-6·旧 dy（wheelrail/solve/initial.rs）。影响很小 |
| L-050 | divergence | SteadyGS 的尾缘护带：尾缘列有接触单元时，Fortran 静默改用 ConvexGS（m_stang.f90:177-186，W < 3 时不打印警告），并以正的 ierror 报告边界上的接触单元；Rust 返回 TrailingEdgeContact。Hertz 模式的 scale 接近 1 时几乎必然遇到 | 【源码】 | ConvexGS 不在移植范围内（specs/paper_case2_contact.md 第 3 节第 1 条）；参照数据都留有足够护带。论文的 Hertz 计算须把 scale 取得足够大 |
| L-051 | divergence | module 1（wr_module1_solve）直接使用输入的 G、ν，没有经过 combin_mater；库在 setter 与 contac 中都组合（contact_addon.f90:1465，m_scontc.f90:73），module 1 也经 contac 求解（m_wr_solvecp.f90:808），幂律估计也用组合值（m_wr_totforce.f90:422、554）。二进制把 ν/G 改成乘以倒数 1/G，与 L-038 同类；module 3 入口按源码写法组合，部分 ν 因此与库差 1 ulp。两体相同时 ga 总等于 G；ν 在 [0.2, 0.35] 内约 21% 的取值经组合改变 1 ulp。参照数据的 ν 为 0.28、0.3，组合后不变 | 【源码】；【运行】cntc_getParameters 读回 1503 组（tests/data/material/combin_mater.csv） | 已解决：module 3 与 module 1 共用 `module3::combined_material`，按二进制的运算次序组合（specs/paper_case2_contact.md 附录第 4 条，T-C1–T-C4） |
| L-052 | latent_bug | cntc_setCreepages 不乘 my_scl%body（contact_addon.f90:2520-2530），cntc_getCreepages 却乘（:5283-5293）。SIMPACK 单位制下 body = −1（m_global_data.f90:492），设进去的蠕滑率读回来变号。是有意的约定还是疏漏，尚未核实 | 【源码】；后果【推断】 | RE_083 导出数据（右轮）上已查明【运行】：导出的 νx、νy、φz 等于 CONTACT 库输出约定的蠕滑率取反，Tx、Ty 与 CONTACT 的 Fx、Fy 同号（SIMPACK_COUPLING.md 8.7 节）。在生产库上复现了这种不对称【运行】：同一物理输入改用 SIMPACK 单位后，读回的蠕滑率和输出的力都反号。是否属于疏漏，仍未核实 |
