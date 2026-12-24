# 验证档案：论文算例 2 的 CONTACT 一侧——Hertz 模式、按接触斑给定法向力、磨耗输出

**结论**：Hertz 模式与按接触斑给定法向力的离散结果与库全部相同，pn、px、py 的差在 module 3 上不超过 9.1e-13·pmax，在 module 1 上不超过 1.7e-10·pmax；42 个官方工况的摩擦功率全部复现到打印精度。

- **对象**：
  - `module3::solve_patch`：单接触斑的 module 3 求解。潜在接触区为显式网格（IPOTCN = 3、IBASE = 9）或 Hertz 椭圆（IPOTCN = −1、−2、−3），给定法向力或压入量，稳态滚动；
  - `wheelrail::solve_at_position_with_patch_forces`：在 module 1 的几何上按接触斑给定法向力；
  - 两个模块的新输出：wx、wy、ptmax、磨耗数、沿横向的两种磨耗密度，以及 `PatchSolution::approach`；
  - `normal::estimate_initial_contact` 给定力分支的运算次序。

  module 1 的接触斑求解与 module 3 共用同一路径（`module3::solve_grid`）。
- **规格**：[specs/paper_case2_contact.md](../specs/paper_case2_contact.md)
- **验收**：`tests/paper_case2_acceptance.rs`，含 T-Z（T-Z1、T-Z2）、T-F1、T-F2、T-O1–T-O4；T-R 为全部既有测试，另重跑 module 1 求解（wr_module1_solve）的完整回归。材料常数的组合见 `tests/material_acceptance.rs`（T-C1–T-C4，规格附录第 4 条）
- **数据**：
  - 仓库内：
    - `tests/data/hertz_patch/`：12 个算例，只含接触单元；
    - `tests/data/patch_force/{mbench,sep}/`；
    - `tests/data/wr_solve/`：已加 wx、wy、ptmax；
    - `tests/data/wr_official/`；
    - `tests/data/material/combin_mater.csv`：库组合的 1503 组材料常数。
  - 完整数据，在 `$CONTACT_WORK/runs/` 下：
    - `hertz_patch_full/`：50 个算例，含全部单元与 h；
    - `patch_force_full/{mbench,sweep,sep}/`：332 次；
    - `wr_solve_full/`。
  - 生成：`tools/fortran_ref/` 的 `gen_hertz_patch_golden.py`、`gen_patch_force_golden.py`、`gen_wr_solve_golden.py`、`gen_combin_mater_golden.py`。库的调用封装在 `cntc_module3.py`、`cntc_module1.py`。

## 1 参照数据本身【运行】

- **Hertz 模式**：50 个算例。
  - 42 个取 A-2.2 接触斑的蠕滑率与速度，再按循环表配 IPOTCN、法向条件、网格与 scale；
  - 另有大自旋、全滑动、χ = π、小椭圆、长椭圆、宽椭圆各 1 个；
  - 还有两个上游样例：examples/fastsim.inp 第 1 例、src/test_caddon.f90 的 RE 1，各用自己的 maxgs、maxin、eps。两者与上游参考一致：
    - fastsim：压入量 0.09266 mm，接触单元 1276 个，ItCG 7 次；
    - caddon：法向力 42083.1 N，最大压力 675.4，最大剪应力 202.1。
- **按接触斑给定法向力**：
  - 库的 module 3 在库的 module 1 接触斑数据（N = 0）上给定法向力，取原法向力的 0.8 与 1.25 倍；
  - 合并斑（R11、R5.0、L-5.0）跳过，因为库接口不提供子斑数据（L-037）。T-F2 改查这三个斑的自洽性。
- **磨耗量的定义**：用库的场量算出 Σ s_j·dy，换算成摩擦功率，与 42 个官方工况的 FRIC.POWER 一致到末位半个单位。所以滑移功密度与 CONTACT 自己的摩擦功率是同一个量。

## 2 证据【运行】

在完整数据上，release 构建，验收测试用时 15 s。

| 项目 | 结果 |
|---|---|
| T-Z1 Hertz 网格 | 50 个算例的 mx、my 全部相同；xc1、yc1、dx、dy 最大相对差 4.1e-16；a1、b1、aa、bb、rho、cp、scale、aob 6.3e-16；h 7.4e-16·max h |
| T-Z2 Hertz 解 | eldiv 与十项计数全部相同；pn/px/py 3.1e-13·pmax，sx/sy 1.8e-13；给定力时 pen 2.4e-15，给定压入量时 fn 1.3e-15；tx、ty、mz 以 fn 为尺度 ≤ 7.3e-16；pmax 8.2e-15，ptmax 1.9e-14；面积见第 3 节 |
| T-F1 显式网格给定力 | 332 次的离散结果全部相同；pn/px/py 9.1e-13·pmax，sx/sy 6.7e-13，pen 2.0e-15，pmax、ptmax 9.5e-14；wx、wy 与面积逐位相同 |
| T-F2 module 1 按斑给力 | 332 个接触斑解的接触斑数、网格、eldiv 与计数全部相同；pn/px/py 1.7e-10·pmax（L02 ×0.8），approach 4.9e-12，接触力 2.9e-13·fn，pmax、ptmax 6.3e-11。合并斑自洽：approach 6.3e-8·pen，pn 1.7e-5·pmax，后者与 eps = 1e-5 同一量级 |
| T-O1 wx、wy | module 3 ≤ 1.0e-17；module 1 ≤ 5.5e-15 |
| T-O2 ptmax | module 1 的 N = 0、N = 1 为 7.8e-11，其余见上 |
| T-O3 磨耗 | 以整斑绝对功为尺度：T-Z 4.3e-15，T-F1 1.8e-14，T-F2 1.0e-11，module 1 1.3e-10；Σ c_j·dy = W 与 Σ s_j·dy = −P·1000/V 两个恒等式 ≤ 3.7e-15 |
| T-O4 官方算例 | 42 个工况的摩擦功率全部在末位半个单位内，最大 0.95 个半单位（L19） |
| T-R 回归 | 全部既有测试通过。module 1 求解（wr_module1_solve）的完整回归（166 个状态、737 个迭代点）与其验收实测值逐项相同，例如 pn/px/py 1.538e-10（L02）、最终 z 7.385e-13 mm（R14） |

**独立检查**：
- 验收测试按规格独立编写；实现时另有一份对照脚本。两者在完整数据上的最大差一致。
- 口径不同之处换算后也一致：T-O4 的分母，对照脚本取整个末位单位（最大 0.475），验收测试取半个单位（最大 0.95）。
- 代码审阅逐条对照了 Fortran：
  - **eldiv0 给定力分支**：反汇编生产库核实了 C − ν·C、循环外的 1/fac，以及 fnmid 的乘法次序（L-045；规格附录第 3 条）；
  - **Hertz 网格与 h**：potcon_hertz 的运算次序（不改写成对称形式）；h 按 fl(fl(a1·fl(x·x)) + fl(b1·fl(y·y)))；
  - **Hertz 初值**：pnmax 的括号次序，单精度的 1e-20 判据；
  - **IPOTCN = −2**：aob 保留输入值（m_hertz.f90:76-82）；
  - **combin_mater**：组合常数按二进制的运算次序，即乘以倒数 1/G（m_hierarch_data.f90:1601-1602；L-051）；
  - **输出**：
    - fxrel 往返、Mz 置零、压力中心的 1e-10 分母，同 wr_module1_solve；
    - frpow = dxdy·Σ(p·s)/(1e3·dt)，dt = dq/veloc（m_soutpt.f90:529）；
    - 面积 = f32(单元数)·dx·dy（contact_addon.f90:5517-5519）；
  - **wx、wy**：取 hs1/dq，含 dq/6 的偏移与自旋中心；与 SteadyGS 的右端项共用同一个 `RollingRhs`，两处不会分叉；
  - **eldiv0 二维分支的半径**：IBASE = 9 时 rm = 1 mm（m_sdis.f90:868-876）；
  - **左轮**：
    - N = 0、N = 1 维持 wr_module1_solve 的内部右侧视图与输出镜像；
    - 按斑给力在输出坐标中冷启动求解，局部力与力矩按符号换回 wr_module1_solve 所用的坐标系。
- **材料常数的组合**（L-051）：库实测表明，二进制把 ν/G 改成了乘以倒数 1/G。module 3 与 module 1 共用 `module3::combined_material`，按这一运算次序组合 G、ν（规格附录第 4 条）：
  - 1503 组参照数据的 ga、nu 与库逐位相同（T-C1）；
  - 以 ν = 0.282 及其组合值 0.28200000000000003 求解时，module 1（L01、R11，N = 0 与 N = 1）与 module 3（Hertz 模式、显式网格）的全部输出逐位相同（T-C2、T-C3）；
  - 论文算例的 29 份输出 CSV 修正前后逐字相同（T-C4）。

## 3 误差来源

- **module 3**（T-Z、T-F1）：
  - 输入与库逐位相同，只有 Hertz 半轴差几个 ulp；
  - 求解器贡献 1e-13 量级的差。
- **module 1**（T-F2、T-O1–T-O3 的 module 1 部分）：同 module 1 求解，来源是几何输入，h 约差 1e-13 mm（wr_module1_solve 规格附录第 2 条）。
- **面积**：
  - Rust 的 hertz3d 按设计原则用独立的 Carlson 椭圆积分，半轴与库差几个 ulp，dx 因而差 1 ulp。150 项面积中有 17 项差 1–5 ulp，相对差最大 6.6e-16。
  - 改用库的半轴重建网格后，50 个算例的网格与面积全部逐位相同。
- **磨耗密度**：边缘行的功只占全斑的 1e-5 左右，按行各自归一会放大上述几何差。例如 R07 ×1.25 的横向第 7 行：滑移功密度差 1.6e-11 N/mm，换用库的几何后为 3.3e-16 N/mm。所以判据以整斑绝对功为尺度。

## 4 论文算例 2 的现状

CONTACT-rs 现在能给出论文算例 2 中 CONTACT 一侧的三种计算：
1. **非 Hertz，给定每侧竖向力**：module 1，N = 1（wr_module1_solve）；
2. **非 Hertz，按接触斑给定法向力**：module 1 的几何加 module 3 的求解（本档案）；
3. **Hertz 模式**：由半轴、法向力与蠕滑率求解（本档案）。

三种计算都输出 τ_max、磨耗数与沿横向的磨耗密度。

在 SIMPACK 导出的 22 个状态上做这三种计算（SIMPACK_COUPLING.md 8.6 节）时，用到两条约定：
- **蠕滑率的符号约定**：RE 79 导出的蠕滑率与 SIMPACK 传给 CONTACT 的蠕滑率各用哪种约定（L-052）；
- **材料常数的组合**（L-051）：两条路径按二进制的运算次序组合 G、ν；论文所用的 G = 82031.25、ν = 0.28 组合后不变。

Hertz 模式的 scale 取得足够大时，接触区不触及网格边界；触及尾缘时改用 ConvexGS（L-050），`SolverCounts::edge_contacts` 给出边界上的接触单元数。复现结果见 SIMPACK_COUPLING.md 8.7 节。
