# 验证档案：module 1 的求解、总力与轮对高度迭代（module 1 第 3 步，任务 C12）

- **对象**：
  - `normal::solve_normal_subpatches`：IPLAN = 4 的加权相互作用；
  - `tangential::solve_steady_rolling_from`：稳态滚动的初值；
  - `wheelrail::solve_at_position`（N = 0）与 `wheelrail::solve_vertical_force`（N = 1），包括每个接触斑的问题组装、力与库约定的各项输出、空接触斑删除、迭代间热启动、幂律估计与 Brent 变体；
  - `wheelrail::planform_labels`。

  由 Codex 在用户线程中实现（C12），Claude 审阅。
- **规格**：[specs/wr_module1_solve.md](../specs/wr_module1_solve.md) v1.1
- **验收**：`tests/wr_module1_acceptance.rs`，T-M1 至 T-M5；T-M6 为全部既有测试
- **数据**：
  - 仓库内：`tests/data/wr_solve/{mbench,sweep,sep}/`（7 个状态）、`tests/data/wr_official/`（官方算例的打印值）；
  - 完整数据：contact_Assist 的 `runs/wr_solve_full/{mbench,sweep,sep}/`，共 166 个状态；
  - 生成：`tools/fortran_ref/gen_wr_solve_golden.py`、`subset_wr_solve_golden.py`、`parse_ref_out.py`。
- **状态**：2026-12-07 全部通过，本地分支 `module1`。

## 1 参照数据本身【运行】

- 每个状态在独立进程中让库运行两次，都是 eps = 1e-5、I = 0，设置同 test_mbench.f90：
  - N = 1，Fz = 10 kN；
  - N = 0，z 取 N = 1 收敛的值。
- N = 1 时设 x_force = 3。库在每加一个迭代点后打印整张迭代表（8 位有效数字），并说明这一点的 z 来自幂律还是 Brent 的哪个分支。flow = 4 时还打印每次求解的初始、最终单元数与迭代次数。
- 开 x_force 只增加打印：L01、R11 的最终 z 与 24 项总力与不开时逐位相同。
- **本机库与官方参考一致**：库在 42 个官方工况上的结果与 CONTACT 自带的 `mbench_a22_{left,right}.ref_out` 比较：
  - 所有打印量与库值之差都不超过末位半个单位，最紧的是 L01 的 FS：253.64994 印为 253.6；
  - 184 行 "k, NR" 中 z_ws、Fz 逐字相同；
  - 只有 L13、L17、R13、R17 末次迭代的 dFz/dz 在第 4 位不同，原因是收敛后 Δz 极小，差商放大了舍入差。

  官方 .inp 的每个工况都是 I = 0：第 2 行起的控制字 `0100321` 变的是 G = 1，不是 I。所以官方结果等同于逐工况独立计算。
- 库的左右镜像状态的结果逐位对称：z 与 24 项总力的绝对值，N = 0、N = 1 皆然。

## 2 证据【运行】

完整数据：mbench 42 个状态，sweep 82 个，sep 42 个；共 169 个真实接触斑、315,786 个单元、737 个迭代点。

| 项目 | 结果 |
|---|---|
| T-M1 N = 0 | 接触斑数、网格、eldiv、面积全部相同，每次求解的十项计数全部相同。pn/px/py 最大 1.55e-10·pmax（L02），sx/sy 4.5e-11，fn 1.27e-10、tx 1.8e-11、ty 3.3e-11（以 fn 为尺度），24 项力 1.5e-7 N、力矩 9e-6 N·mm，压力中心 2.8e-12 mm |
| T-M2 IPLAN = 4 | R11 的 pn/px/py 2.6e-11·pmax；R5.0、L-5.0 为 1.8e-13 |
| T-M3 N = 1 | 737 个迭代点的个数、来源（起点 166、幂律 272、Brent 299）、Brent 分支（逆二次插值 13、带斜率的割线 59、b/c 割线 129、线性插值 23、外推 75）、is_complete 和接触斑数全部相同；583 次求解的十项计数全部相同（检验热启动）；630 个幂律项的种类、编号相同，数值在打印精度内。最终 z 最大差 7.4e-13 mm（R14），最终各量与 T-M1 同一量级 |
| T-M4 官方算例 | 42 个工况的 184 行迭代、最终的 z、六项总力、参考点、运动学、力与力矩、弹性能、摩擦功率、摩擦比、压入量、最大压力，全部在打印精度内（最大 0.9987 个半单位，即 L01 的 FS）；NPOT、NCON、NADH、NSLIP 相同 |
| T-M5 左右镜像 | 33 对（含 y = 0）z 与 24 项总力的绝对值逐位相同 |
| T-M6 回归 | 全部 154 项通过，1 项计时测试按约定忽略；fmt、clippy（-D warnings）、doc 无警告 |

**独立检查**：
- 验收测试由 Claude 按规格独立编写，没有参考 Codex 的对照脚本。两者在完整数据上给出的最大差一致。
- 代码审阅逐条对照了 Fortran：
  - 子斑加权的矩阵向量积：按子斑分别卷积，跨子斑乘 facsep，按顺序累加；
  - 热启动：接触斑按重叠对应并只接编号最小的旧斑，40% 的 npot 规则，按首单元中心之差的整数下标平移，左轮行序换算，滑动单元缩放到 μ·pn；
  - NormCG 中被移出接触集的单元再进入时记为粘着；
  - 迭代表：插入次序、b/a/c 的选取、严格异号的括区、跳变；
  - brent_set_xnew：插值公式的运算顺序与五个拒绝条件；
  - 幂律：Hertz 估计 C、Newton 多走一步的返回值、use_pow 与 was_complete、小步长保护；
  - 力：fxrel 的往返、力矩小值置零、压力中心的 1e-10 分母、四个坐标系的变换与镜像。
- 库数据中自旋中心（xcp_pot、ycp_pot）全部恰为 0，与 Rust 取 mref 本身一致。

## 3 误差来源

- 唯一的来源是几何输入，即 C10、C11 的 h 与 pen：它们与库相差约 1e-13 mm，来自轮对旋转矩阵中三角函数的差异（见 wr_contact_search.md 第 2 节）。
- Codex 的回放（`orchestration/C12/replay.json`）在 L02、R21、S6.50b 上只把 h 与 pen 换成库的值，压力差依次从 1.55e-10、3.9e-11、1.46e-10 降到 1.2e-13、9.2e-14、3.1e-15（以 pmax 为尺度），NormCG 迭代次数不变。
- 求解器、热启动与力的合成本身只贡献 1e-13 量级的差。
- z 迭代对这些差不敏感：迭代点的来源与分支全部相同，最终 z 差在 1e-12 mm 以下。

## 4 第 3 步小结与 module 1 的现状

module 1 按 SIMPACK_COUPLING.md 8.4 节分三步移植，到此全部完成：

1. 现有求解器在真实接触斑上与 Fortran 一致（第 1 步，wr_patch_replay.md）；
2. 型面、放置与 h、接触搜索（第 2 步，C9–C11）；
3. 求解、总力与 z 迭代（本步，C12）。

Rust 现在可以只从 SIMPACK 型面文件、轨道与轮对参数、轮对状态（位置、姿态、速度）出发：
- 给定轮对高度，或给定竖向力并迭代轮对高度；
- 求出每个接触斑的接触压力、切向力、滑移，以及作用在钢轨上的总力与总力矩；
- 结果与 Fortran 库一致到 1e-10 量级，并在 42 个官方算例上与官方参考输出一致到打印精度。

尚未移植、本步也不需要的部分：
- 工况之间的续算（I ≥ 1）；
- F = 1、2、3（给定纵向或横向力）与钢轨柔性；
- 次表面应力、mat 文件；
- 共形接触、可变型面、滚轮。
EOF