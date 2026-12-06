# 论文分析：CONTACT 如何接入 SIMPACK（IAVSD 2011）

- **文献**：E.A.H. Vollebregt、C. Weidemann、A. Kienberger，*Use of "CONTACT" in multi-body vehicle dynamics and profile wear simulation: initial results*，IAVSD 2011（曼彻斯特）。<https://kalkersoftware.org/downloads/vollebregt2011b-iavsd2011.pdf>
- **证据标注**：
  - 【论文】论文原文；
  - 【源码】本机 CONTACT 仓库（版本标识 "open(linux64), Revision 2781, 2026-06-02"），只读；
  - 【推断】我的推测，附理由。
- **时间差**：论文描述的是 2011 年的初版接口，源码是 2026 年的版本，中间有约 15 年的演进。两者要分开看。
- **日期**：2026-12-06，Claude 撰写。

## 1 结论摘要

**2011 年论文中的 use**：

- SIMPACK Rail 自己做轮轨接触搜索（等效弹性法）。然后把每个接触斑的数据交给 CONTACT 求解：
  - 几何：等效椭圆的半轴 a、b，或椭圆周围矩形区域内的三维距离；
  - 法向条件：压入量或法向力；
  - 运动学：蠕滑率。
- 这相当于 CONTACT 的 **module 3（单接触斑的基本问题）**，以库的形式（"CONTACT add-on"）调用。
- 当时只在 SIMPACK 的**结果计算步**（论文称"后处理模式"）中调用。CONTACT 的结果用于展示、轮轨疲劳和磨耗分析，不反馈到动力学积分；积分仍用等效弹性法加 Hertz 和 FASTSIM。

**今天的源码**：接口已经演进到 **module 1（轮轨接触）**。
- CONTACT 自己读入型面、轨道与轮对数据，做接触搜索和多接触斑求解。
- 它以"SIMPACK 用户子程序"的形式嵌入，单位、受力物体、输入文件格式都有 SIMPACK 专用的约定。
- 从接口设计看（灵敏度、由宿主控制的初值和时间推进），它面向的是积分回路内的调用【推断】。

**对 ORVD 的含义**：存在两个接入层级。
- **层级 A**：ORVD 自己做接触搜索，CONTACT-rs 作单接触斑求解器，对应论文中的 2011 年做法。CONTACT-rs 现有的核已覆盖大部分需要。
- **层级 B**：CONTACT-rs 负责整个轮轨接触，对应今天的 module 1，需要移植 module 1。

## 2 论文所述的 SIMPACK 计算流程【论文】

**SIMPACK 自带的轮轨接触模型：等效弹性法**（Kik、Piotrowski）：

1. 由轮轨型面的相对位置求出穿透区域（interpenetration area）。
2. 取穿透区域的最大宽度 W 和最大长度 L，作等效椭圆：2b_eqv = W，2a_eqv = L。
3. 等效压入量取实际穿透的 1/0.55 倍（pen_eqv = pen/0.55）。这样放大是为了使穿透面积与接触面积相符，有意不考虑"接触面积小于穿透面积"的事实。
4. 由等效半轴和等效压入量，用 Hertz 公式算法向力，用 FASTSIM 算切向力。
5. 力作用在接触参考点上，即穿透截面积的形心。

**时间积分与结果计算是分开的**：
- 动力学积分采用变步长，步长通常在 10⁻⁶ 到 10 s 之间；
- 积分得到的状态量收集起来，再按用户设定的固定步长计算派生结果。论文把这一步称为"后处理模式"，SIMPACK 中叫 measurements step。

**CONTACT add-on**：
- 它是 SIMPACK Rail 的附加模块，负责把多体核心中的接触几何和运动学传给 CONTACT，再把 CONTACT 的结果送回求解器或后处理框架。
- 论文提出四种用法：
  1. 动力学用近似模型，事后用 CONTACT 检验其有效性；
  2. 在多体框架内查看接触应力的细节；
  3. 只在后处理中为磨耗计算准备输入；
  4. 在极端工况下直接用 CONTACT 参与动力学计算。
- 2011 年只实现了后处理模式，见论文图 2：

```text
SIMPACK 求解器（变步长）→ SIMPACK 结果计算（固定步长）⇄ CONTACT 接触力计算
                                     ↓                         ↓
                              SIMPACK 后处理            Gnuplot、Matlab

Hertz 模式：
  SIMPACK 等效弹性接触搜索：接触参考位置 y_w，等效椭圆半轴 a、b，等效压入量 pen，法向力 N
  → CONTACT：椭圆接触斑 a、b，给定 pen 或 N，按固定单元数离散
  → 法向力 N 或压入量 pen，最大压力 p_max
  → 切向力 Tx、Ty，扭矩 Mz，表面应力，局部滑移速度

非 Hertz 模式：
  SIMPACK：等效椭圆附近区域内轮轨型面之间的三维距离
  → CONTACT：发生接触的矩形区域，给定 pen 或 N，按固定单元尺寸离散（如 0.5×0.5 mm）
  → 实际接触斑、法向力 N 或压入量 pen、压力分布、最大压力 p_max
  → 切向力 Tx、Ty，扭矩 Mz，表面应力，局部滑移速度
```

**配置与输出**：
- 用户指定哪些车轮要做 CONTACT 计算，设定网格步长和输出项，并选择 Hertz 或非 Hertz 几何；
- 每个接触斑的输出：N、Tx、Ty、Mz，接触斑面积，粘着区与滑移区面积，最大压力和最大剪应力（用于轮轨疲劳评估）。

**法向的两种耦合方式**：
- **给定压入量**：力随几何变化。要把 CONTACT 用于动力学计算时，必须用这种方式。
- **给定法向力**：便于在后处理中单独比较切向模型。论文的比较结果都用这种方式。

**结论与展望**：
- 非椭圆接触斑处（如轮缘根部）法向力差异可达 75%；
- Hertz 方法低估最大压力（3.6 GPa 对 5.3 GPa）；
- 蠕滑力与 FASTSIM 相差约 10%，自旋大时达 20%；
- 剪应力和滑移分布差异明显，磨耗分布因此不同。

下一步计划：
- 让 CONTACT 直接参与动力学计算；
- 用 CONTACT 的结果做磨耗计算；
- 大幅提速后提高分辨率；
- 改进共形接触的处理；
- 扩展摩擦定律（温度、污染、润滑）。

## 3 用到了 CONTACT 的哪些组件

### 3.1 接口层就是我们用作基线的那个库

- **名称**【源码】：仓库中的库就叫 `contact_addon`（`bin/contact_addon_linux64.so`，源码 `src/contact_addon.f90`）。`cntc_initialize` 的说明是 "initialize the addon internal data … return the addon version number"。
- **ire 参数**【源码】：所有接口函数的第一个参数是 `ire`，注释为 "result element ID"。
- **【推断】**：SIMPACK 中按固定步长计算派生结果的对象就叫 Result Element。这个命名与论文"只在结果计算步中调用"的描述一致，说明 add-on 最初是按 SIMPACK 的 Result Element 设计的：每个结果元素（例如每个车轮）对应一个 CONTACT 实例，`icp` 是其中的接触斑编号。

### 3.2 2011 年的用法：module 3，一次求一个接触斑

下表逐项对照论文中的流程与源码中的接口。最后一列是 CONTACT-rs 现状。

| 论文中的步骤【论文】 | 对应的库接口【源码】 | 内部例程【源码】 | CONTACT-rs 现状 |
|---|---|---|---|
| Hertz 模式：给定 a、b，按固定单元数离散 | `cntc_sethertzcontact`，IPOTCN = −3，参数 [mx, my, aa, bb, scale] | `hzsol` 由半轴求 Hertz 解（椭圆积分 `hzcalc3d` 等），`potcon_hertz` 生成网格 | Hertz 核已移植（校准阶段）；由半轴生成网格这一步未做 |
| 非 Hertz 模式：矩形区域，按固定单元尺寸离散，SIMPACK 给出三维距离 | `cntc_setpotcontact`，IPOTCN = 1–4；`cntc_setundeformeddistc`，IBASE = 9（逐单元给 h） | `potcon_fill`、`grid_create_uniform` | 已有：`UniformGrid` 加逐单元 h。我们的 Fortran 基线走的正是这条路径 |
| 给定压入量或法向力 | `cntc_setpenetration` / `cntc_setnormalforce` | `eldiv0`、`snorm`、`normcg` | 已有：`NormalControl`、`estimate_initial_contact`、`solve_normal` |
| 蠕滑率 | `cntc_setcreepages`、`cntc_setreferencevelocity`，T = 3 | `set_tang_rhs`、`stang`、SteadyGS | 已有：`solve_steady_rolling`（相同材料，χ = 0 或 π） |
| 材料：钢对钢，弹性 | `cntc_setmaterialparameters` | `combin_mater`、`elascf_pcwcns` | 已有：影响系数。稳态滚动暂不支持 K ≠ 0 |
| 局部库仑摩擦 | `cntc_setfrictionmethod`，L = 0 | `stang`、`plstrc` | 已有：常数 μ |
| 输出 N、Tx、Ty、Mz | `cntc_getcontactforces` | `soutpt` | 已有 |
| 接触斑、粘着区、滑移区面积 | `cntc_getcontactpatchareas` | `soutpt` | 可由单元状态直接得到，未封装 |
| 最大压力、最大剪应力 | `cntc_getmaximumpressure`、`cntc_getmaximumtraction` | `soutpt` | 可由场直接得到，未封装 |
| 局部滑移速度 | `cntc_getmicroslip`（滚动时是相对微滑移速度） | `ss/dq` | 已有：`sx`、`sy` 即 ss/dq，乘以 V 得绝对速度 |
| 表面应力分布 | `cntc_gettractions` / `cntc_getfielddata` | — | 已有：`px`、`py`、`pn` |
| 磨耗密度 | 论文未给出接口【推断：在 SIMPACK 后处理中由剪应力乘滑移速度、沿滚动方向积分得到】 | CONTACT 另有摩擦功率输出（`soutpt` 的 frpow） | 未做（宿主侧的计算） |

**【推断】2011 年的版本细节**：论文没有说明当时用的是哪些求解器。NormCG 的论文发表于 2014 年，所以 2011 年的法向求解器应是更早的版本。但上表"组件到接口"的对应关系不受影响。

### 3.3 今天的用法：module 1，嵌入 SIMPACK 用户子程序【源码】

源码中有几处 SIMPACK 专用的代码：

- `CNTC_inp_spck = 1990`，注释为 "code for cntc_readinpfile for input to Simpack user-subroutine"。同一组常量里还有 `inp_vamp`（Vampire）和 `inp_gensys`（GENSYS），都注为尚未提供，说明 add-on 本来就是为多个车辆动力学软件设计的。
- `m_wr_input.f90:313` 的 `wr_input_spck`，即 "Input-routine for a rail-wheel pair in the user-subroutine to Simpack"。它读取一种模块号为 11 的输入文件，内容包括：
  - 求解参数和摩擦；
  - 材料与离散化；
  - 轨道尺寸与钢轨型面（Z1）；
  - 轮对尺寸与车轮型面（E）。

  有几位控制数字不能由这个文件修改：C1（CONFIG）、P（PVTIME）、N（NORM）、F1（FORCE）、H（HEAT）、S（STRESS）、I（IESTIM）。它们由宿主一侧决定。
- `CNTC_un_spck`：SIMPACK 的单位约定。长度、速度用国际单位，而且输出的力改为作用在另一个物体上（`scl%body = −1`）。
- `m_profile.f90` 的 `read_simpack_profile` 能直接读 SIMPACK 的型面文件（钢轨 .prr、车轮 .prw）。
- module 1 的接口：
  - 输入：轮对位置 `cntc_setwheelsetposition`（s、y、z、侧滚、摇头、点头）、速度 `cntc_setwheelsetvelocity`、轨道尺寸 `cntc_settrackdimensions`（轨距、超高、曲率、轨道不平顺，以及无质量钢轨模型）、型面 `cntc_setprofileinputfname`；
  - 输出：总力 `cntc_getglobalforces`（轨道坐标系和轮对坐标系中的力与绕型面标记点的力矩，共 12 个分量）、接触斑数 `cntc_getnumcontactpatches`、接触参考点 `cntc_getcontactlocation`。
- 求解辅助：
  - `cntc_getsensitivities` 给出 (Fn, Fx, Fy, Mz) 对 (pen, ξ, η, φ) 的导数矩阵；
  - `cntc_settimestep` 设定瞬态问题的时间步长。

**【推断】现代的接入方式**：
- SIMPACK 在轮轨力元（用户子程序）中调用 CONTACT 的 module 1。初始化时读一次 spck 输入文件；每次求力时传入轮对位置和速度，调用 `cntc_calculate`，再取回总力。
- 接触搜索也交给 CONTACT。
- 控制数字中由宿主决定的那几位，正好是动力学积分需要掌控的内容：
  - 法向用力还是压入量；
  - 初值取上一步的解还是重新起步（IESTIM）；
  - 前一时刻的状态如何处理（PVTIME）。
- 灵敏度矩阵可以供宿主的隐式积分器构造雅可比，或用于力平衡的 Newton 迭代。

这些推断与论文的展望一致（"让 CONTACT 直接参与动力学计算"），但 SIMPACK 内部如何调用无法从 CONTACT 源码直接证实。

## 4 嵌入 SIMPACK 的哪一步

| 阶段 | 嵌入位置 | 数据流向 | 由谁做接触搜索 | 用的 CONTACT 模块 |
|---|---|---|---|---|
| 2011 年（论文） | 结果计算步，即按固定输出步长的后处理【论文】 | 单向：SIMPACK → CONTACT → 展示、疲劳、磨耗 | SIMPACK（等效弹性法） | module 3 |
| 论文的计划 | 动力学积分内部，每次求右端项时都调用，要求给定压入量【论文】 | 双向：力回到运动方程 | 论文未说明 | — |
| 今天的源码 | SIMPACK 用户子程序【源码】；从接口设计看是积分回路内的力元【推断】 | 双向 | CONTACT（module 1） | module 1（其中每个接触斑仍按 module 3 的方法求解） |

**积分回路内调用的代价**【推断】：
- 变步长积分器每秒物理时间可能调用成百上千次，每个车轮一次。论文因此把"大幅提速"列为前提。
- 宿主掌控的初值（IESTIM，可用上一步的解作热启动）和灵敏度接口，都是为降低这一代价、配合隐式积分而设。

## 5 对 ORVD 与 CONTACT-rs 的含义

**层级 A：ORVD 自己做接触搜索，CONTACT-rs 作单接触斑求解器**（复刻 2011 年的接入方式）。

- **已就绪**：
  - Hertz 核；
  - 影响系数、NormCG（含 eldiv0）、SteadyGS；
  - FFT 卷积。平移端到端为 Fortran 的 2.2 至 2.4 倍，稳态滚动与 Fortran 持平。
  - 两种模式所需的输入（逐单元给 h；压入量或法向力；蠕滑率）。
- **缺口**：
  - 由 a、b、mx、my、scale 生成 Hertz 网格（IPOTCN = −3，`hzsol`、`potcon_hertz`）；
  - 面积、最大压力、最大剪应力等输出的封装；
  - 尾缘护带不足时的 ConvexGS；
  - 宿主若要在积分回路内调用，还需要灵敏度和热启动（I = 3）。

  这些都是小到中等规模的工作。

**层级 B：CONTACT-rs 负责整个轮轨接触**（今天的 module 1）。
- 需要移植型面处理（平滑样条）、轨道与轮对运动学、接触搜索、多接触斑、坐标变换和总力合成。规模远大于以往各阶段。
- 这正是上次闸门报告推荐先做只读调研的部分。

**建议的决策问题**：ORVD 是否已有自己的接触搜索，例如等效弹性法或多 Hertz 法？
- 若有，先做层级 A，即可在 ORVD 中复现 SIMPACK 2011 年的后处理用法，再逐步推向积分回路内调用；
- 若没有，就要做层级 B。

## 6 存疑与待核实

- SIMPACK 内部的调用位置（Result Element、用户力元）是根据接口命名和论文描述推断的，需要 SIMPACK 的文档或其用户子程序样例来证实。
- 论文没有说明 2011 年 CONTACT 的求解器版本和控制数字（如 T、B、I 的取值）。"T = 3 稳态滚动"是根据"给定蠕滑率、输出局部滑移速度"推断的。
- 今天 SIMPACK 是否仍保留论文中的 module 3 后处理用法，从 CONTACT 源码看不出来。但两套接口（module 3 和 module 1）在库中并存。
