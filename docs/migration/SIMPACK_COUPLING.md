# 论文分析：CONTACT 如何接入 SIMPACK（IAVSD 2011）

- **文献**：E.A.H. Vollebregt、C. Weidemann、A. Kienberger，*Use of "CONTACT" in multi-body vehicle dynamics and profile wear simulation: initial results*，IAVSD 2011（曼彻斯特）。<https://kalkersoftware.org/downloads/vollebregt2011b-iavsd2011.pdf>
- **证据标注**：
  - 【论文】论文原文；
  - 【源码】本机 CONTACT 仓库（版本标识 "open(linux64), Revision 2781, 2026-06-02"），只读；
  - 【SIMPACK 文档】SIMPACK 2021x 的帮助库 `/opt/Simpack-2021x/doc/spckdoc.qch` 中 Result Element 83 与轮轨副各章，只读提取；
  - 【示例模型】SIMPACK 用户示例 RE_083.zip（帮助库中也收录），只读查看；
  - 【CONTACT 文档】CONTACT 仓库自带的用户手册 `doc/user-guide.tex` 及其文献库 `doc/ug_contact.bib`；
  - 【既有工作】CONTACT 仓库中未纳入版本管理的 `benchmark_outputs/manchester_three_way/`（2026-07-10）。用户说明它是随手生成的，未严格按手册计算，结果不可信；8.3 节已撤回对它的引用；
  - 【运行】我在本机用 Fortran 基线构建实际运行的结果，运行目录在 contact_Assist 的 `runs/` 下；
  - 【用户】用户在对话中的说明；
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

**今天的源码**（另见第 7 节的修正）：接口已经演进到 **module 1（轮轨接触）**。
- CONTACT 自己读入型面、轨道与轮对数据，做接触搜索和多接触斑求解。
- 它以"SIMPACK 用户子程序"的形式嵌入，单位、受力物体、输入文件格式都有 SIMPACK 专用的约定。
- CONTACT 用户手册把它列为 VORtech 按商业方式提供的附加组件，并引用备忘录 *User-subroutine for on-line integration of CONTACT in SIMPACK Rail*（EV/M24.004，26.1 版，2026 年 6 月）【CONTACT 文档】。"on-line integration" 即接入动力学积分，与下文从接口设计得出的推断一致。
- SIMPACK 2021x 自带的接口（Result Element 83）则仍只在测量步中调用 CONTACT，见第 7 节。

**对 ORVD 的含义**：存在两个接入层级。
- **层级 A**：ORVD 自己做接触搜索，CONTACT-rs 作单接触斑求解器，对应论文中的 2011 年做法。CONTACT-rs 现有的核已覆盖大部分需要。
- **层级 B**：CONTACT-rs 负责整个轮轨接触，对应今天的 module 1，需要移植 module 1。

**更新（2026-12-06）**：用户确认，复现论文不经 ORVD，且 SIMPACK 许可中没有 RE 83 模块。SIMPACK 导不出 h，CONTACT 一侧要由 module 1 依据 SIMPACK 的轮对状态自行计算，即层级 B 的路线，见第 8 节。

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

这些推断与论文的展望一致（"让 CONTACT 直接参与动力学计算"），但 SIMPACK 内部如何调用无法从 CONTACT 源码直接证实。CONTACT 用户手册引用的备忘录标题（"on-line integration"）支持这一推断，见 7.7 节；备忘录本身不在仓库中。

## 4 嵌入 SIMPACK 的哪一步

| 阶段 | 嵌入位置 | 数据流向 | 由谁做接触搜索 | 用的 CONTACT 模块 |
|---|---|---|---|---|
| 2011 年（论文） | 结果计算步，即按固定输出步长的后处理【论文】 | 单向：SIMPACK → CONTACT → 展示、疲劳、磨耗 | SIMPACK（等效弹性法） | module 3 |
| 论文的计划 | 动力学积分内部，每次求右端项时都调用，要求给定压入量【论文】 | 双向：力回到运动方程 | 论文未说明 | — |
| SIMPACK 2021x 官方接口 | Result Element 83，测量步【SIMPACK 文档】 | 单向 | SIMPACK（等效弹性法），CONTACT 只做非 Hertz 计算 | 逐接触斑的非 Hertz 计算，与 2011 年的非 Hertz 模式一致 |
| VORtech 的 SIMPACK Rail 用户子程序（商业附加组件） | 动力学积分内，即备忘录标题中的 "on-line integration"【CONTACT 文档】；CONTACT 一侧的入口是源码中的 "Simpack 用户子程序"【源码】 | 双向【推断：据备忘录标题】 | CONTACT（module 1） | module 1（其中每个接触斑仍按 module 3 的方法求解） |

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

- SIMPACK 内部的调用位置（Result Element、用户力元）是根据接口命名和论文描述推断的，需要 SIMPACK 的文档或其用户子程序样例来证实。（后续：Result Element 一侧已由 SIMPACK 文档证实，用户子程序一侧有 CONTACT 文档的引用，见 7.1、7.7 节。）
- 论文没有说明 2011 年 CONTACT 的求解器版本和控制数字（如 T、B、I 的取值）。"T = 3 稳态滚动"是根据"给定蠕滑率、输出局部滑移速度"推断的。
- 今天 SIMPACK 是否仍保留论文中的 module 3 后处理用法，从 CONTACT 源码看不出来。但两套接口（module 3 和 module 1）在库中并存。（后续：SIMPACK 2021x 文档证实仍保留，即 RE 83，见 7.1 节。）

## 7 SIMPACK 2021x 文档与示例模型 RE_083 的证据

本节在用户提供示例模型 RE_083.zip 后补充（2026-12-06）。示例模型解压在 contact_Assist 外的临时目录，只读查看；帮助库按 SQLite 只读打开，提取 Result Element 83 与轮轨副相关的 13 个页面。

### 7.1 RE 83 的定位【SIMPACK 文档】

- "Simpack Interface to Kalker Contact" 是 SIMPACK Rail 的附加模块，许可功能只有一项：**Result Element 83**。
- 它需要 VORtech 提供的 CONTACT 库，放在 `<安装目录>/partners/vortech/contact/<平台>/contact_addon.dll`（平台为 win64 或 linux64；文档对两个平台写的是同一个文件名），不需要完整安装 CONTACT。
- 模块本身按 SIMPACK Token 许可；CONTACT 库及其许可证要向 VORtech 索取。为 SIMPACK 9.9 以前版本提供的库不能使用。
- 我们的基线库 `bin/contact_addon_linux64.so` 与之同名同类（CONTACT 的 add-on 库）。但 RE 83 能否加载开源构建，文档没有涉及，也未实测。
- 原文："This Result Element calls the CONTACT software during the Measurements for recalculating the contact patches found by the Simpack rail-wheel contact during the previous Time Integration. It uses the non-Hertzian quasistatic analysis provided by CONTACT."
- 原文："The CONTACT algorithm is slow compared to the specialized multibody approaches used in Simpack. This is the reason why CONTACT is not (yet) available for the actual simulation but only for the Measurements."
- 每个轮轨副要单独定义一个 RE 83。

这直接证实了第 3.1 节对 `ire`（"result element ID"）的推断。

### 7.2 每个输出步传给 CONTACT 的数据【SIMPACK 文档】

时间积分中只用 SIMPACK 自带的轮轨接触。到测量步时，RE 83 才在每个输出步把下列数据交给 CONTACT：

1. 该轮轨副的接触斑数；
2. 各接触斑的接触参考位置；
3. 接触斑尺寸（宽度和长度）；
4. 压入量，或法向力；
5. 接触斑周围钢轨与车轮表面的局部空间距离；
6. 几何与材料参数，以及其他 CONTACT 参数。

**潜在接触区**：CONTACT 自动取一个比 SIMPACK 接触斑大得多的潜在接触区，放大倍数即"Area safety factor"。

**局部距离的算法**（"Notes on Usage"）：在网格点上沿钢轨与车轮表面的公共法向求距离。找不到公共法向的点，会给出"impossible distance evaluation"的提示信息。也就是说，**未变形距离 h 由 SIMPACK 计算**，CONTACT 接收的是网格点上的距离，即逐单元的 h。

**多接触斑**：潜在接触区可能盖住多个 SIMPACK 接触斑，有两种处理：
- **分离**：每个接触斑单独计算，删去不属于本斑的穿透；
- **合并**：把相近的接触斑放在同一个潜在接触区中一起计算。文档推荐合并，代价是 CONTACT 的接触斑数可能与 SIMPACK 不同。

**法向**：可以传 SIMPACK 的等效压入量，由 CONTACT 求法向力；也可以传 SIMPACK 的法向力，由 CONTACT 反求压入量（N = 1）。文档推荐后者："a little slower but more realistic"。

### 7.3 RE 83 的参数【SIMPACK 文档】，及示例模型中的取值【示例模型】

| 编号 | 含义 | 示例取值 |
|---|---|---|
| 1 | 所属轮轨副 | `$RWP_Right` / `$RWP_Left` |
| 4 | 潜在接触区的离散步长 dx = dy | 0.5 mm |
| 5 | 法向输入：压入量，或总法向力（推荐） | 1【推断：即总法向力】 |
| 6 | 面积放大系数 f_A，推荐 4 至 5 | 4.2 |
| 7 | 是否为每个输出步写出 CONTACT 的 .inp 文件，便于单独重算 | 未设 |
| 8–10 | CONTACT 的 FLOW、OUTPUT、MATFIL 标志 | OUTPUT = 0 |
| 15 | 多接触斑处理：分离或合并（推荐） | 1【推断：即合并】 |
| 16、17 | 合并的距离阈值 Δy_w 与接触角阈值 Δδ_w | 1 mm、1 rad |
| 20–23 | GNUPLOT 输出：距离、表面速度、法向与切向表面应力 | 未设 |

表中两处推断的理由：文档只列出选项名称，没有给出数值编码。参数 5 和 15 的取值 1 都对应文档列出的第二个选项（总法向力、合并）；模型还给出了只对合并有效的参数 16、17，与"合并"相符。

### 7.4 RE 83 的结果通道【SIMPACK 文档】

每个接触斑 20 个通道，最多 8 个接触斑。

| 通道 | 量 | 说明 |
|---|---|---|
| 1 | N | 法向力。视参数 5 而定，是 CONTACT 的输入或输出 |
| 2、3、4 | Tx、Ty、Mz | 纵向、横向蠕滑力，绕接触法向的蠕滑力矩 |
| 5、6 | y_w、δ_w | 车轮型面坐标系中的横向接触位置和接触角 |
| 7、8、9 | A、A_adh、A_slip | 实际（非椭圆）接触斑面积，粘着区与滑移区面积 |
| 10、11 | p_max、τ_max | 最大压力、最大剪应力（纯弹性） |
| 12 | 磨耗数 | 逐单元计算蠕滑率与切向力的点积并求和 |
| 13 | p | 最大压入量 |
| 14、15 | Q_p、Y_p | 该接触斑对车轮竖向力 Q 和横向力 Y 的贡献 |
| 20 | t_W | CONTACT 的计算用时；−1 表示失败、本步无结果 |

### 7.5 示例模型就是论文的算例 2【示例模型】【SIMPACK 文档】

- 文档："The example model is derived from the Manchester Contact Benchmark, case 2–2"。驱动轮对横移和摇头，左右轮都在 SIMPACK 与 CONTACT 之间对比。
- 模型数据：
  - 轮对载荷 `$_WheelsetForce = 160000 N`，即论文所说的 16 t；
  - E = 2.1·10¹¹ Pa、ν = 0.28、μ = 0.3；
  - 名义滚动圆半径 460 mm，轮背距 1360 mm，轨距 1435 mm（测量点在 14 mm 处）；
  - 钢轨型面 `MBench_UIC60_v3.prr`、车轮型面 `MBench_S1002_v3.prw`。与 CONTACT `examples/` 中的同名文件逐行比较：
    - 行尾不同（CRLF 与 LF）；
    - SIMPACK 版启用了 `units.len = 'mm'`、`units.ang = 'rad'` 两行，CONTACT 版把它们注释掉了；
    - 车轮型面的数据点完全相同；
    - 钢轨型面在点列起点多两个点（CONTACT 版有，SIMPACK 版没有）：(−43.704898, 38.510726) 和 (−43.704896, 38.510675)。它们与 SIMPACK 版的首点相距不到 0.2 µm，位于轨顶以下约 38.5 mm 处（轨顶在 z ≈ 0），远离接触区；
  - 直线轨道。
- 驱动：输入函数 `StepDriver.if2` 按线性插值，从 10 s 起每 10 s 升一级（1 s 内升完，保持 9 s），共升 20 级。横移每级 0.5 mm、摇头每级 1.2 mrad，到 10 mm 和 24 mrad。
- 测量：积分到 220 s，输出步长 1 s；测量每 10 个输出步一次，从 9 s 到 219 s，共 22 个时刻，都落在保持段末尾，即准静态点。第 0 至 20 级各测一次，第 20 级在 209 s 和 219 s 各测一次【推断：驱动表在 210 s 结束，末段斜率为零】。
- 动力学一侧：切向用 FASTSIM（轮轨接触类型 6，初始网格 mx = my = 11）。
  - 轮轨副中 `rwpair.cont.kind = 3`、`rwpair.fn.kind = 2`。帮助库只列出选项名称（接触搜索：等效弹性或离散弹性；法向力：Hertz 或线性），没有给出数值编码，这两个值的含义未能确认。
  - RE 83 的说明是按等效弹性接触写的，据此推断示例用等效弹性接触【推断】。法向力用 Hertz 法还是线性法，未定。
  - 另设线性接触刚度 `fn.c = 5·10⁸ N/m`（只在线性法中使用）和参考阻尼 `fn.dref = 1·10⁵`。
- 文档中的对比图说明："The differences in Tx above y = 7 mm are due to the missing spin influence on the longitudinal forces in FASTSIM"。这与论文图 5 的说法一致。

### 7.6 SIMPACK 等效弹性接触与 FASTSIM 的要点（ORVD 对标时需要）【SIMPACK 文档】

- **接触搜索**（力元 78）：在钢轨型面参考坐标的 y/z 平面内，找钢轨轮廓与车轮外廓的相交区。车轮外廓随摇头角而变，大摇头角时出现的"钩"被忽略。
- **等效弹性接触**：引用 [Vollebregt2011a]，即本文。
  - 每个连续的相交区换成一个等效椭圆，力与面积都与实际接触斑可比；
  - 等效压入量是与等效椭圆相配的合成值，再乘以 1/0.55；
  - 法向力可选 Hertz 公式 N = f(a, b, p_eqv, E*, ν)（推荐），或线性刚度 N = c·p_eqv；
  - 另加阻尼，按 d = d_ref·c/c_ref 随刚度缩放，c_ref = 5·10⁸ N/m；法向力限制为非负。
- **接触参考点**：取穿透截面积的形心。
- **接触坐标系**：x 沿钢轨，y 沿型面切向，z 为型面在参考点处的法向；车轮接触坐标系的 z 轴与之重合。
- **FASTSIM**：在椭圆内划 mx×my 网格，自旋极点在接触斑内时，在其附近沿横向加密；不计算 Mz（置零）。

### 7.7 对先前推断的修正

- 第 1、3.3、4 节曾把 CONTACT 源码中的"Simpack 用户子程序"入口理解为"今天的 SIMPACK 用法"。
- SIMPACK 2021x 的文档表明，官方产品 RE 83 仍然只在测量步中调用 CONTACT，做的是逐接触斑的非 Hertz 计算。论文中的 Hertz 模式在文档里已经不再出现。
- 源码中的 module 1 入口（`inp_spck`、`un_spck`、`read_simpack_profile`）在 SIMPACK 2021x 文档中没有宿主一侧的说明。但 CONTACT 自己的用户手册有交代【CONTACT 文档】：
  - `doc/user-guide.tex` 第 1 章 Introduction（第 219–225 行）："Add-ons to GENSYS, NUCARS, SIMPACK Rail […], Universal Mechanism, and Vampire Pro […] have been realized and are provided on a commercial basis."
  - SIMPACK Rail 一项引用两篇文献：E.A.H. Vollebregt, *User-subroutine for on-line integration of CONTACT in SIMPACK Rail*, Memo EV/M24.004, version 26.1, Vtech CMCC, 2026 年 6 月；以及 Vollebregt 2024，*Detailed contact geometry processing for 3D wheel and rail surfaces*（Railways 2024）。
  - 手册的库接口一章有"SIMPACK's unit convention"一段：物体 1 为钢轨、物体 2 为车轮，z 轴指向钢轨；力取作用在车轮上的，相对位移和速度取钢轨相对车轮的。这对应源码中的 `un_spck`。手册还说明型面可以用 SIMPACK 的 .prr、.prw 格式。
  
  也就是说，这条路径是 VORtech 自己提供的 SIMPACK 用户子程序，用于在线（积分回路内）集成，与 SIMPACK 的 RE 83 是两种产品。备忘录本身不在仓库中；手册也没有写用户子程序的输入格式和调用流程，这些仍只能从源码推断（3.3 节）。
- 我此前只查了源码和 SIMPACK 文档，漏查了 CONTACT 自己的手册，以致上一版本节写成"目前无法判断"。用户指出后补查，更正如上。
- 第 3.1 节对 `ire` 的推断已被证实（见 7.1）。

### 7.8 对复现计划的含义

**说明**：本节第 1、2 点已被第 8 节取代。用户的 SIMPACK 许可中没有 RE 83 模块，复现也不经 ORVD。

1. **h 的分工**：SIMPACK 自己沿公共法向计算网格点上的局部距离，CONTACT 接收逐单元的 h。对 ORVD 而言，与之对标的做法是由 ORVD 计算并导出 h。
2. **最直接的复现路径**：在本机 SIMPACK 2021x 中运行 RE_083，并打开参数 7，为每个输出步写出 CONTACT 的 .inp 文件。
   - 这样可以得到 SIMPACK 交给 CONTACT 的全部输入，用 Fortran CONTACT 和 CONTACT-rs 分别重放，逐步对照 RE 83 的结果通道。
   - 同时还得到 SIMPACK 自己的 EEC 加 FASTSIM 结果，作为 ORVD 的 KP 加 FASTSIM 的对标。
   - 前提：本机 SIMPACK 安装中目前没有 `partners/vortech`，需要放入 CONTACT 库；SIMPACK 一侧还需要该附加模块的 Token 许可。开源构建能否被 SIMPACK 2021x 的 RE 83 加载，尚未验证。
   - 重放时应使用 RE_083 自带的型面文件。它们与 CONTACT `examples/` 中的版本有小差别（见 7.5）。
3. **CONTACT-rs 需要补的输出**：按 7.4 节的通道定义补齐 A、A_adh、A_slip、p_max、τ_max、磨耗数。y_w、δ_w、Q_p、Y_p 由宿主依接触坐标系换算。

## 8 无 RE 83 许可时的复现路线

### 8.1 约束【用户，2026-12-06】

- 用户的 SIMPACK 许可中没有 "Interface to Kalker Contact" 附加模块，RE 83 不能运行；轮轨的其他功能都可用。
- 复现论文不经 ORVD。需要外部数据时，取 SIMPACK 模型的计算结果。

### 8.2 不用 RE 83 时 SIMPACK 能给出的数据【SIMPACK 文档】

- 轮对铰的 6 个位置坐标及其速率（RE_083 中为 Joint 7，General Rail Track Joint）；
- RE 78（轮轨副）：每侧的合力，例如竖向力 `Pair.Q`；
- RE 79（每个接触斑）：
  - 车轮上的接触位置 xw、yw，滚动半径 rw，接触角 δw；
  - 等效椭圆面积 A，pmax，等效压入量；
  - 蠕滑率 νx、νy、φz，参考速度 vref；
  - 法向力 N，蠕滑力 Tx、Ty，蠕滑力矩 Mz；
  - 摩擦系数、粘着饱和度、磨耗数、是否激活；
- RE 80（每个接触斑，扩展）：
  - 钢轨与车轮上的接触点坐标，接触斑在车轮上的横向起止 yws、ywe，长宽 lp、wp；
  - 法向力的弹性与阻尼两部分 Nel、Ndmp；
  - 对车轮竖向力、横向力的贡献 Qp、Yp；
  - a/b，最大几何穿透 pengeomax，相对速度等。

这些都是每个接触斑的一个个标量。CONTACT 求解非 Hertz 接触，需要的是潜在接触区网格上每个单元的未变形距离 h，是一个二维数组（例见 8.5 节）。它只在 RE 83 内部计算（7.2 节），SIMPACK 不导出。所以 CONTACT 一侧只能从 SIMPACK 的轮对状态出发，由 CONTACT 自己的 module 1 完成接触搜索，并计算 h 和蠕滑率。

这与论文的做法有两点不同【推断】：

- **几何**：论文中的 h 是 SIMPACK 沿公共法向求出的距离；这里是 module 1 自己的几何处理结果。
- **法向条件**：RE 83 可以按接触斑传入法向力（参数 5）。module 1 只能给定轮对位置（N = 0），或给定每侧的竖向力、迭代轮对的 z（N = 1）。

### 8.3 撤回：benchmark_outputs 中的既有结果【用户】

上一版本节引用了 CONTACT 仓库中未纳入版本管理的 `benchmark_outputs/manchester_three_way/`（2026-07-10）。用户说明：该目录是用户自己随手生成的，没有严格按照手册计算，结果不可信。

因此撤回上一版从中引用的全部内容，包括：
- 官方算例重跑一致的结论；
- 在 SIMPACK 状态上的两种 module 1 重放（B1、B2）；
- "实际横移只有 0–7.035 mm"和各侧载荷范围；
- 列映射。

该目录引用了 wheel-rail-lab 项目中 SIMPACK 运行 RE_083 的结果，其可信度同样未经确认。需要 SIMPACK 数据时，由用户在 SIMPACK 中按约定重新导出。官方算例能否在本机重现，改由我自己重跑核实，见 8.5 节。

### 8.4 对 CONTACT-rs 的含义【推断】

- 层级 A（由外部给 h）在这些约束下复现不了论文，因为 h 没有来源。
- 需要移植 module 1，至少覆盖上述算例用到的路径：
  - SIMPACK 型面（.prr、.prw）的读取与处理；
  - 轮对的位置与运动学（侧滚、摇头、点头）；
  - 接触搜索与多接触斑规则（A_SEP、D_SEP、D_COMB）；
  - 平面接触（D = 2）的潜在接触区与 h；
  - 由运动学求蠕滑率（F = 0）；
  - 稳态滚动（T = 3，已有 SteadyGS）；
  - N = 1 时对轮对 z 的 Brent 迭代；
  - 总力合成与坐标变换。

  相关 Fortran 源码约 3.2 万行（`m_wr_*`、`m_profile`、`m_varprof`、`m_spline*`、`m_grids`、`m_markers`、`m_interp*`），其中不少分支这条路径用不到。
- 参照数据分三层：
  1. CONTACT 自带的官方算例（`examples/mbench_a22_*.inp` 及参考输出 `.ref_out`）：开源，可公开复现，适合作为进入仓库的回归算例。左轮算例已在本机重现（8.5 节）；
  2. 按本项目的约定（`tools/fortran_ref`）自己生成的 Fortran module 1 运行结果，例如在用户从 SIMPACK 导出的轮对状态上计算；
  3. 用户从 SIMPACK 导出的 RE 79、RE 80：用于论文式的对比（等效弹性加 FASTSIM 对非 Hertz），不作为数值容差的依据。
- 可以分三步：
  1. 用 Fortran module 1 经库接口给出的逐接触斑数据（`cntc_getpotcontact` 的网格、`cntc_getfielddata` 的 h、`cntc_getcreepages` 的蠕滑率），检验 CONTACT-rs 现有的 module 3 求解器，暂不移植几何；
  2. 移植几何，逐单元对照 h；
  3. 移植总力迭代与多接触斑，端到端对照官方算例和第 2 层的运行结果。

  第 1 步已于 2026-12-07 完成（D-025，[dossiers/wr_patch_replay.md](dossiers/wr_patch_replay.md)）：42 个接触斑中 41 个单区域接触斑全部一致；合并子接触斑的 1 个（IPLAN = 4）留到第 3 步（LEDGER L-037）。

  第 2 步已于 2026-12-07 完成（D-026）：C9 型面与样条、C10 放置与 h、C11 接触搜索，见 dossiers/wr_profile.md、wr_patch_geometry.md、wr_contact_search.md。在 166 个状态上，从型面文件与轮对状态出发，离散结果与库完全一致，h 相差不超过 2.3e-13 mm。

  第 3 步已于 2026-12-07 完成（D-027，C12，[dossiers/wr_module1_solve.md](dossiers/wr_module1_solve.md)）：
  - 内容：给定位置的求解（含合并子接触斑的加权相互作用）、总力，以及给定竖向力时对轮对高度的迭代；
  - 与库对照：166 个状态的 737 个迭代点，来源、分支和每次求解的计数全部相同，最终 z 相差不超过 7.4e-13 mm；
  - 与官方算例对照：mbench_a22 的 42 个工况全部在打印精度内。

  至此，module 1 在上述算例用到的路径上已移植完成。

### 8.5 示例：一个轮轨接触斑上的 h【运行】

**重现官方算例**：用本机基线构建运行 `examples/mbench_a22_left.inp`，21 个工况，约 0.6 s。输出与官方参考 `mbench_a22_left.ref_out` 逐行比较，只有三处不同：版本行（linux64 与 win64）、参考运行的线程数说明、末尾的计时表。其余计算输出逐行相同。

**取出 h**：把输入副本中第 11 个工况（横移 5 mm、摇头 12 mrad、竖向力 10 kN）的 MATFIL 由 1 改为 2，让它写出潜在接触区全部单元的结果。运行目录为 contact_Assist 的 `runs/mbench_a22_full.*`，画图脚本 `plot_h_grid.py` 也放在那里。

- 潜在接触区共 49 × 43 = 2107 个单元，每个 0.2 mm × 0.2 mm，合 9.8 mm × 8.6 mm。
- 每个单元有一个 h，即该单元中心处两表面在未变形状态下的距离。本例 h 从 0（最近点）到 0.052 mm（角上）。
- 求得压入量 pen = 0.02232 mm。
  - 692 个单元接触，其上 h + un = pen，un 为弹性压缩，差值在 MAT 文件的六位有效数字之内；
  - 其余单元 h + un > pen，不接触。

这个二维数组就是 CONTACT 求解一个接触斑所需的几何输入：
- Hertz 情形下，它是二次函数 h = A·x² + B·y²；
- 轮轨情形下，它由型面和轮对位姿算出（module 1 中为 `m_wr_undefdist.f90` 的 `wr_ud_planar`），接触斑因此不必是椭圆。

### 8.6 在本机运行 RE_083 并导出数据【运行】（2026-12-07）

用户授权由 Claude 或 Codex 在本机运行 SIMPACK（D-030）。运行与导出的步骤由 `tools/simpack/run_re083.sh` 复现，需要 SIMPACK 许可和用户提供的 RE_083.zip。

**模型与许可**
- 模型：用户提供的 SIMPACK 2021x 示例 RE_083，即 Manchester 基准 case 2-2，也是论文的算例 2（7.5 节）。
- 改动：复制一份，删去两个 Result Element 83（$RS_CONTACT_Right、$RS_CONTACT_Left，共 29 行）。其余不动。
- 许可：原模型要求 `kalkercontact_slv`、`wheelrail_slv`、`solver` 三项。删去 RE 83 后只要后两项，用户的许可都有（`simpack-slv --lic-requirements`）。

**运行**
- `simpack-slv --integration` 积分 0–220 s，按模型自带的测量设置，从 9 s 到 219 s 每 10 s 记一次，共 22 个准静态点。用时 3 s。
- 结果写入 .sbr 文件。

**导出**
- 把结果另写成 MATLAB .mat 文件需要 "MATLAB Result Export" 模块的许可（`slv.output.mat.enabled`），用户的许可里没有，打开后测量阶段报许可错误。
- 改用 Simpack Post 的 QSA 脚本：`simpack-post -s tools/simpack/export_sbr.qs`。在 `QT_QPA_PLATFORM=offscreen` 下以无界面方式运行，遍历结果树，用通道的 `values` 写出全部标量通道。
- `tools/simpack/sbr_tables.py` 再整理成四张表：wheelset、pairs、patches、contact_inputs。
- 数值为单精度，约 7 位有效数字。Simpack Post 只处理单精度，见 SIMPACK 文档 "Solver Settings: Result File"。
- 数据放在 contact_Assist 的 `simpack/re083_export/`，不进仓库。

**与论文对照**：RE 78/79/80 的结果与论文图 3、图 5 中的 SIMPACK 曲线吻合（右轮）：
- 法向力：踏面接触时约 80 kN；横移 5 mm 时分成两个接触斑，56 kN 与 23 kN；7 mm 时 135 kN；10 mm 时 112.5 kN；
- 最大压力：0.66 GPa 至 3.8 GPa；
- 蠕滑力：Tx 在轮缘段约 −11.4 kN；Ty 在踏面段约 −23.5 kN，7 mm 时 −39 kN，10 mm 时 −31.9 kN。

**换算为 CONTACT module 1 的输入**：
- **参考点**【CONTACT 文档】：Y_WS、Z_WS 是轮对中心在轨道坐标中的位置，Z_WS 在名义位置 z_tr = −r_nom 处为零（user-guide.tex:1926-1937）。所以：
  - y_ws 取轮对铰的 y（轴心处）；
  - z_ws = 1000·z + 460 mm，静止时为 0.215 mm。
- **横移**：论文横轴的 y 是在轨道平面处给定的（论文第 4 节，避免 Pascal 所说的 wheel-lift 问题）。轮缘贴靠后轮对侧滚，轴心处的横移因此只有 7.035 mm，而轨道平面处为 10 mm。
- **侧滚角**：在轮缘段与 CONTACT 官方算例（`mbench_a22_right.inp`）的取值不同，10 mm 时为 −6.4e-3 对 −11.3e-3 rad。官方算例用的是基准规定的轮对位置。所以 SIMPACK 的状态与官方算例不是同一组；摇头角两者相同（0.0024·y）。
- **点头角**：SIMPACK 记录的是累计转角；车轮旋转对称，代入 CONTACT 时取 0。
- **速度**：取铰速度，m/s 换算为 mm/s。

C13 已于 2026-12-07 验收（[dossiers/paper_case2_contact.md](dossiers/paper_case2_contact.md)）：Hertz 模式、按接触斑给定法向力与磨耗输出都与库一致。

在这 22 个状态上做论文的三种 CONTACT 计算，结果见 8.7 节。

### 8.7 论文算例 2 的复现结果【运行】（2026-12-08，经 Codex 复核后修订）

**做法**
- 只算右轮，论文也只画右轮。轮对位姿、速度和竖向轮载取 SIMPACK 的值，型面用 RE_083 自带的 SIMPACK 版。
- 材料：G = 82031.25 N/mm²，即 E = 2.1e5 N/mm²、ν = 0.28；μ = 0.3。这组值经 combin_mater 往返不变，不受 L-051 影响。
- 驱动程序与画图脚本在 contact_Assist 的 `orchestration/paper2-run/`（`paper2.rs`、`plot_paper2.py`）。图在同目录的 `figs/`，fig3–fig6 依次对应论文图 3–6；`figure_data.csv` 是图 3、图 5 的数值表。Codex 的复核材料在 `orchestration/paper2-review/`。

五种计算：
- **A**：module 1，给定右轮竖向轮载 Q（N = 1）。给出 CONTACT-rs 自己的接触位置，用于图 3 左下。
- **B**（论文的 non-Hertzian）：在 SIMPACK 每个接触斑的参考点与切平面上，由型面算 h，给定 SIMPACK 的 N 与蠕滑率。
  - h 由 `patch_geometry` 求出，网格 0.5 mm，即模型中 RE 83 的设置。
  - 参考点：SIMPACK 的钢轨接触点换到轨道坐标；纵向坐标取车轮接触点，使摇头时两者在同一横断面上。
  - 切平面转角：RE 79 的接触角在车轮型面坐标中给出，把法向换到轨道坐标后再取角。
  - 网格尺寸取奇数，使参考点落在单元中心；范围为半轴的 2.05 倍再加余量。接触触到边缘时放大，只有 y = 6.5 mm 放大到 3 倍。
  - SIMPACK 的蠕滑率定义在它的参考点上，所以网格原点取在该点。
- **D**：与 B 同一组 h 和网格，改为给定 SIMPACK 的等效压入量 pen_eq，只用于图 3 左上。
- **C**（论文的 Hertzian）：Hertz 模式，a = lp/2、b = wp/2，给定 N 与 SIMPACK 的蠕滑率；60×60 网格，潜在区取椭圆的 1.15 倍。
- **CP**：同 C，改为给定 pen_eq。

y = 5 mm 单独处理。SIMPACK 在这里有两个接触斑，分别为 56.0 kN 和 23.2 kN，两斑中心相距约 9.8 mm。
- 两斑各在自己的切平面上求 h，在两斑中心之间按逐行最小 h 的鞍部切开：朝另一斑一侧的行置为 1e30，鞍部所在行归本斑。
- 两斑分别求解，不计相互的弹性影响。论文当年是分斑、合并还是另有裁切，无法核实【推断】。
- 作为对照，module 1 在自己的平衡高度上只给出一个接触斑编号，但求得的承压区分成两块，分别为 483 和 2146 个单元（Codex 复核）。

**符号约定**（LEDGER L-052）：
- 右轮上，SIMPACK 导出的 νx、νy、φz 等于 CONTACT 输出约定的 cksi、ceta、cphi 取反；
- 导出的 Tx、Ty 与 CONTACT 的 Fx、Fy 同号，可直接比较；
- CONTACT 输出的面力作用在钢轨（物体 1）上（用户手册 6212–6213 行）。所以图 6 画的是取反后作用在车轮上的切应力，与论文同向。

**纵向蠕滑率的偏差**（Codex 复核【运行】；Claude 核对了源码）：
- module 1 由运动学算出的 cksi 与 −νx 相差 6e-5 至 3e-4。
- 原因是取速度的点不同：module 1 在钢轨参考点上方 pen 处的车轮点上算刚体速度（m_wr_rigslip.f90:209-215），并用自己的参考速度。
- 按 SIMPACK 的取法重算，即在钢轨参考点上、用导出的参考速度，23 个斑与 −νx 相差不超过 7.3e-8。
- 所以论文式的比较（B、C）直接用 SIMPACK 的蠕滑率。

**与 Fortran 生产库的对照**（Codex 复核【运行】）。这 22 个状态的载荷、摇头角和轮缘接触都不在金标数据范围内。
- A 与库的 module 1：离散结果和每次求解的计数全部相同；z 相差 8.8e-13 mm，N 相差 2.1e-7 N。
- C、CP 与库的 Hertz 模式：离散结果相同，逐单元压力相差在 1e-9 MPa 量级。

**两份独立实现**：Claude 的驱动与 Codex 的独立驱动，在 23 个斑上的 B、D 相差：
- 压入量不超过 0.002 µm，pmax 不超过 0.5 MPa；
- Fx 不超过 0.04 N，Fy 不超过 0.011 N；
- 给定压入量的 N 不超过 3.8 N。

最大差都出现在 y = 6.5 mm，那里网格放大过。

**与论文对照**。论文的数值取自 Codex 对论文图的数字化。读数误差为：压入量 ±1.6 µm、最大压力 ±0.065 GPa、纵向力 ±0.16 kN、横向力 ±0.48 kN、法向力 ±1.8 kN。
- **几何**：module 1 的接触点与 SIMPACK 的 yw 最多相差 0.41 mm，y = 5 mm 除外。
- **图 3 右上**（给定法向力求压入量）：
  - non-Hertzian 21 点中 20 点在读数误差内，只有 y = 5 mm 差 8.3 µm；
  - Hertzian 与 SIMPACK 的等效压入量相差不超过 0.007 µm，与论文相同。
- **图 3 右下**（最大压力）：
  - non-Hertzian 21 点中 19 点在读数误差内；y = 5 mm 差 −0.99 GPa，y = 6.5 mm 差 +0.88 GPa。
  - 轮缘根部的峰压对网格位置很敏感：同一参考面上把网格横向平移半格，6.5 mm 的峰压从 3.15 GPa 变到 2.21 GPa（Codex 复核）。所以单点峰压吻合也好、偏差也好，都不宜当作证据。
- **图 5**（蠕滑力）：
  - non-Hertzian 的纵向力 21 点中 19 点在读数误差内；y = 5 mm 差 1.1 kN，8 mm 差 0.20 kN。横向力全部在误差内。
  - 轮缘段 CONTACT 的纵向力约 −13 kN，FASTSIM 约 −11.4 kN，与论文所说的自旋影响一致。
- **图 4**：
  - y = 1 mm 的粘滑区与论文同形；
  - y = 6.5 mm 的接触斑是一条斜带经窄桥接到 yw ≈ −41 mm 的窄条，与论文相同；
  - 横轴取 SIMPACK 参考点的 yw 加切向坐标。Codex 的比较表明论文可能也是这样标的【推断】。
- **图 6**（y = 1 mm）：
  - non-Hertzian 的最大切应力 367 N/mm²，论文的标尺为 370；滑移功密度的尖峰在 yw = −9.7 mm，论文约在 −9.55 mm。
  - Hertzian 的最大切应力 186 N/mm²，论文 FASTSIM 的标尺为 185。
  - 论文右图是 FASTSIM，我们以 CONTACT-rs Hertzian 代替。SIMPACK 只导出了 FASTSIM 的合力，没有逐单元的场。所以两侧磨耗峰之比 1.69 不能与论文所说的约 3 倍直接比较。
- **图 3 左上**（给定压入量求法向力）：
  - Hertzian 与 SIMPACK 的法向力相差不超过 8.5 N，与论文相同。
  - non-Hertzian 只有 5 点在读数误差内。偏差最大的是 y = 1–2.5 mm（小 11–36 kN）、5.5 mm（小 107 kN）和 6.5 mm（小 51 kN）；轮缘段相差约 4 kN。
  - 论文这条绿线与右上图的绿线，在"同一接触斑、同一 h 与零点、相同输入"的假设下不能同时成立【推断】。例如 y = 5.5 mm，右上表明承载 79 kN 需要约 113 µm，左上却在约 65 µm 时给出约 138 kN，而法向力随压入量单调增加。原文没有给出两次计算各自所用的 h、网格和压入量零点，原因无法仅凭图确定。
  - 我们的 D 与 B 用同一组 h 和零点，两者彼此一致。
- **y = 5 mm**：这是两斑的过渡点，本次 SIMPACK 的数值与论文不同。压入量论文约 53.5 µm、本次 64.5 µm；纵向力论文约 −3.0 kN、本次 −1.9 kN。原因可能是 SIMPACK 版本、选斑方式或处理方式，无法单独识别。

**本节修订**：
- 初版的非 Hertz 几何取 module 1 在其平衡高度上的参考点和 0.2 mm 网格。Codex 复核发现三处缺陷：
  - SIMPACK 的蠕滑率被用在 module 1 的参考点上。y = 5 mm 的第 2 斑纵向力因此偏了约 1.5 kN，踏面段偏了 0.1–0.3 kN；
  - 图 6 画成了钢轨上的切应力；
  - y = 5 mm 切分时，鞍部那一行两边都没收进去。
- 另有几处说法写过头，涉及承压区的连通性、自检精度、D 与 B 的关系，以及论文图 3 左上与右上的结论。
- 本节是修订后的结果。初版的程序与输出保留在 `paper2-run/v1/`。
