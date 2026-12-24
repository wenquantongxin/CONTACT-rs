# 论文分析：CONTACT 如何接入 SIMPACK（IAVSD 2011）

- **文献**：E.A.H. Vollebregt、C. Weidemann、A. Kienberger，*Use of "CONTACT" in multi-body vehicle dynamics and profile wear simulation: initial results*，IAVSD 2011（曼彻斯特）。<https://kalkersoftware.org/downloads/vollebregt2011b-iavsd2011.pdf>
- **证据标注**：
  - 【论文】论文原文；
  - 【源码】CONTACT 源码，版本见 [BASELINE](BASELINE.md)；
  - 【SIMPACK 文档】SIMPACK 2021x 安装目录下的帮助库 `doc/spckdoc.qch` 中 Result Element 83 与轮轨副各章；
  - 【示例模型】SIMPACK 用户示例 RE_083.zip（帮助库中也收录）；
  - 【CONTACT 文档】CONTACT 仓库自带的用户手册 `doc/user-guide.tex` 及其文献库 `doc/ug_contact.bib`；
  - 【运行】用 Fortran 基线构建或 CONTACT-rs 实际运行的结果，运行目录在 `$CONTACT_WORK/runs/` 下；
  - 【推断】推测，附理由。
- **两个时间点**：论文描述的是 2011 年的初版接口，源码是 2026 年的版本，其间约有 15 年的演进，下文分开叙述。

## 1 结论摘要

**2011 年论文中的用法**【论文】：

- SIMPACK Rail 自己做轮轨接触搜索（等效弹性法），再把每个接触斑的数据交给 CONTACT 求解：
  - 几何：等效椭圆的半轴 a、b，或椭圆周围矩形区域内的三维距离；
  - 法向条件：压入量或法向力；
  - 运动学：蠕滑率。
- 这相当于 CONTACT 的 **module 3（单接触斑的基本问题）**，以库的形式（"CONTACT add-on"）调用。
- 调用发生在 SIMPACK 的**结果计算步**（论文称"后处理模式"）。CONTACT 的结果用于展示、轮轨疲劳和磨耗分析，不反馈到动力学积分；积分仍用等效弹性法加 Hertz 和 FASTSIM。

**今天的两条接入路径**：

- **SIMPACK 2021x 的官方接口 Result Element 83**【SIMPACK 文档】：在测量步中调用 CONTACT，逐接触斑做非 Hertz 计算，延续了论文的后处理模式（第 7 节）。
- **VORtech 的 SIMPACK Rail 用户子程序**【CONTACT 文档】【源码】：CONTACT 用户手册把它列为按商业方式提供的附加组件，并引用备忘录 *User-subroutine for on-line integration of CONTACT in SIMPACK Rail*（EV/M24.004，26.1 版，2026 年 6 月）。"on-line integration" 即接入动力学积分。
  - 源码中对应的是 **module 1（轮轨接触）** 的 SIMPACK 入口：CONTACT 自己读入型面、轨道与轮对数据，做接触搜索和多接触斑求解；
  - 单位、受力物体、输入文件格式都有 SIMPACK 专用的约定（3.3、7.7 节）。

**CONTACT-rs 的对应能力**：两个接入层级都已具备（第 5 节）。

- **层级 A**：宿主程序做接触搜索，CONTACT-rs 求单接触斑（module 3），对应论文和 RE 83 的做法；
- **层级 B**：CONTACT-rs 负责整个轮轨接触（module 1），从型面和轮对状态出发。

在此基础上，CONTACT-rs 以 SIMPACK 的计算结果为输入，复现了论文算例 2 中 CONTACT 一侧的结果（第 8 节）。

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
- 2011 年实现的是后处理模式，见论文图 2：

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
- **【推断】**：SIMPACK 中按固定步长计算派生结果的对象就叫 Result Element。这个命名与论文"只在结果计算步中调用"的描述一致，说明 add-on 最初是按 SIMPACK 的 Result Element 设计的：每个结果元素（例如每个车轮）对应一个 CONTACT 实例，`icp` 是其中的接触斑编号。这一推断已由 SIMPACK 文档证实（7.1 节）。

### 3.2 2011 年的用法：module 3，一次求一个接触斑

下表逐项对照论文中的流程与源码中的接口。最后一列是 CONTACT-rs 中的对应实现。

| 论文中的步骤【论文】 | 对应的库接口【源码】 | 内部例程【源码】 | CONTACT-rs |
|---|---|---|---|
| Hertz 模式：给定 a、b，按固定单元数离散 | `cntc_sethertzcontact`，IPOTCN = −3，参数 [mx, my, aa, bb, scale] | `hzsol` 由半轴求 Hertz 解（椭圆积分 `hzcalc3d` 等），`potcon_hertz` 生成网格 | `module3::PotentialContact::Hertz`：由半轴、曲率或半轴比（IPOTCN = −3、−1、−2）生成网格 |
| 非 Hertz 模式：矩形区域，按固定单元尺寸离散，SIMPACK 给出三维距离 | `cntc_setpotcontact`，IPOTCN = 1–4；`cntc_setundeformeddistc`，IBASE = 9（逐单元给 h） | `potcon_fill`、`grid_create_uniform` | `module3::PotentialContact::Grid`：均匀网格加逐单元 h |
| 给定压入量或法向力 | `cntc_setpenetration` / `cntc_setnormalforce` | `eldiv0`、`snorm`、`normcg` | `NormalControl`、`estimate_initial_contact`、`solve_normal` |
| 蠕滑率 | `cntc_setcreepages`、`cntc_setreferencevelocity`，T = 3 | `set_tang_rhs`、`stang`、SteadyGS | `solve_steady_rolling`（相同材料，χ = 0 或 π） |
| 材料：钢对钢，弹性 | `cntc_setmaterialparameters` | `combin_mater`、`elascf_pcwcns` | 弹性影响系数；稳态滚动按相同材料（K = 0）实现 |
| 局部库仑摩擦 | `cntc_setfrictionmethod`，L = 0 | `stang`、`plstrc` | 常数 μ |
| 输出 N、Tx、Ty、Mz | `cntc_getcontactforces` | `soutpt` | `PatchResult::contact_forces` |
| 接触斑、粘着区、滑移区面积 | `cntc_getcontactpatchareas` | `soutpt` | `PatchResult::areas` |
| 最大压力、最大剪应力 | `cntc_getmaximumpressure`、`cntc_getmaximumtraction` | `soutpt` | `PatchResult::pmax`、`ptmax` |
| 局部滑移速度 | `cntc_getmicroslip`（滚动时是相对微滑移速度） | `ss/dq` | `sx`、`sy` 即 ss/dq，乘以 V 得绝对速度 |
| 表面应力分布 | `cntc_gettractions` / `cntc_getfielddata` | — | `pn`、`px`、`py` |
| 磨耗密度 | 论文未给出接口【推断：在 SIMPACK 后处理中由剪应力乘滑移速度、沿滚动方向积分得到】 | CONTACT 另有摩擦功率输出（`soutpt` 的 frpow） | `PatchResult::wear`：RE 83 定义的磨耗数，以及逐行的蠕滑功与滑移功密度；另有 `frictional_power` |

**【推断】2011 年的版本细节**：论文没有说明当时用的是哪些求解器。NormCG 的论文发表于 2014 年，所以 2011 年的法向求解器应是更早的版本。上表"组件到接口"的对应关系不受此影响。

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

这些推断与论文的展望一致（"让 CONTACT 直接参与动力学计算"），CONTACT 用户手册所引备忘录的标题（"on-line integration"）也支持这一推断，见 7.7 节。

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

## 5 CONTACT-rs 的两个接入层级

**层级 A：宿主做接触搜索，CONTACT-rs 求单接触斑**。这是论文 2011 年的接入方式，也是 RE 83 的方式。`module3::solve_patch` 提供：

- 两种几何：Hertz 网格（由半轴、曲率或半轴比生成），或宿主给出的逐单元 h；
- 给定压入量或法向力，按给定蠕滑率做稳态滚动；接触区触及网格尾缘时，与 CONTACT 一样改用 ConvexGS；
- RE 83 结果通道（7.4 节）中由 CONTACT 计算的各项：N、Tx、Ty、Mz，A、A_adh、A_slip，p_max、τ_max，磨耗数和压入量；另有逐单元的面力与滑移、弹性能和摩擦功率。y_w、δ_w、Q_p、Y_p 由宿主按接触坐标系换算；
- 自写 FFT 卷积：平移问题端到端的耗时为 Fortran 的 0.9 至 2.4 倍，稳态滚动为 0.4 至 0.5 倍（[STAGES](STAGES.md) 第 4 节）。

**层级 B：CONTACT-rs 负责整个轮轨接触**（今天的 module 1）。`wheelrail` 从 SIMPACK 型面文件和轮对状态出发，完成接触搜索、多接触斑、蠕滑率与总力，并在给定竖向力时迭代轮对高度（8.4 节）。在 module 1 求出的接触斑几何上，也可以逐斑给定法向力（`wheelrail::solve_at_position_with_patch_forces`），相当于 RE 83 的做法而几何由 module 1 给出。

**可扩展的方向**：
- 在动力学积分回路内调用时，灵敏度（`cntc_getsensitivities`）和跨步的热启动（I = 3）可以进一步降低调用代价；
- 异种材料（K ≠ 0）的稳态滚动。

## 6 仍属推断的内容

- SIMPACK 一侧调用 module 1 入口的位置（轮轨力元中的用户子程序），依据是接口命名、论文的展望和 CONTACT 用户手册所引备忘录的标题（3.3、7.7 节）。备忘录不在 CONTACT 仓库中。Result Element 一侧已由 SIMPACK 文档证实（7.1 节）。
- 论文没有说明 2011 年 CONTACT 的求解器版本和控制数字（如 T、B、I 的取值）。"T = 3 稳态滚动"是根据"给定蠕滑率、输出局部滑移速度"推断的。

## 7 SIMPACK 2021x 文档与示例模型 RE_083 的证据

本节依据 SIMPACK 2021x 的帮助库和示例模型 RE_083。帮助库按 SQLite 打开，取 Result Element 83 与轮轨副相关的 13 个页面。

### 7.1 RE 83 的定位【SIMPACK 文档】

- "Simpack Interface to Kalker Contact" 是 SIMPACK Rail 的附加模块，许可功能只有一项：**Result Element 83**。
- 它需要 VORtech 提供的 CONTACT 库，放在 `<安装目录>/partners/vortech/contact/<平台>/contact_addon.dll`（平台为 win64 或 linux64；文档对两个平台写的是同一个文件名），不需要完整安装 CONTACT。
- 模块本身按 SIMPACK Token 许可；CONTACT 库及其许可证要向 VORtech 索取。为 SIMPACK 9.9 以前版本提供的库不能使用。
- 我们的基线库 `bin/contact_addon_linux64.so` 与之同名同类（CONTACT 的 add-on 库）。文档没有说明 RE 83 能否加载开源构建。
- 文档说明：RE 83 在测量步中调用 CONTACT，对前一段时间积分中 SIMPACK 轮轨接触找到的接触斑重新计算，用的是 CONTACT 的非 Hertz 准静态分析。
- 文档说明了原因：与 SIMPACK 专门的多体接触方法相比，CONTACT 的算法较慢，所以（目前）只用于测量步，不参与实际的动力学计算。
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

**局部距离的算法**（"Notes on Usage"）：在网格点上沿钢轨与车轮表面的公共法向求距离。找不到公共法向的点，会给出提示，说明该点的距离无法计算。也就是说，**未变形距离 h 由 SIMPACK 计算**，CONTACT 接收的是网格点上的距离，即逐单元的 h。

**多接触斑**：潜在接触区可能盖住多个 SIMPACK 接触斑，有两种处理：
- **分离**：每个接触斑单独计算，删去不属于本斑的穿透；
- **合并**：把相近的接触斑放在同一个潜在接触区中一起计算。文档推荐合并，代价是 CONTACT 的接触斑数可能与 SIMPACK 不同。

**法向**：可以传 SIMPACK 的等效压入量，由 CONTACT 求法向力；也可以传 SIMPACK 的法向力，由 CONTACT 反求压入量（N = 1）。文档推荐后者，认为它稍慢，但更接近实际。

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

- 文档说明，示例模型取自 Manchester 接触基准的 case 2-2。驱动轮对横移和摇头，左右轮都在 SIMPACK 与 CONTACT 之间对比。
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
  - 轮轨副中 `rwpair.cont.kind = 3`、`rwpair.fn.kind = 2`。帮助库只列出选项名称（接触搜索：等效弹性或离散弹性；法向力：Hertz 或线性），没有给出数值编码。
  - RE 83 的说明是按等效弹性接触写的，据此推断示例用等效弹性接触【推断】。法向力用 Hertz 法还是线性法，文档没有给出对应关系。
  - 另设线性接触刚度 `fn.c = 5·10⁸ N/m`（只在线性法中使用）和参考阻尼 `fn.dref = 1·10⁵`。
- 文档中对比图的说明指出：y 超过 7 mm 后 Tx 的差别，来自 FASTSIM 没有计入自旋对纵向力的影响。这与论文图 5 的说法一致。

### 7.6 SIMPACK 等效弹性接触与 FASTSIM 的要点【SIMPACK 文档】

- **接触搜索**（力元 78）：在钢轨型面参考坐标的 y/z 平面内，找钢轨轮廓与车轮外廓的相交区。车轮外廓随摇头角而变，大摇头角时出现的"钩"被忽略。
- **等效弹性接触**：引用 [Vollebregt2011a]，即本文。
  - 每个连续的相交区换成一个等效椭圆，力与面积都与实际接触斑可比；
  - 等效压入量是与等效椭圆相配的合成值，再乘以 1/0.55；
  - 法向力可选 Hertz 公式 N = f(a, b, p_eqv, E*, ν)（推荐），或线性刚度 N = c·p_eqv；
  - 另加阻尼，按 d = d_ref·c/c_ref 随刚度缩放，c_ref = 5·10⁸ N/m；法向力限制为非负。
- **接触参考点**：取穿透截面积的形心。
- **接触坐标系**：x 沿钢轨，y 沿型面切向，z 为型面在参考点处的法向；车轮接触坐标系的 z 轴与之重合。
- **FASTSIM**：在椭圆内划 mx×my 网格，自旋极点在接触斑内时，在其附近沿横向加密；不计算 Mz（置零）。

### 7.7 module 1 的 SIMPACK 入口：VORtech 的用户子程序【CONTACT 文档】

源码中的 module 1 入口（`inp_spck`、`un_spck`、`read_simpack_profile`）在 SIMPACK 2021x 文档中没有宿主一侧的说明，CONTACT 自己的用户手册给出了交代：

- `doc/user-guide.tex` 第 1 章 Introduction（第 219–225 行）："Add-ons to GENSYS, NUCARS, SIMPACK Rail […], Universal Mechanism, and Vampire Pro […] have been realized and are provided on a commercial basis."
- SIMPACK Rail 一项引用两篇文献：E.A.H. Vollebregt, *User-subroutine for on-line integration of CONTACT in SIMPACK Rail*, Memo EV/M24.004, version 26.1, Vtech CMCC, 2026 年 6 月；以及 Vollebregt 2024，*Detailed contact geometry processing for 3D wheel and rail surfaces*（Railways 2024）。
- 手册的库接口一章有"SIMPACK's unit convention"一段：物体 1 为钢轨、物体 2 为车轮，z 轴指向钢轨；力取作用在车轮上的，相对位移和速度取钢轨相对车轮的。这对应源码中的 `un_spck`。手册还说明型面可以用 SIMPACK 的 .prr、.prw 格式。

也就是说，这条路径是 VORtech 自己提供的 SIMPACK 用户子程序，用于在线（积分回路内）集成，与 SIMPACK 的 RE 83 是两种产品。手册没有写用户子程序的输入格式和调用流程，这部分依据源码（3.3 节）。

SIMPACK 2021x 的官方产品 RE 83 则只在测量步中调用 CONTACT，做逐接触斑的非 Hertz 计算；论文中的 Hertz 模式在文档里不再出现。

## 8 论文算例 2 的复现

### 8.1 复现所用的输入

复现只用 SIMPACK 轮轨的标准结果，不需要 "Interface to Kalker Contact" 附加模块（RE 83）：SIMPACK 一侧给出轮对状态和逐接触斑的量，CONTACT 一侧的全部计算由 CONTACT-rs 完成。

### 8.2 SIMPACK 标准结果中的数据【SIMPACK 文档】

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

这些都是每个接触斑的一个个标量。CONTACT 求解非 Hertz 接触，需要的是潜在接触区网格上每个单元的未变形距离 h，是一个二维数组（例见 8.5 节）。h 只在 RE 83 内部计算（7.2 节），不在标准结果中。所以 CONTACT-rs 从 SIMPACK 的轮对状态出发，用 module 1 的几何处理计算 h 和蠕滑率，即层级 B 的路线。

这与论文的做法有两点不同：

- **几何**【推断】：论文中的 h 是 SIMPACK 沿公共法向求出的距离；这里是 module 1 自己的几何处理结果。
- **法向条件**：RE 83 可以按接触斑传入法向力（参数 5）。Fortran 的 module 1 只能给定轮对位置（N = 0），或给定每侧的竖向力、迭代轮对的 z（N = 1）。CONTACT-rs 为此增加了在 module 1 的接触斑几何上逐斑给定法向力的入口（第 5 节）。

### 8.3 参照数据

1. CONTACT 自带的官方算例（`examples/mbench_a22_*.inp` 及参考输出 `.ref_out`）：开源，可公开复现，作为仓库内的回归算例。左轮算例的重现见 8.5 节；
2. 按 `tools/fortran_ref` 的约定生成的 Fortran module 1 运行结果，例如在从 SIMPACK 导出的轮对状态上计算；
3. 从 SIMPACK 导出的 RE 79、RE 80：用于论文式的对比（等效弹性加 FASTSIM 对非 Hertz），不作为数值容差的依据。

### 8.4 module 1 的移植

这条路径用到的 module 1 功能：

- SIMPACK 型面（.prr、.prw）的读取与处理；
- 轮对的位置与运动学（侧滚、摇头、点头）；
- 接触搜索与多接触斑规则（A_SEP、D_SEP、D_COMB）；
- 平面接触（D = 2）的潜在接触区与 h；
- 由运动学求蠕滑率（F = 0）；
- 稳态滚动（T = 3，SteadyGS）；
- N = 1 时对轮对 z 的 Brent 迭代；
- 总力合成与坐标变换。

相关 Fortran 源码约 3.2 万行（`m_wr_*`、`m_profile`、`m_varprof`、`m_spline*`、`m_grids`、`m_markers`、`m_interp*`），CONTACT-rs 移植了其中这条路径用到的部分，分三步完成：

1. **接触斑重算**（[dossiers/wr_patch_replay.md](dossiers/wr_patch_replay.md)）：以 Fortran module 1 经库接口给出的逐接触斑数据为输入（`cntc_getpotcontact` 的网格、`cntc_getfielddata` 的 h、`cntc_getcreepages` 的蠕滑率），检验 module 3 求解器。42 个接触斑中 41 个单区域接触斑全部一致；合并子接触斑（IPLAN = 4）在第 3 步实现（LEDGER L-037）。
2. **型面与样条、放置与 h、接触搜索**（[dossiers/wr_profile.md](dossiers/wr_profile.md)、[wr_patch_geometry.md](dossiers/wr_patch_geometry.md)、[wr_contact_search.md](dossiers/wr_contact_search.md)）：在 166 个状态上，从型面文件与轮对状态出发，离散结果与库完全一致，h 相差不超过 2.3e-13 mm。
3. **求解、总力与轮对高度迭代**（[dossiers/wr_module1_solve.md](dossiers/wr_module1_solve.md)）：给定位置的求解（含合并子接触斑的加权相互作用）、总力，以及给定竖向力时对轮对高度的迭代。
   - 与库对照：166 个状态的 737 个迭代点，来源、分支和每次求解的计数全部相同，最终 z 相差不超过 7.4e-13 mm；
   - 与官方算例对照：mbench_a22 的 42 个工况全部在打印精度内。

### 8.5 示例：一个轮轨接触斑上的 h【运行】

**重现官方算例**：用本机基线构建运行 `examples/mbench_a22_left.inp`，21 个工况，约 0.6 s。计算输出与官方参考 `mbench_a22_left.ref_out` 逐行相同；不同的只有版本行（linux64 与 win64）、参考运行的线程数说明和末尾的计时表。

**取出 h**：把输入副本中第 11 个工况（横移 5 mm、摇头 12 mrad、竖向力 10 kN）的 MATFIL 由 1 改为 2，让它写出潜在接触区全部单元的结果。

- 潜在接触区共 49 × 43 = 2107 个单元，每个 0.2 mm × 0.2 mm，合 9.8 mm × 8.6 mm。
- 每个单元有一个 h，即该单元中心处两表面在未变形状态下的距离。本例 h 从 0（最近点）到 0.052 mm（角上）。
- 求得压入量 pen = 0.02232 mm。
  - 692 个单元接触，其上 h + un = pen，un 为弹性压缩，差值在 MAT 文件的六位有效数字之内；
  - 其余单元 h + un > pen，不接触。

这个二维数组就是 CONTACT 求解一个接触斑所需的几何输入：
- Hertz 情形下，它是二次函数 h = A·x² + B·y²；
- 轮轨情形下，它由型面和轮对位姿算出（module 1 中为 `m_wr_undefdist.f90` 的 `wr_ud_planar`），接触斑因此不必是椭圆。

### 8.6 SIMPACK 一侧：运行 RE_083 并导出数据【运行】

运行与导出的步骤由 `tools/simpack/run_re083.sh` 复现，需要 SIMPACK 2021x 及其示例模型 RE_083。

**模型**
- 模型：SIMPACK 2021x 的示例 RE_083，即 Manchester 基准 case 2-2，也是论文的算例 2（7.5 节）。
- 改动：复制一份，删去两个 Result Element 83（$RS_CONTACT_Right、$RS_CONTACT_Left，共 29 行）。其余不动。
- 许可：原模型要求 `kalkercontact_slv`、`wheelrail_slv`、`solver` 三项。删去 RE 83 后只要后两项（`simpack-slv --lic-requirements`）。

**运行**
- `simpack-slv --integration` 积分 0–220 s，按模型自带的测量设置，从 9 s 到 219 s 每 10 s 记一次，共 22 个准静态点。用时 3 s。
- 结果写入 .sbr 文件。

**导出**
- 用 Simpack Post 的 QSA 脚本导出，不需要 "MATLAB Result Export" 模块：`simpack-post -s tools/simpack/export_sbr.qs`。在 `QT_QPA_PLATFORM=offscreen` 下以无界面方式运行，遍历结果树，用通道的 `values` 写出全部标量通道。
- `tools/simpack/sbr_tables.py` 再整理成四张表：wheelset、pairs、patches、contact_inputs。
- 数值为单精度，约 7 位有效数字。Simpack Post 只处理单精度，见 SIMPACK 文档 "Solver Settings: Result File"。
- 整理后的三张表随示例发布在 `examples/paper_case2/data/`。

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

论文的三种 CONTACT 计算所需的 Hertz 模式、按接触斑给定法向力和磨耗输出，都已与库逐项对照（[dossiers/paper_case2_contact.md](dossiers/paper_case2_contact.md)）。在这 22 个状态上的复现结果见 8.7 节。

### 8.7 论文算例 2 的复现结果【运行】

**做法**
- 只算右轮，论文也只画右轮。轮对位姿、速度和竖向轮载取 SIMPACK 的值，型面用 RE_083 自带的 SIMPACK 版。
- 材料：G = 82031.25 N/mm²，即 E = 2.1e5 N/mm²、ν = 0.28；μ = 0.3。这组值经 combin_mater 组合后不变（L-051）。
- 驱动程序与画图脚本见示例 [examples/paper_case2](../../examples/paper_case2/)。运行后生成的 fig3–fig6 依次对应论文图 3–6，figure_data.csv 是图 3、图 5 的数值表。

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
- 两斑分别求解，不计相互的弹性影响。论文当年对两斑的处理方式（分斑、合并或另行裁切）原文没有说明。
- 作为对照，module 1 在自己的平衡高度上只给出一个接触斑编号，求得的承压区分成两块，分别为 483 和 2146 个单元。

**符号约定**（LEDGER L-052）：
- 右轮上，SIMPACK 导出的 νx、νy、φz 等于 CONTACT 输出约定的 cksi、ceta、cphi 取反；
- 导出的 Tx、Ty 与 CONTACT 的 Fx、Fy 同号，可直接比较；
- CONTACT 输出的面力作用在钢轨（物体 1）上（用户手册 6212–6213 行）。所以图 6 画的是取反后作用在车轮上的切应力，与论文同向。

**纵向蠕滑率的取点**【运行】【源码】：
- module 1 由运动学算出的 cksi 与 −νx 相差 6e-5 至 3e-4。
- 原因是取速度的点不同：module 1 在钢轨参考点上方 pen 处的车轮点上算刚体速度（m_wr_rigslip.f90:209-215），并用自己的参考速度。
- 按 SIMPACK 的取法重算，即在钢轨参考点上、用导出的参考速度，23 个斑与 −νx 相差不超过 7.3e-8。
- 所以论文式的比较（B、C）直接用 SIMPACK 的蠕滑率。

**与 Fortran 库的对照**【运行】。这 22 个状态的载荷、摇头角和轮缘接触超出了验收数据的范围，因此单独对照：
- A 与库的 module 1：离散结果和每次求解的计数全部相同；z 相差 8.8e-13 mm，N 相差 2.1e-7 N。
- C、CP 与库的 Hertz 模式：离散结果相同，逐单元压力相差在 1e-9 MPa 量级。

**两份独立实现**：示例中的驱动程序与另行独立编写的驱动程序，在 23 个斑上的 B、D 相差：
- 压入量不超过 0.002 µm，pmax 不超过 0.5 MPa；
- Fx 不超过 0.04 N，Fy 不超过 0.011 N；
- 给定压入量的 N 不超过 3.8 N。

最大差都出现在 y = 6.5 mm，那里网格放大过。

**与论文对照**。论文的数值取自对论文图的数字化。读数误差为：压入量 ±1.6 µm、最大压力 ±0.065 GPa、纵向力 ±0.16 kN、横向力 ±0.48 kN、法向力 ±1.8 kN。
- **几何**：module 1 的接触点与 SIMPACK 的 yw 最多相差 0.41 mm，y = 5 mm 除外。
- **图 3 右上**（给定法向力求压入量）：
  - non-Hertzian 21 点中 20 点在读数误差内，另一点是 y = 5 mm，差 8.3 µm；
  - Hertzian 与 SIMPACK 的等效压入量相差不超过 0.007 µm，与论文相同。
- **图 3 右下**（最大压力）：
  - non-Hertzian 21 点中 19 点在读数误差内；y = 5 mm 差 −0.99 GPa，y = 6.5 mm 差 +0.88 GPa。
  - 轮缘根部的峰压对网格位置很敏感：同一参考面上把网格横向平移半格，6.5 mm 的峰压从 3.15 GPa 变到 2.21 GPa。因此单点峰压的对比要结合网格位置来看。
- **图 5**（蠕滑力）：
  - non-Hertzian 的纵向力 21 点中 19 点在读数误差内；y = 5 mm 差 1.1 kN，8 mm 差 0.20 kN。横向力全部在误差内。
  - 轮缘段 CONTACT 的纵向力约 −13 kN，FASTSIM 约 −11.4 kN，与论文所说的自旋影响一致。
- **图 4**：
  - y = 1 mm 的粘滑区与论文同形；
  - y = 6.5 mm 的接触斑是一条斜带经窄桥接到 yw ≈ −41 mm 的窄条，与论文相同；
  - 横轴取 SIMPACK 参考点的 yw 加切向坐标。与论文图的比较表明，论文很可能也是这样标的【推断】。
- **图 6**（y = 1 mm）：
  - non-Hertzian 的最大切应力 367 N/mm²，论文的标尺为 370；滑移功密度的尖峰在 yw = −9.7 mm，论文约在 −9.55 mm。
  - Hertzian 的最大切应力 186 N/mm²，论文 FASTSIM 的标尺为 185。
  - 论文右图是 FASTSIM，这里以 CONTACT-rs Hertzian 代替，因为 SIMPACK 只导出 FASTSIM 的合力，没有逐单元的场。两侧磨耗峰之比，这里为 1.69（非 Hertz 对 Hertz），论文所说的约 3 倍是非 Hertz 对 FASTSIM，两者比的是不同的模型。
- **图 3 左上**（给定压入量求法向力）：
  - Hertzian 与 SIMPACK 的法向力相差不超过 8.5 N，与论文相同。
  - non-Hertzian 有 5 点在读数误差内。偏差最大的是 y = 1–2.5 mm（小 11–36 kN）、5.5 mm（小 107 kN）和 6.5 mm（小 51 kN）；轮缘段相差约 4 kN。
  - 论文这条绿线与右上图的绿线，在"同一接触斑、同一 h 与零点、相同输入"的假设下不能同时成立【推断】。例如 y = 5.5 mm，右上表明承载 79 kN 需要约 113 µm，左上却在约 65 µm 时给出约 138 kN，而法向力随压入量单调增加。原文没有给出两次计算各自所用的 h、网格和压入量零点。
  - CONTACT-rs 的 D 与 B 用同一组 h 和零点，两者自洽。
- **y = 5 mm**：这是两斑的过渡点，本次 SIMPACK 的数值与论文不同。压入量论文约 53.5 µm、本次 64.5 µm；纵向力论文约 −3.0 kN、本次 −1.9 kN。差别出在 SIMPACK 一侧，可能与 SIMPACK 版本、选斑方式或两斑的处理方式有关【推断】。
