# 规格：SIMPACK 型面的读取、处理与样条（module 1 第 2 步，任务 C9）

- 版本：v1.1，2026-12-07。v1 由 Claude 起草，交给用户的 Codex 线程实现（任务 C9）；v1.1 为 C9 验收后的附录，见文末。
- 第 2 步的拆分见第 6 节。
- 调研报告（只读参考，详细到行号）：contact_Assist 的 `orchestration/step2-survey/profiles.md`。另有 `contact_search.md`、`undefdist_creepage.md`，说明后续任务如何使用样条查询。
- Fortran 来源（只读，`/home/yaoyao/Documents/myProjects/CONTACT/src/`）：
  - 入口：`contact_addon.f90:2662-2757`（`cntc_setProfileInputFname`），`m_profile.f90:308-411`（`profile_setopt`），`m_varprof.f90:74-164,603-723`；
  - 解析：`m_profile.f90:986-1383`（`read_simpack_profile`），`m_readline.f90:450-642,729-844`；
  - 点集修改：`m_profile.f90:1294-1379,2154-2215,2296-2407,2538-2747`；
  - 检查与折点：`m_profile.f90:752-982`（`profile_finish_grid`），`:2986-3174`（折点），`:3178-3360`（自交）；
  - 弧长：`m_grids_sub.f90:20-263`，`m_interp_sub.f90:332-502`；
  - 样条构造：`m_spline_make.f90:632-783,976-1153`；
  - 样条求值与查询：`m_spline_def.f90:237-299`（截取）、`:579-584`（Horner）、`:936-1378`（`solve_cubic_newton`、按函数值反求 s）、`:1589-1833`（平移、旋转）；`m_spline_get.f90:206-307`（z 的极小值）；
  - 取样：`contact_addon.f90:4299-4730`（`cntc_getProfileValues`），其中采样位置见 `:4489-4566`，越界取 999 见 `:4570-4572`，itask 3 见 `:4654`；
  - 轨距点：`m_wr_profiles.f90:226-398`（`find_gauge_meas_pt`）。

## 1 范围

把 SIMPACK 型面文件（钢轨 `.prr`、车轮 `.prw`）变成 CONTACT 内部的型面：清理后的节点、弧长参数、按折点分段的插值三次样条。另实现后续任务要用的样条查询，并以轨距点作为它们的检验。

**范围内**：
- SIMPACK 文件的解析和选项，见 2.1 节；
- 点集修改：去重、zig-zag、平移、旋转报错、y 截断、z 截断、镜像、单位换算、反序（含自动判定）、整体顺序检查；
- 网格检查：自交、顺序、长度；
- 折点检测；
- 弧长，含大角修正与 y = 0 处的零点平移；
- 插值样条：λ = 0、ismooth = 0，各段为两端二阶导数为零的自然三次样条；
- 求值语义：段号、外推、越界值；
- 与 `cntc_getProfileValues` 相同的采样位置（isampl = −1、0、1、k ≥ 2）；
- 样条查询：
  - z(s) 的极小值；
  - 按 y 或 z 的给定值反求 s，用 `solve_cubic_newton`，必须照搬；
  - 截取、平移、旋转；
- 轨距点 `find_gauge_meas_pt`。

**不在范围内**：
- 平滑样条（λ > 0，或 ismooth = 1、2）：返回 `ProfileError::NotSupported`；
- 其它文件格式（Miniprof、两列 ASCII）、可变型面（slcs/slcw）、`cntc_setProfileInputValues`；
- 偏差检查：Fortran 只打印告警，不改数值；
- 俯视图（`spline_add_topview`）：属于 C10；
- 钢轨、车轮的放置标记：属于 C10；
- 调试打印。

## 2 公共 API（契约）

新增两个模块：`spline`，与型面无关的分段三次样条；`profile`，型面的读取与处理。名称可以微调，但下列功能必须公开，供验收测试调用。

```rust
pub mod spline {
    /// 分段三次样条 y(s)、z(s)，共用参数 s。第 k 段：f = ((a3·t + a2)·t + a1)·t + a0，t = s − s_k
    /// （m_spline.f90:107-155，m_spline_def.f90:579-584）。
    pub struct Spline2 { /* s、ay、az 等，字段自定 */ }
    impl Spline2 {
        /// 节点参数 s（升序）。
        pub fn s(&self) -> &[f64];
        /// 求值。段号与外推按 Fortran：s < s_1 或 s > s_n 时外推；
        /// 不给 exterval 时函数值取端点值，一阶导数取端点斜率，高阶导数为零；
        /// 给了 exterval 时函数值和各阶导数都返回 exterval。
        pub fn eval(&self, s: f64, exterval: Option<f64>) -> SplinePoint;
        /// 每个节点一组系数 [a0, a1, a2, a3]，分别对应 y(s) 与 z(s)；末节点的系数按 m_spline_make.f90:773-781。
        pub fn coefficients(&self) -> (&[[f64; 4]], &[[f64; 4]]);
    }
    /// y、z 及其对 s 的一、二阶导数。
    pub struct SplinePoint { pub y: f64, pub z: f64, pub dy: f64, pub dz: f64, pub d2y: f64, pub d2z: f64 }
}

pub mod profile {
    #[derive(Clone, Copy, Debug, PartialEq, Eq)]
    pub enum ProfileKind { Rail, Wheel }

    /// 对应 cntc_setProfileInputFname 的 iparam、rparam（m_profile.f90:308-411，缺省值见 2.1 节）。
    #[derive(Clone, Debug, PartialEq)]
    pub struct ProfileOptions {
        /// iparam(1)：None 表示按扩展名判定
        pub kind: Option<ProfileKind>,
        pub mirror_y: i32,
        pub mirror_z: i32,
        /// iparam(6)：只支持 0
        pub smoothing_method: i32,
        /// rparam(1) sclfac
        pub scale: f64,
        /// rparam(2) λ：只支持 0
        pub smooth: f64,
        pub max_omit: f64,
        pub zigzag_threshold: f64,
        pub kink_high: f64,
        pub kink_low: f64,
        pub kink_width: f64,
    }
    impl Default for ProfileOptions { /* 2.1 节的缺省值 */ }

    /// 处理后的型面，型面坐标、右侧视图：y 指向线路外侧，z 向下，单位 mm。
    /// 钢轨的 y 沿 s 递增，车轮的 y 沿 s 递减。
    pub struct Profile {
        pub kind: ProfileKind,
        /// 处理后的节点
        pub y: Vec<f64>,
        pub z: Vec<f64>,
        /// 弧长参数，已平移，使 y = 0 处 s = 0
        pub s: Vec<f64>,
        /// 分段点（0 起的下标），首项为 0，末项为 n−1
        pub sections: Vec<usize>,
        pub spline: spline::Spline2,
        /* 其它字段自定 */
    }

    impl Profile {
        /// cntc_getProfileValues 的采样位置（contact_addon.f90:4489-4566）。
        pub fn sample_positions(&self, isampl: i32, ds_out: f64) -> Vec<f64>;
        /// itask 1 的值：样条在 s 处的 (y, z)，越界取 999（contact_addon.f90:4570-4572）。
        pub fn values_at(&self, s: f64) -> (f64, f64);
        /// itask 5 的值：atan2(dz/ds, dy/ds)，语义同库。
        pub fn inclination_at(&self, s: f64) -> f64;
    }

    /// 读文件并处理。kind 为 None 时按扩展名判定（不区分大小写，按前缀匹配）。
    pub fn read_simpack_file(path: &std::path::Path, opts: &ProfileOptions) -> Result<Profile, ProfileError>;
    /// 同上，输入为文件内容。
    pub fn parse_simpack(text: &str, kind: ProfileKind, opts: &ProfileOptions) -> Result<Profile, ProfileError>;

    /// 钢轨的轨距点（m_wr_profiles.f90:226-398）：cant 为超高角（rad），gauge_height 为量规高度（mm，须 > 0）。
    pub fn gauge_point(rail: &Profile, gauge_height: f64, cant: f64) -> Result<GaugePoint, ProfileError>;
    /// ygauge0：z = zmin + gauge_height 处的 y；ygauge1：范围内最内侧点的 y；zgauge1：该点的 z；zmin：样条极小值
    pub struct GaugePoint { pub y_gauge0: f64, pub y_gauge1: f64, pub z_gauge1: f64, pub z_min: f64 }

    /// 错误。code() 返回 Fortran 型面错误码，即 cntc_getProfileValues 的 itask = −1 返回的第 2 个值：
    /// 100、101、102、111、112、113、121、182、211、212、221、222、241、242、323 等。
    pub enum ProfileError { /* 变体自定 */ }
    impl ProfileError { pub fn code(&self) -> i32; }
}
```

`cntc_getProfileValues` 的 itask = 3 返回 [ygauge0, ygauge1, sgn·(G/2 − ygauge0) + dy, dz − zmin, zgauge1, gauge_height + zmin]，顺序与函数头注释不同。验收由 `GaugePoint` 按右侧、dy = dz = 0 组装出这 6 个值，G = 1435。

### 2.1 选项缺省值（m_profile.f90:183-202,344-403）

| 字段 | 缺省 | 规则 |
|---|---|---|
| mirror_y、mirror_z | 0 | 与文件中的 mirror.y、mirror.z 相加等于 1 时才镜像；和 ≥ 2 时只告警，不镜像 |
| smoothing_method | 0 | 只支持 0 |
| scale | 1 | ≤ 5e-4 时改用单位约定的长度系数，本库为 mm，即 1。5e-4 是单精度字面量，比较时取 `5e-4_f32 as f64` |
| smooth | 0 | 取 max(0, λ)；λ > 0 返回 NotSupported |
| max_omit | 0.5 | 只保存，C10 使用 |
| zigzag_threshold | 150°（5π/6） | 用户给值时取 max(π/4, v) |
| kink_high | 30°（π/6） | |
| kink_low | kink_high/5 | |
| kink_width | 2 mm | 缺省值不乘单位系数 |

## 3 必须照搬的细节

1. **单位换算按二进制行为**【运行】：
   - 节点值等于 ((sclfac·1000)·v)·(1/units.len.f)，倒数先单独算出；
   - 实测 MBench 钢轨 990/990、车轮 798/798 个坐标与 (1000·v)·0.001 逐位相同；按源码写法 (…)/units.len.f 只有 830/990、688/798 相同；
   - 原因是 ifx 在 -O3 下把除以 1000 改成了乘以倒数（以二进制为准，LEDGER L-038）；
   - 缩放发生在镜像之后、反序之前，与源码顺序一致。
2. **去重阈值**：
   - 文件中有 point.dist.min 键时，取 max(1e-6, v)；没有该键时为 1e-4；
   - 单位是文件单位，在缩放之前比较；
   - 与"上一个保留点"比较距离平方，第一个点总是保留。
3. **zig-zag**：段倾角只用原始点算一次；两次转角都超过阈值时，把两点换成其平均，并跳过下一段；末端边界的行为照搬源码（见调研 3.3 节第 2 条）。
4. **折点**：照搬 `profile_find_kinks` 的邻点窗口规则（到第一个距离 ≥ kink_width 的点为止，该点本身不检查）、"相隔一个点补一个分段点"的规则，以及最多 99 个分段点的上限。
5. **弧长**：
   - 段长用 sqrt(Δy² + Δz²)，不用 hypot；
   - 大角修正只在同一分段内判定（相邻段夹角余弦 < 0.5）；
   - 零点 s0 的插值和"离原点最近的点"规则照搬，距离相同时取最后一个；
   - 累加顺序照搬。
6. **样条**：
   - 三对角方程用 LDLᵀ 分解，运算顺序照搬；
   - 段末点的系数按 `m_spline_make.f90:773-781` 设置；
   - 分段点属于前后两段，后一段的系数覆盖该点；
   - 只有 2 个点的段退化为直线；
   - h ≤ 0 时 Fortran 调 abort_run，这里改为返回错误。这是有意的偏离，需在报告中注明。
7. **求值**：
   - 段号：s == s_n 时取最后一段；内部节点处取右侧一段；
   - 最后一个节点用上一段多项式在 t = h 处求值。
8. **Newton 反求 s**：`solve_cubic_newton` 的初值、首步不越过拐点、步长上限 (s4 − s0)·2^iter、tol_f = 1e-8、maxit = 50、tiny = 1e-10，以及越界时取 s_1 − 1e-9 或 s_n + 1e-9，全部照搬。
9. **解析**：
   - 注释符为 `!` 和 `%`；
   - `adjustl` 只去前导空格，不去 TAB；
   - 在引号外第一个 `=` 处切分；
   - 任何一行原文中出现子串 `spline.end` 即停止读取，注释里的也算；
   - 每行最多 256 个字符；
   - header 段的值必须正好一个数；
   - point 段每行 1–3 个数，第 3 列是权重，不使用；
   - 错误码见调研 3.2 节。
10. **错误码映射**：每种失败都要映射到 Fortran 的码。合成数据覆盖了 100、112、182、211、212、241、323。I/O 失败返回 Fortran 的 iostat 一类正数，具体值不要求一致，但须为正。

## 4 验收（Claude 编写，`tests/wr_profile_acceptance.rs`，验收时加入）

**数据**：`tests/data/wr_profile/`，由 `tools/fortran_ref/gen_profile_golden.py` 生成。
- `cases.csv`：每个算例的文件、选项、库返回的错误码和节点数；
- `samples.csv`：节点及采样点上的 s、y、z、倾角；
- `gauge.csv`：钢轨的 itask 3；
- `profiles/`：合成的 SIMPACK 文件；
- MBench 两个文件直接取自 `CONTACT/examples/`。

**判据**：

| 编号 | 内容 | 判据 |
|---|---|---|
| T-PF1 | MBench 节点 | y、z 逐位相同；s、倾角以逐位相同为目标，暂定 ≤ 16 ulp（以 max\|s\| 和 π 计）。倾角在 ±π 处按 2π 折回比较 |
| T-PF2 | MBench 采样（isampl = 2，以及 isampl = 1、ds_out = 0.5） | 采样位置 s 逐位相同；y、z、倾角暂定 ≤ 16 ulp（以坐标量级计） |
| T-PF3 | 合成算例 | 错误码相同；成功的算例节点数相同，并满足 T-PF1、T-PF2 |
| T-PF4 | 轨距点 | 6 个值暂定 ≤ 16 ulp |
| T-PF5 | 独立检查，不依赖 Fortran | 节点处插值准确；分段内部节点处一、二阶导数连续（到舍入）；分段两端二阶导数为零；无大角修正时 s 的差等于弦长；平移、缩放、截断的合成算例与基准算例的关系成立 |

**容差依据**：除 Newton 外没有迭代，Newton 也照搬，运算顺序与 Fortran 相同，所以预期逐位相同或只差几个 ulp。"16 ulp"是暂定值，按 [README](../README.md#容差) 的 T1，交付后用实测标定。

## 5 交付要求

- 只修改 `src/`；验收测试由 Claude 在验收时加入。
- 每个公开项写中文 rustdoc，注明对应的 Fortran 位置。
- 有意的偏离（abort_run 改为返回错误等）逐条写进报告的 `deviations_from_spec`。

## 6 第 2 步的拆分（供参考，不属于 C9）

| 任务 | 内容 | 对照 |
|---|---|---|
| C9 | 型面与样条（本规格） | `cntc_getProfileValues`，不需要 calculate |
| C10 | 标记与放置；以 Fortran 给出的接触参考点和网格为输入，计算 h 和蠕滑率 | 在 N = 1 收敛的 z 上改用 N = 0 重算：`cntc_getFieldData(h)`、`getPenetration`、`getCreepages`、`getParameters(1)`、`getContactLocation` |
| C11 | 接触搜索：轨迹、间隙、嵌入区、合并与转角、参考点、潜在接触区、俯视图 | `getContactLocation`、`getPotContact`、`getNumContactPatches`；x_locate ≥ 2 时的 `dump_gap1d.m` |

已证实：在 N = 1 收敛的 z 上改用 N = 0 重算，几何量与 N = 1 的最后一次求值逐位相同。`getContactLocation` 中只有第 15、17 项不同，它们是求解后的压力中心【运行】。

## 附录 v1.1（C9 验收后，2026-12-07）

1. **更正 3 节第 9 条中的 `spline.end` 规则**：
   - `getnonemptyline` 先跳过空行和只有注释的行（m_readline.f90:818-836）；
   - 只有剩下的行的原文中出现子串 `spline.end`，才结束读取（m_profile.f90:1267-1270），这包括这些行的尾注释。

   v1 写成"注释里的也算"，把只有注释的行也算了进去，与 Fortran 不符。新增两个合成算例锁定这条规则：
   - `rail_comment_end`：数据中间夹一行只有注释的 `! spline.end`，库照常读完，得 125 个节点；
   - `rail_trailing_end`：第 31 个数据行带尾注释 `! spline.end`，库读完该行即停，得 31 个节点。

   C9 交付的实现在前者上停在第 10 个点，由任务 C9b 修正。
2. **标定后的容差**【运行】：
   - 节点、弧长 s、采样位置与采样值、轨距点：逐位相同。C9 实测全部 0 ulp。
   - 倾角：≤ 2 ulp(π)。
     - 依据：Rust 用标准库的 atan2，库用 Intel SVML 的 atan2；同一对导数下，两者的结果实测相差不超过 2 ulp（按角度自身计）。
     - Codex 用同一组导数分别调用系统 atan2 和 SVML，逐一复现了两边的全部 5908 个角度。
     - 实测最大 0.6 ulp(π)。
3. **T-PF5 的判据**：
   - 斜率连续性：|Δ| ≤ 16ε·(|f|max/h + |a1|)，h 取节点两侧两段中较短的一段。依据：a1 = Δf/h − …，舍入约为 ε·|f|/h，节点两侧的斜率分别由各自的段算出；UIC60 末端 h = 1.9e-5 mm，实测残差 3.8e-10。v1.1 初稿只用了左段长度，C9b 指出 rail_close_key0 的右段只有 5e-5 mm，生产库的系数同样超限，判据随之更正。
   - 曲率连续性：≤ 1e-12·max|2a2|，实测不超过 1.2e-16。
   - 分段两端二阶导数为零。
   - 整体顺序按库的规则：钢轨 y(1) < y(n)，车轮 y(1) > y(n)；MBench 型面另外严格单调。
   - 合成算例的预期按实际构造更正：插入段与粗化钢轨衔接处另有折点。
4. **接受的偏离**（C9 报告）：
   - abort_run 一律改为返回错误；没有库错误码的 Rust 错误用 −1；
   - L-039：Newton 二次分支未给 df_ds 赋值，Rust 取多项式导数；
   - L-040：短型面的平均走向未赋值，Rust 用 22 点窗口；
   - 码 121 在已知种类上不会单独返回，库同样如此。
