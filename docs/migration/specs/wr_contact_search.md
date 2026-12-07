# 规格：轮轨接触搜索（module 1 第 2 步，任务 C11）

- 版本：v1.1，2026-12-07。v1 由 Claude 起草，交给用户的 Codex 线程实现（任务 C11）；v1.1 为验收后的附录，见文末。
- 决策：D-026。依赖 C9（`spline`、`profile`）与 C10（`wheelrail`），见 [wr_profile.md](wr_profile.md)、[wr_patch_geometry.md](wr_patch_geometry.md)。
- 调研报告（只读参考，**主要依据**，详细到行号和公式）：contact_Assist 的 `orchestration/step2-survey/contact_search.md`。
- Fortran 来源（只读，`/home/yaoyao/Documents/myProjects/CONTACT/src/`）：
  - 编排：`m_wr_solvecp.f90:40-182`（`wr_contact_pos`）、`:287-374`（`wr_setup_cp` 的几何部分）、`:519-585`（IPLAN=4）；
  - 搜索：`m_wr_locatecp.f90:53-162`（`wr_locatecp`）、`:301-480`（`locate_patches`）、`:484-617`（`complete_patches`）、`:1583-1940`（`compute_wr_locus`）、`:2532-2919`（`locate_interpen_1d`）、`:3275-3420`（x 向长度、加权中心）、`:3593-4168`（排序、合并、转角）、`:4172-4316`（`set_cpatch_reference`）、`:4354-4548`（`set_planar_potcon`）、`:4993-5107`（曲率 v2）、`:5111-5428`（抛物线拟合、局部极小、下标范围）、`:5663-5790`（`prw_determine_foldback`）；
  - 样条：`m_spline_make.f90:435-519`（`spline_add_topview`）、`m_spline_def.f90:1165-1378`（按可见段反求）；
  - 平面形状：`m_gridfunc.f90:494-538`（`eldiv_cpatches`）、`m_sdis.f90:466-473`。

## 1 目的与范围

给定型面、放置（C10 的 `place`）、轮对状态（含 z）与搜索参数，求出全部接触斑：接触参考点、接触角、钢轨与车轮上的弧长、潜在接触区网格；子接触斑合并时还要给出子接触斑与平面形状（xylim、facsep）。这一步之后，C10 的 `patch_geometry` 即可从型面与轮对状态一路算到逐单元的 h，不再需要 Fortran 提供参考点和网格。

**范围**：D=2 平面接触，等截面钢轨（.prr），非可变型面车轮（.prw），非滚轮，T=3（mpot ≡ mref），P=2，N=0 的一次几何计算（含只在 N=0 时进行的垂向包围盒检查，`m_wr_locatecp.f90:2452`），x_locate 的调试输出不实现。需要实现的分支见调研报告第 1.4、3.1、4 节。

**不在范围**：
- z 的迭代（N=1 的 Brent 法）与 N=1 第一次调用（R=3）的特殊处理：第 3 步；
- 新旧接触斑的对应与热启动（`wr_connect_cps`、`wr_update_allcps`）：P=2、I=0 时没有作用，不实现；
- 共形接触、可变型面、滚轮、斜视向、暴力搜索、超网格、钢轨变形、曲率 v1；
- 求解。

近失接触斑（near miss，最多 2 个）要算出并单独返回：它们不进入潜在接触区，但第 3 步的 z 迭代要用到。库接口看不到它们，本任务只做内部一致性检查。

## 2 公共 API（契约）

在 `wheelrail` 中新增（名称可微调，以下功能须公开）：

```rust
/// cntc_setPotContact（ipotcn = −1）的参数与搜索设置。
pub struct SearchParams {
    pub dx: f64, pub ds: f64, pub a_sep: f64, pub d_sep: f64, pub d_comb: f64,
    /// 缺省 2·d_sep − d_comb
    pub d_turn: Option<f64>,
    /// 缺省 −1（关闭近失扩展）
    pub g_miss: f64,
    /// 缺省 20000
    pub npot_max: usize,
}

/// 一个真实接触斑。
pub struct ContactPatch {
    /// 接触参考点与潜在接触区网格，按库的输出约定，可直接交给 C10 的 patch_geometry
    pub frame: PatchFrame,
    /// 参考点在钢轨型面、车轮型面上的弧长（搜索阶段保存的原值）
    pub s_rail: f64,
    pub s_wheel: f64,
    /// 子接触斑合并时（nsub > 1）的平面形状；否则为 None（IPLAN = 1）
    pub planform: Option<Planform>,
    /// 其它字段自定：gap_min、曲率 a1、b1、totgap、子接触斑 xyzlim 等
}

/// IPLAN = 4 的平面形状：各子接触斑在 (x, sp) 上的矩形与相互作用系数。
pub struct Planform { pub xylim: Vec<[f64; 4]>, pub facsep: Vec<Vec<f64>> }

pub struct SearchResult {
    /// 真实接触斑，顺序同库的编号（从线路外侧到轨道中心）
    pub patches: Vec<ContactPatch>,
    /// 近失接触斑
    pub near_misses: Vec<NearMiss>,
    pub has_overlap: bool,
    pub gap_min: f64,
}

pub fn contact_search(placement: &Placement, side: Side, rail: &profile::Profile, wheel: &profile::Profile,
                      wheelset: &WheelsetParams, state: &WheelsetState, params: &SearchParams)
                      -> Result<SearchResult, GeometryError>;

/// 平面形状掩码（m_gridfunc.f90:494-538 的 eldiv_cpatches）：true 表示单元在某个子接触斑的矩形内，
/// 可以接触；按库的输出约定排列（x 最快，左轮按行倒序）。
pub fn planform_mask(frame: &PatchFrame, planform: &Planform, side: Side) -> Vec<bool>;
```

另须提供从 `ContactPatch` 计算 h 与蠕滑率的入口，用搜索保存的 `s_rail`，不再走 C10 偏离第 1 条的补充校正。C10 的现有接口和行为保持不变，`tests/wr_patch_geometry_acceptance.rs` 必须照样通过。

## 3 必须照搬的细节（摘自调研第 7 节，详见报告）

1. 旋转按列存放；`marker_roll` 右乘、`marker_rotate` 左乘；角度用 asin 提取。
2. 镜像：内部右侧视图，输出按库的约定。
3. 型面朝向：钢轨的 y 沿 s 递增，车轮递减；轨迹样条以车轮弧长为参数。
4. 样条反求：钢轨用俯视图（可见段 → 单值段 → 段），轨迹样条不用；越界规则（常数外推、−888、999）照搬。
5. Newton 细节同 C9。
6. 局部极小：南侧用 ≤、北侧用 <；平台阈值 1e-6；idmin 取第一个最小值。
7. 近失接触斑：最多 2 个；gap_min 可能被强制为 1e-10；不参加合并与转角，但参加排序、参考点与潜在接触区的计算。
8. 嵌入区：加权中心只用 0.5/R0，不乘 cos_a；长度计算乘 cos_a；端点外推规则照搬。
9. 合并：用严格的 `>`；两遍；被吸收的接触斑移到列表末尾；wgt_zgap 不更新；f_sep 由子接触斑包围盒的距离求出，指数 0.8。
10. 转角：只看相邻的一对，距离不含 x，用原始角，增量可累加。
11. 参考点：y_ref 是先求 s 再求 y 的往返值；z 取型面值；接触角离 ±π/2 不足 0.001 时推开。
12. 潜在接触区：floor/ceiling 各外扩一格再加半格；xl 由减法重新算出；mx、my 用 nint；npot 超限时加粗网格。
13. 副作用：第一次求车轮参考弧长时，Fortran 会给车轮样条加俯视图并插入断点（持久的修改）。Rust 中不得修改调用方传入的型面，应在内部副本上复现同样的结果。
14. abort_run 一律改为返回错误。

## 4 验收（Claude 编写，`tests/wr_contact_search_acceptance.rs`，验收时加入）

**数据**：由 `tools/fortran_ref/gen_wr_geometry_golden.py` 生成，格式与 C10 相同，`states.csv` 另记 dx、ds、a_sep、d_sep、d_comb。

| 数据组 | 状态 | 仓库内子集 | 完整数据（contact_Assist `runs/`） |
|---|---|---|---|
| mbench | Manchester A-2.2，42 个 | `tests/data/wr_geometry/`：L11、R11、R14、R21 | `wr_geometry_full/` |
| sweep | 偏航为零，y = −8 至 12 mm，两侧，共 82 个；±5 mm 处有合并的子接触斑 | `tests/data/wr_search/sweep/`：R5.0、L-5.0、R10.0 | `wr_search_full/sweep/` |
| sep | 右轮，y = 3 至 8 mm，偏航 0 或 0.0024·y，d_sep = 2、d_comb = 1；有分离的两个接触斑 | `tests/data/wr_search/sep/`：S5.00a、S6.50b | `wr_search_full/sep/` |

| 编号 | 内容 | 判据（暂定，交付后按实测标定） |
|---|---|---|
| T-S1 | 离散结果：接触斑数；各接触斑网格的 mx、my；是否有平面形状；平面形状掩码与库中 h = 1e30 的单元逐一相同 | 完全相同 |
| T-S2 | 接触参考点：getContactLocation 第 1–4 项；网格起点 xc1、yc1 与步长 dx、dy | ≤ 1e-12 mm 或 rad |
| T-S3 | 端到端：Rust 搜索得到的接触斑交给 C10，求出的 h（跳过 1e30 单元）、pen 与蠕滑率 | 同 C10 附录 v1.1 的判据 |
| T-S4 | 独立检查：参考点在钢轨表面上；接触斑按 y 从外侧到中心排列；左右镜像（sweep 中 R(y) 与 L(−y) 的接触斑数、网格、h 互为镜像） | 镜像逐位相同；其余按舍入 |

**容差依据**（暂定）：离散决策必须完全一致，否则先找到第一个分歧点。连续量在决策相同时，误差来自三角函数和 Newton 停止条件的舍入，预计与 C10 同量级。交付后按实测标定。

## 5 交付要求

- 只修改 `src/`；验收测试由 Claude 在验收时加入。
- C9、C10 的验收测试必须照样通过。
- 每个公开项写中文 rustdoc，注明 Fortran 位置。
- 有意的偏离逐条写进报告的 `deviations_from_spec`。

## 附录 v1.1（C11 验收后，2026-12-07）

1. **标定后的判据**【运行】。实测值取自完整数据：166 个状态、169 个真实接触斑、315,786 个单元。

   | 编号 | 判据 | 实测最大 |
   |---|---|---|
   | T-S1 | 完全相同，不变 | 接触斑数、网格大小、平面形状及其掩码全部相同 |
   | T-S2 | ≤ 5e-12 mm 或 rad（原为 1e-12），与 C10 的 T-H2 相同 | 2.7e-12，出现在 S6.50b（有偏航、分离成两个接触斑） |
   | T-S3 | 端到端从 ContactPatch 出发，h 含 1e30 标记逐一相同；h、pen ≤ 1e-12 mm；veloc、cksi、ceta 同 C10；cphi ≤ 2e-15 rad/mm（原为 1e-16） | h 2.3e-13、pen 3.4e-13；cphi 4.4e-16 |
   | T-S4 | 不变 | 33 对镜像，71,899 个 h 逐位相同 |

2. **误差来源**（Codex 对照，Claude 复核了量级）：
   - C10 放置中轮对旋转矩阵的三角函数，与库的 Intel 向量化 sin/cos 相差不到 4.4e-16，经间隙函数、加权中心与接触角放大。
   - 只把轮对旋转矩阵换成库算出的那一个，其余照旧，三组数据的全部连续量都回到 v1 判据之内：sep 组的参考点逐位相同，mbench 组最大 8.4e-13。
   - cphi 的标定依据：参考角由 Rust 自己求出，误差约 2e-13 rad，按 vpitch·Δδ/veloc 传到 cphi，约 5e-16。C10 的 1e-16 以库的参考角为输入，不适用于这里。
3. **接受的偏离**：
   - 局部极小超过 1000 个时，Fortran 继续计数而不保存下标，Rust 返回错误；
   - npot_max = 100 且两个方向恰为 10 格时 Fortran 无法再加粗网格，Rust 返回错误；
   - 三点抛物线拟合的二次项为零时，Fortran 除以零，Rust 保留当前采样点（前两条与第三条见 LEDGER L-041）；
   - abort_run 一律改为返回错误。
   - 俯视图与插入的断点只作用于本次搜索持有的型面副本，不修改调用方的型面。
