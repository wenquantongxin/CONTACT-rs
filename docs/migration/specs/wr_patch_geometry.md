# 规格：轮轨放置、未变形距离 h 与蠕滑率（module 1 第 2 步，任务 C10）

- 版本：v1.1，2026-12-07。v1 由 Claude 起草，交给用户的 Codex 线程实现（任务 C10）；v1.1 为验收后的附录，见文末。
- 决策：D-026。依赖 C9（`spline`、`profile`，见 [wr_profile.md](wr_profile.md) v1.1）。
- 调研报告（只读参考，详细到行号）：contact_Assist 的 `orchestration/step2-survey/`：
  - `undefdist_creepage.md`：h 与蠕滑率，**主要依据**；
  - `contact_search.md` 第 2 节：标记、旋转与镜像；第 4.1 节：钢轨放置；第 5 节：库接口的输出约定。
- Fortran 来源（只读，`/home/yaoyao/Documents/myProjects/CONTACT/src/`）：
  - 标记：`m_markers.f90`（旋转 :786-873，组合与变换 :1192-1425，角度提取 :1002-1055）；
  - 放置：`m_wr_profiles.f90:22-222`（钢轨、车轮、轮对标记；轨距点已由 C9 实现）；
  - h：`m_wr_undefdist.f90:25-735`（`wr_ud_planar`，只走平面接触、等截面钢轨、非可变型面车轮的分支），`m_grids.f90:1089-1155,1230-1252`（旋转体、切片），`m_interp_gf.f90:232-319`、`m_interp_sub.f90:506-1238`（曲线网格到均匀网格的双线性插值）；
  - 蠕滑率：`m_wr_rigslip.f90:67-428`（`wr_creep_cref`，T=3、非滚轮）；
  - 输出约定：`contact_addon.f90:4828-5013`（getContactLocation）、`:5174-5217`（getPotContact）、`:5254-5301`（getCreepages）、`:5762-5872`（getFieldData）、`:4202-4213`（getParameters itask 1）。

## 1 目的与范围

给定轮对状态、型面、轨道与轮对尺寸，以及**接触参考点与潜在接触区网格**（本任务取自 Fortran 库，C11 移植接触搜索后改由 Rust 自己算），计算：
1. 放置标记：钢轨、车轮（在轮对中）、轮对（在轨道中）；
2. 接触参考点在钢轨、车轮、轮对、潜在接触区坐标中的位置与角度（getContactLocation 的几何项）；
3. 网格上逐单元的未变形距离 h 与压入量 pen = −hmin（`wr_ud_planar`）；
4. veloc、χ、dq 与 cksi、ceta、cphi（`wr_creep_cref`）。

**范围**：平面接触（D=2）、T=3、等截面钢轨（.prr）、非可变型面车轮（.prw）、非滚轮（C1 = 0 左、1 右）、gauge_height > 0、超高和钢轨偏差可为零或给定、轮对柔性与钢轨速度为零、轨道曲率为零。

**不在范围**：接触搜索（C11）；IPLAN=4 的平面形状掩码（第 3 步）；z 的迭代（第 3 步）；共形接触、可变型面、滚轮、俯视图（C11）。

## 2 公共 API（契约）

新增模块 `wheelrail`（名称可微调，以下功能须公开）：

```rust
pub mod wheelrail {
    /// 三维向量、按列存放的旋转矩阵、标记（原点 + 旋转），以及 2glob、2loc、transpose、Rx/Ry/Rz、
    /// 以及 roll()/yaw()/pitch() 的角度提取，语义照搬 m_markers.f90。
    pub mod marker { /* Vec3, RotMat, Marker ... */ }

    #[derive(Clone, Copy, Debug, PartialEq, Eq)]
    pub enum Side { Left, Right }   // C1 = 0、1；sgn = −1、+1

    /// 轨道尺寸（ztrack = 3 的子集）与钢轨偏差。
    pub struct TrackParams { pub gauge_height: f64, pub track_gauge: f64, pub cant: f64,
                             pub rail_dy: f64, pub rail_dz: f64, pub rail_roll: f64 }
    /// 轮对尺寸（ewheel = 3）。
    pub struct WheelsetParams { pub flange_back_dist: f64, pub flange_back_pos: f64, pub nominal_radius: f64 }
    /// 轮对位置与速度（ewheel = 2，均为 CONTACT 单位 mm、rad、mm/s、rad/s）。
    pub struct WheelsetState { pub s: f64, pub y: f64, pub z: f64, pub roll: f64, pub yaw: f64, pub pitch: f64,
                               pub vs: f64, pub vy: f64, pub vz: f64, pub vroll: f64, pub vyaw: f64, pub vpitch: f64 }

    /// 放置结果（内部右侧视图）。
    pub struct Placement { /* 钢轨标记、车轮在轮对中的标记、轮对在轨道中的标记等 */ }
    pub fn place(side: Side, rail: &profile::Profile, wheel: &profile::Profile, track: &TrackParams,
                 wheelset: &WheelsetParams, state: &WheelsetState) -> Result<Placement, GeometryError>;

    /// 接触参考点与潜在接触区网格，采用库的**输出约定**（左轮已镜像回来）：
    /// x、y、z、delta 即 getContactLocation 的第 1–4 项；mx、my、xc1、yc1、dx、dy 即 getPotContact。
    pub struct PatchFrame { pub x: f64, pub y: f64, pub z: f64, pub delta: f64,
                            pub mx: usize, pub my: usize, pub xc1: f64, pub yc1: f64, pub dx: f64, pub dy: f64 }

    /// getContactLocation 的 43 个值中属于几何的部分（第 1–14、21–28、30–38、40–43 项），
    /// 采用库的输出约定；其余项（压力中心、钢轨变形、未赋值项）填 NaN。
    pub fn contact_location(placement: &Placement, side: Side, rail: &profile::Profile,
                            wheel: &profile::Profile, frame: &PatchFrame) -> Result<[f64; 43], GeometryError>;

    /// 逐单元 h（库的输出约定：x 最快；左轮按行倒序）、pen 与蠕滑率（左轮的 ceta、cphi 按库变号）。
    pub struct PatchGeometry { pub h: Vec<f64>, pub pen: f64, pub veloc: f64, pub chi: f64, pub dq: f64,
                               pub cksi: f64, pub ceta: f64, pub cphi: f64 }
    pub fn patch_geometry(placement: &Placement, side: Side, rail: &profile::Profile, wheel: &profile::Profile,
                          wheelset: &WheelsetParams, state: &WheelsetState, frame: &PatchFrame,
                          dqrel: f64) -> Result<PatchGeometry, GeometryError>;

    pub enum GeometryError { /* 变体自定，含型面与样条错误的转换 */ }
}
```

## 3 必须照搬的细节

1. **镜像**：内部一律按右侧视图计算。左轮在构造标记时按 sgn 处理 y、roll、yaw 等（调研 contact_search.md 2.3 节）；输入 `PatchFrame` 与输出都按库的约定转换（getPotContact 左轮的 yc1 为 −ycm；h 按行倒序；ceta、cphi 乘 sgn；getContactLocation 中带 y 或角度的项乘 sgn，getParameters itask 1 的 xcp_pot 等不乘）。
2. **潜在接触区标记**：T=3 时 mpot ≡ mref，即原点为接触参考点、旋转为 Rx(δ)。网格单元中心在 mpot 下为 (xc1 + i·dx, yc1 + j·dy)，j 方向是切平面内的平面坐标 sp。
3. **钢轨高度** n_r：`spline_get_loc_xz_at_y` 的做法照搬——选最近节点、按弧长与局部 y 扩展窗口、截取、旋转到 mpot 坐标、逐行 Newton 反求 y_loc(s) = s_j（照搬 C9 的 `solve_cubic_newton`）、常数外推。沿参考法向量高度，没有最近点投影。
4. **车轮表面**：
   - 三个弧长 sw_sta、sw_mid、sw_end（车轮样条按 y 反求），以 sw_mid 为锚、步长 ds = dy 等弧长重采样，s_k = sw_mid − (k − is_mid)·ds；
   - 切片 x_l = (x_pw − nslow·dx) + (l−1)·dx，以 x_pw 为锚；
   - 绕车轴（z = −R_nom）精确旋转：z = −R + sqrt((z_k + R)² − x_l²)，根号内 ≤ 0 时取 −999；
   - 变换到 mpot 坐标后，用双线性插值到网格上：逐四边形处理（iel_y 外层、iel_x 内层），候选输出点按包围盒外扩 0.1·dx 选出，包含判断边界含等号、先找到的单元占用，Newton 反映射（初值 (0.5, 0.5)，最多 20 次，|Δ|∞ ≤ 1e-8），未覆盖点取 −999。
   - **采样范围**：Fortran 用接触搜索给出的嵌入区 y 范围 ysta/yend 决定采样的点数，本任务没有这两个量。改用整个潜在接触区的范围（网格四角），点仍以 sw_mid、x_pw 为锚。参照数据中 42 个接触斑没有车轮未覆盖的单元（h 最大 0.155 mm），所以只要覆盖完整，h 不受范围影响，至多差切片位置的舍入。若需要差异，在报告中说明。
5. **h 与 pen**：h_ij = n_r(j) − n_w(i,j)；hmin 初值 999；输出 h − hmin，pen = −hmin。平面接触不乘余弦修正。
6. **蠕滑率**：照搬 `wr_creep_cref` 的公式与坐标系（调研第 4 节），包括：车轮点 Q = mref 原点 + pen·n；轮对角速度按欧拉角速率近似（不要"修正"）；veloc = (|vs_est| + |p_x|)/2；χ 的判定；dq = dqrel·dx；|veloc| < 1e-6 时蠕滑率为零。
7. **接触参考点的其它坐标**：钢轨坐标中的 s_r、车轮坐标中的 s_w 由样条按 y 反求。MBench 型面的 y 沿 s 严格单调，不需要俯视图；俯视图留给 C11。

## 4 验收（Claude 编写，`tests/wr_patch_geometry_acceptance.rs`，验收时加入）

**数据**：`tests/data/wr_geometry/`（L11、R11、R14、R21），完整数据（42 个接触斑）在 contact_Assist 的 `runs/wr_geometry_full/`，测试用环境变量 `CONTACT_WR_GEOMETRY_DIR` 切换。由 `tools/fortran_ref/gen_wr_geometry_golden.py` 生成：以 N=1 收敛的 z 做一次 N=0 计算，取 getContactLocation（43 项）、getPotContact、getFieldData(h)、getPenetration、getCreepages、getParameters(1)。型面取 `tests/data/wr_profile/profiles/` 中的 MBench 副本。

| 编号 | 内容 | 判据（暂定，交付后按实测标定） |
|---|---|---|
| T-H1 | 放置：第 21–28 项（车轮标记、钢轨标记） | ≤ 16 ulp，以 1000 mm 与 π 计 |
| T-H2 | 接触参考点的其它坐标：第 5–14、30–38、40–43 项 | ≤ 1e-12 mm 或 1e-12 rad |
| T-H3 | h（跳过库中为 1e30 的单元）与 pen | \|Δh\| ≤ 1e-12 mm，\|Δpen\| ≤ 1e-12 mm |
| T-H4 | veloc、χ、dq、cksi、ceta、cphi | χ、dq 相等；其余相对差 ≤ 1e-12 |
| T-H5 | 独立检查 | h ≥ 0 且最小值为 0；按库的输出约定 cphi = vpitch·cos ψ·sin(δ − φ)/veloc（与左右无关），相对差 ≤ 1e-13，在库的数据上实测 5.8e-16；完整数据上 L01 的 h 按行倒序后与 R01 逐位相同，库的数据同样如此 |

**容差依据**（暂定）：两类 Newton 照搬后，h 的差应来自切片位置与三角函数的舍入，预计远小于 1e-12 mm（pen 约 2e-2 mm）；蠕滑率由显式公式算出。交付后按实测标定。

## 5 交付要求

- 只修改 `src/`；验收测试由 Claude 在验收时加入。
- 每个公开项写中文 rustdoc，注明 Fortran 位置。
- 有意的偏离逐条写进报告的 `deviations_from_spec`。

## 附录 v1.1（C10 验收后，2026-12-07）

1. **标定后的判据**【运行】。实测值取自完整数据的 42 个接触斑、80,411 个有效单元。

   | 编号 | 判据 | 实测最大 |
   |---|---|---|
   | T-H1 | ≤ 16 ulp，不变 | 3 ulp |
   | T-H2 | ≤ 5e-12 mm 或 rad，原为 1e-12 | 8.6e-13，出现在 R14 的车轮弧长 s_w |
   | T-H3 | h 与 pen ≤ 1e-12 mm，不变 | h 1.2e-13、pen 4.6e-13 |
   | T-H4 | χ、dq 相等；veloc 相对差 ≤ 1e-13；cksi、ceta 绝对差 ≤ 1e-13；cphi 绝对差 ≤ 1e-16 rad/mm。v1 的相对判据在 cksi 很小的接触斑上过严，故改用绝对差 | veloc 9.0e-16，cksi/ceta 1.7e-15，cphi 4.3e-19 |
   | T-H5 | 不变 | 闭式相对差 2.8e-16；L01/R01 镜像逐位相同 |

2. **误差来源**（Codex 归因，Claude 复核了量级）：
   - 库在 `marker_rotate_eulang` 中用 Intel 的向量化 sin/cos 计算轮对旋转矩阵，与 Rust 标准库相差最多 3.3e-16，经约 750 mm 的力臂放大。
   - 把库的旋转矩阵代入 Rust 计算后，loc11、loc13 的差消失，pen 的最大差降到 9.7e-14。
   - h 的余差 1.2e-13 来自锚定切片的坐标、坐标变换和双线性权重的舍入，没有再分解到单独一步。
3. **接受的偏离**：
   - **参考点的钢轨弧长 s_r**：Fortran 保存搜索阶段得到的 s_r，再把 y(s_r) 写入参考点（m_wr_locatecp.f90:4202-4211）。C10 拿到的是回代后的 y，用原 Newton 再反求一次，R14 的 loc8 会差约 1.8e-8 mm。所以只在这一处，在选定段内补一步校正。C11 移植接触搜索后直接传递 s_r，这一步即可去掉。
   - 接触点与车轮采样锚点用 Rᵀ(p − o) 计算，Fortran 用 marker_2loc 的标记组合。两者是同一变换，只是求和次序不同。
   - 双线性反映射最多迭代 20 次。Fortran 的循环条件在自增之前判断，极端情况下会做第 21 次。
   - abort_run 一律改为返回 GeometryError。
   - 采样范围取整个潜在接触区（3 节第 4 条）。
   - IPLAN = 4 的平面形状不在本任务内，输出完整矩形上的 h；pen 同样在完整矩形上取最小值，与库一致。
