# 规格：轮轨接触斑重算

- 本规格不新增库代码，规定数据的提取方式和验收判据。
- 路线见 [SIMPACK_COUPLING.md](../SIMPACK_COUPLING.md) 第 8.4 节。
- Fortran 来源（只读，上游 CONTACT 的 `src/`）：
  - 算例设置：`test_mbench.f90:78-200`（Manchester A-2.2，用户手册 5.7 节），21 个状态见 `:208-223`；
  - 平面接触（D ≤ 2）时，蠕滑率取在接触参考点：`m_wr_rigslip.f90:41-45`，`m_hierarch_data.f90:1089-1100`；
  - 自旋中心取接触参考点在潜在接触区坐标中的位置：`m_wr_solvecp.f90:592,610-611`；同一个值记入 `meta%xcp_pot`、`meta%ycp_pot`（`:724-725`），可经 `cntc_getParameters` 取出（itask = 1，`contact_addon.f90:4202-4213`）；
  - 合并子接触斑：`m_wr_solvecp.f90:519-585`（IPLAN = 4）、`m_sdis.f90:466-473`（平面形状之外 h = 1e30）、`m_solvpn.f90:927-996`（`normcg_matvec` 中的 facsep）。

## 1 目的与范围

先用 Fortran module 1 求出每个接触斑，再把它当作 module 3 问题，交给 CONTACT-rs 现有的求解器（eldiv0、NormCG、SteadyGS）。目的有两个：

1. 以 Fortran 给出的几何为输入，单独确认 CONTACT-rs 的求解器在真实轮轨接触斑上与 Fortran 一致；
2. 弄清"module 1 的一个接触斑就是一个 module 3 问题"这一对应在什么条件下成立。

**范围**：D = 2（平面接触），T = 3，F = 0，L = 0，M = 0，C3 = 2，G = 0，且为单区域接触斑（IPLAN = 1）。轮对层面 N = 1；module 1 迭代轮对高度来满足竖向力，所以单个接触斑上相当于给定压入量（N = 0）。

**不包括**：
- 由多个子接触斑合并成的计算接触斑（IPLAN = 4）。module 1 会削弱子接触斑之间的法向相互作用，这一功能由 [wr_module1_solve](wr_module1_solve.md) 覆盖，见 LEDGER L-037；
- 几何：型面、轮对位姿、接触搜索、h 的计算，由 [wr_profile](wr_profile.md)、[wr_patch_geometry](wr_patch_geometry.md)、[wr_contact_search](wr_contact_search.md) 覆盖；
- 轮对高度的迭代与多接触斑的合力，由 [wr_module1_solve](wr_module1_solve.md) 覆盖。

## 2 对应关系：module 1 的接触斑 → module 3 问题【源码】

| module 3 的输入 | 从 module 1 取得（库接口，逐接触斑） |
|---|---|
| 网格 mx、my、xc1、yc1、dx、dy | `cntc_getpotcontact` |
| 逐单元的 h | `cntc_getfielddata`（`CNTC_fld_h`） |
| 压入量 pen | `cntc_getpenetration` |
| cksi、ceta、cphi | `cntc_getcreepages` |
| veloc、χ、dq | `cntc_getParameters`，itask = 1，第 1–3 项 |
| 自旋中心 (xcp_pot, ycp_pot) | 同上，第 4、5 项 |
| G、ν、AK | `cntc_getParameters`，itask = 2 |
| μ | 算例设置，0.3 |

自旋中心并入网格原点：x0 = xc1 − xcp_pot，y0 = yc1 − ycp_pot。影响系数只依赖单元的相对位置，h 又是逐单元给出的，所以这样处理不改变问题。本算例所有接触斑的自旋中心都在原点【运行】。

## 3 Rust 侧的组装（不新增 API）

与库在 I = 0 时的 module 3 路径相同：

1. `estimate_initial_contact`：`NormalControl::Penetration(pen)`，`radius` = 1（h 逐单元给出）；
2. `solve_normal`：给定压入量，maxcg = 999，同一个 eps，FFT 预条件、FFT 卷积，初值取第 1 步的接触集、压力为零；
3. `solve_steady_rolling`：x0、y0 按第 2 节取，χ 和蠕滑率取自 module 1，maxgs = 999，maxin = 100，同一个 eps。

## 4 验收（`tests/wr_patch_acceptance.rs`）

**数据**：`tests/data/wr_patch/`，含左轮第 11 个状态（L11）、右轮第 14、21 个状态（R14、R21），以及作为范围标记的右轮第 11 个状态（R11）。设环境变量 `CONTACT_WR_PATCH_DIR` 即可改用完整数据（42 个接触斑）。每个接触斑两档：r1 取 eps = 1e-5（算例原值），r2 取 eps = 1e-12。

**T-W1：对照 Fortran 的 module 3 重算**
- 单元状态相同；
- NormCG、SteadyGS、TANG 循环的迭代次数各差 ≤ 1；
- |Δpn| ≤ 100·eps·pmax，|Δq| ≤ 100·eps·μ·pmax；
- Fn 相对差 ≤ 100·eps；Fx、Fy 差 ≤ 100·eps·μ·Fn；Mz 差 ≤ 100·eps·μ·Fn·r_max。

**T-W2：对照 module 1 自己的解**
- 判据同 T-W1；
- 不比较迭代次数，因为起点不同。

**T-W3：不依赖 Fortran 的检查**（只看 r2）
- 变形后间隙 e = h − pen + u，u 在测试内直接求和：接触单元 |e| ≤ 100·eps·pen，外部单元 e ≥ −100·eps·pen；
- 接触单元 pn > 0，外部单元的面力为零；
- Fn = Σpn·dA，相对差 ≤ 16 ulp；
- 滑移区 ||q| − μp| ≤ 8ε·μp，粘着区 |q| ≤ (1 + 8ε)·μp。

**T-W4：范围**
- 跳过的接触斑逐一列出；
- 只能跳过 h 中含 1e30 的接触斑，即 IPLAN = 4。

## 5 容差依据

- **T-W1**：沿用 NormCG 以来的统一判据。两边起点相同（eldiv0），算法相同，差异只来自卷积的舍入（自写 FFT 对 MKL 的 FFT）。
- **T-W2**：两条路径停在同一个 eps，但起点不同：module 1 在轮对高度的迭代中热启动，重算则从 eldiv0 冷启动。生成器统计的 Fortran 两条路径之差为：r1 ≤ 2.6e-5·pmax，r2 ≤ 1.06e-11·pmax，都在 100·eps 之内，单元状态全部相同。
- **T-W3**：r2 的间隙残差由 NormCG 的停止条件控制；库仑条件的判据沿用 T-R3。
