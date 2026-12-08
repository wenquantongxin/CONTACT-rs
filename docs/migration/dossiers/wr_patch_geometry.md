# 验证档案：轮轨放置、未变形距离 h 与蠕滑率

**结论**：在 42 个接触斑、80,411 个有效单元上，h 与库相差不超过 1.2e-13 mm，pen 不超过 4.6e-13 mm；放置标记最大差 3 ulp，χ、dq 与库相等。

- **对象**：`wheelrail` 模块，包括标记、放置、接触参考点的各坐标、平面接触的 h 与 pen、稳态滚动的蠕滑率。本档案中接触参考点与网格取自 Fortran 库，由 Rust 接触搜索给出的情形见 [wr_contact_search](wr_contact_search.md)。
- **规格**：[specs/wr_patch_geometry.md](../specs/wr_patch_geometry.md)
- **验收**：`tests/wr_patch_geometry_acceptance.rs`，T-H1 至 T-H5
- **数据**：
  - 仓库内 `tests/data/wr_geometry/`：L11、R11、R14、R21；
  - 完整数据 42 个接触斑，在 `$CONTACT_WORK/runs/wr_geometry_full/`；
  - 由 `tools/fortran_ref/gen_wr_geometry_golden.py` 生成：以 N=1 收敛的 z 做一次 N=0 计算，在固定的 z 上几何与 N=1 逐位相同。

## 1 证据【运行】

**完整数据**：Manchester A-2.2，左右轮各 21 个状态，共 42 个接触斑。

| 项目 | 判据 | 实测最大 |
|---|---|---|
| T-H1 放置：车轮标记、钢轨标记（getContactLocation 第 21–28 项） | ≤ 16 ulp | 3 ulp |
| T-H2 接触参考点在钢轨、车轮、轮对、潜在接触区坐标中的位置与角度 | ≤ 5e-12 | 8.6e-13 mm（R14 的 s_w）；角度 4.4e-16 rad |
| T-H3 h，80,411 个有效单元，跳过 R11 的 1338 个 1e30 单元 | ≤ 1e-12 mm | 1.2e-13 mm |
| T-H3 pen | ≤ 1e-12 mm | 4.6e-13 mm |
| T-H4 χ、dq | 相等 | 相等 |
| T-H4 veloc（相对）、cksi 与 ceta、cphi | 1e-13、1e-13、1e-16 rad/mm | 9.0e-16、1.7e-15、4.3e-19 |

压入量约 0.02 mm，h 的差小于它的 1e-11。

## 2 独立检查（T-H5）【计算】

- 每个接触斑的 h 都非负，最小值恰为 0。
- 蠕滑率闭式 cphi = vpitch·cos ψ·sin(δ − φ)/veloc（库的输出约定，与左右无关）：Rust 实测相对差 2.8e-16，库的数据实测 5.8e-16。
- 对称状态 L01 与 R01：左轮的 h 按行倒序后，与右轮的 3999 个单元逐位相同。库的数据同样如此。

## 3 误差来源

- 库计算轮对旋转矩阵时用 Intel 的向量化 sin/cos，与 Rust 标准库相差最多 3.3e-16，经约 750 mm 的力臂放大。把库的旋转矩阵代入 Rust 后，接触参考点在车轮坐标中的差消失，pen 的差降到 9.7e-14。
- h 的余差来自锚定切片的坐标、坐标变换和双线性权重的舍入。

## 4 适用范围与已知限制

**适用范围**：
- 直轨、静止的等截面钢轨、刚性轴对称车轮；
- 平面接触、T = 3；
- 三参数轮对尺寸。

**已知限制**：
- **接触参考点与网格作为输入给出**：本档案取自库；由 Rust 接触搜索计算的情形见 [wr_contact_search](wr_contact_search.md)。
- **钢轨弧长 s_r 的补充校正**：参考点的 s_r 由回代后的 y 再反求，因此补了一步 Newton 校正（规格附录第 3 条）。接触搜索直接传递搜索得到的 s_r，可以省去这一步。
- **IPLAN = 4 的平面形状**：平面形状掩码由 [wr_contact_search](wr_contact_search.md) 给出，法向求解中的加权相互作用由 [wr_module1_solve](wr_module1_solve.md) 覆盖。
