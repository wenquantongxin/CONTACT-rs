# 验证档案：轮轨接触搜索

**结论**：在 166 个状态、169 个真实接触斑上，接触斑数、网格与平面形状掩码与库全部相同；从型面与轮对状态出发算出的 h 与库相差不超过 2.3e-13 mm，33 对左右镜像的 h 逐位相同。

- **对象**：`wheelrail` 中的 `contact_search`、`planform_mask` 与 `ContactPatch::geometry`，包括轨迹、间隙函数、嵌入区、排序、合并与转角、参考点、潜在接触区网格、子接触斑与平面形状、近失接触斑，以及俯视图（`spline::topview`）。
- **规格**：[specs/wr_contact_search.md](../specs/wr_contact_search.md)
- **验收**：`tests/wr_contact_search_acceptance.rs`，T-S1 至 T-S4
- **数据**：
  - 仓库内：`tests/data/wr_geometry/`（mbench 的 4 个状态），`tests/data/wr_search/{sweep,sep}/`（5 个状态）；
  - 完整数据：`$CONTACT_WORK/runs/wr_geometry_full/`、`runs/wr_search_full/{sweep,sep}/`，共 166 个状态。

## 1 证据【运行】

完整数据：mbench 42 个状态，sweep 82 个，sep 42 个；共 169 个真实接触斑、315,786 个单元。

| 项目 | 结果 |
|---|---|
| T-S1 接触斑数、网格 mx 与 my、是否有平面形状、平面形状掩码 | 全部相同。sep 组有 3 个状态分离成两个接触斑；mbench 与 sweep 共 3 个接触斑由子接触斑合并而成 |
| T-S2 参考点位置与接触角、网格起点与步长 | 最大 2.7e-12 mm（S6.50b）；网格起点 1.8e-15 mm；步长相同 |
| T-S3 端到端：从型面与轮对状态出发，经接触搜索与 wr_patch_geometry 算出的 h（含 1e30 标记）、pen、蠕滑率 | h 最大 2.3e-13 mm，pen 3.4e-13 mm；cphi 4.4e-16 rad/mm；其余蠕滑率在 wr_patch_geometry 的判据内 |
| T-S4 左右镜像 | sweep 中 33 对 R(y)、L(−y)，71,899 个 h 逐位相同 |

**独立检查**：
- 参考点落在钢轨表面上：按保存的 s_rail 在钢轨型面上求值，最大差 1.1e-13 mm；
- 接触斑按从线路外侧到轨道中心的顺序排列；
- 16 个近失接触斑的值有限，间隙非负且升序，每个状态不超过 2 个。库接口不输出近失接触斑，z 迭代（[wr_module1_solve](wr_module1_solve.md)）会用到它们。

## 2 误差来源

- 唯一的来源是放置（wr_patch_geometry）中的轮对旋转矩阵：三角函数与库的 Intel 向量化 sin/cos 相差不到 4.4e-16。
- 只把这个矩阵换成库算出的那一个后：
  - sep 组的参考点与库逐位相同；
  - mbench 组的参考点差降到 8.4e-13；
  - 全部连续量回到规格第 4 节的暂定判据之内。
- 有偏航、分离成两个接触斑的状态对这一差异最敏感，误差经间隙函数和加权中心放大。

## 3 几何部分小结

型面与样条（[wr_profile](wr_profile.md)）、放置与 h（[wr_patch_geometry](wr_patch_geometry.md)）、接触搜索（本档案）合在一起，Rust 可以从 SIMPACK 型面文件和轮对状态出发，一路算出每个接触斑的网格、逐单元的 h 和蠕滑率。在 166 个状态上，离散结果与库完全一致，连续量与库相差在 1e-12 量级。

以下部分由 [wr_module1_solve](wr_module1_solve.md) 覆盖：
- z 的迭代（N = 1）；
- 平面形状下法向求解中的加权相互作用（IPLAN = 4，L-037）；
- 总力的合成。
