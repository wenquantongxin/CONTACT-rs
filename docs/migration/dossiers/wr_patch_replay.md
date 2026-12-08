# 验证档案：轮轨接触斑重算

**结论**：在 Manchester A-2.2 的 41 个单区域接触斑上，CONTACT-rs 的求解器与 Fortran 的 module 3 重算单元状态、迭代次数全部相同，max|Δpn|/pmax 与 max|Δq|/(μ·pmax) 均为 5.8e-13。

- **对象**：CONTACT-rs 现有的 `normal::estimate_initial_contact`、`normal::solve_normal`、`tangential::solve_steady_rolling`，用在 Fortran module 1 给出的轮轨接触斑上。本规格不新增库代码。
- **规格**：[specs/wr_patch_replay.md](../specs/wr_patch_replay.md)
- **验收**：`tests/wr_patch_acceptance.rs`，T-W1 至 T-W4
- **数据**：
  - 仓库内 `tests/data/wr_patch/`：L11、R14、R21，以及 R11；
  - 完整数据在 `$CONTACT_WORK/runs/wr_patch_full/`。

  两者都由 `tools/fortran_ref/gen_wr_patch_golden.py` 生成，module 1 的调用在 `tools/fortran_ref/cntc_module1.py`。

## 1 算例

CONTACT 官方算例 Manchester A-2.2，取上游库测试 `src/test_mbench.f90` 的设置：
- 左右轮各 21 个状态：横移 0 至 10 mm，摇头 = 0.0024·横移；侧滚和点头角速度按表给定；
- 每轮竖向力 10 kN，速度 2000 mm/s；
- G = 82000 N/mm²，ν = 0.28，μ = 0.3；
- 网格 dx = ds = 0.2 mm，稳态滚动。

每个状态在 module 1 中只有一个计算接触斑，共 42 个接触斑。

本机构建重跑官方输入 `examples/mbench_a22_left.inp`：输出与上游参考 `.ref_out` 逐行比较，除版本行、线程数说明和计时表外全部相同【运行】。

## 2 证据

### 2.1 对应关系成立【运行】

用 Fortran 的 module 3 重算 module 1 的每个接触斑（生成器内统计）：
- 41 个单区域接触斑：r1、r2 两档下单元状态都与 module 1 相同；
  - r2 时 |Δpn| ≤ 1.06e-11·pmax，合力相对差 ≤ 2e-13；
  - r1 时差 ≤ 3.7e-5，与 eps = 1e-5 相称。
- 所有接触斑的自旋中心都在原点。

### 2.2 Rust 对 Fortran【运行】

完整数据，82 次运行，即 41 个接触斑 × 2 档：

| 比较 | 单元状态 | 迭代次数 | max\|Δpn\|/pmax | max\|Δq\|/(μ·pmax) |
|---|---|---|---|---|
| T-W1 对 module 3 重算 | 全部相同 | NormCG、SteadyGS、TANG 全部相同 | 5.8e-13 | 5.8e-13 |
| T-W2 对 module 1，r1 | 全部相同 | 不比较 | 2.6e-5 | 3.7e-5 |
| T-W2 对 module 1，r2 | 全部相同 | 不比较 | 1.1e-11 | 1.0e-11 |

**T-W3**（r2，41 个接触斑）：
- 接触区 |h − pen + u| ≤ 6.8e-13·pen；外部单元的最小间隙为 7.4e-6·pen，为正；
- 滑移区面力与 μ·pn 的相对差 ≤ 2.2e-16，粘着区 |q|/(μ·pn) ≤ 0.998。

仓库内的小数据集（6 次运行）结果相同，全部既有测试通过。

这些接触斑覆盖了：
- 踏面接触（左轮）；
- 右轮从踏面到轮缘的过渡：R14 起接触角明显增大，网格变成 97×12、71×11 这样的窄长形；
- 全滑移（多数右轮接触斑没有粘着区）。

### 2.3 例外：合并的子接触斑（IPLAN = 4）【运行】【源码】

右轮第 11 个状态（横移 5 mm，摇头 12 mrad）的计算接触斑由两个子接触斑合并而成：
- 一个在踏面，y ≈ −1 至 0 mm；
- 一个在轮缘根部，y ≈ 8.6 至 11 mm。

module 1 此时设 IPLAN = 4：
- 两个矩形之外的单元 h = 1e30；
- 法向矩阵向量积中跨子接触斑的影响乘以 facsep（`m_solvpn.f90:927-996`）。

按普通 module 3 重算时没有这一削弱，结果在两档 eps 下都一样偏离：
- 接触单元 348 对 389，差异集中在轮缘根部一侧；
- 那里的最大压力 260 对 294 N/mm²；
- Fn 相差 4.8%。

所以本规格把它排除在外（T-W4 逐一列出），记为 LEDGER L-037。处理这类接触斑需要两样东西：
- CONTACT-rs 法向求解中的加权相互作用，由 [wr_module1_solve](wr_module1_solve.md) 覆盖；
- module 1 给出的子接触斑矩形和 facsep。库接口不提供这两项，由接触搜索（[wr_contact_search](wr_contact_search.md)）给出。

## 3 容差依据

见规格第 5 节。T-W1 的实测差只占限值的 6e-10（r1）至 6e-3（r2）。

## 4 复现

```bash
python3 -I -B tools/fortran_ref/gen_wr_patch_golden.py --out-dir <目录> [--subset L11,R11,R14,R21]
```

```bash
CONTACT_WR_PATCH_DIR=<目录> cargo test --release --test wr_patch_acceptance -- --nocapture
```

Python 解释器需要 NumPy，库运行时由 `cntc_module1.py` 自行设置 `LD_LIBRARY_PATH`。完整数据的生成约需 2 分钟。
