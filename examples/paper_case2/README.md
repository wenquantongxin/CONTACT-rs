# 示例：论文算例 2（IAVSD 2011）

本示例以 SIMPACK 的计算结果为输入，用 CONTACT-rs 计算右轮的接触，复现下文图 3–6 中 CONTACT 一侧的结果：

> E.A.H. Vollebregt, C. Weidemann, A. Kienberger, *Use of "CONTACT" in multi-body vehicle dynamics and profile wear simulation: initial results*, IAVSD 2011.

CONTACT-rs 在这里承担 CONTACT 在论文中的角色：接收多体软件给出的轮对状态和逐斑量，完成接触一侧的全部计算。论文比较的正是 SIMPACK 与 CONTACT 两方的结果，图中的黑线取自 SIMPACK，红线和绿线由 CONTACT-rs 算出。

## 运行

在仓库根目录：

```sh
cargo run --release --example paper_case2 -- out/paper_case2
python3 examples/paper_case2/plot.py out/paper_case2
```

计算约 10 s。画图需要 Python 3、numpy 和 matplotlib；加 `--lang en` 时图中文字为英文。

## 输入

- **`data/` 下的三张表**：SIMPACK 2021x 示例模型 RE_083 的 22 个测量时刻。该模型即 Manchester 接触基准的 case 2-2，也就是论文的算例 2。各表首行注明了来源和单位。
  - contact_inputs.csv：轮对位姿、速度和每侧竖向轮载，已换成 CONTACT module 1 的约定；
  - wheelset.csv：轨道平面处的横移，即论文的横轴；
  - patches.csv：RE 79/80 的逐斑量，包括参考点、接触角、法向力、蠕滑率、等效椭圆和等效压入量。

  导出方法见 `tools/simpack/`。
- **型面**：`tests/data/wr_profile/profiles/` 下随 CONTACT 发布的 MBench 型面，与 RE_083 所用的相同。CONTACT 版的钢轨型面多两个远离接触区的点，对结果的影响小于 2e-8（相对）。
- **材料**：E = 2.1e5 N/mm²，ν = 0.28，μ = 0.3。

## 计算

| 记号 | 内容 | 用于 |
|---|---|---|
| A | module 1，给定右轮竖向轮载 Q（N = 1） | 图 3 左下中 CONTACT-rs 的接触位置 |
| B | 非 Hertz：在 SIMPACK 每个接触斑的参考点与切平面上由型面算 h，给定 SIMPACK 的法向力与蠕滑率 | 论文的 "CONTACT non-Hertzian" |
| D | 与 B 同一组 h，改为给定 SIMPACK 的等效压入量 | 图 3 左上 |
| C | Hertz 模式，a = lp/2，b = wp/2，给定 SIMPACK 的法向力与蠕滑率 | 论文的 "CONTACT Hertzian" |
| CP | 同 C，改为给定等效压入量 | 图 3 左上 |

B 的几何细节：
- h 由 `wheelrail::patch_geometry` 求出，网格 0.5 mm，与 RE_083 模型中 RE 83 的设置相同。
- 网格原点取在 SIMPACK 的接触参考点上，因为 SIMPACK 的蠕滑率就是相对这一点定义的。
  - 参考点取 SIMPACK 的钢轨接触点；纵向坐标取车轮接触点，使摇头时两者在同一横断面上。
  - 切平面转角：RE 79 的接触角是在车轮型面坐标中给出的，先把法向换到轨道坐标，再取角。
- 接触若触到网格边缘，就放大网格重算。

## 约定

- **蠕滑率与力的符号**：右轮上，SIMPACK 导出的 νx、νy、φz 等于 CONTACT 输出约定的蠕滑率取反；导出的 Tx、Ty 与 CONTACT 的 Fx、Fy 同号，可以直接比较。
- **面力的作用面**：CONTACT 输出的 px、py 作用在钢轨上，图 6 画的是 (−py, −px)，即作用在车轮上的切应力，与论文相同。
- **y = 5 mm 的两个接触斑**：
  - 两斑各在自己的切平面上求 h；
  - 在两斑中心之间，按逐行最小 h 的鞍部切开：朝另一斑一侧的行置为 1e30，鞍部所在行归本斑；
  - 两斑分别求解，不计相互的弹性影响。
- **图 4、图 6 的横轴**：SIMPACK 参考点在车轮型面上的 yw，加上沿切平面的横向坐标。

## 输出

- **results.csv**：每个状态、每种计算、每个接触斑一行。
  - 单位为 N、N·mm、mm、N/mm²、mm²；
  - wear 为 RE 83 定义的磨耗数（N），frpow 为摩擦功率（W）；
  - 方法与列含义见 main.rs 开头的注释。
- **field_*.csv、wear_*.csv**：y = 1、5、5.5、6.5、7、10 mm 时的逐单元面力和逐行磨耗密度，供图 4、图 6 使用。
- **figs/**：
  - fig3.png 至 fig6.png，依次对应论文图 3 至图 6；
  - figure_data.csv，是图 3、图 5 各曲线的数值。

## 与论文的对照

对照论文图上的读数（计入读数误差）：

| 论文图 | 量 | 结果 |
|---|---|---|
| 图 3 左上、右上 | Hertz 法向力与等效压入量 | 与论文相同 |
| 图 3 右上 | 非 Hertz 压入量 | 21 点中 20 点在误差内 |
| 图 3 右下 | 最大压力 | 21 点中 19 点在误差内 |
| 图 5 | 纵向蠕滑力 | 21 点中 19 点在误差内 |
| 图 5 | 横向蠕滑力 | 全部在误差内 |
| 图 4 | 粘滑区与接触斑形状 | 与论文相同 |
| 图 6 | 切应力与磨耗密度 | 与论文相同 |

两处需要单独说明：
- **y = 5 mm**：这是两个接触斑交替的过渡点，本次 SIMPACK 给出的数值与论文所用的有差别。
- **图 3 左上的非 Hertz 曲线**：论文这条线与它的右上图在同一组 h 下不能同时成立。CONTACT-rs 的 D 与 B 用同一组 h，彼此自洽，其中 B 与右上图一致。

详细数值和分析见 `docs/migration/SIMPACK_COUPLING.md` 第 8.7 节。在这 22 个状态上，CONTACT-rs 的 module 1 与 Hertz 模式还与 Fortran CONTACT 库逐项对照，离散结果完全相同。
