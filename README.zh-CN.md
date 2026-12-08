# CONTACT-rs

[English](README.md)

CONTACT-rs 是 [CONTACT](https://github.com/eve70a/CONTACT) 的独立 Rust 移植。CONTACT 是 Vtech CMCC 开发的三维摩擦滚动与滑动接触程序，本项目侧重轮轨接触。移植紧贴 Fortran 代码，按数值核逐个进行。每个核都与编译好的 Fortran 库对照验证，并尽可能用独立参照复核，例如 mpmath 高精度值和解析解。

0.1 版包含下表所列的单接触斑求解器与轮轨模块。随着更多 CONTACT 功能移植进来，接口还会继续演进。

## 已移植的部分

| 领域 | 内容 | 对照依据 |
|---|---|---|
| Hertz 理论 | 给定曲率、半轴比或半轴的三维 Hertz 解；椭圆积分 | Fortran 库；mpmath |
| 影响系数 | 弹性半空间，分片常数单元 | Fortran 库；mpmath 数值积分 |
| 法向接触 | 带 FFT 预条件器的 NormCG；初始接触估计 eldiv0 | Fortran 库 |
| 切向接触 | 平移问题（TangCG）；二维和三维稳态滚动（SteadyGS） | Fortran 库；Kalker 系数 |
| FFT 卷积 | 影响矩阵乘积用的自写 FFT | 直接求和；Fortran 库 |
| 单接触斑（module 3） | 显式网格或 Hertz 潜在接触区；给定力或压入量；力、面力、滑移、面积、最大剪应力、磨耗量 | Fortran 库 |
| 轮轨接触（module 1） | SIMPACK 型面文件与样条；轮对放置；接触搜索；平面接触斑，含合并的子斑；蠕滑率；总力；给定竖向力时迭代轮对高度 | 166 个轮对状态上的 Fortran 库结果；Manchester 基准的官方参考输出 |

下一步可移植的功能包括：工况之间的续算、给定切向力、钢轨柔性、共形接触、黏弹性与塑性材料模型、FASTSIM 与 FaStrip、次表面应力等。

## 验证

每个核都有规格、独立编写的验收测试和验证档案，放在 [docs/migration](docs/migration/)。对照基准是编译后的 Fortran 库：编译器改变了 Fortran 源码的运算方式时，CONTACT-rs 以二进制的实际行为为准。要点如下：

- **椭圆积分**：与 Fortran 库相差不超过 4 ulp，与 50 位 mpmath 值相差不超过 1 ulp。
- **影响系数**：与 Fortran 库的差不超过系数峰值的 1.3e-13（13 种网格，共 32,112 个系数）。
- **法向与切向求解器**：逐单元复现库的接触区与滑动区。压力和面力的相对差一般在 1e-13 量级。少数较大的差别出现在病态输入上，可达 1e-9 量级；这些情形下，输入扰动 1 ulp 引起的 Fortran 解自身的变化更大。
- **轮轨 module 1**，在 166 个轮对状态上：
  - 接触斑、单元划分、求解迭代次数，以及轮对高度迭代的全部 737 个迭代点，都与库相同；
  - 最终的轮对高度相差不超过 7.4e-13 mm；
  - CONTACT 自带的 Manchester 基准算例（mbench_a22）共 42 个工况，全部与官方参考输出一致到打印精度。
- **Fortran 代码中的发现**：[台账](docs/migration/LEDGER.md)记录了 52 条，包括潜在缺陷与稳健性问题、精度与代码卫生问题，以及编译后的二进制与源码不一致之处。

测试只用 `tests/data` 中的小型数据子集。完整的参照数据可以用 `tools/fortran_ref` 中的脚本重新生成，这需要本机编译好的 Fortran 库。

## 性能

- **FFT 卷积**：在 96 × 96 网格上，法向求解比直接求和快 23 倍，平移问题快 17 倍。
- **平移问题**：在 24 × 24 至 192 × 192 网格上，端到端耗时是 Fortran 库的 0.9 至 2.4 倍。
- **稳态滚动**：与 Fortran 持平，例如 192 × 192 网格上 57.5 s 对 57.8 s。

## 示例：IAVSD 2011 论文的算例 2

[examples/paper_case2](examples/paper_case2/) 复现下文算例 2 中 CONTACT 一侧的结果：

> E.A.H. Vollebregt, C. Weidemann, A. Kienberger, *Use of "CONTACT" in multi-body vehicle dynamics and profile wear simulation: initial results*, IAVSD 2011.

在这个算例中，轮对从对中位置横移到轮缘接触，摇头角同时增大到 24 mrad。论文比较了 SIMPACK 的等效弹性接触加 FASTSIM，与 CONTACT 的 Hertz、非 Hertz 两种接触几何。

CONTACT-rs 在这里承担的正是 CONTACT 在论文中的角色：在多体动力学的计算结果上求解接触。输入是 SIMPACK 2021x 对 RE_083 模型的计算结果，包括轮对状态，以及每个接触斑的法向力、蠕滑率和等效椭圆。接触一侧的全部计算由 CONTACT-rs 完成，包括由轮轨型面计算未变形距离。

在这 22 个状态上，无论 module 1 还是 Hertz 接触斑，CONTACT-rs 的离散结果都与 Fortran 库相同。

![法向力、压入量、接触位置与最大压力](docs/images/paper_case2_fig3.png)

![蠕滑力](docs/images/paper_case2_fig5.png)

<details>
<summary>接触斑、面力与磨耗密度</summary>

![压力分布与接触斑](docs/images/paper_case2_fig4.png)

![y = 1 mm 的切应力与磨耗密度](docs/images/paper_case2_fig6.png)

</details>

各图依次对应论文图 3 至图 6：SIMPACK 为黑色，CONTACT-rs Hertzian 为红色，CONTACT-rs non-Hertzian 为绿色。与论文图上的读数相比：

- 非 Hertz 的压入量、最大压力和蠕滑力，视具体量不同，在 21 个横移位置中有 19 至 21 个落在读数误差内；偏差最大的是 y = 5 mm，那里 SIMPACK 在一个和两个接触斑之间切换；
- y = 1 mm 的接触斑形状、面力与磨耗分布与论文一致；
- 给定压入量时的法向力（论文图 3 左上）：Hertz 结果与论文一致。论文在这一图中的非 Hertz 曲线，与它自己的压入量（右上图）在同一几何下不能同时成立；CONTACT-rs 两者用同一几何，结果与右上图一致。

详见 [docs/migration/SIMPACK_COUPLING.md](docs/migration/SIMPACK_COUPLING.md) 第 8.7 节。

在仓库根目录运行（画图需要 Python 3、numpy 和 matplotlib；不加 `--lang en` 时图中文字为中文）：

```sh
cargo run --release --example paper_case2 -- out/paper_case2
python3 examples/paper_case2/plot.py out/paper_case2
```

## 用法

在 Rust 中以 `contact_rs` 引用本库。下面是一个稳态滚动的 Hertz 接触斑，代码见 [examples/hertz_patch.rs](examples/hertz_patch.rs)：

```rust
use contact_rs::module3::{
    solve_patch, Creepage, HertzGeometry, NormalControl, PatchProblem, PotentialContact,
};

fn main() -> Result<(), Box<dyn std::error::Error>> {
    // A Hertzian contact patch with semi-axes 6.6 mm × 9.3 mm and a normal force of 80 kN,
    // rolling at 2 m/s with prescribed creepages (CONTACT units: mm, N, s).
    let problem = PatchProblem {
        potential: PotentialContact::Hertz {
            geometry: HertzGeometry::SemiAxes { aa: 6.6, bb: 9.3 },
            mx: 60,
            my: 60,
            scale: 1.15,
        },
        control: NormalControl::Force(80_000.0),
        creepage: Creepage { cksi: 4.5e-4, ceta: 2.4e-3, cphi: 1.1e-4 },
        veloc: 2000.0,
        chi: 0.0,
        shear_modulus: 82_031.25,
        poisson: 0.28,
        fstat: 0.3,
        fkin: 0.3,
        maxgs: 999,
        maxin: 100,
        maxout: 1,
        eps: 1e-5,
    };
    let patch = solve_patch(&problem)?;
    let [fn_, fx, fy, _mz] = patch.contact_forces;
    println!("Fn = {fn_:.0} N, Fx = {fx:.0} N, Fy = {fy:.0} N");
    println!("pmax = {:.0} N/mm², contact area = {:.1} mm²", patch.pmax, patch.areas[0]);
    Ok(())
}
```

输出为 `Fn = 80000 N, Fx = -4215 N, Fy = -23238 N` 和 `pmax = 622 N/mm², contact area = 193.7 mm²`。由型面和轮对状态计算轮轨接触，见 `wheelrail::solve_vertical_force` 和 [examples/paper_case2/main.rs](examples/paper_case2/main.rs)。

## 构建与测试

需要支持 2021 edition 的 Rust 工具链。在仓库根目录运行：

```sh
cargo build
cargo test
cargo doc --no-deps
```

本库除标准库外没有其他依赖。验收测试读取 `tests/data` 中的数据子集；其中一部分可以用环境变量指向完整数据集，见 `tests/` 下各文件开头的注释。

## 目录结构

| 路径 | 内容 |
|---|---|
| `src/` | 库本身：`hertz`、`influence`、`fft`、`normal`、`tangential`、`module3`（单接触斑）、`profile`、`spline`、`wheelrail`（module 1） |
| `tests/` | 验收测试及其数据子集 |
| `examples/` | `hertz_patch` 与论文算例 2 |
| `tools/fortran_ref/` | 由 Fortran 库生成参照数据的脚本 |
| `tools/oracle/` | 独立的高精度参照（mpmath） |
| `tools/simpack/` | 导出 SIMPACK 结果所用的脚本 |
| `docs/migration/` | 规格、验证档案、Fortran 代码中缺陷与分歧的台账，以及验证方法 |

## 许可与署名

CONTACT-rs 以 [Apache License 2.0](LICENSE) 发布。本项目独立开发，与 Vtech CMCC 没有隶属关系，也未经其认可。下列署名也汇总在 [NOTICE](NOTICE) 文件中。

- **CONTACT**：CONTACT-rs 移植自 CONTACT（Copyright 1979–2026 Vtech CMCC），后者同样以 Apache License 2.0 发布。代码注释注明了各部分所依据的 Fortran 例程和行号。数值行为与 Fortran 库一致，但代码经过重新组织，用 Rust 重写。
- **测试数据**：包含随 CONTACT 示例发布的 MBench 钢轨与车轮型面和参考输出，以及用 CONTACT 库生成的结果。
- **SIMPACK 数据**：`examples/paper_case2/data` 中的表由 SIMPACK 2021x 对其示例模型 RE_083 计算得到。SIMPACK 是 Dassault Systèmes 的商标。
