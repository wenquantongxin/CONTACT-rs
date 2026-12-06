# Fortran 基线

按 NO SHA 约定，基线不靠提交号或哈希标识，而是靠版本串、构建环境、导出接口，以及能否复现上游参考输出。

## 源码

- 路径：`/home/yaoyao/Documents/myProjects/CONTACT`，上游为 eve70a/CONTACT。
- 工作区有一处未提交的本地修改：`src/m_temperature.f90` 拆分了一个 associate 块。这处修改不在 Hertz 路径上。【运行】`git status`

## 二进制

- 文件：`bin/contact_linux64` 和 `bin/contact_addon_linux64.so`。两者都被 git 忽略，是本地构建的产物。【运行】`git status --ignored`
- 版本串：`open(linux64), $Revision: 2781 $, $Date:: 2026-06-02`。【运行】strings
- 编译器标识：`Intel(R) Fortran 26.0-1156`。【运行】对 exe 执行 strings
- clib 构建参数：`-fpp -O3 -qopenmp -fPIC -names lowercase -convert big_endian`。没有指定 `-fp-model`，因此用的是 Intel 默认的 fast=1。【源码】`src/make_inc.linux:81-94`

## 运行时

- 两个二进制都依赖 libifport、libifcoremt、libimf、libsvml、libintlc，这些库不在系统默认搜索路径里。【运行】ldd
- conda 环境 `contact-oneapi`（`/home/yaoyao/anaconda3/envs/contact-oneapi`）提供了 ifx 2026.1.0、MKL 2026.1.0（含 static、devel、include 包）和上述运行时库。【运行】conda-meta、`ifx --version`
- 加载方法：设置 `LD_LIBRARY_PATH=/home/yaoyao/anaconda3/envs/contact-oneapi/lib`。
- 这个环境是否就是当初构建 bin/ 的环境，尚未验证。【推断】

## 导出接口

- `.so` 导出了以下符号：`m_hertz_mp_{hzsol,elliptic_to_curv,hzcalc2d,hzcalc3d,bisec,eli,ellip_bd,equiv_ellipse,simpflex,linrol,shen}_`，以及 86 个 `cntc_*` 符号。【运行】nm -D
- 调用约定：所有参数都按引用传递，integer 为 4 字节，`eli` 返回 real(8)。【运行】已通过 ctypes 调通 `eli`、`hzcalc3d`、`bisec`。
- 已实测的返回值：`eli(0)` 恰好为 1.0，K 和 E 都等于 π/2；`eli(1)` 恰好为 0.0，此时 K = 38.1754758413625，E = 1.0。【运行】

## 复现方法

以下步骤只修改所选的运行目录，不修改两个仓库。

**1. 准备环境变量**

```sh
F=/home/yaoyao/Documents/myProjects/CONTACT
export LD_LIBRARY_PATH=/home/yaoyao/anaconda3/envs/contact-oneapi/lib
export OMP_NUM_THREADS=1
```

**2. 复现上游示例**（以 fastsim 为例）

```sh
cd <运行目录>
cp "$F/examples/fastsim.inp" "$F/examples/fastsim.ref_out" .
"$F/bin/contact_linux64" 2 fastsim
diff fastsim.out fastsim.ref_out
```

预期的差异只有以下几处：
- 版本串：本机为 linux64，ref_out 为 win64；
- 线程数声明：ref_out 用 2 个线程；
- 计时表；
- 若干空行。

**3. 重新生成黄金数据**（在 CONTACT-rs 仓库根目录执行）

```sh
python3 -I tools/fortran_ref/gen_hertz_golden.py --out-dir <目录> --report <目录>
```

两个参数都接受目录。生成后与 `tests/data/hertz3d/` 逐文件比较，忽略 `# date:` 行。

**4. 运行 Rust 测试**

先执行 `source …/contact_Assist/activate-rust.sh`，再运行 `cargo test`。若要求只读运行，用 `CARGO_TARGET_DIR` 把构建目录指到运行目录。

以上步骤已由用户的 Codex 线程在 C2 中独立走通。

## 复现上游参考输出

2026-12-06，在 `contact_Assist/runs/baseline_hertz/` 中按上节第 2 步运行。【运行】

| 示例 | Hertz 选项 | 耗时 | 与 ref_out 的差异 |
|---|---|---|---|
| fastsim | IPOTCN=-3，aa=8，bb=4 | 0.31 s | 仅版本串、线程数、计时表和空行不同，数值完全一致 |
| tractcurv | IPOTCN=-2，A1=0.0008，AOB=0.5 | 4.9 s | 同上 |
| cattaneo | IPOTCN=-3，aa=bb=1 | 0.01 s | 有一行数值不同：`Fyk` 为 1.549E-20，参考值为 1.677E-20，都是舍入噪声量级 |

几点说明：
- ref_out 的版本串是 `open(win64)`，说明上游参考输出是在 Windows 上生成的。
- ref_out 使用 2 个线程，本次使用 1 个线程。
- 结论：本地构建能复现上游的 Hertz 示例，差异都在打印精度以内或处于噪声量级。

## Hertz 例程的全精度对照

调用 `.so` 中的例程，与 mpmath 参照比较，生成器为 `tools/fortran_ref/gen_hertz_golden.py`。【运行】

- `ellip_bd` 共测 150 个点。对 mpmath 的最大偏差：B 为 9 ulp，出现在 mc 略小于 1.11e-16 处，原因是该处使用的渐近分支取 B=1；D 为 3 ulp。
- `hzcalc3d` 共测 55 例。对"同一组 double 中间量下的精确公式值"最大 6 ulp（pen），其余量为 2–4 ulp。
- 对精确真值，所有输出都落在"二分误差带 + 16ε"之内，最大比值 0.99998。说明二分误差几乎用满了理论上界。
- 交换对称：两个分支都逐位成立。载荷 ×8：二分判定不变，误差 1 ulp。单位缩放：pen 误差 8 ulp。N 往返：1 ulp。
