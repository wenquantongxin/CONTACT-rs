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

## 复现上游参考输出

待 A4 步骤运行后填写。
