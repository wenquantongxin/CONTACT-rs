# 验证档案：Hertz 三维核

- 对应 Rust 模块：`contact_rs::hertz`
- 对应 Fortran 例程：`m_hertz.f90` 中的 `ellip_bd`、`eli`、`bisec`、`hzcalc3d`、`elliptic_to_curv`
- 规格：[specs/hertz3d.md](../specs/hertz3d.md)（v1 + 附录 v1.1）
- 验收测试：`tests/hertz3d_acceptance.rs`
- 数据：`tests/data/hertz3d/`

本档案回答"为什么算得对"。证据分四类：【源码】【运行】【计算】【推断】。

## 1 问题定义

| 项 | 内容 |
|---|---|
| 给定量 | 组合弹性模量 E\*=G/(1−ν)；几何量二选一：组合曲率 A1、B1（IPOTCN=−1），或接触椭圆半轴 aa、bb（IPOTCN=−3）；载荷二选一：法向总力 Fn（N=1），或压入量 pen（N=0）；二分容差 epshz |
| 求解量 | 另一组几何量（半轴或曲率）、pen 或 Fn、cp=√(aa·bb)、rho=2/(A1+B1)；派生量 aob=aa/bb、p0=1.5·Fn/(π·aa·bb) |
| 单位 | 单位制自洽即可，CONTACT 默认用 mm、N、N/mm²。例外是两个带单位的常数：TINY=1e-20（1/mm）、PENMIN=1e-9（mm） |
| 坐标 | x 为滚动方向，y 为横向；曲率较大的方向半轴较短 |
| 控制方式 | IPOTCN=−1/−3 × N=0/1；IPOTCN=−2 时给定 A1 和 aob，迭代求 B1 |
| 适用范围 | 曲率和半轴都为正。长短轴比的上限由二分容差决定：epshz=1e-9 时约 23170，1e-6 时约 724，1e-5 时约 256（第 4 节） |

## 2 实现选择

1. **椭圆积分独立实现**（D-003）。B、D 用 Carlson 对称积分计算：B=mc·R_D(0,1,mc)/3，D=R_D(0,mc,1)/3（DLMF 19.25.1）。没有翻译 Fukushima 的 `ellip_bd`。Fortran 的两个端点约定保留：m<1.11e-16 时返回 π/4；mc 下限钳到 1.11e-32。
2. **兼容模式**（D-002）：二分结构、判定所用的乘积形式、表达式顺序都与 Fortran 相同。
3. **以二进制为准**（D-010）。二进制的 `eli` 实际按 mc·D/B 计算，源码则写作 (E−B)/B（L-018）。
4. **错误契约**（D-004）。Fortran 在非法输入下会继续算、`stop` 或产生 NaN，Rust 改为返回 `Err`；对照见第 6 节。

## 3 证据

结果待 C1b 完成后填写。

## 4 适用范围与已知限制

待填写。

## 5 各比较量的容差依据

待填写。

## 6 非法输入：Fortran 行为与 Rust 契约

待填写。
