//! 完全椭圆积分。对应 `m_hertz.f90:504–1005` 的 `ellip_bd` 接口。
//!
//! 对称积分的复制恒等式见 B. C. Carlson (1995), *Numerical Algorithms* 10,
//! 13–26 及 [DLMF §19.36(i)](https://dlmf.nist.gov/19.36.i)。
//! 复制后的局部级数直接展开积分定义中的两个平方根因子。

use std::f64::consts::FRAC_PI_4;

/// 第一类 Carlson 对称积分 `R_F(x,y,z)`，其中 `R_F(0,mc,1) = B + D = K`
/// （`m_hertz.f90:504–1005`，复制公式见模块说明）。
/// 参数须有限且非负，域外返回 NaN。至少两个参数为零时积分发散。
pub fn carlson_rf(x: f64, y: f64, z: f64) -> f64 {
    carlson::<false>(x, y, z, 1.0)
}

/// Carlson 对称积分 `R_D(x,y,z)`，用于 `ellip_bd` 的 B、D
/// （`m_hertz.f90:504–1005`，复制公式见模块说明）。
/// 参数须有限且非负，域外返回 NaN。z 为零或 x、y 同为零时积分发散。
pub fn carlson_rd(x: f64, y: f64, z: f64) -> f64 {
    carlson::<true>(x, y, z, 3.0)
}

// rd_factor 是 R_D 积分的分子系数。取 3 得 R_D，取 1 得关联积分 D。
fn carlson<const RD: bool>(x: f64, y: f64, z: f64, rd_factor: f64) -> f64 {
    if [x, y, z].iter().any(|v| !v.is_finite() || *v < 0.0) {
        return f64::NAN;
    }
    if (x == 0.0 && y == 0.0) || (z == 0.0 && (RD || x == 0.0 || y == 0.0)) {
        return f64::INFINITY;
    }
    // 利用齐次性，使极小参数在复制时也能保留有效位。
    if x.max(y).max(z) < f64::MIN_POSITIVE.sqrt() {
        let scale = 2.0_f64.powi(512);
        let undo = 2.0_f64.powi(if RD { 768 } else { 256 });
        return undo * duplicate::<RD>(x * scale, y * scale, z * scale, rd_factor);
    }
    duplicate::<RD>(x, y, z, rd_factor)
}

// 先乘后开方只需舍入一个平方根。若乘积超出正规数范围，则先分别开方。
fn quarter_root_product(a: f64, b: f64) -> f64 {
    let product = a * b;
    if product.is_normal() {
        0.25 * product.sqrt()
    } else {
        (0.5 * a.sqrt()) * (0.5 * b.sqrt())
    }
}

fn duplicate<const RD: bool>(x: f64, y: f64, z: f64, rd_factor: f64) -> f64 {
    // 每次复制都将参数之差精确缩小四倍。只递推最小参数，
    // 用初始差恢复另两个参数，避免大参数在多次加法中逐步丢失精度。
    let mut base = x.min(y).min(z);
    let (dx, dy, dz) = (x - base, y - base, z - base);
    let mut weight = 1.0;
    let mut sum = 0.0;
    let mut roundoff = 0.0;
    loop {
        let zn = base + weight * dz;
        let sqrt_z = zn.sqrt();
        if zn > 0.0 {
            let u = weight * (z - x) / zn;
            let v = weight * (z - y) / zn;
            if u.abs().max(v.abs()) <= 1.0 / 256.0 {
                let series = local_series(u, v, if RD { 3.0 } else { 1.0 });
                return if RD {
                    sum + (((rd_factor / 3.0) * weight * series / sqrt_z) / zn - roundoff)
                } else {
                    series / sqrt_z
                };
            }
        }

        // 计算 (base+λ)/4，先分摊因子 1/4 以容纳大参数。
        let xn = base + weight * dx;
        let yn = base + weight * dy;
        base = (0.25 * base + quarter_root_product(xn, yn))
            + (quarter_root_product(xn, zn) + quarter_root_product(yn, zn));
        weight *= 0.25;
        if RD {
            // R_D 的复制恒等式多出 3 / (√z (z+λ))。补偿各次加法的舍入。
            let next_z = base + weight * dz;
            let term = (rd_factor * weight / sqrt_z) / next_z - roundoff;
            let next_sum = sum + term;
            if next_sum.is_infinite() {
                return next_sum;
            }
            roundoff = (next_sum - sum) - term;
            sum = next_sum;
        }
    }
}

// 在积分中令 s=z/(t+z)。取出 z 的幂后，余下 (1-us)^(-1/2)(1-vs)^(-1/2)，
// 其第 n 阶系数的积分权重为 order/(order+2n)。对该乘积求导即得下面的递推。
// 系数绝对值 ≤ max(|u|,|v|)^n，六阶截断的余项 ≤ 256^(-7)/(1-1/256)。
fn local_series(u: f64, v: f64, order: f64) -> f64 {
    let mean = 0.5 * (u + v);
    let product = u * v;
    let mut previous = 1.0;
    let mut coefficient = mean;
    let mut correction = coefficient * order / (order + 2.0);
    for n in 1..6 {
        let n = f64::from(n);
        let next = ((2.0 * n + 1.0) * mean * coefficient - n * product * previous) / (n + 1.0);
        correction += next * order / (order + 2.0 * (n + 1.0));
        previous = coefficient;
        coefficient = next;
    }
    1.0 + correction
}

/// 计算互补参数 `mc ∈ [0,1]` 对应的 (B(m), D(m))，其中 m = 1 − mc。
/// 当 m < 1.11×10⁻¹⁶ 时两者均取 π/4，mc 的计算下限为 1.11×10⁻³²。
/// 端点约定来自 `ellip_bd`（`m_hertz.f90:504–1005`）。
/// B = mc·R_D(0,1,mc)/3、D = R_D(0,mc,1)/3 见 [DLMF 19.25.1](https://dlmf.nist.gov/19.25.E1)。
pub fn assoc_bd(mc: f64) -> (f64, f64) {
    if 1.0 - mc < 1.11e-16 {
        return (FRAC_PI_4, FRAC_PI_4);
    }
    let mc = if mc < 1.11e-32 { 1.11e-32 } else { mc };
    // B 的第一次复制有 λ=√mc，首项化为 1/(1+λ) = 1−λ/(1+λ)。
    // 将后一个小量和余项合并后再加 1，使极扁椭圆的 B 仍能准确舍入。
    let root = mc.sqrt();
    let x = 0.25 * root;
    let y = 0.25 * (1.0 + root);
    let z = 0.25 * (mc + root);
    let offset = root / (1.0 + root);
    let b = 1.0 + (carlson::<true>(x, y, z, 0.25 * mc) - offset);
    let d = carlson::<true>(0.0, mc, 1.0, 1.0);
    (b, d)
}
