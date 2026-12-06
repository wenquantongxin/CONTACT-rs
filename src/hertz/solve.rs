use super::{
    bisect_modulus, eli, Geometry, Hertz3dInput, Hertz3dSolution, Hertz3dTrace, HertzError,
    NormalLoad, PENMIN,
};
use std::f64::consts::PI;

/// 根据给定曲率或半轴求三维点接触解（`m_hertz.f90` 的 `hzcalc3d:268–383`）。
/// 给定曲率时，零力或非正压入量对应空接触。给定半轴时，正压入量至少取 [`PENMIN`]。
///
/// # 错误
///
/// 所有输入须有限，弹性模量须为正，二分容差须在 (0,1) 内。
/// 曲率须达到 [`super::TINY`] 且给定力须非负。给定的半轴及其对应载荷须为正。
pub fn hertz3d(input: &Hertz3dInput) -> Result<Hertz3dSolution, HertzError> {
    hertz3d_traced(input).map(|(solution, _)| solution)
}

/// 求三维点接触解，并记录椭圆参数、方向和二分判定
/// （`m_hertz.f90` 的 `hzcalc3d:296–381`、`bisec:387–443`）。
/// 输入范围与 [`hertz3d`] 相同。
pub fn hertz3d_traced(input: &Hertz3dInput) -> Result<(Hertz3dSolution, Hertz3dTrace), HertzError> {
    input.validate()?;
    match input.geometry {
        Geometry::Curvatures { a1, b1 } => from_curvatures(input, a1, b1),
        Geometry::SemiAxes { aa, bb } => Ok(from_semi_axes(input, aa, bb)),
    }
}

// 力和压入量公式各自的分子也用于半轴分支反求 rho。
fn force_numerator(cp: f64, e_star: f64, sqrtg: f64) -> f64 {
    4.0 * PI * (cp * cp * cp) * e_star * sqrtg
}

fn penetration_numerator(cp: f64, sqrtg: f64, ellipk: f64) -> f64 {
    let short_axis = cp * sqrtg;
    2.0 * (short_axis * short_axis) * ellipk
}

fn from_curvatures(
    input: &Hertz3dInput,
    a1: f64,
    b1: f64,
) -> Result<(Hertz3dSolution, Hertz3dTrace), HertzError> {
    let zbla = b1 <= a1;
    let y = if zbla { b1 / a1 } else { a1 / b1 };
    let (trip, bis) = bisect_modulus(y, input.epshz)?;
    let k = bis.x;
    let g = (1.0 - k * k).max(1e-40).sqrt();
    let sqrtg = g.sqrt();
    let rho = 2.0 / (a1 + b1);

    let (cp, pen, fn_total) = match input.load {
        // 显式处理空接触，使极端曲率或模量下也返回零载荷解。
        NormalLoad::Force(f) if f == 0.0 => (0.0, 0.0, f),
        NormalLoad::Penetration(p) if p <= 0.0 => (0.0, p, 0.0),
        NormalLoad::Force(f) => {
            let cp = ((3.0 * f.max(0.0) * rho * trip.ellipe) / (4.0 * PI * input.e_star * sqrtg))
                .powf(1.0 / 3.0);
            let pen = penetration_numerator(cp, sqrtg, trip.ellipk) / (rho * trip.ellipe);
            (cp, pen, f)
        }
        NormalLoad::Penetration(p) => {
            let cp =
                ((p.max(0.0) * rho * trip.ellipe) / (2.0 * trip.ellipk * (sqrtg * sqrtg))).sqrt();
            let f = force_numerator(cp, input.e_star, sqrtg) / (3.0 * rho * trip.ellipe);
            (cp, p, f)
        }
    };
    let (aa, bb) = if zbla {
        (cp * sqrtg, cp / sqrtg)
    } else {
        (cp / sqrtg, cp * sqrtg)
    };
    let solution = Hertz3dSolution {
        a1,
        b1,
        aa,
        bb,
        pen,
        fn_total,
        cp,
        rho,
    };
    let trace = Hertz3dTrace {
        y,
        k,
        ellipk: trip.ellipk,
        ellipe: trip.ellipe,
        g,
        sqrtg,
        zbla,
        penetration_clamped: false,
        bisection: Some(bis),
    };
    Ok((solution, trace))
}

fn from_semi_axes(input: &Hertz3dInput, aa: f64, bb: f64) -> (Hertz3dSolution, Hertz3dTrace) {
    let zbla = bb <= aa;
    let g = if zbla { bb / aa } else { aa / bb };
    let sqrtg = g.sqrt();
    let k = (1.0 - g * g).sqrt();
    let trip = eli(k);
    let y = trip.eli;
    let cp = (aa * bb).sqrt();

    let (rho, pen, fn_total, penetration_clamped) = match input.load {
        NormalLoad::Force(f) => {
            let rho = force_numerator(cp, input.e_star, sqrtg) / (3.0 * f * trip.ellipe);
            let pen = penetration_numerator(cp, sqrtg, trip.ellipk) / (rho * trip.ellipe);
            (rho, pen, f, false)
        }
        NormalLoad::Penetration(p) => {
            let pen = p.max(PENMIN);
            let rho = penetration_numerator(cp, sqrtg, trip.ellipk) / (pen * trip.ellipe);
            let f = force_numerator(cp, input.e_star, sqrtg) / (3.0 * rho * trip.ellipe);
            (rho, pen, f, p < PENMIN)
        }
    };
    let apb = 2.0 / rho;
    let ama = apb / (y + 1.0);
    let ami = y * ama;
    let (a1, b1) = if zbla { (ami, ama) } else { (ama, ami) };
    let solution = Hertz3dSolution {
        a1,
        b1,
        aa,
        bb,
        pen,
        fn_total,
        cp,
        rho,
    };
    let trace = Hertz3dTrace {
        y,
        k,
        ellipk: trip.ellipk,
        ellipe: trip.ellipe,
        g,
        sqrtg,
        zbla,
        penetration_clamped,
        bisection: None,
    };
    (solution, trace)
}
