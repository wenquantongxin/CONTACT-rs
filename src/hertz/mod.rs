//! 三维 Hertz 点接触核，对应 `m_hertz.f90:96–214, 273–443, 447–473`。
//! 曲率、半轴、法向力和弹性模量应使用自洽的单位，CONTACT 默认使用 mm 和 N。

mod aspect;
pub mod elliptic;
mod error;
mod modulus;
mod solve;

pub use aspect::{hertz3d_from_aspect, AspectSolve};
pub use error::HertzError;
pub use modulus::{bisect_modulus, eli, BisectionTrace, EllipticTriple};
pub use solve::{hertz3d, hertz3d_traced};

use std::f64::consts::PI;

/// 曲率下限，也是空接触半轴的判据（`m_globals.f90:36`，`hzcalc3d:300`、`hzsol:78`）。
pub const TINY: f64 = 1.0e-20;
/// 给定半轴时的最小正压入量，单位 mm（`m_hertz.f90` 的 `hzcalc3d:289,364`）。
pub const PENMIN: f64 = 1.0e-9;
/// `hzsol` 将默认单精度字面量转为双精度后的容差（`m_hertz.f90:43`）。
pub const EPSHZ_HZSOL: f64 = 1.0e-9_f32 as f64;
/// `kpec_equiv_ellipse` 和 `snorm_analyn_method` 调用 `hzcalc3d` 时的容差（`m_snorm.f90:786,881,931`）。
pub const EPSHZ_SNORM: f64 = 1.0e-6;

/// 给定的接触几何量（`m_hertz.f90` 的 `hzcalc3d:278–288`）。
#[derive(Clone, Copy, Debug, PartialEq)]
pub enum Geometry {
    /// 给定组合曲率，IPOTCN = −1（`hzcalc3d:296–342`）。
    Curvatures {
        /// 滚动方向的组合曲率（`hzcalc3d:280`）。
        a1: f64,
        /// 横向的组合曲率（`hzcalc3d:281`）。
        b1: f64,
    },
    /// 给定接触椭圆半轴，IPOTCN = −3（`hzcalc3d:343–381`）。
    SemiAxes {
        /// 滚动方向的半轴（`hzcalc3d:282`）。
        aa: f64,
        /// 横向的半轴（`hzcalc3d:283`）。
        bb: f64,
    },
}

/// 法向载荷控制方式（`m_hertz.f90` 的 `hzcalc3d:279,326–332,360–367`）。
#[derive(Clone, Copy, Debug, PartialEq)]
pub enum NormalLoad {
    /// 给定压入量，N = 0（`hzcalc3d:329–330,364–366`）。
    Penetration(f64),
    /// 给定法向总力，N = 1（`hzcalc3d:326–327,361–362`）。
    Force(f64),
}

/// 三维点接触输入（`m_hertz.f90` 的 `hzcalc3d:269–288`）。
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct Hertz3dInput {
    /// 组合弹性模量 G/(1−ν)（`hzsol:45`）。
    pub e_star: f64,
    /// 模数二分的绝对区间宽度容差（`bisec:408`）。
    pub epshz: f64,
    /// 曲率或半轴（`hzcalc3d:278–283`）。
    pub geometry: Geometry,
    /// 压入量或法向总力（`hzcalc3d:279`）。
    pub load: NormalLoad,
}

/// 点接触解（`m_hertz.f90` 的 `hzcalc3d:273–288`）。
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct Hertz3dSolution {
    /// 滚动方向的组合曲率（`hzcalc3d:280`）。
    pub a1: f64,
    /// 横向的组合曲率（`hzcalc3d:281`）。
    pub b1: f64,
    /// 滚动方向的接触半轴（`hzcalc3d:282`）。
    pub aa: f64,
    /// 横向的接触半轴（`hzcalc3d:283`）。
    pub bb: f64,
    /// 压入量（`hzcalc3d:279,327,362–365`）。
    pub pen: f64,
    /// 法向总力（`hzcalc3d:287,330,366`）。
    pub fn_total: f64,
    /// 等效接触半径 √(aa·bb)（`hzcalc3d:284,326–329,356`）。
    pub cp: f64,
    /// 等效曲率半径 2/(a1+b1)（`hzcalc3d:286,320,361–365`）。
    pub rho: f64,
}

impl Hertz3dSolution {
    /// 半轴比 aa/bb，两半轴均不超过 [`TINY`] 时取 1（`m_hertz.f90` 的 `hzsol:77–83`）。
    pub fn aspect_ratio(&self) -> f64 {
        if self.aa <= TINY && self.bb <= TINY {
            1.0
        } else {
            self.aa / self.bb
        }
    }

    /// Hertz 椭圆中心的最大压力，任一半轴为零时取零（`m_solvpt.f90` 的 `modif_fastrip:1094`）。
    pub fn max_pressure(&self) -> f64 {
        if self.aa == 0.0 || self.bb == 0.0 {
            0.0
        } else {
            1.5 * self.fn_total / (PI * self.aa * self.bb)
        }
    }
}

/// 求解中的几何量和分支选择（`m_hertz.f90` 的 `hzcalc3d:306–321,347–365`）。
#[derive(Clone, Debug, PartialEq)]
pub struct Hertz3dTrace {
    /// 小曲率与大曲率之比（`hzcalc3d:306–312,355`）。
    pub y: f64,
    /// 椭圆模数（`hzcalc3d:317,354`）。
    pub k: f64,
    /// 第一类完全椭圆积分 K（`eli:470–471`）。
    pub ellipk: f64,
    /// 第二类完全椭圆积分 E（`eli:470–472`）。
    pub ellipe: f64,
    /// 短半轴与长半轴之比（`hzcalc3d:318,347–352`）。
    pub g: f64,
    /// g 的平方根（`hzcalc3d:319,353`）。
    pub sqrtg: f64,
    /// 曲率分支记录 b1 ≤ a1，半轴分支记录 bb ≤ aa（`hzcalc3d:306,347`）。
    pub zbla: bool,
    /// 给定半轴时是否将正压入量提高到 [`PENMIN`]（`hzcalc3d:364`）。
    pub penetration_clamped: bool,
    /// 曲率分支的二分记录（`hzcalc3d:315`）。
    pub bisection: Option<BisectionTrace>,
}

#[cfg(test)]
mod tests;
