use super::{Geometry, Hertz3dInput, NormalLoad, TINY};
use std::fmt;

/// `hzcalc3d`、`bisec` 和 `elliptic_to_curv` 的输入或区间错误
/// （`m_hertz.f90:96–214,296–381,412–416`）。
#[derive(Clone, Debug, PartialEq)]
pub enum HertzError {
    /// 输入含无穷或 NaN（进入 `hzcalc3d:296` 等计算之前检查）。
    NonFiniteInput {
        /// 非有限参数名，沿用解中的物理量名称（`hzcalc3d:279–287`）。
        name: &'static str,
        /// 收到的原值（`hzcalc3d:273–276`）。
        value: f64,
    },
    /// 组合弹性模量须为正（`hzsol:45`、`hzcalc3d:326`）。
    NonPositiveModulus,
    /// 二分容差须在开区间 (0,1) 中（`bisec:408`）。
    InvalidTolerance,
    /// 至少一个组合曲率低于 [`TINY`]（`hzcalc3d:300–304`）。
    CurvatureTooSmall,
    /// 给定的半轴须均为正（`hzcalc3d:347–356`）。
    NonPositiveSemiAxis,
    /// 给定曲率时法向力不能为负（`hzcalc3d:326`）。
    NegativeForce,
    /// 给定半轴时法向力须为正（`hzcalc3d:361`）。
    NonPositiveForce,
    /// 给定半轴时压入量须为正（`hzcalc3d:364–365`）。
    NonPositivePenetration,
    /// 目标半轴比须为正（`elliptic_to_curv:139–186`）。
    NonPositiveAspectRatio,
    /// 当前区间两端的曲率比未包住目标值（`bisec:412–416`）。
    BracketLost,
}

impl fmt::Display for HertzError {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        let message = match self {
            Self::NonFiniteInput { name, value } => {
                return write!(f, "参数 {name} 非有限（{value}）")
            }
            Self::NonPositiveModulus => "组合弹性模量须为正",
            Self::InvalidTolerance => "二分容差须大于 0 且小于 1",
            Self::CurvatureTooSmall => "组合曲率低于下限 TINY",
            Self::NonPositiveSemiAxis => "两个接触半轴均须为正",
            Self::NegativeForce => "曲率分支的法向力不能为负",
            Self::NonPositiveForce => "半轴分支的法向力须为正",
            Self::NonPositivePenetration => "半轴分支的压入量须为正",
            Self::NonPositiveAspectRatio => "目标半轴比须为正",
            Self::BracketLost => "二分区间未包住目标曲率比",
        };
        f.write_str(message)
    }
}

impl std::error::Error for HertzError {}

pub(super) fn finite(name: &'static str, value: f64) -> Result<(), HertzError> {
    if value.is_finite() {
        Ok(())
    } else {
        Err(HertzError::NonFiniteInput { name, value })
    }
}

pub(super) fn valid_tolerance(epshz: f64) -> Result<(), HertzError> {
    if 0.0 < epshz && epshz < 1.0 {
        Ok(())
    } else {
        Err(HertzError::InvalidTolerance)
    }
}

impl Hertz3dInput {
    pub(super) fn validate(&self) -> Result<(), HertzError> {
        finite("e_star", self.e_star)?;
        finite("epshz", self.epshz)?;
        match self.geometry {
            Geometry::Curvatures { a1, b1 } => {
                finite("a1", a1)?;
                finite("b1", b1)?;
            }
            Geometry::SemiAxes { aa, bb } => {
                finite("aa", aa)?;
                finite("bb", bb)?;
            }
        }
        match self.load {
            NormalLoad::Penetration(p) => finite("pen", p)?,
            NormalLoad::Force(f) => finite("fn_total", f)?,
        }

        if self.e_star <= 0.0 {
            return Err(HertzError::NonPositiveModulus);
        }
        valid_tolerance(self.epshz)?;
        match (self.geometry, self.load) {
            (Geometry::Curvatures { a1, b1 }, _) if a1.min(b1) < TINY => {
                Err(HertzError::CurvatureTooSmall)
            }
            (Geometry::SemiAxes { aa, bb }, _) if aa <= 0.0 || bb <= 0.0 => {
                Err(HertzError::NonPositiveSemiAxis)
            }
            (Geometry::Curvatures { .. }, NormalLoad::Force(f)) if f < 0.0 => {
                Err(HertzError::NegativeForce)
            }
            (Geometry::SemiAxes { .. }, NormalLoad::Force(f)) if f <= 0.0 => {
                Err(HertzError::NonPositiveForce)
            }
            (Geometry::SemiAxes { .. }, NormalLoad::Penetration(p)) if p <= 0.0 => {
                Err(HertzError::NonPositivePenetration)
            }
            _ => Ok(()),
        }
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::hertz::{bisect_modulus, hertz3d, hertz3d_from_aspect, EPSHZ_HZSOL};
    use Geometry::{Curvatures, SemiAxes};
    use NormalLoad::{Force, Penetration};

    #[test]
    fn domain_errors_in_contract_order() {
        let args = Hertz3dInput {
            e_star: 1.0,
            epshz: EPSHZ_HZSOL,
            geometry: Curvatures { a1: 1.0, b1: 1.0 },
            load: Force(-1.0),
        };
        let axes = SemiAxes { aa: 1.0, bb: 1.0 };
        for (input, error) in [
            (
                Hertz3dInput {
                    e_star: 0.0,
                    epshz: 1.0,
                    ..args
                },
                HertzError::NonPositiveModulus,
            ),
            (
                Hertz3dInput {
                    epshz: 1.0,
                    geometry: Curvatures { a1: 0.0, b1: 1.0 },
                    ..args
                },
                HertzError::InvalidTolerance,
            ),
            (
                Hertz3dInput {
                    geometry: Curvatures {
                        a1: TINY / 2.0,
                        b1: 1.0,
                    },
                    ..args
                },
                HertzError::CurvatureTooSmall,
            ),
            (
                Hertz3dInput {
                    geometry: SemiAxes { aa: 0.0, bb: 1.0 },
                    ..args
                },
                HertzError::NonPositiveSemiAxis,
            ),
            (args, HertzError::NegativeForce),
            (
                Hertz3dInput {
                    geometry: axes,
                    load: Force(0.0),
                    ..args
                },
                HertzError::NonPositiveForce,
            ),
            (
                Hertz3dInput {
                    geometry: axes,
                    load: Penetration(-1.0),
                    ..args
                },
                HertzError::NonPositivePenetration,
            ),
        ] {
            assert_eq!(hertz3d(&input), Err(error));
        }
        for eps in [-1.0, 0.0, 1.0, 1.1] {
            assert_eq!(bisect_modulus(1.5, eps), Err(HertzError::InvalidTolerance));
        }
        for y in [-0.25, 1.25] {
            assert_eq!(bisect_modulus(y, EPSHZ_HZSOL), Err(HertzError::BracketLost));
        }
        assert_eq!(
            hertz3d_from_aspect(1.0, EPSHZ_HZSOL, 1.0, 0.0, Force(1.0)),
            Err(HertzError::NonPositiveAspectRatio)
        );
    }

    #[test]
    fn nonfinite_inputs_take_precedence_and_keep_the_value() {
        let args = Hertz3dInput {
            e_star: -1.0,
            epshz: 0.0,
            geometry: Curvatures { a1: 0.0, b1: 1.0 },
            load: Force(-1.0),
        };
        let v = f64::INFINITY;
        for (input, name) in [
            (Hertz3dInput { e_star: v, ..args }, "e_star"),
            (Hertz3dInput { epshz: v, ..args }, "epshz"),
            (
                Hertz3dInput {
                    geometry: Curvatures { a1: v, b1: 1.0 },
                    ..args
                },
                "a1",
            ),
            (
                Hertz3dInput {
                    geometry: Curvatures { a1: 1.0, b1: v },
                    ..args
                },
                "b1",
            ),
            (
                Hertz3dInput {
                    geometry: SemiAxes { aa: v, bb: 1.0 },
                    ..args
                },
                "aa",
            ),
            (
                Hertz3dInput {
                    geometry: SemiAxes { aa: -1.0, bb: v },
                    ..args
                },
                "bb",
            ),
            (
                Hertz3dInput {
                    load: Force(v),
                    ..args
                },
                "fn_total",
            ),
            (
                Hertz3dInput {
                    load: Penetration(v),
                    ..args
                },
                "pen",
            ),
        ] {
            assert_eq!(
                hertz3d(&input),
                Err(HertzError::NonFiniteInput { name, value: v })
            );
        }
        let nan = f64::NAN;
        for (error, field) in [
            (bisect_modulus(nan, 0.0).unwrap_err(), "y"),
            (bisect_modulus(0.5, nan).unwrap_err(), "epshz"),
            (
                hertz3d_from_aspect(-1.0, 0.0, 0.0, nan, Force(-1.0)).unwrap_err(),
                "aob",
            ),
        ] {
            assert!(
                matches!(error, HertzError::NonFiniteInput { name, value } if name == field && value.to_bits() == nan.to_bits())
            );
        }
    }
}
