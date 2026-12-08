use super::{NormalControl, NormalError, UniformGrid};

/// I=0 时初始接触集估计的输入（`m_sdis.f90:818–1007`）。
#[derive(Clone, Copy, Debug)]
pub struct ContactEstimate<'a> {
    /// 潜在接触区的均匀网格。
    pub grid: UniformGrid,
    /// 逐单元的未变形距离，按 x 最快排列。
    pub h: &'a [f64],
    /// 给定法向力或压入量。
    pub control: NormalControl,
    /// 组合剪切模量 G。
    pub shear_modulus: f64,
    /// 组合泊松比 ν。
    pub nu: f64,
    /// 二维力控的等效半径 rm。逐单元指定距离时取 1，二次型取 0.5/max(1e-6,b1)。
    /// 各控制方式均要求此值有限且为正。
    pub radius: f64,
}

/// 按 `eldiv0`（`m_sdis.f90:698–721,818–1007`）估计 NormCG 初始接触集。
/// 可将返回的掩码与全零压力组成 [`super::InitialState`]。压入控制直接比较高度，
/// 二维力控使用半径公式，三维力控二分估计真实压入量。
pub fn estimate_initial_contact(input: &ContactEstimate<'_>) -> Result<Vec<bool>, NormalError> {
    let grid = input.grid;
    let load = match input.control {
        NormalControl::Force(f) | NormalControl::Penetration(f) => f,
    };
    let g = input.shear_modulus;
    if [grid.dx, grid.dy, g, input.nu, input.radius, load]
        .iter()
        .chain(input.h)
        .any(|x| !x.is_finite())
    {
        return Err(NormalError::NonFiniteInput);
    }
    if grid.mx == 0 || grid.my == 0 || grid.dx <= 0.0 || grid.dy <= 0.0 {
        return Err(NormalError::InvalidGrid);
    }
    let n = grid
        .mx
        .checked_mul(grid.my)
        .ok_or(NormalError::InvalidGrid)?;
    if n != input.h.len() {
        return Err(NormalError::LengthMismatch);
    }
    if g <= 0.0 {
        return Err(NormalError::NonPositiveModulus);
    }
    if matches!(input.control, NormalControl::Force(f) if f <= 0.0) {
        return Err(NormalError::NonPositiveForce);
    }
    if input.radius <= 0.0 {
        return Err(NormalError::InvalidEstimate);
    }
    let min = input
        .h
        .iter()
        .copied()
        .reduce(|a, b| if b < a { b } else { a })
        .unwrap();
    const FACPEN: f64 = 0.60_f32 as f64;
    let inside = |h: f64, pen: f64| h - min < FACPEN * pen;
    let pen = match input.control {
        NormalControl::Penetration(p) => p - min,
        NormalControl::Force(f) if grid.my == 1 => {
            let cdy = 0.35 - 0.05 * (grid.dy.ln() - 200_f64.ln());
            ((f / g) / grid.dy * (1.0 - input.nu)
                / 0.6
                / cdy
                / input.radius.powf(f64::from(0.1_f32)))
            .powf(f64::from(0.926_f32))
        }
        NormalControl::Force(f) => {
            let force = f / g;
            // 生产库先将 C·(1−ν) 展开，并在二分循环中把除法提到循环外。
            // fnmid 接近给定力时，这一舍入顺序可改变区间分支（m_sdis.f90:903–962）。
            let c = 0.75 * std::f64::consts::PI.sqrt();
            let fac = c - c * input.nu;
            let inv_fac = 1.0 / fac;
            let area = grid.dx * grid.dy;
            let root_area = |p| {
                let count = input.h.iter().filter(|&&h| inside(h, p)).count();
                (area * count as f64).sqrt()
            };
            let (mut low, mut high) = (0.0, fac * force / area.sqrt());
            let (mut flow, mut fhigh) = (0.0, high * root_area(high) / fac);
            let mut iterations = 0;
            while iterations < 50 && (fhigh - flow).abs() > f64::from(0.01_f32) * force {
                iterations += 1;
                let mid = 0.5 * (high + low);
                let fmid = (mid * inv_fac) * root_area(mid);
                if fmid < force {
                    (low, flow) = (mid, fmid);
                } else {
                    (high, fhigh) = (mid, fmid);
                }
            }
            high
        }
    };
    Ok(input.h.iter().map(|&h| inside(h, pen)).collect())
}

#[cfg(test)]
mod tests {
    use super::*;
    use NormalControl::{Force, Penetration};

    fn estimate(h: &[f64]) -> ContactEstimate<'_> {
        ContactEstimate {
            grid: UniformGrid {
                mx: 2,
                my: 2,
                dx: 1.0,
                dy: 1.0,
            },
            h,
            control: Force(1.0),
            shear_modulus: 1.0,
            nu: 0.25,
            radius: 1.0,
        }
    }

    #[test]
    fn force_bisection_resolves_one_ulp_below_target() {
        // fnmid 贴近目标时，先除 fac 将使它恰好等于目标，遗漏最后一个单元。
        let mut h = [0.; 65];
        h[64] = 0.00438;
        let input = ContactEstimate {
            grid: UniformGrid {
                mx: 13,
                my: 5,
                dx: 0.2,
                dy: 0.2,
            },
            h: &h,
            control: Force(1000.),
            shear_modulus: 82000.,
            nu: 0.28,
            radius: 1.,
        };
        assert_eq!(estimate_initial_contact(&input).unwrap(), vec![true; 65]);
    }

    #[test]
    fn penetration_uses_strict_comparison_and_single_precision_facpen() {
        let h = [0.60000001, 0.0, f64::from(0.60_f32), 0.0];
        let mut p = estimate(&h);
        p.control = Penetration(1.0);
        assert_eq!(
            estimate_initial_contact(&p).unwrap(),
            [true, true, false, true]
        );
        p.control = Penetration(0.0);
        assert_eq!(estimate_initial_contact(&p).unwrap(), [false; 4]);
    }

    #[test]
    fn strip_force_uses_both_single_precision_exponents() {
        // dy=200 时 cdy=0.35。两个高度分别位于默认实数指数和双精度指数所给阈值之间。
        for (radius, height, inside) in [
            (1.0, 0.0010663437158, true),
            (333.0, 0.00062275737054, false),
        ] {
            let h = [0.0, height];
            let mut p = estimate(&h);
            p.grid.my = 1;
            p.grid.dy = 200.0;
            p.shear_modulus = 16.0;
            p.nu = 0.28;
            p.radius = radius;
            assert_eq!(estimate_initial_contact(&p).unwrap(), [true, inside]);
        }
    }

    #[test]
    fn spatial_force_uses_upper_bisection_bracket_with_strict_height_cutoff() {
        let h = [4.0, 4.125, 9.0, 14.0];
        assert_eq!(
            estimate_initial_contact(&estimate(&h)).unwrap(),
            [true, true, false, false]
        );
        // 面积 1、ν=0.25；若中点恰好跨越第二单元，离散计数会使力跳变。
        let h = [0.0, 0.51, 3.0, 4.0];
        assert_eq!(
            estimate_initial_contact(&estimate(&h)).unwrap(),
            [true, true, false, false]
        );
    }

    #[test]
    fn estimate_rejects_invalid_inputs_even_if_radius_is_unused() {
        use NormalError::*;
        let p = estimate(&[0.0; 4]);
        for bad in [
            ContactEstimate {
                h: &[0.0, 0.0, f64::NAN, 0.0],
                ..p
            },
            ContactEstimate {
                control: Force(f64::INFINITY),
                ..p
            },
            ContactEstimate {
                control: Penetration(f64::NAN),
                ..p
            },
            ContactEstimate {
                shear_modulus: f64::NAN,
                ..p
            },
            ContactEstimate {
                nu: f64::NEG_INFINITY,
                ..p
            },
            ContactEstimate {
                radius: f64::NAN,
                ..p
            },
            ContactEstimate {
                grid: UniformGrid {
                    dx: f64::NAN,
                    ..p.grid
                },
                ..p
            },
        ] {
            assert_eq!(estimate_initial_contact(&bad), Err(NonFiniteInput));
        }
        for grid in [
            UniformGrid { mx: 0, ..p.grid },
            UniformGrid { my: 0, ..p.grid },
            UniformGrid { dx: -0.5, ..p.grid },
            UniformGrid { dy: 0.0, ..p.grid },
            UniformGrid {
                mx: usize::MAX,
                ..p.grid
            },
        ] {
            assert_eq!(
                estimate_initial_contact(&ContactEstimate { grid, ..p }),
                Err(InvalidGrid)
            );
        }
        for (bad, error) in [
            (ContactEstimate { h: &[1.0], ..p }, LengthMismatch),
            (
                ContactEstimate {
                    shear_modulus: 0.0,
                    ..p
                },
                NonPositiveModulus,
            ),
            (
                ContactEstimate {
                    control: Force(0.0),
                    ..p
                },
                NonPositiveForce,
            ),
            (
                ContactEstimate {
                    radius: 0.0,
                    control: Penetration(1.0),
                    ..p
                },
                InvalidEstimate,
            ),
        ] {
            assert_eq!(estimate_initial_contact(&bad), Err(error));
        }
    }
}
