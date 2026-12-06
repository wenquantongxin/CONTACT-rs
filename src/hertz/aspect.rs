use super::error::finite;
use super::{hertz3d, Geometry, Hertz3dInput, Hertz3dSolution, HertzError, NormalLoad, TINY};

/// 由 a1 和目标半轴比反求 b1 的结果（`m_hertz.f90` 的 `elliptic_to_curv:96–214`）。
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct AspectSolve {
    /// 末次调用曲率分支所得的接触解（`elliptic_to_curv:123,150,171,193`）。
    pub solution: Hertz3dSolution,
    /// 扩展区间和试位法共用的迭代计数，初次求解除外（`elliptic_to_curv:121–123,145–193`）。
    pub iterations: u32,
    /// 半轴比是否满足相对容差 10·epshz，空接触按半轴比 1 判断（`elliptic_to_curv:125–128,186`）。
    pub converged: bool,
}

/// 给定滚动方向曲率和半轴比 aa/bb，求另一曲率及接触解
/// （IPOTCN = −2，`m_hertz.f90` 的 `elliptic_to_curv:96–214`）。
/// aob 须为有限正数。扩展区间与试位法共用计数器，最多迭代 101 次。
/// 达到次数上限时仍返回末次解，可从 [`AspectSolve::converged`] 判断精度。
pub fn hertz3d_from_aspect(
    e_star: f64,
    epshz: f64,
    a1: f64,
    aob: f64,
    load: NormalLoad,
) -> Result<AspectSolve, HertzError> {
    finite("aob", aob)?;
    let solve = |b1| {
        hertz3d(&Hertz3dInput {
            e_star,
            epshz,
            geometry: Geometry::Curvatures { a1, b1 },
            load,
        })
    };
    let mut solution = solve(a1)?;
    if aob <= 0.0 {
        return Err(HertzError::NonPositiveAspectRatio);
    }
    let tolerance = (10.0 * epshz) * aob;
    let mut iterations = 0;
    if solution.aa < TINY && solution.bb < TINY {
        return Ok(AspectSolve {
            solution,
            iterations,
            converged: (solution.aspect_ratio() - aob).abs() <= tolerance,
        });
    }

    let mut ratio = solution.aa / solution.bb;
    let mut previous = (solution.b1, ratio);
    let (mut low, mut high) = if ratio > aob {
        while iterations <= 100 && ratio > aob {
            iterations += 1;
            previous = (solution.b1, ratio);
            solution = solve(solution.b1 * 0.5)?;
            ratio = solution.aa / solution.bb;
        }
        ((solution.b1, ratio), previous)
    } else {
        while iterations <= 100 && ratio < aob {
            iterations += 1;
            previous = (solution.b1, ratio);
            solution = solve(solution.b1 * 2.0)?;
            ratio = solution.aa / solution.bb;
        }
        (previous, (solution.b1, ratio))
    };

    while iterations <= 100 && (ratio - aob).abs() > tolerance {
        iterations += 1;
        let (b1_low, ratio_low) = low;
        let (b1_high, ratio_high) = high;
        let slope = (ratio_high - ratio_low) / (b1_high - b1_low);
        let b1 = b1_low + (aob - ratio_low) / slope;
        solution = solve(b1)?;
        ratio = solution.aa / solution.bb;
        if ratio > aob {
            high = (b1, ratio);
        } else {
            low = (b1, ratio);
        }
    }
    Ok(AspectSolve {
        solution,
        iterations,
        converged: (ratio - aob).abs() <= tolerance,
    })
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::hertz::EPSHZ_HZSOL;

    #[test]
    fn brackets_both_orientations_and_refines_each_load() {
        for load in [NormalLoad::Force(32.0), NormalLoad::Penetration(1.0)] {
            let solve = |ratio| hertz3d_from_aspect(12.0, EPSHZ_HZSOL, 0.125, ratio, load).unwrap();
            // 目标恰为区间端点时，初值、减半和加倍分别需要 0、1、1 次迭代。
            for (b1, iterations) in [(0.125, 0), (0.0625, 1), (0.25, 1)] {
                let solution = hertz3d(&Hertz3dInput {
                    e_star: 12.0,
                    epshz: EPSHZ_HZSOL,
                    geometry: Geometry::Curvatures { a1: 0.125, b1 },
                    load,
                })
                .unwrap();
                assert_eq!(
                    solve(solution.aspect_ratio()),
                    AspectSolve {
                        solution,
                        iterations,
                        converged: true
                    }
                );
            }
            for ratio in [0.6, 1.8] {
                let result = solve(ratio);
                assert!(result.converged && result.iterations > 1);
                assert!(
                    (result.solution.aspect_ratio() - ratio).abs() <= 10.0 * EPSHZ_HZSOL * ratio
                );
                assert_eq!(result.solution.a1, 0.125);
            }
        }
    }

    #[test]
    fn empty_contact_and_iteration_exhaustion() {
        for (ratio, converged) in [(1.0, true), (2.0, false)] {
            let empty =
                hertz3d_from_aspect(1.0, EPSHZ_HZSOL, 1.0, ratio, NormalLoad::Penetration(-1.0))
                    .unwrap();
            assert_eq!((empty.iterations, empty.converged), (0, converged));
            assert_eq!(
                (empty.solution.b1, empty.solution.cp, empty.solution.pen),
                (1.0, 0.0, -1.0)
            );
        }
        let limited =
            hertz3d_from_aspect(1.0, EPSHZ_HZSOL, 1.0, 1e6, NormalLoad::Force(1.0)).unwrap();
        assert_eq!((limited.iterations, limited.converged), (101, false));
        assert_eq!(limited.solution.b1, 2.0_f64.powi(101));
    }
}
