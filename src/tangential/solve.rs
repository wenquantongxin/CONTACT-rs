use super::cg::{self, Fields};
use super::operators::{length, scalar, validate, Kernel};
use super::{ElementState, Pair, ShiftProblem, TangentialError, TangentialSolution};
use crate::influence::{fft_preconditioner_tangential, InfluenceError};
use crate::normal::Preconditioner;
use std::f64::consts::SQRT_2;

// 返回外层约束是否满足。若 T5 已经改变集合，T7 留待下次 TangCG 后再检查。
pub(super) fn check_outer(
    kernel: &Kernel<'_>,
    fields: &mut Fields,
    mu: f64,
    err: f64,
    unit: Pair,
) -> bool {
    let tol = SQRT_2 * err;
    let mut ready = true;
    for ((state, p), site) in fields
        .state
        .iter_mut()
        .zip(&mut fields.traction)
        .zip(&kernel.sites)
    {
        if *state == ElementState::Adhesion {
            let norm = length(*p);
            if norm >= site.bound + tol {
                *state = ElementState::Slip;
                // m_stang.f90:436–441。这里依次乘 μ 和 pn，保留 T5 的结合顺序。
                p[0] = p[0] * mu * site.pn / norm;
                p[1] = p[1] * mu * site.pn / norm;
                ready = false;
            }
        }
    }
    if !ready {
        return false;
    }
    let tol1 = err * 2.0 * unit[0].abs();
    let tol2 = err * 2.0 * unit[1].abs();
    for ((state, p), s) in fields
        .state
        .iter_mut()
        .zip(&fields.traction)
        .zip(&fields.slip)
    {
        if *state == ElementState::Slip {
            let tol = tol1 * p[0].abs() + tol2 * p[1].abs() + err * (s[0].abs() + s[1].abs());
            if scalar(*s, *p) > tol {
                *state = ElementState::Adhesion;
                ready = false;
            }
        }
    }
    ready
}

/// 给定法向解，求刚体平移引起的切向面力、滑移量和粘滑划分。
/// 对应 `m_stang.f90:369–517`、`m_solvpt.f90:1342–1943`，输出见 `m_soutpt.f90:445–498`。
/// 空接触区返回零解。达到迭代上限时保留当前解及其收敛标志。
pub fn solve_shift(p: &ShiftProblem<'_>) -> Result<TangentialSolution, TangentialError> {
    validate(p)?;
    let n = p.in_contact.len();
    let mut sol = TangentialSolution {
        px: vec![0.0; n],
        py: vec![0.0; n],
        state: vec![ElementState::Exterior; n],
        sx: vec![0.0; n],
        sy: vec![0.0; n],
        fx: 0.0,
        fy: 0.0,
        mz: 0.0,
        cg_iterations: 0,
        tang_iterations: 0,
        err: 0.0,
        converged: true,
        history: Vec::new(),
    };
    if !p.in_contact.iter().any(|&c| c) {
        return Ok(sol);
    }
    let kernel = Kernel::new(p)?;
    let prec = match p.solver.preconditioner {
        Preconditioner::None => None,
        Preconditioner::Fft => Some(
            fft_preconditioner_tangential(p.influence, p.shear_modulus).map_err(|e| match e {
                InfluenceError::NonFiniteInput => TangentialError::NonFiniteInput,
                InfluenceError::NonPositiveModulus => TangentialError::NonPositiveModulus,
                InfluenceError::EmptyGrid
                | InfluenceError::NonPositiveSpacing
                | InfluenceError::GridTooLarge => TangentialError::InvalidGrid,
                InfluenceError::SingularSpectrum | InfluenceError::NonFinitePreconditioner => {
                    TangentialError::InvalidSolverParams
                }
            })?,
        ),
    };
    let rhs = kernel.rhs(p);
    // H、S 的切换不会改变 C 与 areas 的行范围，中心单元对单位载荷的响应可复用。
    let unit = kernel.unit_displacement(p);
    let mut fields = Fields::new(kernel.sites.len());
    for call in 1..=p.solver.maxin {
        let (err, converged) = cg::run(
            &kernel,
            &rhs,
            &mut fields,
            p.solver,
            prec.as_ref(),
            call,
            &mut sol.history,
        );
        let ready = check_outer(&kernel, &mut fields, p.friction, err, unit);
        sol.err = err;
        sol.tang_iterations = call;
        sol.converged = ready && converged;
        if ready {
            break;
        }
    }
    sol.cg_iterations = sol.history.len();
    let (mut sum_x, mut sum_y, mut sum_xy, mut sum_yx) = (0.0, 0.0, 0.0, 0.0);
    for (j, site) in kernel.sites.iter().enumerate() {
        let i = site.index;
        let [px, py] = fields.traction[j];
        sol.px[i] = px;
        sol.py[i] = py;
        sol.state[i] = fields.state[j];
        if fields.state[j] == ElementState::Slip {
            [sol.sx[i], sol.sy[i]] = fields.slip[j];
        }
        sum_x += px;
        sum_y += py;
        sum_xy += px * site.xy[1];
        sum_yx += py * site.xy[0];
    }
    let area = p.grid.dx * p.grid.dy;
    sol.fx = area * sum_x;
    sol.fy = area * sum_y;
    sol.mz = -(area * sum_xy) + area * sum_yx;
    Ok(sol)
}
