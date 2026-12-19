use super::operators::{dot, project_mean, rms, validate};
use super::{
    subpatch::{MatVec, MatVecWorkspace},
    SubPatchInteraction,
};
use super::{NormalControl, NormalError, NormalProblem, NormalSolution, Preconditioner};
use crate::influence::{fft_preconditioner, InfluenceError, InfluenceMatrix};

// m_globals.f90:36
const TINY: f64 = 1e-20;
// m_solvpn.f90:163,345 的 1e-3 是默认单精度字面量。
const SMALL_FORCE_RATIO: f64 = 1e-3_f32 as f64;

pub(super) fn inner_period(n: usize) -> usize {
    match n {
        0..=150 => 3,
        151..=400 => 2,
        _ => 1,
    }
}

/// 同一网格、同一影响矩阵与组合剪切模量的可复用存储。算子由上层和其工作区一并持有。
/// 不继承上次求解的压力、接触状态、共轭方向或残差。
#[derive(Default)]
pub(crate) struct NormalWorkspace {
    matvec: MatVecWorkspace,
    inverse: Option<InfluenceMatrix>,
    state: Iterate,
    rhs: Vec<f64>,
    z: Vec<f64>,
    previous_residual: Vec<f64>,
}

#[derive(Default)]
struct Iterate {
    pressure: Vec<f64>,
    in_contact: Vec<bool>,
    active: Vec<usize>, // 递增的接触单元下标
    residual: Vec<f64>,
    direction: Vec<f64>,
    product: Vec<f64>, // 内迭代为 A·v，有效集检查时复用为全网格的 dd
    mean_gap: f64,
}

impl Iterate {
    fn reset(&mut self, problem: &NormalProblem<'_>, min_h: f64) {
        let n = problem.h.len();
        let (mut in_contact, mut pressure) = match problem.initial {
            Some(s) => (s.in_contact.to_vec(), s.pressure.to_vec()),
            None => (vec![false; n], vec![0.0; n]),
        };
        for (p, &inside) in pressure.iter_mut().zip(&in_contact) {
            if !inside {
                *p = 0.0;
            }
        }
        if !in_contact.iter().any(|&inside| inside) {
            let max_h = problem.h.iter().copied().fold(f64::NEG_INFINITY, f64::max);
            let threshold = min_h + 0.1 * (max_h - min_h).max(1e-10);
            for (inside, &h) in in_contact.iter_mut().zip(problem.h) {
                *inside = h < threshold;
            }
        }
        let active = &mut self.active;
        active.clear();
        active.extend((0..n).filter(|&i| in_contact[i]));
        if let NormalControl::Force(force) = problem.control {
            let area = problem.grid.dx * problem.grid.dy;
            let fk = area * pressure.iter().sum::<f64>();
            if fk.abs() < SMALL_FORCE_RATIO * force {
                let uniform = force / (area * f64::from(active.len() as f32));
                for &i in active.iter() {
                    pressure[i] = uniform;
                }
            } else {
                let scale = force / fk;
                for &i in active.iter() {
                    pressure[i] *= scale;
                }
            }
        }
        self.pressure = pressure;
        self.in_contact = in_contact;
        // 初始残差和方向只在有效集上赋值，外部单元不得带入上次迭代的值。
        for v in [&mut self.residual, &mut self.direction] {
            v.clear();
            v.resize(n, 0.);
        }
        self.product.resize(n, 0.);
        self.mean_gap = 0.;
    }

    fn remove_negative(
        &mut self,
        h: &[f64],
        min_h: f64,
        mut old_slip: Option<&mut [bool]>,
    ) -> bool {
        let previous_count = self.active.len();
        self.active.retain(|&i| {
            if self.pressure[i] < 0.0 {
                self.in_contact[i] = false;
                // 被移出后即使再次进入接触集，也是新粘着单元（:319、379）。
                if let Some(slip) = old_slip.as_deref_mut() {
                    slip[i] = false;
                }
                self.pressure[i] = 0.0;
                false
            } else {
                true
            }
        });
        if self.active.is_empty() {
            for (i, &distance) in h.iter().enumerate() {
                // :329–338 是带单位的绝对阈值，与初始化的严格小于不同。
                if distance <= min_h + 1e-5 {
                    self.in_contact[i] = true;
                    self.pressure[i] = 0.0;
                    self.active.push(i);
                }
            }
            return true;
        }
        self.active.len() != previous_count
    }

    fn check_contacts(
        &mut self,
        problem: &NormalProblem<'_>,
        kernel: &mut MatVec<'_>,
        old_slip: Option<&mut [bool]>,
        rhs: &[f64],
        min_h: f64,
    ) -> Result<bool, NormalError> {
        let removed = self.remove_negative(problem.h, min_h, old_slip);
        if let NormalControl::Force(force) = problem.control {
            if removed {
                rescale_after_removal(
                    &self.active,
                    &mut self.pressure,
                    force,
                    problem.grid.dx * problem.grid.dy,
                );
            }
        }
        kernel.apply(0..rhs.len(), &self.pressure, &mut self.product)?;
        for (gap, &b) in self.product.iter_mut().zip(rhs) {
            *gap -= b;
        }
        if matches!(problem.control, NormalControl::Force(_)) {
            self.mean_gap = project_mean(&self.active, &mut self.product);
        }
        // 投影只改接触单元，外部单元仍须用 dd 减去投影前取得的均值。
        let mut added = false;
        for (i, &dd) in self.product.iter().enumerate() {
            if self.in_contact[i] {
                self.residual[i] = -dd;
            } else if dd - self.mean_gap < 0.0 {
                self.in_contact[i] = true;
                self.residual[i] = -(dd - self.mean_gap);
                added = true;
            } else {
                self.residual[i] = 0.0;
                self.direction[i] = 0.0;
            }
        }
        if added {
            self.active.clear();
            self.active
                .extend((0..rhs.len()).filter(|&i| self.in_contact[i]));
        }
        Ok(removed || added)
    }
}

fn rescale_after_removal(active: &[usize], pressure: &mut [f64], force: f64, area: f64) {
    let mut fk = area * pressure.iter().sum::<f64>();
    if fk.abs() < SMALL_FORCE_RATIO * force {
        for &i in active {
            pressure[i] = 1.0;
        }
        // :343–349（L-024）在这里用压力之和作分母，保留原算法的面积因子。
        fk = pressure.iter().sum();
    }
    let scale = force / fk;
    for &i in active {
        pressure[i] *= scale;
    }
}

/// 用 NormCG 求解单斑无摩擦接触（`m_solvpn.f90:25–470`）。
/// FFT 预条件器每次求解构造一次，卷积方式由 `solver.convolution` 选择。
/// 若 FFT 逆核奇异或计算产生非有限值，返回 [`NormalError::InvalidSolverParams`]。
/// 外部初始压力清零，压入控制的总力取全网格压力积分（`m_snorm.f90:129–138,215`）。
/// 达到迭代上限时返回当前解和收敛标志，满足发散判据时返回 [`NormalError::Diverged`]。
/// 若初始阈值舍入后等于最小距离，力控从空集开始时可能以零压力满足更新停止判据
/// （`m_solvpn.f90:142–154,195–197,301–306`）。
pub fn solve_normal(problem: &NormalProblem<'_>) -> Result<NormalSolution, NormalError> {
    solve_with_workspace(problem, None, None, &mut NormalWorkspace::default())
}

/// 按子斑加权求解法向问题。三种弹性乘积共用权重，预条件仍用完整的逆核（m_solvpn.f90:176–357、935–997）。
pub fn solve_normal_subpatches(
    problem: &NormalProblem<'_>,
    sub: &SubPatchInteraction<'_>,
) -> Result<NormalSolution, NormalError> {
    solve_with_workspace(problem, Some(*sub), None, &mut NormalWorkspace::default())
}

fn inverse_error(err: InfluenceError) -> NormalError {
    match err {
        InfluenceError::NonFiniteInput => NormalError::NonFiniteInput,
        InfluenceError::NonPositiveModulus => NormalError::NonPositiveModulus,
        InfluenceError::SingularSpectrum | InfluenceError::NonFinitePreconditioner => {
            NormalError::InvalidSolverParams
        }
        InfluenceError::GridTooLarge
        | InfluenceError::EmptyGrid
        | InfluenceError::NonPositiveSpacing => NormalError::InvalidGrid,
    }
}

/// 复用 NormCG 工作区。调用者须保证影响矩阵、网格和 G 与首次调用一致。
/// 子斑、载荷、距离、初值、预条件及卷积方式可逐次改变。
pub(crate) fn solve_with_workspace(
    problem: &NormalProblem<'_>,
    sub: Option<SubPatchInteraction<'_>>,
    mut old_slip: Option<&mut [bool]>,
    work: &mut NormalWorkspace,
) -> Result<NormalSolution, NormalError> {
    validate(problem)?;
    let mut kernel = MatVec::new(problem, sub, &mut work.matvec)?;
    let preconditioner = if problem.solver.preconditioner == Preconditioner::Fft {
        if work.inverse.is_none() {
            work.inverse = Some(
                fft_preconditioner(problem.influence, problem.shear_modulus)
                    .map_err(inverse_error)?,
            );
        }
        work.inverse.as_ref()
    } else {
        None
    };
    let min_h = problem.h.iter().copied().fold(f64::INFINITY, f64::min);
    let n = problem.h.len();
    let pen = match problem.control {
        NormalControl::Penetration(pen) if min_h - pen >= 0.0 => {
            return Ok(NormalSolution {
                pressure: vec![0.0; n],
                in_contact: vec![false; n],
                pen,
                fn_total: 0.0,
                iterations: 0,
                err: 0.0,
                converged: true,
            });
        }
        NormalControl::Penetration(pen) => pen,
        NormalControl::Force(_) => 0.0,
    };
    let rhs = &mut work.rhs;
    rhs.clear();
    rhs.extend(problem.h.iter().map(|&h| pen - h));
    let force_control = matches!(problem.control, NormalControl::Force(_));
    let state = &mut work.state;
    state.reset(problem, min_h);
    kernel.apply(
        state.active.iter().copied(),
        &state.pressure,
        &mut state.residual,
    )?;
    for &i in &state.active {
        state.residual[i] = rhs[i] - state.residual[i];
    }
    if force_control {
        project_mean(&state.active, &mut state.residual);
    }

    let eps = problem.solver.eps;
    let maxcg = problem.solver.maxcg;
    let numinn = inner_period(n);
    let (mut iterations, mut inner) = (0, 0);
    let mut changed = false;
    let mut rms_xk = 1.0;
    let mut rms_upd = 2.0 * eps;
    let mut first_upd = 0.0;
    let mut rz = 0.0;
    let z = &mut work.z;
    let previous_residual = &mut work.previous_residual;
    z.resize(n, 0.);
    previous_residual.resize(n, 0.);

    while (changed || rms_upd > eps * rms_xk) && iterations < maxcg {
        iterations += 1;
        inner += 1;
        let active = &state.active;
        if let Some(m) = preconditioner {
            z.fill(0.0);
            kernel
                .elastic
                .apply_matrix(m, true, active.iter().copied(), &state.residual, z)?;
        } else {
            z.copy_from_slice(&state.residual);
        }
        if force_control {
            project_mean(active, z);
        }
        let previous_rz = rz;
        rz = dot(active, z, &state.residual);
        if iterations == 1 || previous_rz < TINY {
            for &i in active {
                state.direction[i] = z[i];
            }
        } else {
            let cross = dot(active, z, previous_residual);
            let beta = ((rz - cross) / previous_rz.max(TINY)).max(0.0);
            for &i in active {
                state.direction[i] = beta * state.direction[i] + z[i];
            }
        }
        if force_control {
            project_mean(active, &mut state.direction);
        }
        kernel.apply(active.iter().copied(), &state.direction, &mut state.product)?;
        if force_control {
            project_mean(active, &mut state.product);
        }
        let rv = dot(active, &state.residual, &state.direction);
        let vav = dot(active, &state.product, &state.direction);
        let alpha = if active.len() == 1 && vav.abs() > 1e-32 {
            rv / vav
        } else {
            rv / vav.max(TINY)
        };
        for &i in active {
            state.pressure[i] += alpha * state.direction[i];
        }
        rms_upd = alpha.abs() * rms(active, &state.direction);
        if iterations == 1 {
            first_upd = rms_upd;
        }
        if iterations <= 3 || iterations.is_multiple_of(10) {
            rms_xk = rms(active, &state.pressure);
        }
        previous_residual.copy_from_slice(&state.residual);
        if inner < numinn && rms_upd >= eps * rms_xk {
            for &i in active {
                state.residual[i] -= alpha * state.product[i];
            }
        } else {
            changed =
                state.check_contacts(problem, &mut kernel, old_slip.as_deref_mut(), rhs, min_h)?;
            inner = 0;
        }
    }

    let conv = if rms_upd * first_upd > 0.0 && iterations > 1 {
        ((rms_upd / first_upd).ln() / (iterations - 1) as f64).exp()
    } else {
        1.0
    };
    if rms_upd > rms_xk && conv > 1.0 && iterations >= maxcg {
        return Err(NormalError::Diverged {
            iterations,
            rms_upd,
            rms_xk,
        });
    }
    let (pen, fn_total) = match problem.control {
        NormalControl::Penetration(pen) => (
            pen,
            problem.grid.dx * problem.grid.dy * state.pressure.iter().sum::<f64>(),
        ),
        NormalControl::Force(force) => (state.mean_gap, force),
    };
    Ok(NormalSolution {
        pressure: std::mem::take(&mut state.pressure),
        in_contact: std::mem::take(&mut state.in_contact),
        pen,
        fn_total,
        iterations,
        err: rms_upd,
        converged: !(changed || rms_upd > eps * rms_xk),
    })
}

#[cfg(test)]
mod scaling_tests {
    use super::rescale_after_removal;

    #[test]
    fn rescaling_after_removal_keeps_the_small_force_fallback() {
        let mut ordinary = [2.0, 0.0, 6.0];
        rescale_after_removal(&[0, 2], &mut ordinary, 8.0, 0.25);
        assert_eq!(ordinary, [8.0, 0.0, 24.0]);
        let mut depleted = [1e-10, 0.0, 2e-10];
        rescale_after_removal(&[0, 2], &mut depleted, 8.0, 0.25);
        assert_eq!(depleted, [4.0, 0.0, 4.0]);
        let mut near_threshold = [0.00100000002, 0.0];
        rescale_after_removal(&[0, 1], &mut near_threshold, 1.0, 1.0);
        assert_eq!(near_threshold, [0.5, 0.5]);
    }
}
