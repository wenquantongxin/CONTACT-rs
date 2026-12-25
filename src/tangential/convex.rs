//! ConvexGS（`m_solvpt.f90:1947–2322`）。逐个更新面力，尾缘不需要额外的外部单元。
//! dq = dx 时前缘单元的 facdt = 1，无须修正滑移（`m_leadedge.f90:92–394`）。
use super::audit::{Audit, TRACTION_FLOOR};
use super::element::{solve_element, Coefficients};
use super::operators::{rms, Kernel, Planes, RollingRows};
use super::rolling::{RollingRhs, SteadyRollingProblem, SteadyRollingSolverParams};
use super::solve::Fields;
use super::sweep::{length_factor, record_sweep, Direction, Stop};
use super::{ElementState, Pair, TangentialError, TangentialIteration};
use crate::influence::{elastic_piecewise_constant, ElasticParams, GridSpec, InfluenceError};

/// sgencr 的四个切向系数平面 csv = cs − cv（`m_visc.f90:205–360`）。
pub(super) struct ConvexMatrix {
    chi: f64,
    planes: [Vec<f64>; 4],
}

impl ConvexMatrix {
    // GridWorkspace 已按矩阵尺寸、间距和材料分开。平移还取决于实际角度，包括 sin(π)。
    pub fn prepare<'a>(
        slot: &'a mut Option<Self>,
        p: &SteadyRollingProblem<'_>,
    ) -> Result<Planes<'a>, TangentialError> {
        if slot
            .as_ref()
            .is_none_or(|m| m.chi.to_bits() != p.chi.to_bits())
        {
            let cs = p.influence;
            let nu = cs
                .plain_elastic_poisson()
                .ok_or(TangentialError::InfluenceNotPlain)?;
            // 占满整行时需要最外一列，不能用 cs 的下标平移近似 cv。
            let cv = elastic_piecewise_constant(
                ElasticParams { ak: 0., nu },
                GridSpec {
                    mx: cs.mx(),
                    my: cs.my(),
                    dx: cs.dx(),
                    dy: cs.dy(),
                    xshift: p.chi.cos() * p.grid.dx,
                    yshift: p.chi.sin() * p.grid.dx,
                },
            )
            .map_err(|e| match e {
                InfluenceError::NonFiniteInput => TangentialError::NonFiniteInput,
                _ => TangentialError::InvalidGrid,
            })?;
            let planes = [(1, 1), (2, 1), (1, 2), (2, 2)].map(|(k, l)| {
                cs.block(k, l)
                    .iter()
                    .zip(cv.block(k, l))
                    .map(|(s, v)| s - v)
                    .collect()
            });
            *slot = Some(Self { chi: p.chi, planes });
        }
        Ok(slot.as_ref().unwrap().planes.each_ref().map(Vec::as_slice))
    }
}

// convexgs.md §3.3：前 FULL_SWEEPS 次扫描更新全部单元，此后奇数次跳过滑移单元。
// 两个松弛参数中较小的一个低于基准值时，按比例收紧停止门槛。
const FULL_SWEEPS: usize = 1000;
const OMEGA_REFERENCE: f64 = 0.1;

pub(super) struct ConvexSweep<'a> {
    planes: Planes<'a>,
    coef: Coefficients,
    omega: Pair,
    reverse: bool,
    visits: Vec<(usize, Pair)>,
    facnel: f64,
    length_factor: f64,
}

impl<'a> ConvexSweep<'a> {
    pub fn new(
        p: &SteadyRollingProblem<'_>,
        kernel: &Kernel<'_>,
        dir: Direction,
        omega: Pair,
        planes: Planes<'a>,
    ) -> Self {
        let rhs = RollingRhs::new(p.chi, p.grid.dx, p.creepage);
        let mut visits: Vec<_> = kernel
            .sites
            .iter()
            .enumerate()
            .map(|(j, site)| (j, rhs.at(site.xy, [0.; 2])))
            .collect();
        // cnvxgs 反向时整个接触单元表逆序，包括行序（:1998–2010）。
        let reverse = dir == Direction::Reverse;
        if reverse {
            visits.reverse();
        }
        let inv_g = 1.0 / p.shear_modulus;
        let [xx, yx, xy, yy] = planes.map(|v| inv_g * v[kernel.center]);
        Self {
            planes,
            coef: [[xx, xy], [yx, yy]],
            omega,
            reverse,
            length_factor: length_factor(p.grid.mx, p.in_contact),
            facnel: f64::from(((kernel.npot as f32) / (visits.len() as f32)).sqrt()),
            visits,
        }
    }

    pub fn run(
        &self,
        kernel: &Kernel<'_>,
        fields: &mut Fields,
        params: SteadyRollingSolverParams,
        call: usize,
        history: &mut Vec<TangentialIteration>,
    ) -> (Stop, bool) {
        let ncon = self.visits.len();
        let mut p = vec![[0.; 2]; kernel.npot];
        for (j, site) in kernel.sites.iter().enumerate() {
            p[site.index] = fields.traction[j];
        }
        let mut rows = RollingRows::with_planes(kernel, self.reverse, self.planes);
        // 小松弛量会按比例缩小更新量。停止判据同步收紧，history 仍记录原始 difid。
        let factor = (self.omega[0].min(self.omega[1]) / OMEGA_REFERENCE).min(1.);
        let (mut dif, mut threshold, mut first) = (2., 1., 0.);
        let mut iteration = 0;
        let mut slip_dif = 0.;
        let mut before = vec![([0.; 2], [0.; 2]); ncon];
        let mut passed = true;
        while (dif >= threshold || !passed) && iteration < params.maxgs {
            iteration += 1;
            let skip = iteration > FULL_SWEEPS && iteration % 2 == 1;
            // 下一次跳过的恰好是本次完整扫描结束时的滑移单元，只需保留一个均方根。
            let track_slip = iteration >= FULL_SWEEPS && !skip;
            let mut slip_sum = 0.;
            dif = 0.;
            let mut adhesion = 0;
            for &(j, rhs) in &self.visits {
                // 跳过的滑移单元仍计入 nslip，保留其面力和上次的滑移。
                if skip && fields.state[j] == ElementState::Slip {
                    continue;
                }
                let site = &kernel.sites[j];
                let u = match &mut rows {
                    Some(rows) => rows.displacement(site, &p),
                    None => kernel.rolling_displacement(site, &p, self.planes),
                };
                let old = p[site.index];
                let slip = [rhs[0] + u[0], rhs[1] + u[1]];
                before[j] = (old, slip);
                let update = solve_element(
                    fields.state[j],
                    old,
                    slip,
                    self.coef,
                    site.bound,
                    params.eps,
                    self.omega,
                );
                adhesion += usize::from(update.state == ElementState::Adhesion);
                let [px, py] = update.traction;
                let dx2 = (old[0] - px).powi(2);
                let dy2 = (old[1] - py).powi(2);
                dif = dif + dx2 + dy2;
                if track_slip && update.state == ElementState::Slip {
                    slip_sum = slip_sum + dx2 + dy2;
                }
                p[site.index] = update.traction;
                fields.state[j] = update.state;
                fields.slip[j] = update.slip;
            }
            dif = (dif / (2 * ncon) as f64).sqrt();
            let scale = self.facnel * rms(&p, kernel.npot);
            let difid = params.eps * scale.max(TRACTION_FLOOR);
            threshold = difid * self.length_factor * factor;
            if track_slip {
                slip_dif = (slip_sum / (2 * ncon) as f64).sqrt();
            }
            passed = !skip || slip_dif < threshold;
            if passed && dif < threshold {
                passed = Audit::sweep(
                    kernel,
                    self.reverse,
                    params.eps,
                    scale,
                    &before,
                    &p,
                    |j, _| fields.state[j],
                );
            }
            if iteration == 1 {
                first = dif;
            }
            record_sweep(history, call, iteration, ncon, adhesion, dif, difid);
        }
        for (j, site) in kernel.sites.iter().enumerate() {
            fields.traction[j] = p[site.index];
        }
        (
            Stop::after_sweeps(dif, threshold, first, iteration, params.maxgs),
            passed,
        )
    }
}
