//! ConvexGS（`m_solvpt.f90:1947–2322`）。逐个更新面力，尾缘不需要额外的外部单元。
//! dq = dx 时前缘单元的 facdt = 1，无须修正滑移（`m_leadedge.f90:92–394`）。
use super::element::{solve_element, Coefficients};
use super::operators::{rms, Kernel, Planes, RollingRows};
use super::rolling::{RollingRhs, SteadyRollingProblem, SteadyRollingSolverParams};
use super::solve::Fields;
use super::sweep::{Direction, Stop};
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

pub(super) struct ConvexSweep<'a> {
    planes: Planes<'a>,
    coef: Coefficients,
    omega: Pair,
    reverse: bool,
    visits: Vec<(usize, Pair)>,
    facnel: f64,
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
    ) -> Stop {
        let mut p = vec![[0.; 2]; kernel.npot];
        for (j, site) in kernel.sites.iter().enumerate() {
            p[site.index] = fields.traction[j];
        }
        let mut rows = RollingRows::with_planes(kernel, self.reverse, self.planes);
        let (mut dif, mut difid, mut first) = (2., 1., 0.);
        let mut iteration = 0;
        while dif >= difid && iteration < params.maxgs {
            iteration += 1;
            dif = 0.;
            let mut adhesion = 0;
            for &(j, rhs) in &self.visits {
                // 跳过的滑移单元仍计入 nslip，保留其面力和上次的滑移。
                if iteration > 1000 && iteration % 2 == 1 && fields.state[j] == ElementState::Slip {
                    continue;
                }
                let site = &kernel.sites[j];
                let u = match &mut rows {
                    Some(rows) => rows.displacement(site, &p),
                    None => kernel.rolling_displacement(site, &p, self.planes),
                };
                let old = p[site.index];
                let update = solve_element(
                    fields.state[j],
                    old,
                    [rhs[0] + u[0], rhs[1] + u[1]],
                    self.coef,
                    site.bound,
                    params.eps,
                    self.omega,
                );
                adhesion += usize::from(update.state == ElementState::Adhesion);
                let [px, py] = update.traction;
                dif = dif + (old[0] - px).powi(2) + (old[1] - py).powi(2);
                p[site.index] = update.traction;
                fields.state[j] = update.state;
                fields.slip[j] = update.slip;
            }
            dif = (dif / (2 * self.visits.len()) as f64).sqrt();
            difid = params.eps * (self.facnel * rms(&p, kernel.npot)).max(1e-6);
            if iteration == 1 {
                first = dif;
            }
            history.push(TangentialIteration {
                call,
                iteration,
                adhesion,
                slip: self.visits.len() - adhesion,
                dif,
                difid,
            });
        }
        for (j, site) in kernel.sites.iter().enumerate() {
            fields.traction[j] = p[site.index];
        }
        Stop::after_sweeps(dif, difid, first, iteration, params.maxgs)
    }
}
