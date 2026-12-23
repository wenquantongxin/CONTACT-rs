use super::cg;
use super::operators::{length, scalar, validate, ContactData, Kernel};
use super::{ElementState, Pair, ShiftProblem, TangentialError, TangentialSolution, UniformGrid};
use crate::influence::{fft_preconditioner_tangential, Convolution, InfluenceError};
use crate::normal::Preconditioner;
use std::f64::consts::SQRT_2;

pub(super) struct Fields {
    pub traction: Vec<Pair>,
    pub state: Vec<ElementState>,
    pub slip: Vec<Pair>,
}

impl Fields {
    pub fn new(n: usize) -> Self {
        Self {
            traction: vec![[0.0; 2]; n],
            state: vec![ElementState::Adhesion; n],
            slip: vec![[0.0; 2]; n],
        }
    }
}

// T5 改变集合时先返回。SteadyGS 达到扫描上限时，仍须执行 T7，再结束本轮（m_stang.f90:511）。
pub(super) fn check_outer(
    kernel: &Kernel<'_>,
    fields: &mut Fields,
    mu: f64,
    err: f64,
    unit: Pair,
    stop_after_t7: bool,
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
    ready || stop_after_t7
}

/// 给定法向解，求刚体平移引起的切向面力、滑移量和粘滑划分。
/// 对应 `m_stang.f90:369–517`、`m_solvpt.f90:1342–1943`，输出见 `m_soutpt.f90:445–498`。
/// 空接触区返回零解。达到迭代上限时保留当前解及其收敛标志。
pub fn solve_shift(p: &ShiftProblem<'_>) -> Result<TangentialSolution, TangentialError> {
    let data = ContactData::from(p);
    validate(
        &data,
        [p.shift.cksi, p.shift.ceta, p.shift.cphi],
        p.solver.maxcg,
        p.solver.maxin,
        p.solver.eps,
    )?;
    let mut sol = TangentialSolution::empty(p.in_contact.len());
    if !p.in_contact.iter().any(|&c| c) {
        return Ok(sol);
    }
    let mut kernel = Kernel::new(&data)?;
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
    if p.solver.convolution == Convolution::Fft {
        kernel.fft = Some(
            super::spectral::ShiftFft::new(p, &kernel.sites, prec.as_ref())
                .map_err(|_| TangentialError::InvalidGrid)?,
        );
    }
    let rhs = kernel.rhs(p);
    // H、S 的切换不会改变 C 与 areas 的行范围，中心单元对单位载荷的响应可复用。
    let unit = kernel.unit_displacement();
    let mut fields = Fields::new(kernel.sites.len());
    for call in 1..=p.solver.maxin {
        let (err, converged) = cg::run(
            &mut kernel,
            &rhs,
            &mut fields,
            p.solver,
            prec.as_ref(),
            call,
            &mut sol.history,
        );
        let ready = check_outer(&kernel, &mut fields, p.friction, err, unit, false);
        sol.err = err;
        sol.tang_iterations = call;
        sol.converged = ready && converged;
        if ready {
            break;
        }
    }
    sol.finish(&kernel, &fields, p.grid.dx * p.grid.dy, 1.0);
    Ok(sol)
}

impl TangentialSolution {
    pub(super) fn empty(n: usize) -> Self {
        Self {
            px: vec![0.0; n],
            py: vec![0.0; n],
            state: vec![ElementState::Exterior; n],
            sx: vec![0.0; n],
            sy: vec![0.0; n],
            fx: 0.0,
            fy: 0.0,
            mz: 0.0,
            inner_iterations: 0,
            tang_iterations: 0,
            err: 0.0,
            converged: true,
            history: Vec::new(),
        }
    }

    pub(super) fn finish(
        &mut self,
        kernel: &Kernel<'_>,
        fields: &Fields,
        area: f64,
        dq: f64,
    ) -> f64 {
        self.inner_iterations = self.history.len();
        let cells = kernel.sites.iter().enumerate().map(|(j, site)| {
            (
                site.index,
                site.xy,
                fields.traction[j],
                fields.state[j],
                fields.slip[j],
            )
        });
        self.fill(cells, area, dq)
    }

    /// 由全网格上的面力、状态和滑动单元的原始滑移组成稳态滚动的解，并给出滑移功，收尾与主机
    /// 求解相同。`origin` 是首个单元中心的坐标。迭代数、误差和收敛标志由调用方另填。
    pub(crate) fn from_fields(
        grid: UniformGrid,
        origin: Pair,
        px: &[f64],
        py: &[f64],
        state: &[ElementState],
        slip: [&[f64]; 2],
    ) -> (Self, f64) {
        let mut solution = Self::empty(state.len());
        let cells = (0..state.len())
            .filter(|&i| state[i] != ElementState::Exterior)
            .map(|i| {
                let (ix, iy) = (i % grid.mx, i / grid.mx);
                (
                    i,
                    [
                        origin[0] + ix as f64 * grid.dx,
                        origin[1] + iy as f64 * grid.dy,
                    ],
                    [px[i], py[i]],
                    state[i],
                    [slip[0][i], slip[1][i]],
                )
            });
        let work = solution.fill(cells, grid.dx * grid.dy, grid.dx);
        (solution, work)
    }

    // m_soutpt.f90:445–498、contact_addon.f90 的 GetFieldData：仅输出滑移区的 ss/dq。
    // 各接触单元依全网格下标递增：下标、中心坐标、面力、状态、原始滑移。
    fn fill(
        &mut self,
        cells: impl Iterator<Item = (usize, Pair, Pair, ElementState, Pair)>,
        area: f64,
        dq: f64,
    ) -> f64 {
        // 输入原始滑移形成 p·ss，供 module 1 计算摩擦功率（m_soutpt.f90:498–529）。
        let (mut work_x, mut work_y) = (0., 0.);
        let inv_dq = 1.0 / dq;
        let (mut sum_x, mut sum_y, mut sum_xy, mut sum_yx) = (0.0, 0.0, 0.0, 0.0);
        for (i, xy, [px, py], state, slip) in cells {
            self.px[i] = px;
            self.py[i] = py;
            self.state[i] = state;
            if state == ElementState::Slip {
                work_x += px * slip[0];
                work_y += py * slip[1];
                self.sx[i] = inv_dq * slip[0];
                self.sy[i] = inv_dq * slip[1];
            }
            sum_x += px;
            sum_y += py;
            sum_xy += px * xy[1];
            sum_yx += py * xy[0];
        }
        self.fx = area * sum_x;
        self.fy = area * sum_y;
        self.mz = -(area * sum_xy) + area * sum_yx;
        work_x + work_y
    }
}
