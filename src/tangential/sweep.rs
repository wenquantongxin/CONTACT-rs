use super::audit::{Audit, TRACTION_FLOOR};
use super::element::{solve_element, Coefficients};
use super::operators::{length, rms, Kernel, RollingRows};
use super::rolling::{relaxation, RollingRhs, SteadyRollingProblem, SteadyRollingSolverParams};
use super::solve::Fields;
use super::{ElementState, Pair, TangentialError, TangentialIteration};
use std::f64::consts::PI;

#[derive(Clone, Copy, PartialEq, Eq)]
pub(super) enum Direction {
    Forward,
    Reverse,
}

impl Direction {
    pub fn from_angle(chi: f64) -> Result<Self, TangentialError> {
        if chi.abs() < 0.01 {
            Ok(Self::Forward)
        } else if (chi - PI).abs() < 0.01 {
            Ok(Self::Reverse)
        } else {
            Err(TangentialError::InvalidRollingDirection)
        }
    }

    pub fn tail(self, mx: usize) -> usize {
        match self {
            Self::Forward => 0,
            Self::Reverse => mx - 1,
        }
    }

    fn previous(self, i: usize) -> usize {
        match self {
            Self::Forward => i - 1,
            Self::Reverse => i + 1,
        }
    }

    fn next(self, i: usize) -> usize {
        match self {
            Self::Forward => i + 1,
            Self::Reverse => i - 1,
        }
    }

    // 接触单元的相邻前驱一定在网格内（尾缘护带），m_solvpt.f90:2476–2481。
    fn origin(self, i: usize, tail: usize, state: &[ElementState]) -> usize {
        let mut j = self.previous(i);
        while j != tail && state[j] == ElementState::Adhesion {
            j = self.previous(j);
        }
        j
    }
}

// steady_rolling.md §3.4、convexgs.md §3.3：不收紧门槛的最长连续接触段（单元数）。
const FULL_TOLERANCE_LENGTH: usize = 512;

// GS 在长接触段中只靠单元自身的改变量容易过早停止。按最长的连续接触段收紧门槛，
// 不跨空隙或行界。接触集在 TANG 各轮间不变，构造扫描器时只算一次。
pub(super) fn length_factor(mx: usize, in_contact: &[bool]) -> f64 {
    if mx <= FULL_TOLERANCE_LENGTH {
        return 1.;
    }
    let longest = in_contact
        .chunks_exact(mx)
        .flat_map(|row| row.split(|&inside| !inside))
        .map(<[bool]>::len)
        .max()
        .unwrap_or(0);
    FULL_TOLERANCE_LENGTH as f64 / longest.max(FULL_TOLERANCE_LENGTH) as f64
}

// 两种 GS 都记录收紧前的 difid。跳过更新的滑移单元仍计入总数。
pub(super) fn record_sweep(
    history: &mut Vec<TangentialIteration>,
    call: usize,
    iteration: usize,
    ncon: usize,
    adhesion: usize,
    dif: f64,
    difid: f64,
) {
    history.push(TangentialIteration {
        call,
        iteration,
        adhesion,
        slip: ncon - adhesion,
        dif,
        difid,
    });
}

struct Visit {
    site: usize,
    tail: usize,
    rhs: Pair,
}

pub(super) struct Sweep {
    mx: usize,
    dir: Direction,
    visits: Vec<Visit>,
    bounds: Vec<f64>,
    coef: Vec<Coefficients>,
    omega: Pair,
    facnel: f64,
    length_factor: f64,
}

pub(super) struct Stop {
    pub dif: f64,
    pub difid: f64,
    pub info: u8,
}

// p 和 dp 是完整网格上的场。外部单元的 p 始终为零，但 dp 可能从相邻接触单元取得贡献。
struct SweepFields {
    p: Vec<Pair>,
    dp: Vec<Pair>,
    state: Vec<ElementState>,
}

impl SweepFields {
    fn new(kernel: &Kernel<'_>, fields: &Fields, mx: usize, dir: Direction) -> Self {
        let mut p = vec![[0.0; 2]; kernel.npot];
        let mut state = vec![ElementState::Exterior; kernel.npot];
        for (j, site) in kernel.sites.iter().enumerate() {
            p[site.index] = fields.traction[j];
            state[site.index] = fields.state[j];
        }
        let mut dp = p.clone();
        let front = mx - 1 - dir.tail(mx);
        for (i, delta) in dp.iter_mut().enumerate() {
            if i % mx != front {
                let next = p[dir.next(i)];
                *delta = [p[i][0] - next[0], p[i][1] - next[1]];
            }
        }
        Self { p, dp, state }
    }

    // m_solvpt.f90:2590–2609。从 i 的前驱一直传播到本行尾缘，跨过滑移单元和空隙。
    fn propagate(&mut self, i: usize, tail: usize, dir: Direction, bounds: &[f64]) {
        let mut next = i;
        while next != tail {
            let j = dir.previous(next);
            let p_next = self.p[next];
            match self.state[j] {
                ElementState::Adhesion => {
                    self.p[j] = std::array::from_fn(|k| p_next[k] + self.dp[j][k]);
                    let norm = length(self.p[j]);
                    if norm > bounds[j] {
                        self.p[j] = self.p[j].map(|v| v * bounds[j] / norm);
                        self.dp[j] = std::array::from_fn(|k| self.p[j][k] - p_next[k]);
                    }
                }
                ElementState::Slip => {
                    self.dp[j] = std::array::from_fn(|k| self.p[j][k] - p_next[k]);
                }
                ElementState::Exterior if self.state[next] != ElementState::Exterior => {
                    self.dp[j] = p_next.map(|v| -v);
                }
                ElementState::Exterior => {}
            }
            next = j;
        }
    }
}

impl Sweep {
    pub fn new(p: &SteadyRollingProblem<'_>, kernel: &Kernel<'_>, dir: Direction) -> Self {
        let mx = p.grid.mx;
        let ncon = kernel.sites.len();
        let dq = p.grid.dx;
        let rhs = RollingRhs::new(p.chi, dq, p.creepage);
        let mut bounds = vec![0.0; kernel.npot];
        let mut visits: Vec<_> = kernel
            .sites
            .iter()
            .enumerate()
            .map(|(j, site)| {
                bounds[site.index] = site.bound;
                Visit {
                    site: j,
                    tail: (site.index / mx) * mx + dir.tail(mx),
                    rhs: rhs.at(site.xy, [0.; 2]),
                }
            })
            .collect();
        if dir == Direction::Reverse {
            for row in visits.chunk_by_mut(|a, b| a.tail == b.tail) {
                row.reverse();
            }
        }
        // jx−ix 的符号随扫描方向改变。每个距离的 2×2 系数在所有扫描中相同。
        let inv_g = 1.0 / p.shear_modulus;
        let coef = (0..mx)
            .map(|distance| {
                let lag = match dir {
                    Direction::Forward => -(distance as isize),
                    Direction::Reverse => distance as isize,
                };
                std::array::from_fn(|k| {
                    std::array::from_fn(|l| {
                        inv_g
                            * (p.influence.get(0, 0, k + 1, l + 1)
                                - p.influence.get(lag, 0, k + 1, l + 1))
                    })
                })
            })
            .collect();
        Self {
            mx,
            dir,
            visits,
            bounds,
            coef,
            omega: relaxation(ncon, dq / p.grid.dy),
            length_factor: length_factor(mx, p.in_contact),
            facnel: f64::from(((kernel.npot as f32) / (ncon as f32)).sqrt()),
        }
    }

    // stdygs（m_solvpt.f90:2402–2735）。一次 TANG 调用从上次的面力和状态重新建立 dp。
    pub fn run(
        &self,
        kernel: &Kernel<'_>,
        fields: &mut Fields,
        params: SteadyRollingSolverParams,
        call: usize,
        history: &mut Vec<TangentialIteration>,
    ) -> (Stop, bool) {
        let ncon = self.visits.len();
        let mut work = SweepFields::new(kernel, fields, self.mx, self.dir);
        let mut rows = RollingRows::new(kernel, self.dir == Direction::Reverse);
        let (mut dif, mut threshold, mut first) = (2.0, 1.0, 0.0);
        let mut iteration = 0;
        let mut before = vec![([0.; 2], [0.; 2]); ncon];
        let mut passed = true;
        while (dif >= threshold || !passed) && iteration < params.maxgs {
            iteration += 1;
            dif = 0.0;
            let mut adhesion = 0;
            for visit in &self.visits {
                let site = &kernel.sites[visit.site];
                let i = site.index;
                let j = self.dir.origin(i, visit.tail, &work.state);
                let u = match &mut rows {
                    Some(rows) => rows.displacement(site, &work.dp),
                    None => kernel.difference_displacement(site, &work.dp),
                };
                let old = work.p[i];
                let slip = [visit.rhs[0] + u[0], visit.rhs[1] + u[1]];
                before[visit.site] = (old, slip);
                let update = solve_element(
                    work.state[i],
                    old,
                    slip,
                    self.coef[i.abs_diff(j)],
                    site.bound,
                    params.eps,
                    self.omega,
                );
                adhesion += usize::from(update.state == ElementState::Adhesion);
                let [px, py] = update.traction;
                dif = dif + (px - old[0]).powi(2) + (py - old[1]).powi(2);
                work.dp[i] = [(work.dp[i][0] + px) - old[0], (work.dp[i][1] + py) - old[1]];
                work.p[i] = update.traction;
                work.state[i] = update.state;
                fields.slip[visit.site] = update.slip;
                work.propagate(i, visit.tail, self.dir, &self.bounds);
            }
            dif = (dif / (2 * ncon) as f64).sqrt();
            let scale = self.facnel * rms(&work.p, kernel.npot);
            let difid = params.eps * scale.max(TRACTION_FLOOR);
            threshold = difid * self.length_factor;
            if dif < threshold {
                passed = Audit::sweep(
                    kernel,
                    self.dir == Direction::Reverse,
                    params.eps,
                    scale,
                    &before,
                    &work.p,
                    |_, i| work.state[i],
                );
            }
            if iteration == 1 {
                first = dif;
            }
            record_sweep(history, call, iteration, ncon, adhesion, dif, difid);
        }
        for (j, site) in kernel.sites.iter().enumerate() {
            fields.traction[j] = work.p[site.index];
            fields.state[j] = work.state[site.index];
        }
        (
            Stop::after_sweeps(dif, threshold, first, iteration, params.maxgs),
            passed,
        )
    }
}

impl Stop {
    // cnvxgs、stdygs 共用的收敛率与退出标志（m_solvpt.f90:2280–2300,2705–2735）。
    pub(super) fn after_sweeps(
        dif: f64,
        difid: f64,
        first: f64,
        iteration: usize,
        maxgs: usize,
    ) -> Self {
        let mut info = 0;
        if iteration >= maxgs {
            let conv = if dif * first != 0.0 && iteration > 1 {
                ((dif / first).ln() / (iteration - 1) as f64).exp()
            } else {
                1.0
            };
            info = if conv > 1.0 {
                3
            } else if conv > f64::from(0.997_f32) {
                2
            } else {
                1
            };
        }
        Stop { dif, difid, info }
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use ElementState::{Adhesion as H, Exterior as E, Slip as S};

    #[test]
    fn predecessor_stops_at_slip_exterior_or_tail() {
        let row = [E, H, H, S, H, H, E, H, H];
        let forward = Direction::Forward;
        assert_eq!(forward.origin(2, 0, &row), 0);
        assert_eq!(forward.origin(5, 0, &row), 3);
        assert_eq!(forward.origin(8, 0, &row), 6);
        let reverse = Direction::Reverse;
        assert_eq!(reverse.origin(1, 8, &row), 3);
        assert_eq!(reverse.origin(4, 8, &row), 6);
        assert_eq!(reverse.origin(6, 8, &row), 8);
    }

    #[test]
    fn propagation_visits_adhesion_slip_and_both_exterior_cases() {
        let mut f = SweepFields {
            p: vec![[0.0; 2]; 7],
            dp: vec![[9.0, 8.0]; 7],
            state: vec![E, E, S, E, H, H, H],
        };
        f.p[6] = [3.0, 4.0];
        f.dp[5] = [3.0, 4.0];
        f.dp[4] = [1.0, 0.0];
        f.p[2] = [1.0, 2.0];
        let bounds = [0., 0., 3., 0., 6., 5., 5.];
        f.propagate(6, 0, Direction::Forward, &bounds);
        assert_eq!((f.p[5], f.dp[5]), ([3., 4.], [0., 0.]));
        assert_eq!((f.p[4], f.dp[4]), ([4., 4.], [1., 0.]));
        assert_eq!((f.p[2], f.dp[2]), ([1., 2.], [1., 2.]));
        assert_eq!(f.dp[3], [-4., -4.]);
        assert_eq!(f.dp[1], [-1., -2.]);
        assert_eq!(f.dp[0], [9., 8.]);
    }
}
