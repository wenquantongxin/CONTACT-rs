//! 固定蠕滑率、等材弹性、正向滚动的 GDsteady（gdsteady.f90）。
//! 面力与状态只存接触单元，差分场保留外部单元紧邻尾缘的贡献。
//! Adapted from CONTACT gdsteady.f90, Copyright 2020-2023 Vtech CMCC, Apache-2.0.

use super::audit::{correction, Audit, Sample};
use super::element::{solve_element, Coefficients};
use super::operators::{length, scalar, Kernel};
use super::rolling::{RollingRhs, SteadyRollingProblem};
use super::solve::Fields;
use super::sweep::Stop;
use super::{ElementState, GdFft, Pair, TangentialIteration};
use crate::influence::Convolution;
use std::f64::consts::{PI, TAU};
use ElementState::{Adhesion, Slip};
mod search;

/// 稳态滚动的内层求解器。仅显式选择 GDsteady 时才启用实验算法。
#[derive(Clone, Copy, Debug, Default, PartialEq)]
pub enum RollingAlgorithm {
    /// 按行逐单元的 SteadyGS。尾缘有接触时使用 ConvexGS。
    #[default]
    SteadyGs,
    /// 全场梯度下降，选择直接求和或 FFT（细网格建议用 FFT）。参数与上游性能测试相同。
    /// 从零面力、全粘着开始。尾缘有接触时用 ConvexGS。其余问题若反向滚动
    /// 或前缘有接触，则用 SteadyGS。
    /// 这两种替代算法仍使用调用方的初值。GDsteady 停滞后由 SteadyGS 求解，
    /// 累积修正过大时从本轮入口重算，其他停滞从当前面力继续。
    GdSteady(Convolution),
    /// 全程使用 ConvexGS（G = 2，`m_stang.f90:128–184`）。两个松弛参数均须在 0.001 与 1.9 之间（含两端）。
    /// 对应 G = 3 且尾缘接触时，显式选此项并保留调用方的两个松弛参数。
    /// χ 略偏离 0 或 π 时，ConvexGS 按实际角度平移影响系数，方程与只沿 x 差分的 SteadyGS 不同。
    ConvexGs {
        /// 粘着单元松弛系数。
        omegah: f64,
        /// 滑移单元松弛系数。
        omegas: f64,
    },
}

// 上游 perfc_test/tang_problm_1c.inp，与 CUDA 一致。主投影 E_trl，后备 E_down(1)，
// 滑移缩放指数为 1。solv_init 的缩放会在退化滑移点上掩盖残差。
const BETATH: f64 = 0.05;
const D_IFC: f64 = 2.;
const D_LIN: f64 = -1.;
const D_CNS: f64 = 1.;
const D_SLP: f64 = 2.6;

/// GDsteady 的累计统计量，包含回退前的尝试。一次外层 TANG 可能有多次内层调用。
#[derive(Clone, Copy, Debug, Default, PartialEq, Eq)]
pub struct GdStats {
    /// 实际启动 GDsteady 的调用次数。
    pub calls: usize,
    /// 启动的梯度迭代数。
    pub iterations: usize,
    /// 全场位移算子的应用次数。
    pub products: usize,
    /// 线搜索中函数试算次数。
    pub line_trials: usize,
    /// β 过小后单步切换 E_down 的次数。
    pub down_steps: usize,
    /// 转入其他求解器的总次数，包含不适用、停滞及数值失败。
    pub fallbacks: usize,
    /// 因反向滚动、前缘或尾缘有接触而直接转入其他求解器的次数。
    pub unsupported: usize,
    /// 因划分不稳定、发散、残差或累积投影修正过大而回退的次数。
    pub stagnations: usize,
    /// 因线搜索失败、投影退化或非有限中间量回退的次数。
    pub line_failures: usize,
}

const TINY: f64 = 1e-12;
fn add(a: Pair, b: Pair) -> Pair {
    [a[0] + b[0], a[1] + b[1]]
}
fn sub(a: Pair, b: Pair) -> Pair {
    [a[0] - b[0], a[1] - b[1]]
}
fn mul(a: Pair, f: f64) -> Pair {
    [a[0] * f, a[1] * f]
}
fn angle(a: Pair) -> f64 {
    a[1].atan2(a[0])
}
fn unit(theta: f64) -> Pair {
    [theta.cos(), theta.sin()]
}
fn rotate([x, y]: Pair) -> Pair {
    [-y, x]
}
fn wrap(a: f64) -> f64 {
    if a.abs() >= PI {
        a - (a / TAU).round() * TAU
    } else {
        a
    }
}

struct Cell {
    i: usize,
    gap: bool, // 上游相邻单元是否在接触集外
    bound: f64,
    ws: Pair,
    state: ElementState,
    p: Pair,
    s: Pair,
    n: Pair,
    t: Pair,
    scale: f64,
    r: Pair,
    v: Pair,
    q: Pair,
}
impl Cell {
    fn new(i: usize, gap: bool, bound: f64, ws: Pair, state: ElementState, p: Pair) -> Self {
        let n = unit(angle(p));
        Self {
            i,
            gap,
            bound,
            ws,
            state,
            p,
            n,
            t: rotate(n),
            scale: 1.,
            s: [0.; 2],
            r: [0.; 2],
            v: [0.; 2],
            q: [0.; 2],
        }
    }

    // 把 p − s/c 投影到库仑圆盘。粘着和滑移都用未经 D 缩放的滑移量。
    fn projection_defect(&self, diagonal: f64) -> f64 {
        length(correction(self.p, self.s, self.bound, diagonal))
    }

    // solve_elmtrc 只对旧滑移点有可见结果，粘着点激活约束时不使用局部解。
    fn update_state(&mut self, coef: Coefficients) -> bool {
        let old = self.state;
        if old == Adhesion {
            if length(self.p) >= self.bound - TINY {
                self.state = Slip;
            }
        } else {
            let opt = solve_element(Slip, self.p, self.s, coef, self.bound, 1e-6, [1.; 2]);
            if (scalar(self.n, self.s) > 0. && (self.scale >= 0.001 || opt.state == Adhesion))
                || scalar(self.n, opt.traction) / self.bound <= -0.5
            {
                self.state = Adhesion;
            }
        }
        self.state != old
    }

    // compute_diagscaling，角误差过小时先按 0.1 rad 人为偏转。仍退化或局部
    // 恢复粘着时按粘着缩放，绝不沿用另一个单元的 elnew 或 fac_s。
    fn slip_fraction(&self, coef: Coefficients) -> Option<f64> {
        let mut p = self.p;
        let mut s = self.s;
        let mut th_s = angle(mul(s, -1.));
        let mut err = wrap(th_s - angle(p));
        if err.abs() <= 1e-6 {
            p = mul(unit(angle(p) + 0.1), self.bound);
            let d = sub(p, self.p);
            s = std::array::from_fn(|k| self.s[k] + coef[k][0] * d[0] + coef[k][1] * d[1]);
            th_s = angle(mul(s, -1.));
            err = wrap(th_s - angle(p));
            if err.abs() <= 1e-6 {
                return None;
            }
        }
        let opt = solve_element(Slip, p, s, coef, self.bound, 1e-6, [1.; 2]);
        (opt.state == Slip).then(|| wrap(angle(mul(opt.slip, -1.)) - th_s).abs() / err.abs())
    }
}

// 按 x 递增遍历，每个连续粘着区间维护到下游边界的距离。
fn residual(cells: &mut [Cell], coef: Coefficients) {
    let mut last = 0;
    let mut run = 0usize;
    for c in cells {
        if c.i != last + 1 {
            run = 0;
        }
        last = c.i;
        run = if c.state == Adhesion { run + 1 } else { 0 };
        let fac = if c.state == Slip {
            c.slip_fraction(coef)
        } else {
            None
        };
        c.scale = if let Some(f) = fac {
            D_SLP * f
        } else {
            let k = run as f64 - 1.;
            let next = D_CNS.max(D_IFC + k * D_LIN);
            next.min(50. * c.scale)
        };
        c.r = if c.state == Slip {
            mul(mul(c.t, -scalar(c.t, c.s)), c.scale)
        } else {
            mul(c.s, -c.scale)
        };
    }
}

// project_searchdir（gdsteady.f90:639–803）。沿 x 递减处理，E_down(1) 只减去
// 紧邻的上游残差，遇到空隙时上游面力与残差都视为零。
fn project(cells: &mut [Cell], dv: &mut [Pair], down: bool) {
    let mut up = [0.; 2];
    let mut up_r = [0.; 2];
    for c in cells.iter_mut().rev() {
        if c.gap {
            up = [0.; 2];
        }
        let v = if c.state == Slip {
            let vt = scalar(c.t, c.r);
            mul(c.t, vt.abs().min(1000. * c.bound).copysign(vt))
        } else if down && !c.gap {
            sub(add(up, c.r), up_r)
        } else {
            add(up, c.r)
        };
        dv[c.i] = if c.state == Adhesion && !down {
            c.r
        } else {
            sub(v, up)
        };
        dv[c.i - 1] = mul(v, -1.);
        up = v;
        up_r = c.r;
        c.v = v;
    }
}

// apply_trcbnd。外部单元压力为零，所以跃过空隙时重置上游面力。
fn clip(cells: &[Cell], dp: &[Pair], dv: &[Pair], alpha: f64, next: &mut [Pair]) -> Option<()> {
    let mut up = [0.; 2];
    for (c, p) in cells.iter().zip(next).rev() {
        if c.gap {
            up = [0.; 2];
        }
        *p = add(up, add(dp[c.i], mul(dv[c.i], alpha)));
        let norm = length(*p);
        if c.state == Slip || norm >= c.bound {
            if norm == 0. || !norm.is_finite() {
                return None;
            }
            *p = p.map(|x| x * c.bound / norm);
        }
        up = *p;
    }
    Some(())
}

fn compute_dp(cells: &[Cell], dp: &mut [Pair]) {
    let mut up = [0.; 2];
    for c in cells.iter().rev() {
        dp[c.i] = if c.gap { c.p } else { sub(c.p, up) };
        dp[c.i - 1] = mul(c.p, -1.);
        up = c.p;
    }
}

fn apply(
    kernel: &Kernel<'_>,
    fft: Option<&mut GdFft>,
    input: &[Pair],
    out: &mut [Pair],
    stats: &mut GdStats,
) {
    stats.products += 1;
    if let Some(fft) = fft {
        fft.apply(input, out);
    } else {
        for site in &kernel.sites {
            out[site.index] = kernel.difference_displacement(site, input);
        }
    }
}

// gf3_nrm2(AllInt)、gf3_rms(AllInt) 依次把两个分量累加到同一标量。
fn sum_squares(cells: &[Cell], field: impl Fn(&Cell) -> Pair) -> f64 {
    let mut sum = 0.;
    for k in 0..2 {
        for c in cells {
            sum += field(c)[k].powi(2);
        }
    }
    sum
}

pub(super) struct Gradient<'a> {
    pub problem: &'a SteadyRollingProblem<'a>,
    pub kernel: &'a Kernel<'a>,
    pub fft: Option<&'a mut GdFft>,
    pub stats: &'a mut GdStats,
}

#[derive(Clone, Copy, Debug, PartialEq, Eq)]
enum GdExit {
    Finished,
    ContinueGs, // 上游的三条停滞判据，保留当前面力和划分。
    RestartGs,  // 累积修正未通过，不能用这一轮的解热启动。
}

fn corrections_pass(cells: &[Cell], audit: &Audit) -> bool {
    audit.passes(cells.iter().map(|c| Sample {
        index: c.i,
        state: c.state,
        bound: c.bound,
        p: c.p,
        s: c.s,
        updated: c.p,
    }))
}

impl Gradient<'_> {
    // 退回 GS 后，迭代记录只包含最终被采用的求解器。
    pub fn run(
        &mut self,
        fields: &mut Fields,
        call: usize,
        history: &mut Vec<TangentialIteration>,
    ) -> Option<Stop> {
        self.stats.calls += 1;
        let mark = history.len();
        match self.iterate(fields, call, history) {
            Some((stop, GdExit::Finished)) => return Some(stop),
            Some(_) => self.stats.stagnations += 1,
            None => self.stats.line_failures += 1,
        }
        history.truncate(mark);
        self.stats.fallbacks += 1;
        None
    }

    fn iterate(
        &mut self,
        fields: &mut Fields,
        call: usize,
        history: &mut Vec<TangentialIteration>,
    ) -> Option<(Stop, GdExit)> {
        let p = self.problem;
        let k = self.kernel;
        let inv = 1. / p.shear_modulus;
        let coef: Coefficients = std::array::from_fn(|a| {
            std::array::from_fn(|b| inv * p.influence.get(0, 0, a + 1, b + 1))
        });
        let rhs = RollingRhs::new(p.chi, p.grid.dx, p.creepage);
        let mut cells: Vec<_> = k
            .sites
            .iter()
            .enumerate()
            .map(|(j, site)| {
                Cell::new(
                    site.index,
                    !p.in_contact[site.index + 1],
                    site.bound,
                    rhs.at(site.xy, [0.; 2]),
                    fields.state[j],
                    fields.traction[j],
                )
            })
            .collect();
        let n = cells.len();
        let facnel = f64::from(((k.npot as f32) / (n as f32)).sqrt());
        let mut dp = vec![[0.; 2]; k.npot];
        let mut dv = vec![[0.; 2]; k.npot];
        let mut u = vec![[0.; 2]; k.npot];
        let mut trial = vec![[0.; 2]; n];
        compute_dp(&cells, &mut dp);
        apply(k, self.fft.as_deref_mut(), &dp, &mut u, self.stats);
        for c in &mut cells {
            c.s = add(c.ws, u[c.i]);
        }
        residual(&mut cells, coef);

        let diagonal = coef[0][0].max(coef[1][1]);
        let audit = |rms| Audit {
            mx: p.grid.mx,
            reverse: false,
            diagonal,
            eps: p.solver.eps,
            rms,
        };
        // gdsteady.f90:139–237。零步候选除逐单元条件外，仍须核对整行累积修正。
        let mut dif = if cells
            .iter()
            .all(|c| c.r[0].abs() < TINY && c.r[1].abs() < TINY)
            && {
                let rms = facnel * (sum_squares(&cells, |c| c.p) / (2 * k.npot) as f64).sqrt();
                let tol = 5. * p.solver.eps * rms.max(1e-6);
                cells.iter().all(|c| c.projection_defect(diagonal) <= tol)
                    && corrections_pass(&cells, &audit(rms))
            } {
            0.
        } else {
            2.
        };
        let (mut difid, mut first, mut changed) = (1., 0., false);
        let (mut alpha0, mut alpha, mut beta) = (0., 0., 1.);
        let mut previous_down = false;
        let mut it = 0;
        let mut traction_rms = 0.;
        while (changed || dif > difid) && it < p.solver.maxgs {
            it += 1;
            self.stats.iterations += 1;
            let down = beta <= BETATH && !previous_down;
            if down {
                self.stats.down_steps += 1;
            }
            previous_down = down;
            project(&mut cells, &mut dv, down);
            apply(k, self.fft.as_deref_mut(), &dv, &mut u, self.stats);
            for c in &mut cells {
                c.q = u[c.i];
            }
            alpha0 = if it == 1 {
                let (mut rr, mut rq) = (0., 0.);
                for c in &cells {
                    rr += scalar(c.r, c.r);
                    rq += scalar(c.r, c.q) * c.scale;
                }
                rr / rq
            } else {
                0.5 * (alpha0 + alpha)
            };
            alpha = search::search(
                &cells,
                &dp,
                &dv,
                &mut trial,
                alpha0,
                &mut self.stats.line_trials,
            )?;
            // 划分刚改变时可能还要做一次零方向迭代，避免把 0/0 当作线搜索失败。
            let norm_r = sum_squares(&cells, |c| c.r).sqrt();
            beta = if norm_r == 0. && cells.iter().all(|c| c.r == [0.; 2]) {
                0.
            } else {
                alpha * sum_squares(&cells, |c| mul(c.q, c.scale)).sqrt() / norm_r
            };
            if !beta.is_finite() {
                return None;
            }
            clip(&cells, &dp, &dv, alpha, &mut trial)?;
            let (mut delta, mut total) = ([0.; 2], [0.; 2]);
            for (c, &next) in cells.iter_mut().zip(&trial) {
                for l in 0..2 {
                    delta[l] += (next[l] - c.p[l]).powi(2);
                    total[l] += next[l] * next[l];
                }
                c.p = next;
                c.n = unit(angle(c.p));
                c.t = rotate(c.n);
            }
            compute_dp(&cells, &mut dp);
            apply(k, self.fft.as_deref_mut(), &dp, &mut u, self.stats);
            changed = false;
            let mut adhesion = 0;
            for c in &mut cells {
                c.s = add(c.ws, u[c.i]);
                changed |= c.update_state(coef);
                adhesion += usize::from(c.state == Adhesion);
            }
            residual(&mut cells, coef);
            let facdif = if beta >= 0.1 {
                1.
            } else if beta >= 0.001 {
                0.1 / beta
            } else {
                100.
            };
            let rms = |a: Pair| facnel * ((a[0] + a[1]) / (2 * k.npot) as f64).sqrt();
            dif = rms(delta) * facdif;
            traction_rms = rms(total);
            difid = p.solver.eps * traction_rms.max(1e-6);
            if !dif.is_finite() || !difid.is_finite() {
                return None;
            }
            if it == 1 {
                first = dif;
            }
            history.push(TangentialIteration {
                call,
                iteration: it,
                adhesion,
                slip: n - adhesion,
                dif,
                difid,
            });
        }
        // 初始残差已为零时没有执行过投影。传入的滑移初值仍须满足摩擦界。
        if it == 0
            && cells
                .iter()
                .any(|c| c.state == Slip && (length(c.p) - c.bound).abs() > TINY * c.bound)
        {
            return None;
        }
        let stop = Stop {
            dif,
            difid,
            info: 0,
        };
        let exit = classify_stop(
            &cells,
            &audit(traction_rms),
            &stop,
            first,
            it,
            p.solver.maxgs,
            changed,
        )?;
        // 线搜索或数值失败在此前已返回 None。第 4 条同样保留本轮入口场，
        // 但统计为停滞。入口可能是 TANG 上一轮留下的非零解。
        if exit != GdExit::RestartGs {
            for (j, c) in cells.iter().enumerate() {
                fields.state[j] = c.state;
                fields.traction[j] = c.p;
                fields.slip[j] = c.s;
            }
        }
        Some((stop, exit))
    }
}

// gdsteady.f90:524–585 的三个停滞判据，外加对收敛解的累积投影修正检查。
fn classify_stop(
    cells: &[Cell],
    audit: &Audit,
    stop: &Stop,
    first: f64,
    it: usize,
    maxgs: usize,
    changed: bool,
) -> Option<GdExit> {
    let res = (sum_squares(cells, |c| c.r) / (2 * cells.len()) as f64).sqrt() / audit.diagonal;
    if !res.is_finite() {
        return None;
    }
    let dif = stop.dif;
    let conv = if dif * first > 0. && it > 1 {
        ((dif / first).ln() / (it - 1) as f64).exp()
    } else {
        1.
    };
    let shrinking = conv < 1. - TINY;
    let tau = if shrinking {
        5. * stop.difid / (1. - conv)
    } else {
        5. * stop.difid
    };
    // 零步退出已按初始面力检查过。达到上限但没有收敛时仍沿用 Fortran 的处理。
    let converged = !changed && dif <= stop.difid;
    if (it >= maxgs && (changed || (dif > stop.difid && conv > 1.))) || (shrinking && res > tau) {
        return Some(GdExit::ContinueGs);
    }
    if it > 0 && converged && !corrections_pass(cells, audit) {
        return Some(GdExit::RestartGs);
    }
    Some(GdExit::Finished)
}

#[cfg(test)]
mod tests {
    use super::*;
    #[test]
    fn projection_defect_checks_the_disk_and_slip_direction() {
        let mut c = Cell::new(1, true, 3., [0.; 2], Adhesion, [2., 0.]);
        assert_eq!(c.projection_defect(2.), 0.);
        c.s = [0., 2.];
        assert_eq!(c.projection_defect(2.), 1.);
        c.p = [3., 0.];
        c.state = Slip;
        c.s = [-2., 0.];
        assert_eq!(c.projection_defect(2.), 0.);
        c.s = [6., -8.]; // p − s/c = (0,4)，投影到 (0,3)。
        assert_eq!(c.projection_defect(2.), 18_f64.sqrt());
        c.s = [14., 0.];
        assert_eq!(c.projection_defect(2.), 6.);
        c.s = [6., 0.]; // p − s/c = 0，无须除以模长。
        assert_eq!(c.projection_defect(2.), 3.);
    }

    #[test]
    fn only_converged_steps_check_accumulated_corrections() {
        let audit = Audit {
            mx: 6,
            reverse: false,
            diagonal: 1.,
            eps: 1e-5,
            rms: 1.,
        };
        let mut c = Cell::new(1, true, 10., [0.; 2], Adhesion, [1., 0.]);
        let check = |c: &Cell, dif| {
            let stop = Stop {
                dif,
                difid: 1e-5,
                info: 0,
            };
            classify_stop(std::slice::from_ref(c), &audit, &stop, dif, 2, 2, false)
        };
        assert_eq!(check(&c, 0.), Some(GdExit::Finished));
        c.s = [0.01, 0.];
        assert_eq!(check(&c, 0.), Some(GdExit::RestartGs));
        assert_eq!(check(&c, 1e-5), Some(GdExit::RestartGs));
        assert_eq!(check(&c, 2e-5), Some(GdExit::Finished));
    }

    #[test]
    fn original_stagnation_rules_keep_the_last_iterate() {
        let audit = Audit {
            mx: 3,
            reverse: false,
            diagonal: 1.,
            eps: 1e-5,
            rms: 1.,
        };
        let mut cell = Cell::new(1, true, 10., [0.; 2], Adhesion, [1., 0.]);
        cell.s = [0.01, 0.]; // 累积核对也会失败，前三条优先。
        let check = |cell: &Cell, dif, changed| {
            let stop = Stop {
                dif,
                difid: 1e-5,
                info: 0,
            };
            classify_stop(
                std::slice::from_ref(cell),
                &audit,
                &stop,
                1e-5,
                2,
                2,
                changed,
            )
        };
        assert_eq!(check(&cell, 0., true), Some(GdExit::ContinueGs));
        assert_eq!(check(&cell, 2e-5, false), Some(GdExit::ContinueGs));
        cell.r = [1., 0.];
        assert_eq!(check(&cell, 5e-6, false), Some(GdExit::ContinueGs));
    }

    #[test]
    fn local_adhesion_and_degenerate_angle_use_adhesion_scaling() {
        // 滑移点的局部弹性解恢复粘着。按当前划分计距离为零，故 ix−jx−1=−1。
        let mut c = Cell::new(1, true, 1., [0.; 2], Slip, [1., 0.]);
        c.s = [1., 0.2];
        let identity = [[1., 0.], [0., 1.]];
        assert_eq!(c.slip_fraction(identity), None);
        residual(std::slice::from_mut(&mut c), identity);
        assert_eq!(c.scale, 3.);
        // 构造 s=-p 的退化算子，确保偏转 0.1 rad 后方向误差仍为零。
        let neg = [[-1., 0.], [0., -1.]];
        c.s = [-1., 0.];
        assert_eq!(c.slip_fraction(neg), None);
        c.scale = 1.;
        residual(std::slice::from_mut(&mut c), neg);
        assert_eq!(c.scale, 3.);

        // 缩放尚小，只有局部解判为粘着才允许切换状态。
        let mut c = Cell::new(1, true, 1., [0.; 2], Slip, [1., 0.]);
        c.scale = 1e-4;
        c.s = [0.5, 0.];
        assert!(c.update_state(identity));
        assert_eq!(c.state, Adhesion);
    }

    #[test]
    fn row_projection_keeps_exterior_delta_and_resets_on_gaps() {
        let mut cells = [(1, false), (2, false), (3, true), (5, true)].map(|(i, gap)| {
            let mut c = Cell::new(i, gap, 10., [0.; 2], Adhesion, [0.; 2]);
            c.r = [i as f64, 0.];
            c
        });
        let mut dv = [[0.; 2]; 7];
        project(&mut cells, &mut dv, false);
        assert_eq!(dv.map(|v| v[0]), [-6., 1., 2., 3., -5., 5., 0.]);
        project(&mut cells, &mut dv, true);
        assert_eq!(dv.map(|v| v[0]), [-1., -1., -1., 3., -5., 5., 0.]);
        let mut trial = [[0.; 2]; 4];
        clip(&cells, &[[0.; 2]; 7], &dv, 1., &mut trial).unwrap();
        assert_eq!(trial.map(|v| v[0]), [1., 2., 3., 5.]);
        cells[0].state = Slip;
        assert!(clip(&cells, &[[0.; 2]; 7], &dv, 0., &mut trial).is_none());

        // 滑移方向的修正保留符号，模长至多为摩擦界的 1000 倍。
        let mut c = Cell::new(1, true, 1., [0.; 2], Slip, [1., 0.]);
        for (r, expected) in [(500., 500.), (2000., 1000.), (-2000., -1000.)] {
            c.r = [0., r];
            project(std::slice::from_mut(&mut c), &mut dv, false);
            assert_eq!(dv[1], [0., expected]);
        }
    }
}
