use super::convex::{ConvexMatrix, ConvexSweep};
use super::operators::{validate, ContactData, Kernel};
use super::solve::{check_outer, Fields};
use super::sweep::{Direction, Sweep};
use super::{gd::Gradient, Convolution, GdFft, GdStats, RollingAlgorithm};
use super::{ElementState, Pair, TangentialError, TangentialSolution};
use crate::influence::InfluenceMatrix;
use crate::normal::UniformGrid;

/// 纵向、横向蠕滑率及绕原点的自旋（`m_sdis.f90:531–579`）。
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct Creepage {
    /// 纵向蠕滑率（无量纲）。
    pub cksi: f64,
    /// 横向蠕滑率（无量纲）。
    pub ceta: f64,
    /// 自旋（rad/mm）。
    pub cphi: f64,
}

/// set_tang_rhs 的滚动位移。SteadyGS 右端为 −hs1，库输出使用 hs1/dq。
pub(crate) struct RollingRhs {
    offset: Pair,
    dq: f64,
    creep: Creepage,
}
impl RollingRhs {
    pub fn new(chi: f64, dq: f64, creep: Creepage) -> Self {
        Self {
            offset: [(chi.cos() * dq) * (1. / 6.), (chi.sin() * dq) * (1. / 6.)],
            dq,
            creep,
        }
    }
    pub fn at(&self, [x, y]: Pair, spin: Pair) -> Pair {
        let c = self.creep;
        [
            self.dq * (-(y + self.offset[1] - spin[1]) * c.cphi + c.cksi),
            self.dq * ((x + self.offset[0] - spin[0]) * c.cphi + c.ceta),
        ]
    }
}

/// 稳态滚动 SteadyGS、ConvexGS、GDsteady 和外层 TANG 的迭代参数（`m_solvpt.f90:1998–2300,2450,2638–2640`）。
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct SteadyRollingSolverParams {
    /// 单次调用的扫描或梯度迭代上限。各算法分别计数。
    pub maxgs: usize,
    /// 外层 TANG 轮数上限。
    pub maxin: usize,
    /// 面力更新量的相对容差。
    pub eps: f64,
}

impl Default for SteadyRollingSolverParams {
    /// 缺省值取自 `solv_init`（`m_hierarch_data.f90:1781–1782,1786`）。
    fn default() -> Self {
        Self {
            maxgs: 999,
            maxin: 20,
            eps: 1e-5,
        }
    }
}

/// 已知法向解、蠕滑率和滚动方向的稳态问题（`m_stang.f90:131–217`、`m_sdis.f90:160–186`）。
#[derive(Clone, Copy, Debug)]
pub struct SteadyRollingProblem<'a> {
    /// 均匀网格，场下标为 ix + mx·iy。滚动步长 dq = dx。
    pub grid: UniformGrid,
    /// 首个单元中心的 x 坐标（mm）。
    pub x0: f64,
    /// 首个单元中心的 y 坐标（mm）。
    pub y0: f64,
    /// 未平移的弹性系数 cs，要求 (1,3)、(2,3) 均为零。
    pub influence: &'a InfluenceMatrix,
    /// 组合剪切模量 G。
    pub shear_modulus: f64,
    /// 法向压力，接触单元内须为正。
    pub normal_pressure: &'a [f64],
    /// 固定的接触单元掩码。
    pub in_contact: &'a [bool],
    /// 常数库仑摩擦系数 μ。
    pub friction: f64,
    /// 给定的蠕滑率与自旋。
    pub creepage: Creepage,
    /// 滚动方向（rad），与 0 或 π 相差须小于 0.01。
    pub chi: f64,
    /// 迭代上限和收敛容差。
    pub solver: SteadyRollingSolverParams,
}

/// 稳态滚动接续上次计算的初值（m_sdis.f90:724–751、m_solvpt.f90:2402–2417）。
#[derive(Clone, Copy, Debug)]
pub struct SteadyRollingInitial<'a> {
    /// 单元状态，须与法向解给出的接触集一致。
    pub state: &'a [ElementState],
    /// 初始纵向面力。
    pub px: &'a [f64],
    /// 初始横向面力。
    pub py: &'a [f64],
}

/// 按滚动方向逐行扫描，求给定法向解的切向面力、相对滑移 ss/dq 和粘滑划分。
/// 对应 `m_solvpt.f90:1947–2755,2779–3308` 的稳态弹性解及 `m_stang.f90:369–517` 的 TANG 循环。
/// 默认使用 SteadyGS，尾缘接触时改用 ConvexGS。达到扫描上限时可从返回值读取近似解和收敛标志。
pub fn solve_steady_rolling(
    p: &SteadyRollingProblem<'_>,
) -> Result<TangentialSolution, TangentialError> {
    Ok(steady_rolling_with_work(p, None)?.0)
}

/// 在给定粘滑划分和面力上继续稳态滚动扫描（m_stang.f90:332–333、m_solvpt.f90:2402–2417）。
pub fn solve_steady_rolling_from(
    p: &SteadyRollingProblem<'_>,
    initial: &SteadyRollingInitial<'_>,
) -> Result<TangentialSolution, TangentialError> {
    Ok(steady_rolling_with_work(p, Some(initial))?.0)
}

/// 选择稳态求解算法，可提供初值。GDsteady 要求尾缘和前缘均有护带。
/// 显式选择 ConvexGS 优先。其他算法遇尾缘接触改用 ConvexGS，否则 GDsteady 遇前缘接触
/// 或反向滚动时改用 SteadyGS。
/// 初值始终检查。实际启动 GDsteady 时首轮从零面力、全粘着开始，其余算法沿用初值。
/// 累积修正过大或数值失败时 SteadyGS 从本轮入口初值重算，其他停滞从当前面力和划分继续。
/// [`GdStats`] 在调用间累加，`history` 和 `inner_iterations` 只计入每轮最终采用的求解器。
pub fn solve_steady_rolling_with_algorithm(
    p: &SteadyRollingProblem<'_>,
    initial: Option<&SteadyRollingInitial<'_>>,
    algorithm: RollingAlgorithm,
    stats: &mut GdStats,
) -> Result<TangentialSolution, TangentialError> {
    Ok(steady_rolling_algorithm(
        p,
        initial,
        algorithm,
        stats,
        &mut GsSweeps::default(),
        &mut RollingWorkspace::default(),
    )?
    .0)
}

fn steady_rolling_with_work(
    p: &SteadyRollingProblem<'_>,
    initial: Option<&SteadyRollingInitial<'_>>,
) -> Result<(TangentialSolution, f64), TangentialError> {
    steady_rolling_algorithm(
        p,
        initial,
        RollingAlgorithm::SteadyGs,
        &mut GdStats::default(),
        &mut GsSweeps::default(),
        &mut RollingWorkspace::default(),
    )
}

/// 只保留同一网格和材料的算子，每次求解重新装载面力与单元划分。
#[derive(Default)]
pub(crate) struct RollingWorkspace {
    gd: Option<GdFft>,
    csv: Option<ConvexMatrix>,
}

/// 被采用的 SteadyGS、ConvexGS 扫描数，在调用间累加。GDsteady 一轮停滞后改用 SteadyGS 的扫描也在内。
#[derive(Clone, Copy, Debug, Default, PartialEq, Eq)]
pub(crate) struct GsSweeps {
    pub steady: usize,
    pub convex: usize,
}

// convexgs.md §2：显式指定的两种松弛参数共用闭区间。
const MIN_CONVEX_OMEGA: f64 = 0.001;
const MAX_CONVEX_OMEGA: f64 = 1.9;
// steady_rolling.md §3.2、convexgs.md §1：小接触区自动选用单位松弛参数。
const SMALL_CONTACT_LIMIT: usize = 25;

/// 主机求解和批设备分派共用的选择（`m_stang.f90:128–184`）。
pub(crate) struct RollingChoice {
    dir: Direction,
    pub algorithm: RollingAlgorithm,
}

impl RollingChoice {
    // 调用方已检查网格。显式 G=2 优先，尾缘接触优先于 GDsteady 的其他限制。
    pub fn new(
        p: &SteadyRollingProblem<'_>,
        requested: RollingAlgorithm,
    ) -> Result<Self, TangentialError> {
        use RollingAlgorithm::*;
        let dir = Direction::from_angle(p.chi)?;
        let grid = p.grid;
        let touches = |col: usize| p.in_contact.chunks_exact(grid.mx).any(|row| row[col]);
        let algorithm = match requested {
            ConvexGs { omegah, omegas } => {
                if [omegah, omegas]
                    .into_iter()
                    .any(|v| !(MIN_CONVEX_OMEGA..=MAX_CONVEX_OMEGA).contains(&v))
                {
                    return Err(TangentialError::InvalidSolverParams);
                }
                requested
            }
            _ if touches(dir.tail(grid.mx)) => {
                let ncon = p.in_contact.iter().filter(|&&v| v).count();
                let omega = if ncon <= SMALL_CONTACT_LIMIT { 1. } else { 0.5 };
                ConvexGs {
                    omegah: omega,
                    omegas: omega,
                }
            }
            GdSteady(_) if dir != Direction::Forward || touches(grid.mx - 1) => SteadyGs,
            _ => requested,
        };
        Ok(Self { dir, algorithm })
    }

    pub fn uses_convex(&self) -> bool {
        matches!(self.algorithm, RollingAlgorithm::ConvexGs { .. })
    }
}

pub(crate) fn steady_rolling_algorithm(
    p: &SteadyRollingProblem<'_>,
    initial: Option<&SteadyRollingInitial<'_>>,
    algorithm: RollingAlgorithm,
    stats: &mut GdStats,
    sweeps: &mut GsSweeps,
    work: &mut RollingWorkspace,
) -> Result<(TangentialSolution, f64), TangentialError> {
    let data = ContactData::from(p);
    let c = p.creepage;
    let params = p.solver;
    validate(
        &data,
        [c.cksi, c.ceta, c.cphi],
        params.maxgs,
        params.maxin,
        params.eps,
    )?;
    if let Some(v) = initial {
        let n = p.in_contact.len();
        if v.state.len() != n || v.px.len() != n || v.py.len() != n {
            return Err(TangentialError::LengthMismatch);
        }
        if v.px.iter().chain(v.py).any(|x| !x.is_finite()) {
            return Err(TangentialError::NonFiniteInput);
        }
        if v.state
            .iter()
            .zip(p.in_contact)
            .any(|(&s, &inside)| (s != ElementState::Exterior) != inside)
        {
            return Err(TangentialError::InvalidInitialState);
        }
    }
    let choice = RollingChoice::new(p, algorithm)?;
    let dir = choice.dir;
    let mut sol = TangentialSolution::empty(p.in_contact.len());
    let empty = !p.in_contact.iter().any(|&c| c);
    let mut cross = p
        .influence
        .block(1, 3)
        .iter()
        .chain(p.influence.block(2, 3));
    if cross.clone().any(|v| !v.is_finite()) {
        return Err(TangentialError::NonFiniteInput);
    }
    if cross.any(|&v| v != 0.0) {
        return Err(TangentialError::CouplingNotSupported);
    }
    let convex_data = match choice.algorithm {
        RollingAlgorithm::ConvexGs { omegah, omegas } if !empty => {
            let planes = ConvexMatrix::prepare(&mut work.csv, p)?;
            Some(([omegah, omegas], planes))
        }
        _ => None,
    };
    if empty {
        return Ok((sol, 0.));
    }
    let kernel = Kernel::new(&data)?;
    let unit = kernel.unit_displacement();
    let mut fields = Fields::new(kernel.sites.len());
    // 只在 TANG 首轮前选择初值。外层重试继续使用上一轮的面力与划分。
    if let Some(v) = initial.filter(|_| !matches!(choice.algorithm, RollingAlgorithm::GdSteady(_)))
    {
        for (j, site) in kernel.sites.iter().enumerate() {
            let i = site.index;
            fields.state[j] = v.state[i];
            fields.traction[j] = [v.px[i], v.py[i]];
        }
    }
    let convex =
        convex_data.map(|(omega, planes)| ConvexSweep::new(p, &kernel, dir, omega, planes));
    let mut gradient = if let RollingAlgorithm::GdSteady(convolution) = choice.algorithm {
        let fft = if convolution == Convolution::Fft {
            GdFft::prepare(&mut work.gd, p, &kernel)?;
            work.gd.as_mut()
        } else {
            None
        };
        Some(Gradient {
            problem: p,
            kernel: &kernel,
            stats,
            fft,
        })
    } else {
        if matches!(algorithm, RollingAlgorithm::GdSteady(_)) {
            stats.unsupported += 1;
            stats.fallbacks += 1;
        }
        None
    };
    let mut sweep = None;
    let mut diverged = false;
    for call in 1..=params.maxin {
        let gd_stop = gradient
            .as_mut()
            .and_then(|g| g.run(&mut fields, call, &mut sol.history));
        // 仅当本轮最终采用 GDsteady 的结果时才允许 dif == difid。退回 GS 后仍用严格小于。
        let used_gd = gd_stop.is_some();
        let swept = sol.history.len();
        let (stop, checks_passed) = if let Some(convex) = &convex {
            let run = convex.run(&kernel, &mut fields, params, call, &mut sol.history);
            sweeps.convex += sol.history.len() - swept;
            run
        } else if let Some(stop) = gd_stop {
            (stop, true)
        } else {
            let run = sweep
                .get_or_insert_with(|| Sweep::new(p, &kernel, dir))
                .run(&kernel, &mut fields, params, call, &mut sol.history);
            sweeps.steady += sol.history.len() - swept;
            run
        };
        diverged |= stop.info == 3;
        let ready = check_outer(
            &kernel,
            &mut fields,
            p.friction,
            stop.dif,
            unit,
            stop.info > 0,
        );
        sol.err = stop.dif;
        sol.tang_iterations = call;
        sol.converged = ready
            && checks_passed
            && (stop.dif < stop.difid || (used_gd && stop.dif == stop.difid))
            && !diverged;
        if ready {
            break;
        }
    }
    let work = sol.finish(&kernel, &fields, p.grid.dx * p.grid.dy, p.grid.dx);
    Ok((sol, work))
}

pub(super) fn relaxation(ncon: usize, aspect: f64) -> Pair {
    if ncon <= SMALL_CONTACT_LIMIT {
        [1.0, 1.0]
    } else if aspect <= 5.0 {
        [0.9, 1.0]
    } else if aspect <= 15.0 {
        [0.8, 0.8]
    } else {
        [0.8, 0.6]
    }
}
