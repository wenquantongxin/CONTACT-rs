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

/// 稳态滚动 SteadyGS、GDsteady 和外层 TANG 的迭代参数（`m_solvpt.f90:2450,2638–2640`）。
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct SteadyRollingSolverParams {
    /// 单次 SteadyGS 扫描或 GDsteady 迭代的次数上限。两者各自计数。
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
/// 对应 `m_solvpt.f90:2326–2755,2779–3308` 的稳态弹性解及 `m_stang.f90:369–517` 的 TANG 循环。
/// 尾缘须至少留一列外部单元。达到扫描上限时可从返回值读取近似解和收敛标志。
pub fn solve_steady_rolling(
    p: &SteadyRollingProblem<'_>,
) -> Result<TangentialSolution, TangentialError> {
    Ok(steady_rolling_with_work(p, None)?.0)
}

/// 在给定粘滑划分和面力上继续 SteadyGS 扫描（m_stang.f90:332–333、m_solvpt.f90:2402–2417）。
pub fn solve_steady_rolling_from(
    p: &SteadyRollingProblem<'_>,
    initial: &SteadyRollingInitial<'_>,
) -> Result<TangentialSolution, TangentialError> {
    Ok(steady_rolling_with_work(p, Some(initial))?.0)
}

/// 选择稳态求解算法，可提供初值。GDsteady 要求尾缘和前缘均有护带。
/// 尾缘接触按既有接口报错，前缘接触或反向滚动直接使用 SteadyGS。
/// 停滞时从当前面力和划分继续 SteadyGS，数值失败则从本轮入口初值重试。
/// [`GdStats`] 在调用间累加，`history` 和 `inner_iterations` 只计入每轮最终采用的求解器。
pub fn solve_steady_rolling_with_algorithm(
    p: &SteadyRollingProblem<'_>,
    initial: Option<&SteadyRollingInitial<'_>>,
    algorithm: RollingAlgorithm,
    stats: &mut GdStats,
) -> Result<TangentialSolution, TangentialError> {
    Ok(steady_rolling_algorithm(p, initial, algorithm, stats, &mut None)?.0)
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
        &mut None,
    )
}

pub(crate) fn steady_rolling_algorithm(
    p: &SteadyRollingProblem<'_>,
    initial: Option<&SteadyRollingInitial<'_>>,
    algorithm: RollingAlgorithm,
    stats: &mut GdStats,
    fft: &mut Option<GdFft>,
) -> Result<(TangentialSolution, f64), TangentialError> {
    if let RollingAlgorithm::GdSteady(gd) = algorithm {
        gd.validate()?;
    }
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
    let dir = Direction::from_angle(p.chi)?;
    let tail = dir.tail(p.grid.mx);
    if p.in_contact.chunks_exact(p.grid.mx).any(|row| row[tail]) {
        return Err(TangentialError::TrailingEdgeContact);
    }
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
    let mut sol = TangentialSolution::empty(p.in_contact.len());
    if !p.in_contact.iter().any(|&c| c) {
        return Ok((sol, 0.));
    }
    let kernel = Kernel::new(&data)?;
    let unit = kernel.unit_displacement();
    let mut fields = Fields::new(kernel.sites.len());
    if let Some(v) = initial {
        for (j, site) in kernel.sites.iter().enumerate() {
            let i = site.index;
            fields.state[j] = v.state[i];
            fields.traction[j] = [v.px[i], v.py[i]];
        }
    }
    let mut gradient = match algorithm {
        RollingAlgorithm::SteadyGs => None,
        RollingAlgorithm::GdSteady(gd) => {
            if dir != Direction::Forward
                || p.in_contact
                    .chunks_exact(p.grid.mx)
                    .any(|row| row[p.grid.mx - 1])
            {
                stats.unsupported += 1;
                stats.fallbacks += 1;
                None
            } else {
                let work = if gd.convolution == Convolution::Fft {
                    GdFft::prepare(fft, p, &kernel)?;
                    fft.as_mut()
                } else {
                    None
                };
                Some(Gradient {
                    problem: p,
                    kernel: &kernel,
                    params: gd,
                    stats,
                    fft: work,
                })
            }
        }
    };
    let mut sweep = None;
    let mut diverged = false;
    for call in 1..=params.maxin {
        let gd_stop = gradient
            .as_mut()
            .and_then(|g| g.run(&mut fields, call, &mut sol.history));
        let used_gd = gd_stop.is_some();
        let stop = gd_stop.unwrap_or_else(|| {
            sweep
                .get_or_insert_with(|| Sweep::new(p, &kernel, dir))
                .run(&kernel, &mut fields, params, call, &mut sol.history)
        });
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
        sol.converged =
            ready && (stop.dif < stop.difid || (used_gd && stop.dif == stop.difid)) && !diverged;
        if ready {
            break;
        }
    }
    let work = sol.finish(&kernel, &fields, p.grid.dx * p.grid.dy, p.grid.dx);
    Ok((sol, work))
}

pub(super) fn relaxation(ncon: usize, aspect: f64) -> Pair {
    if ncon <= 25 {
        [1.0, 1.0]
    } else if aspect <= 5.0 {
        [0.9, 1.0]
    } else if aspect <= 15.0 {
        [0.8, 0.8]
    } else {
        [0.8, 0.6]
    }
}
