//! 给定法向解的平移（TangCG）与稳态滚动（SteadyGS、ConvexGS 或 GDsteady）切向接触问题。采用常数库仑摩擦，
//! 对应 `m_stang.f90:369–517` 的 TANG 循环、`m_solvpt.f90:1342–2755` 和 `gdsteady.f90`。

use crate::influence::{Convolution, InfluenceMatrix};
use crate::normal::{Preconditioner, UniformGrid};
use std::fmt;

mod audit;
mod cg;
mod convex;
mod element;
mod gd;
mod gd_fft;
pub use gd::{GdStats, RollingAlgorithm};
use gd_fft::GdFft;
mod operators;
mod rolling;
mod spectral;
mod sweep;
pub use rolling::{
    solve_steady_rolling, solve_steady_rolling_from, solve_steady_rolling_with_algorithm, Creepage,
    SteadyRollingInitial, SteadyRollingProblem, SteadyRollingSolverParams,
};
pub(crate) use rolling::{
    steady_rolling_algorithm, GsSweeps, RollingChoice, RollingRhs, RollingWorkspace,
};
mod solve;
pub use solve::solve_shift;

type Pair = [f64; 2];

/// 物体 1 相对物体 2 的平移及绕原点的转角（`m_sdis.f90:556–579`）。
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct RigidShift {
    /// 沿 x 轴的平移量（mm）。
    pub cksi: f64,
    /// 沿 y 轴的平移量（mm）。
    pub ceta: f64,
    /// 绕原点的转角（rad）。
    pub cphi: f64,
}

/// TangCG 和外层 TANG 循环的参数（`m_solvpt.f90:1507,1710–1720`、`m_stang.f90:369–387`）。
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct TangentialSolverParams {
    /// 每次 TangCG 调用的迭代上限。
    pub maxcg: usize,
    /// TANG 外层迭代上限。
    pub maxin: usize,
    /// 面力更新量的相对容差。
    pub eps: f64,
    /// 残差预条件方式。
    pub preconditioner: Preconditioner,
    /// 面力卷积方式（`m_aijpj.f90:258–451,712–1015`），缺省取 FFT。
    pub convolution: Convolution,
}

impl Default for TangentialSolverParams {
    /// `maxcg = 999` 取自 `solv_init` 的 `maxgs`（`m_hierarch_data.f90:1781`），
    /// `maxin = 20` 和 `eps = 1e-5` 分别取自 `m_hierarch_data.f90:1782` 和 `m_hierarch_data.f90:1786`。
    /// 预条件器取 [`Preconditioner::Fft`]，对应启用 MKL FFT 的弹性 TangCG 路径（`m_solvpt.f90:1378–1381`）。
    fn default() -> Self {
        Self {
            maxcg: 999,
            maxin: 20,
            eps: 1e-5,
            convolution: Convolution::Fft,
            preconditioner: Preconditioner::Fft,
        }
    }
}

/// 给定当前接触集和法向压力的平移问题（`m_stang.f90:28–94,742–789`）。
#[derive(Clone, Copy, Debug)]
pub struct ShiftProblem<'a> {
    /// 潜在接触区的均匀网格，场下标为 ix + mx·iy。
    pub grid: UniformGrid,
    /// 首个单元中心的 x 坐标（mm）。
    pub x0: f64,
    /// 首个单元中心的 y 坐标（mm）。
    pub y0: f64,
    /// 间距与计算网格相同、尺寸覆盖计算网格的弹性影响系数。
    pub influence: &'a InfluenceMatrix,
    /// 组合剪切模量 G。
    pub shear_modulus: f64,
    /// 法向压力，每个接触单元的值须为正。
    pub normal_pressure: &'a [f64],
    /// 法向解给出的接触单元掩码。
    pub in_contact: &'a [bool],
    /// 常数库仑摩擦系数 μ。
    pub friction: f64,
    /// 刚体平移和转角。
    pub shift: RigidShift,
    /// 迭代参数。
    pub solver: TangentialSolverParams,
}

/// 接触单元划分（`m_solvpt.f90:1742–1793`）。
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum ElementState {
    /// 接触区外部。
    Exterior,
    /// 粘着。
    Adhesion,
    /// 滑移。
    Slip,
}

/// 一次 TangCG、GDsteady 迭代或 ConvexGS、SteadyGS 扫描结束后的统计量
/// （`m_solvpt.f90:1813–1823,2240–2300,2638–2669`）。
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct TangentialIteration {
    /// 从 1 起的 TANG 轮次。
    pub call: usize,
    /// 本次内层调用中从 1 起的迭代或扫描序号。
    pub iteration: usize,
    /// 粘着单元数。
    pub adhesion: usize,
    /// 滑移单元数。
    pub slip: usize,
    /// 本次面力更新量 dif。
    pub dif: f64,
    /// 原始停止阈值 difid。长接触段和 ConvexGS 的小松弛参数会收紧实际判据。
    pub difid: f64,
}

/// 切向面力、滑移量、合力以及迭代状态（`m_soutpt.f90:445–498`、`m_stang.f90:369–517`）。
#[derive(Clone, Debug, PartialEq)]
pub struct TangentialSolution {
    /// x 面力分量。
    pub px: Vec<f64>,
    /// y 面力分量。
    pub py: Vec<f64>,
    /// 潜在接触区内所有单元的状态。
    pub state: Vec<ElementState>,
    /// x 相对滑移 ss/dq，仅在滑移单元上输出。平移时 dq = 1，滚动时 dq = dx。
    pub sx: Vec<f64>,
    /// y 相对滑移 ss/dq，仅在滑移单元上输出。平移时 dq = 1，滚动时 dq = dx。
    pub sy: Vec<f64>,
    /// 面力积分的 x 分量（N）。
    pub fx: f64,
    /// 面力积分的 y 分量（N）。
    pub fy: f64,
    /// 绕原点的力矩（N·mm）。
    pub mz: f64,
    /// 各次内层调用的迭代或扫描总数。
    pub inner_iterations: usize,
    /// 实际执行的 TANG 轮数。
    pub tang_iterations: usize,
    /// 末次内层求解退出时的 dif。
    pub err: f64,
    /// 外层 TANG 已就绪且末次内层求解达到了收敛容差。
    pub converged: bool,
    /// 按调用、迭代先后排列的完整记录。设备上的求解只给出迭代总数，这里为空。
    pub history: Vec<TangentialIteration>,
}

/// 切向求解输入或预条件器错误（`m_solvpt.f90:1419–1459`）。
#[derive(Clone, Debug, PartialEq)]
pub enum TangentialError {
    /// 输入标量、法向压力或所用系数平面含非有限值。
    NonFiniteInput,
    /// 法向场或掩码长度与网格不符。
    LengthMismatch,
    /// 网格尺寸或间距无效，或与系数间距不同。
    InvalidGrid,
    /// 系数网格未覆盖计算网格。
    InfluenceGridTooSmall,
    /// 剪切模量不是正数。
    NonPositiveModulus,
    /// 迭代参数无效或逆核无法构造。
    InvalidSolverParams,
    /// 摩擦系数不是正数。
    InvalidFriction,
    /// 接触区内有非正压力。
    InvalidPressure,
    /// 初值的单元划分与给定法向解不一致（m_sdis.f90:724–751）。
    InvalidInitialState,
    /// 自身项的切向交叉系数超过允许阈值。
    NonDiagonalSelfTerm,
    /// ConvexGS 要求未平移、无耦合的弹性核（`m_visc.f90:205–360`）。
    InfluenceNotPlain,
    /// 稳态滚动方向超出 0 或 π 附近允许的范围（`m_sdis.f90:160–174`）。
    InvalidRollingDirection,
    /// 稳态滚动要求两体材料相同，切向与法向不耦合（`m_stang.f90:829–928`）。
    CouplingNotSupported,
    /// 设备运行出错。附设备给出的原因。
    Device(String),
}

impl fmt::Display for TangentialError {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        f.write_str(match self {
            Self::NonFiniteInput => "切向问题的输入或系数含非有限值",
            Self::LengthMismatch => "压力或接触掩码的长度与计算网格不符",
            Self::InvalidGrid => "网格尺寸或间距无效，或与影响系数的间距不同",
            Self::InfluenceGridTooSmall => "影响系数网格小于计算网格",
            Self::NonPositiveModulus => "组合剪切模量须为正",
            Self::InvalidSolverParams => "迭代参数无效或无法构造切向逆核",
            Self::InvalidFriction => "库仑摩擦系数须为正",
            Self::InvalidInitialState => "初始切向划分与法向解不一致",
            Self::InvalidPressure => "接触区内的法向压力须为正",
            Self::InfluenceNotPlain => "ConvexGS 要求未平移、无耦合的弹性影响系数",
            Self::InvalidRollingDirection => "滚动方向须与 0 或 π 相差小于 0.01 rad",
            Self::CouplingNotSupported => "稳态滚动要求法向与切向的耦合系数为零",
            Self::NonDiagonalSelfTerm => "自身项的切向非对角分量超过阈值",
            Self::Device(reason) => return write!(f, "设备上的切向求解失败：{reason}"),
        })
    }
}
impl std::error::Error for TangentialError {}

#[cfg(test)]
mod tests;
