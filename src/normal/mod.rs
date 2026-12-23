//! 无摩擦法向接触的 NormCG 求解器。采用有效集共轭梯度法，
//! 对应 `m_solvpn.f90:25–470` 的单斑路径及 `m_snorm.f90:129–138,215`。

use crate::influence::{Convolution, InfluenceMatrix};
use std::fmt;

mod estimate;
mod operators;
mod spectral;
mod subpatch;
pub use estimate::{estimate_initial_contact, ContactEstimate};
pub use subpatch::SubPatchInteraction;
mod solve;
pub use solve::{solve_normal, solve_normal_subpatches};
pub(crate) use solve::{solve_with_workspace, NormalWorkspace};

/// 潜在接触区的均匀网格（`m_snorm.f90:59–60`）。单元下标为 `ix + mx * iy`。
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct UniformGrid {
    /// 滚动方向的单元数（`m_aijpj.f90:153–156`）。
    pub mx: usize,
    /// 横向的单元数（`m_aijpj.f90:153–156`）。
    pub my: usize,
    /// 滚动方向间距，用于计算单元面积（`m_snorm.f90:60,215`）。
    pub dx: f64,
    /// 横向间距，用于计算单元面积（`m_snorm.f90:60,215`）。
    pub dy: f64,
}

/// 法向载荷的控制方式（`m_solvpn.f90:102–115,156–171,419–423`）。
#[derive(Clone, Copy, Debug, PartialEq)]
pub enum NormalControl {
    /// 给定刚体压入量，求总法向力（`m_snorm.f90:215`）。
    Penetration(f64),
    /// 给定正的总法向力，求刚体压入量（`m_solvpn.f90:156–171,423`）。
    Force(f64),
}

/// NormCG 的残差预条件方式（`m_solvpn.f90:204–214`）。
#[derive(Clone, Copy, Debug, Default, PartialEq, Eq)]
pub enum Preconditioner {
    /// 直接使用残差（`m_solvpn.f90:208–210`）。
    None,
    /// 对残差应用 FFT 构造的法向逆核（`m_aijpj.f90:457–708`）。
    #[default]
    Fft,
}

/// 共轭梯度迭代上限、压力更新停止判据和预条件器（`m_solvpn.f90:185–214`）。
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct SolverParams {
    /// 共轭梯度迭代的最大次数（`m_solvpn.f90:197`）。
    pub maxcg: usize,
    /// 压力更新均方根相对压力均方根的容差（`m_solvpn.f90:195–197,276–287`）。
    pub eps: f64,
    /// 残差预条件器，默认与带 MKL 的 CONTACT 一样启用 FFT 逆核（`m_snorm.f90:70–79`）。
    pub preconditioner: Preconditioner,
    /// 面力卷积方式（`m_aijpj.f90:258–451,712–1015`），缺省取 FFT。
    pub convolution: Convolution,
}

impl Default for SolverParams {
    /// 采用 CONTACT 的 maxgs=999、eps=1e−5（`m_hierarch_data.f90:1781–1786`）和 FFT 预条件器。
    fn default() -> Self {
        Self {
            maxcg: 999,
            eps: 1e-5,
            convolution: Convolution::Fft,
            preconditioner: Preconditioner::default(),
        }
    }
}

/// 继承的单元划分和压力估计（`m_snorm.f90:129–138`）。
#[derive(Clone, Copy, Debug)]
pub struct InitialState<'a> {
    /// 每个单元是否处于接触集（`m_solvpn.f90:133–138`）。
    pub in_contact: &'a [bool],
    /// 各单元压力，初始化时会清零外部单元的压力（`m_snorm.f90:131–138`）。
    pub pressure: &'a [f64],
}

/// 单个潜在接触区的法向问题（`m_solvpn.f90:25–45`）。
#[derive(Clone, Copy, Debug)]
pub struct NormalProblem<'a> {
    /// 单元中心所在的计算网格（`m_snorm.f90:59–60`）。
    pub grid: UniformGrid,
    /// 未变形距离，正值表示分离。按 x 最快排列（`m_snorm.f90:107–112`）。
    pub h: &'a [f64],
    /// 法向卷积取 (3,3) 分量。间距须与计算网格一致，尺寸须覆盖计算网格
    /// （`m_aijpj.f90:308–312`）。
    pub influence: &'a InfluenceMatrix,
    /// 组合剪切模量 G，用于将影响系数换算为位移（`m_aijpj.f90:235–237`）。
    pub shear_modulus: f64,
    /// 给定压入量或法向力（`m_solvpn.f90:102–115,156–171`）。
    pub control: NormalControl,
    /// 收敛判据和迭代上限（`m_solvpn.f90:185–197`）。
    pub solver: SolverParams,
    /// 可选初值，缺省时从全外部、零压力开始（`m_solvpn.f90:133–154`）。
    pub initial: Option<InitialState<'a>>,
}

/// NormCG 退出时的解和停止信息（`m_solvpn.f90:419–447`）。
#[derive(Clone, Debug, PartialEq)]
pub struct NormalSolution {
    /// 按网格顺序排列的压力估计（`m_solvpn.f90:271–274`）。
    pub pressure: Vec<f64>,
    /// 退出时的接触单元集（`m_solvpn.f90:310–399`）。
    pub in_contact: Vec<bool>,
    /// 刚体压入量（`m_solvpn.f90:106,423`）。
    pub pen: f64,
    /// 法向总力，力控取给定值，压入控制对压力作面积积分（`m_snorm.f90:215`）。
    pub fn_total: f64,
    /// 实际执行的共轭梯度迭代数（`m_solvpn.f90:128,201`）。
    pub iterations: usize,
    /// 末次压力更新的均方根（`m_solvpn.f90:280,447`）。
    pub err: f64,
    /// 退出时接触集稳定且压力更新满足容差（`m_solvpn.f90:197`）。
    pub converged: bool,
}

/// 法向求解的输入或发散错误（`m_solvpn.f90:25–45,425–437`）。
#[derive(Clone, Debug, PartialEq)]
pub enum NormalError {
    /// 输入标量、场或参与法向卷积的系数含无穷或 NaN（`m_solvpn.f90:33–45`）。
    NonFiniteInput,
    /// 距离、接触集或压力的长度与网格单元数不符（`m_snorm.f90:59,131–138`）。
    LengthMismatch,
    /// 网格尺寸、间距无效，或间距与影响系数不一致（`m_snorm.f90:59–60`）。
    InvalidGrid,
    /// 影响系数矩阵覆盖的网格过小（`m_aijpj.f90:308–312`）。
    InfluenceGridTooSmall,
    /// 组合剪切模量须为正（`m_aijpj.f90:235–237`）。
    NonPositiveModulus,
    /// 迭代参数无效，或选定的预条件器无可表示的逆核（`m_solvpn.f90:185–207`）。
    InvalidSolverParams,
    /// 子斑编号或其耦合系数无效（m_solvpn.f90:968–991）。
    InvalidSubpatch,
    /// 力控需要正的法向力（`m_solvpn.f90:156–171`）。
    NonPositiveForce,
    /// 初始接触估计的几何半径须为正（`m_sdis.f90:864–877`）。
    InvalidEstimate,
    /// 达到迭代上限并满足 Fortran 的发散条件（`m_solvpn.f90:425–437`）。
    Diverged {
        /// 已完成的迭代次数（`m_solvpn.f90:432`）。
        iterations: usize,
        /// 末次更新的均方根（`m_solvpn.f90:280`）。
        rms_upd: f64,
        /// 最近计算的压力均方根（`m_solvpn.f90:285–287`）。
        rms_xk: f64,
    },
    /// 设备上的求解失败：迭代中出现非有限值，或设备运行出错。附设备给出的原因。
    Device(String),
}

impl fmt::Display for NormalError {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        f.write_str(match self {
            Self::NonFiniteInput => "法向问题的输入含非有限值",
            Self::LengthMismatch => "网格场的长度与单元数不符",
            Self::InvalidGrid => "网格尺寸或间距无效，或与影响系数的间距不一致",
            Self::InfluenceGridTooSmall => "影响系数矩阵小于计算网格",
            Self::NonPositiveModulus => "组合剪切模量须为正",
            Self::InvalidSolverParams => "迭代上限或容差无效，或无法构造所选预条件器",
            Self::InvalidEstimate => "初始接触估计的半径须为正",
            Self::InvalidSubpatch => "子斑编号或相互作用系数无效",
            Self::NonPositiveForce => "力控的总法向力须为正",
            Self::Diverged { iterations, rms_upd, rms_xk } => {
                return write!(f, "法向求解在第 {iterations} 次迭代发散，更新均方根 {rms_upd}，压力均方根 {rms_xk}");
            }
            Self::Device(reason) => return write!(f, "设备上的法向求解失败：{reason}"),
        })
    }
}

impl std::error::Error for NormalError {}

#[cfg(test)]
mod tests;
