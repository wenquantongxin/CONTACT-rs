/// 一个真实斑的一次法、切向求解计数（m_snorm.f90:131–203、m_stang.f90:380–387、701–702）。
#[derive(Clone, Copy, Debug, Default, PartialEq, Eq)]
pub struct SolverCounts {
    /// 初始接触单元数。
    pub contact0: usize,
    /// 初始外部单元数。
    pub exterior0: usize,
    /// 求解后接触单元数。
    pub contact: usize,
    /// 求解后外部单元数。
    pub exterior: usize,
    /// NormCG 迭代数。
    pub cg_iterations: usize,
    /// 首轮 SteadyGS 的初始粘着数。
    pub adhesion0: usize,
    /// 首轮 SteadyGS 的初始滑动数。
    pub slip0: usize,
    /// 最终粘着单元数。
    pub adhesion: usize,
    /// 最终滑动单元数。
    pub slip: usize,
    /// SteadyGS 累计扫描数。
    pub gs_iterations: usize,
}
