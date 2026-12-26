//! 平面 module 1 的单侧轮轨求解（m_wr_totforce.f90:46–199）。
use super::*;
use crate::{
    hertz::HertzError, influence::InfluenceError, normal::NormalError, profile::Profile,
    tangential::TangentialError,
};
mod brent;
mod forces;
mod initial;
mod markers;
mod position;
mod record;
mod vertical;
pub use markers::{
    marker_profiles, observe_at_markers, observe_wheels_in_batches, solve_at_markers,
    solve_wheels_in_batches, MarkerField, MarkerModel, MarkerObservation, MarkerPatch,
    MarkerSettings, WheelMarkers,
};
pub use position::{
    solve_at_position, solve_at_position_loads, solve_at_position_with_patch_forces,
    solve_at_position_with_workspace, PatchLoads, PositionLoads,
};
pub use record::{
    read_record, seen_before, CallWork, RecordError, RecordHeader, RecordedCall, Route, Seen,
    SolveRecorder,
};
pub use vertical::solve_vertical_force;
/// 相同弹性半空间、常数摩擦及 Johnson 单轮求解的参数（m_wr_solvecp.f90:291–309、496–501）。
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct Module1Params {
    /// 两体的剪切模量（N/mm²）。
    pub shear_modulus: f64,
    /// 两体的泊松比。
    pub poisson: f64,
    /// 静摩擦系数。库的常数摩擦入口将其下限设为 1e-6。
    pub fstat: f64,
    /// 动摩擦系数，本路径与静摩擦系数相同。
    pub fkin: f64,
    /// 每次法向或切向求解的内迭代上限。
    pub maxgs: usize,
    /// 外层切向迭代上限。
    pub maxin: usize,
    /// 轮对高度迭代上限。
    pub maxnr: usize,
    /// 法切交替次数，本路径为 1。
    pub maxout: usize,
    /// 求解相对容差，同时用于高度收敛判据。
    pub eps: f64,
    /// 几何阶段的相对滚动步长，稳态求解前将实际步长置为 dx。
    pub dqrel: f64,
}
impl Module1Params {
    fn settings(&self) -> Result<crate::module3::Settings, WheelRailError> {
        let solver = crate::tangential::SteadyRollingSolverParams {
            maxgs: self.maxgs,
            maxin: self.maxin,
            eps: self.eps,
        };
        Ok(crate::module3::Settings::new(
            self.shear_modulus,
            self.poisson,
            self.fstat,
            self.fkin,
            self.maxout,
            solver,
        )?)
    }
}
/// 轮轨材料、几何与运动状态。力控时高度初值取 0（m_wr_totforce.f90:981–1004）。
#[derive(Clone, Copy, Debug)]
pub struct WheelRailProblem<'a> {
    /// 轮对侧别。
    pub side: Side,
    /// 等截面钢轨型面。
    pub rail: &'a Profile,
    /// 旋转对称车轮型面。
    pub wheel: &'a Profile,
    /// 轨道尺寸与姿态。
    pub track: TrackParams,
    /// 轮对尺寸。
    pub wheelset: WheelsetParams,
    /// 给定轮对位置、姿态与速度。
    pub state: WheelsetState,
    /// 轨迹搜索和潜在网格参数。
    pub search: SearchParams,
    /// 材料、摩擦及求解设置。
    pub params: Module1Params,
}
impl WheelRailProblem<'_> {
    pub(super) fn checked(&self) -> Result<Self, WheelRailError> {
        let p = self.params;
        if !p.dqrel.is_finite() {
            return Err(WheelRailError::InvalidInput);
        }
        let mu = p.settings()?.friction;
        Ok(Self {
            params: Module1Params {
                fstat: mu,
                fkin: mu,
                ..p
            },
            ..*self
        })
    }
}

pub use crate::module3::SolverCounts;
/// 真实斑的几何、场和力。各分量采用 CONTACT 库的符号和行序（contact_addon.f90:4828–5013、5305–5876）。
#[derive(Clone, Debug)]
pub struct PatchSolution {
    /// 搜索所得的参考点、子斑与网格。
    pub patch: ContactPatch,
    /// 未变形距离、压入量及稳态运动学。
    pub geometry: PatchGeometry,
    /// 求解所用或由法向力反求的压入量（m_snorm.f90:199–216），单位 mm。
    pub approach: f64,
    /// 纵向刚性滑移 hs1_x/dq，按库的横向行序输出（contact_addon.f90:5814–5821）。
    pub wx: Vec<f64>,
    /// 横向刚性滑移（contact_addon.f90:5818–5821）。
    pub wy: Vec<f64>,
    /// 切应力向量模的最大值，单位 N/mm²（cntc_getMaximumTraction）。
    pub ptmax: f64,
    /// RE 83 磨耗数及横向两种功密度，采用库的输出行序（contact_addon.f90:5756–5876）。
    pub wear: crate::module3::Wear,
    /// 法向压力。
    pub pn: Vec<f64>,
    /// 纵向切向面力。
    pub px: Vec<f64>,
    /// 横向切向面力。
    pub py: Vec<f64>,
    /// 纵向相对滑移，已除以滚动步长。
    pub sx: Vec<f64>,
    /// 横向相对滑移，已除以滚动步长。
    pub sy: Vec<f64>,
    /// 逐单元划分，0 为外部，1 为粘着，2 为滑动。
    pub eldiv: Vec<u8>,
    /// 接触坐标中的法向力、两个切向力及自旋力矩。
    pub contact_forces: [f64; 4],
    /// 本斑在轨道、轮对、钢轨型面及车轮型面坐标中的力和力矩。
    pub global_forces: [f64; 24],
    /// 接触位置的库输出，含第 15–17 项压力中心。库未赋值的第 29、39 项为 NaN。
    pub location: [f64; 43],
    /// 接触、粘着、滑动面积（mm²）。
    pub areas: [f64; 3],
    /// 最大法向压力（N/mm²）。
    pub pmax: f64,
    /// 弹性储能（J）。
    pub elastic_energy: f64,
    /// 摩擦功率（W）。
    pub frictional_power: f64,
    /// 弹性接触求解的计数。
    pub counts: SolverCounts,
    /// 法向迭代是否在上限内达到容差。无接触时为 `true`。
    pub normal_converged: bool,
    /// 切向迭代是否在上限内达到容差且划分稳定。无需切向求解时为 `true`。
    pub tangential_converged: bool,
}
/// 一侧车轮的求解结果，返回时已删除空斑（m_wr_totforce.f90:203–257）。
#[derive(Clone, Debug)]
pub struct PositionSolution {
    /// 按库编号排列的承载斑。
    pub patches: Vec<PatchSolution>,
    /// 未参与求解的近失斑。
    pub near_misses: Vec<NearMiss>,
    /// 本次搜索中的包围盒是否重叠。
    pub has_overlap: bool,
    /// 最近一次搜索的一维网格最小间隙（mm）。
    pub gap_min: f64,
    /// cntc_getGlobalForces 对该侧车轮的合计（icp = −1）。
    pub global_forces: [f64; 24],
}
/// 高度迭代的 Brent 更新分支（m_wr_brentmeth.f90:659–864）。
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum BrentBranch {
    /// 1.a，嵌入区间加倍。
    DoubleStep,
    /// 1.b，按当前斜率外推。
    ExtrapolateSlope,
    /// 1.c，按两端残差外推。
    ExtrapolateTable,
    /// 三点逆二次插值。
    InverseQuadratic,
    /// 使用幂律导数的割线步。
    SecantSlope,
    /// 使用现在和先前最优点的割线步。
    SecantBc,
    /// 括区两端的线性插值。
    Linear,
    /// 拒绝插值后取括区中点。
    Bisection,
}
/// 迭代点的来源（m_wr_totforce.f90:1011–1026、1162–1180）。
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum ZStep {
    /// 几何推算的接触起点，亦用于首次缺少幂律项时的几何下界。
    Start,
    /// 逐斑幂律估计。
    PowerLaw,
    /// Brent 更新。
    Brent(BrentBranch),
}
/// 一次幂律估计的逐斑输入（m_wr_totforce.f90:648–660）。
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct PowerLawTerm {
    /// 是否为近失斑。
    pub near_miss: bool,
    /// 同类斑中从 1 起的编号。
    pub index: usize,
    /// 按输出侧别镜像的接触角（rad）。
    pub alpha: f64,
    /// Fn 与压入量 1.5 次幂之比。
    pub c: f64,
    /// 内部右侧视图中的横向相对力。
    pub fs: f64,
    /// 当前高度加该斑细化后的极小间隙（mm）。
    pub z_contact: f64,
}
/// 高度迭代表的一行，按迭代先后返回（m_wr_brentmeth.f90:246–297）。
#[derive(Clone, Debug)]
pub struct ZIterate {
    /// 迭代序号，由 0 开始。
    pub k: usize,
    /// 确定本次高度的方法。
    pub step: ZStep,
    /// 采用幂律时模型是否由已求解的承载斑确定。
    pub is_complete: Option<bool>,
    /// 表中的轮对高度，k=0 时为推算的接触起点。
    pub z: f64,
    /// 表中残差加目标载荷（N）。
    pub fz: f64,
    /// 评估时的真实斑数，含尚未删除的空斑。
    pub npatch: usize,
    /// 依斑号记录的求解计数，k=0 为空。
    pub counts: Vec<SolverCounts>,
    /// 为本次更新而计算的幂律项，含转用 Brent 的步骤。
    pub power_law: Vec<PowerLawTerm>,
}
/// 轮对高度迭代的结束原因（m_wr_totforce.f90:908–916、1122–1133、1213–1232）。
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum ZStatus {
    /// 最优残差或括区步长满足收敛判据。
    Converged,
    /// 停止时两项容差均未满足，保留最后结果。
    ToleranceNotMet,
    /// 初始搜索无重叠，或首次求解的第一斑未承载。
    NoContact,
    /// 规定载荷小于 1e-9 N。
    ZeroForce,
}
/// 给定竖向力时最终评估的解（m_wr_totforce.f90:1199–1235）。
#[derive(Clone, Debug)]
pub struct VerticalForceSolution {
    /// 最后一次实际评估的轮对高度。
    pub z: f64,
    /// 该高度上的几何和力。
    pub solution: PositionSolution,
    /// 从几何估计起按 k 排列的迭代轨迹。
    pub iterates: Vec<ZIterate>,
    /// 终止原因。
    pub status: ZStatus,
    /// 迭代表是否检测到力的跳变。
    pub jump_detected: bool,
}
/// 轮轨求解错误（m_wr_totforce.f90:1057–1074、1186–1194、m_wr_brentmeth.f90:258–262）。
#[derive(Debug)]
pub enum WheelRailError {
    /// 轮轨几何计算失败。
    Geometry(GeometryError),
    /// 弹性影响系数计算失败。
    Influence(InfluenceError),
    /// 法向求解失败。
    Normal(NormalError),
    /// 切向求解失败。
    Tangential(TangentialError),
    /// 幂律的 Hertz 估计失败。
    Hertz(HertzError),
    /// 输入参数不适用于本求解路径。
    InvalidInput,
    /// 力或迭代估值不是有限数。
    NonFiniteIterate,
    /// 高度估值超出名义半径的 1.1 倍。
    HeightLimit,
    /// Brent 已用尽 100 个表项。
    TableFull,
    /// 法向或切向迭代在上限内未达到容差。只由按标记求解的入口报告。
    NotConverged,
}
impl std::fmt::Display for WheelRailError {
    fn fmt(&self, f: &mut std::fmt::Formatter<'_>) -> std::fmt::Result {
        write!(f, "轮轨接触求解失败（{self:?}）")
    }
}
impl std::error::Error for WheelRailError {
    fn source(&self) -> Option<&(dyn std::error::Error + 'static)> {
        match self {
            Self::Geometry(err) => Some(err),
            Self::Influence(err) => Some(err),
            Self::Normal(err) => Some(err),
            Self::Tangential(err) => Some(err),
            Self::Hertz(err) => Some(err),
            _ => None,
        }
    }
}
impl From<GeometryError> for WheelRailError {
    fn from(e: GeometryError) -> Self {
        Self::Geometry(e)
    }
}
impl From<InfluenceError> for WheelRailError {
    fn from(e: InfluenceError) -> Self {
        Self::Influence(e)
    }
}
impl From<NormalError> for WheelRailError {
    fn from(e: NormalError) -> Self {
        Self::Normal(e)
    }
}
impl From<TangentialError> for WheelRailError {
    fn from(e: TangentialError) -> Self {
        Self::Tangential(e)
    }
}
impl From<HertzError> for WheelRailError {
    fn from(e: HertzError) -> Self {
        Self::Hertz(e)
    }
}

impl From<crate::module3::PatchError> for WheelRailError {
    fn from(e: crate::module3::PatchError) -> Self {
        use crate::module3::PatchError;
        match e {
            PatchError::InvalidInput => Self::InvalidInput,
            PatchError::Hertz(e) => Self::Hertz(e),
            PatchError::Influence(e) => Self::Influence(e),
            PatchError::Normal(e) => Self::Normal(e),
            PatchError::Tangential(e) => Self::Tangential(e),
        }
    }
}
