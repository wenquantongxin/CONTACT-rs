//! 等截面钢轨与旋转对称车轮的放置、平面接触搜索及稳态刚体蠕滑率
//! （m_wr_profiles、m_wr_locatecp、m_wr_undefdist、m_wr_rigslip）。长度为 mm，角度为 rad，时间为 s。
//!
//! 给定轮对高度，[contact_search] 返回真实接触斑与近失斑。[ContactPatch::geometry] 使用搜索保存的
//! 参考弧长，按库的左右行序返回未变形距离，并将子斑形状外的单元置为 1e30。
//! 已有网格及参考点时，[patch_geometry] 可计算整个矩形潜在区的未变形距离。
mod grid;
mod interpolate;
pub mod marker;
mod patch;
mod place;
mod search;
mod solve;
pub use search::{
    contact_search, planform_labels, planform_mask, ContactPatch, NearMiss, Planform, SearchParams,
    SearchResult,
};
pub use solve::{
    marker_profiles, observe_at_markers, observe_wheels_in_batches, read_record, seen_before,
    solve_at_markers, solve_at_position, solve_at_position_loads,
    solve_at_position_with_patch_forces, solve_at_position_with_workspace, solve_vertical_force,
    solve_wheels_in_batches, BrentBranch, CallWork, MarkerField, MarkerModel, MarkerObservation,
    MarkerPatch, MarkerSettings, Module1Params, PatchLoads, PatchSolution, PositionLoads,
    PositionSolution, PowerLawTerm, RecordError, RecordHeader, RecordedCall, Route, Seen,
    SolveRecorder, SolverCounts, VerticalForceSolution, WheelMarkers, WheelRailError,
    WheelRailProblem, ZIterate, ZStatus, ZStep,
};
#[cfg(test)]
mod tests;
use crate::{profile::ProfileError, spline::SplineError};
use marker::{Marker, RotMat, Vec3};
pub use patch::patch_geometry;
pub use place::{contact_location, place};
use std::fmt;

/// 轮轨侧别（m_wr_profiles.f90:65-67）。内部使用右侧视图。
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum Side {
    /// 左轮，C1=0。
    Left,
    /// 右轮，C1=1。
    Right,
}
impl Side {
    fn sign(self) -> f64 {
        match self {
            Self::Left => -1.,
            Self::Right => 1.,
        }
    }
}
/// 轨道尺寸（mm）和角度（rad），使用量规高度处的测量点（m_wr_profiles.f90:65-126）。
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct TrackParams {
    /// 钢轨量规高度。
    pub gauge_height: f64,
    /// 轨距。
    pub track_gauge: f64,
    /// 钢轨放置时使用的 cant_angle，钢轨绕轨道 x 轴转过其负值。
    pub cant: f64,
    /// 钢轨横移偏差，采用库的左右约定。
    pub rail_dy: f64,
    /// 钢轨垂移偏差。
    pub rail_dz: f64,
    /// 钢轨侧滚偏差。
    pub rail_roll: f64,
}
/// 轮对尺寸，mm。三参数入口使用型面名义半径（contact_addon.f90:3051-3065）。
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct WheelsetParams {
    /// 两轮内侧面之间的距离。
    pub flange_back_dist: f64,
    /// 轮缘背面在型面中的横坐标。
    pub flange_back_pos: f64,
    /// 车轮名义滚动半径。
    pub nominal_radius: f64,
}
/// 轮对状态，长度 mm，角度 rad，速度按秒计（m_wr_profiles.f90:210-212、m_wr_rigslip.f90:215-302）。
#[derive(Clone, Copy, Debug, Default, PartialEq)]
pub struct WheelsetState {
    /// 沿轨道的里程，等截面直轨的局部原点随轮对前进。
    pub s: f64,
    /// 横移。
    pub y: f64,
    /// 垂移，z 向下。
    pub z: f64,
    /// 侧滚角。
    pub roll: f64,
    /// 摇头角。
    pub yaw: f64,
    /// 点头角，旋转对称车轮的几何与此角无关。
    pub pitch: f64,
    /// 纵向速度。
    pub vs: f64,
    /// 横向速度。
    pub vy: f64,
    /// 垂向速度。
    pub vz: f64,
    /// 侧滚角速度。
    pub vroll: f64,
    /// 摇头角速度。
    pub vyaw: f64,
    /// 点头角速度。
    pub vpitch: f64,
}
/// 内部右侧视图的放置标记（m_wr_profiles.f90:88-212）。
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct Placement {
    /// 钢轨型面在轨道系中的标记。
    pub rail_in_track: Marker,
    /// 车轮型面在轮对系中的标记。
    pub wheel_in_wheelset: Marker,
    /// 轮对在轨道系中的标记。
    pub wheelset_in_track: Marker,
}
impl Placement {
    /// 组合得到车轮型面在轨道系中的标记（m_wr_undefdist.f90:260）。
    pub fn wheel_in_track(&self) -> Marker {
        self.wheel_in_wheelset.to_global(self.wheelset_in_track)
    }
}
/// 库输出约定下的接触参考点和网格，单位 mm、rad（contact_addon.f90:4828-5013、5174-5217）。
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct PatchFrame {
    /// 参考点轨道纵坐标。
    pub x: f64,
    /// 参考点轨道横坐标。
    pub y: f64,
    /// 参考点轨道垂坐标。
    pub z: f64,
    /// 接触角。
    pub delta: f64,
    /// 沿纵向的单元数。
    pub mx: usize,
    /// 沿切平面横向的单元数。
    pub my: usize,
    /// 首列中心的局部纵向坐标。
    pub xc1: f64,
    /// 库输出中首行中心的局部横向坐标。
    pub yc1: f64,
    /// 纵向步长。
    pub dx: f64,
    /// 横向步长。
    pub dy: f64,
}
impl PatchFrame {
    fn marker(&self, side: Side) -> Result<Marker, GeometryError> {
        if [self.x, self.y, self.z, self.delta]
            .iter()
            .any(|v| !v.is_finite())
        {
            return Err(GeometryError::InvalidInput);
        }
        let s = side.sign();
        Ok(Marker::new(
            Vec3::new(self.x, s * self.y, self.z),
            RotMat::rx(s * self.delta),
        ))
    }
}
/// 未变形距离、压入量和稳态滚动运动学（m_wr_undefdist.f90:567-670、m_wr_rigslip.f90:322-365）。
#[derive(Clone, Debug, PartialEq)]
pub struct PatchGeometry {
    /// 平移后的未变形距离（mm），x 最快，库左轮行序。
    pub h: Vec<f64>,
    /// 压入量（mm），等于原始最小间隙的相反数。
    pub pen: f64,
    /// 平均滚动速度（mm/s）。
    pub veloc: f64,
    /// 滚动方向（rad）。
    pub chi: f64,
    /// 滚动步长（mm）。
    pub dq: f64,
    /// 纵向蠕滑率。
    pub cksi: f64,
    /// 横向蠕滑率，库输出符号。
    pub ceta: f64,
    /// 自旋蠕滑率（rad/mm），库输出符号。
    pub cphi: f64,
}
/// 型面、坐标或网格无法用于轮轨几何计算（m_wr_profiles.f90、m_wr_undefdist.f90）。
#[derive(Debug)]
pub enum GeometryError {
    /// 型面种类、参数或坐标无效。
    InvalidInput,
    /// 网格或车轮采样范围无效，或无法分配网格。
    InvalidGrid,
    /// 车轮投影折返，裁掉的节点超过型面许可范围（m_wr_locatecp.f90:5776-5786）。
    WheelFoldback,
    /// 首次搜索的最深局部极小位于钢轨端点（m_wr_locatecp.f90:2685-2692）。
    ProfileEndpoint,
    /// 局部极小数超过 Fortran 搜索数组可用容量（m_wr_locatecp.f90:5321-5331）。
    TooManyMinima,
    /// 钢轨量规点计算失败。
    Profile(ProfileError),
    /// 样条窗口或反求失败。
    Spline(SplineError),
}
impl From<ProfileError> for GeometryError {
    fn from(e: ProfileError) -> Self {
        Self::Profile(e)
    }
}
impl From<SplineError> for GeometryError {
    fn from(e: SplineError) -> Self {
        Self::Spline(e)
    }
}
impl fmt::Display for GeometryError {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        write!(f, "轮轨几何计算失败（{self:?}）")
    }
}
impl std::error::Error for GeometryError {
    fn source(&self) -> Option<&(dyn std::error::Error + 'static)> {
        match self {
            Self::Profile(e) => Some(e),
            Self::Spline(e) => Some(e),
            _ => None,
        }
    }
}
