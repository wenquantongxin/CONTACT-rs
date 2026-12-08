mod combine;
mod frame;
mod locus;
mod regions;
#[cfg(test)]
mod tests;

use super::{
    grid::{buffer, Grid},
    patch::{geometry_on_grid, validate_motion, SearchSampling},
    place::location_coordinates,
    GeometryError, Marker, PatchFrame, PatchGeometry, Placement, RotMat, Side, Vec3,
    WheelsetParams, WheelsetState,
};
use crate::{
    profile::{Profile, ProfileKind},
    spline::Spline2,
};
use std::sync::Arc;

/// 平面轨迹搜索参数（contact_addon.f90:2166-2183、m_wrprof_data.f90:645-653）。
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct SearchParams {
    /// 潜在网格纵向步长（mm），与库入口相同，下限为 1e-12。
    pub dx: f64,
    /// 切向横向步长（mm），下限为 1e-12，一维搜索步长取其 0.3 倍。
    pub ds: f64,
    /// 允许合并的最大接触角差（rad）。
    pub a_sep: f64,
    /// 共用一个潜在区的最大间隔（mm）。
    pub d_sep: f64,
    /// 完全合并的最大间隔（mm）。
    pub d_comb: f64,
    /// 转角作用距离（mm），缺省为 2·d_sep − d_comb。
    pub d_turn: Option<f64>,
    /// 近失斑扩展阈值（mm），缺省 −1。
    pub g_miss: f64,
    /// 单斑潜在网格单元上限，缺省 20000。
    pub npot_max: usize,
}
impl Default for SearchParams {
    fn default() -> Self {
        Self {
            dx: 0.5,
            ds: 0.5,
            a_sep: std::f64::consts::PI,
            d_sep: 8.,
            d_comb: 4.,
            d_turn: None,
            g_miss: -1.,
            npot_max: 20000,
        }
    }
}
/// IPLAN=4 的子斑矩形与相互作用系数（m_wr_solvecp.f90:519-585）。
#[derive(Clone, Debug, PartialEq)]
pub struct Planform {
    /// 内部右侧视图中每个矩形的 `[x_min, x_max, sp_min, sp_max]`（mm）。
    pub xylim: Vec<[f64; 4]>,
    /// 对称的子斑相互作用系数，主对角为 1。
    pub facsep: Vec<Vec<f64>>,
}
/// 已发生嵌入的接触斑（m_wr_locatecp.f90:484-617、4172-4548）。
#[derive(Clone, Debug)]
pub struct ContactPatch {
    /// 库输出约定下的参考点与潜在网格。
    pub frame: PatchFrame,
    /// 搜索保存的钢轨弧长（mm）。
    pub s_rail: f64,
    /// 搜索保存的车轮弧长（mm）。
    pub s_wheel: f64,
    /// 多子斑时的平面形状。
    pub planform: Option<Planform>,
    /// 细化极小点处的垂向间隙（mm）。
    pub gap_min: f64,
    /// 纵向相对曲率的一半（1/mm）。
    pub a1: f64,
    /// 横向相对曲率的一半（1/mm）。
    pub b1: f64,
    /// 间隙平方在嵌入区的积分权重。
    pub totgap: f64,
    side: Side,
    pub(super) angle: f64,
    pub(super) y_first: f64,
    profiles: Arc<SearchProfiles>,
    pub(super) x_track: [f64; 2],
    pub(super) y_track: [f64; 2],
    sp: [f64; 2],
}
// 同一次搜索的所有接触斑共享私有俯视图。车轮的新增断点也用于后续的等弧长采样。
#[derive(Debug)]
struct SearchProfiles {
    rail: Spline2,
    wheel: Spline2,
}

/// 无嵌入的局部间隙极小点，供轮对高度迭代使用（m_wr_locatecp.f90:2696-2747、590-602）。
#[derive(Clone, Debug)]
pub struct NearMiss {
    /// 参考点和几何阶段估算的潜在网格。
    pub frame: PatchFrame,
    /// 钢轨参考弧长（mm）。
    pub s_rail: f64,
    /// 车轮参考弧长（mm）。
    pub s_wheel: f64,
    /// 非负的极小间隙（mm）。
    pub gap_min: f64,
    /// 纵向相对曲率的一半（1/mm）。
    pub a1: f64,
    /// 横向相对曲率的一半（1/mm）。
    pub b1: f64,
}
/// 给定轮对高度的一次搜索结果（m_wr_locatecp.f90:53-162）。
#[derive(Clone, Debug)]
pub struct SearchResult {
    /// 真实接触斑，按库编号从外侧到线路中心排列。
    pub patches: Vec<ContactPatch>,
    /// 按间隙从小到大排列的近失斑，最多两个。
    pub near_misses: Vec<NearMiss>,
    /// 钢轨与车轮包围盒通过 N=0 的横、垂向检查。
    pub has_overlap: bool,
    /// 一维网格的全局最小垂向间隙，包围盒排除时按 :2432-2454 赋值。
    pub gap_min: f64,
}
/// 给定 C10 放置及轮对高度，搜索 D=2、P=2、T=3、N=0 的轮轨接触斑
/// （m_wr_solvecp.f90:40-182、m_wr_locatecp.f90:53-162）。位置与姿态取自 placement。
pub fn contact_search(
    placement: &Placement,
    side: Side,
    rail: &Profile,
    wheel: &Profile,
    wheelset: &WheelsetParams,
    _state: &WheelsetState,
    params: &SearchParams,
) -> Result<SearchResult, GeometryError> {
    Ok(search(
        placement,
        side,
        rail,
        wheel,
        wheelset.nominal_radius,
        params,
        SearchMode::Position,
    )?
    .0)
}

#[derive(Clone, Copy, PartialEq, Eq)]
pub(super) enum SearchMode {
    Position,
    ForceStart,
    Force,
}

// 近失斑的原始角可越过 ±π/2，幂律估计需要它，库输出的 roll 只能表示折回后的角。
pub(super) fn search(
    placement: &Placement,
    side: Side,
    rail: &Profile,
    wheel: &Profile,
    radius: f64,
    params: &SearchParams,
    mode: SearchMode,
) -> Result<(SearchResult, Vec<f64>), GeometryError> {
    if rail.kind != ProfileKind::Rail
        || wheel.kind != ProfileKind::Wheel
        || rail.s.len() < 2
        || wheel.s.len() < 2
        || [rail, wheel].iter().any(|p| {
            p.y.len() != p.s.len() || p.z.len() != p.s.len() || p.s.as_slice() != p.spline.s()
        })
        || ![
            radius,
            params.dx,
            params.ds,
            params.a_sep,
            params.d_sep,
            params.d_comb,
            params.g_miss,
        ]
        .iter()
        .all(|v| v.is_finite())
        || radius <= 0.
        || params.d_turn.is_some_and(|v| !v.is_finite())
        || params.npot_max == 0
    {
        return Err(GeometryError::InvalidInput);
    }
    // cntc_setPotContact(-1) 的输入限幅（contact_addon.f90:2166-2183），单位已为 mm、rad。
    let params = &SearchParams {
        dx: params.dx.max(1e-12),
        ds: params.ds.max(1e-12),
        a_sep: params.a_sep.max(0.),
        d_sep: params.d_sep.max(0.),
        d_comb: params.d_comb.max(0.),
        d_turn: params.d_turn.map(|v| v.max(0.)),
        ..*params
    };
    let locus = locus::sample(
        placement,
        rail,
        wheel,
        radius,
        params,
        mode == SearchMode::Position,
    )?;
    let mut result = SearchResult {
        patches: Vec::new(),
        near_misses: Vec::new(),
        has_overlap: locus.overlap,
        gap_min: locus.gap_min,
    };
    let mut near_angles = Vec::new();
    if !locus.overlap {
        return Ok((result, near_angles));
    }
    if locus.gap_min < -1000. {
        return Err(GeometryError::InvalidInput);
    }
    let regions = regions::find(&locus.rows, 0.3 * params.ds, radius)?;
    let regions = combine::combine(regions, params);
    if regions.is_empty() {
        return Ok((result, near_angles));
    }
    let profiles = Arc::new(SearchProfiles {
        rail: locus.rail,
        wheel: wheel.spline.clone().with_topview(false)?,
    });
    let wheel_in_track = placement.wheel_in_track();
    for r in regions {
        let (reference, sr, delta) = frame::reference(&r, &profiles.rail)?;
        let sw = profiles
            .wheel
            .s_at_y(reference.to_local(wheel_in_track).origin.y)?;
        let dim = frame::dimensions(
            &r,
            reference,
            sr,
            &profiles.rail,
            params,
            side,
            mode != SearchMode::ForceStart,
        )?;
        let (a1, b1) = frame::curvatures(
            &profiles.rail,
            &profiles.wheel,
            sr,
            sw,
            dim.sp,
            delta,
            radius,
        );
        if r.gap >= 0. {
            near_angles.push(delta);
            result.near_misses.push(NearMiss {
                frame: dim.frame,
                s_rail: sr,
                s_wheel: sw,
                gap_min: r.gap,
                a1,
                b1,
            });
        } else {
            let planform = frame::planform(&r, params, reference, sr);
            result.patches.push(ContactPatch {
                frame: dim.frame,
                s_rail: sr,
                s_wheel: sw,
                gap_min: r.gap,
                a1,
                b1,
                totgap: r.weight,
                planform,
                side,
                angle: delta,
                y_first: dim.y_first,
                profiles: Arc::clone(&profiles),
                x_track: dim.x_track,
                y_track: [r.bounds.lo.y, r.bounds.hi.y],
                sp: dim.sp,
            });
        }
    }
    Ok((result, near_angles))
}
/// 将 IPLAN=4 的各矩形边界用 nint 换成包含端点的单元下标，按库的左右行序输出
/// （m_gridfunc.f90:494-538）。非法网格返回空向量。
pub fn planform_mask(frame: &PatchFrame, planform: &Planform, side: Side) -> Vec<bool> {
    Grid::new(frame, side)
        .and_then(|grid| raster(&grid, planform, side, |_| true))
        .unwrap_or_default()
}
/// 把各子斑的矩形转成从 1 开始的编号，重叠处保留后一个编号，形状外为 0。
/// 行序同库，非法网格返回空向量（m_gridfunc.f90:518–535）。
pub fn planform_labels(frame: &PatchFrame, planform: &Planform, side: Side) -> Vec<usize> {
    Grid::new(frame, side)
        .and_then(|grid| raster(&grid, planform, side, |id| id))
        .unwrap_or_default()
}

fn raster<T: Copy + Default>(
    grid: &Grid,
    planform: &Planform,
    side: Side,
    tag: impl Fn(usize) -> T,
) -> Result<Vec<T>, GeometryError> {
    let mut result = buffer(grid.len)?;
    result.resize(grid.len, T::default());
    let indices = |lo: f64, hi: f64, a: super::grid::Axis| {
        let start = ((lo - a.first) / a.step).round().clamp(0., a.len as f64) as usize;
        let end = (((hi - a.first) / a.step).round() + 1.).clamp(0., a.len as f64) as usize;
        start..end
    };
    for (ip, &[xl, xh, yl, yh]) in planform.xylim.iter().enumerate() {
        let x = indices(xl, xh, grid.x);
        if x.is_empty() {
            continue;
        }
        for j in indices(yl, yh, grid.y) {
            let iy = if side == Side::Left {
                grid.y.len - 1 - j
            } else {
                j
            };
            let off = iy * grid.x.len;
            result[off + x.start..off + x.end].fill(tag(ip + 1));
        }
    }
    Ok(result)
}

impl ContactPatch {
    pub(super) fn reference(&self) -> Marker {
        let p = self.profiles.rail.eval(self.s_rail, Some(999.));
        Marker::new(Vec3::new(self.frame.x, p.y, p.z), RotMat::rx(self.angle))
    }

    /// 在搜索时的放置下取库约定的 43 项位置分量，未赋值项为 NaN。
    /// 钢轨与车轮的参考弧长直接来自搜索（m_wr_solvecp.f90:658-731）。
    pub fn contact_location(&self, placement: &Placement) -> [f64; 43] {
        let (mut v, _, _) =
            location_coordinates(placement, self.side, &self.frame, self.reference());
        v[7] = self.s_rail;
        v[12] = self.s_wheel;
        v
    }
    /// 用搜索保存的参考标记、原始弧长与嵌入区计算 h、pen 及蠕滑率。
    /// 使用同一次搜索的放置、钢轨和轮对。滚动步长为 dqrel 乘本斑有效纵向步长。
    /// 全网格计算 pen 后，将平面形状外的 h 设为 1e30（m_wr_undefdist、m_sdis.f90:466-473）。
    pub fn geometry(
        &self,
        placement: &Placement,
        rail: &Profile,
        wheelset: &WheelsetParams,
        state: &WheelsetState,
        dqrel: f64,
    ) -> Result<PatchGeometry, GeometryError> {
        validate_motion(wheelset.nominal_radius, state, dqrel)?;
        let f = PatchFrame {
            yc1: self.y_first,
            ..self.frame
        };
        let grid = Grid::new(&f, Side::Right)?;
        let allowed = self
            .planform
            .as_ref()
            .map(|p| raster(&grid, p, self.side, |_| true))
            .transpose()?;
        let mut g = geometry_on_grid(
            placement,
            self.side,
            &rail.spline,
            &self.profiles.wheel,
            wheelset.nominal_radius,
            state,
            self.reference(),
            grid,
            dqrel,
            Some(&SearchSampling {
                x_track: self.x_track,
                y_track: self.y_track,
                sp: self.sp,
                sw: self.s_wheel,
            }),
        )?;
        if let Some(allowed) = allowed {
            for (h, inside) in g.h.iter_mut().zip(allowed) {
                if !inside {
                    *h = 1e30;
                }
            }
        }
        Ok(g)
    }
}
