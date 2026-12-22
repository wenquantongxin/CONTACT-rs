//! SIMPACK 钢轨与车轮型面，采用 CONTACT 右侧视图和毫米单位（m_profile.f90）。
mod arc;
mod gauge;
mod grid;
pub(crate) use grid::section_indices;
mod simpack;
#[cfg(test)]
mod tests;

use crate::spline::{Spline2, SplineError};
use std::{f64::consts::PI, fmt, path::Path};

pub use gauge::{gauge_point, GaugePoint};

/// 型面种类（m_varprof.f90:74-122）。
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum ProfileKind {
    /// 钢轨，整体从内向外排列。
    Rail,
    /// 车轮，整体从外向内排列。
    Wheel,
}

/// 型面输入选项及其库缺省值（m_profile.f90:308-411）。
#[derive(Clone, Debug, PartialEq)]
pub struct ProfileOptions {
    /// 未指定时由文件扩展名判定。
    pub kind: Option<ProfileKind>,
    /// 与文件的 mirror.y 相加等于 1 时反射横坐标。
    pub mirror_y: i32,
    /// 与文件的 mirror.z 相加等于 1 时反射垂坐标。
    pub mirror_z: i32,
    /// 插值路径取 0。
    pub smoothing_method: i32,
    /// 文件单位换算之前的比例因子。
    pub scale: f64,
    /// 平滑参数 λ，插值路径取 0。
    pub smooth: f64,
    /// 后续几何计算可剔除的最大点数比例。
    pub max_omit: f64,
    /// 连续两个尖锐转角的过滤阈值（rad）。
    pub zigzag_threshold: f64,
    /// 判定折点的转角阈值（rad）。
    pub kink_high: f64,
    /// 折点邻域内许可的其他转角上限（rad）。
    pub kink_low: f64,
    /// 折点邻域半宽（mm）。
    pub kink_width: f64,
}

impl Default for ProfileOptions {
    fn default() -> Self {
        let kink_high = 30.0 * PI / 180.0;
        Self {
            kind: None,
            mirror_y: 0,
            mirror_z: 0,
            smoothing_method: 0,
            scale: 1.0,
            smooth: 0.0,
            max_omit: 0.5,
            zigzag_threshold: 150.0 * PI / 180.0,
            kink_high,
            kink_low: kink_high / 5.0,
            kink_width: 2.0,
        }
    }
}

/// 型面输入、几何或样条错误（m_profile.f90:752-982、986-1383）。
#[derive(Debug)]
pub enum ProfileError {
    /// Fortran 对相同输入给出的型面错误码。
    Input(i32),
    /// 文件读取失败，保留操作系统错误。
    Io(std::io::Error),
    /// C9 范围外的文件格式或平滑方式。
    NotSupported,
    /// 样条的输入或数值条件未满足。
    Spline(SplineError),
    /// 无法定义有限的几何量或量规高度。
    InvalidGeometry,
}

impl ProfileError {
    /// 型面状态码。已有的输入错误沿用 itask −1；无对应状态的 Rust 错误返回 −1
    /// （contact_addon.f90:4370、m_profile.f90:986-1383）。
    pub fn code(&self) -> i32 {
        match self {
            Self::Input(code) => *code,
            Self::Io(e) => e.raw_os_error().filter(|c| *c > 0).unwrap_or(1),
            Self::NotSupported | Self::Spline(_) | Self::InvalidGeometry => -1,
        }
    }
}
impl From<SplineError> for ProfileError {
    fn from(e: SplineError) -> Self {
        Self::Spline(e)
    }
}
impl fmt::Display for ProfileError {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        write!(f, "型面错误 {}（{self:?}）", self.code())
    }
}
impl std::error::Error for ProfileError {
    fn source(&self) -> Option<&(dyn std::error::Error + 'static)> {
        match self {
            Self::Io(e) => Some(e),
            Self::Spline(e) => Some(e),
            _ => None,
        }
    }
}

/// 处理后的右侧型面，y 向线路外侧，z 向下（m_profile.f90:752-982）。
#[derive(Clone, Debug)]
pub struct Profile {
    /// 钢轨或车轮。
    pub kind: ProfileKind,
    /// 清理后的横坐标（mm）。
    pub y: Vec<f64>,
    /// 清理后的垂坐标（mm）。
    pub z: Vec<f64>,
    /// 平移到型面原点的节点弧长（mm）。
    pub s: Vec<f64>,
    /// 分段的起止节点，含两端，下标从零开始。
    pub sections: Vec<usize>,
    /// 穿过节点的分段自然三次样条。
    pub spline: Spline2,
    /// 输入选项中保留给后续几何计算的最大剔除比例。
    pub max_omit: f64,
}

impl Profile {
    /// 生成库 itask 1、4、5 共用的采样位置（contact_addon.f90:4395-4424、4489-4566）。
    pub fn sample_positions(&self, isampl: i32, ds_out: f64) -> Vec<f64> {
        let s = self.spline.s();
        match isampl.clamp(-1, 100) {
            -1 => self.s.clone(),
            0 => s.to_vec(),
            1 if ds_out < 1e-4 || !ds_out.is_finite() => s.to_vec(),
            1 => {
                let n = ((s[s.len() - 1] - s[0]) / ds_out) as usize + 1;
                (0..n).map(|i| s[0] + i as f64 * ds_out).collect()
            }
            k => {
                let mut result = Vec::with_capacity(1 + (k as usize) * (s.len() - 1));
                result.push(s[0]);
                for pair in s.windows(2) {
                    let ds = (pair[1] - pair[0]) / f64::from(k);
                    result.extend((1..=k).map(|j| pair[0] + f64::from(j) * ds));
                }
                result
            }
        }
    }

    /// itask 1 的 (y,z)，越界时两个坐标取 999（contact_addon.f90:4570-4572）。
    pub fn values_at(&self, s: f64) -> (f64, f64) {
        let p = self.spline.eval(s, Some(999.0));
        (p.y, p.z)
    }

    /// itask 5 的型面倾角，弧度。越界使用端点斜率（contact_addon.f90:4676-4685）。
    pub fn inclination_at(&self, s: f64) -> f64 {
        let p = self.spline.eval(s, None);
        p.dz.atan2(p.dy)
    }
}

/// 读取 SIMPACK 文件，以扩展名前缀判别型面种类（m_varprof.f90:74-122、642-661）。
pub fn read_simpack_file(path: &Path, opts: &ProfileOptions) -> Result<Profile, ProfileError> {
    let ext = path
        .extension()
        .and_then(|v| v.to_str())
        .unwrap_or("")
        .to_ascii_lowercase();
    let kind = if ext.starts_with("prr") {
        ProfileKind::Rail
    } else if ext.starts_with("prw") {
        ProfileKind::Wheel
    } else {
        return Err(ProfileError::NotSupported);
    };
    require_kind(opts, kind)?;
    let bytes = std::fs::read(path).map_err(ProfileError::Io)?;
    parse_records(&bytes, kind, opts)
}

/// 从文件内容读取并处理单个 SIMPACK 型面（m_profile.f90:986-1383、752-982）。
pub fn parse_simpack(
    text: &str,
    kind: ProfileKind,
    opts: &ProfileOptions,
) -> Result<Profile, ProfileError> {
    require_kind(opts, kind)?;
    parse_records(text.as_bytes(), kind, opts)
}

/// 处理右侧视图的 (y, z) 点列（m），点序任意。等同于长度单位因子为 1、最小点距取库下限
/// 1e-6 的 SIMPACK 文件（m_profile.f90:986-1383、752-982）。
pub fn from_points(
    points: Vec<(f64, f64)>,
    kind: ProfileKind,
    opts: &ProfileOptions,
) -> Result<Profile, ProfileError> {
    require_kind(opts, kind)?;
    require_interpolation(opts)?;
    let settings = simpack::Settings {
        min_distance: 1e-6,
        ..Default::default()
    };
    process(points, kind, opts, &settings)
}

fn require_kind(opts: &ProfileOptions, kind: ProfileKind) -> Result<(), ProfileError> {
    if opts.kind.is_some_and(|k| k != kind) {
        return Err(ProfileError::Input(301));
    }
    Ok(())
}

fn require_interpolation(opts: &ProfileOptions) -> Result<(), ProfileError> {
    if opts.smoothing_method != 0 || opts.smooth > 0.0 {
        return Err(ProfileError::NotSupported);
    }
    Ok(())
}

fn parse_records(
    text: &[u8],
    kind: ProfileKind,
    opts: &ProfileOptions,
) -> Result<Profile, ProfileError> {
    require_interpolation(opts)?;
    let (points, settings) = simpack::parse(text, kind)?;
    process(points, kind, opts, &settings)
}

fn process(
    points: Vec<Point>,
    kind: ProfileKind,
    opts: &ProfileOptions,
    settings: &simpack::Settings,
) -> Result<Profile, ProfileError> {
    let points = grid::prepare(points, kind, opts, settings)?;
    let sections = grid::sections(&points, opts);
    let s = arc::arc_length(&points, &sections)?;
    let length = s[s.len() - 1] - s[0];
    if length < 5.0 {
        return Err(ProfileError::Input(241));
    }
    if length > 500.0 {
        return Err(ProfileError::Input(242));
    }
    let (y, z) = points.into_iter().unzip::<_, _, Vec<_>, Vec<_>>();
    let spline = Spline2::interpolate(&s, &y, &z, &sections)?;
    Ok(Profile {
        kind,
        y,
        z,
        s,
        sections,
        spline,
        max_omit: opts.max_omit,
    })
}

type Point = (f64, f64);
