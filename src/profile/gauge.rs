use super::{Profile, ProfileError, ProfileKind};

/// 右侧钢轨在超高坐标系中的轨距点和最低 z（m_wr_profiles.f90:226-398）。
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct GaugePoint {
    /// 在量规高度与钢轨相交处的 y（mm）。
    pub y_gauge0: f64,
    /// 量规范围内最内侧点的 y（mm）。
    pub y_gauge1: f64,
    /// 该最内侧点的 z（mm）。
    pub z_gauge1: f64,
    /// 钢轨样条的最小 z（mm）。
    pub z_min: f64,
}

/// 将钢轨绕原点转过 −cant 弧度，求正量规高度 gauge_height（mm）对应的轨距点
/// （m_wr_profiles.f90:226-398）。保留原始型面的坐标系。
pub fn gauge_point(
    rail: &Profile,
    gauge_height: f64,
    cant: f64,
) -> Result<GaugePoint, ProfileError> {
    let n = rail.s.len();
    if n < 2
        || rail.y.len() != n
        || rail.z.len() != n
        || rail.spline.s().len() != n
        || rail.kind != ProfileKind::Rail
        || !(gauge_height > 0.0 && gauge_height.is_finite() && cant.is_finite())
    {
        return Err(ProfileError::InvalidGeometry);
    }
    if rail.y[0] >= rail.y[n - 1] {
        return Err(ProfileError::Input(212));
    }
    let mut spline = rail.spline.clone();
    spline.rotate(-cant, 0.0, 0.0);
    let (sn, cs) = (-cant).sin_cos();
    let node = |i: usize| {
        (
            cs * rail.y[i] - sn * rail.z[i],
            sn * rail.y[i] + cs * rail.z[i],
        )
    };
    let s_min = spline.s_at_min_z();
    let z_min = spline.eval(s_min, None).z;
    let target = z_min + gauge_height;
    let mut first = None;
    let mut last = 0;
    let mut inner = 0;
    let mut min_y = 1e9;
    while rail.s[last] < s_min && last + 1 < n {
        let (y, z) = node(last);
        if z - z_min <= gauge_height {
            first.get_or_insert(last);
            if y < min_y {
                min_y = y;
                inner = last;
            }
        }
        last += 1;
    }
    if inner == 0 {
        let (y, z) = node(0);
        return Ok(GaugePoint {
            y_gauge0: y,
            y_gauge1: y,
            z_gauge1: z,
            z_min,
        });
    }
    let flank = spline.trim(0, last)?;
    let y_gauge0 = flank.eval(flank.s_at_z(target)?, Some(999.0)).y;
    let first = first.ok_or(ProfileError::InvalidGeometry)?;
    let (y_gauge1, z_gauge1) = if first == inner {
        (y_gauge0, target)
    } else {
        let region = spline.trim_by_s(rail.s[first], rail.s[last])?;
        let p = spline.eval(region.s_at_min_y(), None);
        (p.y, p.z)
    };
    Ok(GaugePoint {
        y_gauge0,
        y_gauge1,
        z_gauge1,
        z_min,
    })
}
