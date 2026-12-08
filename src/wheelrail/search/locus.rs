use super::{GeometryError, Marker, Placement, SearchParams, Vec3};
use crate::wheelrail::grid::buffer;
use crate::{
    profile::{section_indices, Profile, ProfileOptions},
    spline::Spline2,
};

#[derive(Clone, Copy, Debug)]
pub(super) struct Row {
    pub x: f64,
    pub y: f64,
    pub z: f64,
    pub gap: f64,
    pub alpha: f64,
}

pub(super) struct Locus {
    pub rail: Spline2,
    pub rows: Vec<Row>,
    pub overlap: bool,
    pub gap_min: f64,
}

// 从轮廓中点向两侧检查投影的单调性，包括节点的投影导数（:5663-5790）。
fn wheel_range(
    wheel: &Profile,
    wheel_in_track: Marker,
) -> Result<std::ops::RangeInclusive<usize>, GeometryError> {
    let (ay, az) = wheel.spline.coefficients();
    let last = wheel.s.len() - 1;
    let rot = wheel_in_track.rotation.columns;
    let project = |y: f64, z: f64| rot[1].y * y + rot[2].y * z;
    let mut points = Vec::with_capacity(wheel.s.len());
    for (i, (&y, &z)) in wheel.y.iter().zip(&wheel.z).enumerate() {
        // cartgrid_2glob 先旋转每个多项式的系数，spline_eval 在最后一个节点取左段导数。
        let slope = if i < last {
            project(ay[i][1], az[i][1])
        } else {
            let j = i - 1;
            let h = wheel.s[i] - wheel.s[j];
            ((3. * h) * project(ay[j][3], az[j][3]) + 2. * project(ay[j][2], az[j][2])) * h
                + project(ay[j][1], az[j][1])
        };
        points.push((project(y, z) + wheel_in_track.origin.y, slope));
    }
    let (lo, hi) = range(points.iter().map(|p| p.0));
    let mid = (lo + hi) * 0.5;
    let mut center = 0;
    for i in 1..points.len() {
        if (points[i].0 - mid).abs() < (points[center].0 - mid).abs() {
            center = i;
        }
    }
    let (mut first, mut last) = (center, center);
    while first > 0 && points[first - 1].0 > points[first].0 && points[first - 1].1 < 0. {
        first -= 1;
    }
    while last + 1 < points.len() && points[last + 1].0 < points[last].0 && points[last + 1].1 < 0.
    {
        last += 1;
    }
    let dropped = points.len() - (last - first + 1);
    if first == last || dropped as f64 > (wheel.max_omit * points.len() as f64).round() {
        return Err(GeometryError::WheelFoldback);
    }
    Ok(first..=last)
}
fn range(values: impl Iterator<Item = f64>) -> (f64, f64) {
    values.fold((f64::INFINITY, f64::NEG_INFINITY), |(lo, hi), v| {
        (lo.min(v), hi.max(v))
    })
}

pub(super) fn sample(
    placement: &Placement,
    rail: &Profile,
    wheel: &Profile,
    radius: f64,
    p: &SearchParams,
    check_vertical: bool,
) -> Result<Locus, GeometryError> {
    let rm = placement.rail_in_track;
    let mut track_rail = rail.spline.clone();
    let axis = rm.rotation.columns[1];
    track_rail.rotate_components((axis.z, axis.y), 0., 0.);
    track_rail.translate(rm.origin.y, rm.origin.z);
    let track_rail = track_rail.with_topview(true)?;
    // 搜索网格的范围取钢轨原节点，俯视图插入的断点只参与插值。
    let (y0, y1) = range(
        rail.y
            .iter()
            .zip(&rail.z)
            .map(|(&y, &z)| (axis.y * y + rm.rotation.columns[2].y * z) + rm.origin.y),
    );
    let wm = placement.wheel_in_track();
    let span = wheel_range(wheel, wm)?;
    let trim = wheel.spline.trim(*span.start(), *span.end())?;
    let s = &wheel.s[span.clone()];
    let mut x = Vec::with_capacity(s.len());
    let mut y = Vec::with_capacity(s.len());
    let mut z = Vec::with_capacity(s.len());
    for (i, &si) in span.zip(s) {
        let f = trim.eval(si, None);
        let ry = radius + wheel.z[i];
        let r = wm.rotation.columns;
        let xl = ((ry * (f.dz / f.dy.min(-1e-6)) * r[1].x - radius * r[2].x) / r[0].x)
            .clamp(-0.5 * radius, 0.5 * radius);
        let sq = ry * ry - xl * xl;
        let zl = if sq > 0. { sq.sqrt() - radius } else { -999. };
        let node = wm.rotation * Vec3::new(xl, wheel.y[i], zl) + wm.origin;
        x.push(node.x);
        y.push(node.y);
        z.push(node.z);
    }
    let angle = std::f64::consts::PI / 10.;
    let opts = ProfileOptions {
        kink_high: angle,
        kink_low: angle,
        kink_width: 0.01,
        ..Default::default()
    };
    let yx = y.iter().copied().zip(x.iter().copied()).collect::<Vec<_>>();
    let sections = section_indices(&yx, &opts, 0.1, Some((s, 100.)));
    let (curve, ax) = Spline2::interpolate_xyz(s, &x, &y, &z, &sections)?;
    let dy = 0.3 * p.ds;
    let count = ((y1 - y0) / dy).ceil() + 1.;
    // Fortran 的搜索网格行数使用默认的 32 位 INTEGER。
    if !(2.0..=f64::from(i32::MAX)).contains(&count) {
        return Err(GeometryError::InvalidGrid);
    }
    let n = count as usize;
    let mut rows = buffer(n)?;
    let mut gap_min = 1e10_f64;
    for j in 0..n {
        let y = y0 + j as f64 * dy;
        let sr = track_rail.s_at_y(y)?;
        let pr = track_rail.eval(sr, None);
        let sw = curve.s_at_y(y)?;
        let zw = curve.eval(sw, Some(-888.)).z;
        let gap = if pr.z < 888. { pr.z - zw } else { 999. };
        gap_min = gap_min.min(gap);
        rows.push(Row {
            x: curve.eval_x(&ax, sw, -888.),
            y,
            z: pr.z,
            gap,
            alpha: pr.dz.atan2(pr.dy),
        });
    }
    let (wy0, wy1) = range(y.into_iter());
    let (mut wz0, wz1) = range(z.into_iter());
    let (rz0, mut rz1) = range(rows.iter().map(|r| r.z));
    if wz1 - wz0 < 0.001 {
        wz0 -= 0.05;
    }
    if rz1 - rz0 < 0.001 {
        rz1 += 0.05;
    }
    let overlap_y = wy0 <= rows[n - 1].y && y0 <= wy1;
    let below = check_vertical && wz0 > rz1;
    let overlap = overlap_y && !below;
    if !overlap {
        gap_min = if below { rz1 - wz0 } else { 1e10 };
    }
    Ok(Locus {
        rail: track_rail,
        rows,
        overlap,
        gap_min,
    })
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::{profile::ProfileKind, wheelrail::RotMat};

    #[test]
    fn foldback_keeps_the_central_monotone_section_within_the_omission_limit() {
        let s = vec![0., 1., 2., 3., 4.];
        let y = vec![2., 3., 1., 0., -1.];
        let z = vec![0.; s.len()];
        let sections = (0..s.len()).collect::<Vec<_>>();
        let mut wheel = Profile {
            kind: ProfileKind::Wheel,
            spline: Spline2::interpolate(&s, &y, &z, &sections).unwrap(),
            s,
            y,
            z,
            sections,
            max_omit: 0.,
        };
        let m = Marker::new(Vec3::default(), RotMat::IDENTITY);
        assert!(matches!(
            wheel_range(&wheel, m),
            Err(GeometryError::WheelFoldback)
        ));
        wheel.max_omit = 0.2;
        assert_eq!(wheel_range(&wheel, m).unwrap(), 1..=4);
    }
}
