use super::{simpack::Settings, Point, ProfileError, ProfileKind, ProfileOptions};
use std::f64::consts::{PI, TAU};

fn distance2(a: Point, b: Point) -> f64 {
    (a.0 - b.0).powi(2) + (a.1 - b.1).powi(2)
}
fn heading(a: Point, b: Point) -> f64 {
    (b.1 - a.1).atan2(b.0 - a.0)
}
fn turn(delta: f64) -> f64 {
    if delta < -PI {
        delta + TAU
    } else if delta > PI {
        delta - TAU
    } else {
        delta
    }
}

// m_profile.f90:2296-2407。转角只由原始段计算。末两点按原算法始终追加。
fn filter_zigzags(points: Vec<Point>, threshold: f64) -> Vec<Point> {
    let n = points.len();
    if n <= 3 {
        return points;
    }
    let angle: Vec<_> = points.windows(2).map(|p| heading(p[0], p[1])).collect();
    let mut kept = Vec::with_capacity(n);
    kept.push(points[0]);
    let mut i = 1;
    while i < n - 2 {
        let (y, z) = points[i];
        if turn(angle[i] - angle[i - 1]).abs() > threshold
            && turn(angle[i + 1] - angle[i]).abs() > threshold
        {
            let (y1, z1) = points[i + 1];
            kept.push(((y + y1) / 2.0, (z + z1) / 2.0));
            i += 2;
        } else {
            kept.push(points[i]);
            i += 1;
        }
    }
    kept.extend_from_slice(&points[n - 2..]);
    kept
}

fn needs_reversal(p: &[Point], kind: ProfileKind) -> bool {
    let mut i = 0;
    for j in 1..p.len() {
        let better = match kind {
            ProfileKind::Rail => p[j].1 < p[i].1,
            ProfileKind::Wheel => p[j].1 > p[i].1,
        };
        if better {
            i = j;
        }
    }
    if kind == ProfileKind::Rail {
        i = i.min(p.len() - 2);
        return p[i + 1].0 < p[i].0;
    }
    if i == 0 {
        return p[1].0 >= p[0].0;
    }
    if i == p.len() - 1 {
        return p[i].0 >= p[i - 1].0;
    }
    let dy = p[i].0 - p[i - 1].0;
    if dy * (p[i + 1].0 - p[i].0) > 0.0 {
        return dy >= 0.0;
    }
    let delta = heading(p[i], p[i + 1]) - heading(p[i - 1], p[i]);
    // check_inversion 将恰好 −π 归入 +π。
    (if delta <= -PI {
        delta + TAU
    } else {
        turn(delta)
    }) < 0.0
}

fn intersects(a: Point, b: Point, c: Point, d: Point) -> bool {
    const TINY: f64 = 1e-9;
    let separated =
        |a: f64, b: f64, c: f64, d: f64| a.max(b) + TINY < c.min(d) || c.max(d) + TINY < a.min(b);
    if separated(a.0, b.0, c.0, d.0) || separated(a.1, b.1, c.1, d.1) {
        return false;
    }
    let mut len = distance2(b, a).sqrt();
    if len < 1e-20 {
        len = 1.0;
    }
    let (ty, tz) = ((b.0 - a.0) / len, (b.1 - a.1) / len);
    let project = |(y, z): Point| {
        (
            ty * (y - a.0) + tz * (z - a.1),
            -tz * (y - a.0) + ty * (z - a.1),
        )
    };
    let (tc, nc) = project(c);
    let (td, nd) = project(d);
    if nc.max(nd) < -TINY || nc.min(nd) > TINY {
        return false;
    }
    if nc.abs().max(nd.abs()) < TINY {
        return true;
    }
    let ti = tc - nc * (td - tc) / (nd - nc);
    !(ti < -TINY || ti > len + TINY)
}

pub(super) fn prepare(
    mut points: Vec<Point>,
    kind: ProfileKind,
    opts: &ProfileOptions,
    file: &Settings,
) -> Result<Vec<Point>, ProfileError> {
    let min2 = file.min_distance.powi(2);
    let mut previous = None;
    points.retain(|&p| {
        if previous.is_some_and(|q| distance2(q, p) < min2) {
            return false;
        }
        previous = Some(p);
        true
    });
    points = filter_zigzags(points, opts.zigzag_threshold.max(PI / 4.0));
    for (y, z) in &mut points {
        *y += file.shift.0;
        *z += file.shift.1;
    }
    if (file.rotation / file.angle_units).abs() > 1e-6 {
        return Err(ProfileError::Input(182));
    }
    let (ymin, ymax) = file.y_bounds;
    if ymin < ymax {
        points.retain(|p| p.0 >= ymin && p.0 <= ymax);
    }
    if points.is_empty() {
        return Err(ProfileError::Input(241));
    }
    let scale = if opts.scale <= f64::from(5e-4_f32) {
        1.0
    } else {
        opts.scale
    };
    let factor = scale * 1000.0;
    let reciprocal = 1.0 / file.length_units;
    let (zmin, zmax) = file.z_bounds;
    let flip_y = i64::from(opts.mirror_y) + i64::from(file.mirror_y) == 1;
    let flip_z = i64::from(opts.mirror_z) + i64::from(file.mirror_z) == 1;
    for (y, z) in &mut points {
        if zmin < zmax {
            *z = z.clamp(zmin, zmax);
        }
        if flip_y {
            *y = -*y;
        }
        if flip_z {
            *z = -*z;
        }
        // ifx 生产库把单位除数提前取倒数（L-038）。
        *y = (factor * *y) * reciprocal;
        *z = (factor * *z) * reciprocal;
        if !y.is_finite() || !z.is_finite() {
            return Err(ProfileError::InvalidGeometry);
        }
    }
    if points.len() == 1 {
        return Err(ProfileError::Input(if kind == ProfileKind::Wheel {
            211
        } else {
            212
        }));
    }
    if file.inversion == 1 || (file.inversion <= -99 && needs_reversal(&points, kind)) {
        points.reverse();
    }
    let (first, last) = (points[0].0, points[points.len() - 1].0);
    match kind {
        ProfileKind::Rail if first >= last => return Err(ProfileError::Input(212)),
        ProfileKind::Wheel if first <= last => return Err(ProfileError::Input(211)),
        _ => {}
    }
    for (i, p) in points.windows(2).enumerate() {
        if points[i + 2..]
            .windows(2)
            .any(|q| intersects(p[0], p[1], q[0], q[1]))
        {
            return Err(ProfileError::Input(323));
        }
    }
    if needs_reversal(&points, kind) {
        return Err(ProfileError::Input(if kind == ProfileKind::Wheel {
            221
        } else {
            222
        }));
    }
    Ok(points)
}

// m_profile.f90:2986-3174。遇到首个超出半径的点停止向该侧检查。
pub(super) fn sections(points: &[Point], opts: &ProfileOptions) -> Vec<usize> {
    section_indices(points, opts, 1., None)
}

pub(crate) fn section_indices(
    points: &[Point],
    opts: &ProfileOptions,
    scale: f64,
    spacing: Option<(&[f64], f64)>,
) -> Vec<usize> {
    let n = points.len();
    let mut delta = vec![0.0; n];
    for (i, p) in points.windows(3).enumerate() {
        let direction = |a: Point, b: Point| ((b.1 - a.1) * scale).atan2(b.0 - a.0);
        delta[i + 1] = turn(direction(p[1], p[2]) - direction(p[0], p[1]));
    }
    let mut sections = vec![0];
    for i in 1..n - 1 {
        let wide =
            spacing.is_some_and(|(s, limit)| s[i] - s[i - 1] > limit || s[i + 1] - s[i] > limit);
        if (!wide && delta[i].abs() <= opts.kink_high) || sections.len() >= 97 {
            continue;
        }
        let nearby = |j: &usize| distance2(points[i], points[*j]).sqrt() < opts.kink_width;
        let high = |j| f64::abs(delta[j]) > opts.kink_low;
        if !wide
            && ((1..i).rev().take_while(nearby).any(high)
                || (i + 1..n - 1).take_while(nearby).any(high))
        {
            continue;
        }
        if sections.last().is_some_and(|&last| i - last == 2) {
            sections.push(i - 1);
        }
        sections.push(i);
    }
    sections.push(n - 1);
    sections
}
