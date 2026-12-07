use super::{Point, ProfileError};
use crate::spline::locate;

// m_grids_sub.f90:190-263。用邻域坐标的协方差主方向估计切向，符号与邻域弦一致。
fn average_heading(points: &[Point], i: usize) -> Point {
    let p = &points[i.saturating_sub(10)..=(i + 11).min(points.len() - 1)];
    let n = p.len() as f64;
    let (mut ysum, mut zsum) = (0.0, 0.0);
    let (mut syy, mut syz, mut szz) = (0.0, 0.0, 0.0);
    for &(y, z) in p {
        ysum += y;
        zsum += z;
        syy += y * y;
        syz += y * z;
        szz += z * z;
    }
    // ifx 将协方差的对角差重组为两组正项之差，均值共用点数的倒数。
    let inv_n = 1.0 / n;
    let (ym, zm) = (ysum * inv_n, zsum * inv_n);
    let cross = syz * inv_n - ym * zm;
    let diagonal_difference = (syy * inv_n + zm * zm) - (szz * inv_n + ym * ym);
    let alpha = 0.5 * (2.0 * cross).atan2(diagonal_difference);
    let (tz, ty) = alpha.sin_cos();
    let (dy, dz) = (p[p.len() - 1].0 - p[0].0, p[p.len() - 1].1 - p[0].1);
    let ds = (dy * dy + dz * dz).sqrt();
    if (ty * dy + tz * dz) / ds < 0.0 {
        (-ty, -tz)
    } else {
        (ty, tz)
    }
}

pub(super) fn arc_length(p: &[Point], sections: &[usize]) -> Result<Vec<f64>, ProfileError> {
    let mut segments: Vec<_> = p
        .windows(2)
        .map(|v| {
            let (dy, dz) = (v[1].0 - v[0].0, v[1].1 - v[0].1);
            (dy, dz, (dy * dy + dz * dz).sqrt())
        })
        .collect();
    let correct = sections.windows(2).any(|span| {
        segments[span[0]..span[1]].windows(2).any(|v| {
            let (dy, dz, ds) = v[0];
            let (dy1, dz1, ds1) = v[1];
            (dy * dy1 + dz * dz1) / (ds * ds1) < 0.5
        })
    });
    if correct {
        for (i, (dy, dz, ds)) in segments.iter_mut().enumerate() {
            let (ty, tz) = average_heading(p, i);
            *ds *= ((*dy * ty + *dz * tz) / *ds).max(0.1);
        }
    }
    let mut s = Vec::with_capacity(p.len());
    s.push(0.0);
    for (i, (_, _, ds)) in segments.into_iter().enumerate() {
        s.push(s[i] + ds);
    }
    let n = p.len();
    let increasing = p[n - 1].0 > p[0].0;
    let monotone = p.windows(2).all(|w| {
        if increasing {
            w[0].0 < w[1].0
        } else {
            w[0].0 > w[1].0
        }
    });
    let s0 = if monotone {
        match locate(n, |i| p[i].0, 0.0) {
            0 => s[0],
            seg if seg == n => s[n - 1],
            j => {
                let dx = p[j].0 - p[j - 1].0;
                let f = (0.0 - p[j - 1].0)
                    / if increasing {
                        dx.max(1e-9)
                    } else {
                        dx.min(-1e-9)
                    };
                // 生产库将线性插值合并为基点加增量（m_interp_sub.f90:429）。
                s[j - 1] + f * (s[j] - s[j - 1])
            }
        }
    } else {
        let mut best = f64::from(1e12_f32);
        let mut nearest = None;
        for (i, &(y, z)) in p.iter().enumerate() {
            let d = y * y + z * z;
            if d <= best {
                best = d;
                nearest = Some(i);
            }
        }
        s[nearest.ok_or(ProfileError::InvalidGeometry)?]
    };
    for v in &mut s {
        *v -= s0;
    }
    Ok(s)
}
