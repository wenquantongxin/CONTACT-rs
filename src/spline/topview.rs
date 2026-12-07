use super::{locate, Spline2, SplineError};

// 各可见区间的 y 边界与对应的单值段节点下标（m_spline_make.f90:241-431）。
#[derive(Clone, Debug)]
pub(super) struct TopView {
    y: Vec<f64>,
    spans: Vec<(usize, usize)>,
}
impl TopView {
    pub(super) fn section(&self, y: f64) -> (usize, usize) {
        let j = locate(self.y.len(), |i| self.y[i], y).clamp(1, self.spans.len());
        self.spans[j - 1]
    }
}

// locate_one_extremum 的未知类型分支，仅检查相邻节点斜率异号的段。
fn extremum([_, b, c, d]: [f64; 4], next: f64, h: f64) -> Option<f64> {
    let disc = 4. * (c * c) - 12. * d * b;
    if (d.abs() < 1e-10 && c.abs() < 1e-10) || disc <= 0. {
        return Some(h);
    }
    let roots = if d.abs() < 1e-10 {
        [-0.5 * b / c, 1e10]
    } else {
        [
            (-2. * c - disc.sqrt()) / (6. * d),
            (-2. * c + disc.sqrt()) / (6. * d),
        ]
    };
    let inside = |x: f64| (-1e-10..=h + 1e-10).contains(&x);
    match (inside(roots[0]), inside(roots[1])) {
        (true, false) => Some(roots[0]),
        (false, true) => Some(roots[1]),
        (false, false) if (b + 2. * c * h + 3. * d * h.powi(2)) * next < 0. => Some(h),
        _ => None,
    }
}
impl Spline2 {
    // 在私有型面副本上插入 y 极值断点，保留各段原有的三次多项式。
    pub(crate) fn with_topview(mut self, min_z: bool) -> Result<Self, SplineError> {
        self.top = None;
        let last_s = self.s[self.s.len() - 1];
        let mut breaks = Vec::new();
        for (i, ab) in self.ay.windows(2).enumerate() {
            if ab[0][1] * ab[1][1] <= 0. {
                let h = self.s[i + 1] - self.s[i];
                if let Some(t) = extremum(ab[0], ab[1][1], h) {
                    let s = self.s[i] + t;
                    if !(self.s[0]..=last_s).contains(&s)
                        || breaks.last().is_some_and(|&(previous, _, _)| previous >= s)
                    {
                        return Err(SplineError::InvalidRange);
                    }
                    let p = self.eval(s, None);
                    let coeff = |v, d1, d2, cubic| [v, d1, d2 / 2., (6. * cubic) / 6.];
                    breaks.push((
                        s,
                        coeff(p.y, p.dy, p.d2y, self.ay[i][3]),
                        coeff(p.z, p.dz, p.d2z, self.az[i][3]),
                    ));
                }
            }
        }
        let mut ends = vec![0];
        for (s, ay, az) in breaks {
            let j = self.s.partition_point(|&k| k <= s);
            let i = if j > 0 && (self.s[j - 1] - s).abs() <= 1e-10 {
                j - 1
            } else if j < self.s.len() && (self.s[j] - s).abs() <= 1e-10 {
                j
            } else {
                if j == 0 || j == self.s.len() {
                    return Err(SplineError::InvalidRange);
                }
                self.ay.insert(j, ay);
                self.az.insert(j, az);
                self.s.insert(j, s);
                j
            };
            if i > *ends.last().unwrap() {
                ends.push(i);
            }
        }
        let last = self.s.len() - 1;
        if ends.last() != Some(&last) {
            ends.push(last);
        }
        let mut limits = Vec::new();
        let mut visible = Vec::new();
        for pair in ends.windows(2) {
            let (a, b) = (pair[0], pair[1]);
            let (y0, y1) = (self.ay[a][0], self.ay[b][0]);
            limits.push([y0.min(y1), y0.max(y1)]);
            let sign = if min_z { 1. } else { -1. };
            visible.push(
                (a == 0 || sign * self.az[a][1] < 0.) && (b == last || sign * self.az[b][1] > 0.),
            );
        }
        for (i, &v) in visible.iter().enumerate() {
            if !v {
                continue;
            }
            for j in (0..i).rev() {
                if visible[j] {
                    break;
                }
                for k in 0..2 {
                    limits[j][k] = if min_z {
                        limits[j][k].min(limits[j + 1][0])
                    } else {
                        limits[j][k].max(limits[j + 1][1])
                    };
                }
            }
            for j in i + 1..visible.len() {
                if visible[j] {
                    break;
                }
                for k in 0..2 {
                    limits[j][k] = if min_z {
                        limits[j][k].max(limits[j - 1][1])
                    } else {
                        limits[j][k].min(limits[j - 1][0])
                    };
                }
            }
        }
        let mut y = vec![0.];
        let mut spans = Vec::new();
        for (i, [lo, hi]) in limits.into_iter().enumerate() {
            if hi > lo {
                *y.last_mut().unwrap() = if min_z { lo } else { hi };
                y.push(if min_z { hi } else { lo });
                spans.push((ends[i], ends[i + 1]));
            }
        }
        if !spans.is_empty() {
            self.top = Some(TopView { y, spans });
        }
        Ok(self)
    }
}

#[cfg(test)]
mod tests {
    use super::Spline2;

    #[test]
    fn the_visible_branch_changes_at_the_edge_of_an_overhang() {
        let s = [0., 1., 2., 3.];
        for (rail, y, z) in [
            (true, [0., 2., 1., 3.], s),
            (false, [3., 1., 2., 0.], s.map(|v| -v)),
        ] {
            let view = Spline2::interpolate(&s, &y, &z, &[0, 1, 2, 3])
                .unwrap()
                .with_topview(rail)
                .unwrap();
            assert_eq!(view.s_at_y(1.5).unwrap(), 0.75);
            assert_eq!(view.s_at_y(if rail { 2.5 } else { 0.5 }).unwrap(), 2.75);
        }
    }

    #[test]
    fn inserting_extrema_preserves_the_cubic_on_both_sides_of_each_new_knot() {
        let s = [0., 1., 2., 3.];
        let original = Spline2::interpolate(&s, &[0., 3., 1., 3.], &s, &[0, 3]).unwrap();
        let view = original.clone().with_topview(true).unwrap();
        assert_eq!(original.s(), &s);
        assert_eq!(view.s().len(), 6);
        for i in 0..=60 {
            let t = i as f64 / 20.;
            let p = original.eval(t, None);
            let q = view.eval(t, None);
            for d in [p.y - q.y, p.z - q.z, p.dy - q.dy, p.d2y - q.d2y] {
                assert!(d.abs() < 5e-14, "s={t}, 差={d}");
            }
        }
    }
}
