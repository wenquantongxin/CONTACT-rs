use super::{Spline2, SplineError};

impl Spline2 {
    /// 分段构造自然三次插值样条。分段下标从零开始，含首末节点；
    /// 共用节点的右侧系数覆盖左侧端点系数（m_spline_make.f90:632-783、976-1153）。
    pub fn interpolate(
        s: &[f64],
        y: &[f64],
        z: &[f64],
        sections: &[usize],
    ) -> Result<Self, SplineError> {
        let [ay, az] = fit(s, [y, z], sections)?;
        Ok(Self {
            s: s.to_vec(),
            ay,
            az,
            top: None,
        })
    }

    // 轨迹的三个坐标共享节点、折点与三对角分解（m_grids.f90:918-920）。
    pub(crate) fn interpolate_xyz(
        s: &[f64],
        x: &[f64],
        y: &[f64],
        z: &[f64],
        sections: &[usize],
    ) -> Result<(Self, Vec<[f64; 4]>), SplineError> {
        let [ax, ay, az] = fit(s, [x, y, z], sections)?;
        Ok((
            Self {
                s: s.to_vec(),
                ay,
                az,
                top: None,
            },
            ax,
        ))
    }

    pub(crate) fn eval_x(&self, ax: &[[f64; 4]], s: f64, exterior: f64) -> f64 {
        let j = super::locate(self.s.len(), |i| self.s[i], s);
        if j == 0 || j == self.s.len() {
            exterior
        } else {
            super::value(ax[j - 1], s - self.s[j - 1])
        }
    }
}
fn fit<const N: usize>(
    s: &[f64],
    fields: [&[f64]; N],
    sections: &[usize],
) -> Result<[Vec<[f64; 4]>; N], SplineError> {
    let n = s.len();
    if n < 2
        || fields.iter().any(|f| f.len() != n)
        || sections.first() != Some(&0)
        || sections.last() != Some(&(n - 1))
        || sections.windows(2).any(|p| p[0] >= p[1])
    {
        return Err(SplineError::InvalidGrid);
    }
    if s.iter()
        .chain(fields.iter().flat_map(|f| f.iter()))
        .any(|v| !v.is_finite())
        || s.windows(2).any(|p| p[0] >= p[1])
    {
        return Err(SplineError::InvalidCoordinate);
    }
    let mut coefficients = std::array::from_fn(|_| vec![[0.; 4]; n]);
    for pair in sections.windows(2) {
        let span = pair[0]..=pair[1];
        let h: Vec<_> = s[span.clone()].windows(2).map(|p| p[1] - p[0]).collect();
        // 生产库复用当前 h 的倒数。Q 矩阵中前一段的 3/h 仍直接作除法。
        // 自变量间隔很小时，这两种舍入对节点斜率影响可测。
        let mut q: Vec<_> = h.iter().map(|&hi| (1.0 / hi) * 3.0).collect();
        q[0] = 3.0 / h[0];
        let middle: Vec<_> = h
            .windows(2)
            .map(|w| (-3.0 * (1.0 / w[1])) - 3.0 / w[0])
            .collect();
        let m = h.len() - 1;
        let mut d = Vec::with_capacity(m);
        let mut l = Vec::with_capacity(m);
        for j in 0..m {
            let mut diag = 2.0 * (h[j] + h[j + 1]);
            if j > 0 {
                diag -= d[j - 1] * (l[j - 1] * l[j - 1]);
            }
            d.push(diag);
            l.push(h[j + 1] / diag);
        }
        for (f, a) in fields.iter().zip(&mut coefficients) {
            let f = &f[span.clone()];
            let a = &mut a[span.clone()];
            let mut rhs = Vec::with_capacity(m);
            for j in 0..m {
                let mut v = (q[j] * f[j] + q[j + 1] * f[j + 2]) + middle[j] * f[j + 1];
                if j > 0 {
                    v -= l[j - 1] * rhs[j - 1];
                }
                rhs.push(v);
            }
            for (v, diag) in rhs.iter_mut().zip(&d) {
                *v /= diag;
            }
            a[0][2] = 0.0;
            a[m + 1] = [f[m + 1], 0.0, 0.0, 0.0];
            for j in (0..m).rev() {
                a[j + 1][2] = if j + 1 == m {
                    rhs[j]
                } else {
                    rhs[j] - l[j] * a[j + 2][2]
                };
            }
            for (i, &hi) in h.iter().enumerate() {
                let c = a[i][2];
                let cubic = (a[i + 1][2] - c) / (3.0 * hi);
                a[i] = [
                    f[i],
                    (f[i + 1] - f[i]) / hi - (cubic * (hi * hi) + c * hi),
                    c,
                    cubic,
                ];
            }
            let hi = h[m];
            a[m + 1][1] = (3.0 * a[m][3] * hi + 2.0 * a[m][2]) * hi + a[m][1];
        }
    }
    Ok(coefficients)
}
