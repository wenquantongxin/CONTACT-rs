use super::{locate, slope, value, Spline2, SplineError};

const TINY: f64 = 1e-10;
const TOL_F: f64 = 1e-8;

impl Spline2 {
    /// 在所选单调支上由横向坐标反求参数。越界返回端点参数外 1e-9
    /// （m_spline_def.f90:1165-1378）。多支型面可先截取。与库的常规路径相同，若 Newton 达到
    /// 上限仍使用最后一次近似。需要判定收敛时可在同一段调用 [solve_cubic_newton]。
    pub fn s_at_y(&self, y: f64) -> Result<f64, SplineError> {
        let (lo, hi) = self
            .top
            .as_ref()
            .map_or((0, self.s.len() - 1), |view| view.section(y));
        Self::invert(&self.s[lo..=hi], &self.ay[lo..=hi], y)
    }

    /// 在所选单调支上由垂向坐标反求参数，与 [Self::s_at_y] 使用同一收敛约定
    /// （m_spline_def.f90:1165-1378）。
    pub fn s_at_z(&self, z: f64) -> Result<f64, SplineError> {
        Self::invert(&self.s, &self.az, z)
    }

    fn invert(s: &[f64], a: &[[f64; 4]], target: f64) -> Result<f64, SplineError> {
        if !target.is_finite() {
            return Err(SplineError::InvalidCoordinate);
        }
        let n = s.len();
        let seg = locate(n, |i| a[i][0], target);
        if seg == 0 {
            return Ok(s[0] - 1e-9);
        }
        if seg == n {
            return Ok(s[n - 1] + 1e-9);
        }
        let i = seg - 1;
        let root = solve_cubic_newton(a[i], a[i + 1][0], s[i + 1] - s[i], target)?;
        // 生产路径保留 sl，包括区间外的根和达到迭代上限时的近似值。
        Ok(s[i] + root.offset())
    }

    /// 先定位最低节点，再在斜率指向的相邻段求 z 极小值的参数
    /// （m_spline_get.f90:206-307、m_spline_def.f90:1382-1549）。
    pub fn s_at_min_z(&self) -> f64 {
        self.minimum(&self.az)
    }

    /// 求横向坐标最小处的参数，供轨距点搜索使用（m_spline_get.f90:206-307）。
    pub fn s_at_min_y(&self) -> f64 {
        self.minimum(&self.ay)
    }

    fn minimum(&self, a: &[[f64; 4]]) -> f64 {
        let mut imin = 0;
        for i in 1..a.len() {
            if a[i][0] < a[imin][0] {
                imin = i;
            }
        }
        let i = if a[imin][1] < 0.0 {
            imin
        } else if imin > 0 {
            imin - 1
        } else {
            return self.s[0];
        };
        if i + 1 == a.len() {
            return self.s[i];
        }
        let [_, b, c, d] = a[i];
        let h = self.s[i + 1] - self.s[i];
        let disc = 4.0 * (c * c) - 12.0 * d * b;
        if d.abs() < TINY && c.abs() < TINY {
            return self.s[i + 1];
        }
        if disc <= 0.0 {
            return if b * a[i + 1][1] > 0.0 {
                self.s[imin]
            } else {
                self.s[i + 1]
            };
        }
        let (x1, x2) = if d.abs() < TINY {
            (-0.5 * b / c, 1e10)
        } else {
            (
                (-2.0 * c - disc.sqrt()) / (6.0 * d),
                (-2.0 * c + disc.sqrt()) / (6.0 * d),
            )
        };
        let inside = |x: f64| x >= -TINY && x <= h + TINY;
        let t = match (inside(x1), inside(x2)) {
            (true, true) => {
                let f = |x: f64| a[i][0] + b * x + c * (x * x) + d * x.powi(3);
                if f(x1) <= f(x2) {
                    x1
                } else {
                    x2
                }
            }
            (true, false) => x1,
            (false, true) => x2,
            (false, false) => {
                let end_slope = b + 2.0 * c * h + 3.0 * d * (h * h);
                return if end_slope * a[i + 1][1] < 0.0 {
                    self.s[i + 1]
                } else {
                    1e10
                };
            }
        };
        self.s[i] + t
    }
}

/// 三次多项式反求的局部坐标与收敛状态（m_spline_def.f90:1149-1159）。
#[derive(Clone, Copy, Debug, PartialEq)]
pub enum CubicRoot {
    /// 根在最终判定区间内（ierror = 0）。
    InBracket(f64),
    /// 残差达标，根落在判定区间外（ierror = −1）。
    OutsideBracket(f64),
    /// 迭代 50 步仍未达到残差要求，保留最后一次近似（ierror = 50）。
    IterationLimit(f64),
}
impl CubicRoot {
    /// 相对本段起点的参数偏移 sl（m_spline_def.f90:1358）。
    pub fn offset(self) -> f64 {
        match self {
            Self::InBracket(t) | Self::OutsideBracket(t) | Self::IterationLimit(t) => t,
        }
    }
}

/// 在宽度为 width 的段上解 f(t) = target。a 按常数至三次项排列，
/// end 是右端保存的节点值（m_spline_def.f90:936-1161）。
pub fn solve_cubic_newton(
    a: [f64; 4],
    end: f64,
    width: f64,
    target: f64,
) -> Result<CubicRoot, SplineError> {
    if !a.iter().all(|v| v.is_finite())
        || !end.is_finite()
        || !target.is_finite()
        || !(width > 0.0 && width.is_finite())
    {
        return Err(SplineError::InvalidCoordinate);
    }
    let [start, b, c, d] = a;
    let disc = (2.0 * c).powi(2) - 4.0 * (3.0 * d) * b;
    let (mut lo, mut hi) = (0.0, width);
    let mut bend = 1e10;
    let f0 = start - target;
    // 生产路径先减去目标值，再用该常数项做 Horner，近根时避免额外相消。
    let f = |x: f64| value([f0, b, c, d], x);
    let f4 = end - target;
    let inside = |x: f64| (width - x) * x > 0.0;
    let (mut t, mut residual) = (0.0, f0);
    if disc > 0.0 && (d.abs() >= TINY || c.abs() >= TINY) {
        if d.abs() < TINY {
            let x = -0.5 * b / c;
            if inside(x) {
                if f0 * f(x) > 0.0 {
                    (t, residual) = (width, f4);
                    lo = x;
                } else {
                    hi = x;
                }
            }
        } else {
            let denom = 2.0 * (3.0 * d);
            let mut x1 = (-2.0 * c - disc.sqrt()) / denom;
            let mut x3 = (-2.0 * c + disc.sqrt()) / denom;
            bend = -2.0 * c / denom;
            if x1 > x3 {
                std::mem::swap(&mut x1, &mut x3);
            }
            let (f1, f3) = (f(x1), f(x3));
            if f1 * f3 > 0.0 && d * f1 > 0.0 {
                if x1 <= lo {
                    t = x1 + (x1 - lo) + (x1 - bend);
                    residual = f(t);
                }
            } else if f1 * f3 > 0.0 {
                if x3 >= hi {
                    t = x3 + (x3 - hi) + (x3 - bend);
                    residual = f(t);
                } else {
                    (t, residual) = (hi, f4);
                }
            } else if inside(x1) && inside(x3) {
                t = (x1 + x3) / 2.0;
                residual = f(t);
            } else if (inside(x1) && f0 * f1 > 0.0) || (inside(x3) && f0 * f3 > 0.0) {
                (t, residual) = (hi, f4);
            }
        }
    }
    let mut derivative = slope(a, t);
    for iter in 1..=50 {
        if residual.abs() < TOL_F {
            break;
        }
        let step = if derivative.abs() > TINY {
            -residual / derivative
        } else {
            (lo + hi) / 2.0 - t
        };
        let cap = (hi - lo) * 2.0_f64.powi(iter);
        let next = t + step.clamp(-cap, cap);
        t = if iter == 1 && disc > 0.0 {
            if t < bend {
                next.min(bend)
            } else {
                next.max(bend)
            }
        } else {
            next
        };
        residual = f(t);
        derivative = slope(a, t);
    }
    let tol_s = TOL_F / derivative.abs().max(1e-3);
    if !residual.is_finite() || residual.abs() >= TOL_F {
        Ok(CubicRoot::IterationLimit(t))
    } else if t < lo - tol_s || t > hi + tol_s {
        Ok(CubicRoot::OutsideBracket(t))
    } else {
        Ok(CubicRoot::InBracket(t))
    }
}
