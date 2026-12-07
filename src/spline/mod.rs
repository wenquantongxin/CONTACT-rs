//! 以同一弧长参数表示的平面分段三次样条（m_spline_def.f90）。
mod interpolate;
mod query;
#[cfg(test)]
mod tests;
mod topview;

pub use query::{solve_cubic_newton, CubicRoot};

use std::fmt;

/// 样条构造、截取或反求失败（m_spline_make.f90:632、m_spline_def.f90:237、936）。
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum SplineError {
    /// 节点数、坐标长度或分段下标不相容。
    InvalidGrid,
    /// 节点参数未严格递增，或输入含非有限数。
    InvalidCoordinate,
    /// 截取区间为空或下标越界。
    InvalidRange,
}

impl fmt::Display for SplineError {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        write!(f, "样条运算失败（{self:?}）")
    }
}
impl std::error::Error for SplineError {}

/// 共享参数 s 的 y、z 样条。节点系数按常数至三次项排列（m_spline.f90:107-155）。
#[derive(Clone, Debug)]
pub struct Spline2 {
    s: Vec<f64>,
    ay: Vec<[f64; 4]>,
    az: Vec<[f64; 4]>,
    top: Option<topview::TopView>,
}

/// 样条的位置及其对参数的一、二阶导数（m_spline_def.f90:579-584）。
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct SplinePoint {
    /// 横向位置。
    pub y: f64,
    /// 垂向位置。
    pub z: f64,
    /// 横向一阶导数。
    pub dy: f64,
    /// 垂向一阶导数。
    pub dz: f64,
    /// 横向二阶导数。
    pub d2y: f64,
    /// 垂向二阶导数。
    pub d2z: f64,
}

// 返回 Fortran 的段号。0 和 n 分别表示首节点前和末节点后。
// 递减序列在恰等于节点时的判定也保留 locate_segment 的 .eqv. 语义。
pub(crate) fn locate(n: usize, value: impl Fn(usize) -> f64, x: f64) -> usize {
    let ascending = value(n - 1) >= value(0);
    if (x < value(0)) == ascending {
        return 0;
    }
    if (x > value(n - 1)) == ascending {
        return n;
    }
    if x == value(n - 1) {
        return n - 1;
    }
    let (mut lo, mut hi) = (0, n + 1);
    while hi - lo > 1 {
        let mid = lo + (hi - lo) / 2;
        if (x >= value(mid - 1)) == ascending {
            lo = mid;
        } else {
            hi = mid;
        }
    }
    lo
}

fn value([a, b, c, d]: [f64; 4], t: f64) -> f64 {
    ((d * t + c) * t + b) * t + a
}
fn slope([_, b, c, d]: [f64; 4], t: f64) -> f64 {
    (3.0 * d * t + 2.0 * c) * t + b
}

impl Spline2 {
    /// 升序节点参数（m_spline.f90:107-155）。
    pub fn s(&self) -> &[f64] {
        &self.s
    }

    /// y 和 z 的逐节点系数（m_spline_make.f90:757-781）。
    pub fn coefficients(&self) -> (&[[f64; 4]], &[[f64; 4]]) {
        (&self.ay, &self.az)
    }

    /// 内部节点用右段，末节点用左段。越界可指定统一返回值，缺省保留端点值和斜率
    /// （m_spline_def.f90:529-608）。
    pub fn eval(&self, s: f64, exterval: Option<f64>) -> SplinePoint {
        let n = self.s.len();
        let seg = locate(n, |i| self.s[i], s);
        let component = |coef: &[[f64; 4]]| {
            if seg == 0 || seg == n {
                let c = coef[if seg == 0 { 0 } else { n - 1 }];
                return (
                    exterval.unwrap_or(c[0]),
                    exterval.unwrap_or(c[1]),
                    exterval.unwrap_or(0.0),
                );
            }
            let c = coef[seg - 1];
            let t = s - self.s[seg - 1];
            // spline_eval_arr 的一、二阶导数先将段内参数乘以 3 和 6。
            let derivative = ((3.0 * t) * c[3] + 2.0 * c[2]) * t + c[1];
            (value(c, t), derivative, (6.0 * t) * c[3] + 2.0 * c[2])
        };
        let (y, dy, d2y) = component(&self.ay);
        let (z, dz, d2z) = component(&self.az);
        SplinePoint {
            y,
            z,
            dy,
            dz,
            d2y,
            d2z,
        }
    }

    // m_wr_locatecp.f90:4202-4211 的参考点含回代后的 y(s)。从该坐标恢复 s 时，
    // 在 C9 反求选中的段内再校正一步，消除第二次 Newton 的停止误差。节点处用该段的系数。
    pub(crate) fn s_at_evaluated_y(&self, y: f64) -> Result<f64, SplineError> {
        let s = self.s_at_y(y)?;
        let n = self.s.len();
        let j = locate(n, |i| self.ay[i][0], y);
        if j == 0 || j == n {
            return Ok(s);
        }
        let bounds = self.s[j - 1]..=self.s[j];
        let t = s - self.s[j - 1];
        let a = self.ay[j - 1];
        let dy = slope(a, t);
        if dy == 0. || !bounds.contains(&s) {
            return Ok(s);
        }
        let refined = s + (y - value(a, t)) / dy;
        Ok(if bounds.contains(&refined) {
            refined
        } else {
            s
        })
    }

    /// 逐项复制两个下标之间的节点和系数，两端均保留（m_spline_def.f90:237-299）。
    pub fn trim(&self, first: usize, last: usize) -> Result<Self, SplineError> {
        if first > last || last >= self.s.len() {
            return Err(SplineError::InvalidRange);
        }
        let range = first..=last;
        Ok(Self {
            top: None,
            s: self.s[range.clone()].to_vec(),
            ay: self.ay[range.clone()].to_vec(),
            az: self.az[range].to_vec(),
        })
    }

    /// 截取包围参数区间的节点，保留原多项式（m_interp_sub.f90:267-326）。
    pub fn trim_by_s(&self, low: f64, high: f64) -> Result<Self, SplineError> {
        if !low.is_finite() || !high.is_finite() || low > high {
            return Err(SplineError::InvalidRange);
        }
        let n = self.s.len();
        let seg = |s| locate(n, |i| self.s[i], s);
        self.trim(seg(low).saturating_sub(1), seg(high).min(n - 1))
    }

    /// 平移样条坐标，只修改常数项（m_spline_def.f90:1589-1621）。
    pub fn translate(&mut self, dy: f64, dz: f64) {
        self.top = None;
        for (y, z) in self.ay.iter_mut().zip(&mut self.az) {
            y[0] += dy;
            z[0] += dz;
        }
    }

    /// 绕 (yc, zc) 旋转 roll 弧度，同时变换各阶系数（m_spline_def.f90:1715-1770）。
    pub fn rotate(&mut self, roll: f64, yc: f64, zc: f64) {
        self.rotate_components(roll.sin_cos(), yc, zc);
    }

    // 已知标记的旋转分量时直接使用，避免再经角度提取和三角函数。
    pub(crate) fn rotate_components(&mut self, (sn, cs): (f64, f64), yc: f64, zc: f64) {
        self.top = None;
        for (y, z) in self.ay.iter_mut().zip(&mut self.az) {
            let (yr, zr) = (y[0] - yc, z[0] - zc);
            y[0] = yc + cs * yr - sn * zr;
            z[0] = zc + sn * yr + cs * zr;
            for k in 1..4 {
                (y[k], z[k]) = (cs * y[k] - sn * z[k], sn * y[k] + cs * z[k]);
            }
        }
    }
}
