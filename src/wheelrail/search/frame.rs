use super::{
    regions::Region, GeometryError, Marker, PatchFrame, Planform, RotMat, SearchParams, Side, Vec3,
};
use crate::spline::Spline2;

pub(super) struct Dimensions {
    pub frame: PatchFrame,
    pub y_first: f64,
    pub sp: [f64; 2],
    pub x_track: [f64; 2],
}
// 先将边界向外取整、留保护单元，再扩半格成单元边。:4442-4504。
struct Span {
    first: f64,
    last: f64,
    step: f64,
}
impl Span {
    fn new(lo: f64, hi: f64, step: f64) -> Self {
        Self {
            first: (lo.min(hi) / step).floor() - 1.,
            last: (lo.max(hi) / step).ceil() + 1.,
            step,
        }
    }
    fn len(&self) -> f64 {
        self.last - self.first + 1.
    }
    fn edges(&self) -> [f64; 2] {
        [
            (self.first - 0.5) * self.step,
            (self.last + 0.5) * self.step,
        ]
    }
}
pub(super) fn dimensions(
    r: &Region,
    m: Marker,
    sr: f64,
    rail: &Spline2,
    p: &SearchParams,
    side: Side,
    coarsen: bool,
) -> Result<Dimensions, GeometryError> {
    let (xl, xh) = (r.bounds.lo.x - m.origin.x, r.bounds.hi.x - m.origin.x);
    let (sl, sh) = (
        rail.s_at_y(r.bounds.lo.y)? - sr,
        rail.s_at_y(r.bounds.hi.y)? - sr,
    );
    let mut x = Span::new(xl, xh, p.dx);
    let mut y = Span::new(sl, sh, p.ds);
    if !x.len().is_finite() || !y.len().is_finite() {
        return Err(GeometryError::InvalidGrid);
    }
    while coarsen && p.npot_max >= 100 && x.len() * y.len() >= p.npot_max as f64 {
        if x.len() <= 10. && y.len() <= 10. {
            return Err(GeometryError::InvalidGrid);
        }
        if x.len() > 10. {
            x = Span::new(xl, xh, 2. * x.step);
        }
        if y.len() > 10. {
            y = Span::new(sl, sh, 2. * y.step);
        }
    }
    let [x0, x1] = x.edges().map(|x| m.origin.x + x);
    let sp = y.edges();
    let nx = ((x1 - x0) / x.step).round();
    let ny = ((sp[1] - sp[0]) / y.step).round();
    if !(1.0..usize::MAX as f64).contains(&nx)
        || !(1.0..usize::MAX as f64).contains(&ny)
        || (r.gap < 0. && nx > p.npot_max as f64)
    {
        return Err(GeometryError::InvalidGrid);
    }
    let (mx, my) = (nx as usize, ny as usize);
    let size = mx.checked_mul(my).ok_or(GeometryError::InvalidGrid)?;
    if coarsen && p.npot_max >= 100 && size >= p.npot_max {
        return Err(GeometryError::InvalidGrid);
    }
    let xc1 = (x0 - m.origin.x) + x.step / 2.;
    let y_first = sp[0] + y.step / 2.;
    let yc1 = if side == Side::Left {
        -(y_first + (my - 1) as f64 * y.step)
    } else {
        y_first
    };
    let frame = PatchFrame {
        x: m.origin.x,
        y: side.sign() * m.origin.y,
        z: m.origin.z,
        delta: side.sign() * m.rotation.roll(),
        mx,
        my,
        xc1,
        yc1,
        dx: x.step,
        dy: y.step,
    };
    Ok(Dimensions {
        frame,
        y_first,
        sp,
        x_track: [x0, x1],
    })
}
pub(super) fn reference(r: &Region, rail: &Spline2) -> Result<(Marker, f64, f64), GeometryError> {
    let sr = rail.s_at_y(r.center.y)?;
    let q = rail.eval(sr, Some(999.));
    let mut delta = r.angle;
    let pole = std::f64::consts::FRAC_PI_2.copysign(delta);
    if (delta - pole).abs() < 0.001 {
        delta = pole + 0.001_f64.copysign(delta - pole);
    }
    Ok((
        Marker::new(Vec3::new(r.center.x, q.y, q.z), RotMat::rx(delta)),
        sr,
        delta,
    ))
}
pub(super) fn planform(r: &Region, p: &SearchParams, m: Marker, sr: f64) -> Option<Planform> {
    if r.subs.len() < 2 {
        return None;
    }
    let pad = 0.4 * p.d_comb;
    let c = m.rotation.roll().cos();
    let sp = |y: f64| ((y - m.origin.y) / c + sr) - sr;
    let xylim = r
        .subs
        .iter()
        .map(|b| {
            [
                b.lo.x - m.origin.x - pad,
                b.hi.x - m.origin.x + pad,
                sp(b.lo.y) - pad,
                sp(b.hi.y) + pad,
            ]
        })
        .collect();
    let facsep = r
        .subs
        .iter()
        .enumerate()
        .map(|(i, &a)| {
            r.subs
                .iter()
                .enumerate()
                .map(|(j, &b)| {
                    if i == j {
                        1.
                    } else {
                        ((p.d_sep - a.distance(b)).max(0.) / (p.d_sep - p.d_comb)).powf(0.8)
                    }
                })
                .collect()
        })
        .collect();
    Some(Planform { xylim, facsep })
}
pub(super) fn curvatures(
    rail: &Spline2,
    wheel: &Spline2,
    sr: f64,
    sw: f64,
    sp: [f64; 2],
    delta: f64,
    radius: f64,
) -> (f64, f64) {
    let curvature = |spline: &Spline2, lo, hi| {
        let angle = |s| {
            let v = spline.eval(s, None);
            let slope = if v.dy.abs() < 1e-6 {
                1e6_f64.copysign(v.dz)
            } else {
                v.dz / v.dy
            };
            slope.atan()
        };
        (angle(hi) - angle(lo)) / (hi - lo)
    };
    let rx = radius / delta.cos().max(0.05);
    let a1 = 1. / (2. * rx);
    let kr = curvature(rail, sr + sp[0].max(-10.), sr + sp[1].min(10.));
    let kw = curvature(wheel, sw - sp[0], sw - sp[1]);
    let mut b1 = kr / 2. + kw / 2.;
    let ry = 0.5 / b1;
    if ry < 0.001 {
        b1 = 0.5 / ry.max(20. * rx);
    } else if ry > 6001. {
        b1 = 0.5 / 5000.;
    }
    (a1, b1)
}
