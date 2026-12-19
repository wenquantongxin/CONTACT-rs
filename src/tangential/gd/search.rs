//! gdsteady.f90 的 perform_linesearch。沿已知的 q=A·dv 搜索，无需再次求位移。
use super::{add, angle, clip, mul, rotate, scalar, unit, Cell, Pair, Slip, TINY};

const EPS: f64 = 0.001;
const LIMIT: usize = 99;

#[derive(Clone, Copy, Default)]
struct Sample {
    a: f64,
    rho: f64,
    deriv: f64,
}

fn evaluate(cells: &[Cell], next: &[Pair], a: f64) -> Sample {
    let (mut c0h, mut c1h, mut c0s, mut c1s, mut c2s, mut rho) = (0., 0., 0., 0., 0., 0.);
    for (c, &p) in cells.iter().zip(next) {
        let d2 = c.scale * c.scale;
        let (s, q) = (c.s, c.q);
        if c.state == Slip {
            let n = unit(angle(p));
            let sn = scalar(s, n);
            if sn <= 0. {
                let t = rotate(n);
                let vt = scalar(c.v, c.t);
                let d = c.bound * vt / ((c.bound * c.bound).max(TINY) + a * a * (vt * vt));
                let st = scalar(s, t);
                let rt = -st;
                let qn = scalar(q, n);
                let qt = scalar(q, t);
                c0s -= 2. * d2 * (rt * qt - rt * sn * d);
                c1s -= 2. * d2 * (-qt * qt + qt * sn * d - rt * qn * d);
                c2s -= 2. * d2 * (qt * qn * d);
                rho += d2 * (st + a * qt).powi(2);
                continue;
            }
        }
        c0h += 2. * d2 * scalar(s, q);
        c1h += 2. * d2 * scalar(q, q);
        let v = add(s, mul(q, a));
        rho += d2 * scalar(v, v);
    }
    Sample {
        a,
        rho,
        deriv: c0h + c0s + a * (c1h + c1s) + a * a * c2s,
    }
}

// 起始三个点建立区间，x,w,v 依次记录当前最优和两个历史候选。
// 和上游一致，只在抛物线拟合接近端点时强制步长。
struct Bracket {
    lo: f64,
    hi: f64,
    x: Sample,
    w: Sample,
    v: Sample,
    prev: f64,
    older: f64,
}
impl Bracket {
    fn new(a: Sample, x: Sample, b: Sample) -> Self {
        let (w, v) = if a.rho < b.rho { (a, b) } else { (b, a) };
        Self {
            lo: a.a,
            hi: b.a,
            x,
            w,
            v,
            prev: x.a - w.a,
            older: w.a - v.a,
        }
    }
    fn update(&mut self, u: Sample) {
        if u.rho <= self.x.rho {
            if u.a >= self.x.a {
                self.lo = self.x.a
            } else {
                self.hi = self.x.a
            }
            self.v = self.w;
            self.w = self.x;
            self.x = u;
        } else {
            if u.a < self.x.a {
                self.lo = u.a
            } else {
                self.hi = u.a
            }
            if u.rho <= self.w.rho || self.w.a == self.x.a {
                self.v = self.w;
                self.w = u;
            } else if u.rho <= self.v.rho || self.v.a == self.x.a || self.v.a == self.w.a {
                self.v = u;
            }
        }
    }
    fn advance(&mut self) -> Option<f64> {
        let (x, w, v) = (self.x, self.w, self.v);
        let mid = 0.5 * (self.lo + self.hi);
        let tol = EPS * x.a.abs() + TINY;
        if (x.a - mid).abs() <= 2. * tol - 0.5 * (self.hi - self.lo) {
            return None;
        }
        let r = (x.a - w.a) * (x.rho - v.rho);
        let q = (x.a - v.a) * (x.rho - w.rho);
        let mut p = (x.a - v.a) * q - (x.a - w.a) * r;
        let q = 2. * (q - r);
        if q > 0. {
            p = -p;
        }
        let q = q.abs();
        let delta = if self.older.abs() > tol
            && p.abs() < (0.5 * q * self.older).abs()
            && p > q * (self.lo - x.a)
            && p < q * (self.hi - x.a)
        {
            let step = p / q;
            let next = x.a + step;
            if next - self.lo < 2. * tol || self.hi - next < 2. * tol {
                tol.copysign(mid - x.a)
            } else {
                step
            }
        } else {
            self.prev = if x.a >= mid {
                self.lo - x.a
            } else {
                self.hi - x.a
            };
            0.381966 * self.prev
        };
        self.older = self.prev;
        self.prev = delta;
        Some(x.a + delta)
    }
}

pub(super) fn search(
    cells: &[Cell],
    dp: &[Pair],
    dv: &[Pair],
    trial: &mut [Pair],
    alpha0: f64,
    trials: &mut usize,
) -> Option<f64> {
    let mut table = [Sample::default(); LIMIT];
    let mut bracket: Option<Bracket> = None;
    let mut alpha = 0.;
    for j in 1..=LIMIT {
        *trials += 1;
        clip(cells, dp, dv, alpha, trial)?;
        let u = evaluate(cells, trial, alpha);
        if !u.rho.is_finite() {
            return None;
        }
        let index = table[..j - 1].partition_point(|s| s.a < alpha);
        table.copy_within(index..j - 1, index + 1);
        table[index] = u;
        if let Some(b) = bracket.as_mut() {
            b.update(u);
        } else if let Some(t) = table[..j]
            .windows(3)
            .find(|t| t[1].rho <= t[0].rho.min(t[2].rho))
        {
            bracket = Some(Bracket::new(t[0], t[1], t[2]));
        }
        if j == LIMIT {
            bracket?;
            return table
                .iter()
                .min_by(|x, y| x.rho.total_cmp(&y.rho))
                .map(|s| s.a);
        }
        let prev = alpha;
        alpha = if let Some(b) = bracket.as_mut() {
            b.advance().unwrap_or(prev)
        } else if j == 1 {
            0.6 * alpha0
        } else {
            let right = table[j - 1].rho < table[0].rho;
            let i = if right { j - 2 } else { 0 };
            let (a, b) = (table[i], table[i + 1]);
            let da = b.a - a.a;
            let sign = if right { 1. } else { -1. };
            let step = 3. * sign * da;
            let origin = if right { b.a } else { a.a };
            if j < 3 {
                let dd = (b.deriv - a.deriv) / da;
                origin + step.min(-sign * a.deriv / dd)
            } else {
                origin + step
            }
        };
        if !alpha.is_finite() {
            return None;
        }
        if (alpha - prev).abs() < EPS * alpha.abs().max(prev.abs()) {
            return bracket.map(|_| alpha);
        }
    }
    unreachable!()
}
