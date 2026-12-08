use super::{BrentBranch, WheelRailError};

#[derive(Clone, Copy)]
struct Point {
    x: f64,
    r: f64,
}

/// 两种次序都保留：按高度选择括区，按到达顺序判断插值步是否过大。
pub(super) struct Table {
    points: Vec<Point>,
    order: Vec<usize>,
    a: usize,
    b: usize,
    c: usize,
    bracket: Option<usize>,
    used_bisec: bool,
}

impl Table {
    pub fn start(x: f64, target: f64) -> Result<Self, WheelRailError> {
        let mut t = Self {
            points: vec![],
            order: vec![],
            a: 0,
            b: 0,
            c: 0,
            bracket: None,
            used_bisec: true,
        };
        t.add(x, -target)?;
        Ok(t)
    }
    pub fn add(&mut self, x: f64, r: f64) -> Result<(), WheelRailError> {
        if !x.is_finite() || !r.is_finite() {
            return Err(WheelRailError::NonFiniteIterate);
        }
        if self.points.len() >= 100 {
            return Err(WheelRailError::TableFull);
        }
        let k = self.points.len();
        let pos = self.order.partition_point(|&i| self.points[i].x <= x);
        self.points.push(Point { x, r });
        self.order.insert(pos, k);
        if k == 0 {
            return Ok(());
        }
        self.c = self.b;
        let ord = &self.order;
        let p = &self.points;
        self.bracket = ord.windows(2).position(|ab| p[ab[0]].r * p[ab[1]].r < 0.);
        let pos_b = if let Some(j) = self.bracket {
            if p[ord[j]].r.abs() < p[ord[j + 1]].r.abs() {
                j
            } else {
                j + 1
            }
        } else {
            (0..ord.len())
                .min_by(|&i, &j| p[ord[i]].r.abs().total_cmp(&p[ord[j]].r.abs()))
                .unwrap()
        };
        self.b = ord[pos_b];
        self.a = if pos_b == 0 {
            ord[1]
        } else if pos_b == k || p[ord[pos_b - 1]].r * p[self.b].r < 0. {
            ord[pos_b - 1]
        } else {
            ord[pos_b + 1]
        };
        Ok(())
    }
    pub fn xmin(&self) -> f64 {
        self.points[self.order[0]].x
    }
    pub fn bracketed(&self) -> bool {
        self.bracket.is_some()
    }
    pub fn force_tolerance(&self, target: f64, eps: f64) -> f64 {
        let (a, b) = (self.points[self.a], self.points[self.b]);
        (1e-12 * ((b.r - a.r).abs() / (b.x - a.x).abs().max(1e-6))).max(eps * target.abs())
    }
    pub fn converged(&self, ftol: f64, xtol: f64) -> bool {
        let (a, b) = (self.points[self.a], self.points[self.b]);
        b.r.abs() < ftol || (b.x - a.x).abs() < xtol
    }
    pub fn jump(&self) -> bool {
        let Some(j) = self.bracket else { return false };
        if self.points.len() <= 3 {
            return false;
        }
        let point = |i: usize| self.points[self.order[i]];
        let slope = |a: Point, b: Point| (b.r - a.r) / (b.x - a.x);
        let (lo, hi) = (point(j), point(j + 1));
        let left = if j > 0 { slope(point(j - 1), lo) } else { 1e20 };
        let right = if j + 2 < self.order.len() {
            slope(hi, point(j + 2))
        } else {
            1e20
        };
        hi.x - lo.x < 0.01 && slope(lo, hi).abs() > 10. * left.abs().max(right.abs())
    }

    pub fn next(&mut self, slope: f64, tol: f64) -> (f64, BrentBranch) {
        use BrentBranch::*;
        let k = self.points.len();
        let (a, b, c) = (
            self.points[self.a],
            self.points[self.b],
            self.points[self.c],
        );
        if !self.bracketed() {
            let low = self.points[self.order[0]];
            let high = self.points[self.order[k - 1]];
            let span = high.x - low.x;
            let dr = high.r - low.r;
            if dr <= 0. && k <= 5 {
                return (low.x + 2. * span, DoubleStep);
            }
            if k <= 3 {
                return (
                    (b.x - b.r / slope).min(b.x + 0.5 * (b.x - low.x)),
                    ExtrapolateSlope,
                );
            }
            let step = (0.05 * span).max((0.2 * span).min(-high.r * span / dr));
            return (high.x + step, ExtrapolateTable);
        }
        let (x, method) = if (a.r - c.r).abs() > 1e-20 && (b.r - c.r).abs() > 1e-20 {
            (
                a.x * b.r * c.r / ((a.r - b.r) * (a.r - c.r))
                    + b.x * a.r * c.r / ((b.r - a.r) * (b.r - c.r))
                    + c.x * a.r * b.r / ((c.r - a.r) * (c.r - b.r)),
                InverseQuadratic,
            )
        } else if k <= 2 {
            (b.x - b.r / slope, SecantSlope)
        } else if (b.r - c.r).abs() > 1e-20 {
            (b.x - b.r * (b.x - c.x) / (b.r - c.r), SecantBc)
        } else {
            (b.x - b.r * (b.x - a.x) / (b.r - a.r), Linear)
        };
        let last = self.points[k - 1].x;
        let prev = self.points[k - 2].x;
        let older = self.points[k.saturating_sub(3)].x;
        let dx = (x - b.x).abs();
        let rejected = (x - (3. * a.x + b.x) / 4.) * (x - b.x) > 0.
            || (self.used_bisec && (dx >= 0.5 * (last - prev).abs() || (last - prev).abs() < tol))
            || (!self.used_bisec
                && k > 2
                && (dx >= 0.5 * (prev - older).abs() || (prev - older).abs() < tol));
        self.used_bisec = rejected;
        if rejected {
            (0.5 * (a.x + b.x), Bisection)
        } else {
            (x, method)
        }
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn negative_load_slope_doubles_the_span_and_a_rejected_secant_bisects() {
        let mut t = Table::start(1., 2.).unwrap();
        t.add(2., -3.).unwrap();
        assert_eq!(t.next(0., 1e-5), (3., BrentBranch::DoubleStep));
        let mut t = Table::start(0., 1.).unwrap();
        t.add(1., 1.).unwrap();
        assert_eq!(t.next(0.1, 1e-5), (0.5, BrentBranch::Bisection));
    }

    #[test]
    fn jump_needs_both_neighbours_and_an_exact_root_does_not_bracket() {
        let mut t = Table::start(-1., 2.).unwrap();
        t.add(0.001, 1.).unwrap();
        t.add(0., -1.).unwrap();
        assert!(!t.jump());
        t.add(1., 2.).unwrap();
        assert!(t.jump());
        let mut t = Table::start(0., 1.).unwrap();
        t.add(2., 0.).unwrap();
        t.add(3., 1.).unwrap();
        assert!(!t.bracketed());
        assert!(t.converged(1e-8, 1e-6));
    }

    #[test]
    fn table_reports_its_capacity_and_rejects_a_nonfinite_residual() {
        let mut t = Table::start(0., 1.).unwrap();
        assert!(matches!(
            t.add(1., f64::NAN),
            Err(WheelRailError::NonFiniteIterate)
        ));
        for k in 1..100 {
            t.add(k as f64, -1.).unwrap();
        }
        assert!(matches!(t.add(100., 1.), Err(WheelRailError::TableFull)));
    }
}
