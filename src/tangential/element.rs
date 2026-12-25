use super::operators::length;
use super::{ElementState, Pair};
use std::f64::consts::{PI, TAU};

pub(super) type Coefficients = [Pair; 2];

pub(super) struct Update {
    pub traction: Pair,
    pub slip: Pair,
    pub state: ElementState,
}

struct Element {
    coef: Coefficients,
    old: Pair,
    bound: f64,
    // si0：移除旧面力贡献后的滑移。
    free_slip: Pair,
}

impl Element {
    fn slip_at(&self, p: Pair) -> Pair {
        std::array::from_fn(|k| self.free_slip[k] + self.coef[k][0] * p[0] + self.coef[k][1] * p[1])
    }

    // m_solvpt.f90:2912–2991，未松弛的粘着解在界内时允许拉回松弛解。
    fn adhesion(&self, s: Pair, omega: f64) -> (Update, bool) {
        let [[a, b], [c, d]] = self.coef;
        let inv_det = 1.0 / (a * d - b * c);
        let delta = [
            (-d * s[0] + b * s[1]) * inv_det,
            (c * s[0] - a * s[1]) * inv_det,
        ];
        let mut p = std::array::from_fn(|k| self.old[k] + omega * delta[k]);
        let norm = length(p);
        let mut valid = norm <= self.bound;
        if !valid && length(std::array::from_fn(|k| self.old[k] + delta[k])) <= self.bound {
            p = p.map(|v| v * self.bound / norm);
            valid = true;
        }
        (
            Update {
                traction: p,
                slip: self.slip_at(p),
                state: ElementState::Adhesion,
            },
            valid,
        )
    }

    // m_solvpt.f90:2993–3166，先在库仑圆上解滑移方向，再对方向作松弛。
    fn sliding(&self, norm: f64, eps: f64, omega: f64) -> (Update, bool) {
        let [[a, b], [c, d]] = self.coef;
        let [x, y] = self.free_slip;
        let g = self.bound;
        let mut p = [-g * x / norm, -g * y / norm];
        let mut si = self.slip_at(p);
        // 第一次 Newton 更新必做。奇异的雅可比保留本次 p 和 si。
        for iteration in 0..10 {
            let f1 = p[1] * si[0] - p[0] * si[1];
            let f2 = p[0] * p[0] + p[1] * p[1] - g * g;
            let needs_update = f1.abs() + f2.abs() >= 1e-4 * eps * g;
            if iteration > 0 && !needs_update {
                break;
            }
            let g11 = -2.0 * c * p[0] - y + (a - d) * p[1];
            let g12 = 2.0 * b * p[1] + x + (a - d) * p[0];
            let g21 = 2.0 * p[0];
            let g22 = 2.0 * p[1];
            let det = g11 * g22 - g12 * g21;
            if det == 0.0 {
                break;
            }
            p[0] += -(g22 * f1 - g12 * f2) / det;
            p[1] += -(-g21 * f1 + g11 * f2) / det;
            si = self.slip_at(p);
        }
        let angle = relaxed_angle(self.old, p, omega);
        p = [g * angle.cos(), g * angle.sin()];
        let k = if p[0].abs() > p[1].abs() { 0 } else { 1 };
        let violates_direction = p[k] * si[k] > 0.0;
        // 判向和输出都用松弛前的 si（m_solvpt.f90:3162–3166,3300）。
        (
            Update {
                traction: p,
                slip: si,
                state: ElementState::Slip,
            },
            !violates_direction,
        )
    }
}

fn relaxed_angle(old: Pair, p: Pair, omega: f64) -> f64 {
    let a0 = old[1].atan2(old[0]);
    let mut delta = p[1].atan2(p[0]) - a0;
    if delta < -PI {
        delta += TAU;
    } else if delta > PI {
        delta -= TAU;
    }
    a0 + omega * delta
}

// plstrc 的 M=0 路径（m_solvpt.f90:2779–3308）。塑性尝试始终失败，消耗一次机会。
pub(super) fn solve_element(
    initial: ElementState,
    old: Pair,
    s: Pair,
    coef: Coefficients,
    bound: f64,
    eps: f64,
    omega: Pair,
) -> Update {
    enum Trial {
        Adhesion,
        Slip,
        Plastic,
    }
    let mut trial = match initial {
        ElementState::Adhesion => Trial::Adhesion,
        ElementState::Slip => Trial::Slip,
        ElementState::Exterior => unreachable!("只对接触单元调用 plstrc"),
    };
    let el = Element {
        coef,
        old,
        bound,
        free_slip: std::array::from_fn(|k| s[k] - coef[k][0] * old[0] - coef[k][1] * old[1]),
    };
    for attempt in 1..=4 {
        let (update, valid) = match trial {
            Trial::Adhesion => {
                trial = Trial::Slip;
                el.adhesion(s, omega[0])
            }
            Trial::Slip => {
                trial = Trial::Plastic;
                // 自由滑移的模长为零（含平方下溢）时没有可归一化的方向，转入 P、H。
                let norm = length(el.free_slip);
                if norm == 0. {
                    continue;
                }
                el.sliding(norm, eps, omega[1])
            }
            Trial::Plastic => {
                trial = Trial::Adhesion;
                continue;
            }
        };
        if valid || attempt == 4 {
            return update;
        }
    }
    // 第四次若仍是无方向的 S，保留上一次 H 的弹性解。
    el.adhesion(s, omega[0]).0
}

#[cfg(test)]
mod tests {
    use super::*;
    use ElementState::{Adhesion, Slip};

    const IDENTITY: Coefficients = [[1.0, 0.0], [0.0, 1.0]];

    #[test]
    fn adhesion_slip_and_return_from_plastic_trial() {
        let solve = |state, s| solve_element(state, [0.0; 2], s, IDENTITY, 1.0, 1e-12, [1.0; 2]);
        let h = solve(Adhesion, [0.3, -0.4]);
        assert_eq!(
            (h.state, h.traction, h.slip),
            (Adhesion, [-0.3, 0.4], [0.0; 2])
        );
        let s = solve(Adhesion, [3.0, 4.0]);
        assert_eq!(s.state, Slip);
        assert!((s.traction[0] + 0.6).abs() < 1e-15 && (s.traction[1] + 0.8).abs() < 1e-15);
        assert_eq!(s.slip, [2.4, 3.2]);
        let h = solve(Slip, [0.25, 0.0]);
        assert_eq!((h.state, h.traction), (Adhesion, [-0.25, 0.0]));
        // 旧值在界外，松弛解仍在界外，但未松弛的粘着解在界内。
        let h = solve_element(
            Adhesion,
            [2.0, 0.0],
            [2.0, 0.0],
            IDENTITY,
            1.0,
            1e-12,
            [0.1, 1.0],
        );
        assert_eq!(
            (h.state, h.traction, h.slip),
            (Adhesion, [1.0, 0.0], [1.0, 0.0])
        );
    }

    #[test]
    fn underflowed_free_slip_norm_cannot_define_a_sliding_direction() {
        let update = solve_element(
            Slip,
            [5., 0.],
            [10., 1e-200],
            [[2., 0.], [0., 3.]],
            5.,
            1e-6,
            [1.; 2],
        );
        assert_eq!(update.state, Adhesion);
        assert_eq!(update.traction[0], 0.);
        assert!((update.traction[1] * 3. + 1e-200).abs() < 1e-215);
        assert!(update.slip.iter().all(|s| s.is_finite()));
    }

    #[test]
    fn both_fourth_attempts_keep_the_violating_result() {
        let solve = |state| {
            solve_element(
                state,
                [1.0, 0.0],
                [3.0, 0.0],
                IDENTITY,
                1.0,
                1e-12,
                [1.0, 0.1],
            )
        };
        let h = solve(Adhesion); // H、S、P、H：第四次粘着解仍在库仑圆外。
        assert_eq!(
            (h.state, h.traction, h.slip),
            (Adhesion, [-2.0, 0.0], [0.0; 2])
        );
        let s = solve(Slip); // S、P、H、S：第四次滑移解仍与滑移同向。
        assert_eq!(s.state, Slip);
        assert!(s.traction[0] * s.slip[0] > 0.0);
        assert!((s.traction[0] - (0.1 * PI).cos()).abs() <= f64::EPSILON);
        // 松弛前的 Newton 解为 (-1,0)，直接决定输出的 si。
        assert_eq!(s.slip, [1.0, 0.0]);
    }

    #[test]
    fn slip_angle_crosses_the_cut_in_both_directions() {
        let a = [-1.0, 0.01];
        let b = [-1.0, -0.01];
        assert!((relaxed_angle(a, b, 0.5) - PI).abs() < 1e-15);
        assert!((relaxed_angle(b, a, 0.5) + PI).abs() < 1e-15);
    }
}
