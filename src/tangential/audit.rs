//! 稳态滚动收敛候选的库仑投影修正。只核对，不改动迭代场。
use super::operators::{length, scalar, Kernel};
use super::{ElementState, Pair};

// steady_rolling.md §3.4：沿行累积修正的三项门槛和核对容差上限。
const PEAK_FACTOR: f64 = 150.;
const RMS_FACTOR: f64 = 40.;
const FORCE_FACTOR: f64 = 25.;
const MAX_AUDIT_EPS: f64 = 2e-5;
// 面力尺度下限（MPa），也用于两种 GS 的 difid 和 GDsteady 的零步与迭代判据
// （convexgs.md §3.3、gdsteady.md §3.2–3.3）。
pub(super) const TRACTION_FLOOR: f64 = 1e-6;

/// δ = p − Π(p − s/c)。非有限的投影不能当成零修正。
pub(super) fn correction(p: Pair, s: Pair, bound: f64, diagonal: f64) -> Pair {
    let v = [p[0] - s[0] / diagonal, p[1] - s[1] / diagonal];
    let norm = length(v);
    if !norm.is_finite() || !bound.is_finite() {
        return [f64::NAN; 2];
    }
    let factor = if norm > bound { bound / norm } else { 1. };
    [p[0] - factor * v[0], p[1] - factor * v[1]]
}

#[derive(Clone, Copy)]
pub(super) struct Sample {
    pub index: usize,
    pub state: ElementState,
    pub bound: f64,
    pub p: Pair,
    pub s: Pair,
    pub updated: Pair,
}

pub(super) struct Audit {
    pub mx: usize,
    pub reverse: bool,
    pub diagonal: f64,
    pub eps: f64,
    /// 原停止判据中的 facnel·rms(p)，使用更新后的面力，不含门槛修正因子。
    pub rms: f64,
}

impl Audit {
    // 两种 GS 都用未平移的 cs 自身项。跳过的单元沿用上一次更新前的 p 和 s。
    pub fn sweep(
        kernel: &Kernel<'_>,
        reverse: bool,
        eps: f64,
        rms: f64,
        before: &[(Pair, Pair)],
        updated: &[Pair],
        state: impl Fn(usize, usize) -> ElementState,
    ) -> bool {
        let [xx, yy] = kernel.self_terms;
        Self {
            mx: kernel.npot / kernel.my,
            reverse,
            diagonal: (1. / kernel.modulus) * xx.max(yy),
            eps,
            rms,
        }
        .passes(kernel.sites.iter().enumerate().map(|(j, site)| Sample {
            index: site.index,
            state: state(j, site.index),
            bound: site.bound,
            p: before[j].0,
            s: before[j].1,
            updated: updated[site.index],
        }))
    }

    /// 输入按网格下标递增。从前缘向后累积，核对峰值、均方根和合力。
    pub fn passes(
        &self,
        mut cells: impl DoubleEndedIterator<Item = Sample> + ExactSizeIterator + Clone,
    ) -> bool {
        if !self.rms.is_finite()
            || !self.eps.is_finite()
            || !self.diagonal.is_finite()
            || self.diagonal <= 0.
        {
            return false;
        }
        let mut peak = TRACTION_FLOOR;
        for cell in cells.clone() {
            for p in cell.updated {
                if !p.is_finite() {
                    return false;
                }
                peak = peak.max(p.abs());
            }
        }
        let eps = self.eps.min(MAX_AUDIT_EPS);
        let limit = PEAK_FACTOR * eps * peak;
        let rms_limit = RMS_FACTOR * eps * self.rms.max(TRACTION_FLOOR);
        let n = cells.len();
        let mut sum = [0.; 2];
        let mut squares = 0.;
        let mut total = [0.; 2];
        let mut capacity = 0.;
        let mut last = None;
        while let Some(cell) = if self.reverse {
            cells.next()
        } else {
            cells.next_back()
        } {
            let i = cell.index;
            let continuous = last
                .is_some_and(|prev: usize| prev.abs_diff(i) == 1 && prev / self.mx == i / self.mx);
            let delta = correction(cell.p, cell.s, cell.bound, self.diagonal);
            if !continuous {
                sum = [0.; 2];
            }
            if cell.state == ElementState::Slip {
                let slip = length(cell.s) / self.diagonal;
                if !slip.is_finite() {
                    return false;
                }
                if slip > limit {
                    // 在摩擦圆上只传递方向的改变。当前单元的投影残差仍完整计入。
                    let norm = length(cell.p);
                    let denom = cell.bound + slip;
                    if !norm.is_finite() || !denom.is_finite() {
                        return false;
                    }
                    sum = if norm > 0. {
                        let t = [-cell.p[1] / norm, cell.p[0] / norm];
                        let along = (cell.bound / denom) * scalar(sum, t);
                        [along * t[0], along * t[1]]
                    } else {
                        [0.; 2]
                    };
                }
            }
            sum = [sum[0] + delta[0], sum[1] + delta[1]];
            last = Some(i);
            let sq = scalar(sum, sum);
            if !sq.is_finite() || sq.sqrt() > limit {
                return false;
            }
            squares += sq;
            // 空隙和换行只截断行内递推。合力要在全斑上先按分量求和，再取模。
            total[0] += sum[0];
            total[1] += sum[1];
            capacity += cell.bound;
        }
        capacity.is_finite()
            && (squares / (2 * n) as f64).sqrt() <= rms_limit
            && length(total) <= FORCE_FACTOR * eps * capacity
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use ElementState::{Adhesion, Slip};

    const EPS: f64 = 1. / 65536.;
    const LIMIT: f64 = 150. * EPS;

    fn audit() -> Audit {
        Audit {
            mx: 16,
            reverse: false,
            diagonal: 1.,
            eps: EPS,
            rms: 1.,
        }
    }

    fn cell(index: usize, x: f64) -> Sample {
        Sample {
            index,
            state: Adhesion,
            bound: 8., // 单独检验行内递推和前两项门槛。
            p: [0.; 2],
            s: [x, 0.],
            updated: [1., 0.],
        }
    }

    #[test]
    fn gaps_row_edges_and_reverse_rolling_change_the_prefixes() {
        // 从右向左先遇到五个正修正，反向则先有两项抵消，最大只有 0.9 倍门槛。
        let mut a = audit();
        a.rms = 4.; // 单独检验最大值。
        let mut cells: [_; 7] =
            std::array::from_fn(|i| cell(i, if i < 2 { -0.3 * LIMIT } else { 0.3 * LIMIT }));
        assert!(!a.passes(cells.into_iter()));
        a.reverse = true;
        assert!(a.passes(cells.into_iter()));
        a.reverse = false;
        a.mx = 5; // 两行在网格边界相接，下标仍然连续。
        assert!(a.passes(cells.into_iter()));
        a.mx = 16;
        for c in &mut cells[5..] {
            c.index += 1;
        }
        assert!(a.passes(cells.into_iter()));
    }

    #[test]
    fn sliding_transmits_only_the_damped_tangent_to_the_next_cell() {
        let mut a = audit();
        a.rms = 4.;
        let mut cells = [cell(0, 0.), cell(1, 2.), cell(2, 0.48 * LIMIT)];
        cells[2].s[1] = 0.64 * LIMIT;
        cells[1].state = Slip;
        cells[1].bound = 2.;
        cells[1].p = [-2., 0.]; // δ = 0，径向 0.48 消失，切向 0.64 乘以 1/2。
        cells[0].s[1] = 0.67 * LIMIT;
        assert!(a.passes(cells.into_iter()));
        cells[0].s[1] = 0.69 * LIMIT;
        assert!(!a.passes(cells.into_iter()));

        // 前一点的切向修正与当前单元的投影残差都要继续传给后一点。
        cells[1].p[0] += 0.25 * LIMIT;
        cells[0].s = [0.6 * LIMIT, 0.25 * LIMIT];
        assert!(!a.passes(cells.into_iter()));
        cells[0].s[0] = 0.55 * LIMIT;
        assert!(a.passes(cells.into_iter()));
    }

    #[test]
    fn tiny_slip_keeps_both_components_and_zero_traction_has_no_tangent() {
        let mut a = audit();
        a.rms = 4.;
        let mut cells = [cell(0, 0.6 * LIMIT), cell(1, LIMIT), cell(2, 0.6 * LIMIT)];
        cells[1].state = Slip;
        cells[1].bound = 2.;
        cells[1].p = [-2., 0.];
        for x in [EPS, LIMIT] {
            cells[1].s[0] = x;
            assert!(!a.passes(cells.into_iter()));
        }
        cells[1].s[0] = LIMIT.next_up();
        assert!(a.passes(cells.into_iter()));
        cells[0].s = [0., 0.3 * LIMIT];
        cells[2].s = [0., 0.7002 * LIMIT];
        assert!(a.passes(cells.into_iter()));
        cells[1].s[0] = LIMIT;
        assert!(!a.passes(cells.into_iter()));

        cells[1].s[0] = 2. * LIMIT;
        cells[1].p = [0.; 2];
        cells[1].bound = 0.25 * LIMIT;
        assert!(a.passes(cells.into_iter()));
        cells[1].bound = 2.;
        assert!(!a.passes(cells.into_iter()));
    }

    #[test]
    fn peak_and_rms_thresholds_are_inclusive_and_loose_eps_is_capped() {
        let mut a = audit();
        let mut cells: [_; 16] = std::array::from_fn(|i| cell(i, 0.));
        cells[0].s[1] = LIMIT;
        assert!(a.passes(cells.into_iter()));
        cells[0].s[1] = LIMIT.next_up();
        assert!(!a.passes(cells.into_iter()));

        let mut c = cell(0, 0.);
        c.s = [40. * EPS; 2];
        assert!(a.passes([c].into_iter()));
        c.s = [(40. * EPS).next_up(); 2];
        assert!(!a.passes([c].into_iter()));
        a.eps = 1e-3;
        c.s = [40. * 2e-5; 2];
        assert!(a.passes([c].into_iter()));
        c.s = [(40_f64 * 2e-5).next_up(); 2];
        assert!(!a.passes([c].into_iter()));
        cells[0].s[1] = (150_f64 * 2e-5).next_up();
        assert!(!a.passes(cells.into_iter()));
    }

    #[test]
    fn resultant_threshold_is_inclusive_and_independent_of_peak_and_rms() {
        let mut a = audit();
        let mut c = cell(0, 25. * EPS);
        c.bound = 1.;
        assert!(a.passes([c].into_iter()));
        c.s[0] = (25. * EPS).next_up();
        // 峰值与均方根仍有余量，只超过合力门槛。
        assert!(!a.passes([c].into_iter()));
        c.s = [15. * EPS, 20. * EPS];
        assert!(a.passes([c].into_iter()));
        c.s[1] = 21. * EPS;
        assert!(!a.passes([c].into_iter()));

        a.eps = 1e-3;
        c.s = [0., 25. * 2e-5];
        assert!(a.passes([c].into_iter()));
        c.s[1] = (25_f64 * 2e-5).next_up();
        assert!(!a.passes([c].into_iter()));
    }

    #[test]
    fn resultant_sums_prefixes_across_gaps_and_rows_before_taking_the_norm() {
        let a = audit();
        let mut first = cell(0, 0.);
        first.bound = 1.;
        let mut second = cell(1, 26. * EPS);
        second.bound = 1.;
        // 两个前缀都是 26ε，合计 52ε，单看局部残差之和只有 26ε。
        assert!(!a.passes([first, second].into_iter()));
        for index in [2, a.mx] {
            second.index = index;
            first.s[0] = 30. * EPS;
            assert!(!a.passes([first, second].into_iter()));
            first.s[0] = -30. * EPS;
            assert!(a.passes([first, second].into_iter()));
        }
        // 摩擦上限也对整个斑求和，不能用首个单元的上限代替其余单元。
        first.s[0] = 30. * EPS;
        second.bound = 1.5;
        assert!(a.passes([first, second].into_iter()));
    }

    #[test]
    fn nonfinite_inputs_do_not_pass() {
        let a = audit();
        let c = cell(0, 0.);
        let huge = Sample {
            bound: f64::MAX,
            ..c
        };
        assert!(!a.passes([huge, Sample { index: 1, ..huge }].into_iter()));
        for x in [f64::NAN, f64::INFINITY, f64::NEG_INFINITY] {
            let v = [0., x];
            for bad in [
                Sample { p: v, ..c },
                Sample { s: v, ..c },
                Sample { updated: v, ..c },
                Sample { bound: x, ..c },
            ] {
                assert!(!a.passes([bad].into_iter()));
            }
            assert!(!Audit { rms: x, ..a }.passes([c].into_iter()));
        }
    }
}
