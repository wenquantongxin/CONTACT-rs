//! 相邻高度之间只继承第一个重叠旧斑的解（m_wr_locatecp.f90:668–1098，m_sdis.f90:600–751）。
use super::*;
use crate::normal::{estimate_initial_contact, ContactEstimate};

pub(super) fn match_previous<'a>(
    new: &ContactPatch,
    previous: &'a [PatchSolution],
) -> Option<&'a PatchSolution> {
    let same_step = |x: f64, y: f64| x >= 1e-10 && (x - y).abs() < 1e-4 * x.min(y);
    let overlap = |x: [f64; 2], y: [f64; 2]| x[0] <= y[1] && y[0] <= x[1];
    let old = previous.iter().find(|s| {
        let p = &s.patch;
        same_step(p.frame.dx, new.frame.dx)
            && same_step(p.frame.dy, new.frame.dy)
            && overlap(new.x_track, p.x_track)
            && overlap(new.y_track, p.y_track)
    })?;
    let n = new.frame.mx * new.frame.my;
    let prior = old.pn.len();
    (n.abs_diff(prior) as f64 <= 0.4 * n.min(prior) as f64).then_some(old)
}

pub(super) struct Initial {
    pub mask: Vec<bool>,
    pub slip: Vec<bool>,
    pub pn: Vec<f64>,
    pub px: Vec<f64>,
    pub py: Vec<f64>,
}

impl Initial {
    pub fn new(
        p: &WheelRailProblem<'_>,
        patch: &ContactPatch,
        estimate: &ContactEstimate<'_>,
        previous: Option<&PatchSolution>,
    ) -> Result<Self, WheelRailError> {
        let n = estimate.h.len();
        let mut data = Self {
            mask: vec![false; n],
            slip: vec![false; n],
            pn: vec![0.; n],
            px: vec![0.; n],
            py: vec![0.; n],
        };
        if let Some(old) = previous {
            let f = &patch.frame;
            let prior = &old.patch.frame;
            // check_case 用新网格判定整数倍；grid_overlap 用旧间距算搬移下标。
            let delta_x = f.xc1 - prior.xc1;
            let delta_y = patch.y_first - old.patch.y_first;
            let aligned = |d: f64, step: f64| (d - (d / step).round() * step).abs() < 1e-6 * step;
            if !aligned(delta_x, f.dx)
                || !aligned(delta_y, f.dy)
                || (f.dx - prior.dx).abs() >= 1e-6 * f.dx.min(prior.dx)
                || (f.dy - prior.dy).abs() >= 1e-6 * prior.dy
            {
                return Err(GeometryError::InvalidGrid.into());
            }
            let offx = (delta_x / prior.dx).round() as isize;
            let offy = (delta_y / prior.dy).round() as isize;
            for (i, &h) in estimate.h.iter().enumerate() {
                let x = (i % f.mx).checked_add_signed(offx);
                let y = (i / f.mx).checked_add_signed(offy);
                let (Some(x), Some(y)) = (x.filter(|&x| x < prior.mx), y.filter(|&y| y < prior.my))
                else {
                    continue;
                };
                let j = x + prior.mx
                    * if p.side == Side::Left {
                        prior.my - 1 - y
                    } else {
                        y
                    };
                if old.eldiv[j] == 0 || h > 1e29 {
                    continue;
                }
                data.mask[i] = true;
                data.slip[i] = old.eldiv[j] == 2;
                data.pn[i] = old.pn[j];
                let px = old.px[j];
                let py = p.side.sign() * old.py[j];
                if data.slip[i] {
                    let norm = (px * px + py * py).sqrt().max(1e-10);
                    let bound = p.params.fstat * data.pn[i];
                    data.px[i] = bound * px / norm;
                    data.py[i] = bound * py / norm;
                } else {
                    data.px[i] = px;
                    data.py[i] = py;
                }
            }
        } else {
            data.mask = estimate_initial_contact(estimate)?;
            for (v, &h) in data.mask.iter_mut().zip(estimate.h) {
                *v &= h <= 1e29;
            }
        }
        Ok(data)
    }
}
