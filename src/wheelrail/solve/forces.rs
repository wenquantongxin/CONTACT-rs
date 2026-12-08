use super::*;
use crate::{
    influence::{InfluenceMatrix, Window, Workspace},
    normal::NormalSolution,
    tangential::TangentialSolution,
};

/// 依次为轨道系的力、对钢轨原点的力矩，以及轮对系的力、对车轮原点的力矩。
#[derive(Default)]
pub(super) struct Loads([Vec3; 4]);

impl Loads {
    fn new(m: &Placement, reference: Marker, force: Vec3, torque: Vec3) -> Self {
        let f = reference.rotation * force;
        let t = reference.rotation * torque;
        let ws = m.wheelset_in_track.rotation.transpose();
        Self([
            f,
            (reference.origin - m.rail_in_track.origin).cross(f) + t,
            ws * f,
            ws * ((reference.origin - m.wheel_in_track().origin).cross(f) + t),
        ])
    }

    pub fn add(&mut self, patch: &Self) {
        for (total, part) in self.0.iter_mut().zip(patch.0) {
            *total = *total + part;
        }
    }

    pub fn output(&self, m: &Placement, side: Side) -> [f64; 24] {
        let [f, t, fw, tw] = self.0;
        let rail = m.rail_in_track.rotation.transpose();
        let wheel = m.wheel_in_wheelset.rotation.transpose();
        let sign = side.sign();
        let mut out = [0.; 24];
        for (i, v) in [f, t, fw, tw, rail * f, rail * t, wheel * fw, wheel * tw]
            .into_iter()
            .enumerate()
        {
            let xyz = if i % 2 == 0 {
                [v.x, sign * v.y, v.z]
            } else {
                [sign * v.x, v.y, sign * v.z]
            };
            out[3 * i..3 * i + 3].copy_from_slice(&xyz);
        }
        out
    }
}

pub(super) struct Integrals {
    pub loads: Loads,
    pub contact: [f64; 4],
    pub center: [f64; 3],
    pub power: f64,
    pub fs_rel: f64,
}

pub(super) fn integrate(
    problem: &WheelRailProblem<'_>,
    m: &Placement,
    patch: &ContactPatch,
    geom: &PatchGeometry,
    n: &NormalSolution,
    t: &TangentialSolution,
    slip_work: f64,
) -> Integrals {
    let f = patch.frame;
    let area = f.dx * f.dy;
    let fnorm = n.fn_total;
    let denom = fnorm * problem.params.fstat + 1e-20;
    let fx = t.fx / denom * denom;
    let fyrel = t.fy / denom;
    let fy = fyrel * denom;
    let mut sum = 1e-10;
    let (mut xpn, mut ypn, mut ypx, mut xpy) = (0., 0., 0., 0.);
    for (i, &pn) in n.pressure.iter().enumerate() {
        let x = f.xc1 + (i % f.mx) as f64 * f.dx;
        let y = patch.y_first + (i / f.mx) as f64 * f.dy;
        sum += pn;
        xpn += x * pn;
        ypn += y * pn;
        ypx += y * t.px[i];
        xpy += x * t.py[i];
    }
    let mut mz = -area * ypx + area * xpy;
    if mz.abs() < 0.5 * problem.params.eps * denom {
        mz = 0.;
    }
    let reference = patch.reference();
    let center = reference.point_to_global(Vec3::new(xpn / sum, ypn / sum, 0.));
    let s = problem.side.sign();
    let loads = Loads::new(
        m,
        reference,
        Vec3::new(fx, fy, fnorm),
        Vec3::new(area * ypn, -area * xpn, mz),
    );
    Integrals {
        loads,
        contact: [fnorm, fx, s * fy, s * mz],
        center: [center.x, s * center.y, center.z],
        power: area * slip_work / (1e3 * (geom.dq / geom.veloc.max(1e-10))),
        fs_rel: fyrel * problem.params.fstat,
    }
}

/// soutpt 用完整弹性矩阵重算储能，即使法向求解使用了子斑权重。
pub(super) fn energy(
    m: &InfluenceMatrix,
    g: f64,
    n: &NormalSolution,
    t: &TangentialSolution,
) -> Result<f64, InfluenceError> {
    let sites: Vec<_> = n
        .in_contact
        .iter()
        .enumerate()
        .filter_map(|(i, &v)| v.then_some(i))
        .collect();
    let dims = (m.mx(), m.my());
    let Some(window) = Window::enclosing(dims.0, dims.1, sites.iter().copied()) else {
        return Ok(0.);
    };
    let mut work = Workspace::new(window.shape(), 3)?;
    let offsets: Vec<_> = sites
        .iter()
        .map(|&i| window.offset(i, work.shape.0))
        .collect();
    let p = [&t.px, &t.py, &n.pressure];
    for (l, field) in p.iter().enumerate() {
        work.load(
            l,
            offsets.iter().copied().zip(sites.iter().map(|&i| field[i])),
        );
    }
    let mut dot = 0.;
    for (k, field) in p.iter().enumerate() {
        // 两体材料相同，只有切向 2×2 块和法向对角块非零。
        let range = if k == 2 { 2..3 } else { 0..2 };
        let spectra = range
            .map(|l| Ok((work.spectrum(m, k + 1, l + 1, dims)?, l)))
            .collect::<Result<Vec<_>, InfluenceError>>()?;
        let terms: Vec<_> = spectra.iter().map(|(s, l)| (s, *l)).collect();
        work.evaluate(&terms, offsets.iter().copied());
        for (&i, &offset) in sites.iter().zip(&offsets) {
            let mut u = 0.;
            work.store(offset, 1. / g, &mut u, false);
            dot += field[i] * u;
        }
    }
    Ok(0.5e-3 * (m.dx() * m.dy()) * dot)
}
