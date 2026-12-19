//! soutpt 的积分与库的刚性滑移、最大剪应力输出（m_soutpt.f90:383–544，contact_addon.f90:5702–5821）。
use super::solve::{Mesh, Motion, Settings};
use super::Wear;
use crate::{
    influence::{InfluenceError, InfluenceMatrix, Spectrum, Window, Workspace},
    normal::NormalSolution,
    tangential::{RollingRhs, TangentialSolution},
};

pub(crate) struct Integrals {
    pub force: [f64; 4],
    pub torque: [f64; 3],
    pub center: [f64; 2],
    pub fs_rel: f64,
}

pub(super) fn integrate(
    mesh: &Mesh,
    settings: &Settings,
    n: &NormalSolution,
    t: &TangentialSolution,
) -> Integrals {
    let grid = mesh.grid;
    let area = grid.dx * grid.dy;
    let denom = n.fn_total * settings.friction + 1e-20;
    let fx = t.fx / denom * denom;
    let fyrel = t.fy / denom;
    let fy = fyrel * denom;
    let mut sum = 1e-10;
    let (mut xpn, mut ypn, mut ypx, mut xpy) = (0., 0., 0., 0.);
    for (i, &pn) in n.pressure.iter().enumerate() {
        let x = mesh.xc1 + (i % grid.mx) as f64 * grid.dx;
        let y = mesh.yc1 + (i / grid.mx) as f64 * grid.dy;
        sum += pn;
        xpn += x * pn;
        ypn += y * pn;
        ypx += y * t.px[i];
        xpy += x * t.py[i];
    }
    let mut mz = -area * ypx + area * xpy;
    if mz.abs() < 0.5 * settings.solver.eps * denom {
        mz = 0.;
    }
    Integrals {
        force: [n.fn_total, fx, fy, mz],
        torque: [area * ypn, -area * xpn, mz],
        center: [xpn / sum, ypn / sum],
        fs_rel: fyrel * settings.friction,
    }
}

impl Wear {
    pub(crate) fn mirror_rows(&mut self, first_y: f64, dy: f64) {
        self.creep_density.reverse();
        self.slip_density.reverse();
        for (j, y) in self.row_y.iter_mut().enumerate() {
            *y = first_y + j as f64 * dy;
        }
        self.number = self.creep_density.iter().sum::<f64>() * dy;
    }
}
pub(super) struct Surface {
    pub wx: Vec<f64>,
    pub wy: Vec<f64>,
    pub ptmax: f64,
    pub wear: Wear,
}
pub(super) fn surface(mesh: &Mesh, motion: &Motion, t: &TangentialSolution) -> Surface {
    let g = mesh.grid;
    let rhs = RollingRhs::new(motion.chi, g.dx, motion.creepage);
    let scale = -1. / g.dx; // hs1 = −dq·w，库将 hs1 乘 1/dq。
    let mut wx = Vec::with_capacity(mesh.h.len());
    let mut wy = Vec::with_capacity(mesh.h.len());
    let mut ptmax = 0f64;
    let mut wear = Wear {
        number: 0.,
        row_y: Vec::with_capacity(g.my),
        creep_density: Vec::with_capacity(g.my),
        slip_density: Vec::with_capacity(g.my),
    };
    for j in 0..g.my {
        let y = mesh.yc1 + j as f64 * g.dy;
        let (mut creep, mut slip) = (0., 0.);
        for i in 0..g.mx {
            let k = i + j * g.mx;
            let x = mesh.xc1 + i as f64 * g.dx;
            let d = rhs.at([x, y], motion.spin);
            let w = [d[0] * scale, d[1] * scale];
            wx.push(w[0]);
            wy.push(w[1]);
            let (px, py) = (t.px[k], t.py[k]);
            ptmax = ptmax.max((px * px + py * py).sqrt());
            creep += px * w[0] + py * w[1];
            slip += px * t.sx[k] + py * t.sy[k];
        }
        wear.row_y.push(y);
        wear.creep_density.push(creep * g.dx);
        wear.slip_density.push(-slip * g.dx);
    }
    wear.number = wear.creep_density.iter().sum::<f64>() * g.dy;
    Surface {
        wx,
        wy,
        ptmax,
        wear,
    }
}

// 储能使用同一套影响矩阵，但填充尺寸随接触集变动。
pub(super) struct Energy {
    work: Workspace,
    planes: [Vec<Spectrum>; 3],
}

/// soutpt 用完整弹性矩阵重算储能，即使法向求解使用了子斑权重。
pub(super) fn energy(
    m: &InfluenceMatrix,
    g: f64,
    n: &NormalSolution,
    t: &TangentialSolution,
    cache: &mut Option<Energy>,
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
    let shape = window.shape();
    if cache.as_ref().is_none_or(|e| e.work.shape != shape) {
        let mut work = Workspace::new(shape, 3)?;
        let mut plane = |k, l| work.spectrum(m, k, l, dims);
        let planes = [
            vec![plane(1, 1)?, plane(1, 2)?],
            vec![plane(2, 1)?, plane(2, 2)?],
            vec![plane(3, 3)?],
        ];
        *cache = Some(Energy { work, planes });
    }
    let Energy { work, planes } = cache.as_mut().unwrap();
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
        let row = &planes[k];
        if k == 2 {
            work.evaluate(&[(&row[0], 2)], offsets.iter().copied());
        } else {
            work.evaluate(&[(&row[0], 0), (&row[1], 1)], offsets.iter().copied());
        }
        for (&i, &offset) in sites.iter().zip(&offsets) {
            let mut u = 0.;
            work.store(offset, 1. / g, &mut u, false);
            dot += field[i] * u;
        }
    }
    Ok(0.5e-3 * (m.dx() * m.dy()) * dot)
}
