use super::{Pair, ShiftProblem, TangentialError};
use crate::influence::InfluenceMatrix;

pub(super) fn validate(p: &ShiftProblem<'_>) -> Result<(), TangentialError> {
    use TangentialError::*;
    let g = p.grid;
    let scalars = [
        g.dx,
        g.dy,
        p.x0,
        p.y0,
        p.shift.cksi,
        p.shift.ceta,
        p.shift.cphi,
        p.shear_modulus,
        p.friction,
        p.solver.eps,
    ];
    if scalars
        .iter()
        .chain(p.normal_pressure)
        .any(|v| !v.is_finite())
    {
        return Err(NonFiniteInput);
    }
    if g.mx == 0 || g.my == 0 || g.dx <= 0.0 || g.dy <= 0.0 {
        return Err(InvalidGrid);
    }
    let n = g.mx.checked_mul(g.my).ok_or(InvalidGrid)?;
    if n != p.normal_pressure.len() || n != p.in_contact.len() {
        return Err(LengthMismatch);
    }
    if g.mx > p.influence.mx() || g.my > p.influence.my() {
        return Err(InfluenceGridTooSmall);
    }
    if g.dx != p.influence.dx() || g.dy != p.influence.dy() {
        return Err(InvalidGrid);
    }
    if p.shear_modulus <= 0.0 {
        return Err(NonPositiveModulus);
    }
    if p.solver.eps <= 0.0 || p.solver.eps >= 1.0 || p.solver.maxcg == 0 || p.solver.maxin == 0 {
        return Err(InvalidSolverParams);
    }
    if p.friction <= 0.0 {
        return Err(InvalidFriction);
    }
    if p.normal_pressure
        .iter()
        .zip(p.in_contact)
        .any(|(&pn, &inside)| inside && pn <= 0.0)
    {
        return Err(InvalidPressure);
    }
    Ok(())
}

// 内部场只存固定接触集 C，依全网格下标递增。所有外部单元的场恒为零。
pub(super) struct Site {
    pub index: usize,
    offset: usize,
    pub xy: Pair,
    pub pn: f64,
    pub bound: f64,
}

pub(super) struct Kernel<'a> {
    pub sites: Vec<Site>,
    pub npot: usize,
    pub my: usize,
    pub modulus: f64,
    pub self_terms: Pair,
    matrix: &'a InfluenceMatrix,
    center: usize,
    inverse_modulus: f64,
}

impl<'a> Kernel<'a> {
    pub fn new(p: &ShiftProblem<'a>) -> Result<Self, TangentialError> {
        let m = p.influence;
        for k in 1..=2 {
            for l in 1..=3 {
                if m.block(k, l).iter().any(|v| !v.is_finite()) {
                    return Err(TangentialError::NonFiniteInput);
                }
            }
        }
        let self_terms = [m.get(0, 0, 1, 1), m.get(0, 0, 2, 2)];
        let cross = m.get(0, 0, 1, 2).abs().max(m.get(0, 0, 2, 1).abs());
        if cross > f64::from(1e-8_f32) * self_terms[0].min(self_terms[1]) {
            return Err(TangentialError::NonDiagonalSelfTerm);
        }
        let stride = 2 * m.mx();
        let sites = p
            .in_contact
            .iter()
            .enumerate()
            .filter(|(_, inside)| **inside)
            .map(|(i, _)| {
                let (ix, iy) = (i % p.grid.mx, i / p.grid.mx);
                Site {
                    index: i,
                    offset: ix + stride * iy,
                    xy: [p.x0 + ix as f64 * p.grid.dx, p.y0 + iy as f64 * p.grid.dy],
                    pn: p.normal_pressure[i],
                    bound: p.friction * p.normal_pressure[i],
                }
            })
            .collect();
        Ok(Self {
            sites,
            npot: p.in_contact.len(),
            my: p.grid.my,
            modulus: p.shear_modulus,
            self_terms,
            matrix: m,
            center: m.mx() + stride * m.my(),
            inverse_modulus: 1.0 / p.shear_modulus,
        })
    }

    // T(v)，对应 m_aijpj.f90 的 VecAijPj(AllInt,ikTANG,jkTANG)。
    pub fn apply(&self, input: &[Pair], out: &mut [Pair]) {
        let m = self.matrix;
        let (xx, xy, yx, yy) = (m.block(1, 1), m.block(1, 2), m.block(2, 1), m.block(2, 2));
        for (target, out) in self.sites.iter().zip(out) {
            let base = self.center + target.offset;
            let (mut x, mut y) = (0.0, 0.0);
            for (source, &[px, py]) in self.sites.iter().zip(input) {
                let d = base - source.offset;
                x += xx[d] * px + xy[d] * py;
                y += yx[d] * px + yy[d] * py;
            }
            *out = [x * self.inverse_modulus, y * self.inverse_modulus];
        }
    }

    // m_solvpt.f90:1527–1528 分别应用两个对角逆核；与 T(v) 使用同一偏移和 G。
    pub fn precondition(&self, m: &InfluenceMatrix, input: &[Pair], out: &mut [Pair]) {
        let (xx, yy) = (m.block(1, 1), m.block(2, 2));
        for (target, out) in self.sites.iter().zip(out) {
            let base = self.center + target.offset;
            let (mut x, mut y) = (0.0, 0.0);
            for (source, &[rx, ry]) in self.sites.iter().zip(input) {
                let d = base - source.offset;
                x += xx[d] * rx;
                y += yy[d] * ry;
            }
            *out = [x * self.inverse_modulus, y * self.inverse_modulus];
        }
    }

    // wsrig + usn，m_sdis.f90:556–579、m_stang.f90:829–928。
    pub fn rhs(&self, p: &ShiftProblem<'_>) -> Vec<Pair> {
        let (xz, yz) = (self.matrix.block(1, 3), self.matrix.block(2, 3));
        let coupled = xz.iter().chain(yz).any(|&v| v != 0.0);
        self.sites
            .iter()
            .map(|s| {
                let [x, y] = s.xy;
                let rigid = [
                    (-y) * p.shift.cphi + p.shift.cksi,
                    x * p.shift.cphi + p.shift.ceta,
                ];
                if !coupled {
                    return rigid;
                }
                let base = self.center + s.offset;
                let (mut ux, mut uy) = (0.0, 0.0);
                for source in &self.sites {
                    let d = base - source.offset;
                    ux += xz[d] * source.pn;
                    uy += yz[d] * source.pn;
                }
                [
                    rigid[0] + ux * self.inverse_modulus,
                    rigid[1] + uy * self.inverse_modulus,
                ]
            })
            .collect()
    }

    // AijPj1：areas 对每行取首末接触单元并各向外扩一个，空行也沿用同一规则。
    // m_gridfunc.f90:580–637、m_aijpj.f90:139–164,235–237、m_stang.f90:467–472。
    pub fn unit_displacement(&self, p: &ShiftProblem<'_>) -> Pair {
        let mx = p.grid.mx;
        let cx = (mx / 2).saturating_sub(1);
        let cy = (p.grid.my / 2).saturating_sub(1);
        let mut total = [0.0; 2];
        for (iy, row) in p.in_contact.chunks_exact(mx).enumerate() {
            let first = row.iter().position(|&c| c).unwrap_or(mx - 1);
            let end = row
                .iter()
                .rposition(|&c| c)
                .map_or(0, |i| (i + 1).min(mx - 1));
            let mut sum = [0.0; 2];
            for ix in first.saturating_sub(1)..=end {
                let (dx, dy) = (cx as isize - ix as isize, cy as isize - iy as isize);
                sum[0] += self.matrix.get(dx, dy, 1, 1);
                sum[1] += self.matrix.get(dx, dy, 2, 2);
            }
            total[0] += sum[0];
            total[1] += sum[1];
        }
        [
            total[0] * self.inverse_modulus,
            total[1] * self.inverse_modulus,
        ]
    }
}

pub(super) fn scalar(a: Pair, b: Pair) -> f64 {
    a[0] * b[0] + a[1] * b[1]
}
pub(super) fn length(a: Pair) -> f64 {
    scalar(a, a).sqrt()
}

// gf3_dot(AllElm) 分别累加两个分量，再相加（m_gridfunc.f90:1374–1400）。
pub(super) fn dot(a: &[Pair], b: &[Pair]) -> f64 {
    let (mut x, mut y) = (0.0, 0.0);
    for (a, b) in a.iter().zip(b) {
        x += a[0] * b[0];
        y += a[1] * b[1];
    }
    x + y
}

pub(super) fn rms(a: &[Pair], npot: usize) -> f64 {
    (dot(a, a) / (2 * npot) as f64).sqrt()
}
