use super::spectral::ShiftFft;
use super::{Pair, ShiftProblem, SteadyRollingProblem, TangentialError};
use crate::influence::InfluenceMatrix;
use crate::normal::UniformGrid;
use std::ops::Range;

pub(super) struct ContactData<'a> {
    pub grid: UniformGrid,
    pub x0: f64,
    pub y0: f64,
    pub influence: &'a InfluenceMatrix,
    pub shear_modulus: f64,
    pub normal_pressure: &'a [f64],
    pub in_contact: &'a [bool],
    pub friction: f64,
}

impl<'a> From<&ShiftProblem<'a>> for ContactData<'a> {
    fn from(p: &ShiftProblem<'a>) -> Self {
        Self {
            grid: p.grid,
            x0: p.x0,
            y0: p.y0,
            influence: p.influence,
            shear_modulus: p.shear_modulus,
            normal_pressure: p.normal_pressure,
            in_contact: p.in_contact,
            friction: p.friction,
        }
    }
}

impl<'a> From<&SteadyRollingProblem<'a>> for ContactData<'a> {
    fn from(p: &SteadyRollingProblem<'a>) -> Self {
        Self {
            grid: p.grid,
            x0: p.x0,
            y0: p.y0,
            influence: p.influence,
            shear_modulus: p.shear_modulus,
            normal_pressure: p.normal_pressure,
            in_contact: p.in_contact,
            friction: p.friction,
        }
    }
}

pub(super) fn validate(
    p: &ContactData<'_>,
    motion: [f64; 3],
    max_inner: usize,
    max_outer: usize,
    eps: f64,
) -> Result<(), TangentialError> {
    use TangentialError::*;
    let g = p.grid;
    let scalars = [
        g.dx,
        g.dy,
        p.x0,
        p.y0,
        motion[0],
        motion[1],
        motion[2],
        p.shear_modulus,
        p.friction,
        eps,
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
    if eps <= 0.0 || eps >= 1.0 || max_inner == 0 || max_outer == 0 {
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

// 固定接触集 C 中的单元依全网格下标递增。外部单元的面力恒为零。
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
    mx: usize,
    pub(super) rows: Vec<Range<usize>>,
    pub modulus: f64,
    pub self_terms: Pair,
    pub fft: Option<ShiftFft>,
    matrix: &'a InfluenceMatrix,
    pub(super) center: usize,
    inverse_modulus: f64,
}

impl<'a> Kernel<'a> {
    pub fn new(p: &ContactData<'a>) -> Result<Self, TangentialError> {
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
            mx: p.grid.mx,
            rows: p
                .in_contact
                .chunks_exact(p.grid.mx)
                .map(expanded_row)
                .collect(),
            modulus: p.shear_modulus,
            self_terms,
            fft: None,
            matrix: m,
            center: m.mx() + stride * m.my(),
            inverse_modulus: 1.0 / p.shear_modulus,
        })
    }

    // T(v)，对应 m_aijpj.f90 的 VecAijPj(AllInt,ikTANG,jkTANG)。
    pub fn apply(&mut self, input: &[Pair], out: &mut [Pair]) {
        if let Some(fft) = &mut self.fft {
            fft.apply(input, out, false);
            return;
        }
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
    pub fn precondition(&mut self, m: &InfluenceMatrix, input: &[Pair], out: &mut [Pair]) {
        if let Some(fft) = &mut self.fft {
            fft.apply(input, out, true);
            return;
        }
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
    pub fn rhs(&mut self, p: &ShiftProblem<'_>) -> Vec<Pair> {
        let mut rhs: Vec<_> = self
            .sites
            .iter()
            .map(|s| {
                let [x, y] = s.xy;
                [
                    (-y) * p.shift.cphi + p.shift.cksi,
                    x * p.shift.cphi + p.shift.ceta,
                ]
            })
            .collect();
        if let Some(fft) = &mut self.fft {
            fft.add_normal_displacement(&self.sites, &mut rhs);
            return rhs;
        }
        let (xz, yz) = (self.matrix.block(1, 3), self.matrix.block(2, 3));
        if xz.iter().chain(yz).any(|&v| v != 0.0) {
            for (s, w) in self.sites.iter().zip(&mut rhs) {
                let base = self.center + s.offset;
                let (mut ux, mut uy) = (0.0, 0.0);
                for source in &self.sites {
                    let d = base - source.offset;
                    ux += xz[d] * source.pn;
                    uy += yz[d] * source.pn;
                }
                w[0] += ux * self.inverse_modulus;
                w[1] += uy * self.inverse_modulus;
            }
        }
        rhs
    }

    // AijPj1：areas 对每行取首末接触单元并各向外扩一个，空行也沿用同一规则。
    // m_gridfunc.f90:580–637、m_aijpj.f90:139–164,235–237、m_stang.f90:467–472。
    pub fn unit_displacement(&self) -> Pair {
        let cx = (self.mx / 2).saturating_sub(1);
        let cy = (self.my / 2).saturating_sub(1);
        let mut total = [0.0; 2];
        for (iy, row) in self.rows.iter().enumerate() {
            let mut sum = [0.0; 2];
            for ix in row.clone() {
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
    // 滚动的 AijPj（m_aijpj.f90:157–201,235–237）。两个输出分量各自按 jy、l、jx 累加；
    // dp 取自完整网格，尾缘外的单元也可能有非零面力差。
    pub fn difference_displacement(&self, target: &Site, field: &[Pair]) -> Pair {
        self.rolling_displacement(target, field, self.rolling_planes())
    }

    pub fn rolling_planes(&self) -> Planes<'a> {
        let m = self.matrix;
        [m.block(1, 1), m.block(2, 1), m.block(1, 2), m.block(2, 2)]
    }

    // SteadyGS 用 cs 和 dp，ConvexGS 用 csv 和 p。两套系数的尺寸和布局相同。
    pub fn rolling_displacement(
        &self,
        target: &Site,
        field: &[Pair],
        [xx, yx, xy, yy]: Planes<'_>,
    ) -> Pair {
        let m = self.matrix;
        let planes = [(xx, yx), (xy, yy)];
        let mut total = [0.0; 2];
        for (jy, row) in self.rows.iter().enumerate() {
            if row.is_empty() {
                continue;
            }
            let base = self.center + target.offset - jy * (2 * m.mx());
            let end = base - row.start + 1;
            let coeffs = end - row.len()..end;
            let values = &field[jy * self.mx + row.start..jy * self.mx + row.end];
            for (l, (x, y)) in planes.iter().enumerate() {
                let mut sum = [0.0; 2];
                for ((v, cx), cy) in values
                    .iter()
                    .zip(x[coeffs.clone()].iter().rev())
                    .zip(y[coeffs.clone()].iter().rev())
                {
                    sum[0] += cx * v[l];
                    sum[1] += cy * v[l];
                }
                total[0] += sum[0];
                total[1] += sum[1];
            }
        }
        [
            total[0] * self.inverse_modulus,
            total[1] * self.inverse_modulus,
        ]
    }
}

fn expanded_row(row: &[bool]) -> Range<usize> {
    let first = row.iter().position(|&c| c).unwrap_or(row.len() - 1);
    let end = row
        .iter()
        .rposition(|&c| c)
        .map_or(1, |i| (i + 2).min(row.len()));
    first.saturating_sub(1)..end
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

mod steady;
pub(super) use steady::{Planes, RollingRows};
