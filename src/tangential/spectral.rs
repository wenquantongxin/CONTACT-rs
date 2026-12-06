use super::operators::Site;
use super::{Pair, ShiftProblem};
use crate::influence::{InfluenceError, InfluenceMatrix, Spectrum, Window, Workspace};

// TangCG 的接触集 C 固定。两个切向输出共享源频谱，整数主项与余项各自逆变换。
pub(super) struct ShiftFft {
    work: Workspace,
    offsets: Vec<usize>,
    inv_g: f64,
    elastic: [[Spectrum; 2]; 2],
    preconditioner: Option<[Spectrum; 2]>,
    coupling: Option<[Spectrum; 2]>,
}

impl ShiftFft {
    pub fn new(
        p: &ShiftProblem<'_>,
        sites: &[Site],
        prec: Option<&InfluenceMatrix>,
    ) -> Result<Self, InfluenceError> {
        let grid = (p.grid.mx, p.grid.my);
        let window = Window::enclosing(grid.0, grid.1, sites.iter().map(|s| s.index)).unwrap();
        let shape = window.shape();
        let mut work = Workspace::new(shape, 2)?;
        let mut offsets = Vec::new();
        offsets
            .try_reserve_exact(sites.len())
            .map_err(|_| InfluenceError::GridTooLarge)?;
        offsets.extend(sites.iter().map(|s| window.offset(s.index, shape.0)));
        let m = p.influence;
        let scale = work.shared_quantum(
            [(1, 1), (1, 2), (2, 1), (2, 2)]
                .into_iter()
                .flat_map(|(k, l)| m.block(k, l).iter().copied()),
        );
        let elastic = [
            [
                work.spectrum_at_scale(m, 1, 1, grid, scale)?,
                work.spectrum_at_scale(m, 1, 2, grid, scale)?,
            ],
            [
                work.spectrum_at_scale(m, 2, 1, grid, scale)?,
                work.spectrum_at_scale(m, 2, 2, grid, scale)?,
            ],
        ];
        let preconditioner = match prec {
            Some(m) => Some([work.spectrum(m, 1, 1, grid)?, work.spectrum(m, 2, 2, grid)?]),
            None => None,
        };
        let coupling = if m.block(1, 3).iter().chain(m.block(2, 3)).any(|&v| v != 0.0) {
            Some([work.spectrum(m, 1, 3, grid)?, work.spectrum(m, 2, 3, grid)?])
        } else {
            None
        };
        Ok(Self {
            work,
            offsets,
            inv_g: 1.0 / p.shear_modulus,
            elastic,
            preconditioner,
            coupling,
        })
    }

    pub fn apply(&mut self, input: &[Pair], out: &mut [Pair], inverse: bool) {
        let scale = if inverse {
            0.0
        } else {
            self.work.shared_quantum(input.iter().flatten().copied())
        };
        for l in 0..2 {
            self.work.load_at_scale(
                l,
                self.offsets.iter().copied().zip(input.iter().map(|v| v[l])),
                scale,
            );
        }
        for (k, row) in self.elastic.iter().enumerate() {
            if inverse {
                self.work.evaluate(
                    &[(&self.preconditioner.as_ref().unwrap()[k], k)],
                    self.offsets.iter().copied(),
                );
            } else {
                self.work
                    .evaluate(&[(&row[0], 0), (&row[1], 1)], self.offsets.iter().copied());
            }
            for (&i, out) in self.offsets.iter().zip(out.iter_mut()) {
                self.work.store(i, self.inv_g, &mut out[k], false);
            }
        }
    }

    pub fn add_normal_displacement(&mut self, sites: &[Site], rhs: &mut [Pair]) {
        let Some(planes) = &self.coupling else {
            return;
        };
        self.work.load(
            0,
            self.offsets.iter().copied().zip(sites.iter().map(|s| s.pn)),
        );
        for (k, plane) in planes.iter().enumerate() {
            self.work
                .evaluate(&[(plane, 0)], self.offsets.iter().copied());
            for (&i, out) in self.offsets.iter().zip(rhs.iter_mut()) {
                self.work.store(i, self.inv_g, &mut out[k], true);
            }
        }
    }
}
