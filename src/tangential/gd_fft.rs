//! GDsteady 的面力差卷积。源含尾缘接触区之外的一列，不能只装载接触单元。
//! 对应 m_aijpj.f90 的 AllInt 和 gdsteady.f90 的 VecAijPj。
use super::{operators::Kernel, Pair, SteadyRollingProblem, TangentialError};
use crate::influence::{InfluenceError, Spectrum, Window, Workspace};

pub(crate) struct GdFft {
    work: Workspace,
    planes: [[Spectrum; 2]; 2],
    sources: Vec<(usize, usize)>,
    targets: Vec<(usize, usize)>,
    inv_g: f64,
}

impl GdFft {
    // 上层保证一个缓存槽只属于一个网格和一套材料。接触集可在每次调用时改变。
    pub(super) fn prepare(
        slot: &mut Option<Self>,
        p: &SteadyRollingProblem<'_>,
        kernel: &Kernel<'_>,
    ) -> Result<(), TangentialError> {
        let grid = p.grid;
        let window = Window::enclosing(grid.mx, grid.my, kernel.sites.iter().map(|s| s.index))
            .ok_or(TangentialError::InvalidGrid)?;
        let shape = window.shape();
        if slot.as_ref().is_none_or(|f| f.work.shape != shape) {
            *slot = Some(Self::new(p, shape).map_err(|_| TangentialError::InvalidGrid)?);
        }
        let fft = slot.as_mut().unwrap();
        fft.sources.clear();
        fft.targets.clear();
        for (j, row) in kernel.rows.iter().enumerate() {
            // 极窄的空行可能也有展开下标，但其面力差恒为零。
            if !p.in_contact[j * grid.mx..(j + 1) * grid.mx]
                .iter()
                .any(|&v| v)
            {
                continue;
            }
            for x in row.clone() {
                let i = j * grid.mx + x;
                fft.sources.push((i, window.offset(i, shape.0)));
            }
        }
        fft.targets.extend(
            kernel
                .sites
                .iter()
                .map(|s| (s.index, window.offset(s.index, shape.0))),
        );
        Ok(())
    }

    fn new(p: &SteadyRollingProblem<'_>, shape: (usize, usize)) -> Result<Self, InfluenceError> {
        let mut work = Workspace::new(shape, 2)?;
        let dims = (p.grid.mx, p.grid.my);
        let m = p.influence;
        let quantum = work.shared_quantum(
            [(1, 1), (1, 2), (2, 1), (2, 2)]
                .into_iter()
                .flat_map(|(k, l)| m.block(k, l).iter().copied()),
        );
        let mut plane = |k, l| work.spectrum_at_scale(m, k, l, dims, quantum);
        let planes = [[plane(1, 1)?, plane(1, 2)?], [plane(2, 1)?, plane(2, 2)?]];
        Ok(Self {
            work,
            planes,
            sources: Vec::new(),
            targets: Vec::new(),
            inv_g: 1. / p.shear_modulus,
        })
    }

    pub(super) fn apply(&mut self, input: &[Pair], out: &mut [Pair]) {
        let scale = self
            .work
            .shared_quantum(self.sources.iter().flat_map(|&(i, _)| input[i]));
        for l in [0, 1] {
            self.work.load_at_scale(
                l,
                self.sources
                    .iter()
                    .map(|&(i, offset)| (offset, input[i][l])),
                scale,
            );
        }
        for (k, row) in self.planes.iter().enumerate() {
            self.work.evaluate(
                &[(&row[0], 0), (&row[1], 1)],
                self.targets.iter().map(|&(_, offset)| offset),
            );
            for &(i, offset) in &self.targets {
                self.work.store(offset, self.inv_g, &mut out[i][k], false);
            }
        }
    }
}
