use super::NormalError;
use crate::influence::{InfluenceError, InfluenceMatrix, Spectrum, Window, Workspace};

// AllElm 与 AllInt 在 NormCG 中交替出现。保留全网格和最近一次局部尺寸，
// 在原点平移但尺寸相同时复用同一频谱。
pub(super) struct NormalFft {
    grid: (usize, usize),
    full_shape: (usize, usize),
    inv_g: f64,
    full: Option<Cache>,
    local: Option<Cache>,
}

struct Cache {
    work: Workspace,
    elastic: Option<Spectrum>,
    inverse: Option<Spectrum>,
}

impl NormalFft {
    pub fn new(mx: usize, my: usize, inv_g: f64) -> Self {
        Self {
            grid: (mx, my),
            full_shape: Window::full(mx, my).shape(),
            inv_g,
            full: None,
            local: None,
        }
    }

    pub fn apply(
        &mut self,
        matrix: &InfluenceMatrix,
        inverse: bool,
        targets: impl ExactSizeIterator<Item = usize> + Clone,
        input: &[f64],
        out: &mut [f64],
    ) -> Result<(), NormalError> {
        let (mx, my) = self.grid;
        if targets.len() == 0 {
            return Ok(());
        }
        let window = if targets.len() == input.len() {
            Window::full(mx, my)
        } else {
            let sources = input
                .iter()
                .enumerate()
                .filter(|(_, v)| **v != 0.0)
                .map(|(i, _)| i);
            Window::enclosing(mx, my, targets.clone().chain(sources)).unwrap()
        };
        let shape = window.shape();
        let slot = if shape == self.full_shape {
            &mut self.full
        } else {
            &mut self.local
        };
        let error = |_: InfluenceError| NormalError::InvalidGrid;
        if !slot.as_ref().is_some_and(|c| c.work.shape == shape) {
            *slot = Some(Cache {
                work: Workspace::new(shape, 1).map_err(error)?,
                elastic: None,
                inverse: None,
            });
        }
        let cache = slot.as_mut().unwrap();
        let plane = if inverse {
            &mut cache.inverse
        } else {
            &mut cache.elastic
        };
        if plane.is_none() {
            *plane = Some(
                cache
                    .work
                    .spectrum(matrix, 3, 3, self.grid)
                    .map_err(error)?,
            );
        }
        cache.work.load(
            0,
            input
                .iter()
                .enumerate()
                .filter(|(_, v)| **v != 0.0)
                .map(|(i, &v)| (window.offset(i, shape.0), v)),
        );
        cache.work.evaluate(
            &[(plane.as_ref().unwrap(), 0)],
            targets.clone().map(|i| window.offset(i, shape.0)),
        );
        for i in targets {
            cache
                .work
                .store(window.offset(i, shape.0), self.inv_g, &mut out[i], false);
        }
        Ok(())
    }
}
