use super::{operators::NormalConvolution, NormalError, NormalProblem};

/// 合并子接触斑的法向相互作用（m_solvpn.f90:935–997）。
#[derive(Clone, Copy, Debug)]
pub struct SubPatchInteraction<'a> {
    /// 逐单元的子斑编号，从 1 起；0 表示形状之外。
    pub label: &'a [usize],
    /// 源斑为行、目标斑为列的相互作用系数，主对角为 1。
    pub facsep: &'a [Vec<f64>],
}

pub(super) struct MatVec<'a> {
    pub elastic: NormalConvolution<'a>,
    weighted: Option<Weighted<'a>>,
}
struct Weighted<'a> {
    sub: SubPatchInteraction<'a>,
    source: Vec<f64>,
    displacement: Vec<f64>,
}

impl<'a> MatVec<'a> {
    pub fn new(
        problem: &NormalProblem<'a>,
        sub: Option<SubPatchInteraction<'a>>,
    ) -> Result<Self, NormalError> {
        let n = problem.h.len();
        let weighted = if let Some(sub) = sub {
            let count = sub.facsep.len();
            if sub.label.len() != n || count == 0 || sub.facsep.iter().any(|s| s.len() != count) {
                return Err(NormalError::LengthMismatch);
            }
            if sub.label.iter().any(|&v| v > count)
                || sub
                    .facsep
                    .iter()
                    .enumerate()
                    .any(|(i, row)| row[i] != 1. || row.iter().any(|x| !x.is_finite()))
            {
                return Err(NormalError::InvalidSubpatch);
            }
            Some(Weighted {
                sub,
                source: vec![0.; n],
                displacement: vec![0.; n],
            })
        } else {
            None
        };
        Ok(Self {
            elastic: NormalConvolution::new(problem)?,
            weighted,
        })
    }
    pub fn apply(
        &mut self,
        targets: impl ExactSizeIterator<Item = usize> + Clone,
        p: &[f64],
        out: &mut [f64],
    ) -> Result<(), NormalError> {
        let Some(w) = self.weighted.as_mut() else {
            return self.elastic.apply(targets, p, out);
        };
        for i in targets.clone() {
            out[i] = 0.;
        }
        for (ip, row) in w.sub.facsep.iter().enumerate() {
            for ((v, &label), &pressure) in w.source.iter_mut().zip(w.sub.label).zip(p) {
                *v = if label == ip + 1 { pressure } else { 0. };
            }
            self.elastic
                .apply(targets.clone(), &w.source, &mut w.displacement)?;
            for i in targets.clone() {
                let label = w.sub.label[i];
                out[i] += if label == 0 || label == ip + 1 {
                    w.displacement[i]
                } else {
                    row[label - 1] * w.displacement[i]
                };
            }
        }
        Ok(())
    }
}
