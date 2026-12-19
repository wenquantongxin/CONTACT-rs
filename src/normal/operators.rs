use super::spectral::NormalFft;
use super::{NormalControl, NormalError, NormalProblem};
use crate::influence::{Convolution, InfluenceMatrix};

pub(super) fn validate(problem: &NormalProblem<'_>) -> Result<(), NormalError> {
    let grid = problem.grid;
    let load = match problem.control {
        NormalControl::Penetration(pen) => pen,
        NormalControl::Force(force) => force,
    };
    let scalars = [
        grid.dx,
        grid.dy,
        problem.shear_modulus,
        problem.solver.eps,
        load,
    ];
    if scalars.iter().any(|v| !v.is_finite())
        || problem.h.iter().any(|v| !v.is_finite())
        || problem
            .initial
            .is_some_and(|s| s.pressure.iter().any(|v| !v.is_finite()))
    {
        return Err(NormalError::NonFiniteInput);
    }
    if grid.mx == 0 || grid.my == 0 || grid.dx <= 0.0 || grid.dy <= 0.0 {
        return Err(NormalError::InvalidGrid);
    }
    let count = grid
        .mx
        .checked_mul(grid.my)
        .ok_or(NormalError::InvalidGrid)?;
    if problem.h.len() != count
        || problem
            .initial
            .is_some_and(|s| s.in_contact.len() != count || s.pressure.len() != count)
    {
        return Err(NormalError::LengthMismatch);
    }
    if grid.mx > problem.influence.mx() || grid.my > problem.influence.my() {
        return Err(NormalError::InfluenceGridTooSmall);
    }
    if grid.dx != problem.influence.dx() || grid.dy != problem.influence.dy() {
        return Err(NormalError::InvalidGrid);
    }
    if problem.shear_modulus <= 0.0 {
        return Err(NormalError::NonPositiveModulus);
    }
    if problem.solver.maxcg == 0 || problem.solver.eps <= 0.0 || problem.solver.eps >= 1.0 {
        return Err(NormalError::InvalidSolverParams);
    }
    if matches!(problem.control, NormalControl::Force(force) if force <= 0.0) {
        return Err(NormalError::NonPositiveForce);
    }
    Ok(())
}

/// 固定影响系数上的直接求和下标和两类 FFT 频谱。
#[derive(Default)]
pub(super) struct ConvolutionWorkspace {
    offsets: Vec<usize>,
    fft: Option<NormalFft>,
}

/// 法向平移卷积，对应 `m_aijpj.f90:194–209,235–237,426–448`。
pub(super) struct NormalConvolution<'a> {
    matrix: &'a InfluenceMatrix,
    fft: Option<&'a mut NormalFft>,
    center: usize,
    offsets: &'a [usize],
    inverse_modulus: f64,
}

impl<'a> NormalConvolution<'a> {
    pub(super) fn new(
        problem: &NormalProblem<'a>,
        work: &'a mut ConvolutionWorkspace,
    ) -> Result<Self, NormalError> {
        let matrix = problem.influence;
        let grid = problem.grid;
        let stride = 2 * matrix.mx();
        let coefficients = matrix.normal_block();
        let center = matrix.mx() + stride * matrix.my();
        if work.offsets.is_empty() {
            // 只检验当前计算网格能访问的法向偏移。切向耦合的原点奇异与本问题无关。
            let left = matrix.mx() - (grid.mx - 1);
            for y in matrix.my() - (grid.my - 1)..matrix.my() + grid.my {
                let start = y * stride + left;
                if coefficients[start..start + 2 * grid.mx - 1]
                    .iter()
                    .any(|v| !v.is_finite())
                {
                    return Err(NormalError::NonFiniteInput);
                }
            }
            work.offsets = (0..problem.h.len())
                .map(|i| (i / grid.mx) * stride + i % grid.mx)
                .collect();
        }
        let inverse_modulus = 1.0 / problem.shear_modulus;
        let fft = (problem.solver.convolution == Convolution::Fft).then(|| {
            work.fft
                .get_or_insert_with(|| NormalFft::new(grid.mx, grid.my, inverse_modulus))
        });
        Ok(Self {
            matrix,
            fft,
            center,
            offsets: &work.offsets,
            inverse_modulus,
        })
    }

    pub(super) fn apply(
        &mut self,
        targets: impl ExactSizeIterator<Item = usize> + Clone,
        input: &[f64],
        output: &mut [f64],
    ) -> Result<(), NormalError> {
        self.apply_matrix(self.matrix, false, targets, input, output)
    }

    pub(super) fn apply_matrix(
        &mut self,
        matrix: &InfluenceMatrix,
        inverse: bool,
        targets: impl ExactSizeIterator<Item = usize> + Clone,
        input: &[f64],
        output: &mut [f64],
    ) -> Result<(), NormalError> {
        if let Some(fft) = &mut self.fft {
            return fft.apply(matrix, inverse, targets, input, output);
        }
        let coefficients = matrix.normal_block();
        for i in targets.clone() {
            output[i] = 0.0;
        }
        // 各目标单元按源单元 j 递增累加，系数下标为中心加上 (ix−jx, iy−jy)。
        for (&source, &value) in self.offsets.iter().zip(input) {
            if value != 0.0 {
                let base = self.center - source;
                for i in targets.clone() {
                    output[i] += coefficients[base + self.offsets[i]] * value;
                }
            }
        }
        for i in targets {
            output[i] *= self.inverse_modulus;
        }
        Ok(())
    }
}

pub(super) fn dot(active: &[usize], left: &[f64], right: &[f64]) -> f64 {
    let mut sum = 0.0;
    for &i in active {
        sum += left[i] * right[i];
    }
    sum
}

pub(super) fn rms(active: &[usize], values: &[f64]) -> f64 {
    (dot(active, values, values) / active.len().max(1) as f64).sqrt()
}

// 返回投影前的均值。Fortran 的 gf3_proj_avg 对空集使用分母 1。
pub(super) fn project_mean(active: &[usize], values: &mut [f64]) -> f64 {
    let mut sum = 0.0;
    for &i in active {
        sum += values[i];
    }
    let mean = sum / f64::from(active.len().max(1) as f32);
    for &i in active {
        values[i] -= mean;
    }
    mean
}
