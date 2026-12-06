//! 零填充卷积的二维实数 FFT。偶、奇 x 样本组成一个复数，利用共轭对称性
//! 只保存 0..=nx/2 的频率。逆变换在解包时恢复空间幅值。

use super::batched::Axis;
use super::mixed::{buffer, roots};
use super::{Complex64 as C, FftError};

pub(crate) struct RealPlan {
    hx: usize,
    ny: usize,
    x: Axis,
    y: Axis,
    split: Vec<C>,
    packed: Vec<C>,
    transposed: Vec<C>,
}

impl RealPlan {
    pub(crate) fn new(nx: usize, ny: usize) -> Result<Self, FftError> {
        let hx = nx / 2;
        let len = hx.checked_mul(ny).ok_or(FftError::WorkspaceTooLarge)?;
        let mut split = roots(nx, false)?;
        split.truncate(hx + 1);
        // 偶奇分解使用 −i·W(k)。
        for z in &mut split {
            *z = C::new(z.im, -z.re);
        }
        Ok(Self {
            hx,
            ny,
            x: Axis::new(hx)?,
            y: Axis::new(ny)?,
            split,
            packed: buffer(len)?,
            transposed: buffer(len)?,
        })
    }

    fn transform<const INVERSE: bool>(&mut self) {
        self.x
            .transform::<INVERSE>(&self.packed, &mut self.transposed, self.ny);
        self.y
            .transform::<INVERSE>(&self.transposed, &mut self.packed, self.hx);
    }

    pub(crate) fn forward(&mut self, space: &[f64], spectrum: &mut [C]) {
        for (z, &[even, odd]) in self.packed.iter_mut().zip(space.as_chunks::<2>().0) {
            *z = C::new(even, odd);
        }
        self.transform::<false>();
        let hx = self.hx;
        for (ky, out) in spectrum.chunks_exact_mut(hx + 1).enumerate() {
            let mirror = if ky == 0 { 0 } else { self.ny - ky };
            let row = &self.packed[ky * hx..(ky + 1) * hx];
            let other = &self.packed[mirror * hx..(mirror + 1) * hx];
            let a = row[0];
            let b = C::new(other[0].re, -other[0].im);
            let even = (a + b) * 0.5;
            let odd = self.split[0] * (a - b) * 0.5;
            out[0] = even + odd;
            out[hx] = even - odd;
            for k in 1..hx {
                let a = row[k];
                let z = other[hx - k];
                let b = C::new(z.re, -z.im);
                out[k] = ((a + b) + self.split[k] * (a - b)) * 0.5;
            }
        }
    }

    pub(crate) fn inverse(&mut self, spectrum: &[C], space: &mut [f64]) {
        let hx = self.hx;
        let scale = 0.5 / self.packed.len() as f64;
        for (ky, out) in self.packed.chunks_exact_mut(hx).enumerate() {
            let mirror = if ky == 0 { 0 } else { self.ny - ky };
            let row = &spectrum[ky * (hx + 1)..(ky + 1) * (hx + 1)];
            let other = &spectrum[mirror * (hx + 1)..(mirror + 1) * (hx + 1)];
            for (k, p) in out.iter_mut().enumerate() {
                let a = row[k];
                let z = other[hx - k];
                let b = C::new(z.re, -z.im);
                let w = self.split[k];
                *p = ((a + b) + C::new(w.re, -w.im) * (a - b)) * scale;
            }
        }
        self.transform::<true>();
        for (z, pair) in self.packed.iter().zip(space.as_chunks_mut::<2>().0) {
            *pair = [z.re, z.im];
        }
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::fft::fft2;

    #[test]
    fn real_half_spectrum_matches_the_complex_transform_and_recovers_amplitudes() {
        for (nx, ny) in [(2, 2), (2, 10), (6, 10), (20, 12), (32, 18)] {
            let values: Vec<_> = (0..nx * ny).map(|i| (0.37 * i as f64).sin()).collect();
            let mut reference: Vec<_> = values.iter().map(|&v| C::new(v, 0.0)).collect();
            fft2(&mut reference, nx, ny).unwrap();
            let mut plan = RealPlan::new(nx, ny).unwrap();
            let mut half = vec![C::default(); (1 + nx / 2) * ny];
            plan.forward(&values, &mut half);
            let tol = 8.0 * ((nx * ny) as f64).log2() * f64::EPSILON;
            for (actual, row) in half
                .chunks_exact(1 + nx / 2)
                .zip(reference.chunks_exact(nx))
            {
                for (&a, &b) in actual.iter().zip(row) {
                    assert!((a.re - b.re).hypot(a.im - b.im) <= tol * (nx * ny) as f64);
                }
            }
            let mut recovered = vec![0.0; nx * ny];
            plan.inverse(&half, &mut recovered);
            assert!(values
                .iter()
                .zip(recovered)
                .all(|(a, b)| (a - b).abs() <= tol));
        }
    }
}
