use super::{try_filled, InfluenceError, InfluenceMatrix};
use crate::fft::{fft2, ifft2, Complex64};

/// 在 2mx × 2my 的周期网格上构造法向影响系数的 FFT 预条件器
/// （`m_aijpj.f90:457–708` 的 `fft_makePrec`）。
/// (3,3) 平面保存 G² 倍的逆核，其余八个平面均为零。输出沿用输入的网格间距和相对下标。
/// 频谱的实部、虚部同时为零时返回 [`InfluenceError::SingularSpectrum`]。
/// 若变换、频域倒数或最终缩放产生非有限值，返回 [`InfluenceError::NonFinitePreconditioner`]。
pub fn fft_preconditioner(
    cs: &InfluenceMatrix,
    shear_modulus: f64,
) -> Result<InfluenceMatrix, InfluenceError> {
    diagonal_preconditioner(cs, shear_modulus, &[3])
}

/// 在 (1,1)、(2,2) 平面分别构造 G² 倍的周期逆核，其余七个平面为零。
/// 对应 `m_solvpt.f90:1432–1435` 的两次 `fft_makePrec`，错误契约同 [`fft_preconditioner`]。
pub fn fft_preconditioner_tangential(
    cs: &InfluenceMatrix,
    shear_modulus: f64,
) -> Result<InfluenceMatrix, InfluenceError> {
    diagonal_preconditioner(cs, shear_modulus, &[1, 2])
}

fn diagonal_preconditioner(
    cs: &InfluenceMatrix,
    shear_modulus: f64,
    axes: &[usize],
) -> Result<InfluenceMatrix, InfluenceError> {
    if !shear_modulus.is_finite()
        || axes
            .iter()
            .any(|&k| cs.block(k, k).iter().any(|v| !v.is_finite()))
    {
        return Err(InfluenceError::NonFiniteInput);
    }
    if shear_modulus <= 0.0 {
        return Err(InfluenceError::NonPositiveModulus);
    }
    let mut cf = try_filled(cs.cf.len(), 0.0)?;
    for &k in axes {
        let block = cs.block(k, k);
        let start = 4 * (k - 1) * block.len();
        inverse_block(
            block,
            2 * cs.mx,
            2 * cs.my,
            shear_modulus,
            &mut cf[start..start + block.len()],
        )?;
    }
    Ok(InfluenceMatrix {
        mx: cs.mx,
        my: cs.my,
        dx: cs.dx,
        dy: cs.dy,
        cf,
        plain_elastic: None,
    })
}

fn inverse_block(
    block: &[f64],
    nx: usize,
    ny: usize,
    shear_modulus: f64,
    out: &mut [f64],
) -> Result<(), InfluenceError> {
    // 每个平面都是 x 最快、零偏移位于 (mx,my) 的 Fortran 布局。
    let mut spectrum = try_filled(block.len(), Complex64::default())?;
    for (z, &value) in spectrum.iter_mut().zip(block) {
        z.re = value;
    }
    fft2(&mut spectrum, nx, ny).map_err(|_| InfluenceError::GridTooLarge)?;
    for z in &mut spectrum {
        let scale = z.re.abs().max(z.im.abs());
        if !z.re.is_finite() || !z.im.is_finite() {
            return Err(InfluenceError::NonFinitePreconditioner);
        }
        if scale == 0.0 {
            return Err(InfluenceError::SingularSpectrum);
        }
        // 先缩放再求模方，避免对极大或极小的非零频率直接平方。
        let (re, im) = (z.re / scale, z.im / scale);
        let squared = re * re + im * im;
        *z = Complex64::new((re / squared) / scale, (-im / squared) / scale);
    }
    ifft2(&mut spectrum, nx, ny).map_err(|_| InfluenceError::GridTooLarge)?;
    let inverse_len = 1.0 / block.len() as f64;
    for (out, z) in out.iter_mut().zip(spectrum) {
        *out = (z.re * inverse_len) * shear_modulus * shear_modulus;
        if !out.is_finite() || !z.im.is_finite() {
            return Err(InfluenceError::NonFinitePreconditioner);
        }
    }
    Ok(())
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::influence::{elastic_piecewise_constant, ElasticParams, GridSpec};

    fn centered_impulse(amplitude: f64) -> InfluenceMatrix {
        let mut cf = vec![0.0; 9 * 16];
        cf[8 * 16 + 2 + 4 * 2] = amplitude;
        InfluenceMatrix {
            mx: 2,
            my: 2,
            dx: 0.75,
            dy: 1.25,
            cf,
            plain_elastic: None,
        }
    }

    #[test]
    fn inverse_of_a_centered_impulse_retains_the_origin_and_modulus_scaling() {
        for (amplitude, modulus, expected) in
            [(4.0, 3.0, 2.25), (1e-200, 1e-100, 1.0), (1e200, 1e100, 1.0)]
        {
            let m = fft_preconditioner(&centered_impulse(amplitude), modulus).unwrap();
            for iy in -2..2 {
                for ix in -2..2 {
                    let want = if (ix, iy) == (0, 0) { expected } else { 0.0 };
                    assert!((m.get(ix, iy, 3, 3) - want).abs() <= 4.0 * f64::EPSILON * expected);
                }
            }
        }
    }

    #[test]
    fn inverse_of_a_shifted_kernel_satisfies_the_cyclic_convolution_identity() {
        let g = 3.25;
        let cs = elastic_piecewise_constant(
            ElasticParams { nu: 0.28, ak: 0.3 },
            GridSpec {
                mx: 3,
                my: 2,
                dx: 0.7,
                dy: 1.2,
                xshift: 0.13,
                yshift: -0.1,
            },
        )
        .unwrap();
        let m = fft_preconditioner(&cs, g).unwrap();
        assert_eq!(
            (m.mx(), m.my(), m.dx(), m.dy()),
            (cs.mx(), cs.my(), cs.dx(), cs.dy())
        );
        assert_ne!(cs.get(-1, 0, 3, 3), cs.get(1, 0, 3, 3));
        let (mx, my) = (cs.mx() as isize, cs.my() as isize);
        let wrap = |v: isize, half: isize| (v + half).rem_euclid(2 * half) - half;
        for iy in -my..my {
            for ix in -mx..mx {
                let mut value = 0.0;
                for jy in -my..my {
                    for jx in -mx..mx {
                        value += cs.get(jx, jy, 3, 3)
                            * m.get(wrap(ix - jx, mx), wrap(iy - jy, my), 3, 3);
                    }
                }
                let want = if (ix, iy) == (0, 0) { 1.0 } else { 0.0 };
                assert!((value / (g * g) - want).abs() < 2e-14, "lag=({ix},{iy})");
                for ik in 1..=3 {
                    for jk in 1..=3 {
                        if (ik, jk) != (3, 3) {
                            assert_eq!(m.get(ix, iy, ik, jk), 0.0);
                        }
                    }
                }
            }
        }
    }

    #[test]
    fn exact_zero_frequency_and_nonfinite_values_are_reported() {
        let mut m = centered_impulse(1.0);
        m.cf[8 * 16 + 1 + 4 * 2] = 1.0; // 两个相邻等强脉冲使 x 的奈奎斯特频率为零。
        assert_eq!(
            fft_preconditioner(&m, 1.0),
            Err(InfluenceError::SingularSpectrum)
        );
        assert_eq!(
            fft_preconditioner(&m, 0.0),
            Err(InfluenceError::NonPositiveModulus)
        );
        assert_eq!(
            fft_preconditioner(&m, f64::NAN),
            Err(InfluenceError::NonFiniteInput)
        );
        assert_eq!(
            fft_preconditioner(&centered_impulse(f64::INFINITY), 1.0),
            Err(InfluenceError::NonFiniteInput)
        );
        assert_eq!(
            fft_preconditioner(&centered_impulse(1.0), f64::MAX),
            Err(InfluenceError::NonFinitePreconditioner)
        );
    }

    #[test]
    fn two_tangential_inverse_planes_give_independent_unit_impulses() {
        let m = elastic_piecewise_constant(
            ElasticParams { nu: 0.33, ak: 0.1 },
            GridSpec {
                mx: 3,
                my: 2,
                dx: 0.75,
                dy: 1.2,
                xshift: 0.11,
                yshift: -0.09,
            },
        )
        .unwrap();
        let g = 3.25;
        let inv = fft_preconditioner_tangential(&m, g).unwrap();
        let wrap = |v: isize, half: isize| (v + half).rem_euclid(2 * half) - half;
        for y in -2..2 {
            for x in -3..3 {
                for k in [1, 2] {
                    let mut sum = 0.0;
                    for sy in -2..2 {
                        for sx in -3..3 {
                            sum += m.get(sx, sy, k, k)
                                * inv.get(wrap(x - sx, 3), wrap(y - sy, 2), k, k);
                        }
                    }
                    let want = if (x, y) == (0, 0) { 1.0 } else { 0.0 };
                    assert!((sum / (g * g) - want).abs() < 2e-14);
                }
                for ik in 1..=3 {
                    for jk in 1..=3 {
                        if ik != jk || ik == 3 {
                            assert_eq!(inv.get(x, y, ik, jk).to_bits(), 0);
                        }
                    }
                }
            }
        }
    }

    #[test]
    fn normal_inverse_keeps_its_exact_binary_coefficients() {
        // 2×2 周期网格。中心为 3，左邻为 -1，法向逆核的非零项恰为 3/8 和 1/8。
        let mut m = InfluenceMatrix {
            mx: 1,
            my: 1,
            dx: 1.0,
            dy: 1.0,
            cf: vec![0.0; 36],
            plain_elastic: None,
        };
        m.cf[34] = -1.0;
        m.cf[35] = 3.0;
        let inv = fft_preconditioner(&m, 1.0).unwrap();
        let mut expected = [0.0_f64; 36];
        expected[34] = 0.125;
        expected[35] = 0.375;
        assert!(inv
            .as_fortran_slice()
            .iter()
            .zip(expected)
            .all(|(a, b)| a.to_bits() == b.to_bits()));
    }
}
