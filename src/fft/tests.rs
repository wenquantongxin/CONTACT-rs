use super::*;
use std::f64::consts::TAU;

const LENGTHS: &[usize] = &[1, 2, 3, 4, 5, 7, 12, 25, 30, 41, 49, 77, 82, 97, 128, 210];

fn norm(z: Complex64) -> f64 {
    z.re.hypot(z.im)
}

fn samples(n: usize) -> Vec<Complex64> {
    let mut state = n as u64 + 27;
    let mut next = || {
        state = state.wrapping_mul(6364136223846793005).wrapping_add(1);
        (state >> 11) as f64 * (2.0 / (1_u64 << 53) as f64) - 1.0
    };
    (0..n).map(|_| Complex64::new(next(), next())).collect()
}

// 按定义逐个频率求和，先将相位化到一周之内。与 FFT 的根表和蝶形独立。
fn phase(k: usize, n: usize, inverse: bool) -> Complex64 {
    let angle = TAU * ((k % n) as f64 / n as f64);
    let (s, c) = angle.sin_cos();
    Complex64::new(c, if inverse { s } else { -s })
}

fn direct(data: &[Complex64], k: usize, inverse: bool) -> Complex64 {
    let mut sum = Complex64::default();
    for (j, &x) in data.iter().enumerate() {
        sum = sum + x * phase(j * k, data.len(), inverse);
    }
    sum
}

#[test]
fn mixed_radices_and_primes_match_direct_dft_and_round_trip() {
    for &n in LENGTHS {
        let x = samples(n);
        let relative = 8.0 * (n as f64).log2() * f64::EPSILON;
        let one_norm: f64 = x.iter().copied().map(norm).sum();
        let inf_norm = x.iter().copied().map(norm).fold(0.0, f64::max);
        for inverse in [false, true] {
            let mut data = x.clone();
            if inverse {
                ifft(&mut data)
            } else {
                fft(&mut data)
            }
            .unwrap();
            let diff = data
                .iter()
                .enumerate()
                .map(|(k, &y)| norm(y - direct(&x, k, inverse)))
                .fold(0.0, f64::max);
            assert!(
                diff <= relative * one_norm,
                "n={n} inverse={inverse} diff={diff:e}"
            );
        }
        let mut data = x.clone();
        fft(&mut data).unwrap();
        let energy = |v: &[Complex64]| v.iter().map(|z| z.re * z.re + z.im * z.im).sum::<f64>();
        let target = n as f64 * energy(&x);
        assert!(
            (energy(&data) - target).abs() <= relative * target,
            "Parseval n={n}"
        );
        ifft(&mut data).unwrap();
        let diff = data
            .iter()
            .zip(&x)
            .map(|(&y, &z)| norm(y * (1.0 / n as f64) - z))
            .fold(0.0, f64::max);
        assert!(
            diff <= relative * inf_norm,
            "round trip n={n} diff={diff:e}"
        );
    }
}

#[test]
fn shifted_impulse_and_constant_have_the_expected_spectra() {
    for &n in LENGTHS {
        let value = Complex64::new(1.25, -0.5);
        let j = n / 3;
        let mut impulse = vec![Complex64::default(); n];
        impulse[j] = value;
        let mut constant = vec![value; n];
        fft(&mut impulse).unwrap();
        fft(&mut constant).unwrap();
        let tol = 8.0 * (n as f64).log2() * f64::EPSILON * norm(value);
        for k in 0..n {
            let expected = if k == 0 {
                value * n as f64
            } else {
                Complex64::default()
            };
            assert!(norm(constant[k] - expected) <= tol * n as f64);
            assert!(norm(impulse[k] - value * phase(j * k, n, false)) <= tol);
        }
    }
}

#[test]
fn rectangular_transforms_match_a_two_dimensional_dft() {
    for (nx, ny) in [(1, 7), (5, 1), (3, 5), (4, 7), (7, 11)] {
        let n = nx * ny;
        let x = samples(n);
        let mut data = x.clone();
        fft2(&mut data, nx, ny).unwrap();
        let relative = 8.0 * (n as f64).log2() * f64::EPSILON;
        let tol = relative * x.iter().copied().map(norm).sum::<f64>();
        for ky in 0..ny {
            for kx in 0..nx {
                let mut expected = Complex64::default();
                for (j, &z) in x.iter().enumerate() {
                    let k = kx * (j % nx) * ny + ky * (j / nx) * nx;
                    expected = expected + z * phase(k, n, false);
                }
                assert!(norm(data[kx + nx * ky] - expected) <= tol);
            }
        }
        ifft2(&mut data, nx, ny).unwrap();
        let peak = x.iter().copied().map(norm).fold(0.0, f64::max);
        for (&got, want) in data.iter().zip(x) {
            assert!(norm(got * (1.0 / n as f64) - want) <= relative * peak);
        }
    }
}

#[test]
fn invalid_shapes_leave_the_input_intact() {
    assert_eq!(fft(&mut []), Err(FftError::InvalidShape));
    let x = samples(6);
    for (nx, ny) in [(0, 6), (6, 0), (2, 4), (usize::MAX, 2)] {
        let mut data = x.clone();
        assert_eq!(ifft2(&mut data, nx, ny), Err(FftError::InvalidShape));
        assert_eq!(data, x);
    }
}
