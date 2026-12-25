//! 自写 FFT 的验收：与独立编写的直接 DFT 对照（规格 specs/fft_precond.md 第 2 节）。
//!
//! 参照实现在本文件中独立编写，不调用库内代码。旋转因子的角度先对 n 取模，用精确的整数 (j·k mod n)
//! 计算，求和用 Kahan 补偿，所以参照本身的误差远小于下面的容差。
//!
//! 容差（规格）：‖FFT(x) − DFT(x)‖∞ ≤ 8·log2(n)·ε·‖x‖₁；往返误差 ≤ 8·log2(n)·ε·‖x‖∞。

mod support;

use contact_rs::fft::{fft, fft2, ifft, ifft2, Complex64};
use std::f64::consts::PI;
use support::{gap, worst};

const EPS: f64 = f64::EPSILON;

/// SplitMix64，固定种子的确定性样本。
struct Rng(u64);
impl Rng {
    fn next(&mut self) -> f64 {
        self.0 = self.0.wrapping_add(0x9E37_79B9_7F4A_7C15);
        let mut z = self.0;
        z = (z ^ (z >> 30)).wrapping_mul(0xBF58_476D_1CE4_E5B9);
        z = (z ^ (z >> 27)).wrapping_mul(0x94D0_49BB_1331_11EB);
        z ^= z >> 31;
        (z >> 11) as f64 / (1u64 << 53) as f64 * 2.0 - 1.0
    }
    fn sample(&mut self, n: usize) -> Vec<Complex64> {
        (0..n)
            .map(|_| Complex64::new(self.next(), self.next()))
            .collect()
    }
}

struct Kahan {
    sum: f64,
    c: f64,
}
impl Kahan {
    fn add(&mut self, v: f64) {
        let y = v - self.c;
        let t = self.sum + y;
        self.c = (t - self.sum) - y;
        self.sum = t;
    }
}

/// 直接 DFT：X_k = Σ_j x_j·exp(∓2πi·jk/n)，指数用 (j·k mod n) 精确约化。
fn dft(x: &[Complex64], inverse: bool) -> Vec<Complex64> {
    let n = x.len();
    let sign = if inverse { 1.0 } else { -1.0 };
    (0..n)
        .map(|k| {
            let (mut re, mut im) = (Kahan { sum: 0.0, c: 0.0 }, Kahan { sum: 0.0, c: 0.0 });
            for (j, v) in x.iter().enumerate() {
                let m = ((j as u128 * k as u128) % n as u128) as f64;
                let (s, c) = (sign * 2.0 * PI * m / n as f64).sin_cos();
                re.add(v.re * c - v.im * s);
                im.add(v.re * s + v.im * c);
            }
            Complex64::new(re.sum, im.sum)
        })
        .collect()
}

fn max_abs_diff(a: &[Complex64], b: &[Complex64]) -> f64 {
    assert_eq!(a.len(), b.len(), "两列数的长度");
    a.iter()
        .zip(b)
        .map(|(x, y)| worst(gap(x.re, y.re), gap(x.im, y.im)))
        .fold(0.0, worst)
}

fn norm1(x: &[Complex64]) -> f64 {
    x.iter().map(|v| v.re.abs() + v.im.abs()).sum()
}

fn log2n(n: usize) -> f64 {
    (n as f64).log2().max(1.0)
}

#[test]
fn one_dimensional_lengths_match_direct_dft() {
    let mut rng = Rng(20261206);
    let lengths = [
        1, 2, 3, 4, 5, 6, 7, 8, 9, 11, 12, 13, 16, 25, 30, 41, 49, 64, 77, 82, 97, 128, 210, 256,
        1000, 1024,
    ];
    let mut most = 0.0f64;
    for n in lengths {
        let x = rng.sample(n);
        for inverse in [false, true] {
            let mut y = x.clone();
            if inverse {
                ifft(&mut y).unwrap()
            } else {
                fft(&mut y).unwrap()
            }
            let reference = dft(&x, inverse);
            let bound = 8.0 * log2n(n) * EPS * norm1(&x);
            let err = max_abs_diff(&y, &reference);
            most = worst(most, err / bound);
            assert!(
                err <= bound,
                "n={n} inverse={inverse}: 误差 {err:e} 超过 {bound:e}"
            );
        }
        // 往返与 Parseval
        let mut y = x.clone();
        fft(&mut y).unwrap();
        let energy_x: f64 = x.iter().map(|v| v.re * v.re + v.im * v.im).sum();
        let energy_y: f64 = y.iter().map(|v| v.re * v.re + v.im * v.im).sum();
        assert!(
            (energy_y / (n as f64 * energy_x) - 1.0).abs() <= 64.0 * EPS,
            "n={n}: Parseval"
        );
        ifft(&mut y).unwrap();
        let back: Vec<_> = y.iter().map(|v| *v * (1.0 / n as f64)).collect();
        let xmax = x
            .iter()
            .map(|v| v.re.abs().max(v.im.abs()))
            .fold(0.0, worst);
        assert!(
            max_abs_diff(&back, &x) <= 8.0 * log2n(n) * EPS * xmax,
            "n={n}: 往返"
        );
    }
    println!("一维：误差/容差 的最大比值 {most:.3}");
}

#[test]
fn two_dimensional_shapes_match_separable_direct_dft() {
    let mut rng = Rng(7);
    for (nx, ny) in [
        (1, 7),
        (3, 5),
        (4, 7),
        (7, 11),
        (12, 5),
        (16, 13),
        (48, 36),
        (82, 1),
    ] {
        let x = rng.sample(nx * ny);
        let mut y = x.clone();
        fft2(&mut y, nx, ny).unwrap();
        // 参照：先对每行做直接 DFT，再对每列做直接 DFT
        let mut r = x.clone();
        for row in r.chunks_exact_mut(nx) {
            let t = dft(row, false);
            row.copy_from_slice(&t);
        }
        for ix in 0..nx {
            let col: Vec<_> = (0..ny).map(|iy| r[ix + nx * iy]).collect();
            for (iy, v) in dft(&col, false).into_iter().enumerate() {
                r[ix + nx * iy] = v;
            }
        }
        let bound = 8.0 * log2n(nx * ny) * EPS * norm1(&x);
        let err = max_abs_diff(&y, &r);
        assert!(err <= bound, "{nx}x{ny}: 误差 {err:e} 超过 {bound:e}");
        ifft2(&mut y, nx, ny).unwrap();
        let back: Vec<_> = y.iter().map(|v| *v * (1.0 / (nx * ny) as f64)).collect();
        let xmax = x
            .iter()
            .map(|v| v.re.abs().max(v.im.abs()))
            .fold(0.0, worst);
        assert!(
            max_abs_diff(&back, &x) <= 8.0 * log2n(nx * ny) * EPS * xmax,
            "{nx}x{ny}: 往返"
        );
    }
}

#[test]
fn invalid_shapes_are_rejected() {
    let mut empty: Vec<Complex64> = Vec::new();
    assert!(fft(&mut empty).is_err());
    let mut six = vec![Complex64::default(); 6];
    assert!(fft2(&mut six, 4, 2).is_err());
    assert!(fft2(&mut six, 0, 6).is_err());
}
