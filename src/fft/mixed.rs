use super::{Complex64, FftError};
use std::f64::consts::FRAC_PI_2;

pub(super) struct Plan {
    radices: Vec<usize>,
    roots: Vec<Complex64>,
    output: Vec<Complex64>,
    terms: Vec<Complex64>,
}

pub(super) fn buffer(len: usize) -> Result<Vec<Complex64>, FftError> {
    let mut v = Vec::new();
    v.try_reserve_exact(len)
        .map_err(|_| FftError::WorkspaceTooLarge)?;
    v.resize(len, Complex64::default());
    Ok(v)
}

pub(super) fn radix(n: usize) -> usize {
    for r in [4, 2, 3, 5] {
        if n.is_multiple_of(r) {
            return r;
        }
    }
    let mut r = 7;
    while r <= n / r {
        if n.is_multiple_of(r) {
            return r;
        }
        r += 2;
    }
    n
}

pub(super) fn roots(n: usize, inverse: bool) -> Result<Vec<Complex64>, FftError> {
    let mut roots = buffer(n)?;
    for k in 0..=n / 2 {
        // 先选最近的象限，再在 [−π/4,π/4] 求值。四个轴向根可精确表示。
        let quadrant = (4 * k + n / 2) / n;
        let delta = (4 * k) as isize - (quadrant * n) as isize;
        let (s, c) = (FRAC_PI_2 * (delta as f64 / n as f64)).sin_cos();
        let (re, im) = match quadrant {
            0 => (c, s),
            1 => (-s, c),
            _ => (-c, -s),
        };
        let im = if inverse { im } else { -im };
        roots[k] = Complex64::new(re, im);
        if k > 0 && k != n - k {
            roots[n - k] = Complex64::new(re, -im);
        }
    }
    Ok(roots)
}

impl Plan {
    pub(super) fn new(n: usize, inverse: bool) -> Result<Self, FftError> {
        let mut radices = Vec::new();
        let mut remaining = n;
        while remaining > 1 {
            let r = radix(remaining);
            radices
                .try_reserve(1)
                .map_err(|_| FftError::WorkspaceTooLarge)?;
            radices.push(r);
            remaining /= r;
        }
        let terms = buffer(radices.iter().copied().max().unwrap_or(0))?;
        let roots = roots(n, inverse)?;
        Ok(Self {
            radices,
            roots,
            output: buffer(n)?,
            terms,
        })
    }

    pub(super) fn transform(&mut self, input: &[Complex64], stride: usize) -> &[Complex64] {
        decimate(
            input,
            stride,
            &mut self.output,
            &self.radices,
            &self.roots,
            &mut self.terms,
        );
        &self.output
    }
}

fn decimate(
    input: &[Complex64],
    stride: usize,
    output: &mut [Complex64],
    radices: &[usize],
    roots: &[Complex64],
    terms: &mut [Complex64],
) {
    let Some((&r, rest)) = radices.split_first() else {
        output[0] = input[0];
        return;
    };
    let m = output.len() / r;
    let root_step = roots.len() / output.len();
    // n=r·m：先变换 r 个步长为 r 的子序列，再合并同一个子频率 k。
    for (j, block) in output.chunks_exact_mut(m).enumerate() {
        decimate(&input[j * stride..], r * stride, block, rest, roots, terms);
    }
    for k in 0..m {
        for (j, term) in terms[..r].iter_mut().enumerate() {
            let value = output[j * m + k];
            let phase = j * k * root_step;
            *term = if phase == 0 {
                value
            } else {
                value * roots[phase]
            };
        }
        butterfly(&terms[..r], roots, |l, value| output[l * m + k] = value);
    }
}

fn butterfly(terms: &[Complex64], roots: &[Complex64], mut write: impl FnMut(usize, Complex64)) {
    let step = roots.len() / terms.len();
    match *terms {
        [a, b] => {
            write(0, a + b);
            write(1, a - b);
        }
        [a, b, c] => {
            let sum = b + c;
            let middle = a - sum * 0.5;
            let skew = (b - c).times_i() * roots[step].im;
            write(0, a + sum);
            write(1, middle + skew);
            write(2, middle - skew);
        }
        [a, b, c, d] => {
            let even = a + c;
            let odd = b + d;
            let diff = a - c;
            let skew = (b - d).times_i() * roots[step].im;
            write(0, even + odd);
            write(1, diff + skew);
            write(2, even - odd);
            write(3, diff - skew);
        }
        [a, b, c, d, e] => {
            let w1 = roots[step];
            let w2 = roots[2 * step];
            let (s1, s2) = (b + e, c + d);
            let (d1, d2) = (b - e, c - d);
            let middle1 = a + (s1 * w1.re + s2 * w2.re);
            let middle2 = a + (s1 * w2.re + s2 * w1.re);
            let skew1 = (d1 * w1.im + d2 * w2.im).times_i();
            let skew2 = (d1 * w2.im - d2 * w1.im).times_i();
            write(0, a + (s1 + s2));
            write(1, middle1 + skew1);
            write(2, middle2 + skew2);
            write(3, middle2 - skew2);
            write(4, middle1 - skew1);
        }
        _ => {
            // 其余素基做直接 DFT。相位用整数取模，实部和虚部分别作补偿求和。
            for k in 0..terms.len() {
                let mut sum = Complex64::default();
                let mut correction = Complex64::default();
                let mut phase = 0;
                for &x in terms {
                    let addend = x * roots[phase] - correction;
                    let next = sum + addend;
                    correction = (next - sum) - addend;
                    sum = next;
                    phase += k * step;
                    if phase >= roots.len() {
                        phase -= roots.len();
                    }
                }
                write(k, sum);
            }
        }
    }
}
