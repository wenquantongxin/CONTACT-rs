//! 同时变换矩形网格上的多个独立序列，供实数卷积复用计划和工作区。
//! 每一级蝶形沿连续的独立序列计算，输出转置后可直接执行另一轴的变换。

use super::mixed::{radix, roots};
use super::{Complex64 as C, FftError};

struct Stage {
    radix: usize,
    // 第 k 个子频率的 W^k、W^(2k)、…，正逆变换共用共轭旋转因子。
    weights: Vec<[C; 4]>,
}

pub(super) struct Axis {
    permutation: Vec<usize>,
    stages: Vec<Stage>,
    roots: Vec<C>,
}

impl Axis {
    pub fn new(n: usize) -> Result<Self, FftError> {
        let roots = roots(n, false)?;
        let mut permutation = Vec::new();
        permutation
            .try_reserve_exact(n)
            .map_err(|_| FftError::WorkspaceTooLarge)?;
        permutation.push(0);
        let mut stages = Vec::new();
        let mut m = 1;
        while m < n {
            let r = radix(n / m);
            debug_assert!(matches!(r, 2..=5));
            let step = n / (m * r);
            let mut weights = Vec::new();
            weights
                .try_reserve_exact(m)
                .map_err(|_| FftError::WorkspaceTooLarge)?;
            for k in 0..m {
                weights.push(std::array::from_fn(|j| roots[((j + 1) * k * step) % n]));
            }
            for j in 1..r {
                for i in 0..m {
                    permutation.push(permutation[i] + j * step);
                }
            }
            stages
                .try_reserve(1)
                .map_err(|_| FftError::WorkspaceTooLarge)?;
            stages.push(Stage { radix: r, weights });
            m *= r;
        }
        Ok(Self {
            permutation,
            stages,
            roots,
        })
    }

    pub fn transform<const INVERSE: bool>(&self, input: &[C], out: &mut [C], lanes: usize) {
        let n = self.permutation.len();
        // 分块转置时一并完成混合基的数位倒序。
        for first in (0..lanes).step_by(16) {
            let count = (lanes - first).min(16);
            for (row, &source) in out.chunks_exact_mut(lanes).zip(&self.permutation) {
                for (lane, value) in row[first..first + count].iter_mut().enumerate() {
                    *value = input[(first + lane) * n + source];
                }
            }
        }
        for stage in &self.stages {
            match stage.radix {
                2 => stage.apply::<2, INVERSE>(out, lanes, |[a, b]| [a + b, a - b]),
                3 => {
                    let sin = signed::<INVERSE>(self.roots[n / 3].im);
                    stage.apply::<3, INVERSE>(out, lanes, |[a, b, c]| {
                        let sum = b + c;
                        let mid = a - sum * 0.5;
                        let skew = (b - c).times_i() * sin;
                        [a + sum, mid + skew, mid - skew]
                    });
                }
                4 => {
                    let sin = signed::<INVERSE>(-1.0);
                    stage.apply::<4, INVERSE>(out, lanes, |[a, b, c, d]| {
                        let even = a + c;
                        let odd = b + d;
                        let diff = a - c;
                        let skew = (b - d).times_i() * sin;
                        [even + odd, diff + skew, even - odd, diff - skew]
                    });
                }
                5 => {
                    let (w1, w2) = (self.roots[n / 5], self.roots[2 * (n / 5)]);
                    let (s1, s2) = (signed::<INVERSE>(w1.im), signed::<INVERSE>(w2.im));
                    stage.apply::<5, INVERSE>(out, lanes, |[a, b, c, d, e]| {
                        let (b1, b2) = (b + e, c + d);
                        let (d1, d2) = (b - e, c - d);
                        let mid1 = a + (b1 * w1.re + b2 * w2.re);
                        let mid2 = a + (b1 * w2.re + b2 * w1.re);
                        let skew1 = (d1 * s1 + d2 * s2).times_i();
                        let skew2 = (d1 * s2 - d2 * s1).times_i();
                        [
                            a + (b1 + b2),
                            mid1 + skew1,
                            mid2 + skew2,
                            mid2 - skew2,
                            mid1 - skew1,
                        ]
                    });
                }
                _ => unreachable!("卷积尺寸仅含 2、3、5 因子"),
            }
        }
    }
}

fn signed<const INVERSE: bool>(v: f64) -> f64 {
    if INVERSE {
        -v
    } else {
        v
    }
}

impl Stage {
    #[inline]
    fn apply<const R: usize, const INVERSE: bool>(
        &self,
        data: &mut [C],
        lanes: usize,
        butterfly: impl Fn([C; R]) -> [C; R],
    ) {
        let span = self.weights.len() * lanes;
        for group in data.chunks_exact_mut(R * span) {
            let mut chunks = group.chunks_exact_mut(span);
            let mut blocks: [&mut [C]; R] = std::array::from_fn(|_| chunks.next().unwrap());
            for (k, weights) in self.weights.iter().enumerate() {
                let rows = blocks
                    .each_mut()
                    .map(|b| &mut b[k * lanes..(k + 1) * lanes]);
                let roots = weights.map(|v| C::new(v.re, signed::<INVERSE>(v.im)));
                if k == 0 {
                    for i in 0..lanes {
                        let out = butterfly(std::array::from_fn(|j| rows[j][i]));
                        for j in 0..R {
                            rows[j][i] = out[j];
                        }
                    }
                } else {
                    for i in 0..lanes {
                        let mut v = std::array::from_fn(|j| rows[j][i]);
                        for j in 1..R {
                            v[j] = v[j] * roots[j - 1];
                        }
                        let out = butterfly(v);
                        for j in 0..R {
                            rows[j][i] = out[j];
                        }
                    }
                }
            }
        }
    }
}
