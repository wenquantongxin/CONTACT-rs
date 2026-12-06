use super::precision::{nearest_integer, Parts};
use super::{try_filled, InfluenceError, InfluenceMatrix};
use crate::fft::{Complex64, RealPlan};

/// 面力场的卷积方式。FFT 对应 CONTACT 的生产路径（`m_aijpj.f90:712–1015`）。
#[derive(Clone, Copy, Debug, Default, PartialEq, Eq)]
pub enum Convolution {
    /// 按源单元顺序直接求和。
    Direct,
    /// 在零填充网格上应用实数 FFT。对远场等局部贡献很小的目标用补偿求和控制舍入误差。
    #[default]
    Fft,
}

pub(crate) struct Spectrum {
    // 逐项为零的平面省去变换并贡献精确的零。
    coefficients: Option<Parts>,
    min_abs: f64,
}

struct Source {
    parts: Parts,
    peak_index: usize,
    absolute_sum: f64,
    runs: Vec<std::ops::Range<usize>>,
}

pub(crate) struct Workspace {
    pub shape: (usize, usize),
    transform: RealPlan,
    space: Vec<f64>,
    main: Vec<f64>,
    log_integer_limit: f64,
    product_limit: f64,
    sources: Vec<Source>,
    product: Vec<Complex64>,
    remainder: Vec<Complex64>,
}

impl Workspace {
    pub(crate) fn new(shape: (usize, usize), components: usize) -> Result<Self, InfluenceError> {
        let (nx, ny) = shape;
        let len = nx.checked_mul(ny).ok_or(InfluenceError::GridTooLarge)?;
        let nfreq = (nx / 2 + 1) * ny;
        let mut sources = Vec::new();
        sources
            .try_reserve_exact(components)
            .map_err(|_| InfluenceError::GridTooLarge)?;
        for _ in 0..components {
            sources.push(Source {
                parts: Parts::new(len, nfreq)?,
                peak_index: 0,
                absolute_sum: 0.0,
                runs: {
                    let mut rows = Vec::new();
                    rows.try_reserve_exact((nx / 2) * (ny / 2))
                        .map_err(|_| InfluenceError::GridTooLarge)?;
                    rows
                },
            });
        }
        let product_limit = 0.5 / (8.0 * (len as f64).log2() * f64::EPSILON);
        let limit = product_limit.sqrt();
        // 两个舍入界 ||H|| ≤ 2||v/q|| 与 ||H|| ≤ ||v/q|| + √N/2 均可使用。
        let log_integer_limit = (limit - 0.5 * (len as f64).sqrt()).max(0.5 * limit).log2();
        Ok(Self {
            shape,
            log_integer_limit,
            product_limit,
            transform: RealPlan::new(nx, ny).map_err(|_| InfluenceError::GridTooLarge)?,
            space: try_filled(len, 0.)?,
            main: try_filled(len, 0.)?,
            sources,
            product: try_filled(nfreq, Complex64::default())?,
            remainder: try_filled(nfreq, Complex64::default())?,
        })
    }

    pub(crate) fn shared_quantum(&self, values: impl Iterator<Item = f64>) -> f64 {
        super::precision::shared_quantum(values, self.log_integer_limit)
    }

    // 把零偏移放在循环网格的原点，负偏移环绕到数组末端（m_aijpj.f90:894–901）。
    pub(crate) fn spectrum(
        &mut self,
        m: &InfluenceMatrix,
        k: usize,
        l: usize,
        grid: (usize, usize),
    ) -> Result<Spectrum, InfluenceError> {
        self.spectrum_at_scale(m, k, l, grid, 0.0)
    }

    pub(crate) fn spectrum_at_scale(
        &mut self,
        m: &InfluenceMatrix,
        k: usize,
        l: usize,
        grid: (usize, usize),
        shared: f64,
    ) -> Result<Spectrum, InfluenceError> {
        let (nx, ny) = self.shape;
        let (rx, ry) = ((nx / 2).min(grid.0) as isize, (ny / 2).min(grid.1) as isize);
        let plane = m.block(k, l);
        let stride = 2 * m.mx();
        let mut minimum = f64::INFINITY;
        let mut peak = 0.0_f64;
        self.space.fill(0.0);
        for y in -ry..ry {
            let row = ((m.my() as isize + y) as usize) * stride;
            let start = y.rem_euclid(ny as isize) as usize * nx;
            for x in -rx..rx {
                let value = plane[row + (m.mx() as isize + x) as usize];
                // 最外侧负半轴的填充值不会进入物理卷积，避免其非有限值污染可达的法向系数。
                if !value.is_finite() && (x == -(grid.0 as isize) || y == -(grid.1 as isize)) {
                    continue;
                }
                self.space[start + x.rem_euclid(nx as isize) as usize] = value;
                peak = peak.max(value.abs());
                if x > -rx && y > -ry {
                    minimum = minimum.min(value.abs());
                }
            }
        }
        if peak == 0.0 {
            return Ok(Spectrum {
                coefficients: None,
                min_abs: 0.0,
            });
        }
        let mut parts = Parts::new(self.space.len(), self.product.len())?;
        parts.values.copy_from_slice(&self.space);
        parts.transform(
            &mut self.transform,
            &mut self.space,
            peak,
            self.log_integer_limit,
            shared,
        );
        // 核以相反偏移保存供精度复查，递增的源下标落在连续内存中。
        for row in parts.values.chunks_exact_mut(nx) {
            row[1..].reverse();
        }
        parts.values[nx..].reverse();
        for row in parts.values[nx..].chunks_exact_mut(nx) {
            row.reverse();
        }
        Ok(Spectrum {
            coefficients: Some(parts),
            min_abs: minimum,
        })
    }

    pub(crate) fn load(&mut self, component: usize, input: impl Iterator<Item = (usize, f64)>) {
        self.load_at_scale(component, input, 0.0)
    }

    pub(crate) fn load_at_scale(
        &mut self,
        component: usize,
        input: impl Iterator<Item = (usize, f64)>,
        shared: f64,
    ) {
        let source = &mut self.sources[component];
        source.parts.values.fill(0.0);
        source.runs.clear();
        source.absolute_sum = 0.0;
        let nx = self.shape.0;
        let mut peak = 0.0_f64;
        for (i, v) in input {
            if v != 0.0 {
                source.absolute_sum += v.abs();
                if i % nx != 0 && source.runs.last().is_some_and(|r| r.end == i) {
                    source.runs.last_mut().unwrap().end += 1;
                } else {
                    source.runs.push(i..i + 1);
                }
                source.parts.values[i] = v;
                if v.abs() > peak {
                    peak = v.abs();
                    source.peak_index = i;
                }
            }
        }
        source.parts.transform(
            &mut self.transform,
            &mut self.space,
            peak,
            self.log_integer_limit,
            shared,
        );
    }

    pub(crate) fn evaluate(
        &mut self,
        terms: &[(&Spectrum, usize)],
        targets: impl Iterator<Item = usize>,
    ) {
        let active = terms.iter().copied().filter_map(|(plane, l)| {
            let src = &self.sources[l];
            Some((plane.coefficients.as_ref()?, src, plane.min_abs))
                .filter(|(_, v, _)| !v.runs.is_empty())
        });
        let Some((first, source, _)) = active.clone().next() else {
            self.space.fill(0.0);
            return;
        };
        let quantum = first.quantum * source.parts.quantum;
        if active
            .clone()
            .any(|(a, v, _)| !(a.quantum * v.parts.quantum).is_normal())
        {
            for i in targets {
                self.space[i] = self.refine(i, terms, 0.0, f64::INFINITY);
            }
            return;
        }
        let common = terms.len() == 1
            || (active
                .clone()
                .all(|(a, v, _)| a.quantum * v.parts.quantum == quantum)
                && active
                    .clone()
                    .map(|(a, v, _)| a.integer_norm * v.parts.integer_norm)
                    .sum::<f64>()
                    < self.product_limit);
        let (mut floor, mut bound) = (0.0, 0.0);
        if !common {
            self.main.fill(0.0);
        }
        for (index, (a, source, minimum)) in active.enumerate() {
            let v = &source.parts;
            floor += minimum * source.absolute_sum;
            for (i, product) in self.product.iter_mut().enumerate() {
                let (ah, al, vh, vl) = (a.high[i], a.low[i], v.high[i], v.low[i]);
                let high = ah * vh;
                *product = if common && index != 0 {
                    *product + high
                } else {
                    high
                };
                let tail = al * (vh * v.quantum + vl) + (ah * a.quantum) * vl;
                self.remainder[i] = if index == 0 {
                    tail
                } else {
                    self.remainder[i] + tail
                };
            }
            if !common {
                self.transform.inverse(&self.product, &mut self.space);
                let unit = a.quantum * v.quantum;
                for (sum, &hi) in self.main.iter_mut().zip(&self.space) {
                    *sum += nearest_integer(hi) * unit;
                }
            }
            bound += a.low_norm * v.norm + (a.norm + a.low_norm) * v.low_norm;
        }
        if common {
            self.transform.inverse(&self.product, &mut self.main);
            for hi in &mut self.main {
                *hi = nearest_integer(*hi) * quantum;
            }
        }
        if !bound.is_finite() {
            for i in targets {
                self.space[i] = self.refine(i, terms, 0.0, f64::INFINITY);
            }
            return;
        }
        if bound != 0.0 {
            self.transform.inverse(&self.remainder, &mut self.space);
        } else {
            self.space.fill(0.0);
        }
        if floor >= bound {
            for i in targets {
                let value = self.space[i] + self.main[i];
                self.space[i] = if value.is_finite() {
                    value
                } else {
                    self.refine(i, terms, 0.0, f64::INFINITY)
                };
            }
            return;
        }
        for i in targets {
            let value = self.main[i] + self.space[i];
            self.space[i] = if !value.is_finite() {
                self.refine(i, terms, 0.0, f64::INFINITY)
            } else if value.abs() >= bound {
                value
            } else {
                self.refine(i, terms, value, bound)
            };
        }
    }

    // |主值| 或已知的局部 |cf·v| 之和足以控制尾项误差时保留 FFT 的结果。
    // 稀疏源、远场或整行结构零可能使局部尺度更小，此时只在该目标补偿求和。
    fn refine(&self, i: usize, terms: &[(&Spectrum, usize)], fft_value: f64, bound: f64) -> f64 {
        let (nx, ny) = self.shape;
        let (x, y) = (i % nx, i / nx);
        let shifted = |j: usize| {
            let (jx, jy) = (j % nx, j / nx);
            let dx = if jx >= x { jx - x } else { jx + (nx - x) };
            let dy = if jy >= y { jy - y } else { jy + (ny - y) };
            dx + dy * nx
        };
        let mut local = 0.0;
        for &(plane, l) in terms {
            if let Some(a) = &plane.coefficients {
                let source = &self.sources[l];
                let j = source.peak_index;
                local += (a.values[0] * source.parts.values[i]).abs();
                if j != i {
                    local += (a.values[shifted(j)] * source.parts.values[j]).abs();
                }
            }
        }
        if bound.is_finite() && local >= bound {
            return fft_value;
        }
        let (mut scale, mut sum, mut correction) = (0.0, 0.0, 0.0);
        for &(plane, l) in terms {
            let Some(a) = &plane.coefficients else {
                continue;
            };
            let source = &self.sources[l];
            // 邻近行的贡献通常最大，从目标的前一行起检查，最后补齐前半段。
            let near = source.runs.partition_point(|r| r.end <= i);
            let (before, after) = source.runs.split_at(near.saturating_sub(1));
            for run in after.iter().chain(before.iter().rev()) {
                let mut geom = shifted(run.start);
                let split = (run.start + nx - (geom % nx)).min(run.end);
                for block in [run.start..split, split..run.end] {
                    let values = &source.parts.values[block.clone()];
                    let coeff = &a.values[geom..geom + values.len()];
                    // 分块再补偿累加，限制局部误差并让连续的乘加可向量化。
                    let (v, vt) = values.as_chunks::<8>();
                    let (c, ct) = coeff.as_chunks::<8>();
                    for (v, c) in v.iter().zip(c) {
                        let t: [f64; 8] = std::array::from_fn(|i| v[i] * c[i]);
                        scale += t.iter().map(|u| u.abs()).sum::<f64>();
                        let add = t.iter().sum::<f64>() - correction;
                        let next = sum + add;
                        correction = (next - sum) - add;
                        sum = next;
                    }
                    for (&v, &c) in vt.iter().zip(ct) {
                        let t = v * c;
                        scale += t.abs();
                        let add = t - correction;
                        let next = sum + add;
                        correction = (next - sum) - add;
                        sum = next;
                    }
                    if bound.is_finite() && scale >= bound {
                        return fft_value;
                    }
                    geom -= geom % nx;
                }
            }
        }
        sum
    }

    pub(crate) fn store(&self, i: usize, inv_g: f64, out: &mut f64, add: bool) {
        let value = self.space[i] * inv_g;
        if add {
            *out += value;
        } else {
            *out = value;
        }
    }
}
