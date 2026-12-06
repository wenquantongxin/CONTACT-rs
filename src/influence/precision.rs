use super::{try_filled, InfluenceError};
use crate::fft::{Complex64, RealPlan};

// 将每个样本写为二进制定点整数 × quantum + 余项。整数卷积的真值也是整数，
// 逆 FFT 后取整可去除主项的舍入误差，小量不会被强峰在远场产生的误差淹没。
pub(super) struct Parts {
    pub values: Vec<f64>,
    pub high: Vec<Complex64>,
    pub low: Vec<Complex64>,
    pub quantum: f64,
    pub norm: f64,
    pub low_norm: f64,
    pub integer_norm: f64,
}

// 这里的整数和变换结果均小于 2^51。加减一个 ulp 为 1 的数可就近取整，
// 包含整数的逆变换不需要逐个调用标量取整函数。
#[inline]
pub(super) fn nearest_integer(v: f64) -> f64 {
    const OFFSET: f64 = 6755399441055744.0; // 1.5 × 2^52
    (v + OFFSET) - OFFSET
}

fn quantum(log_norm: f64, log_limit: f64) -> f64 {
    let exponent = ((log_norm - log_limit).ceil() as i32).clamp(-1074, 1023);
    if exponent >= -1022 {
        f64::from_bits(((exponent + 1023) as u64) << 52)
    } else {
        f64::from_bits(1 << (exponent + 1074))
    }
}

// 多分量共用二进制单位，整数组分的各平面之和只需做一次逆变换。
pub(super) fn shared_quantum(values: impl Iterator<Item = f64>, log_limit: f64) -> f64 {
    let squares: f64 = values.map(|v| v * v).sum();
    if squares.is_normal() {
        quantum(0.5 * squares.log2(), log_limit)
    } else {
        0.0
    }
}

impl Parts {
    pub fn new(len: usize, nfreq: usize) -> Result<Self, InfluenceError> {
        Ok(Self {
            values: try_filled(len, 0.0)?,
            high: try_filled(nfreq, Complex64::default())?,
            low: try_filled(nfreq, Complex64::default())?,
            quantum: 1.0,
            norm: 0.0,
            low_norm: 0.0,
            integer_norm: 0.0,
        })
    }

    pub fn transform(
        &mut self,
        plan: &mut RealPlan,
        scratch: &mut [f64],
        peak: f64,
        log_limit: f64,
        shared: f64,
    ) {
        if peak == 0.0 {
            self.norm = 0.0;
            self.low_norm = 0.0;
            return;
        }
        // 量化后 ||round(x/q)||₂ ≤ ||x/q||₂ + √N/2。
        // 工作区根据网格长度限制各场的二范数，为逆变换的就近取整留出半个整数。
        let mut sq: f64 = self.values.iter().map(|&v| v * v).sum();
        self.norm = sq.sqrt();
        let log_norm = if sq.is_normal() {
            self.norm.log2()
        } else {
            sq = self.values.iter().map(|&v| (v / peak).powi(2)).sum();
            self.norm = peak * sq.sqrt();
            peak.log2() + 0.5 * sq.log2()
        };
        self.quantum = quantum(log_norm, log_limit).max(shared);
        let mut high_sq = 0.0;
        for (dest, &value) in scratch.iter_mut().zip(&self.values) {
            *dest = nearest_integer(value / self.quantum);
            high_sq += *dest * *dest;
        }
        self.integer_norm = f64::sqrt(high_sq);
        plan.forward(scratch, &mut self.high);
        let mut low_sq = 0.0;
        for (dest, &value) in scratch.iter_mut().zip(&self.values) {
            *dest = value - *dest * self.quantum;
            low_sq += *dest * *dest;
        }
        self.low_norm = low_sq.sqrt();
        // 全零余项（例如单点单位脉冲）可以直接省去一次变换。
        if !low_sq.is_normal() {
            let max = scratch.iter().map(|v| v.abs()).fold(0.0, f64::max);
            if max > 0.0 {
                self.low_norm = max
                    * scratch
                        .iter()
                        .map(|v| (v / max).powi(2))
                        .sum::<f64>()
                        .sqrt();
            }
        }
        if self.low_norm != 0.0 {
            plan.forward(scratch, &mut self.low);
        } else {
            self.low.fill(Complex64::default());
        }
    }
}
