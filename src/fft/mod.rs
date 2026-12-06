//! 任意正整数长度的复数离散傅里叶变换。按 Cooley 与 Tukey（1965）的混合基
//! 时间抽选分解实现，基 2、3、4、5 用专用蝶形，其余素因子用直接 DFT。
//! 正变换的指数为 −2πijk/n，逆变换取正号。两个方向均不归一化。
//! 二维数组按行排列，x 下标变化最快。

mod batched;
mod mixed;
mod real;
use mixed::Plan;
pub(crate) use real::RealPlan;
use std::fmt;
use std::ops::{Add, Mul, Sub};

/// 双精度复数，用作频谱与空间数据的元素。
#[derive(Clone, Copy, Debug, Default, PartialEq)]
pub struct Complex64 {
    /// 实部。
    pub re: f64,
    /// 虚部。
    pub im: f64,
}

impl Complex64 {
    /// 从实部和虚部建立复数。
    pub const fn new(re: f64, im: f64) -> Self {
        Self { re, im }
    }

    fn times_i(self) -> Self {
        Self::new(-self.im, self.re)
    }
}

impl Add for Complex64 {
    type Output = Self;
    fn add(self, rhs: Self) -> Self {
        Self::new(self.re + rhs.re, self.im + rhs.im)
    }
}

impl Sub for Complex64 {
    type Output = Self;
    fn sub(self, rhs: Self) -> Self {
        Self::new(self.re - rhs.re, self.im - rhs.im)
    }
}

impl Mul for Complex64 {
    type Output = Self;
    fn mul(self, rhs: Self) -> Self {
        Self::new(
            self.re * rhs.re - self.im * rhs.im,
            self.re * rhs.im + self.im * rhs.re,
        )
    }
}

impl Mul<f64> for Complex64 {
    type Output = Self;
    fn mul(self, rhs: f64) -> Self {
        Self::new(self.re * rhs, self.im * rhs)
    }
}

/// FFT 的维度或工作区错误。
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum FftError {
    /// 轴长须为正，元素数量须与给定形状相符。
    InvalidShape,
    /// 无法分配变换所需的工作区。
    WorkspaceTooLarge,
}

impl fmt::Display for FftError {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        f.write_str(match self {
            Self::InvalidShape => "FFT 轴长须为正且元素数须与形状相符",
            Self::WorkspaceTooLarge => "无法分配 FFT 工作区",
        })
    }
}

impl std::error::Error for FftError {}

/// 原地一维正变换。长度 n 须至少为 1。
pub fn fft(values: &mut [Complex64]) -> Result<(), FftError> {
    transform_2d(values, values.len(), 1, false)
}

/// 原地一维逆变换。正逆往返后调用方需除以 n。
pub fn ifft(values: &mut [Complex64]) -> Result<(), FftError> {
    transform_2d(values, values.len(), 1, true)
}

/// 原地二维正变换，输入输出下标均为 `x + nx * y`。
pub fn fft2(values: &mut [Complex64], nx: usize, ny: usize) -> Result<(), FftError> {
    transform_2d(values, nx, ny, false)
}

/// 原地二维逆变换，布局同 [`fft2`]，正逆往返后调用方需除以 nx·ny。
pub fn ifft2(values: &mut [Complex64], nx: usize, ny: usize) -> Result<(), FftError> {
    transform_2d(values, nx, ny, true)
}

fn transform_2d(
    values: &mut [Complex64],
    nx: usize,
    ny: usize,
    inverse: bool,
) -> Result<(), FftError> {
    if nx == 0 || ny == 0 || nx.checked_mul(ny) != Some(values.len()) {
        return Err(FftError::InvalidShape);
    }
    // 两轴的工作区都就绪后再改写输入，行与行、列与列之间重用旋转因子与缓冲区。
    let mut rows = Plan::new(nx, inverse)?;
    let mut cols = Plan::new(ny, inverse)?;
    if nx > 1 {
        for row in values.chunks_exact_mut(nx) {
            row.copy_from_slice(rows.transform(row, 1));
        }
    }
    if ny > 1 {
        for x in 0..nx {
            let column = cols.transform(&values[x..], nx);
            for (row, &value) in values.chunks_exact_mut(nx).zip(column) {
                row[x] = value;
            }
        }
    }
    Ok(())
}

#[cfg(test)]
mod tests;
