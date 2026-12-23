//! 分片常数面力的弹性影响系数，对应 `m_visc.f90:431–604` 的 `elascf_pcwcns`。
//! 系数乘以面力再除以组合剪切模量，即得两体的相对位移。
//! 法向求解可用 [`fft_preconditioner`] 从 (3,3) 分量构造周期逆核。

use std::fmt;

mod convolution;
mod elastic;
pub use convolution::Convolution;
pub(crate) use convolution::{Spectrum, Workspace};
mod window;
pub(crate) use window::Window;
mod precision;
mod preconditioner;
pub use elastic::elastic_piecewise_constant;
pub use preconditioner::{fft_preconditioner, fft_preconditioner_tangential};

/// 两个接触体的组合弹性参数（`m_visc.f90:431–443,453–455,507`）。
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct ElasticParams {
    /// Kalker 差异参数（`m_visc.f90:443,507,523–542`）。
    pub ak: f64,
    /// 组合泊松比（`m_visc.f90:443,453–455`）。
    pub nu: f64,
}

/// 规则网格及观测点相对加载单元的平移（`m_visc.f90:434–443,483–487`）。
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct GridSpec {
    /// 滚动方向的单元数（`m_visc.f90:442,465`）。
    pub mx: usize,
    /// 横向的单元数，取 1 时保留一行零系数（`m_visc.f90:442,472–475`）。
    pub my: usize,
    /// 滚动方向的网格间距（`m_visc.f90:443,485`）。
    pub dx: f64,
    /// 横向的网格间距（`m_visc.f90:443,486`）。
    pub dy: f64,
    /// 观测点沿滚动方向的平移量（`m_visc.f90:443,485`）。
    pub xshift: f64,
    /// 观测点沿横向的平移量（`m_visc.f90:443,486`）。
    pub yshift: f64,
}

/// 以相对网格偏移、位移分量和面力分量索引的系数矩阵（`m_visc.f90:438–439,462–470`）。
#[derive(Clone, Debug, PartialEq)]
pub struct InfluenceMatrix {
    mx: usize,
    my: usize,
    dx: f64,
    dy: f64,
    cf: Vec<f64>,
    plain_elastic: Option<f64>,
}

impl InfluenceMatrix {
    /// 滚动方向的单元数（`m_visc.f90:442,465`）。
    pub fn mx(&self) -> usize {
        self.mx
    }

    /// 横向的单元数（`m_visc.f90:442,464`）。
    pub fn my(&self) -> usize {
        self.my
    }

    /// 生成系数时使用的滚动方向间距（`m_visc.f90:443,485`）。
    pub fn dx(&self) -> f64 {
        self.dx
    }

    /// 生成系数时使用的横向间距（`m_visc.f90:443,486`）。
    pub fn dy(&self) -> f64 {
        self.dy
    }

    /// 本矩阵是零平移、无材料耦合的分片常数弹性核时，给出它的泊松比；这样的核由网格、间距和
    /// 泊松比完全确定。带平移或耦合的核和逆核给出 `None`。
    pub fn plain_elastic_poisson(&self) -> Option<f64> {
        self.plain_elastic
    }

    /// 读取系数 `cf(ix,iy,ik,jk)`（`m_visc.f90:438–439,462–466`）。
    /// 偏移满足 `-mx <= ix < mx`、`-my <= iy < my`。位移分量 `ik` 和面力分量
    /// `jk` 均以 1、2、3 表示 x、y、z。任一下标越界均会 panic。
    #[track_caller]
    pub fn get(&self, ix: isize, iy: isize, ik: usize, jk: usize) -> f64 {
        let mx = self.mx as isize;
        let my = self.my as isize;
        assert!((-mx..mx).contains(&ix), "ix={ix} 超出范围 [{}, {mx})", -mx);
        assert!((-my..my).contains(&iy), "iy={iy} 超出范围 [{}, {my})", -my);
        assert!((1..=3).contains(&ik), "位移分量 ik={ik} 超出范围 1..=3");
        assert!((1..=3).contains(&jk), "面力分量 jk={jk} 超出范围 1..=3");

        let x = (ix + mx) as usize;
        let y = (iy + my) as usize;
        self.cf[x + 2 * self.mx * (y + 2 * self.my * ((ik - 1) + 3 * (jk - 1)))]
    }

    /// 返回 Fortran 列主序的全部系数，依次以 ix、iy、ik、jk 为从快到慢的维度
    /// （`m_visc.f90:462–470`）。
    pub fn as_fortran_slice(&self) -> &[f64] {
        &self.cf
    }

    pub(crate) fn normal_block(&self) -> &[f64] {
        self.block(3, 3)
    }

    /// 单个 Fortran 分量平面，ix 变化最快（m_visc.f90:462–470）。
    pub(crate) fn block(&self, ik: usize, jk: usize) -> &[f64] {
        let len = self.cf.len() / 9;
        let start = ((ik - 1) + 3 * (jk - 1)) * len;
        &self.cf[start..start + len]
    }
}

/// 弹性参数、网格或分配错误（对应 `m_visc.f90:442–451,453–458` 的计算前提）。
#[derive(Clone, Debug, PartialEq)]
pub enum InfluenceError {
    /// 输入的材料参数、间距、平移量或参与计算的系数含无穷或 NaN。
    NonFiniteInput,
    /// 至少一个方向的单元数为零（`m_visc.f90:442,464–465`）。
    EmptyGrid,
    /// 至少一个方向的网格间距不为正（`m_visc.f90:443,457–458,485–486`）。
    NonPositiveSpacing,
    /// 矩阵或角点缓冲区过大，或内存分配失败（`m_visc.f90:450–451,462–470,508`）。
    GridTooLarge,
    /// 预条件器的组合剪切模量须为正（`m_aijpj.f90:697–701`）。
    NonPositiveModulus,
    /// 所选对角平面存在恰好为零的频率，无法取倒数（`m_aijpj.f90:673–675`）。
    SingularSpectrum,
    /// 频域倒数、变换或缩放的结果超出可表示范围（`m_aijpj.f90:673–700`）。
    NonFinitePreconditioner,
}

impl fmt::Display for InfluenceError {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        f.write_str(match self {
            Self::NonFiniteInput => "材料参数、网格间距、平移量和参与计算的系数须为有限值",
            Self::EmptyGrid => "两个方向的单元数均须大于零",
            Self::NonPositiveSpacing => "两个方向的网格间距均须为正",
            Self::GridTooLarge => "网格过大或无法分配影响系数所需的内存",
            Self::NonPositiveModulus => "组合剪切模量须为正",
            Self::SingularSpectrum => "所选影响系数平面的频谱含有零值",
            Self::NonFinitePreconditioner => "预条件器计算产生了非有限值",
        })
    }
}

impl std::error::Error for InfluenceError {}

fn try_filled<T: Clone>(len: usize, value: T) -> Result<Vec<T>, InfluenceError> {
    let mut data = Vec::new();
    data.try_reserve_exact(len)
        .map_err(|_| InfluenceError::GridTooLarge)?;
    data.resize(len, value);
    Ok(data)
}

#[cfg(test)]
mod tests;

#[cfg(test)]
mod convolution_tests;
