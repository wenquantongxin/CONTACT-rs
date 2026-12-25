//! 各验收测试共用的误差函数。
//!
//! 误差中的 NaN 记为无穷大。此后不论怎样合并、用 `>` 还是 `<=` 与有限的容差比较，都不会通过。
//! 尺度由 [`largest`] 求出，保证有限。
#![allow(dead_code)] // 每个测试只用其中一部分

use contact_rs::tangential::TangentialSolution;

/// 两个误差中较大的一个。
pub fn worst(m: f64, v: f64) -> f64 {
    if m.is_nan() || v.is_nan() {
        f64::INFINITY
    } else {
        m.max(v)
    }
}

/// 两个数之差的绝对值。
pub fn gap(a: f64, b: f64) -> f64 {
    worst(0., (a - b).abs())
}

/// 误差是否超过容差。任何一方不是有限值都算超过。
pub fn exceeds(error: f64, limit: f64) -> bool {
    !error.is_finite() || !limit.is_finite() || error > limit
}

/// 切向解的各个场都覆盖整个网格，数值与合力都有限。
pub fn assert_full(sol: &TangentialSolution, elements: usize) {
    let lengths = [&sol.px, &sol.py, &sol.sx, &sol.sy].map(|v| v.len());
    assert_eq!(
        (sol.state.len(), lengths),
        (elements, [elements; 4]),
        "各个场的长度"
    );
    let resultant = [sol.fx, sol.fy, sol.mz];
    for field in [&sol.px[..], &sol.py, &sol.sx, &sol.sy, &resultant] {
        assert!(field.iter().all(|v| v.is_finite()), "非有限值");
    }
}

/// 两列数的最大差。长度不同时失败。
pub fn difference(a: &[f64], b: &[f64]) -> f64 {
    assert_eq!(a.len(), b.len(), "两列数的长度");
    a.iter().zip(b).map(|(x, y)| gap(*x, *y)).fold(0., worst)
}

/// 绝对值的最大值，用作误差的尺度，必须有限。
pub fn largest<'a>(v: impl IntoIterator<Item = &'a f64>) -> f64 {
    let m = v.into_iter().map(|x| x.abs()).fold(0., worst);
    assert!(m.is_finite(), "尺度不是有限值");
    m
}
