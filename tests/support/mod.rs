//! 各验收测试共用的误差函数。
//!
//! 误差中的 NaN 记为无穷大。此后不论怎样合并、用 `>` 还是 `<=` 与有限的容差比较，都不会通过。
//! 尺度由 [`largest`] 求出，保证有限。
#![allow(dead_code)] // 每个测试只用其中一部分

use contact_rs::influence::{elastic_piecewise_constant, ElasticParams, GridSpec};
use contact_rs::normal::UniformGrid;
use contact_rs::tangential::{
    Creepage, ElementState, SteadyRollingInitial, SteadyRollingProblem, SteadyRollingSolverParams,
    TangentialSolution,
};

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

/// 按格心位置积分切向面力，核对接触集、合力及绕原点的力矩。
pub fn assert_balance(p: &SteadyRollingProblem<'_>, sol: &TangentialSolution) {
    let g = p.grid;
    assert_full(sol, g.mx * g.my);
    let mut integral = [0.; 3];
    let mut scale = [0.; 3];
    for (i, &inside) in p.in_contact.iter().enumerate() {
        assert_eq!(sol.state[i] != ElementState::Exterior, inside, "接触集 {i}");
        let x = p.x0 + (i % g.mx) as f64 * g.dx;
        let y = p.y0 + (i / g.mx) as f64 * g.dy;
        let (px, py) = (sol.px[i], sol.py[i]);
        integral[0] += px;
        integral[1] += py;
        integral[2] += x * py - y * px;
        scale[0] += px.abs();
        scale[1] += py.abs();
        scale[2] += (x * py).abs() + (y * px).abs();
    }
    let area = g.dx * g.dy;
    // 用各项绝对值之和估计舍入，允许正负贡献在求和时相消。
    for (k, value) in [sol.fx, sol.fy, sol.mz].into_iter().enumerate() {
        let tol = 8. * f64::EPSILON * sol.state.len() as f64 * scale[k] * area;
        assert!(
            !exceeds(gap(value, area * integral[k]), tol),
            "面力积分 {k}"
        );
    }
}

/// 全滑移长条的验收标准：面力误差（相对于最大面力）与合力误差（相对于摩擦力上限）。
pub fn sliding_limits(eps: f64) -> (f64, f64) {
    ((300. * eps).min(0.02), (30. * eps).min(1e-3))
}

/// 合力与力矩的误差，相对于摩擦力上限 `bound`；力矩除以长度 `arm`。
pub fn load_error(a: &TangentialSolution, b: &TangentialSolution, bound: f64, arm: f64) -> f64 {
    let force = (a.fx - b.fx).hypot(a.fy - b.fy);
    worst(force, gap(a.mz, b.mz) / arm) / bound
}

/// 整行刚好都在滑移的单行接触，由纯纵向蠕滑的解热启动，横向蠕滑率取纵向的 6%。面力停在摩擦界上，
/// 每次扫描中各单元只转过很小的角度；库在 eps = 1e-3 时第一次扫描后就报告收敛，合力仍是原来的方向
/// （LEDGER L-063）。
///
/// 接触区有 512 个单元，首尾各留 `margin` 个空列。`solve` 用给定的初值求解。
pub fn check_warm_started_sliding(
    margin: usize,
    solve: impl Fn(&SteadyRollingProblem<'_>, Option<&SteadyRollingInitial<'_>>) -> TangentialSolution,
) {
    const N: usize = 512;
    let grid = UniformGrid {
        mx: N + 2 * margin,
        my: 1,
        dx: 0.1,
        dy: 0.01,
    };
    let influence = elastic_piecewise_constant(
        ElasticParams { ak: 0., nu: 0.28 },
        GridSpec {
            mx: grid.mx,
            my: 1,
            dx: grid.dx,
            dy: grid.dy,
            xshift: 0.,
            yshift: 0.,
        },
    )
    .expect("影响系数");
    let mut pressure = vec![0.; grid.mx];
    for (i, p) in pressure.iter_mut().skip(margin).take(N).enumerate() {
        *p = 230. / 0.3 * (N - i) as f64 / N as f64;
    }
    let in_contact: Vec<bool> = pressure.iter().map(|&p| p > 0.).collect();
    let problem = |ceta, eps, maxgs| SteadyRollingProblem {
        grid,
        x0: -0.05 * (grid.mx - 1) as f64,
        y0: 0.,
        influence: &influence,
        shear_modulus: 82_000.,
        normal_pressure: &pressure,
        in_contact: &in_contact,
        friction: 0.3,
        creepage: Creepage {
            cksi: -5.2e-6,
            ceta,
            cphi: 0.,
        },
        chi: 0.,
        solver: SteadyRollingSolverParams {
            maxgs,
            maxin: 20,
            eps,
        },
    };
    let start = solve(&problem(0., 1e-10, 9999), None);
    let exact = solve(&problem(3.15e-7, 1e-10, 9999), None);
    assert!(start.converged && exact.converged);
    assert_balance(&problem(0., 1e-10, 9999), &start);
    assert_balance(&problem(3.15e-7, 1e-10, 9999), &exact);
    // 由各单元转角的方程独立求出的合力与力矩
    assert!(gap(exact.fx, 58.85329) <= 1e-5, "Fx = {}", exact.fx);
    assert!(gap(exact.fy, -4.08585) <= 1e-5, "Fy = {}", exact.fy);
    assert!(gap(exact.mz, 34.2188) <= 1e-4, "Mz = {}", exact.mz);
    let initial = SteadyRollingInitial {
        px: &start.px,
        py: &start.py,
        state: &start.state,
    };
    for eps in [1e-3, 1e-5] {
        let p = problem(3.15e-7, eps, 999);
        let sol = solve(&p, Some(&initial));
        assert_balance(&p, &sol);
        // 纯纵向的初值已给出整行的面力大小，首扫只需调整方向。
        assert!(sol.history[0].dif < exact.history[0].dif, "未使用热启动");
        assert_eq!(sol.state, exact.state, "全滑移长条的粘滑划分");
        let field = worst(
            difference(&sol.px, &exact.px),
            difference(&sol.py, &exact.py),
        ) / largest(exact.px.iter().chain(&exact.py));
        let bound = 0.3 * pressure.iter().sum::<f64>() * grid.dx * grid.dy;
        let load = load_error(&sol, &exact, bound, 0.5 * N as f64 * grid.dx);
        println!(
            "热启动，eps = {eps:e}：{} 次扫描，Fy = {:.4} N，应为 {:.4} N，面力误差 {field:.1e}·qmax，\
             合力误差 {load:.1e}·μFn",
            sol.inner_iterations, sol.fy, exact.fy
        );
        let limits = sliding_limits(eps);
        assert!(sol.converged, "eps = {eps:e}");
        assert!(field <= limits.0 && load <= limits.1, "eps = {eps:e}");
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
