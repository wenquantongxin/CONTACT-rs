//! 稳态滚动的影响系数、状态码与面力积分核对。
use crate::support::{assert_full, difference, exceeds, gap, largest, worst};
use contact_rs::influence::{elastic_piecewise_constant, ElasticParams, GridSpec, InfluenceMatrix};
use contact_rs::normal::UniformGrid;
use contact_rs::tangential::{
    Creepage, ElementState, SteadyRollingInitial, SteadyRollingProblem, SteadyRollingSolverParams,
    TangentialSolution,
};

pub fn state_code(s: ElementState) -> u8 {
    match s {
        ElementState::Exterior => 0,
        ElementState::Adhesion => 1,
        ElementState::Slip => 2,
    }
}

pub fn elastic(g: UniformGrid, nu: f64) -> InfluenceMatrix {
    elastic_piecewise_constant(
        ElasticParams { ak: 0., nu },
        GridSpec {
            mx: g.mx,
            my: g.my,
            dx: g.dx,
            dy: g.dy,
            xshift: 0.,
            yshift: 0.,
        },
    )
    .expect("影响系数")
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
#[allow(dead_code)] // 仅 SteadyGS 与 ConvexGS 使用传入的初值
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
    let influence = elastic(grid, 0.28);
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
