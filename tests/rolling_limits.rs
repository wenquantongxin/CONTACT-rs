//! 稳态滚动的四个精度边界（LEDGER L-065 至 L-068）。参照解用冷启动的 SteadyGS。
//! 每例同时检查已记录的误差和改用 SteadyGS 或收紧容差后的误差。
mod support;

use contact_rs::influence::{elastic_piecewise_constant, Convolution, ElasticParams, GridSpec};
use contact_rs::normal::UniformGrid;
use contact_rs::tangential::{
    solve_steady_rolling_with_algorithm, Creepage, GdStats, RollingAlgorithm, SteadyRollingInitial,
    SteadyRollingProblem, SteadyRollingSolverParams,
};
use support::{assert_balance, difference, largest, worst};

struct Case {
    name: &'static str,
    grid: UniformGrid,
    nu: f64,
    pressure: fn(usize) -> f64,
    creep: [f64; 3],
    previous: Option<[f64; 3]>,
    algorithm: RollingAlgorithm,
    eps: f64,
    // 面力误差（qmax < 1e-6 MPa 时用 MPa，否则相对 qmax）、合力误差（相对 μFn）。
    limits: [f64; 2],
}

#[test]
fn rolling_accuracy_and_remedies() {
    let flat = |mx, my| UniformGrid {
        mx,
        my,
        dx: 0.1,
        dy: 0.1 * 0.05,
    };
    let gd = RollingAlgorithm::GdSteady(Convolution::Fft);
    let convex = RollingAlgorithm::ConvexGs {
        omegah: 0.1,
        omegas: 0.1,
    };
    let eta = 1.281043360527801e-4;
    let xi = -9.162679560353118e-5;
    let cases = [
        Case {
            name: "L-065",
            grid: flat(78, 7),
            nu: 0.46,
            pressure: |_| 900.,
            creep: [
                -5.6307064056488495e-5,
                1.3225973490119057e-4,
                4.3072696001689906e-5,
            ],
            previous: None,
            algorithm: gd,
            eps: 1e-5,
            limits: [0.00352, 1.49e-6],
        },
        Case {
            name: "L-066",
            grid: flat(50, 3),
            nu: 0.47,
            pressure: |_| 900.,
            creep: [0., eta, 0.],
            previous: Some([0., 1.2 * eta, 0.]),
            algorithm: convex,
            eps: 1e-5,
            limits: [0.00490, 1.44e-5],
        },
        Case {
            name: "L-067",
            grid: flat(8, 1),
            nu: 0.49,
            pressure: |ix| 150. * (7 - ix) as f64,
            creep: [xi, 1.191864177186558e-8, 7.945761181243718e-8],
            previous: Some([xi, 0., 0.]),
            algorithm: convex,
            eps: 1e-5,
            limits: [2.33e-4, 3.14e-4],
        },
        Case {
            name: "L-068",
            grid: UniformGrid {
                mx: 3,
                my: 1,
                dx: 0.1,
                dy: 0.1,
            },
            nu: 0.28,
            pressure: |_| 900.,
            creep: [0., -1.25e-14, 0.],
            previous: None,
            algorithm: gd,
            eps: 1e-3,
            limits: [1.43e-9, 5.29e-12],
        },
    ];
    for case in cases {
        check(case);
    }
}

fn check(case: Case) {
    let grid = case.grid;
    let UniformGrid { mx, my, dx, dy } = grid;
    let influence = elastic_piecewise_constant(
        ElasticParams {
            ak: 0.,
            nu: case.nu,
        },
        GridSpec {
            mx,
            my,
            dx,
            dy,
            xshift: 0.,
            yshift: 0.,
        },
    )
    .unwrap();
    let pn: Vec<_> = (0..mx * my)
        .map(|i| match i % mx {
            ix if ix > 0 && ix < mx - 1 => (case.pressure)(ix),
            _ => 0.,
        })
        .collect();
    let mask: Vec<_> = pn.iter().map(|&p| p > 0.).collect();
    let bound = 0.3 * dx * dy * pn.iter().sum::<f64>();
    let solve = |[cksi, ceta, cphi]: [f64; 3],
                 eps,
                 algorithm,
                 initial: Option<&SteadyRollingInitial<'_>>| {
        let p = SteadyRollingProblem {
            grid,
            x0: -0.5 * dx * (mx - 1) as f64,
            y0: -0.5 * dy * (my - 1) as f64,
            influence: &influence,
            shear_modulus: 82_000.,
            normal_pressure: &pn,
            in_contact: &mask,
            friction: 0.3,
            creepage: Creepage { cksi, ceta, cphi },
            chi: 0.,
            solver: SteadyRollingSolverParams {
                eps,
                maxgs: 9999,
                maxin: 20,
            },
        };
        let sol =
            solve_steady_rolling_with_algorithm(&p, initial, algorithm, &mut GdStats::default())
                .unwrap();
        assert!(sol.converged, "{} {algorithm:?} eps={eps:e}", case.name);
        assert_balance(&p, &sol);
        sol
    };
    let gs = RollingAlgorithm::SteadyGs;
    let reference = solve(case.creep, 1e-11, gs, None);
    let previous = case.previous.map(|c| solve(c, 1e-10, gs, None));
    let initial = previous.as_ref().map(|s| SteadyRollingInitial {
        px: &s.px,
        py: &s.py,
        state: &s.state,
    });
    let peak = largest(reference.px.iter().chain(&reference.py));
    assert!(peak > 0.);
    let absolute = peak < 1e-6;
    assert_eq!(absolute, case.name == "L-068", "参照面力的量级");
    let scale = if absolute { 1. } else { peak };
    // 规避后按原工况的目标判定，极小非零面力另查绝对误差。
    let target = if absolute {
        [1e-12, 1e-14]
    } else {
        [0.003, 0.0003]
    };
    for (alg, eps, [q_limit, f_limit]) in [
        (case.algorithm, case.eps, case.limits),
        (gs, case.eps, target),
        (case.algorithm, 1e-6, target),
    ] {
        let sol = solve(case.creep, eps, alg, initial.as_ref());
        let q = worst(
            difference(&sol.px, &reference.px),
            difference(&sol.py, &reference.py),
        ) / scale;
        let f = (sol.fx - reference.fx).hypot(sol.fy - reference.fy) / bound;
        let unit = if absolute { "MPa" } else { "·qmax" };
        println!(
            "{} {alg:?} eps={eps:e} 面力差 {q:.6e}{unit}，合力差 {f:.6e}·μFn",
            case.name
        );
        assert!(
            q <= q_limit && f <= f_limit,
            "{} {alg:?} eps={eps:e} Δq={q:e} ΔF={f:e}",
            case.name
        );
    }
}
