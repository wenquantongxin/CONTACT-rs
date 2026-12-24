//! 稳态滚动 GDsteady 验收：对照 Fortran 库基线，并与 SteadyGS 互校。
//!
//! 参照数据与随机问题见 `tests/gdsteady/mod.rs`，判据与容差依据见
//! `docs/migration/specs/gdsteady.md` 第 6 节。
//! 运行 `cargo test --release --test gdsteady_acceptance -- --nocapture` 查看统计结果。

mod gdsteady;

use contact_rs::influence::Convolution;
use contact_rs::module3::{
    solve_patch_with_workspace, ContactWorkspace, NormalControl, PatchProblem, PotentialContact,
    TangentialRequest,
};
use contact_rs::tangential::{
    solve_steady_rolling_with_algorithm, GdParams, GdStats, RollingAlgorithm, TangentialSolution,
};
use gdsteady::{
    difference, error, f, largest, problem, random_params, random_request, runs, u, Kind, Random,
    Run, HARD,
};
use std::sync::atomic::{AtomicUsize, Ordering};
use std::sync::Mutex;

const CONVOLUTIONS: [Convolution; 2] = [Convolution::Direct, Convolution::Fft];

fn solve(r: &TangentialRequest, params: GdParams) -> (TangentialSolution, GdStats) {
    let mut stats = GdStats::default();
    let algorithm = RollingAlgorithm::GdSteady(params);
    let sol = solve_steady_rolling_with_algorithm(&problem(r), None, algorithm, &mut stats)
        .expect("稳态滚动求解");
    (sol, stats)
}

/// 迭代的结束方式与库相同：收敛，或停滞后由 SteadyGS 接续。
fn assert_same_ending(run: &Run, sol: &TangentialSolution, stats: &GdStats) {
    let tag = &run.tag;
    let stalled = usize::from(run.result["ending"] != "ok");
    let expected = GdStats {
        calls: 1,
        fallbacks: stalled,
        stagnations: stalled,
        ..Default::default()
    };
    let seen = GdStats {
        calls: stats.calls,
        fallbacks: stats.fallbacks,
        stagnations: stats.stagnations,
        unsupported: stats.unsupported,
        line_failures: stats.line_failures,
        ..Default::default()
    };
    assert_eq!(seen, expected, "{tag}：结束方式");
    assert_eq!(sol.tang_iterations, u(&run.result, "ittang"), "{tag}：TANG");
    let sweeps = if stalled == 1 {
        u(&run.result, "gs")
    } else {
        stats.iterations
    };
    assert_eq!(sol.inner_iterations, sweeps, "{tag}：迭代数");
}

// ---------------------------------------------------------------------------------------------
// T-D1、T-D2：给定库的法向解，对照库的 GDsteady

/// 逐步对照日志，直到收敛量降到舍入误差的水平。返回对照的步数。
fn compare_history(run: &Run, sol: &TangentialSolution) -> usize {
    let tag = &run.tag;
    let mut compared = 0;
    for (h, row) in sol.history.iter().zip(&run.history) {
        let (dif, difid) = (f(row, "dif"), f(row, "difid"));
        if dif < 1e-9 * difid / run.eps {
            break;
        }
        assert_eq!(
            (h.iteration, h.adhesion, h.slip),
            (u(row, "itgd"), u(row, "nadh"), u(row, "nslip")),
            "{tag}：第 {} 步",
            h.iteration
        );
        // 日志只有三位有效数字
        for (value, logged) in [(h.dif, dif), (h.difid, difid)] {
            assert!(
                (value - logged).abs() <= 6e-3 * logged,
                "{tag}：第 {} 步的收敛量 {value} 与日志 {logged}",
                h.iteration
            );
        }
        compared += 1;
    }
    compared
}

#[test]
fn t_d1_iterations_match_library() {
    let (mut count, mut steps, mut worst) = (0, 0, 0f64);
    for run in runs().iter().filter(|r| "ABCW".contains(r.group())) {
        if run.case["case"] == "B4_fallback" {
            continue;
        }
        let request = run.request();
        for convolution in CONVOLUTIONS {
            let tag = &run.tag;
            let (sol, stats) = solve(&request, run.params(convolution));
            let dq = run.compare(&sol, run.tolerance());
            assert_same_ending(run, &sol, &stats);
            assert_eq!(stats.down_steps, u(&run.result, "down"), "{tag}：E_down");
            run.assert_steps(stats.iterations);
            assert_eq!(sol.converged, run.case["case"] != "C3_limit", "{tag}");
            let stable = run.spread() <= 1e-11 && stats.fallbacks == 0;
            let compared = if stable {
                compare_history(run, &sol)
            } else {
                0
            };
            println!(
                "T-D1 {tag} {convolution:?}：{} 步，库 {} 步，逐步对照 {compared} 步，线搜索 {} 次，\
                 库 {} 次，|Δq| {dq:.1e}",
                stats.iterations, run.result["steps"], stats.line_trials, run.result["trials"]
            );
            steps += compared;
            worst = worst.max(dq / run.tolerance());
        }
        count += 1;
    }
    assert_eq!(count, 47, "运行数");
    println!("T-D1：{count} 次运行，逐步对照 {steps} 步，面力差最多为容差的 {worst:.2}");
}

#[test]
fn t_d2_strips_steered_by_rounding() {
    let mut count = 0;
    for run in runs()
        .iter()
        .filter(|r| r.group() == 'P' || r.case["case"] == "B4_fallback")
    {
        let request = run.request();
        for convolution in CONVOLUTIONS {
            let (sol, stats) = solve(&request, run.params(convolution));
            let dq = run.compare(&sol, 100. * run.eps);
            assert_same_ending(run, &sol, &stats);
            assert!(sol.converged, "{}", run.tag);
            println!(
                "T-D2 {} {convolution:?}：{} 步，库 {} 步，|Δq| {:.1} eps",
                run.tag,
                stats.iterations,
                run.result["steps"],
                dq / run.eps
            );
        }
        count += 1;
    }
    assert_eq!(count, 5, "运行数");
}

// ---------------------------------------------------------------------------------------------
// T-D3、T-D4：库的 GDsteady 出错的问题，对照库的 SteadyGS

#[test]
fn t_d3_leading_edge_contact_uses_steady_gs() {
    let mut count = 0;
    for run in runs().iter().filter(|r| r.group() == 'E') {
        for convolution in CONVOLUTIONS {
            let (sol, stats) = solve(&run.request(), run.params(convolution));
            run.compare(&sol, 1e-11);
            assert!(sol.converged);
            assert_eq!(
                (stats.calls, stats.unsupported, stats.fallbacks),
                (0, 1, 1),
                "{}",
                run.tag
            );
        }
        count += 1;
    }
    assert_eq!(count, 2, "运行数");
}

#[test]
fn t_d4_silent_errors_of_the_library() {
    let mut count = 0;
    for run in runs().iter().filter(|r| r.group() == 'S') {
        let load = f(&run.case, "mu") * f(&run.result, "fn");
        let off = (f(&run.result, "gd_fx") - f(&run.result, "fx"))
            .hypot(f(&run.result, "gd_fy") - f(&run.result, "fy"));
        for convolution in CONVOLUTIONS {
            let (sol, stats) = solve(&run.request(), run.params(convolution));
            let dq = run.compare(&sol, 100. * run.eps);
            assert!(sol.converged, "{}", run.tag);
            println!(
                "T-D4 {} {convolution:?}：|Δq| {:.1} eps，停滞 {} 次；库的 GDsteady 合力相差 {:.1e}·μFn",
                run.tag,
                dq / run.eps,
                stats.stagnations,
                off / load
            );
        }
        count += 1;
    }
    assert_eq!(count, 6, "运行数");
}

// ---------------------------------------------------------------------------------------------
// T-D5：module 3 全路径

fn gap(run: &Run) -> Vec<f64> {
    let (c, g) = (&run.case, run.grid);
    let bumps: Vec<[f64; 5]> = [
        ["a1", "b1", "xc1", "yc1", "d1"],
        ["a2", "b2", "xc2", "yc2", "d2"],
    ]
    .iter()
    .filter(|names| !c[names[0]].is_empty())
    .map(|names| names.map(|n| f(c, n)))
    .collect();
    (0..g.mx * g.my)
        .map(|i| {
            let x = f(c, "x0") + (i % g.mx) as f64 * g.dx;
            let y = f(c, "y0") + (i / g.mx) as f64 * g.dy;
            bumps
                .iter()
                .map(|[a, b, xc, yc, d]| d + a * (x - xc) * (x - xc) + b * (y - yc) * (y - yc))
                .fold(f64::INFINITY, f64::min)
        })
        .collect()
}

#[test]
fn t_d5_module3_matches_library() {
    let mut count = 0;
    for run in runs().iter().filter(|r| r.group() == 'A') {
        let (c, tag) = (&run.case, &run.tag);
        let h = gap(run);
        let mu = f(c, "mu");
        let value = f(c, "value");
        let mut work = ContactWorkspace::default();
        work.algorithm = RollingAlgorithm::GdSteady(run.params(Convolution::Fft));
        let out = solve_patch_with_workspace(
            &PatchProblem {
                potential: PotentialContact::Grid {
                    grid: run.grid,
                    xc1: f(c, "x0"),
                    yc1: f(c, "y0"),
                    h: &h,
                },
                control: if c["control"] == "fn" {
                    NormalControl::Force(value)
                } else {
                    NormalControl::Penetration(value)
                },
                creepage: run.creepage(),
                veloc: 30_000.,
                chi: 0.,
                shear_modulus: 82_000.,
                poisson: 0.28,
                fstat: mu,
                fkin: mu,
                maxgs: u(c, "maxgs"),
                maxin: u(c, "maxin"),
                maxout: 1,
                eps: run.eps,
            },
            &mut work,
        )
        .unwrap_or_else(|e| panic!("{tag}：{e:?}"));
        assert_eq!(out.eldiv, run.el, "{tag}：单元状态");
        let gd = work.stats().gd;
        assert_eq!((gd.calls, gd.fallbacks), (1, 0), "{tag}");
        let [pn, px, py, _, _] = &run.fields;
        let (pmax, qmax) = (largest(pn), largest(px.iter().chain(py)));
        let dpn = difference(&out.pn, pn);
        let dq = difference(&out.px, px).max(difference(&out.py, py));
        println!(
            "T-D5 {tag}：|Δpn| {:.1e}·pmax，|Δq| {:.1e}·qmax",
            dpn / pmax,
            dq / qmax
        );
        assert!(dpn <= 1e3 * run.eps * pmax, "{tag}：压力相差 {dpn:e}");
        assert!(
            dq <= 1e2 * run.eps * qmax + 2. * mu * dpn,
            "{tag}：面力相差 {dq:e}"
        );
        let load = f(&run.result, "fn");
        for (k, name) in ["fn", "fx", "fy"].iter().enumerate() {
            let d = (out.contact_forces[k] - f(&run.result, name)).abs();
            assert!(d <= 1e3 * run.eps * load, "{tag}：{name} 相差 {d:e}");
        }
        count += 1;
    }
    assert_eq!(count, 28, "运行数");
}

// ---------------------------------------------------------------------------------------------
// T-D6：随机问题与 SteadyGS 互校

#[test]
fn t_d6_random_problems_agree_with_steady_gs() {
    let kinds = [Kind::General, Kind::Symmetric, Kind::Strip];
    let ordinary = (0..1200).map(|i| (kinds[i % 3], i % 2 == 1, i as u64));
    let problems: Vec<_> = HARD.into_iter().chain(ordinary).collect();
    let next = AtomicUsize::new(0);
    // 求解数、停滞数、未收敛数、最大误差
    let total = Mutex::new((0, 0, 0, 0f64));
    let threads = std::thread::available_parallelism().map_or(1, |n| n.get());
    std::thread::scope(|scope| {
        for _ in 0..threads {
            scope.spawn(|| {
                while let Some(&(kind, varied, seed)) =
                    problems.get(next.fetch_add(1, Ordering::Relaxed))
                {
                    let mut r = Random::new(seed);
                    let request = random_request(&mut r, kind);
                    if !request.in_contact.contains(&true) {
                        continue;
                    }
                    let params = if varied {
                        random_params(&mut r)
                    } else {
                        GdParams::performance()
                    };
                    let (sol, stats) = solve(&request, params);
                    let e = if sol.converged {
                        error(&request, &sol) / request.solver.eps
                    } else {
                        0.
                    };
                    assert!(
                        e <= 300.,
                        "{kind:?} 问题，种子 {seed}：误差 {e:.1e} eps，{params:?}"
                    );
                    let mut t = total.lock().unwrap();
                    t.0 += 1;
                    t.1 += stats.stagnations;
                    t.2 += usize::from(!sol.converged);
                    t.3 = t.3.max(e);
                }
            });
        }
    });
    let (count, stalled, open, worst) = total.into_inner().unwrap();
    println!(
        "T-D6：{count} 个随机问题，{stalled} 个停滞后由 SteadyGS 接续，{open} 个到达迭代上限，\
         收敛的解误差不超过 {worst:.0} eps"
    );
    assert!(count >= 1200, "有接触的问题只有 {count} 个");
    assert!(open <= 10, "{open} 个问题没有收敛");
}
