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
    solve_steady_rolling, solve_steady_rolling_from, solve_steady_rolling_with_algorithm, GdStats,
    RollingAlgorithm, SteadyRollingInitial, TangentialSolution,
};
use gdsteady::{
    assert_balance, assert_full, assert_still, creeping, difference, error, errors, f, gap,
    largest, problem, random_request, runs, shapes, sliding, u, within_limits, worst, Kind, Random,
    Run, HARD,
};
use std::sync::atomic::{AtomicUsize, Ordering};
use std::sync::Mutex;

const CONVOLUTIONS: [Convolution; 2] = [Convolution::Direct, Convolution::Fft];

/// 直接求和的开销随接触单元数的平方增长，大的接触区只用 FFT。
fn convolutions(r: &TangentialRequest) -> &'static [Convolution] {
    let elements = r.in_contact.iter().filter(|&&c| c).count();
    &CONVOLUTIONS[usize::from(elements > 500)..]
}

fn solve(r: &TangentialRequest, convolution: Convolution) -> (TangentialSolution, GdStats) {
    solve_from(r, None, convolution)
}

fn solve_from(
    r: &TangentialRequest,
    initial: Option<&SteadyRollingInitial<'_>>,
    convolution: Convolution,
) -> (TangentialSolution, GdStats) {
    let mut stats = GdStats::default();
    let algorithm = RollingAlgorithm::GdSteady(convolution);
    let sol = solve_steady_rolling_with_algorithm(&problem(r), initial, algorithm, &mut stats)
        .expect("稳态滚动求解");
    assert_full(&sol, r.in_contact.len());
    (sol, stats)
}

/// 各个场与合力的位模式，逐场比较。
fn bits(sol: &TangentialSolution) -> [Vec<u64>; 5] {
    let resultant = [sol.fx, sol.fy, sol.mz];
    [&sol.px[..], &sol.py, &sol.sx, &sol.sy, &resultant]
        .map(|field| field.iter().map(|v| v.to_bits()).collect())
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

/// 逐步对照日志中收敛量高于舍入误差水平的全部各步。返回对照的步数。
fn compare_history(run: &Run, sol: &TangentialSolution) -> usize {
    let tag = &run.tag;
    assert_eq!(sol.history.len(), sol.inner_iterations, "{tag}：记录数");
    let mut compared = 0;
    for row in &run.history {
        let (step, dif, difid) = (u(row, "itgd"), f(row, "dif"), f(row, "difid"));
        if dif < 1e-9 * difid / run.eps {
            continue;
        }
        let h = sol
            .history
            .iter()
            .find(|h| (h.call, h.iteration) == (1, step))
            .unwrap_or_else(|| panic!("{tag}：没有第 {step} 步的记录"));
        assert_eq!(
            (h.adhesion, h.slip),
            (u(row, "nadh"), u(row, "nslip")),
            "{tag}：第 {step} 步的粘滑单元数"
        );
        // 日志只有三位有效数字
        for (value, logged) in [(h.dif, dif), (h.difid, difid)] {
            assert!(
                (value - logged).abs() <= 6e-3 * logged,
                "{tag}：第 {step} 步的收敛量 {value} 与日志 {logged}"
            );
        }
        compared += 1;
    }
    assert!(compared > 0, "{tag}：没有可对照的步");
    compared
}

#[test]
fn t_d1_iterations_match_library() {
    let (mut count, mut steps, mut most) = (0, 0, 0f64);
    for run in runs().iter().filter(|r| "ACW".contains(r.group())) {
        let request = run.request();
        for convolution in CONVOLUTIONS {
            let tag = &run.tag;
            let (sol, stats) = solve(&request, convolution);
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
            most = worst(most, dq / run.tolerance());
        }
        count += 1;
    }
    assert_eq!(count, 43, "运行数");
    println!("T-D1：{count} 次运行，逐步对照 {steps} 步，面力差最多为容差的 {most:.2}");
}

#[test]
fn t_d2_strips_steered_by_rounding() {
    let mut count = 0;
    for run in runs().iter().filter(|r| r.group() == 'P') {
        let request = run.request();
        for convolution in CONVOLUTIONS {
            let (sol, stats) = solve(&request, convolution);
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
    assert_eq!(count, 4, "运行数");
}

// ---------------------------------------------------------------------------------------------
// T-D3、T-D4：库的 GDsteady 出错的问题，对照库的 SteadyGS

#[test]
fn t_d3_unsupported_problems_use_steady_gs() {
    let mut count = 0;
    for run in runs().iter().filter(|r| r.group() == 'E') {
        for convolution in CONVOLUTIONS {
            let (sol, stats) = solve(&run.request(), convolution);
            let dq = run.compare(&sol, 1e-11);
            println!("T-D3 {} {convolution:?}：|Δq| {dq:.1e}", run.tag);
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
            let (sol, stats) = solve(&run.request(), convolution);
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
    assert_eq!(count, 7, "运行数");
}

// ---------------------------------------------------------------------------------------------
// T-D5：module 3 全路径

fn undeformed(run: &Run) -> Vec<f64> {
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
        let h = undeformed(run);
        let mu = f(c, "mu");
        let value = f(c, "value");
        let mut work = ContactWorkspace::default();
        work.algorithm = RollingAlgorithm::GdSteady(Convolution::Fft);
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
        assert!(out.normal_converged && out.tangential_converged, "{tag}");
        let [pn, px, py, _, _] = &run.fields;
        let (pmax, qmax) = (largest(pn), largest(px.iter().chain(py)));
        let dpn = difference(&out.pn, pn);
        let dq = worst(difference(&out.px, px), difference(&out.py, py));
        println!(
            "T-D5 {tag}：|Δpn| {:.1e}·pmax，|Δq| {:.1e}·qmax",
            dpn / pmax,
            dq / qmax
        );
        assert!(dpn <= 1e-9 * pmax, "{tag}：压力相差 {dpn:e}");
        // 压力差经 q = μ·pn 传入面力
        assert!(
            dq <= run.tolerance() * qmax + 2. * mu * dpn,
            "{tag}：面力相差 {dq:e}"
        );
        let friction = mu * f(&run.result, "fn");
        let g = run.grid;
        let reach = 0.5 * (g.mx as f64 * g.dx).hypot(g.my as f64 * g.dy);
        let limit = run.tolerance() * friction;
        let mz = f(&run.result, "mz");
        // 库把小于 0.5·eps·μFn 的力矩输出为零
        let zeroed = if mz == 0. {
            0.5 * run.eps * friction
        } else {
            0.
        };
        for (name, value, tolerance) in [
            ("fn", out.contact_forces[0], 1e-9 * friction / mu),
            ("fx", out.contact_forces[1], limit),
            ("fy", out.contact_forces[2], limit),
            ("mz", out.contact_forces[3], limit * reach + zeroed),
            ("pen", out.pen, 1e-9 * f(&run.result, "pen")),
        ] {
            let d = gap(value, f(&run.result, name));
            assert!(
                d <= tolerance,
                "{tag}：{name} 相差 {d:e}，容差 {tolerance:e}"
            );
        }
        count += 1;
    }
    assert_eq!(count, 29, "运行数");
}

// ---------------------------------------------------------------------------------------------
// T-D6：随机问题与 SteadyGS 互校

#[test]
fn t_d6_random_problems_agree_with_steady_gs() {
    let kinds = [Kind::General, Kind::Symmetric, Kind::Strip];
    let ordinary = (0..1800).map(|i| (kinds[i % 3], i as u64));
    let problems: Vec<_> = HARD.into_iter().chain(ordinary).collect();
    let next = AtomicUsize::new(0);
    // GDsteady 求解数、停滞数、未收敛数、最大误差
    let total = Mutex::new((0, 0, 0, 0f64));
    let threads = std::thread::available_parallelism().map_or(1, |n| n.get());
    std::thread::scope(|scope| {
        for _ in 0..threads {
            scope.spawn(|| loop {
                let k = next.fetch_add(1, Ordering::Relaxed);
                let Some(&(kind, seed)) = problems.get(k) else {
                    break;
                };
                let request = random_request(&mut Random::new(seed), kind);
                if !request.in_contact.contains(&true) {
                    continue;
                }
                let (sol, stats) = solve(&request, CONVOLUTIONS[seed as usize % 2]);
                let e = if sol.converged {
                    error(&request, &sol) / request.solver.eps
                } else {
                    0.
                };
                assert!(e <= 300., "{kind:?} 问题，种子 {seed}：误差 {e:.1e} eps");
                assert!(
                    k >= HARD.len() || stats.stagnations == 1,
                    "种子 {seed} 没有被发现"
                );
                let mut t = total.lock().unwrap();
                t.0 += stats.calls;
                t.1 += stats.stagnations;
                t.2 += usize::from(!sol.converged);
                t.3 = worst(t.3, e);
            });
        }
    });
    let (count, stalled, open, most) = total.into_inner().unwrap();
    println!(
        "T-D6：GDsteady 求解 {count} 个随机问题，{stalled} 个停滞后由 SteadyGS 接续，\
         {open} 个到达迭代上限，收敛的解误差不超过 {most:.0} eps"
    );
    assert!(count >= 1500, "GDsteady 只求解了 {count} 个");
    assert!(open <= 10, "{open} 个问题没有收敛");
}

// ---------------------------------------------------------------------------------------------
// T-D9、T-D11 至 T-D13：收敛时的核对与初值

/// 每个粘着单元的残余滑移都很小，沿一行累积起来却使面力相差很多时，由 SteadyGS 接续。
#[test]
fn t_d9_slip_accumulated_along_the_rows_is_checked() {
    for (name, stalls, request) in shapes() {
        for &convolution in convolutions(&request) {
            let tag = format!("{name}，{convolution:?}");
            let (sol, stats) = solve(&request, convolution);
            assert!(sol.converged, "{tag}");
            assert_eq!(
                (stats.calls, stats.unsupported, stats.stagnations),
                (1, 0, usize::from(stalls)),
                "{tag}"
            );
            let e = error(&request, &sol) / request.solver.eps;
            assert!(e <= 300., "{tag}：误差 {e:.1e} eps");
        }
    }
}

/// 没有通过收敛时的核对的问题由 SteadyGS 从零面力求解，与直接使用 SteadyGS 逐位相同。
fn assert_restarted(tag: &str, request: &TangentialRequest, sol: &TangentialSolution) {
    let direct = solve_steady_rolling(&problem(request)).unwrap();
    assert_eq!(bits(sol), bits(&direct), "{tag}");
    assert_eq!(
        (&sol.state, sol.converged, sol.inner_iterations),
        (&direct.state, direct.converged, direct.inner_iterations),
        "{tag}"
    );
}

/// 整行刚好都在滑移、横向蠕滑率很小时，滑移方向还没有收敛就停止的解由 SteadyGS 重新求解。
#[test]
fn t_d12_sliding_direction_is_checked() {
    for (name, request) in sliding() {
        for convolution in CONVOLUTIONS {
            let tag = format!("{name}，{convolution:?}");
            let (sol, stats) = solve(&request, convolution);
            assert!(sol.converged, "{tag}");
            assert_eq!((stats.calls, stats.stagnations), (1, 1), "{tag}");
            let (field, load) = errors(&request, &sol);
            println!("T-D12 {tag}：面力误差 {field:.1e}·qmax，合力误差 {load:.1e}·μFn");
            assert!(within_limits(&request, (field, load)), "{tag}");
            assert_restarted(&tag, &request, &sol);
        }
    }
}

/// 蠕滑率极小时初始残差低于 1e-12，面力仍要求解；蠕滑率为零时不迭代。
#[test]
fn t_d13_tiny_creepage_is_solved() {
    let request = creeping();
    let mut still = request.clone();
    still.creepage.ceta = 0.;
    for convolution in CONVOLUTIONS {
        let (sol, _) = solve(&request, convolution);
        assert!(sol.converged && sol.inner_iterations > 0, "{convolution:?}");
        let (field, load) = errors(&request, &sol);
        println!("T-D13 {convolution:?}：面力误差 {field:.1e}·qmax，合力误差 {load:.1e}·μFn");
        assert_balance(&problem(&request), &sol);
        assert!(within_limits(&request, (field, load)), "{convolution:?}");
        let (sol, stats) = solve(&still, convolution);
        assert_still(&still, &sol);
        assert_eq!((stats.iterations, stats.fallbacks), (0, 0));
    }
}

/// GDsteady 总从零面力开始，不用给出的初值，停滞后也不用。改由 SteadyGS 求解时，初值照常使用。
#[test]
fn t_d11_gdsteady_starts_from_zero() {
    let leading = runs().into_iter().filter(|r| r.group() == 'E');
    let leading = leading.map(|r| (r.tag.clone(), true, r.request()));
    let others = shapes().into_iter().map(|(name, _, r)| (name, false, r));
    for (name, unsupported, request) in others.chain(leading) {
        let mut other = request.clone();
        other.creepage.ceta = -3e-4;
        let start = solve_steady_rolling(&problem(&other)).unwrap();
        let initial = SteadyRollingInitial {
            px: &start.px,
            py: &start.py,
            state: &start.state,
        };
        for &convolution in convolutions(&request) {
            let tag = format!("{name}，{convolution:?}");
            let (warm, stats) = solve_from(&request, Some(&initial), convolution);
            let expected = if unsupported {
                solve_steady_rolling_from(&problem(&request), &initial).unwrap()
            } else {
                solve(&request, convolution).0
            };
            assert_eq!(stats.unsupported, usize::from(unsupported), "{tag}");
            assert_eq!(bits(&warm), bits(&expected), "{tag}");
            assert_eq!(
                (&warm.state, warm.converged),
                (&expected.state, expected.converged),
                "{tag}"
            );
            assert_eq!(warm.inner_iterations, expected.inner_iterations, "{tag}");
        }
    }
}
