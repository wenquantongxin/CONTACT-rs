use super::{elastic_piecewise_constant, matrix, problem, ElasticParams, GridSpec};
use crate::influence::InfluenceMatrix;
use crate::tangential::operators::{ContactData, Kernel};
use crate::tangential::rolling::relaxation;
use crate::tangential::*;
use std::f64::consts::PI;

fn rolling<'a>(
    m: &'a InfluenceMatrix,
    pn: &'a [f64],
    mask: &'a [bool],
) -> SteadyRollingProblem<'a> {
    let base = problem(m, pn, mask);
    SteadyRollingProblem {
        grid: base.grid,
        x0: base.x0,
        y0: base.y0,
        influence: m,
        shear_modulus: base.shear_modulus,
        normal_pressure: pn,
        in_contact: mask,
        friction: base.friction,
        creepage: Creepage {
            cksi: 0.0,
            ceta: 0.0,
            cphi: 0.0,
        },
        chi: 0.0,
        solver: SteadyRollingSolverParams {
            eps: 1e-12,
            ..Default::default()
        },
    }
}

#[test]
fn reflected_creepage_and_spin_mirror_the_solution() {
    let (mx, my) = (9, 5);
    let m = matrix(mx, my, 0.0, 0.0, 0.0);
    let pn: Vec<_> = (0..mx * my)
        .map(|i| {
            let x = i % mx;
            (x.min(mx - 1 - x) as f64) * (1.0 + 0.1 * (i / mx) as f64)
        })
        .collect();
    let mask: Vec<_> = pn.iter().map(|&v| v > 0.0).collect();
    let mut p = rolling(&m, &pn, &mask);
    p.creepage = Creepage {
        cksi: 0.008,
        ceta: -0.005,
        cphi: 0.003,
    };
    let a = solve_steady_rolling(&p).unwrap();
    p.chi = PI;
    p.creepage.cksi = -p.creepage.cksi;
    p.creepage.cphi = -p.creepage.cphi;
    let b = solve_steady_rolling(&p).unwrap();
    assert!(a.converged && b.converged);
    assert!(a.state.contains(&ElementState::Slip) && a.state.contains(&ElementState::Adhesion));
    assert_eq!(a.inner_iterations, b.inner_iterations);
    for i in 0..mx * my {
        let j = (i / mx) * mx + (mx - 1 - i % mx);
        assert_eq!(a.state[i], b.state[j]);
        assert!((a.px[i] + b.px[j]).abs() < 2e-12 && (a.py[i] - b.py[j]).abs() < 2e-12);
        assert!((a.sx[i] + b.sx[j]).abs() < 2e-12 && (a.sy[i] - b.sy[j]).abs() < 2e-12);
    }
}

#[test]
fn solver_defaults_relaxation_and_exact_iteration_limit() {
    assert_eq!(
        SteadyRollingSolverParams::default(),
        SteadyRollingSolverParams {
            maxgs: 999,
            maxin: 20,
            eps: 1e-5
        }
    );
    assert_eq!(relaxation(25, 100.0), [1.0, 1.0]);
    assert_eq!(relaxation(26, 5.0), [0.9, 1.0]);
    assert_eq!(relaxation(26, 15.0), [0.8, 0.8]);
    assert_eq!(relaxation(26, 16.0), [0.8, 0.6]);
    let m = matrix(3, 1, 0.0, 0.0, 0.0);
    let mut p = rolling(&m, &[0., 1., 0.], &[false, true, false]);
    p.solver.maxgs = 1;
    let zero = solve_steady_rolling(&p).unwrap();
    assert!(zero.converged);
    assert_eq!((zero.inner_iterations, zero.err), (1, 0.0));
    p.creepage.cksi = 0.01;
    let capped = solve_steady_rolling(&p).unwrap();
    assert!(!capped.converged);
    assert_eq!((capped.inner_iterations, capped.tang_iterations), (1, 1));
    p.in_contact = &[false; 3];
    let empty = solve_steady_rolling(&p).unwrap();
    assert_eq!(empty, TangentialSolution::empty(3));
}

#[test]
fn equality_with_the_stopping_threshold_requires_another_sweep() {
    let m = matrix(3, 1, 0.0, 0.0, 0.0);
    let mut p = rolling(&m, &[0., 1., 0.], &[false, true, false]);
    p.creepage.cksi = 1e-10;
    p.solver.maxgs = 1;
    let first = solve_steady_rolling(&p).unwrap().err;
    // 足够小的面力使 difid 的下限生效，设成与首次更新量完全相同。
    p.solver.eps = first / 1e-6;
    p.solver.maxgs = 2;
    let s = solve_steady_rolling(&p).unwrap();
    assert_eq!(s.history[0].dif, s.history[0].difid);
    assert_eq!(s.inner_iterations, 2);
    assert!(s.converged);
}

#[test]
fn reverse_spin_keeps_the_transverse_sixth_step_offset() {
    let m = matrix(3, 1, 0.0, 0.0, 0.0);
    let mut p = rolling(&m, &[0., 1., 0.], &[false, true, false]);
    p.chi = PI;
    p.creepage.cphi = 1.0;
    p.creepage.ceta = -(p.chi.cos() * p.grid.dx * (1.0 / 6.0));
    let s = solve_steady_rolling(&p).unwrap();
    assert_eq!(s.state[1], ElementState::Adhesion);
    assert!(s.px[1] > 0.0 && s.px[1] < 1e-12);
}

#[test]
fn rolling_checks_direction_tail_coupling_and_limits() {
    use TangentialError::*;
    let m = matrix(3, 2, 0.0, 0.0, 0.0);
    let mut p = rolling(&m, &[1.0; 6], &[false, true, false, false, false, true]);
    for chi in [1.0, f64::NAN, 0.01, -0.01] {
        p.chi = chi;
        assert_eq!(solve_steady_rolling(&p), Err(InvalidRollingDirection));
    }
    p.chi = PI;
    assert!(solve_steady_rolling(&p).unwrap().converged);
    p.chi = 0.0;
    p.in_contact = &[false, false, false, true, true, false];
    assert!(solve_steady_rolling(&p).unwrap().converged);
    p.in_contact = &[false, true, false, false, true, false];
    let coupled = matrix(3, 2, 0.0, 0.0, 0.1);
    assert_eq!(
        solve_steady_rolling(&SteadyRollingProblem {
            influence: &coupled,
            ..p
        }),
        Err(CouplingNotSupported)
    );
    for params in [
        SteadyRollingSolverParams {
            maxgs: 0,
            ..p.solver
        },
        SteadyRollingSolverParams {
            maxin: 0,
            ..p.solver
        },
        SteadyRollingSolverParams {
            eps: 1.0,
            ..p.solver
        },
    ] {
        assert_eq!(
            solve_steady_rolling(&SteadyRollingProblem {
                solver: params,
                ..p
            }),
            Err(InvalidSolverParams)
        );
    }
}

#[test]
fn displacement_sums_each_source_component_within_its_expanded_row() {
    let m = matrix(7, 5, 0., 0., 0.);
    let mut p = rolling(
        &m,
        &[1.0; 12],
        &[
            false, true, false, false, false, false, false, false, false, false, true, false,
        ],
    );
    p.grid.mx = 4;
    p.grid.my = 3;
    let k = Kernel::new(&ContactData::from(&p)).unwrap();
    let dp: Vec<_> = (0..12)
        .map(|i| [i as f64 + 0.125, -17.0 * (i as f64 - 2.0)])
        .collect();
    for target in &k.sites {
        let (x, y) = (target.index % 4, target.index / 4);
        let want = std::array::from_fn(|component| {
            let mut sum = 0.0;
            for (jy, row) in [(0, 0..3), (2, 1..4)] {
                let mut row_sums = [0.0; 2];
                for jx in row {
                    for (l, v) in dp[jx + 4 * jy].iter().enumerate() {
                        row_sums[l] += m.get(
                            x as isize - jx as isize,
                            y as isize - jy as isize,
                            component + 1,
                            l + 1,
                        ) * v;
                    }
                }
                sum = sum + row_sums[0] + row_sums[1];
            }
            sum * (1.0 / p.shear_modulus)
        });
        assert_eq!(k.difference_displacement(target, &dp), want);
    }
}

#[test]
fn an_explicit_cold_start_reproduces_the_sweep_and_a_warm_start_reuses_slip() {
    let mx = 7;
    let matrix = matrix(mx, 1, 0., 0., 0.);
    let pn = [0., 1., 2., 3., 2., 1., 0.];
    let mask = pn.map(|v| v > 0.);
    let mut p = rolling(&matrix, &pn, &mask);
    p.creepage.cksi = 0.5;
    let adhesion = mask.map(|b| {
        if b {
            ElementState::Adhesion
        } else {
            ElementState::Exterior
        }
    });
    let cold = solve_steady_rolling(&p).unwrap();
    let initial = SteadyRollingInitial {
        state: &adhesion,
        px: &[0.; 7],
        py: &[0.; 7],
    };
    assert_eq!(solve_steady_rolling_from(&p, &initial).unwrap(), cold);
    assert!(cold.state.contains(&ElementState::Slip));
    let hot = solve_steady_rolling_from(
        &p,
        &SteadyRollingInitial {
            state: &cold.state,
            px: &cold.px,
            py: &cold.py,
        },
    )
    .unwrap();
    assert_eq!(hot.state, cold.state);
    assert!(hot.inner_iterations < cold.inner_iterations);
    assert!((hot.fx - cold.fx).abs() < 1e-12);
    assert_eq!(
        solve_steady_rolling_from(
            &p,
            &SteadyRollingInitial {
                state: &[ElementState::Slip; 7],
                ..initial
            }
        ),
        Err(TangentialError::InvalidInitialState)
    );
}

#[test]
fn gd_zero_creep_and_unsupported_directions() {
    let m = matrix(4, 1, 0., 0., 0.);
    let mut p = rolling(&m, &[0., 1., 1., 1.], &[false, true, true, false]);
    let mut stats = GdStats::default();
    let gd = RollingAlgorithm::GdSteady(Convolution::Direct);
    let zero = solve_steady_rolling_with_algorithm(&p, None, gd, &mut stats).unwrap();
    assert!(zero.converged);
    assert_eq!((zero.fx, zero.fy, zero.mz), (0., 0., 0.));
    assert_eq!((stats.calls, stats.products, stats.iterations), (1, 1, 0));
    p.creepage.cksi = 0.001;
    p.chi = PI;
    assert_eq!(
        solve_steady_rolling_with_algorithm(&p, None, gd, &mut stats),
        solve_steady_rolling(&p)
    );
    p.chi = 0.;
    p.in_contact = &[false, true, true, true];
    assert_eq!(
        solve_steady_rolling_with_algorithm(&p, None, gd, &mut stats),
        solve_steady_rolling(&p)
    );
    assert_eq!((stats.calls, stats.fallbacks, stats.unsupported), (1, 2, 2));
}

#[test]
fn gd_small_initial_residual_must_also_satisfy_coulomb() {
    let m = matrix(3, 1, 0., 0., 0.);
    let mut p = rolling(&m, &[0., 1., 0.], &[false, true, false]);
    p.solver.eps = 1e-8;
    let gd = RollingAlgorithm::GdSteady(Convolution::Direct);
    let mut stats = GdStats::default();
    let zero = solve_steady_rolling_with_algorithm(&p, None, gd, &mut stats).unwrap();
    assert!(zero.converged);
    assert_eq!(zero.inner_iterations, 0);

    p.creepage.cksi = 5e-13; // D·dx·cksi = 7e-13，低于初始残差门槛。
    let sol = solve_steady_rolling_with_algorithm(&p, None, gd, &mut stats).unwrap();
    let exact =
        -p.grid.dx * p.creepage.cksi * p.shear_modulus / (m.get(0, 0, 1, 1) - m.get(1, 0, 1, 1));
    assert!(sol.converged && stats.iterations > 0);
    assert!((sol.px[1] - exact).abs() < 1e-10 * exact.abs());
}

fn strip_matrix(mx: usize, dx: f64, dy: f64) -> InfluenceMatrix {
    elastic_piecewise_constant(
        ElasticParams { ak: 0., nu: 0.28 },
        GridSpec {
            mx,
            my: 1,
            dx,
            dy,
            xshift: 0.,
            yshift: 0.,
        },
    )
    .unwrap()
}

#[test]
fn long_contact_factor_counts_contiguous_runs_within_one_row() {
    use crate::tangential::sweep::length_factor;
    let mut mask = vec![true; 2 * 1025];
    mask[512] = false;
    mask[1025 + 512] = false;
    assert_eq!(length_factor(1025, &mask), 1.);
    mask.swap(512, 513);
    assert_eq!(length_factor(1025, &mask), 512. / 513.);
    mask[1025 + 512] = true;
    assert_eq!(length_factor(1025, &mask), 512. / 1025.);
}

#[test]
fn long_contact_tightens_both_gs_solvers_but_not_history() {
    for n in [512, 513] {
        let m = strip_matrix(n + 2, 1., 1.);
        let mut pn = vec![1.; n + 2];
        pn[0] = 0.;
        pn[n + 1] = 0.;
        let mask: Vec<_> = pn.iter().map(|&v| v > 0.).collect();
        // 只在尾缘侧施加一个初值扰动，避免整行同号的修正先触发累积核对。
        let mut px = vec![0.; n + 2];
        px[1] = 1e-14;
        let py = vec![0.; n + 2];
        let mut state = vec![ElementState::Adhesion; n + 2];
        state[0] = ElementState::Exterior;
        state[n + 1] = ElementState::Exterior;
        let initial = SteadyRollingInitial {
            px: &px,
            py: &py,
            state: &state,
        };
        for algorithm in [RollingAlgorithm::SteadyGs, convex_gs(1.)] {
            let mut p = rolling(&m, &pn, &mask);
            p.solver.maxgs = 1;
            let solve = |p: &SteadyRollingProblem<'_>| {
                solve_steady_rolling_with_algorithm(
                    p,
                    Some(&initial),
                    algorithm,
                    &mut GdStats::default(),
                )
                .unwrap()
            };
            // 让第一次扫描的 dif 略小于原始 difid，却大于 difid × 512/513。
            let first = solve(&p).err;
            p.solver.eps = 1.0005 * first / 1e-6;
            let s = solve(&p);
            assert_eq!(s.history[0].difid, p.solver.eps * 1e-6);
            assert!(s.err < s.history[0].difid && s.err > s.history[0].difid * 512. / 513.);
            assert_eq!(s.converged, n == 512);
            p.solver.maxgs = 2;
            assert_eq!(solve(&p).inner_iterations, if n == 512 { 1 } else { 2 });
        }
    }
}

#[test]
fn accumulated_slip_in_a_long_rectangle_restarts_steady_gs() {
    // 253 × 5 的半椭圆柱压力。逐单元的投影缺陷很小，同一粘着段中的残余滑移却同向累积。
    let grid = GridSpec {
        mx: 255,
        my: 5,
        dx: 0.1,
        dy: 0.27,
        xshift: 0.,
        yshift: 0.,
    };
    let m = elastic_piecewise_constant(ElasticParams { ak: 0., nu: 0.28 }, grid).unwrap();
    let pn: Vec<_> = (0..grid.mx * grid.my)
        .map(|i| {
            let x = ((i % grid.mx) as f64 - 127.) / 126.5;
            900. * (1. - x * x).max(0.).sqrt()
        })
        .collect();
    let mask: Vec<_> = pn.iter().map(|&v| v > 0.).collect();
    let mut p = rolling(&m, &pn, &mask);
    p.shear_modulus = 82_000.;
    p.creepage = Creepage {
        cksi: 6.1e-5,
        ceta: 4.9e-5,
        cphi: 3.2e-5,
    };
    p.solver.eps = 1e-5;
    let (mut stats, mut sweeps) = (GdStats::default(), GsSweeps::default());
    let (s, _) = steady_rolling_algorithm(
        &p,
        None,
        RollingAlgorithm::GdSteady(Convolution::Fft),
        &mut stats,
        &mut sweeps,
        &mut RollingWorkspace::default(),
    )
    .unwrap();
    assert_eq!((stats.calls, stats.stagnations, stats.fallbacks), (1, 1, 1));
    // 被丢弃的梯度迭代不在迭代记录里，接手的 SteadyGS 扫描全数计入。
    assert_eq!((sweeps.steady, sweeps.convex), (s.inner_iterations, 0));
    let reference = solve_steady_rolling(&p).unwrap();
    assert!(s.converged && reference.converged);
    assert_eq!(s, reference);
}

#[test]
fn gd_uses_convex_gs_at_the_trailing_edge() {
    let m = strip_matrix(2, 1., 0.05);
    let mut p = rolling(&m, &[1., 0.], &[true, false]);
    p.creepage.cksi = 0.001;
    let mut stats = GdStats::default();
    let gd = RollingAlgorithm::GdSteady(Convolution::Direct);
    let sol = solve_steady_rolling_with_algorithm(&p, None, gd, &mut stats).unwrap();
    let convex =
        solve_steady_rolling_with_algorithm(&p, None, convex_gs(1.), &mut GdStats::default())
            .unwrap();
    assert_eq!(sol, convex);
    assert_eq!((stats.calls, stats.unsupported, stats.fallbacks), (0, 1, 1));
}

#[test]
fn gd_mixed_slip_across_gaps_and_empty_rows() {
    let (mx, my) = (11, 4);
    let m = matrix(mx, my, 0., 0., 0.);
    let pn: Vec<_> = (0..mx * my)
        .map(|i| {
            let x = i % mx;
            if i / mx == 1 || x == 5 {
                0.
            } else {
                (x.min(mx - 1 - x)) as f64
            }
        })
        .collect();
    let mask: Vec<_> = pn.iter().map(|&v| v > 0.).collect();
    let mut p = rolling(&m, &pn, &mask);
    p.creepage = Creepage {
        cksi: 0.008,
        ceta: -0.005,
        cphi: 0.003,
    };
    p.solver.eps = 1e-9;
    let gs = solve_steady_rolling(&p).unwrap();
    assert!(
        gs.converged
            && gs.state.contains(&ElementState::Slip)
            && gs.state.contains(&ElementState::Adhesion)
    );
    for convolution in [Convolution::Direct, Convolution::Fft] {
        let gd = RollingAlgorithm::GdSteady(convolution);
        let mut stats = GdStats::default();
        let sol = solve_steady_rolling_with_algorithm(&p, None, gd, &mut stats).unwrap();
        assert_eq!(stats.fallbacks, 0, "{gd:?} {stats:?}");
        assert!(sol.converged, "{gd:?} {stats:?}");
        assert_eq!(stats.iterations, sol.inner_iterations);
        assert_eq!(stats.products, stats.calls + 2 * stats.iterations);
        assert!(stats.line_trials >= 3 * stats.iterations);
        assert_eq!(sol.state, gs.state);
        for i in 0..mask.len() {
            assert!((sol.px[i] - gs.px[i]).abs() < 1e-7);
            assert!((sol.py[i] - gs.py[i]).abs() < 1e-7);
        }
    }
}

#[test]
fn gd_changing_partition_at_limit_continues_with_steady_gs() {
    let m = matrix(5, 1, 0., 0., 0.);
    let mut p = rolling(&m, &[0., 1., 2., 1., 0.], &[false, true, true, true, false]);
    p.creepage.cksi = 1.;
    p.solver.maxgs = 1;
    let mut stats = GdStats::default();
    let gd = RollingAlgorithm::GdSteady(Convolution::Direct);
    let sol = solve_steady_rolling_with_algorithm(&p, None, gd, &mut stats).unwrap();
    assert_eq!((stats.stagnations, stats.fallbacks), (1, 1));
    assert_eq!((stats.iterations, sol.inner_iterations), (1, 1));
    // 第 1 条保留 GD 已找到的滑移面力，而从零扫一次仍未收敛。
    assert!(!solve_steady_rolling(&p).unwrap().converged);
    assert!(sol.converged);
}

#[test]
fn gd_validates_but_ignores_initial_fields_only_when_selected() {
    let m = matrix(5, 1, 0., 0., 0.);
    let mut p = rolling(&m, &[0., 1., 2., 1., 0.], &[false, true, true, true, false]);
    p.creepage.cksi = -0.1;
    for chi in [0., PI] {
        p.chi = chi;
        let start = solve_steady_rolling(&p).unwrap();
        assert!(start.state.contains(&ElementState::Slip));
        let initial = SteadyRollingInitial {
            state: &start.state,
            px: &start.px,
            py: &start.py,
        };
        for conv in [Convolution::Direct, Convolution::Fft] {
            let gd = RollingAlgorithm::GdSteady(conv);
            let mut stats = GdStats::default();
            for (invalid, error) in [
                (
                    SteadyRollingInitial { px: &[], ..initial },
                    TangentialError::LengthMismatch,
                ),
                (
                    SteadyRollingInitial {
                        py: &[f64::NAN; 5],
                        ..initial
                    },
                    TangentialError::NonFiniteInput,
                ),
                (
                    SteadyRollingInitial {
                        state: &[ElementState::Slip; 5],
                        ..initial
                    },
                    TangentialError::InvalidInitialState,
                ),
            ] {
                assert_eq!(
                    solve_steady_rolling_with_algorithm(&p, Some(&invalid), gd, &mut stats),
                    Err(error)
                );
            }
            let seeded =
                solve_steady_rolling_with_algorithm(&p, Some(&initial), gd, &mut stats).unwrap();
            if chi == 0. {
                let mut cold_stats = GdStats::default();
                let cold =
                    solve_steady_rolling_with_algorithm(&p, None, gd, &mut cold_stats).unwrap();
                assert!(stats.calls > 0);
                assert_eq!(stats, cold_stats);
                assert_eq!(seeded, cold);
                for (a, b) in [
                    (&seeded.px, &cold.px),
                    (&seeded.py, &cold.py),
                    (&seeded.sx, &cold.sx),
                    (&seeded.sy, &cold.sy),
                ] {
                    assert!(a.iter().zip(b).all(|(x, y)| x.to_bits() == y.to_bits()));
                }
            } else {
                assert_eq!(stats.unsupported, 1);
                assert_eq!(seeded, solve_steady_rolling_from(&p, &initial).unwrap());
                assert_ne!(seeded.history, start.history);
            }
        }
    }
}

#[test]
fn blocked_displacements_match_ordered_sums_as_the_row_changes() {
    use crate::tangential::operators::RollingRows;
    // 同一行跨越多个目标块，行间有空行。系数矩阵比使用的网格大，行距不同。
    for mx in [16, 17, 39] {
        let my = 7;
        let m = matrix(mx + 3, my + 1, 0., 0., 0.);
        let mask: Vec<_> = (0..mx * my)
            .map(|i| i / mx != 2 && (i / mx == 3 || (i % mx != 5 && i % mx != 6)))
            .collect();
        let pn = vec![1.; mx * my];
        let mut p = rolling(&m, &pn, &mask);
        p.grid.mx = mx;
        p.grid.my = my;
        let k = Kernel::new(&ContactData::from(&p)).unwrap();
        for reverse in [false, true] {
            p.chi = if reverse { PI } else { 0. };
            let mut slot = None;
            let csv = convex::ConvexMatrix::prepare(&mut slot, &p).unwrap();
            for (convex, planes) in [(false, k.rolling_planes()), (true, csv)] {
                let mut rows = RollingRows::with_planes(&k, reverse, planes).unwrap();
                let mut order: Vec<_> = k.sites.iter().collect();
                if reverse && convex {
                    order.reverse();
                } else if reverse {
                    for line in order.chunk_by_mut(|a, b| a.index / mx == b.index / mx) {
                        line.reverse();
                    }
                }
                let mut dp: Vec<_> = (0..mx * my)
                    .map(|i| [(i as f64 * 0.4).cos(), (i as f64 * 0.7).sin()])
                    .collect();
                for _ in 0..3 {
                    for site in &order {
                        assert_eq!(
                            rows.displacement(site, &dp).map(f64::to_bits),
                            k.rolling_displacement(site, &dp, planes).map(f64::to_bits)
                        );
                        // 模拟改变当前行中的自身和前驱，迫使下一目标读到最新值。
                        dp[site.index][0] += 0.17;
                        let prev = if reverse {
                            site.index + 1
                        } else {
                            site.index.saturating_sub(1)
                        };
                        if prev / mx == site.index / mx {
                            dp[prev][1] -= 0.19;
                        }
                    }
                }
            }
        }
    }
}

fn convex_gs(omega: f64) -> RollingAlgorithm {
    RollingAlgorithm::ConvexGs {
        omegah: omega,
        omegas: omega,
    }
}

#[test]
fn reverse_convex_scan_is_a_point_reflection_including_row_order() {
    let m = matrix(7, 5, 0., 0., 0.);
    let mut pn: Vec<_> = (0..35).map(|i| 1.0 + 0.2 * (i % 9) as f64).collect();
    pn[5] = 0.;
    pn[16] = 0.;
    let mut mask: Vec<_> = pn.iter().map(|&v| v > 0.).collect();
    // 只做一轮，避免迭代收敛掩盖行序错误。两种方向均有尾缘接触。
    let scan = |pn: &[f64], mask: &[bool], chi: f64, sign: f64| {
        let mut p = rolling(&m, pn, mask);
        p.chi = chi;
        p.creepage = Creepage {
            cksi: 0.003 * sign,
            ceta: -0.002 * sign,
            cphi: 0.001,
        };
        p.solver.maxgs = 1;
        solve_steady_rolling_with_algorithm(&p, None, convex_gs(0.7), &mut GdStats::default())
            .unwrap()
    };
    let a = scan(&pn, &mask, 0., 1.);
    pn.reverse();
    mask.reverse();
    let b = scan(&pn, &mask, PI, -1.);
    assert_eq!((a.inner_iterations, b.inner_iterations), (1, 1));
    for i in 0..pn.len() {
        let j = pn.len() - 1 - i;
        assert_eq!(a.state[i], b.state[j]);
        assert!((a.px[i] + b.px[j]).abs() < 1e-13);
        assert!((a.py[i] + b.py[j]).abs() < 1e-13);
    }
}

#[test]
fn tail_uses_convex_threshold_and_counts_gd_once_even_in_reverse() {
    for (n, omega) in [(25, 1.), (26, 0.5)] {
        let m = matrix(n, 1, 0., 0., 0.);
        let pn = vec![1.; n];
        let mask = vec![true; n];
        let mut p = rolling(&m, &pn, &mask);
        p.creepage.cksi = 0.005;
        for chi in [0., PI] {
            p.chi = chi;
            let mut stats = GdStats::default();
            let expected =
                solve_steady_rolling_with_algorithm(&p, None, convex_gs(omega), &mut stats)
                    .unwrap();
            assert_eq!(stats, GdStats::default());
            let default = solve_steady_rolling(&p).unwrap();
            let gd = solve_steady_rolling_with_algorithm(
                &p,
                None,
                RollingAlgorithm::GdSteady(Convolution::Direct),
                &mut stats,
            )
            .unwrap();
            assert_eq!((stats.calls, stats.unsupported, stats.fallbacks), (0, 1, 1));
            for actual in [default, gd] {
                assert_eq!(expected, actual);
                for (a, b) in [
                    (&expected.px, &actual.px),
                    (&expected.py, &actual.py),
                    (&expected.sx, &actual.sx),
                    (&expected.sy, &actual.sy),
                ] {
                    assert!(a.iter().zip(b).all(|(x, y)| x.to_bits() == y.to_bits()));
                }
            }
        }
    }
}

#[test]
fn convex_skips_slip_on_scan_1001_but_retains_its_count_and_fields() {
    let m = matrix(1, 1, 0., 0., 0.);
    let mut p = rolling(&m, &[1.], &[true]);
    p.creepage.cksi = -0.5;
    p.creepage.ceta = -0.1;
    let mut run = |maxgs| {
        p.solver.maxgs = maxgs;
        solve_steady_rolling_with_algorithm(&p, None, convex_gs(0.001), &mut GdStats::default())
            .unwrap()
    };
    let before = run(1000);
    let after = run(1001);
    let last = after.history.last().unwrap();
    assert_eq!((last.iteration, last.adhesion, last.slip), (1001, 0, 1));
    assert!(before.err > last.difid);
    assert!(!after.converged);
    assert_eq!(last.dif, 0.);
    assert_eq!(
        (before.px, before.py, before.sx, before.sy),
        (after.px, after.py, after.sx, after.sy)
    );
}

#[test]
fn convex_all_slip_cannot_converge_by_skipping_the_whole_strip() {
    let m = strip_matrix(2, 1., 2.);
    let mut p = rolling(&m, &[1000.; 2], &[true; 2]);
    p.shear_modulus = 80000.;
    p.creepage.cksi = -0.0005;
    p.creepage.ceta = 0.004;
    p.solver = SteadyRollingSolverParams {
        maxgs: 2000,
        maxin: 4,
        eps: 1e-8,
    };
    let run = |w| {
        solve_steady_rolling_with_algorithm(&p, None, convex_gs(w), &mut GdStats::default())
            .unwrap()
    };
    let sol = run(1.5);
    assert!(!sol.converged);
    assert_eq!(sol.inner_iterations, p.solver.maxgs);
    let skipped = &sol.history[1000];
    assert_eq!(
        (skipped.iteration, skipped.slip, skipped.dif),
        (1001, 2, 0.)
    );
    assert!(sol.history[999].dif > skipped.difid);
    assert!(run(1.).converged);
}

#[test]
fn sliding_strip_restarted_with_zero_or_tiny_creepage_returns_to_adhesion() {
    for (mx, ceta, eps, maxin) in [
        (1, 0., 1e-5, 100),
        (2, 0., 1e-5, 100),
        (4, 0., 1e-5, 100),
        (1, 1e-200, 1e-12, 20),
    ] {
        let m = strip_matrix(mx, 1., 1.);
        let pn = vec![900.; mx];
        let mask = vec![true; mx];
        let mut p = rolling(&m, &pn, &mask);
        p.shear_modulus = 82000.;
        p.solver.eps = eps;
        p.solver.maxin = maxin;
        p.creepage.cksi = -0.1;
        let start = solve_steady_rolling(&p).unwrap();
        assert_eq!(start.state, vec![ElementState::Slip; mx]);
        p.creepage.cksi = 0.;
        p.creepage.ceta = ceta;
        let seed = SteadyRollingInitial {
            px: &start.px,
            py: &start.py,
            state: &start.state,
        };
        let sol = solve_steady_rolling_from(&p, &seed).unwrap();
        assert!(sol.converged);
        assert!(sol.fx.is_finite() && sol.fy.is_finite() && sol.mz.is_finite());
        for field in [&sol.px, &sol.py, &sol.sx, &sol.sy] {
            assert_eq!(field.len(), mx);
            assert!(field.iter().all(|v| v.is_finite()));
        }
        assert_eq!(sol.state, vec![ElementState::Adhesion; mx]);
        if ceta != 0. {
            assert!(sol.fx.abs() < 1e-25 && sol.fy < 0. && sol.fy.abs() < 1e-190);
            let gd = RollingAlgorithm::GdSteady(Convolution::Direct);
            let tail =
                solve_steady_rolling_with_algorithm(&p, Some(&seed), gd, &mut GdStats::default())
                    .unwrap();
            assert_eq!(tail, sol);
            assert_ne!(sol.history, solve_steady_rolling(&p).unwrap().history);
        }
    }
}

#[test]
fn convex_small_relaxation_rejects_a_small_update_even_when_skipped() {
    let m = strip_matrix(1, 1., 1.);
    let mut p = rolling(&m, &[900.], &[true]);
    p.shear_modulus = 82000.;
    p.creepage.cksi = -0.01;
    let seed = SteadyRollingInitial {
        px: &[270.],
        py: &[0.],
        state: &[ElementState::Slip],
    };
    // 分别在首扫和首次跳扫用尽预算。最后一次实际更新只满足未收紧的门槛。
    for (omega, ceta, maxgs) in [(0.05, -1.5e-6, 1), (0.001, -4e-6, 1001)] {
        p.creepage.ceta = ceta;
        p.solver = SteadyRollingSolverParams {
            maxgs,
            maxin: 1,
            eps: 1e-5,
        };
        let sol = solve_steady_rolling_with_algorithm(
            &p,
            Some(&seed),
            convex_gs(omega),
            &mut GdStats::default(),
        )
        .unwrap();
        assert_eq!(sol.inner_iterations, maxgs);
        let update = &sol.history[if maxgs == 1 { 0 } else { 999 }];
        assert!(update.dif >= update.difid * (omega / 0.1) && update.dif < update.difid);
        if maxgs == 1001 {
            assert_eq!(sol.history[1000].dif, 0.);
        }
        assert!(!sol.converged, "第 {maxgs} 扫");
    }
}

#[test]
fn convex_small_relaxation_scales_both_stopping_checks_but_not_history() {
    let m = strip_matrix(1, 1., 1.);
    let mut p = rolling(&m, &[900.], &[true]);
    p.shear_modulus = 82000.;
    p.solver = SteadyRollingSolverParams {
        eps: 1e-4,
        maxgs: 5000,
        maxin: 20,
    };
    p.creepage.cksi = -0.01;
    let start = solve_steady_rolling(&p).unwrap();
    let seed = SteadyRollingInitial {
        px: &start.px,
        py: &start.py,
        state: &start.state,
    };
    p.creepage.ceta = -0.0008;
    let reference = solve_steady_rolling(&p).unwrap();
    for initial in [None, Some(&seed)] {
        let run = |omega| {
            let alg = RollingAlgorithm::ConvexGs {
                omegah: if initial.is_some() { omega } else { 1. },
                omegas: omega,
            };
            solve_steady_rolling_with_algorithm(&p, initial, alg, &mut GdStats::default()).unwrap()
        };
        let limited = run(0.001);
        // 第 1001 次跳过唯一的滑移单元，上一次的改变量只满足未收紧的判据。
        let prior = &limited.history[999];
        assert!(prior.dif < prior.difid && prior.dif >= prior.difid * 0.01);
        assert_eq!(limited.history[1000].dif, 0.);
        assert!(!limited.converged);
        assert_eq!(limited.inner_iterations, p.solver.maxgs);
        let sol = run(0.015);
        assert!(sol.converged);
        let end = sol.history.last().unwrap();
        assert!(end.dif < 0.15 * end.difid);
        assert!((end.difid - p.solver.eps * 270. / 2_f64.sqrt()).abs() < 1e-15);
        assert!((sol.fx - reference.fx).hypot(sol.fy - reference.fy) < 10. * p.solver.eps * 270.);
    }
}

#[test]
fn convex_checks_both_relaxation_parameters_and_the_original_kernel() {
    let cs = matrix(3, 2, 0., 0., 0.);
    let mut p = rolling(&cs, &[1.; 6], &[false, true, false, false, true, false]);
    for (omegah, omegas) in [
        (0.001, 1.),
        (1., 0.001),
        (0.001, 0.001),
        (1.9, 1.),
        (1., 1.9),
        (1.9, 1.9),
    ] {
        let alg = RollingAlgorithm::ConvexGs { omegah, omegas };
        let sol =
            solve_steady_rolling_with_algorithm(&p, None, alg, &mut GdStats::default()).unwrap();
        assert!(sol.converged);
    }
    for bad in [
        -1.,
        0.,
        0.001_f64.next_down(),
        1.9_f64.next_up(),
        2.,
        f64::INFINITY,
        f64::NAN,
    ] {
        for (omegah, omegas) in [(bad, 1.), (1., bad)] {
            let alg = RollingAlgorithm::ConvexGs { omegah, omegas };
            assert_eq!(
                solve_steady_rolling_with_algorithm(&p, None, alg, &mut GdStats::default()),
                Err(TangentialError::InvalidSolverParams)
            );
        }
    }
    let shifted = matrix(3, 2, 0.2, 0.1, 0.);
    let inverse = crate::influence::fft_preconditioner(&cs, p.shear_modulus).unwrap();
    for influence in [&shifted, &inverse] {
        p.influence = influence;
        assert_eq!(
            solve_steady_rolling_with_algorithm(&p, None, convex_gs(1.), &mut GdStats::default()),
            Err(TangentialError::InfluenceNotPlain)
        );
        let tail = SteadyRollingProblem {
            in_contact: &[true; 6],
            ..p
        };
        assert_eq!(
            solve_steady_rolling(&tail),
            Err(TangentialError::InfluenceNotPlain)
        );
    }
}

#[test]
fn coupling_error_precedes_convex_kernel_check() {
    let coupled = matrix(3, 2, 0., 0., 0.1);
    let mut p = rolling(
        &coupled,
        &[1.; 6],
        &[false, true, false, false, true, false],
    );
    let check = |problem: &SteadyRollingProblem<'_>, algorithm| {
        assert_eq!(
            solve_steady_rolling_with_algorithm(problem, None, algorithm, &mut GdStats::default()),
            Err(TangentialError::CouplingNotSupported)
        );
    };
    // 有尾缘护带时显式指定 G = 2，去掉护带后由两种算法自动转用 ConvexGS。
    check(&p, convex_gs(1.));
    p.in_contact = &[true; 6];
    check(&p, RollingAlgorithm::SteadyGs);
    check(&p, RollingAlgorithm::GdSteady(Convolution::Direct));
    // 空接触集仍先检查耦合，未耦合时不构造 csv。
    p.in_contact = &[false; 6];
    check(&p, convex_gs(1.));
    let shifted = matrix(3, 2, 0.2, 0.1, 0.);
    p.influence = &shifted;
    assert_eq!(
        solve_steady_rolling_with_algorithm(&p, None, convex_gs(1.), &mut GdStats::default()),
        Ok(TangentialSolution::empty(6))
    );
}

#[test]
fn rounded_spin_does_not_stop_gd_at_tiny_sliding_cells() {
    let m = strip_matrix(130, 0.1, 0.01);
    let mut pn = [900.; 130];
    pn[0] = 0.;
    pn[129] = 0.;
    let mask = pn.map(|v| v > 0.);
    let mut p = rolling(&m, &pn, &mask);
    p.shear_modulus = 82_000.;
    p.creepage.cksi = -1.029e-5;
    p.creepage.cphi = 4.82e-6;
    p.solver.eps = 1e-11;
    let reference = solve_steady_rolling(&p).unwrap();
    assert!(reference.converged);
    p.solver.eps = 1e-3;
    for conv in [Convolution::Direct, Convolution::Fft] {
        let mut stats = GdStats::default();
        let s = solve_steady_rolling_with_algorithm(
            &p,
            None,
            RollingAlgorithm::GdSteady(conv),
            &mut stats,
        )
        .unwrap();
        assert!(s.converged);
        assert_eq!((stats.iterations, stats.stagnations), (4, 1));
        assert_eq!(s.state, reference.state);
        assert!((s.fx - reference.fx).abs() < 1e-4);
    }
}

#[test]
fn cold_strip_rejects_small_second_sweep_at_the_limit() {
    let m = strip_matrix(512, 0.1, 0.018);
    let pn: Vec<_> = (0..512)
        .map(|i| {
            900. * (1. - ((2. * i as f64 - 511.) / 510.).powi(2))
                .max(0.)
                .sqrt()
        })
        .collect();
    let mask: Vec<_> = pn.iter().map(|&v| v > 0.).collect();
    let mut p = rolling(&m, &pn, &mask);
    p.shear_modulus = 82_000.;
    p.creepage.cksi = -6e-6;
    p.solver.eps = 1e-3;
    p.solver.maxgs = 2;
    let stopped = solve_steady_rolling(&p).unwrap();
    assert!(stopped.err < stopped.history[1].difid);
    assert!(!stopped.converged);
    p.solver.maxgs = 30;
    let s = solve_steady_rolling(&p).unwrap();
    assert!(s.converged && s.inner_iterations > 2);
    assert_eq!(s.history.last().unwrap().slip, 110);
}

#[test]
fn warm_adhesion_close_to_the_bound_must_switch_to_slip() {
    let m = strip_matrix(258, 0.1, 0.1);
    let mut pn = [900.; 258];
    pn[0] = 0.;
    pn[257] = 0.;
    let mask = pn.map(|v| v > 0.);
    let mut p = rolling(&m, &pn, &mask);
    p.shear_modulus = 82_000.;
    p.creepage.cksi = -2e-5;
    p.solver.eps = 1e-10;
    let base = solve_steady_rolling(&p).unwrap();
    let reduced: Vec<_> = base
        .px
        .iter()
        .map(|x| x.abs() * 1.0003 / p.friction)
        .collect();
    p.normal_pressure = &reduced;
    let old = solve_steady_rolling(&p).unwrap();
    assert!(old.converged && !old.state.contains(&ElementState::Slip));
    p.creepage.cksi *= 1.0006;
    p.solver.eps = 1e-5;
    let initial = SteadyRollingInitial {
        px: &old.px,
        py: &old.py,
        state: &old.state,
    };
    let s = solve_steady_rolling_from(&p, &initial).unwrap();
    assert!(s.history[0].dif < s.history[0].difid);
    assert!(s.converged && s.inner_iterations > 1);
    assert_eq!(s.history.last().unwrap().slip, 256);
}

#[test]
fn automatic_convex_rejects_an_old_adhesion_field() {
    // 先在两端留空的网格上求全粘着初值，再去掉空列触发尾缘 ConvexGS。
    let padded = strip_matrix(642, 0.1, 0.01);
    let mut pn = [900.; 642];
    pn[0] = 0.;
    pn[641] = 0.;
    let mask = pn.map(|v| v > 0.);
    let mut p = rolling(&padded, &pn, &mask);
    p.shear_modulus = 82_000.;
    p.creepage.cksi = -1.3724740331476103e-6;
    p.solver.eps = 1e-10;
    let old = solve_steady_rolling(&p).unwrap();
    assert!(old.converged);
    let initial = SteadyRollingInitial {
        px: &old.px[1..641],
        py: &old.py[1..641],
        state: &old.state[1..641],
    };
    let m = strip_matrix(640, 0.1, 0.01);
    let mut p = rolling(&m, &[900.; 640], &[true; 640]);
    p.shear_modulus = 82_000.;
    p.creepage.cksi = -1.0979792265180883e-6;
    p.solver.eps = 1e-3;
    for n in [1, 2] {
        p.solver.maxgs = n;
        let s = solve_steady_rolling_from(&p, &initial).unwrap();
        assert!(s.history[0].dif < s.history[0].difid * (512. / 640.));
        assert_eq!(s.inner_iterations, n);
        assert!(!s.converged);
    }
}

#[test]
fn nonzero_creepage_with_tiny_local_residuals_needs_iterations() {
    let m = strip_matrix(320, 0.1, 0.01);
    let mut pn = [900.; 320];
    pn[0] = 0.;
    pn[319] = 0.;
    let mask = pn.map(|v| v > 0.);
    let mut p = rolling(&m, &pn, &mask);
    p.shear_modulus = 82_000.;
    p.creepage.ceta = -1.44e-14;
    p.solver.eps = 1e-3;
    // xthin：每个单元的修正约 4.99e-9，能通过单点检查，沿行累积后则过大。
    let diag = m.get(0, 0, 1, 1).max(m.get(0, 0, 2, 2)) / p.shear_modulus;
    let delta = p.grid.dx * p.creepage.ceta.abs() / diag;
    assert!(delta < 5. * p.solver.eps * 1e-6 && delta > 4.9e-9);
    for conv in [Convolution::Direct, Convolution::Fft] {
        let mut stats = GdStats::default();
        let sol = solve_steady_rolling_with_algorithm(
            &p,
            None,
            RollingAlgorithm::GdSteady(conv),
            &mut stats,
        )
        .unwrap();
        assert!(sol.converged && stats.iterations > 0);
        assert!((sol.fy - 1.48196762e-7).abs() < 1e-10);
    }
}

#[test]
fn wrong_sliding_direction_restarts_from_the_original_field() {
    let m = strip_matrix(242, 0.1, 0.1);
    let pn: Vec<_> = (0..242)
        .map(|i| {
            if i == 0 {
                0.
            } else {
                800. * (241 - i) as f64 / 240.
            }
        })
        .collect();
    let mask: Vec<_> = pn.iter().map(|&v| v > 0.).collect();
    let mut p = rolling(&m, &pn, &mask);
    p.shear_modulus = 82_000.;
    p.creepage.cksi = -6.29e-5;
    p.creepage.ceta = 1.258e-9;
    p.solver.eps = 1e-5;
    let cold = solve_steady_rolling(&p).unwrap();
    assert!(cold.converged && cold.fy < 0. && cold.mz > 0.);
    for conv in [Convolution::Direct, Convolution::Fft] {
        let mut stats = GdStats::default();
        let sol = solve_steady_rolling_with_algorithm(
            &p,
            None,
            RollingAlgorithm::GdSteady(conv),
            &mut stats,
        )
        .unwrap();
        assert_eq!(
            (stats.stagnations, stats.fallbacks, stats.line_failures),
            (1, 1, 0)
        );
        assert_eq!(sol, cold);
    }
}

#[test]
fn warm_sliding_direction_is_not_accepted_on_the_first_sweep() {
    // 首尾有空列走 SteadyGS，没有空列走自动 ConvexGS。初值为纯纵向全滑移解。
    for pad in [0, 1] {
        let mx = 512 + 2 * pad;
        let m = strip_matrix(mx, 0.1, 0.01);
        let mut pn = vec![0.; mx];
        for i in 0..512 {
            pn[i + pad] = (230. / 0.3) * (512 - i) as f64 / 512.;
        }
        let mask: Vec<_> = pn.iter().map(|&v| v > 0.).collect();
        let px: Vec<_> = pn.iter().map(|&v| 0.3 * v).collect();
        let state: Vec<_> = mask
            .iter()
            .map(|&inside| {
                if inside {
                    ElementState::Slip
                } else {
                    ElementState::Exterior
                }
            })
            .collect();
        let initial = SteadyRollingInitial {
            px: &px,
            py: &vec![0.; mx],
            state: &state,
        };
        let mut p = rolling(&m, &pn, &mask);
        p.shear_modulus = 82_000.;
        p.creepage.cksi = -5.2e-6;
        p.creepage.ceta = 3.15e-7;
        p.solver.eps = 1e-3;
        p.solver.maxgs = 1;
        let s = solve_steady_rolling_from(&p, &initial).unwrap();
        assert!(s.err < s.history[0].difid && !s.converged);
    }
}
