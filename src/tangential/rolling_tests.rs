use super::{matrix, problem};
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
    let gd = RollingAlgorithm::GdSteady(GdParams::performance());
    let zero = solve_steady_rolling_with_algorithm(&p, None, gd, &mut stats).unwrap();
    assert!(zero.converged);
    assert_eq!((zero.fx, zero.fy, zero.mz), (0., 0., 0.));
    assert_eq!((stats.calls, stats.products, stats.iterations), (1, 1, 0));
    let bad = RollingAlgorithm::GdSteady(GdParams {
        projection: GdProjection::Down(0),
        ..Default::default()
    });
    assert_eq!(
        solve_steady_rolling_with_algorithm(&p, None, bad, &mut stats),
        Err(TangentialError::InvalidSolverParams)
    );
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
    let gd = RollingAlgorithm::GdSteady(GdParams::default());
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

#[test]
fn gd_small_slip_scaling_does_not_hide_direction_error() {
    // 两个接触单元均滑移。仅检查缩放残差会在第 5 步误报收敛，面力偏差约 1.27%。
    let m = matrix(4, 1, 0., 0., 0.);
    let mut p = rolling(&m, &[0., 1., 1., 0.], &[false, true, true, false]);
    p.creepage = Creepage {
        cksi: 0.02,
        ceta: 0.06,
        cphi: 0.4,
    };
    let reference = solve_steady_rolling(&p).unwrap();
    assert!(reference.converged);
    p.solver.eps = 1e-8;
    for convolution in [Convolution::Direct, Convolution::Fft] {
        let gd = RollingAlgorithm::GdSteady(GdParams {
            pow_s: 8.,
            convolution,
            ..Default::default()
        });
        let mut stats = GdStats::default();
        let sol = solve_steady_rolling_with_algorithm(&p, None, gd, &mut stats).unwrap();
        assert!(sol.converged);
        assert_eq!(stats.stagnations, 1);
        assert_eq!(sol.state, reference.state);
        for i in 1..=2 {
            let error = (sol.px[i] - reference.px[i]).hypot(sol.py[i] - reference.py[i]);
            assert!(error <= 100. * p.solver.eps * p.friction);
        }
    }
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
    for projection in [
        GdProjection::Trailing,
        GdProjection::Down(2),
        GdProjection::Keep(0.9),
    ] {
        for convolution in [Convolution::Direct, Convolution::Fft] {
            let gd = RollingAlgorithm::GdSteady(GdParams {
                projection,
                convolution,
                ..GdParams::performance()
            });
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
}

#[test]
fn gd_changing_partition_at_limit_continues_with_steady_gs() {
    let m = matrix(5, 1, 0., 0., 0.);
    let mut p = rolling(&m, &[0., 1., 2., 1., 0.], &[false, true, true, true, false]);
    p.creepage.cksi = 1.;
    p.solver.maxgs = 1;
    let mut stats = GdStats::default();
    let gd = RollingAlgorithm::GdSteady(GdParams::performance());
    let sol = solve_steady_rolling_with_algorithm(&p, None, gd, &mut stats).unwrap();
    assert_eq!((stats.stagnations, stats.fallbacks), (1, 1));
    assert_eq!((stats.iterations, sol.inner_iterations), (1, 1));
    assert!(sol.converged);
}

#[test]
fn gd_zero_projected_residual_requires_valid_slip_seed() {
    let m = matrix(3, 1, 0., 0., 0.);
    let mut p = rolling(&m, &[0., 1., 0.], &[false, true, false]);
    p.creepage.cksi = -0.1;
    let initial = SteadyRollingInitial {
        state: &[
            ElementState::Exterior,
            ElementState::Slip,
            ElementState::Exterior,
        ],
        px: &[0.; 3],
        py: &[0.; 3],
    };
    let mut stats = GdStats::default();
    let gd = RollingAlgorithm::GdSteady(GdParams::performance());
    let sol = solve_steady_rolling_with_algorithm(&p, Some(&initial), gd, &mut stats).unwrap();
    assert_eq!(stats.fallbacks, 1);
    assert_eq!(sol, solve_steady_rolling_from(&p, &initial).unwrap());
    assert_eq!(sol.px[1], p.friction);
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
                RollingAlgorithm::GdSteady(GdParams::default()),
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
    assert_eq!(last.dif, 0.);
    assert_eq!(
        (before.px, before.py, before.sx, before.sy),
        (after.px, after.py, after.sx, after.sy)
    );
}

#[test]
fn convex_checks_both_relaxation_parameters_and_the_original_kernel() {
    let cs = matrix(3, 2, 0., 0., 0.);
    let mut p = rolling(&cs, &[1.; 6], &[false, true, false, false, true, false]);
    for bad in [-1., 0., f64::INFINITY, f64::NAN] {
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
    check(&p, RollingAlgorithm::GdSteady(GdParams::default()));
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
