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
    assert_eq!(solve_steady_rolling(&p), Err(TrailingEdgeContact));
    p.chi = 0.0;
    p.in_contact = &[false, false, false, true, true, false];
    assert_eq!(solve_steady_rolling(&p), Err(TrailingEdgeContact));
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
            .map(|i| i / mx != 2 && i % mx != 5 && i % mx != 6)
            .collect();
        let pn = vec![1.; mx * my];
        let mut p = rolling(&m, &pn, &mask);
        p.grid.mx = mx;
        p.grid.my = my;
        let k = Kernel::new(&ContactData::from(&p)).unwrap();
        for reverse in [false, true] {
            let mut rows = RollingRows::new(&k, reverse).unwrap();
            let mut order: Vec<_> = k.sites.iter().collect();
            if reverse {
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
                        k.difference_displacement(site, &dp).map(f64::to_bits)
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
