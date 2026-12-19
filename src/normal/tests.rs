use super::operators::{project_mean, rms, NormalConvolution};
use super::*;
use crate::influence::{elastic_piecewise_constant, ElasticParams, GridSpec};

mod validation;

const GRID: UniformGrid = UniformGrid {
    mx: 4,
    my: 3,
    dx: 0.75,
    dy: 1.25,
};

fn matrix(grid: UniformGrid, xshift: f64, yshift: f64) -> InfluenceMatrix {
    elastic_piecewise_constant(
        ElasticParams { nu: 0.28, ak: 0.2 },
        GridSpec {
            mx: grid.mx,
            my: grid.my,
            dx: grid.dx,
            dy: grid.dy,
            xshift,
            yshift,
        },
    )
    .unwrap()
}

fn problem<'a>(
    grid: UniformGrid,
    influence: &'a InfluenceMatrix,
    h: &'a [f64],
    control: NormalControl,
) -> NormalProblem<'a> {
    NormalProblem {
        grid,
        h,
        influence,
        shear_modulus: 4.0,
        control,
        solver: SolverParams {
            maxcg: 150,
            eps: 1e-9,
            preconditioner: Preconditioner::None,
            convolution: Convolution::Fft,
        },
        initial: None,
    }
}

// 用二维偏移直接访问 (3,3)，独立计算位移以检查卷积和互补条件。
fn displacements(g: UniformGrid, m: &InfluenceMatrix, shear: f64, pressure: &[f64]) -> Vec<f64> {
    (0..pressure.len())
        .map(|i| {
            let mut u = 0.0;
            for (j, p) in pressure.iter().enumerate() {
                let ix = (i % g.mx) as isize - (j % g.mx) as isize;
                let iy = (i / g.mx) as isize - (j / g.mx) as isize;
                u += m.get(ix, iy, 3, 3) * p;
            }
            u / shear
        })
        .collect()
}

#[test]
fn zero_contact_clears_inherited_state_at_and_below_touching() {
    let m = matrix(GRID, 0.0, 0.0);
    for pen in [-2.0, -1.0] {
        let mut p = problem(GRID, &m, &[-1.0; 12], NormalControl::Penetration(pen));
        p.initial = Some(InitialState {
            in_contact: &[true; 12],
            pressure: &[17.0; 12],
        });
        let s = solve_normal(&p).unwrap();
        assert!(s.converged);
        assert_eq!((s.iterations, s.err, s.pen, s.fn_total), (0, 0.0, pen, 0.0));
        assert_eq!(s.pressure, [0.0; 12]);
        assert_eq!(s.in_contact, [false; 12]);
    }
}

#[test]
fn inner_period_thresholds_and_empty_set_reductions() {
    for (n, want) in [(1, 3), (150, 3), (151, 2), (400, 2), (401, 1)] {
        assert_eq!(solve::inner_period(n), want);
    }
    let mut a = [1.0, 99.0, 5.0];
    assert_eq!(rms(&[], &a), 0.0);
    assert_eq!(project_mean(&[], &mut a), 0.0);
    assert_eq!(project_mean(&[0, 2], &mut a), 3.0);
    assert_eq!(a, [-2.0, 99.0, 2.0]);
    assert_eq!(rms(&[0, 2], &a), 2.0);
}

#[test]
fn both_convolutions_include_sources_outside_the_target_set_on_a_larger_matrix() {
    let m = matrix(
        UniformGrid {
            mx: 6,
            my: 5,
            ..GRID
        },
        0.2,
        -0.14,
    );
    assert_eq!((m.dx(), m.dy()), (GRID.dx, GRID.dy));
    assert_ne!(m.get(1, 0, 3, 3), m.get(-1, 0, 3, 3));
    let mut p = problem(GRID, &m, &[0.0; 12], NormalControl::Force(1.0));
    let mut v = [0.0; 12];
    v[0] = -0.5;
    v[5] = 3.0;
    v[11] = 1.6;
    let want = displacements(GRID, &m, p.shear_modulus, &v);
    let targets = [1, 9, 11];
    for method in [Convolution::Direct, Convolution::Fft] {
        p.solver.convolution = method;
        let mut work = super::operators::ConvolutionWorkspace::default();
        let mut k = NormalConvolution::new(&p, &mut work).unwrap();
        let mut out = [72.0; 12];
        k.apply(targets.into_iter(), &v, &mut out).unwrap();
        for i in 0..12 {
            if targets.contains(&i) {
                assert!((out[i] - want[i]).abs() < 8.0 * f64::EPSILON);
            } else {
                assert_eq!(out[i], 72.0);
            }
        }
    }
}

#[test]
fn force_and_penetration_recover_a_prescribed_complementary_solution() {
    let m = matrix(GRID, 0.0, 0.0);
    let known = [0.0, 0.0, 0.0, 0.0, 0.0, 1.1, 2.0, 0.0, 0.0, 0.0, 0.8, 0.0];
    let pen = 0.31;
    let force = GRID.dx * GRID.dy * known.iter().sum::<f64>();
    let u = displacements(GRID, &m, 4.0, &known);
    let h: Vec<_> = u
        .iter()
        .zip(known)
        .map(|(u, p)| pen - u + if p == 0.0 { 0.25 } else { 0.0 })
        .collect();
    for method in [Preconditioner::None, Preconditioner::Fft] {
        let mut p = problem(GRID, &m, &h, NormalControl::Force(force));
        p.solver.preconditioner = method;
        let force_solution = solve_normal(&p).unwrap();
        let pen_solution = solve_normal(&NormalProblem {
            control: NormalControl::Penetration(force_solution.pen),
            ..p
        })
        .unwrap();
        let tol = 8.0 * p.solver.eps;
        for s in [&force_solution, &pen_solution] {
            assert!(s.converged);
            assert!((s.pen - pen).abs() <= tol);
            assert!((s.fn_total - force).abs() <= tol);
            assert!((GRID.dx * GRID.dy * s.pressure.iter().sum::<f64>() - force).abs() <= tol);
            let u = displacements(GRID, &m, p.shear_modulus, &s.pressure);
            for i in 0..known.len() {
                let gap = h[i] + u[i] - s.pen;
                assert_eq!(s.in_contact[i], known[i] > 0.0);
                assert!((s.pressure[i] - known[i]).abs() <= tol);
                if s.in_contact[i] {
                    assert!(gap.abs() <= tol && s.pressure[i] >= 0.0);
                } else {
                    assert!(gap >= 0.0 && s.pressure[i] == 0.0);
                }
                assert!((force_solution.pressure[i] - pen_solution.pressure[i]).abs() <= tol);
            }
        }
    }
}

#[test]
fn fft_default_changes_the_first_pressure_step() {
    let m = matrix(GRID, 0.0, 0.0);
    let h: Vec<_> = (0..12).map(|i| -0.3 - (i % 4) as f64 * 0.015).collect();
    let mut p = problem(GRID, &m, &h, NormalControl::Penetration(0.0));
    p.solver = SolverParams {
        maxcg: 1,
        ..SolverParams::default()
    };
    assert_eq!(p.solver.preconditioner, Preconditioner::Fft);
    p.initial = Some(InitialState {
        in_contact: &[true; 12],
        pressure: &[0.0; 12],
    });
    let fft = solve_normal(&p).unwrap();
    p.solver.preconditioner = Preconditioner::None;
    let plain = solve_normal(&p).unwrap();
    assert_eq!((fft.iterations, plain.iterations), (1, 1));
    assert!(fft
        .pressure
        .iter()
        .zip(plain.pressure)
        .any(|(left, right)| (left - right).abs() > 1e-6));
}

#[test]
fn singular_fft_preconditioner_is_reported_before_iteration() {
    let m = elastic_piecewise_constant(
        ElasticParams { nu: 1.0, ak: 0.0 },
        GridSpec {
            mx: GRID.mx,
            my: GRID.my,
            dx: GRID.dx,
            dy: GRID.dy,
            xshift: 0.0,
            yshift: 0.0,
        },
    )
    .unwrap();
    let mut p = problem(GRID, &m, &[0.0; 12], NormalControl::Penetration(0.1));
    p.solver.preconditioner = Preconditioner::Fft;
    assert_eq!(solve_normal(&p), Err(NormalError::InvalidSolverParams));
}

#[test]
fn active_check_removes_negative_pressure_and_adds_exterior_penetration() {
    let g = UniformGrid {
        mx: 3,
        my: 1,
        ..GRID
    };
    let m = matrix(g, 0.0, 0.0);
    let mut p = problem(g, &m, &[2.0, -1.0, -0.5], NormalControl::Penetration(0.0));
    p.initial = Some(InitialState {
        in_contact: &[true, false, false],
        pressure: &[0.0, 123.0, 45.0],
    });
    p.solver.maxcg = 1;
    let first = solve_normal(&p).unwrap();
    assert!(!first.converged && first.pressure[0] < 0.0 && first.err > 0.0);
    assert_eq!(first.iterations, 1);
    assert_eq!(first.in_contact, [true, false, false]);
    assert_eq!(first.pressure[1..], [0.0, 0.0]);
    p.solver.maxcg = 2;
    let reset = solve_normal(&p).unwrap();
    assert_eq!(reset.in_contact, [false, true, true]);
    assert_eq!(reset.pressure, [0.0; 3]);
    assert!(!reset.converged);
    p.solver.maxcg = 100;
    let s = solve_normal(&p).unwrap();
    assert!(s.converged && s.pressure[1] > 0.0 && s.pressure[2] > 0.0);
    assert_eq!(s.in_contact, reset.in_contact);
}

#[test]
fn single_contact_uses_the_small_positive_curvature_denominator() {
    let g = UniformGrid {
        mx: 1,
        my: 1,
        ..GRID
    };
    let m = matrix(g, 0.0, 0.0);
    let p = problem(g, &m, &[0.0], NormalControl::Penetration(2e-13));
    let s = solve_normal(&p).unwrap();
    let want = s.pen * p.shear_modulus / m.get(0, 0, 3, 3);
    assert!(s.converged && (s.pressure[0] - want).abs() <= 4.0 * f64::EPSILON * want);
}

#[test]
fn normal_validation_checks_the_loaded_component() {
    let g = UniformGrid {
        mx: 1,
        my: 1,
        ..GRID
    };
    let m = matrix(g, g.dx / 2.0, g.dy / 2.0);
    assert!(m.get(0, 0, 1, 3).is_nan());
    let p = problem(g, &m, &[0.0], NormalControl::Force(2.0));
    let s = solve_normal(&p).unwrap();
    assert!(s.converged && s.pen.is_finite());
    assert_eq!(s.pressure[0], 2.0 / (g.dx * g.dy));
    let bad = matrix(g, 1e200, 0.0);
    assert!(!bad.get(0, 0, 3, 3).is_finite());
    assert_eq!(
        solve_normal(&NormalProblem {
            influence: &bad,
            ..p
        }),
        Err(NormalError::NonFiniteInput)
    );
}

#[test]
fn force_initialization_discards_exterior_pressure_before_scaling() {
    let g = UniformGrid {
        mx: 3,
        my: 1,
        dx: 0.5,
        dy: 1.0,
    };
    let m = matrix(g, 0.0, 0.0);
    let pen = 0.3;
    for (initial, want) in [
        ([1.0, 100.0, 3.0], [3.0, 0.0, 9.0]),
        ([1e-7, 100.0, 3e-7], [6.0, 0.0, 6.0]),
    ] {
        let u = displacements(g, &m, 4.0, &want);
        let h = [pen - u[0], pen - u[1] + 0.2, pen - u[2]];
        let mut p = problem(g, &m, &h, NormalControl::Force(6.0));
        p.initial = Some(InitialState {
            in_contact: &[true, false, true],
            pressure: &initial,
        });
        p.solver.maxcg = 1;
        let s = solve_normal(&p).unwrap();
        assert!(s.converged && (s.pen - pen).abs() < 8.0 * f64::EPSILON);
        assert_eq!(s.iterations, 1);
        assert_eq!(s.in_contact, [true, false, true]);
        for (got, want) in s.pressure.iter().zip(want) {
            assert!((got - want).abs() < 16.0 * f64::EPSILON);
        }
    }
}

#[test]
fn divergence_is_an_error_at_the_iteration_limit() {
    let g = UniformGrid {
        mx: 3,
        my: 3,
        dx: 1.0,
        dy: 1.0,
    };
    let m = matrix(g, 0.0, 0.0);
    let mut p = problem(g, &m, &[-0.01; 9], NormalControl::Penetration(0.0));
    p.initial = Some(InitialState {
        in_contact: &[true; 9],
        pressure: &[3.0, -1.0, 3.0, -1.0, 3.0, -1.0, 3.0, -1.0, 3.0],
    });
    p.shear_modulus = 1.0;
    p.solver.maxcg = 2;
    let err = solve_normal(&p).unwrap_err();
    assert!(
        matches!(err, NormalError::Diverged { iterations: 2, rms_upd, rms_xk } if rms_upd > rms_xk && rms_xk > 0.0)
    );
}

#[test]
fn subpatch_matvec_weights_follow_source_rows_and_ignore_exterior_sources() {
    let m = matrix(GRID, 0., 0.);
    let mut p = problem(GRID, &m, &[0.; 12], NormalControl::Penetration(1.));
    let labels = [1, 0, 2, 1, 2, 0, 0, 2, 1, 1, 0, 2];
    // 取非对称权重，以便区分源、目标下标。0 号目标接收各子斑的完整位移。
    let weights = [vec![1., 0.25], vec![0.75, 1.]];
    let sub = SubPatchInteraction {
        label: &labels,
        facsep: &weights,
    };
    let pressure = [1., 999., 2., 3., 4., 999., 999., 5., 6., 7., 999., 8.];
    for conv in [Convolution::Direct, Convolution::Fft] {
        p.solver.convolution = conv;
        let mut work = super::subpatch::MatVecWorkspace::default();
        let mut kernel = super::subpatch::MatVec::new(&p, Some(sub), &mut work).unwrap();
        let mut out = [-1.; 12];
        kernel.apply(0..12, &pressure, &mut out).unwrap();
        for (i, &target) in labels.iter().enumerate() {
            let mut want = 0.;
            for (j, &source) in labels.iter().enumerate() {
                if source == 0 {
                    continue;
                }
                let w = if target == 0 {
                    1.
                } else {
                    weights[source - 1][target - 1]
                };
                let ix = (i % GRID.mx) as isize - (j % GRID.mx) as isize;
                let iy = (i / GRID.mx) as isize - (j / GRID.mx) as isize;
                want += w * m.get(ix, iy, 3, 3) * pressure[j] / p.shear_modulus;
            }
            assert!((out[i] - want).abs() < 4e-15);
        }
    }
    let invalid = SubPatchInteraction {
        label: &[3; 12],
        ..sub
    };
    assert_eq!(
        solve_normal_subpatches(&p, &invalid),
        Err(NormalError::InvalidSubpatch)
    );
}

#[test]
fn reused_workspace_restarts_the_active_set_and_cg_direction() {
    let m = matrix(GRID, 0., 0.);
    let h: Vec<_> = (0..12).map(|i| (i as f64 - 5.).abs() * 0.05).collect();
    let mut p = problem(GRID, &m, &h, NormalControl::Penetration(0.1));
    let mut work = NormalWorkspace::default();
    let weights = [vec![1., 0.25], vec![0.75, 1.]];
    let sub = SubPatchInteraction {
        label: &[1, 1, 2, 2, 1, 1, 2, 2, 1, 1, 2, 2],
        facsep: &weights,
    };
    let initial = InitialState {
        in_contact: &[true; 12],
        pressure: &[0.3; 12],
    };
    for i in [0, 1, 2, 3, 4, 5, 0] {
        p.solver.maxcg = if i == 1 { 1 } else { 150 };
        p.solver.preconditioner = if i == 4 {
            Preconditioner::None
        } else {
            Preconditioner::Fft
        };
        p.solver.convolution = if i == 3 {
            Convolution::Direct
        } else {
            Convolution::Fft
        };
        p.initial = (i % 2 == 1).then_some(initial);
        p.control = match i {
            2 => NormalControl::Penetration(-1.),
            3 => NormalControl::Force(4.),
            _ => NormalControl::Penetration(0.1),
        };
        let sub = (i >= 4).then_some(sub);
        let mut slip = [true; 12];
        let mut fresh_slip = slip;
        let got = solve_with_workspace(&p, sub, Some(&mut slip), &mut work).unwrap();
        let want = solve_with_workspace(
            &p,
            sub,
            Some(&mut fresh_slip),
            &mut NormalWorkspace::default(),
        )
        .unwrap();
        assert_eq!(slip, fresh_slip);
        assert_eq!(got.in_contact, want.in_contact);
        assert_eq!(got.iterations, want.iterations);
        assert_eq!(got.converged, want.converged);
        let bits = |s: &NormalSolution| {
            s.pressure
                .iter()
                .copied()
                .chain([s.pen, s.fn_total, s.err])
                .map(f64::to_bits)
                .collect::<Vec<_>>()
        };
        assert_eq!(bits(&got), bits(&want));
    }
}

#[test]
fn shifted_fft_windows_share_spectra_but_not_sources() {
    use super::spectral::NormalFft;
    use crate::influence::{fft_preconditioner, Window};
    let grid = UniformGrid {
        mx: 19,
        my: 17,
        ..GRID
    };
    let (mx, my) = (grid.mx, grid.my);
    let m = matrix(grid, 0.17, -0.14);
    let inverse = fft_preconditioner(&m, 4.).unwrap();
    let mut fft = NormalFft::new(mx, my, 0.25);
    // 首两窗的起点和矩形尺寸均不同，补零后均为 16 × 16。
    // 之后穿插全网格、另一种局部尺寸；复查原窗口与全零源。
    for (x, y, width, height) in [
        (2, 2, 5, 7),
        (9, 6, 6, 8),
        (0, 0, mx, my),
        (3, 1, 8, 9),
        (2, 2, 5, 7),
    ] {
        let targets: Vec<_> = (y..y + height)
            .flat_map(|iy| (x..x + width).map(move |ix| iy * mx + ix))
            .collect();
        let win = Window::enclosing(mx, my, targets.iter().copied()).unwrap();
        if width <= 6 {
            assert_eq!((win.width, win.height), (width + 2, height));
            assert_eq!(win.shape(), (16, 16));
        }
        for (op, is_inverse) in [(&m, false), (&inverse, true)] {
            let mut input = vec![0.; mx * my];
            for &i in &targets {
                input[i] = ((i * 17 % 41) as f64 - 20.) / 8.;
            }
            for zero in [false, true] {
                if zero {
                    input.fill(0.);
                }
                let mut got = vec![-1.; mx * my];
                let mut want = got.clone();
                fft.apply(op, is_inverse, targets.iter().copied(), &input, &mut got)
                    .unwrap();
                NormalFft::new(mx, my, 0.25)
                    .apply(op, is_inverse, targets.iter().copied(), &input, &mut want)
                    .unwrap();
                assert!(got
                    .iter()
                    .zip(want)
                    .all(|(a, b)| a.to_bits() == b.to_bits()));
                // 用独立的物理偏移求和排除两条 FFT 路径共有的环绕错误。
                for &i in &targets {
                    let (mut sum, mut scale) = (0., 0.);
                    for &j in &targets {
                        let dx = (i % mx) as isize - (j % mx) as isize;
                        let dy = (i / mx) as isize - (j / mx) as isize;
                        let term = op.get(dx, dy, 3, 3) * input[j] * 0.25;
                        sum += term;
                        scale += term.abs();
                    }
                    assert!(
                        (got[i] - sum).abs() <= (targets.len() as f64 + 4.) * f64::EPSILON * scale
                    );
                }
            }
        }
    }
}
