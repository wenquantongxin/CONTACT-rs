use super::*;
use crate::influence::{elastic_piecewise_constant, ElasticParams, GridSpec};
use crate::normal::{Preconditioner, UniformGrid};

fn matrix(mx: usize, my: usize, xshift: f64, yshift: f64, ak: f64) -> InfluenceMatrix {
    elastic_piecewise_constant(
        ElasticParams { ak, nu: 0.28 },
        GridSpec {
            mx,
            my,
            dx: 0.7,
            dy: 1.2,
            xshift,
            yshift,
        },
    )
    .unwrap()
}

fn problem<'a>(m: &'a InfluenceMatrix, pn: &'a [f64], contact: &'a [bool]) -> ShiftProblem<'a> {
    let grid = UniformGrid {
        mx: m.mx(),
        my: m.my(),
        dx: m.dx(),
        dy: m.dy(),
    };
    ShiftProblem {
        grid,
        x0: -0.5 * (grid.mx - 1) as f64 * grid.dx,
        y0: -0.5 * (grid.my - 1) as f64 * grid.dy,
        influence: m,
        shear_modulus: 17.0,
        normal_pressure: pn,
        in_contact: contact,
        friction: 0.3,
        shift: RigidShift {
            cksi: 0.0,
            ceta: 0.0,
            cphi: 0.0,
        },
        solver: TangentialSolverParams {
            eps: 1e-12,
            ..Default::default()
        },
    }
}

#[test]
fn zero_shift_and_empty_contact() {
    assert_eq!(
        TangentialSolverParams::default(),
        TangentialSolverParams {
            maxcg: 999,
            maxin: 20,
            eps: 1e-5,
            preconditioner: Preconditioner::Fft,
            convolution: Convolution::Fft,
        }
    );
    let m = matrix(4, 3, 0.0, 0.0, 0.0);
    let mut p = problem(&m, &[2.0; 12], &[true; 12]);
    let s = solve_shift(&p).unwrap();
    assert_eq!(
        (s.inner_iterations, s.tang_iterations, s.err, s.converged),
        (1, 1, 0.0, true)
    );
    assert_eq!(s.state, [ElementState::Adhesion; 12]);
    assert_eq!(
        (s.history[0].adhesion, s.history[0].slip, s.history[0].difid),
        (12, 0, p.solver.eps * 1e-6)
    );
    for a in [&s.px, &s.py, &s.sx, &s.sy] {
        assert_eq!(a.as_slice(), [0.0; 12]);
    }
    p.in_contact = &[false; 12];
    let empty = solve_shift(&p).unwrap();
    assert_eq!(
        (
            empty.inner_iterations,
            empty.tang_iterations,
            empty.err,
            empty.converged
        ),
        (0, 0, 0.0, true)
    );
    assert_eq!(empty.state, [ElementState::Exterior; 12]);
    assert!(empty.history.is_empty());
    assert_eq!((empty.fx, empty.fy, empty.mz), (0.0, 0.0, 0.0));
}

#[test]
fn reflection_symmetry_and_far_beyond_full_sliding() {
    let m = matrix(5, 3, 0.0, 0.0, 0.0);
    let mut p = problem(&m, &[1.5; 15], &[true; 15]);
    p.shift.cksi = 0.012;
    let s = solve_shift(&p).unwrap();
    assert!(s.converged && s.fx < 0.0);
    for y in 0..3 {
        for x in 0..5 {
            let i = x + 5 * y;
            assert!((s.px[i] - s.px[4 - x + 5 * y]).abs() < 2e-11);
            assert!((s.px[i] - s.px[x + 5 * (2 - y)]).abs() < 2e-11);
            assert!((s.py[i] + s.py[x + 5 * (2 - y)]).abs() < 2e-11);
        }
    }
    p.shift.cksi = 10.0;
    let s = solve_shift(&p).unwrap();
    assert!(s.converged);
    for i in 0..15 {
        assert_eq!(s.state[i], ElementState::Slip);
        assert!(
            (s.px[i].hypot(s.py[i]) - p.friction * p.normal_pressure[i]).abs() < 4.0 * f64::EPSILON
        );
        assert!(s.sx[i] * s.px[i] + s.sy[i] * s.py[i] < 0.0);
    }
}

#[test]
fn both_preconditioners_resolve_the_same_coupled_shift() {
    let m = matrix(6, 4, 0.0, 0.0, 0.08);
    let pn: Vec<_> = (0..24)
        .map(|i| {
            if i % 6 == 0 {
                -1234.0
            } else {
                0.2 + (i % 5) as f64
            }
        })
        .collect();
    let contact: Vec<_> = pn.iter().map(|&p| p > 0.0).collect();
    let mut p = problem(&m, &pn, &contact);
    p.shift = RigidShift {
        cksi: 0.015,
        ceta: -0.009,
        cphi: 0.004,
    };
    p.solver.eps = 1e-10;
    let fft = solve_shift(&p).unwrap();
    p.solver.preconditioner = Preconditioner::None;
    let plain = solve_shift(&p).unwrap();
    assert!(fft.converged && plain.converged);
    assert_eq!(fft.state, plain.state);
    assert!(fft.state.contains(&ElementState::Slip) && fft.state.contains(&ElementState::Adhesion));
    let mut moment = 0.0;
    for i in 0..24 {
        assert!((fft.px[i] - plain.px[i]).abs() < 100.0 * p.solver.eps);
        assert!((fft.py[i] - plain.py[i]).abs() < 100.0 * p.solver.eps);
        let (ix, iy) = ((i % 6) as isize, (i / 6) as isize);
        let (x, y) = (p.x0 + ix as f64 * p.grid.dx, p.y0 + iy as f64 * p.grid.dy);
        moment += (x * fft.py[i] - y * fft.px[i]) * p.grid.dx * p.grid.dy;
        if !contact[i] {
            assert_eq!([fft.px[i], fft.py[i], fft.sx[i], fft.sy[i]], [0.0; 4]);
            continue;
        }
        let mut slip = [
            -y * p.shift.cphi + p.shift.cksi,
            x * p.shift.cphi + p.shift.ceta,
        ];
        for (j, &inside) in contact.iter().enumerate() {
            if !inside {
                continue;
            }
            let (dx, dy) = (ix - (j % 6) as isize, iy - (j / 6) as isize);
            for (k, v) in slip.iter_mut().enumerate() {
                *v += (m.get(dx, dy, k + 1, 1) * fft.px[j]
                    + m.get(dx, dy, k + 1, 2) * fft.py[j]
                    + m.get(dx, dy, k + 1, 3) * pn[j])
                    / p.shear_modulus;
            }
        }
        assert!((slip[0] - fft.sx[i]).abs() < 1e-10 && (slip[1] - fft.sy[i]).abs() < 1e-10);
    }
    assert!((fft.mz - moment).abs() < 1e-13);
    p.solver.maxcg = 1;
    let limited = solve_shift(&p).unwrap();
    assert!(!limited.converged);
    assert_eq!(limited.history.len(), limited.inner_iterations);
    assert_eq!(limited.history.last().unwrap().iteration, 1);
}

#[test]
fn outer_t5_projects_before_t7_releases() {
    use solve::Fields;
    let m = matrix(2, 1, 0.0, 0.0, 0.0);
    let p = problem(&m, &[2.7, 1.0], &[true; 2]);
    let k = operators::Kernel::new(&operators::ContactData::from(&p)).unwrap();
    let check = |fields: &mut Fields, err, capped| {
        solve::check_outer(&k, fields, p.friction, err, [1.0, 2.0], capped)
    };
    let mut f = Fields::new(2);
    f.traction = [[3.1, -1.7], [0.3, 0.0]].to_vec();
    f.slip = [[0.0; 2], [2.0, 0.0]].to_vec();
    f.state[1] = ElementState::Slip;
    let norm = (3.1_f64 * 3.1 + 1.7 * 1.7).sqrt();
    assert!(!check(&mut f, 0.01, true));
    assert_eq!(f.state, [ElementState::Slip; 2]);
    assert_eq!(
        f.traction[0],
        [
            3.1 * p.friction * 2.7 / norm,
            -1.7 * p.friction * 2.7 / norm
        ]
    );
    assert!(!check(&mut f, 0.01, false));
    assert_eq!(f.state, [ElementState::Slip, ElementState::Adhesion]);
    // 扫描达到上限仍执行 T7；释放粘着后直接返回就绪。
    f.state[1] = ElementState::Slip;
    assert!(check(&mut f, 0.01, true));
    assert_eq!(f.state, [ElementState::Slip, ElementState::Adhesion]);
    assert!(check(&mut f, 0.01, false));
    // T5 在恰好达到上界时也切换，T7 在功恰好等于容差时保留滑移状态。
    f.state.fill(ElementState::Adhesion);
    f.traction = [[k.sites[0].bound, 0.0], [0.0, 0.0]].to_vec();
    f.slip = [[0.0, 1.0], [0.0, 0.0]].to_vec();
    assert!(!check(&mut f, 0.0, false));
    assert_eq!(f.state[0], ElementState::Slip);
    assert!(check(&mut f, 0.0, false));
}

#[test]
fn unit_load_uses_expanded_area_including_narrow_empty_rows() {
    for mx in [1, 2, 3, 5] {
        let m = matrix(mx, 3, 0.0, 0.0, 0.0);
        let mut contact = vec![false; mx * 3];
        contact[mx + mx - 1] = true;
        let pn = vec![1.0; mx * 3];
        let p = problem(&m, &pn, &contact);
        let k = operators::Kernel::new(&operators::ContactData::from(&p)).unwrap();
        let actual = k.unit_displacement();
        let cx = (mx / 2).saturating_sub(1) as isize;
        for (d, &got) in actual.iter().enumerate() {
            let mut total = 0.0;
            for y in 0..3 {
                let mut rowsum = 0.0;
                for x in 0..mx {
                    if (y == 1 && x + 2 >= mx) || (y != 1 && mx <= 2 && x == 0) {
                        rowsum += m.get(cx - x as isize, -(y as isize), d + 1, d + 1);
                    }
                }
                total += rowsum;
            }
            assert_eq!(got, total * (1.0 / p.shear_modulus));
        }
    }
}

#[test]
fn validates_every_public_error() {
    use TangentialError::*;
    let m = matrix(2, 2, 0.0, 0.0, 0.0);
    let p = problem(&m, &[2.0; 4], &[true; 4]);
    let check = |p: ShiftProblem<'_>, e| assert_eq!(solve_shift(&p), Err(e));
    check(
        ShiftProblem {
            friction: f64::NAN,
            ..p
        },
        NonFiniteInput,
    );
    check(
        ShiftProblem {
            normal_pressure: &[f64::INFINITY; 4],
            in_contact: &[false; 4],
            ..p
        },
        NonFiniteInput,
    );
    check(
        ShiftProblem {
            in_contact: &[true],
            ..p
        },
        LengthMismatch,
    );
    check(
        ShiftProblem {
            normal_pressure: &[],
            ..p
        },
        LengthMismatch,
    );
    check(
        ShiftProblem {
            grid: UniformGrid { dx: -1.0, ..p.grid },
            ..p
        },
        InvalidGrid,
    );
    check(
        ShiftProblem {
            grid: UniformGrid { dy: 9.0, ..p.grid },
            ..p
        },
        InvalidGrid,
    );
    check(
        ShiftProblem {
            grid: UniformGrid {
                mx: 4,
                my: 1,
                ..p.grid
            },
            ..p
        },
        InfluenceGridTooSmall,
    );
    check(
        ShiftProblem {
            shear_modulus: 0.0,
            ..p
        },
        NonPositiveModulus,
    );
    check(
        ShiftProblem {
            solver: TangentialSolverParams {
                eps: 1.0,
                ..p.solver
            },
            ..p
        },
        InvalidSolverParams,
    );
    check(
        ShiftProblem {
            solver: TangentialSolverParams {
                maxin: 0,
                ..p.solver
            },
            ..p
        },
        InvalidSolverParams,
    );
    check(
        ShiftProblem {
            solver: TangentialSolverParams {
                maxcg: 0,
                ..p.solver
            },
            ..p
        },
        InvalidSolverParams,
    );
    check(
        ShiftProblem {
            shear_modulus: f64::MAX,
            ..p
        },
        InvalidSolverParams,
    );
    check(ShiftProblem { friction: 0.0, ..p }, InvalidFriction);
    check(
        ShiftProblem {
            normal_pressure: &[1.0, 1.0, 0.0, 1.0],
            ..p
        },
        InvalidPressure,
    );
    let shifted = matrix(2, 2, 0.13, 0.2, 0.0);
    check(
        ShiftProblem {
            influence: &shifted,
            ..p
        },
        NonDiagonalSelfTerm,
    );
    let singular = matrix(2, 2, m.dx() / 2.0, m.dy() / 2.0, 0.3);
    check(
        ShiftProblem {
            influence: &singular,
            ..p
        },
        NonFiniteInput,
    );
}

#[path = "rolling_tests.rs"]
mod rolling_tests;
