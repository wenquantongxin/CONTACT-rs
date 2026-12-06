use super::*;

#[test]
fn rejects_nonfinite_inputs_including_exterior_initial_pressure() {
    let g = UniformGrid {
        mx: 2,
        my: 1,
        ..GRID
    };
    let m = matrix(g, 0.0, 0.0);
    let base = problem(g, &m, &[0.0; 2], NormalControl::Penetration(0.0));
    for v in [f64::NAN, f64::INFINITY, f64::NEG_INFINITY] {
        let values = [0.0, v];
        let initial = InitialState {
            in_contact: &[true, false],
            pressure: &values,
        };
        for p in [
            NormalProblem {
                grid: UniformGrid { dx: v, ..g },
                ..base
            },
            NormalProblem {
                grid: UniformGrid { dy: v, ..g },
                ..base
            },
            NormalProblem { h: &values, ..base },
            NormalProblem {
                initial: Some(initial),
                ..base
            },
            NormalProblem {
                shear_modulus: v,
                ..base
            },
            NormalProblem {
                control: NormalControl::Force(v),
                ..base
            },
            NormalProblem {
                control: NormalControl::Penetration(v),
                ..base
            },
            NormalProblem {
                solver: SolverParams {
                    eps: v,
                    ..base.solver
                },
                ..base
            },
        ] {
            assert_eq!(solve_normal(&p), Err(NormalError::NonFiniteInput));
        }
    }
}

#[test]
fn validates_grid_fields_influence_and_solver_before_early_return() {
    let g = UniformGrid {
        mx: 2,
        my: 2,
        ..GRID
    };
    let m = matrix(g, 0.0, 0.0);
    let p = problem(g, &m, &[1.0; 4], NormalControl::Penetration(0.0));
    for grid in [
        UniformGrid { mx: 0, ..g },
        UniformGrid { my: 0, ..g },
        UniformGrid { dx: 0.0, ..g },
        UniformGrid { dy: -0.1, ..g },
        UniformGrid {
            mx: usize::MAX,
            ..g
        },
        UniformGrid {
            dx: 2.0 * g.dx,
            ..g
        },
        UniformGrid {
            dy: g.dy / 2.0,
            ..g
        },
    ] {
        assert_eq!(
            solve_normal(&NormalProblem { grid, ..p }),
            Err(NormalError::InvalidGrid)
        );
    }
    assert_eq!(
        solve_normal(&NormalProblem { h: &[0.0; 3], ..p }),
        Err(NormalError::LengthMismatch)
    );
    for state in [
        InitialState {
            in_contact: &[true; 3],
            pressure: &[0.0; 4],
        },
        InitialState {
            in_contact: &[true; 4],
            pressure: &[0.0; 5],
        },
    ] {
        assert_eq!(
            solve_normal(&NormalProblem {
                initial: Some(state),
                ..p
            }),
            Err(NormalError::LengthMismatch)
        );
    }
    for grid in [UniformGrid { mx: 1, ..g }, UniformGrid { my: 1, ..g }] {
        let small = matrix(grid, 0.0, 0.0);
        assert_eq!(
            solve_normal(&NormalProblem {
                influence: &small,
                ..p
            }),
            Err(NormalError::InfluenceGridTooSmall)
        );
    }
    for shear_modulus in [0.0, -1.0] {
        assert_eq!(
            solve_normal(&NormalProblem { shear_modulus, ..p }),
            Err(NormalError::NonPositiveModulus)
        );
    }
    for (maxcg, eps) in [(0, 1e-9), (1, 0.0), (1, -0.1), (1, 1.0), (1, 2.0)] {
        assert_eq!(
            solve_normal(&NormalProblem {
                solver: SolverParams {
                    maxcg,
                    eps,
                    ..p.solver
                },
                ..p
            }),
            Err(NormalError::InvalidSolverParams)
        );
    }
    for f in [0.0, -2.0] {
        assert_eq!(
            solve_normal(&NormalProblem {
                control: NormalControl::Force(f),
                ..p
            }),
            Err(NormalError::NonPositiveForce)
        );
    }
}
