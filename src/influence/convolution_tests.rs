use super::{Convolution, InfluenceMatrix, Window, Workspace};

fn matrix(mx: usize, my: usize) -> InfluenceMatrix {
    InfluenceMatrix {
        mx,
        my,
        dx: 1.0,
        dy: 1.0,
        cf: vec![0.0; 36 * mx * my],
        plain_elastic: None,
    }
}

#[test]
fn fft_matches_random_linear_convolutions_in_full_and_local_windows() {
    let mut seed = 15u64;
    let mut sample = || {
        seed = seed.wrapping_mul(6364136223846793005).wrapping_add(1);
        ((seed >> 11) as f64) * 2f64.powi(-52) - 1.0
    };
    for (mx, my) in [(1, 1), (1, 11), (13, 1), (7, 5), (15, 11), (16, 13)] {
        // 系数域大于求解网格，含非偶对称系数，覆盖负偏移与零填充。
        let mut m = matrix(mx + 1, my + 1);
        for v in &mut m.cf {
            *v = sample();
        }
        let n = mx * my;
        for local in [false, true] {
            let points: Vec<_> = (0..n)
                .filter(|i| {
                    !local
                        || (i % mx >= mx / 3
                            && i % mx <= mx / 2
                            && i / mx >= my / 3
                            && i / mx <= my / 2)
                })
                .collect();
            let inputs: Vec<_> = points.iter().map(|_| [sample(), sample()]).collect();
            let window = Window::enclosing(mx, my, points.iter().copied()).unwrap();
            if !local {
                assert_eq!(window, Window::full(mx, my));
            }
            let (nx, ny) = window.shape();
            let mut w = Workspace::new((nx, ny), 2).unwrap();
            let a = w.spectrum(&m, 1, 1, (mx, my)).unwrap();
            let b = w.spectrum(&m, 1, 2, (mx, my)).unwrap();
            for l in 0..2 {
                w.load(
                    l,
                    points
                        .iter()
                        .zip(&inputs)
                        .map(|(&i, v)| (window.offset(i, nx), v[l])),
                );
            }
            w.evaluate(
                &[(&a, 0), (&b, 1)],
                points.iter().map(|&i| window.offset(i, nx)),
            );
            for &i in &points {
                let (mut sum, mut correction, mut scale) = (0.0, 0.0, 0.0);
                for (&j, v) in points.iter().zip(&inputs) {
                    let x = (i % mx) as isize - (j % mx) as isize;
                    let y = (i / mx) as isize - (j / mx) as isize;
                    for (l, value) in v.iter().enumerate() {
                        let term = m.get(x, y, 1, l + 1) * value;
                        scale += term.abs();
                        let add = term - correction;
                        let next = sum + add;
                        correction = (next - sum) - add;
                        sum = next;
                    }
                }
                let mut got = 19.0;
                w.store(window.offset(i, nx), 1.0, &mut got, false);
                let bound = 8.0 * ((nx * ny) as f64).log2() * f64::EPSILON * scale;
                assert!(
                    (got - sum).abs() <= bound,
                    "{mx}×{my}, i={i}: {got} vs {sum}, bound={bound}"
                );
                let mut accumulated = 0.375;
                w.store(window.offset(i, nx), 0.25, &mut accumulated, true);
                assert_eq!(accumulated, 0.375 + got * 0.25);
            }
        }
    }
}

#[test]
fn window_guards_padding_and_exact_zero_plane() {
    assert_eq!(Convolution::default(), Convolution::Fft);
    assert_eq!(Window::enclosing(12, 8, std::iter::empty()), None);
    let w = Window::enclosing(12, 8, [29, 43].into_iter()).unwrap();
    assert_eq!((w.width, w.height), (5, 2));
    assert_eq!(w.offset(29, 10), 1);
    assert_eq!(w.offset(43, 10), 13);
    assert_eq!(Window::full(13, 7).shape(), (30, 16));
    assert_eq!(Window::full(1, 1).shape(), (2, 2));
    let m = matrix(4, 3);
    let w = Window::full(4, 3);
    let mut work = Workspace::new(w.shape(), 1).unwrap();
    let zero = work.spectrum(&m, 1, 3, (4, 3)).unwrap();
    work.load(0, [(0, 7.0), (4, 3.0)].into_iter());
    work.evaluate(&[(&zero, 0)], std::iter::once(0));
    let mut out = 45.0;
    work.store(0, 0.25, &mut out, true);
    assert_eq!(out, 45.0);
    work.store(0, 0.25, &mut out, false);
    assert_eq!(out.to_bits(), 0.0f64.to_bits());
    assert!(Workspace::new((usize::MAX, 4), 1).is_err());
}

#[test]
fn sparse_sources_preserve_small_preconditioner_tails_and_structural_zeros() {
    use super::{elastic_piecewise_constant, fft_preconditioner, ElasticParams, GridSpec};
    let (mx, my) = (24, 24);
    let m = elastic_piecewise_constant(
        ElasticParams { nu: 0.28, ak: 0.2 },
        GridSpec {
            mx,
            my,
            dx: 1.0,
            dy: 1.0,
            xshift: 0.0,
            yshift: 0.0,
        },
    )
    .unwrap();
    let pre = fft_preconditioner(&m, 1.0).unwrap();
    let window = Window::full(mx, my);
    let (nx, ny) = window.shape();
    let mut work = Workspace::new((nx, ny), 1).unwrap();
    let center = mx * (my / 2) + mx / 2;
    for (matrix, k, l) in [(&m, 1, 3), (&pre, 3, 3)] {
        let plane = work.spectrum(matrix, k, l, (mx, my)).unwrap();
        let sources = [(center, 1.0), (center + 1, -0.25), (center + mx, 0.125)];
        for count in [1, 3] {
            let v = &sources[..count];
            work.load(0, v.iter().map(|&(j, val)| (window.offset(j, nx), val)));
            work.evaluate(&[(&plane, 0)], (0..mx * my).map(|i| window.offset(i, nx)));
            for i in 0..mx * my {
                let (mut exact, mut scale) = (0.0, 0.0);
                for &(j, value) in v {
                    let dx = (i % mx) as isize - (j % mx) as isize;
                    let dy = (i / mx) as isize - (j / mx) as isize;
                    let term = matrix.get(dx, dy, k, l) * value;
                    exact += term;
                    scale += term.abs();
                }
                let mut got = 0.0;
                work.store(window.offset(i, nx), 1.0, &mut got, false);
                assert!(
                    (got - exact).abs() <= 8.0 * ((nx * ny) as f64).log2() * f64::EPSILON * scale,
                    "分量 {k},{l}，单元 {i}，源数 {count}，参考 {exact}，FFT {got}"
                );
            }
        }
    }
}

// 一个 dyadic 系数核用于隔离 Direct 的浮点求和顺序，避免平台对数库影响回归结果。
fn direct_fixture() -> InfluenceMatrix {
    let mut m = matrix(4, 1);
    let plane_len = 4 * m.mx * m.my;
    for dx in -4_isize..4 {
        let d = dx.unsigned_abs();
        let i = 8 + (dx + 4) as usize; // iy=0 的行起点为 2·mx
        let diagonal = match d {
            0 => 3.0,
            1 => 0.5,
            2 => 0.25,
            _ => 0.125,
        };
        for k in 0..3 {
            m.cf[(4 * k) * plane_len + i] = diagonal * (1.0 + 0.5 * k as f64);
        }
        if d > 0 {
            m.cf[plane_len + i] = 0.0625;
            m.cf[3 * plane_len + i] = 0.0625;
            m.cf[6 * plane_len + i] = dx.signum() as f64 * 0.125;
        }
    }
    m
}

#[test]
fn direct_solver_matches_pre_fft_contact_solution() {
    use crate::normal::*;
    use crate::tangential::*;
    let m = direct_fixture();
    let grid = UniformGrid {
        mx: 4,
        my: 1,
        dx: 1.,
        dy: 1.,
    };
    let normal = solve_normal(&NormalProblem {
        grid,
        h: &[1., 0.125, 0.25, 1.],
        influence: &m,
        shear_modulus: 4.,
        control: NormalControl::Force(0.75),
        initial: None,
        solver: SolverParams {
            maxcg: 64,
            eps: 1e-12,
            preconditioner: Preconditioner::None,
            convolution: Convolution::Direct,
        },
    })
    .unwrap();
    let shift = solve_shift(&ShiftProblem {
        grid,
        x0: -1.5,
        y0: 0.,
        influence: &m,
        shear_modulus: 4.,
        normal_pressure: &normal.pressure,
        in_contact: &normal.in_contact,
        friction: 1.,
        shift: RigidShift {
            cksi: 0.03125,
            ceta: 0.015625,
            cphi: 0.0078125,
        },
        solver: TangentialSolverParams {
            maxcg: 64,
            maxin: 20,
            eps: 1e-12,
            preconditioner: Preconditioner::None,
            convolution: Convolution::Direct,
        },
    })
    .unwrap();
    // 参照值由 C8 之前的直接求和实现运行同一输入得到。
    fn bits(values: &[f64]) -> Vec<u64> {
        values.iter().map(|v| v.to_bits()).collect()
    }
    assert_eq!(
        bits(&normal.pressure),
        bits(&[0.0, 0.42500000000000004, 0.32499999999999996, 0.0])
    );
    assert_eq!(normal.in_contact, [false, true, true, false]);
    assert_eq!(
        bits(&[normal.pen, normal.fn_total, normal.err]),
        bits(&[0.84375, 0.75, 0.0])
    );
    assert_eq!(normal.iterations, 6);
    assert!(normal.converged);
    assert_eq!(
        bits(&shift.px),
        bits(&[0.0, -0.018433317553729466, -0.05615736924193288, 0.0])
    );
    assert_eq!(
        bits(&shift.py),
        bits(&[0.0, -0.006979735957386031, -0.01594180348552275, 0.0])
    );
    assert_eq!(bits(&shift.sx), bits(&[0.0; 4]));
    assert_eq!(bits(&shift.sy), bits(&[0.0; 4]));
    use ElementState::{Adhesion, Exterior};
    assert_eq!(shift.state, [Exterior, Adhesion, Adhesion, Exterior]);
    assert_eq!(
        bits(&[shift.fx, shift.fy, shift.mz, shift.err]),
        bits(&[
            -0.07459068679566234,
            -0.022921539442908784,
            -0.00448103376406836,
            0.0
        ])
    );
    assert_eq!((shift.inner_iterations, shift.tang_iterations), (5, 1));
    assert!(shift.converged);
}
