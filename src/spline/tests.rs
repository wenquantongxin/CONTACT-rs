use super::{solve_cubic_newton, CubicRoot, Spline2, SplineError};

fn close(a: f64, b: f64) {
    assert!((a - b).abs() < 3e-13, "{a} != {b}");
}

#[test]
fn natural_sections_interpolate_and_join_within_each_section() {
    let s = [0.0, 0.75, 2.0, 3.5, 5.0, 7.0];
    let y = [2.0, 1.0, 4.0, 0.0, 2.5, -1.0];
    let z = [1.0, -2.0, 0.5, 1.5, 4.0, 2.0];
    let spline = Spline2::interpolate(&s, &y, &z, &[0, 3, 5]).unwrap();
    let (ay, az) = spline.coefficients();
    for (i, &t) in s.iter().enumerate() {
        let p = spline.eval(t, None);
        close(p.y, y[i]);
        close(p.z, z[i]);
    }
    for c in [ay, az] {
        for (first, last) in [(0, 3), (3, 5)] {
            close(c[first][2], 0.0);
            for i in first..last {
                let h = s[i + 1] - s[i];
                let [_, b, k, d] = c[i];
                let left_slope = b + 2.0 * k * h + 3.0 * d * h * h;
                let left_curvature = 2.0 * k + 6.0 * d * h;
                if i + 1 == last {
                    close(left_curvature, 0.0);
                } else {
                    close(left_slope, c[i + 1][1]);
                    close(left_curvature, 2.0 * c[i + 1][2]);
                }
            }
        }
        assert_eq!(c[5][2..], [0.0; 2]);
    }
    for bad in [&[0.0, 0.0][..], &[1.0, 0.0], &[0.0, f64::NAN]] {
        assert!(matches!(
            Spline2::interpolate(bad, &y[..2], &z[..2], &[0, 1]),
            Err(SplineError::InvalidCoordinate)
        ));
    }
}

#[test]
fn knot_side_trim_and_exterior_values() {
    let spline =
        Spline2::interpolate(&[0., 2., 3.], &[0., 4., 7.], &[0., -2., 3.], &[0, 1, 2]).unwrap();
    let p = spline.eval(2., Some(999.));
    assert_eq!((p.y, p.z, p.dy, p.dz), (4., -2., 3., 5.));
    let left = spline.trim(0, 1).unwrap();
    assert_eq!(left.eval(2., None).dy, 2.0); // 截段末点按左段求值。
    assert_eq!(left.eval(2.1, None).dy, 3.0); // 截取时保留了原右段的端点斜率。
    let out = left.eval(-1., Some(999.));
    assert_eq!([out.y, out.z, out.dy, out.dz, out.d2y, out.d2z], [999.; 6]);
    assert_eq!(spline.trim_by_s(0.25, 2.25).unwrap().s(), spline.s());
    assert!(spline.trim(2, 1).is_err());
}

#[test]
fn transform_positions_derivatives_and_invert_both_coordinates() {
    let mut spline = Spline2::interpolate(
        &[0., 1., 2., 4.],
        &[7., 6., 3., 0.],
        &[-3., -2., 1., 5.],
        &[0, 3],
    )
    .unwrap();
    let p = spline.eval(1.25, None);
    assert!((spline.s_at_y(p.y).unwrap() - 1.25).abs() < 1e-8);
    assert!((spline.s_at_z(p.z).unwrap() - 1.25).abs() < 1e-8);
    assert_eq!(spline.s_at_y(7.).unwrap(), -1e-9);
    assert_eq!(spline.s_at_y(0.).unwrap(), 4. + 1e-9);
    spline.translate(3., -1.);
    spline.rotate(std::f64::consts::FRAC_PI_2, 2., 3.);
    let q = spline.eval(1.25, None);
    close(q.y, 2. - (p.z - 1. - 3.));
    close(q.z, 3. + (p.y + 3. - 2.));
    close(q.dy, -p.dz);
    close(q.dz, p.dy);
    close(q.d2y, -p.d2z);
    close(q.d2z, p.d2y);
}

#[test]
fn symmetric_profile_has_a_minimum_between_two_knots() {
    let s = [0., 1., 2., 3.];
    let spline = Spline2::interpolate(&s, &s, &[2., 0., 0., 2.], &[0, 3]).unwrap();
    let t = spline.s_at_min_z();
    close(t, 1.5);
    let at = spline.eval(t, None);
    close(at.z, -0.3);
    close(at.dz, 0.0);
    assert!(at.d2z > 0.);
}

#[test]
fn newton_selects_the_branch_and_preserves_fortran_status() {
    let a = [0., -2., 1., 0.]; // 极值在段内，初始导数必须由选中的起点决定。
    for (target, exact) in [(2., 1. + 3.0_f64.sqrt()), (-0.5, 1. - 0.5_f64.sqrt())] {
        let root = solve_cubic_newton(a, 8., 4., target).unwrap();
        assert!(matches!(root, CubicRoot::InBracket(_)));
        assert!((root.offset() - exact).abs() < 1e-8);
    }
    let cubic = [-0.08, 0.66, -1.5, 1.];
    close(
        solve_cubic_newton(cubic, 0.08, 1., 0.).unwrap().offset(),
        0.5,
    );
    assert_eq!(
        solve_cubic_newton([0., 1., 0., 0.], 1., 1., 3.).unwrap(),
        CubicRoot::OutsideBracket(3.)
    );
    assert!(matches!(
        solve_cubic_newton([0.; 4], 0., 1., 1.),
        Ok(CubicRoot::IterationLimit(_))
    ));
}
