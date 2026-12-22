use super::*;

fn load(points: &str, settings: &str, opts: &ProfileOptions) -> Result<Profile, ProfileError> {
    let file=format!("header.begin\ntype = 0\nheader.end\nspline.begin\ninversion=0\nunits.len.f=1000\n{settings}\npoint.begin\n{points}\npoint.end\nspline.end");
    parse_simpack(&file, ProfileKind::Rail, opts)
}
const RAIL: &str = "-6 4\n-3 1\n0 0\n3 1\n6 4";
fn close(a: f64, b: f64) {
    assert!((a - b).abs() < 1e-12, "{a} != {b}");
}

#[test]
fn file_operations_preserve_geometric_relations() {
    let opts = ProfileOptions::default();
    let rail = load(RAIL, "", &opts).unwrap();
    let shifted = load(RAIL, "shift.y=2\nshift.z=-3", &opts).unwrap();
    let scaled = load(
        RAIL,
        "",
        &ProfileOptions {
            scale: 2.,
            ..opts.clone()
        },
    )
    .unwrap();
    let clipped = load(RAIL, "bound.y.min=-3\nbound.y.max=3", &opts).unwrap();
    assert_eq!(clipped.y, &rail.y[1..=3]);
    assert_eq!(clipped.z, &rail.z[1..=3]);
    for i in 0..rail.s.len() {
        close(shifted.y[i], rail.y[i] + 2.);
        close(shifted.z[i], rail.z[i] - 3.);
        close(scaled.s[i], 2. * rail.s[i]);
        close(scaled.y[i], 2. * rail.y[i]);
        close(scaled.z[i], 2. * rail.z[i]);
        if i > 0 {
            let chord = (rail.y[i] - rail.y[i - 1]).hypot(rail.z[i] - rail.z[i - 1]);
            close(rail.s[i] - rail.s[i - 1], chord);
            close(shifted.s[i] - shifted.s[i - 1], chord);
        }
    }
    assert_eq!(rail.sample_positions(-1, 1.), rail.sample_positions(0, 0.));
    assert_eq!(rail.sample_positions(1, -1.), rail.s);
    assert_eq!(rail.values_at(rail.s[0] - 1.), (999., 999.));
    let reflected_twice = load(
        RAIL,
        "mirror.y=1",
        &ProfileOptions {
            mirror_y: 1,
            ..opts
        },
    )
    .unwrap();
    assert_eq!(rail.y, reflected_twice.y);
}

#[test]
fn simpack_records_preserve_keywords_comments_and_list_values() {
    let text=" header.begin\n type = 0\n header.end\nspline.begin\ncomment='kept ! = %'\nunits.len.f=1D3\ninversion=0\npoint.begin\n-4., 1., 99\n0\n4.,1.\npoint.end\nspline.end\ninvalid";
    let p = parse_simpack(text, ProfileKind::Rail, &Default::default()).unwrap();
    assert_eq!(p.y, [-4., 0., 4.]);
    assert_eq!(p.z, [1., 1., 1.]);
    let after_limit = format!("{}spline.end", " ".repeat(256));
    let truncated = text.replace("spline.end\ninvalid", &after_limit);
    assert_eq!(
        parse_simpack(&truncated, ProfileKind::Rail, &Default::default())
            .unwrap_err()
            .code(),
        100
    );
    let tab = text.replacen(" header.begin", "\theader.begin", 1);
    assert_eq!(
        parse_simpack(&tab, ProfileKind::Rail, &Default::default())
            .unwrap_err()
            .code(),
        102
    );
}

#[test]
fn spline_end_skips_comment_lines_and_keeps_the_marked_data_point() {
    for (comment, trailing) in [("!", "%"), ("%", "!")] {
        let points =
            format!("-6 4\n   {comment} spline.end\n   \n0 0\n6 4 {trailing} spline.end\n12 0");
        let p = load(&points, "", &ProfileOptions::default()).unwrap();
        assert_eq!(p.y, [-6., 0., 6.]);
        assert_eq!(p.z, [4., 0., 4.]);
    }
}

#[test]
fn malformed_and_unsupported_inputs_return_errors() {
    let o = ProfileOptions::default();
    for (text, kind, code) in [
        ("spline.begin\nheader.begin", ProfileKind::Rail, 101),
        ("header.begin\nversion=1 2", ProfileKind::Rail, 111),
        ("header.begin\ntype=0", ProfileKind::Wheel, 113),
        (
            "spline.begin\napprox.smooth='a string'",
            ProfileKind::Rail,
            131,
        ),
    ] {
        assert_eq!(parse_simpack(text, kind, &o).unwrap_err().code(), code);
    }
    for (nodes, code) in [("-6 1\n1 -3\n0 -2\n6 2", 222), ("-300 0\n300 0", 242)] {
        assert_eq!(load(nodes, "", &o).unwrap_err().code(), code);
    }
    let wheel="spline.begin\ninversion=0\nunits.len.f=1000\npoint.begin\n2 4\n3 3\n-6 -1\npoint.end\nspline.end";
    assert_eq!(
        parse_simpack(wheel, ProfileKind::Wheel, &o)
            .unwrap_err()
            .code(),
        221
    );
    for opts in [
        ProfileOptions {
            smooth: 1e-12,
            ..o.clone()
        },
        ProfileOptions {
            smoothing_method: 1,
            ..o
        },
    ] {
        assert!(matches!(
            load(RAIL, "", &opts),
            Err(ProfileError::NotSupported)
        ));
    }
}

#[test]
fn canted_straight_rail_has_an_analytic_gauge_point() {
    let p = load(
        "-8 0\n-6 0\n-4 0\n-2 0\n0 0\n2 0\n4 0\n6 0\n8 0",
        "",
        &Default::default(),
    )
    .unwrap();
    let cant = std::f64::consts::FRAC_PI_6;
    let g = gauge_point(&p, 3., cant).unwrap();
    let z_min = -8. * cant.sin();
    let y = (8. - 3. / cant.sin()) * cant.cos();
    close(g.z_min, z_min);
    close(g.y_gauge0, y);
    close(g.y_gauge1, y);
    close(g.z_gauge1, z_min + 3.);
    assert!(gauge_point(&p, 0.0, cant).is_err());
}

#[test]
fn gauge_measuring_height_and_innermost_point_can_be_distinct() {
    let opts = ProfileOptions {
        kink_high: 0.0,
        kink_width: 0.0,
        ..Default::default()
    };
    let p = load("-4 20\n-3 12\n-6 8\n0 4\n2 0\n8 2", "", &opts).unwrap();
    assert_eq!(p.sections, [0, 1, 2, 3, 4, 5]);
    let g = gauge_point(&p, 14.0, 0.0).unwrap();
    close(g.z_min, 0.0);
    close(g.y_gauge0, -3.25);
    close(g.y_gauge1, -6.0);
    close(g.z_gauge1, 8.0);
}

#[test]
fn short_large_turn_uses_the_available_heading_window() {
    let opts = ProfileOptions {
        kink_high: PI,
        ..Default::default()
    };
    let p = load("-6 0\n-3 0\n-2 4\n3 4\n6 4", "", &opts).unwrap();
    let chords: f64 =
        p.y.windows(2)
            .zip(p.z.windows(2))
            .map(|(y, z)| (y[1] - y[0]).hypot(z[1] - z[0]))
            .sum();
    assert!(p.s.windows(2).all(|w| w[0] < w[1]));
    assert!(p.s[p.s.len() - 1] - p.s[0] < chords);
}

#[test]
fn points_in_metres_give_the_profile_of_the_equivalent_file() {
    // 钢轨点列从外向内给出，与文件路径一样自动倒序。
    let points = [
        (0.006, 0.004),
        (0.003, 0.001),
        (0., 0.),
        (-0.003, 0.001),
        (-0.006, 0.004),
    ];
    let records: Vec<_> = points.iter().map(|(y, z)| format!("{y} {z}")).collect();
    let file = format!(
        "header.begin\ntype = 0\nheader.end\nspline.begin\nunits.len.f=1\npoint.dist.min=1e-6\n\
         point.begin\n{}\npoint.end\nspline.end",
        records.join("\n")
    );
    let opts = ProfileOptions::default();
    let read = parse_simpack(&file, ProfileKind::Rail, &opts).unwrap();
    let direct = from_points(points.to_vec(), ProfileKind::Rail, &opts).unwrap();
    assert_eq!(direct.y, [-6., -3., 0., 3., 6.]);
    assert_eq!(
        (&direct.y, &direct.z, &direct.s, &direct.sections),
        (&read.y, &read.z, &read.s, &read.sections)
    );
}
