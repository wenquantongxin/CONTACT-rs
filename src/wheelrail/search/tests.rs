use super::{
    combine, contact_search, frame,
    locus::Row,
    planform_labels, planform_mask,
    regions::{self, Bounds, Region},
    GeometryError, Marker, PatchFrame, Placement, Planform, RotMat, SearchParams, Side, Vec3,
    WheelsetParams, WheelsetState,
};
use crate::{
    profile::{Profile, ProfileKind},
    spline::Spline2,
};

fn region(y: f64, gap: f64, angle: f64) -> Region {
    let pt = Vec3::new(0., y, 0.);
    Region {
        bounds: Bounds { lo: pt, hi: pt },
        minimum: pt,
        gap,
        center: Vec3::new(0., y, y),
        angle,
        weight: 1.,
        subs: Vec::new(),
    }
}

#[test]
fn two_merge_passes_keep_boundary_cases_and_the_deepest_minimum() {
    let p = SearchParams {
        d_comb: 2.,
        d_sep: 4.,
        a_sep: 1.,
        ..SearchParams::default()
    };
    let r = combine::combine(
        vec![
            region(2., -3., 1.),
            region(6., -2., 1.),
            region(8., -1., 0.),
        ],
        &p,
    );
    assert_eq!(r.len(), 1);
    let r = &r[0];
    assert_eq!((r.subs.len(), r.subs[0].lo.y, r.subs[0].hi.y), (2, 6., 8.));
    assert_eq!(r.subs[1].lo.y, 2.);
    assert_eq!(
        (r.minimum.y, r.gap, r.weight, r.center.z),
        (2., -3., 3., 8.)
    );
    let m = Marker::new(Vec3::default(), RotMat::IDENTITY);
    let shape = frame::planform(r, &p, m, 0.).unwrap();
    assert_eq!(shape.facsep, [[1., 0.], [0., 1.]]);
    assert_eq!(shape.xylim[0], [-0.8, 0.8, 5.2, 8.8]);

    let r = combine::combine(vec![region(0., -1., 0.), region(3., -1., 0.)], &p);
    let shape = frame::planform(&r[0], &p, m, 0.).unwrap();
    assert_eq!(shape.facsep[0][1], 0.5_f64.powf(0.8));
    assert_eq!(shape.facsep[0][1], shape.facsep[1][0]);
}

#[test]
fn turns_on_both_sides_accumulate_from_the_original_angles() {
    let p = SearchParams {
        d_sep: 2.,
        d_comb: 1.,
        d_turn: Some(4.),
        ..SearchParams::default()
    };
    let r = combine::combine(
        vec![
            region(3., -1., 1.),
            region(0., -1., 0.),
            region(6., -1., 0.),
        ],
        &p,
    );
    let angles: Vec<_> = r.iter().map(|r| r.angle).collect();
    assert_eq!(angles, [0.25, 0.5, 0.25]);
}

#[test]
fn near_misses_extend_only_from_the_initial_box_and_remain_separate() {
    let p = SearchParams {
        d_sep: 4.,
        d_comb: 2.,
        g_miss: 1.,
        ..SearchParams::default()
    };
    let r = combine::combine(
        vec![
            region(2.5, 0.75, 0.),
            region(0., -1., 0.),
            region(2., 0.5, 0.),
        ],
        &p,
    );
    assert_eq!(r.len(), 3);
    assert_eq!(r[0].bounds.hi.y, 1.);
    assert_eq!((r[1].gap, r[2].gap), (0.5, 0.75));
    assert!(r[1].subs.is_empty());
}

#[test]
fn plateaus_near_miss_limit_and_parabolic_undershoot_follow_the_sampled_gap() {
    let rows = |gaps: &[f64]| {
        gaps.iter()
            .enumerate()
            .map(|(i, &gap)| Row {
                x: 0.,
                y: i as f64,
                z: 0.,
                gap,
                alpha: 0.,
            })
            .collect::<Vec<_>>()
    };
    let r = regions::find(
        &rows(&[3., 1., 1., 1.0000005, 3., 2., 4., 1.5, 4.]),
        1.,
        16.,
    )
    .unwrap();
    assert_eq!(r.len(), 2);
    assert_eq!((r[0].minimum.y, r[1].minimum.y), (1., 7.));
    let r = regions::find(&rows(&[0.01, 0.001, 0.8]), 1., 16.).unwrap();
    assert_eq!(r[0].gap, 1e-10);
    assert!(matches!(
        regions::find(&rows(&[-1., 0., 1.]), 1., 16.),
        Err(GeometryError::ProfileEndpoint)
    ));
}

#[test]
fn masked_rectangles_round_half_away_from_zero_clip_and_reverse_left_rows() {
    let mut f = PatchFrame {
        x: 0.,
        y: 0.,
        z: 0.,
        delta: 0.,
        mx: 4,
        my: 3,
        xc1: -1.,
        yc1: 2.,
        dx: 1.,
        dy: 1.,
    };
    let shape = Planform {
        xylim: vec![
            [-0.5, 0.5, 2., 2.],
            [-9., -1.5, 3., 3.],
            [1.5, 9., 3., 3.],
            [10., 12., 2., 4.],
            [1., 1., 2., 2.], // 后一个子斑覆盖第一行的第三个单元
        ],
        facsep: vec![],
    };
    let right = planform_mask(&f, &shape, Side::Right);
    assert_eq!(
        right,
        [false, true, true, false, false, false, false, true, false, false, false, false]
    );
    let labels = planform_labels(&f, &shape, Side::Right);
    assert_eq!(labels, [0, 1, 5, 0, 0, 0, 0, 3, 0, 0, 0, 0]);
    f.yc1 = -4.;
    let left_labels = planform_labels(&f, &shape, Side::Left);
    assert!(labels
        .chunks_exact(f.mx)
        .eq(left_labels.rchunks_exact(f.mx)));
    let left = planform_mask(&f, &shape, Side::Left);
    assert!(right.chunks_exact(f.mx).eq(left.rchunks_exact(f.mx)));
}

#[test]
fn grid_coarsens_each_axis_independently_and_handles_an_exact_pole() {
    let s = [-50., 50.];
    let spline = Spline2::interpolate(&s, &s, &[0., 0.], &[0, 1]).unwrap();
    let mut r = region(0., -1., std::f64::consts::FRAC_PI_2);
    r.bounds = Bounds {
        lo: Vec3::new(-32., -2., 0.),
        hi: Vec3::new(32., 2., 0.),
    };
    let (m, sr, delta) = frame::reference(&r, &spline).unwrap();
    assert_eq!(delta, std::f64::consts::FRAC_PI_2 + 0.001);
    let p = SearchParams {
        dx: 1.,
        ds: 1.,
        npot_max: 100,
        ..SearchParams::default()
    };
    let grid = frame::dimensions(&r, m, sr, &spline, &p, Side::Right, true)
        .unwrap()
        .frame;
    assert_eq!((grid.mx, grid.my, grid.dx, grid.dy), (11, 7, 8., 1.));
    r.bounds = Bounds {
        lo: Vec3::new(-3., -3., 0.),
        hi: Vec3::new(4., 4., 0.),
    };
    assert!(matches!(
        frame::dimensions(&r, m, sr, &spline, &p, Side::Right, true),
        Err(GeometryError::InvalidGrid)
    ));
}

#[test]
fn raising_the_wheel_changes_a_real_patch_into_a_near_miss() {
    let profile = |kind, y: [f64; 3], z: [f64; 3]| {
        let s = [-2., 0., 2.];
        Profile {
            kind,
            spline: Spline2::interpolate(&s, &y, &z, &[0, 2]).unwrap(),
            s: s.to_vec(),
            y: y.to_vec(),
            z: z.to_vec(),
            sections: vec![0, 2],
            max_omit: 0.,
        }
    };
    let rail = profile(ProfileKind::Rail, [-2., 0., 2.], [1., 0., 1.]);
    let wheel = profile(ProfileKind::Wheel, [3., 0., -3.], [0.; 3]);
    let identity = Marker::new(Vec3::default(), RotMat::IDENTITY);
    let ws = WheelsetParams {
        nominal_radius: 16.,
        flange_back_dist: 0.,
        flange_back_pos: 0.,
    };
    let run = |y, z| {
        let pl = Placement {
            rail_in_track: identity,
            wheel_in_wheelset: identity,
            wheelset_in_track: Marker::new(Vec3::new(0., y, z), RotMat::IDENTITY),
        };
        contact_search(
            &pl,
            Side::Right,
            &rail,
            &wheel,
            &ws,
            &WheelsetState::default(),
            &SearchParams {
                ds: 5. / 3.,
                ..SearchParams::default()
            },
        )
        .unwrap()
    };
    let r = run(0., 0.25);
    assert!(r.has_overlap && r.patches.len() == 1 && r.near_misses.is_empty());
    assert_eq!(r.gap_min, -0.25);
    let r = run(0., -0.25);
    assert!(r.has_overlap && r.patches.is_empty() && r.near_misses.len() == 1);
    let miss = &r.near_misses[0];
    assert_eq!(
        (r.gap_min, miss.gap_min, miss.frame.y, miss.frame.z),
        (0.25, 0.25, 0., 0.)
    );
    assert!(miss.a1 > 0. && miss.b1 > 0.);
    let r = run(15., -0.25);
    assert!(!r.has_overlap && r.patches.is_empty() && r.near_misses.is_empty());
    assert_eq!(r.gap_min, 1e10);
    let r = run(0., 2.);
    assert!(!r.has_overlap && (r.gap_min + 0.95).abs() < 1e-14);
}
