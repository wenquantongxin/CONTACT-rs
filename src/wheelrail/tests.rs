use super::{grid::Grid, interpolate, marker::*, *};
use crate::{
    profile::{Profile, ProfileKind},
    spline::Spline2,
};

fn close(actual: f64, expected: f64) {
    assert!((actual - expected).abs() < 2e-13, "{actual} != {expected}");
}

#[test]
fn markers_compose_in_column_order_and_recover_euler_angles() {
    let (roll, yaw, pitch) = (0.3, -0.4, 0.25);
    let rot = RotMat::rx(roll) * RotMat::rz(yaw) * RotMat::ry(pitch);
    close(rot.roll(), roll);
    close(rot.yaw(), yaw);
    close(rot.pitch(), pitch);
    let parent = Marker::new(Vec3::new(7., -3., 1.), rot);
    let child = Marker::new(Vec3::new(0.5, 4., -2.), RotMat::rz(0.8));
    let p = Vec3::new(-1., 5., 9.);
    let world = child.to_global(parent);
    let g = parent.point_to_global(child.point_to_global(p));
    for result in [
        world.point_to_local(g),
        world.transpose().point_to_global(g),
        world
            .to_local(parent)
            .point_to_local(parent.point_to_local(g)),
    ] {
        close(result.x, p.x);
        close(result.y, p.y);
        close(result.z, p.z);
    }
}

fn frame() -> PatchFrame {
    PatchFrame {
        x: 0.,
        y: 100.,
        z: 0.,
        delta: 0.,
        mx: 3,
        my: 2,
        xc1: -2.,
        yc1: -0.75,
        dx: 2.,
        dy: 0.75,
    }
}

#[test]
fn warped_quadrilateral_inverts_in_both_directions_and_preserves_coverage() {
    let a = Vec3::new(0., 0., -1.);
    let b = Vec3::new(4., 0., 3.);
    let c = Vec3::new(3., 4., 7.);
    let d = Vec3::new(0., 2., -3.);
    let grid = |x, y| {
        Grid::new(
            &PatchFrame {
                xc1: x,
                yc1: y,
                mx: 2,
                my: 1,
                dx: 8.,
                ..frame()
            },
            Side::Right,
        )
        .unwrap()
    };
    for nodes in [[a, b, d, c], [d, c, a, b]] {
        // 原单元的逻辑坐标 (u,v) = (1/4,1/2)。
        let z = interpolate::heights(&nodes, 2, &grid(0.875, 1.25)).unwrap();
        close(z[0].unwrap(), -0.25);
        assert_eq!(z[1], None);
        let edge = interpolate::heights(&nodes, 2, &grid(b.x, b.y)).unwrap();
        close(edge[0].unwrap(), b.z);
    }
    // 首单元退化；与它共边的第二个单元仍有解。
    let nodes = [a, a, b, d, d, c];
    let z = interpolate::heights(&nodes, 3, &grid(0., 1.)).unwrap();
    close(z[0].unwrap(), -2.);
    // 同一区域有两层正向单元时，先遇到的单元保留所有权。
    let mut layers = Vec::new();
    for y in [0., 1.] {
        for (x, z) in [(0., 1.), (2., 1.), (0., 5.), (2., 5.)] {
            layers.push(Vec3::new(x, y, z));
        }
    }
    let z = interpolate::heights(&layers, 4, &grid(1., 0.5)).unwrap();
    assert_eq!(z[0], Some(1.));
}

fn flat_profile(kind: ProfileKind) -> Profile {
    let s = vec![-20., 0., 20.];
    let y = if kind == ProfileKind::Rail {
        s.clone()
    } else {
        vec![20., 0., -20.]
    };
    let z = vec![0.; 3];
    let sections = vec![0, 2];
    let spline = Spline2::interpolate(&s, &y, &z, &sections).unwrap();
    Profile {
        kind,
        y,
        z,
        s,
        sections,
        spline,
        max_omit: 0.,
    }
}
fn track() -> TrackParams {
    TrackParams {
        gauge_height: 10.,
        track_gauge: 160.,
        cant: 0.,
        rail_dy: 0.,
        rail_dz: 0.,
        rail_roll: 0.,
    }
}
fn wheelset() -> WheelsetParams {
    WheelsetParams {
        flange_back_dist: 200.,
        flange_back_pos: 0.,
        nominal_radius: 16.,
    }
}

#[test]
fn placement_uses_canted_gauge_and_mirrors_only_the_lateral_deviations() {
    let (rail, wheel) = (
        flat_profile(ProfileKind::Rail),
        flat_profile(ProfileKind::Wheel),
    );
    let tr = TrackParams {
        cant: 0.1,
        rail_roll: 0.03,
        rail_dy: 0.75,
        rail_dz: 0.5,
        ..track()
    };
    let st = WheelsetState {
        y: 3.,
        z: 1.,
        roll: -0.12,
        yaw: 0.15,
        pitch: 0.8,
        ..Default::default()
    };
    for (side, sign) in [(Side::Left, -1.), (Side::Right, 1.)] {
        let p = place(side, &rail, &wheel, &tr, &wheelset(), &st).unwrap();
        let r = p.rail_in_track;
        close(r.origin.y, 80. + 20. * tr.cant.cos() + sign * tr.rail_dy);
        close(r.origin.z, 20. * tr.cant.sin() + tr.rail_dz);
        close(r.rotation.roll(), -tr.cant + sign * tr.rail_roll);
        assert_eq!(p.wheel_in_wheelset.origin, Vec3::new(0., 100., 16.));
        let w = p.wheelset_in_track;
        assert_eq!(w.origin, Vec3::new(0., sign * 3., -15.));
        close(w.rotation.roll(), sign * st.roll);
        close(w.rotation.yaw(), sign * st.yaw);
        close(w.rotation.pitch(), 0.);
    }
}

#[test]
fn cylinder_on_flat_rail_has_exact_sagitta_and_signed_rigid_creepages() {
    let (rail, wheel) = (
        flat_profile(ProfileKind::Rail),
        flat_profile(ProfileKind::Wheel),
    );
    let st = WheelsetState {
        z: 0.25,
        vs: 32.,
        vpitch: -2.,
        vy: 3.,
        vz: 0.125,
        vroll: 0.25,
        vyaw: 0.5,
        ..Default::default()
    };
    let pl = place(Side::Right, &rail, &wheel, &track(), &wheelset(), &st).unwrap();
    let solve = |s: &WheelsetState| {
        patch_geometry(
            &pl,
            Side::Right,
            &rail,
            &wheel,
            &wheelset(),
            s,
            &frame(),
            0.375,
        )
        .unwrap()
    };
    let g = solve(&st);
    let sag = 16. - (16_f64.powi(2) - 4.).sqrt();
    assert_eq!(g.h.len(), frame().mx * frame().my);
    for row in g.h.chunks_exact(frame().mx) {
        close(row[0], sag);
        assert_eq!(row[1], 0.);
        close(row[2], sag);
    }
    close(g.pen, 0.25);
    assert_eq!(g.dq, 0.75);
    close(g.veloc, 25.);
    assert_eq!(g.chi, 0.);
    close(g.cksi, 2.);
    close(g.ceta, 0.04);
    close(g.cphi, -0.02);
    let rev = solve(&WheelsetState {
        vs: -st.vs,
        vpitch: -st.vpitch,
        vy: -st.vy,
        vz: -st.vz,
        vroll: -st.vroll,
        vyaw: -st.vyaw,
        ..st
    });
    assert_eq!(rev.chi, std::f64::consts::PI);
    close(rev.veloc, g.veloc);
    close(rev.cksi, -g.cksi);
    close(rev.ceta, -g.ceta);
    close(rev.cphi, -g.cphi);
    let slow = solve(&WheelsetState {
        vs: 1e-6,
        vy: 10.,
        ..Default::default()
    });
    close(slow.veloc, 5e-7);
    assert_eq!([slow.cksi, slow.ceta, slow.cphi], [0.; 3]);
}

#[test]
fn published_rail_coordinates_recover_the_original_spline_parameter() {
    let mut rail = flat_profile(ProfileKind::Rail);
    rail.y[1] = -4.;
    rail.z = vec![1., 0., 3.];
    rail.spline = Spline2::interpolate(&rail.s, &rail.y, &rail.z, &rail.sections).unwrap();
    let wheel = flat_profile(ProfileKind::Wheel);
    let rail_marker = Marker::new(Vec3::new(0., 300., 1.), RotMat::rx(0.19));
    let identity = Marker::new(Vec3::default(), RotMat::IDENTITY);
    let pl = Placement {
        rail_in_track: rail_marker,
        wheelset_in_track: identity,
        wheel_in_wheelset: identity,
    };
    for sr in [-17.3, -11.7, -4e-9, 0., 4e-9, 9.6, 15.4] {
        let p = rail.spline.eval(sr, None);
        let q = rail_marker.point_to_global(Vec3::new(0., p.y, p.z));
        let f = PatchFrame {
            y: q.y,
            z: q.z,
            delta: -0.1,
            ..frame()
        };
        let l = contact_location(&pl, Side::Right, &rail, &wheel, &f).unwrap();
        close(l[7], sr);
        for i in [15, 16, 17, 18, 19, 20, 29, 39] {
            assert!(l[i - 1].is_nan());
        }
    }
}

#[test]
fn zero_vertical_force_and_a_lateral_miss_return_without_a_brent_table() {
    let rail = flat_profile(ProfileKind::Rail);
    let wheel = flat_profile(ProfileKind::Wheel);
    let p = WheelRailProblem {
        side: Side::Right,
        rail: &rail,
        wheel: &wheel,
        track: track(),
        wheelset: wheelset(),
        state: WheelsetState {
            y: 1000.,
            z: f64::NAN,
            ..WheelsetState::default()
        },
        search: SearchParams::default(),
        params: Module1Params {
            shear_modulus: 82000.,
            poisson: 0.28,
            fstat: 0.3,
            fkin: 0.3,
            maxgs: 999,
            maxin: 100,
            maxnr: 30,
            maxout: 1,
            eps: 1e-5,
            dqrel: 1.,
        },
    };
    for (fz, status) in [(0., ZStatus::ZeroForce), (1e4, ZStatus::NoContact)] {
        let out = solve_vertical_force(&p, fz).unwrap();
        assert_eq!(out.status, status);
        assert_eq!(out.z, 0.);
        assert!(out.iterates.is_empty() && out.solution.patches.is_empty());
        assert!(!out.solution.has_overlap && !out.jump_detected);
        assert_eq!(out.solution.global_forces, [0.; 24]);
    }
}

#[test]
fn position_loads_match_full_output_for_left_and_merged_right_patch() {
    use crate::module3::ContactWorkspace;
    use crate::profile::{read_simpack_file, ProfileOptions};
    let load = |file: &str| {
        let path = std::path::Path::new(env!("CARGO_MANIFEST_DIR"))
            .join("tests/data/wr_profile/profiles")
            .join(file);
        read_simpack_file(&path, &ProfileOptions::default()).unwrap()
    };
    let rail = load("MBench_UIC60_v3.prr");
    let wheel = load("MBench_S1002_v3.prw");
    // Manchester A-2.2，L01 与含 IPLAN=4 子斑的 R11。
    let mut w = ContactWorkspace::default();
    for (side, y, yaw, roll, vpitch, z) in [
        (Side::Left, 0., 0., 0., -4.3481181, 0.198092170804673),
        (
            Side::Right,
            5.,
            0.012,
            -0.0003554,
            -4.3353637,
            0.001519286262634645,
        ),
    ] {
        let p = WheelRailProblem {
            side,
            rail: &rail,
            wheel: &wheel,
            track: TrackParams {
                gauge_height: 14.,
                track_gauge: 1435.,
                ..track()
            },
            wheelset: WheelsetParams {
                flange_back_dist: 1360.,
                flange_back_pos: -70.,
                nominal_radius: 460.,
            },
            state: WheelsetState {
                y,
                yaw,
                roll,
                vpitch,
                z,
                vs: 2000.,
                ..Default::default()
            },
            search: SearchParams {
                dx: 0.2,
                ds: 0.2,
                a_sep: std::f64::consts::FRAC_PI_2,
                d_sep: 8.,
                d_comb: 4.,
                d_turn: None,
                g_miss: -1.,
                npot_max: 20000,
            },
            params: Module1Params {
                shear_modulus: 82_000.,
                poisson: 0.28,
                fstat: 0.3,
                fkin: 0.3,
                maxgs: 999,
                maxin: 100,
                maxnr: 30,
                maxout: 1,
                eps: 1e-5,
                dqrel: 1.,
            },
        };
        w.reset_stats();
        let full = solve_at_position_with_workspace(&p, &mut w).unwrap();
        let compact = solve_at_position_loads(&p, &mut w).unwrap();
        assert_eq!(
            full.global_forces.map(f64::to_bits),
            compact.global_forces.map(f64::to_bits)
        );
        assert_eq!(full.patches.len(), 1);
        assert_eq!(compact.patches.len(), 1);
        assert_eq!(full.patches[0].counts, compact.patches[0].counts);
        assert!(full.patches[0].normal_converged && full.patches[0].tangential_converged);
        assert!(compact.patches[0].normal_converged && compact.patches[0].tangential_converged);
        assert_eq!(
            compact.patches[0].edge_contacts,
            full.patches[0].counts.edge_contacts
        );
        assert_eq!(
            full.patches[0].contact_forces.map(f64::to_bits),
            compact.patches[0].contact_forces.map(f64::to_bits)
        );
        let merged = full.patches[0].patch.planform.is_some();
        assert_eq!(merged, side == Side::Right);
        assert_eq!(w.stats().normal_hits, usize::from(!merged));

        // 使切向求解达到上限，两个出口都必须区分法向与切向的收敛状态。
        let mut limited = p;
        limited.params.maxgs = 50;
        let mut slow = ContactWorkspace::default();
        slow.algorithm = crate::tangential::RollingAlgorithm::ConvexGs {
            omegah: 0.001,
            omegas: 0.001,
        };
        let full = solve_at_position_with_workspace(&limited, &mut slow).unwrap();
        let compact = solve_at_position_loads(&limited, &mut slow).unwrap();
        assert!(full.patches[0].normal_converged && !full.patches[0].tangential_converged);
        assert!(compact.patches[0].normal_converged && !compact.patches[0].tangential_converged);
    }
}
