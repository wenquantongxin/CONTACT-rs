//! 验收：按轮轨型面标记求解的入口 `solve_at_markers`。
//!
//! 参照是给定位姿的入口 `solve_at_position`，它已对 Fortran 库验收。同一放置和运动换成标记后，两个入口
//! 应给出相同的接触斑、蠕滑率和载荷，差别只来自换算的舍入。状态取自
//! `tests/data/wr_solve/{mbench,sweep,sep}/n0/states.csv`，其中 sep 的状态有两个斑。每个状态连同它在另一侧
//! 的镜像各算一次，并补上横向、垂向、侧滚和摇头速度。其余各项检查入口自身的约定：钢轨切向不沿轨道
//! x 轴、左右镜像、换工作区、不接触、静止和未收敛。
//!
//! 运行 `cargo test --release --test wr_markers_acceptance -- --nocapture` 查看统计结果。

use contact_rs::module3::ContactWorkspace;
use contact_rs::profile::{read_simpack_file, Profile, ProfileOptions};
use contact_rs::wheelrail::marker::{Marker, RotMat, Vec3};
use contact_rs::wheelrail::{
    place, solve_at_markers, solve_at_position, MarkerModel, MarkerPatch, MarkerSettings,
    Module1Params, SearchParams, Side, TrackParams, WheelMarkers, WheelRailError, WheelRailProblem,
    WheelsetParams, WheelsetState,
};
use std::path::PathBuf;

const YOUNGS_MODULUS: f64 = 210e9;
const POISSON: f64 = 0.28;
const FRICTION: f64 = 0.3;
const EPS: f64 = 1e-5;
const STEP: f64 = 0.2;
/// 两个入口之间许可的相对差，远小于求解容差。
const TOL: f64 = 1e-9;

fn repo(parts: &[&str]) -> PathBuf {
    let mut p = PathBuf::from(env!("CARGO_MANIFEST_DIR"));
    p.extend(parts);
    p
}

fn profiles() -> (Profile, Profile) {
    let dir = repo(&["tests", "data", "wr_profile", "profiles"]);
    let o = ProfileOptions::default();
    (
        read_simpack_file(&dir.join("MBench_UIC60_v3.prr"), &o).expect("钢轨型面"),
        read_simpack_file(&dir.join("MBench_S1002_v3.prw"), &o).expect("车轮型面"),
    )
}

fn wheelset() -> WheelsetParams {
    WheelsetParams {
        flange_back_dist: 1360.,
        flange_back_pos: -70.,
        nominal_radius: 460.,
    }
}

fn settings() -> MarkerSettings {
    MarkerSettings {
        nominal_radius: 0.46,
        youngs_modulus: YOUNGS_MODULUS,
        poisson: POISSON,
        friction: FRICTION,
        dx: 0.001 * STEP,
        ds: 0.001 * STEP,
        eps: EPS,
        maxgs: 999,
        maxin: 100,
        npot_max: 20000,
    }
}

fn model() -> MarkerModel {
    let (rail, wheel) = profiles();
    MarkerModel::new(&settings(), rail, wheel).unwrap()
}

/// 与 [`settings`] 相同的问题，交给给定位姿的入口。
fn problem<'a>(
    rail: &'a Profile,
    wheel: &'a Profile,
    side: Side,
    state: WheelsetState,
) -> WheelRailProblem<'a> {
    WheelRailProblem {
        side,
        rail,
        wheel,
        track: TrackParams {
            gauge_height: 14.,
            track_gauge: 1435.,
            cant: 0.,
            rail_dy: 0.,
            rail_dz: 0.,
            rail_roll: 0.,
        },
        wheelset: wheelset(),
        state,
        search: SearchParams {
            dx: STEP,
            ds: STEP,
            ..Default::default()
        },
        params: Module1Params {
            shear_modulus: YOUNGS_MODULUS / 1e6 / (2. * (1. + POISSON)),
            poisson: POISSON,
            fstat: FRICTION,
            fkin: FRICTION,
            maxgs: 999,
            maxin: 100,
            maxnr: 30,
            maxout: 1,
            eps: EPS,
            dqrel: 1.,
        },
    }
}

/// 仓库里各组给定位姿的状态，连同各自在另一侧的镜像。每个状态都补上其余四个速度。
fn states() -> Vec<(String, Side, WheelsetState)> {
    let mut out = Vec::new();
    for set in ["mbench", "sweep", "sep"] {
        let path = repo(&["tests", "data", "wr_solve", set, "n0", "states.csv"]);
        let text = std::fs::read_to_string(&path).unwrap();
        let mut lines = text.lines().filter(|l| !l.starts_with('#'));
        let header: Vec<_> = lines.next().unwrap().split(',').collect();
        for line in lines {
            let row: Vec<_> = line.split(',').collect();
            let text = |name: &str| row[header.iter().position(|c| *c == name).unwrap()];
            let value = |name: &str| text(name).parse::<f64>().unwrap();
            let state = WheelsetState {
                y: value("y_ws"),
                z: value("z_ws"),
                roll: value("roll_ws"),
                yaw: value("yaw_ws"),
                vs: value("vs"),
                vpitch: value("vpitch"),
                vy: 12.,
                vz: -5.,
                vroll: 0.003,
                vyaw: -0.004,
                ..Default::default()
            };
            let name = format!("{set}/{}", text("state"));
            let (side, other) = if text("side") == "L" {
                (Side::Left, Side::Right)
            } else {
                (Side::Right, Side::Left)
            };
            out.push((
                format!("{name} 的镜像"),
                other,
                WheelsetState {
                    y: -state.y,
                    roll: -state.roll,
                    yaw: -state.yaw,
                    vy: -state.vy,
                    vroll: -state.vroll,
                    vyaw: -state.vyaw,
                    ..state
                },
            ));
            out.push((name, side, state));
        }
    }
    out
}

fn polar(v: Vec3, s: f64) -> Vec3 {
    Vec3::new(v.x, s * v.y, v.z)
}
fn axial(v: Vec3, s: f64) -> Vec3 {
    Vec3::new(s * v.x, v.y, s * v.z)
}
/// 标记对 xz 平面的镜像，s = 1 时不变。
fn mirror(m: Marker, s: f64) -> Marker {
    let [x, y, z] = m.rotation.columns;
    Marker::new(
        polar(m.origin, s),
        RotMat {
            columns: [polar(x, s), polar(y, s) * s, polar(z, s)],
        },
    )
}

/// 把库的放置和轮对状态换成调用方轨道系里的标记与刚体运动（SI）。库在内部右侧视图里以轮对系原点的
/// 速度和轮对系各轴上的角速度描述运动（m_wr_rigslip.f90:215-302）。
fn markers(
    rail: &Profile,
    wheel: &Profile,
    side: Side,
    state: &WheelsetState,
) -> (WheelMarkers, Marker) {
    let s = if side == Side::Left { -1. } else { 1. };
    let ws = wheelset();
    let placement = place(
        side,
        rail,
        wheel,
        &problem(rail, wheel, side, *state).track,
        &ws,
        state,
    )
    .unwrap();
    let body = placement.wheelset_in_track;
    let arm = body.rotation * Vec3::new(0., placement.wheel_in_wheelset.origin.y, 0.);
    let omega = body.rotation * Vec3::new(s * state.vroll, state.vpitch, s * state.vyaw);
    let velocity = Vec3::new(state.vs, s * state.vy, state.vz) + omega.cross(arm);
    let scale = |m: Marker| Marker::new(m.origin * 0.001, m.rotation);
    let rail_marker = scale(mirror(placement.rail_in_track, s));
    (
        WheelMarkers {
            side,
            rail: rail_marker,
            wheel: scale(mirror(Marker::new(body.origin + arm, body.rotation), s)),
            velocity: polar(velocity, s) * 0.001,
            angular_velocity: axial(omega, s),
        },
        rail_marker,
    )
}

/// 各斑全部数值的位模式，区分正负零。
fn bits(patches: &[MarkerPatch]) -> Vec<u64> {
    patches
        .iter()
        .flat_map(|p| {
            let [x, y, z] = p.frame.rotation.columns;
            [p.frame.origin, p.force, p.moment, x, y, z]
                .into_iter()
                .flat_map(|v| [v.x, v.y, v.z])
                .chain(p.creepage)
                .chain([p.speed])
                .chain(p.step)
        })
        .map(f64::to_bits)
        .collect()
}

fn norm(v: Vec3) -> f64 {
    v.dot(v).sqrt()
}

fn assert_close(what: &str, name: &str, got: f64, want: f64, scale: f64) {
    assert!(
        (got - want).abs() <= TOL * scale,
        "{name}: {what} {got} != {want}"
    );
}

fn assert_vec(what: &str, name: &str, got: Vec3, want: Vec3, scale: f64) {
    assert!(
        norm(got - want) <= TOL * scale,
        "{name}: {what} {got:?} != {want:?}"
    );
}

#[test]
fn markers_reproduce_the_patches_and_loads_of_the_position_entry() {
    let (rail, wheel) = profiles();
    let model = model();
    let mut work = ContactWorkspace::default();
    let (mut patches, mut multiple) = (0, 0);
    for (name, side, state) in states() {
        let reference = solve_at_position(&problem(&rail, &wheel, side, state)).unwrap();
        let (input, rail_marker) = markers(&rail, &wheel, side, &state);
        let got = solve_at_markers(&model, &input, &mut work).unwrap();
        assert_eq!(got.len(), reference.patches.len(), "{name}: 斑数");
        patches += got.len();
        multiple += usize::from(got.len() > 1);
        let mut force = Vec3::default();
        let mut moment = Vec3::default();
        for (p, r) in got.iter().zip(&reference.patches) {
            let g = &r.geometry;
            // 库的蠕滑率是钢轨相对车轮的，输出符号按侧别镜像；这里是车轮相对钢轨、在接触系里的。
            for (i, want) in [-g.cksi, -g.ceta, -1000. * g.cphi].into_iter().enumerate() {
                assert_close("蠕滑率", &name, p.creepage[i], want, 1e-3);
            }
            assert_close("参考速度", &name, p.speed, 0.001 * g.veloc, 1.);
            assert_eq!(p.step, [0.001 * r.patch.frame.dx, 0.001 * r.patch.frame.dy]);
            let at = Vec3::new(r.location[0], r.location[1], r.location[2]) * 0.001;
            assert_vec("参考点", &name, p.frame.origin, at, 1.);
            // 钢轨把车轮沿接触系 z 的反向顶开。
            let normal = -p.force.dot(p.frame.rotation.columns[2]);
            assert_close(
                "法向力",
                &name,
                normal,
                r.contact_forces[0],
                r.contact_forces[0],
            );
            force = force + p.force;
            moment = moment + p.moment + (p.frame.origin - rail_marker.origin).cross(p.force);
        }
        // cntc_getGlobalForces：车轮对钢轨的力，以及它对钢轨型面原点的力矩（N·mm）。
        let total = &reference.global_forces;
        let want_force = -Vec3::new(total[0], total[1], total[2]);
        let want_moment = -Vec3::new(total[3], total[4], total[5]) * 0.001;
        assert_vec("合力", &name, force, want_force, norm(want_force));
        assert_vec(
            "合力矩",
            &name,
            moment,
            want_moment,
            norm(want_moment) + norm(want_force),
        );
    }
    println!(
        "状态 {} 个，接触斑 {patches} 个，多斑状态 {multiple} 个",
        states().len()
    );
    assert_eq!(multiple, 2, "两斑状态应在左右两侧各出现一次");
}

#[test]
fn a_rail_tangent_off_the_track_axis_turns_the_answer_with_it() {
    let (rail, wheel) = profiles();
    let model = model();
    let mut work = ContactWorkspace::default();
    // 整体先绕 y 再绕 z 转动并平移。钢轨切向随之离开轨道 x 轴，局部轨道系恰好是转动后的原轨道系。
    // 平移远大于型面尺寸：结果不得依赖调用方轨道系的原点。
    let turn = RotMat::rz(0.03) * RotMat::ry(-0.02);
    let shift = Vec3::new(0.5, -0.2, 1.);
    let moved = |m: Marker| Marker::new(turn * m.origin + shift, turn * m.rotation);
    for (name, side, state) in states() {
        let (input, _) = markers(&rail, &wheel, side, &state);
        let turned = WheelMarkers {
            side,
            rail: moved(input.rail),
            wheel: moved(input.wheel),
            velocity: turn * input.velocity,
            angular_velocity: turn * input.angular_velocity,
        };
        let straight = solve_at_markers(&model, &input, &mut work).unwrap();
        let got = solve_at_markers(&model, &turned, &mut work).unwrap();
        assert_eq!(got.len(), straight.len(), "{name}: 斑数");
        for (p, r) in got.iter().zip(&straight) {
            let want = moved(r.frame);
            assert_vec("参考点", &name, p.frame.origin, want.origin, 1.);
            for (a, b) in p.frame.rotation.columns.iter().zip(want.rotation.columns) {
                assert_vec("接触系", &name, *a, b, 1.);
            }
            assert_vec("力", &name, p.force, turn * r.force, norm(r.force));
            assert_vec(
                "力矩",
                &name,
                p.moment,
                turn * r.moment,
                norm(r.moment) + 1e-3 * norm(r.force),
            );
            for i in 0..3 {
                assert_close("蠕滑率", &name, p.creepage[i], r.creepage[i], 1e-3);
            }
            assert_close("参考速度", &name, p.speed, r.speed, 1.);
            assert_eq!(p.step, r.step);
        }
    }
}

#[test]
fn a_mirrored_wheel_gets_the_mirrored_answer_and_any_workspace_the_same_bits() {
    let (rail, wheel) = profiles();
    let model = model();
    let mut work = ContactWorkspace::default();
    for (name, side, state) in states() {
        let (input, _) = markers(&rail, &wheel, side, &state);
        let other = WheelMarkers {
            side: if side == Side::Left {
                Side::Right
            } else {
                Side::Left
            },
            rail: mirror(input.rail, -1.),
            wheel: mirror(input.wheel, -1.),
            velocity: polar(input.velocity, -1.),
            angular_velocity: axial(input.angular_velocity, -1.),
        };
        let got = solve_at_markers(&model, &input, &mut work).unwrap();
        let fresh = solve_at_markers(&model, &input, &mut ContactWorkspace::new(1, 0)).unwrap();
        assert_eq!(bits(&got), bits(&fresh), "{name}: 换工作区");
        let mirrored = solve_at_markers(&model, &other, &mut work).unwrap();
        let want: Vec<_> = got
            .iter()
            .map(|p| MarkerPatch {
                frame: mirror(p.frame, -1.),
                force: polar(p.force, -1.),
                moment: axial(p.moment, -1.),
                // 镜像后接触系的 y 轴反向，自旋是轴矢量在法向上的分量。
                creepage: [p.creepage[0], -p.creepage[1], -p.creepage[2]],
                ..*p
            })
            .collect();
        assert_eq!(mirrored, want, "{name}: 镜像");
    }
}

#[test]
fn no_contact_gives_no_patches_and_standing_wheels_no_creepage() {
    let (rail, wheel) = profiles();
    let model = model();
    let mut work = ContactWorkspace::default();
    let (_, side, state) = states().swap_remove(0);
    let lifted = WheelsetState {
        z: state.z - 5.,
        ..state
    };
    let (input, _) = markers(&rail, &wheel, side, &lifted);
    assert!(solve_at_markers(&model, &input, &mut work)
        .unwrap()
        .is_empty());

    let (input, _) = markers(&rail, &wheel, side, &state);
    let standing = WheelMarkers {
        velocity: Vec3::default(),
        angular_velocity: Vec3::default(),
        ..input
    };
    let got = solve_at_markers(&model, &standing, &mut work).unwrap();
    assert_eq!(got.len(), 1);
    assert_eq!((got[0].creepage, got[0].speed), ([0.; 3], 0.));
    // 没有蠕滑就没有切向力。
    let [x, y, z] = got[0].frame.rotation.columns;
    let load = -got[0].force.dot(z);
    assert!(load > 0. && got[0].force.dot(x).abs().max(got[0].force.dot(y).abs()) < 1e-9 * load);
}

#[test]
fn an_iteration_that_runs_out_is_reported_by_this_entry_alone() {
    // NormCG 在这个状态要 13 次迭代，8 次时停在容差之外。
    const MAXGS: usize = 8;
    let (rail, wheel) = profiles();
    let model = MarkerModel::new(
        &MarkerSettings {
            maxgs: MAXGS,
            ..settings()
        },
        rail.clone(),
        wheel.clone(),
    )
    .unwrap();
    let (_, side, state) = states().swap_remove(0);
    let (input, _) = markers(&rail, &wheel, side, &state);
    assert!(matches!(
        solve_at_markers(&model, &input, &mut ContactWorkspace::default()),
        Err(WheelRailError::NotConverged)
    ));
    let mut starved = problem(&rail, &wheel, side, state);
    starved.params.maxgs = MAXGS;
    assert!(solve_at_position(&starved).is_ok());
}
