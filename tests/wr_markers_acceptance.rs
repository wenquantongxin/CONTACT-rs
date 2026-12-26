//! 验收：按轮轨型面标记求解的入口 `solve_at_markers`。
//!
//! 参照是给定位姿的入口 `solve_at_position`，它已对 Fortran 库验收。同一放置和运动换成标记后，两个入口
//! 应给出相同的接触斑、蠕滑率和载荷，差别只来自换算的舍入。状态取自
//! `tests/data/wr_solve/{mbench,sweep,sep}/n0/states.csv`，其中 sep 的状态有两个斑。每个状态连同它在另一侧
//! 的镜像各算一次，并补上横向、垂向、侧滚和摇头速度。其余各项检查入口自身的约定：钢轨切向不沿轨道
//! x 轴、左右镜像、换工作区、不接触、静止和未收敛。带观测的入口 `observe_at_markers` 另查三件事：
//! 各斑的作用与不带观测时逐位相同；场与给定位姿入口的场一致；场在接触系里积分得回该斑的力和力矩。
//! 成批的两个入口 `solve_wheels_in_batches`、`observe_wheels_in_batches` 与逐轮求解逐位相同。
//! 整斑下降摩擦律没有 Fortran 库的对照：每个斑按公开的参考速度和蠕滑率另算出摩擦系数，与取该系数的
//! 常数摩擦模型对照，各斑的作用逐位相同。
//!
//! 运行 `cargo test --release --test wr_markers_acceptance -- --nocapture` 查看统计结果。

mod support;

use contact_rs::module3::{
    BatchDevice, ContactWorkspace, DeviceWork, HostDevice, NormalRequest, SharedNormalCache,
    TangentialOutcome, TangentialRequest,
};
use contact_rs::normal::{NormalError, NormalSolution};
use contact_rs::profile::{read_simpack_file, Profile, ProfileOptions};
use contact_rs::tangential::{ElementState, TangentialError};
use contact_rs::wheelrail::marker::{Marker, RotMat, Vec3};
use contact_rs::wheelrail::{
    observe_at_markers, observe_wheels_in_batches, place, read_record, seen_before,
    solve_at_markers, solve_at_position, solve_wheels_in_batches, CallWork, MarkerField,
    MarkerModel, MarkerObservation, MarkerPatch, MarkerSettings, Module1Params, RecordError,
    RecordHeader, RecordedCall, Route, SearchParams, Seen, Side, SolveRecorder, TrackParams,
    WheelMarkers, WheelRailError, WheelRailProblem, WheelsetParams, WheelsetState,
};
use std::path::PathBuf;
use support::worst;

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
fn observations_keep_the_patches_and_their_fields_integrate_to_the_loads() {
    let (rail, wheel) = profiles();
    let model = model();
    let mut work = ContactWorkspace::default();
    let (mut elements, mut regions) = (0, Vec::new());
    for (name, side, state) in states() {
        let reference = solve_at_position(&problem(&rail, &wheel, side, state)).unwrap();
        let (input, _) = markers(&rail, &wheel, side, &state);
        let plain = solve_at_markers(&model, &input, &mut work).unwrap();
        let light = observe_at_markers(&model, &input, &mut work, false).unwrap();
        let full = observe_at_markers(&model, &input, &mut work, true).unwrap();
        let patches = |found: &[MarkerObservation]| -> Vec<MarkerPatch> {
            found.iter().map(|o| o.patch).collect()
        };
        assert_eq!(bits(&patches(&light)), bits(&plain), "{name}: 各斑的作用");
        assert_eq!(bits(&patches(&full)), bits(&plain), "{name}: 各斑的作用");
        for ((o, without), r) in full.iter().zip(&light).zip(&reference.patches) {
            let field = o.field.as_ref().unwrap();
            assert!(without.field.is_none());
            assert_eq!(
                (
                    o.peak_pressure,
                    o.pressure_regions,
                    o.contact_elements,
                    o.slip_elements
                ),
                (
                    without.peak_pressure,
                    without.pressure_regions,
                    without.contact_elements,
                    without.slip_elements
                ),
                "{name}: 观测量与是否取场无关"
            );

            // 给定位姿的入口按库的输出约定给场：同一网格，车轮对钢轨的面力。
            let grid = r.patch.frame;
            assert_eq!((field.mx, field.my), (grid.mx, grid.my), "{name}: 网格");
            assert_close("首列", &name, field.first[0], 0.001 * grid.xc1, 1e-3);
            assert_close("首行", &name, field.first[1], 0.001 * grid.yc1, 1e-3);
            let peak = 1e6 * r.pmax;
            assert_close("压力峰值", &name, o.peak_pressure, peak, peak);
            for k in 0..field.pressure.len() {
                assert_close("压力", &name, field.pressure[k], 1e6 * r.pn[k], peak);
                assert_close("纵向面力", &name, field.traction_x[k], -1e6 * r.px[k], peak);
                assert_close("横向面力", &name, field.traction_y[k], -1e6 * r.py[k], peak);
            }
            let states: Vec<u8> = field
                .state
                .iter()
                .map(|s| match s {
                    ElementState::Exterior => 0,
                    ElementState::Adhesion => 1,
                    ElementState::Slip => 2,
                })
                .collect();
            assert_eq!(states, r.eldiv, "{name}: 单元状态");
            let count = |wanted: fn(u8) -> bool| states.iter().filter(|s| wanted(**s)).count();
            assert_eq!(o.contact_elements, count(|s| s != 0), "{name}: 接触单元数");
            assert_eq!(o.slip_elements, count(|s| s == 2), "{name}: 滑动单元数");
            assert_eq!(
                (o.contact_elements, o.slip_elements),
                (r.counts.contact, r.counts.slip),
                "{name}: 单元数"
            );
            assert_eq!(
                o.peak_pressure,
                field.pressure.iter().copied().fold(0.0, worst),
                "{name}: 峰值即场的最大值"
            );

            assert_field_integrates_to_the_loads(&name, &o.patch, field, FRICTION);
            elements += field.pressure.len();
            regions.push(o.pressure_regions);
        }
    }
    println!("场的单元共 {elements} 个，各斑的承压区数 {regions:?}");
    // 这些状态里既有一整块的斑，也有压力分成两块的斑。
    assert!(regions.contains(&1) && regions.contains(&2));

    // 网格达到单元上限就放粗。步长和场都是实际求解所用网格的。
    const LIMIT: usize = 400;
    let coarse = MarkerModel::new(
        &MarkerSettings {
            npot_max: LIMIT,
            ..settings()
        },
        rail.clone(),
        wheel.clone(),
    )
    .unwrap();
    let (name, side, state) = states().swap_remove(0);
    let (input, _) = markers(&rail, &wheel, side, &state);
    let found = observe_at_markers(&coarse, &input, &mut work, true).unwrap();
    assert!(!found.is_empty());
    for o in &found {
        let field = o.field.as_ref().unwrap();
        assert!(field.mx * field.my < LIMIT, "{name}: 放粗后的单元数");
        assert!(o.patch.step.iter().any(|step| *step >= 2e-3 * STEP));
        assert_field_integrates_to_the_loads(&name, &o.patch, field, FRICTION);
    }
}

/// 在接触系里对场独立积分：钢轨对车轮的单元力，和它对斑参考点的力矩，应是该斑的力和力矩。
fn assert_field_integrates_to_the_loads(
    name: &str,
    p: &MarkerPatch,
    field: &MarkerField,
    friction: f64,
) {
    let area = p.step[0] * p.step[1];
    let (mut force, mut moment) = (Vec3::default(), Vec3::default());
    for (k, pressure) in field.pressure.iter().enumerate() {
        let at = Vec3::new(
            field.first[0] + (k % field.mx) as f64 * p.step[0],
            field.first[1] + (k / field.mx) as f64 * p.step[1],
            0.,
        );
        let element = Vec3::new(field.traction_x[k], field.traction_y[k], -pressure) * area;
        force = force + element;
        moment = moment + at.cross(element);
    }
    // 库把容差以内的自旋力矩取零（m_soutpt.f90，库内单位 N·mm）。
    if moment.z.abs() < 0.5e-3 * EPS * friction * -force.z {
        moment.z = 0.;
    }
    let load = norm(p.force);
    assert_vec("场积分的力", name, p.frame.rotation * force, p.force, load);
    assert_vec(
        "场积分的力矩",
        name,
        p.frame.rotation * moment,
        p.moment,
        norm(p.moment) + 1e-3 * load,
    );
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

/// 在主机上求解的批设备，记下法向、切向各有几批、共几个问题，并可以不接每隔一个的法向问题。
struct Picky {
    host: HostDevice,
    declines: bool,
    batches: [usize; 2],
    problems: [usize; 2],
}

impl BatchDevice for Picky {
    fn normal(
        &mut self,
        requests: &[NormalRequest],
    ) -> Vec<Option<Result<NormalSolution, NormalError>>> {
        self.batches[0] += 1;
        let mut solved = self.host.normal(requests);
        for result in &mut solved {
            self.problems[0] += 1;
            if self.declines && self.problems[0].is_multiple_of(2) {
                *result = None;
            }
        }
        solved
    }

    fn tangential(
        &mut self,
        requests: &[TangentialRequest],
    ) -> Vec<Option<Result<TangentialOutcome, TangentialError>>> {
        self.batches[1] += 1;
        self.problems[1] += requests.len();
        self.host.tangential(requests)
    }
}

/// 一组车轮成批求解与逐轮求解逐位相同：其中有两个斑的、抬离钢轨的和左右两侧的车轮。设备不接
/// 一部分法向问题时，它们在主机上求解，结果不变。
///
/// 十五个车轮里，八个的斑可以交给设备，其余六个承载的车轮有耦合的子斑，留在主机上；八个里有
/// 两个各有第二个斑。所以一次调用交出法向、切向各两批：先是八个车轮的第一个斑，再是两个第二个斑。
#[test]
fn wheels_solved_in_batches_match_wheels_solved_one_by_one() {
    let (rail, wheel) = profiles();
    let model = model();
    let mut inputs: Vec<WheelMarkers> = states()
        .iter()
        .map(|(_, side, state)| markers(&rail, &wheel, *side, state).0)
        .collect();
    let mut clear = inputs[0];
    clear.wheel.origin.z -= 0.01;
    inputs.push(clear);
    let fields: Vec<bool> = (0..inputs.len()).map(|i| i % 3 == 0).collect();

    let one_by_one: Vec<_> = inputs
        .iter()
        .zip(&fields)
        .map(|(w, &with)| {
            observe_at_markers(&model, w, &mut ContactWorkspace::default(), with).unwrap()
        })
        .collect();
    let loaded = one_by_one.iter().filter(|w| !w.is_empty()).count();
    assert!(loaded < inputs.len() && one_by_one.iter().any(|w| w.len() > 1));

    for declines in [false, true] {
        let mut device = Picky {
            host: HostDevice::default(),
            declines,
            batches: [0; 2],
            problems: [0; 2],
        };
        let mut works: Vec<_> = inputs.iter().map(|_| ContactWorkspace::default()).collect();
        let observed = observe_wheels_in_batches(&model, &inputs, &fields, &mut works, &mut device);
        // 工作区可以比车轮多。
        let mut works: Vec<_> = (0..=inputs.len())
            .map(|_| ContactWorkspace::default())
            .collect();
        let solved = solve_wheels_in_batches(&model, &inputs, &mut works, &mut device);
        for (i, want) in one_by_one.iter().enumerate() {
            assert_eq!(observed[i].as_ref().unwrap(), want, "车轮 {i}");
            let patches: Vec<_> = want.iter().map(|o| o.patch).collect();
            assert_eq!(
                bits(solved[i].as_ref().unwrap()),
                bits(&patches),
                "车轮 {i}"
            );
        }
        // 带观测和不带观测各调用了一次。
        assert_eq!((device.batches, device.problems), ([4; 2], [20; 2]));
        // 后一次调用的各工作区数着交出去的问题，和其中设备给出解的：不接的每隔一个。
        let total = |count: fn(&ContactWorkspace) -> usize| works.iter().map(count).sum::<usize>();
        assert_eq!(total(|w| w.stats().device_normal_offers), 10);
        assert_eq!(
            total(|w| w.stats().device_normal_solved),
            if declines { 5 } else { 10 }
        );
        assert_eq!(total(|w| w.stats().device_tangential_offers), 10);
        assert_eq!(total(|w| w.stats().device_tangential_solved), 10);
    }
}

/// 设备求出的法向解不进主机的法向解缓存：同一车轮随后在主机上求解时要重新求，而主机求出的解
/// 照旧为别的工作区所用。差分的两端靠这一点才都是主机的解。
#[test]
fn a_normal_solution_of_the_device_stays_out_of_the_host_cache() {
    let (rail, wheel) = profiles();
    let model = model();
    let input = [markers(&rail, &wheel, states()[0].1, &states()[0].2).0];
    let cache = SharedNormalCache::new(8);
    let sharing = || ContactWorkspace::with_shared_normals(2, cache.clone());

    let mut device = Picky {
        host: HostDevice::default(),
        declines: false,
        batches: [0; 2],
        problems: [0; 2],
    };
    let batched = solve_wheels_in_batches(&model, &input, &mut [sharing()], &mut device);
    assert_eq!(device.problems, [1; 2], "这个车轮的斑交给了设备");

    let mut first = sharing();
    let on_host = solve_at_markers(&model, &input[0], &mut first).unwrap();
    assert_eq!(bits(batched[0].as_ref().unwrap()), bits(&on_host));
    assert_eq!(
        (first.stats().normal_solves, first.stats().normal_hits),
        (1, 0)
    );
    let mut second = sharing();
    solve_at_markers(&model, &input[0], &mut second).unwrap();
    assert_eq!(
        (second.stats().normal_solves, second.stats().normal_hits),
        (0, 1)
    );
}

/// 整斑下降律的两个形状参数：滑动速度无限大时所余的比例，和衰减系数（s/m）。
const LIMITING_FRACTION: f64 = 0.4;
const DECAY: f64 = 0.55;

/// 一个斑按下降律应取的摩擦系数，只由它公开的参考速度和纵向、横向蠕滑率算出。
fn falling_friction(p: &MarkerPatch) -> f64 {
    let w = p.speed * p.creepage[0].hypot(p.creepage[1]);
    FRICTION * ((1. - LIMITING_FRACTION) * (-DECAY * w).exp() + LIMITING_FRACTION)
}

fn model_with_friction(friction: f64) -> MarkerModel {
    let (rail, wheel) = profiles();
    MarkerModel::new(
        &MarkerSettings {
            friction,
            ..settings()
        },
        rail,
        wheel,
    )
    .unwrap()
}

/// 取整斑下降律的模型里，每个求解斑是取它自己那个摩擦系数的常数摩擦问题：作用与常数摩擦模型的
/// 同一个斑逐位相同，观测量和场逐项相等。同一车轮的两个斑各取各的系数，自旋蠕滑率不进入系数。
#[test]
fn a_patch_friction_law_solves_each_patch_at_the_coefficient_of_its_own_sliding() {
    let (rail, wheel) = profiles();
    let constant = model();
    let falling = model()
        .with_exponential_patch_friction(LIMITING_FRACTION, DECAY)
        .unwrap();
    let mut work = ContactWorkspace::default();
    let (mut patches, mut apart, mut slipping, mut changed) = (0, 0, 0, 0);
    for (name, side, state) in states() {
        let (input, _) = markers(&rail, &wheel, side, &state);
        let plain = observe_at_markers(&constant, &input, &mut work, true).unwrap();
        let got = observe_at_markers(&falling, &input, &mut work, true).unwrap();
        assert_eq!(got.len(), plain.len(), "{name}: 斑数");
        let wanted: Vec<f64> = plain.iter().map(|o| falling_friction(&o.patch)).collect();
        if wanted.len() == 2 && wanted[0] != wanted[1] {
            apart += 1;
        }
        for (j, (o, &friction)) in got.iter().zip(&wanted).enumerate() {
            assert!(friction < FRICTION, "{name}: 斑 {j} 有滑动速度");
            let alone = observe_at_markers(&model_with_friction(friction), &input, &mut work, true)
                .unwrap();
            assert_eq!(
                bits(&[o.patch]),
                bits(&[alone[j].patch]),
                "{name}: 斑 {j} 的作用"
            );
            assert_eq!(o, &alone[j], "{name}: 斑 {j} 的观测量和场");
            let field = o.field.as_ref().unwrap();
            assert_field_integrates_to_the_loads(&name, &o.patch, field, friction);
            patches += 1;
            if o.slip_elements > 0 && o.patch.creepage[2] != 0. {
                slipping += 1;
            }
            if bits(&[o.patch]) != bits(&[plain[j].patch]) {
                changed += 1;
            }
        }
        assert_eq!(
            bits(&solve_at_markers(&falling, &input, &mut work).unwrap()),
            bits(&got.iter().map(|o| o.patch).collect::<Vec<_>>()),
            "{name}: 不带观测"
        );

        // 比例为 1 或衰减为零就是常数摩擦。
        for (a, b) in [(1., DECAY), (LIMITING_FRACTION, 0.)] {
            let same = model().with_exponential_patch_friction(a, b).unwrap();
            assert_eq!(
                bits(&solve_at_markers(&same, &input, &mut work).unwrap()),
                bits(&plain.iter().map(|o| o.patch).collect::<Vec<_>>()),
                "{name}: 常数特例"
            );
        }
    }
    println!(
        "下降律：{patches} 个斑，{apart} 个车轮的两个斑系数不同，\
         {slipping} 个斑有滑动且有自旋，{changed} 个斑的作用不同于常数摩擦"
    );
    assert!(apart > 0 && slipping > 0 && changed > 0);

    for (a, b) in [(-0.1, DECAY), (1.1, DECAY), (LIMITING_FRACTION, -1.)] {
        assert!(matches!(
            model().with_exponential_patch_friction(a, b),
            Err(WheelRailError::InvalidInput)
        ));
    }
}

/// 在主机上求解的批设备，记下交来的各个切向问题的摩擦系数，并把其中一个交回。
struct Recording {
    host: HostDevice,
    frictions: Vec<f64>,
    hands_back: usize,
}

impl BatchDevice for Recording {
    fn normal(
        &mut self,
        requests: &[NormalRequest],
    ) -> Vec<Option<Result<NormalSolution, NormalError>>> {
        self.host.normal(requests)
    }

    fn tangential(
        &mut self,
        requests: &[TangentialRequest],
    ) -> Vec<Option<Result<TangentialOutcome, TangentialError>>> {
        let mut solved = self.host.tangential(requests);
        for (request, result) in requests.iter().zip(&mut solved) {
            if self.frictions.len() == self.hands_back {
                *result = None;
            }
            self.frictions.push(request.friction);
        }
        solved
    }
}

/// 摩擦系数随这一次的运动而定。位姿不动、速度和角速度加倍：蠕滑率不变，滑动速度加倍，法向问题
/// 不变，仍可取用求过的法向解；静止的车轮取零滑动速度时的系数。成批求解时各个切向问题带着各自的
/// 系数，交回主机的那个也用它自己的。
#[test]
fn the_coefficient_follows_the_speed_through_the_cache_and_the_batches() {
    let (rail, wheel) = profiles();
    let falling = model()
        .with_exponential_patch_friction(LIMITING_FRACTION, DECAY)
        .unwrap();
    let (_, side, state) = states().swap_remove(0);
    let (input, _) = markers(&rail, &wheel, side, &state);
    let doubled = WheelMarkers {
        velocity: input.velocity * 2.,
        angular_velocity: input.angular_velocity * 2.,
        ..input
    };
    let standing = WheelMarkers {
        velocity: Vec3::default(),
        angular_velocity: Vec3::default(),
        ..input
    };
    let inputs = [input, doubled, standing];

    let mut work = ContactWorkspace::default();
    let one_by_one: Vec<Vec<MarkerPatch>> = inputs
        .iter()
        .map(|w| solve_at_markers(&falling, w, &mut work).unwrap())
        .collect();
    // 同一个法向问题求了一次，其后两次取用。
    assert_eq!(
        (work.stats().normal_solves, work.stats().normal_hits),
        (1, 2)
    );
    let [slow, fast, still] = [0, 1, 2].map(|i| one_by_one[i][0]);
    assert_eq!(fast.creepage, slow.creepage);
    assert_eq!(fast.speed, 2. * slow.speed);
    let frictions = [slow, fast, still].map(|p| falling_friction(&p));
    assert!(frictions[1] < frictions[0] && frictions[0] < FRICTION);
    assert_eq!(frictions[2], FRICTION);
    for ((w, got), friction) in inputs.iter().zip(&one_by_one).zip(frictions) {
        let alone = solve_at_markers(&model_with_friction(friction), w, &mut work).unwrap();
        assert_eq!(bits(got), bits(&alone));
    }
    assert_ne!(bits(&[fast])[3..9], bits(&[slow])[3..9], "力和力矩随速度变");

    for hands_back in [usize::MAX, 1] {
        let mut device = Recording {
            host: HostDevice::default(),
            frictions: Vec::new(),
            hands_back,
        };
        let mut works: Vec<_> = inputs.iter().map(|_| ContactWorkspace::default()).collect();
        let batched = solve_wheels_in_batches(&falling, &inputs, &mut works, &mut device);
        for (got, want) in batched.iter().zip(&one_by_one) {
            assert_eq!(bits(got.as_ref().unwrap()), bits(want));
        }
        assert_eq!(device.frictions, frictions);
    }
}

/// 记录用的型面点列（m）：验收型面处理后的点。
fn points(p: &Profile) -> Vec<[f64; 2]> {
    p.y.iter()
        .zip(&p.z)
        .map(|(y, z)| [0.001 * y, 0.001 * z])
        .collect()
}

fn record_path(name: &str) -> PathBuf {
    std::env::temp_dir().join(format!(
        "contact_rs_solve_record_{}_{name}.txt",
        std::process::id()
    ))
}

/// 一个车轮全部输入的位模式。
fn input_bits(w: &WheelMarkers) -> Vec<u64> {
    let columns = |m: &Marker| [m.origin].into_iter().chain(m.rotation.columns);
    columns(&w.rail)
        .chain(columns(&w.wheel))
        .chain([w.velocity, w.angular_velocity])
        .flat_map(|v| [v.x, v.y, v.z])
        .map(f64::to_bits)
        .chain([u64::from(w.side == Side::Right)])
        .collect()
}

/// 一份求解记录读回来与写下的逐位相同，由它重建的模型把各次调用重放成同样的斑。记下的工作量
/// 是每次调用自己的：同一工作区里再解同一车轮时，法向解取自缓存，切向重新求解。
#[test]
fn a_solve_record_reads_back_to_the_last_bit_and_replays_to_the_same_patches() {
    let (rail, wheel) = profiles();
    let header = RecordHeader {
        settings: settings(),
        friction_law: Some([LIMITING_FRACTION, DECAY]),
        rail: points(&rail),
        wheel: points(&wheel),
        grid_capacity: 6,
        normal_solution_capacity: 144,
        loads_on_device: true,
    };
    let model = header.model().unwrap();
    let mut inputs: Vec<WheelMarkers> = states()
        .iter()
        .map(|(_, side, state)| markers(&rail, &wheel, *side, state).0)
        .collect();
    // 负零、极小的数和不能写成有限小数的数都要原样回来。
    inputs[0].velocity.y = -0.0;
    inputs[0].velocity.z = f64::MIN_POSITIVE;
    inputs[0].angular_velocity.x = 0.1 + 0.2;

    let path = record_path("round_trip");
    let recorder = SolveRecorder::create(&path, &header).unwrap();
    let mut work = ContactWorkspace::default();
    let mut solved = Vec::new();
    let mut written = Vec::new();
    // 第一个车轮紧接着再解一次。
    for (i, input) in [&inputs[0]].into_iter().chain(&inputs).enumerate() {
        work.reset_stats();
        solved.push(solve_at_markers(&model, input, &mut work).unwrap());
        let call = RecordedCall {
            kind: if i % 2 == 0 { "loads" } else { "columns" }.to_string(),
            route: Route::Host,
            wheels: vec![*input],
            work: CallWork::of([work.stats()], DeviceWork::default()),
        };
        recorder.append(&call).unwrap();
        written.push(call);
    }
    // 只有输入的一项。
    let inputs_only = RecordedCall {
        kind: "fields:7:left".to_string(),
        route: Route::InputsOnly,
        wheels: inputs[..2].to_vec(),
        work: CallWork::default(),
    };
    recorder.append(&inputs_only).unwrap();
    written.push(inputs_only);
    // 一次调用可以有几个车轮，工作量是各工作区之和连同设备的处置。
    let batch = RecordedCall {
        kind: "loads".to_string(),
        route: Route::Device,
        wheels: inputs[..3].to_vec(),
        work: CallWork::of(
            [written[0].work.workspace, written[1].work.workspace],
            DeviceWork {
                tangential_returned: 2,
                tangential_returned_iterations: 31,
                ..DeviceWork::default()
            },
        ),
    };
    recorder.append(&batch).unwrap();
    for kind in ["", "two words"] {
        let unnamed = RecordedCall {
            kind: kind.to_string(),
            ..batch.clone()
        };
        assert!(recorder.append(&unnamed).is_err());
    }
    written.push(batch);
    recorder.finish().unwrap();

    let (read, calls) = read_record(&path).unwrap();
    let floats = |h: &RecordHeader| -> Vec<u64> {
        let s = &h.settings;
        [
            s.nominal_radius,
            s.youngs_modulus,
            s.poisson,
            s.friction,
            s.dx,
            s.ds,
            s.eps,
        ]
        .into_iter()
        .chain(h.friction_law.unwrap())
        .chain(h.rail.iter().chain(&h.wheel).flatten().copied())
        .map(f64::to_bits)
        .collect()
    };
    assert_eq!(read, header);
    assert_eq!(floats(&read), floats(&header));
    assert_eq!(calls.len(), written.len());
    for (got, want) in calls.iter().zip(&written) {
        assert_eq!(
            (&got.kind, got.route, got.work),
            (&want.kind, want.route, want.work)
        );
        let bits = |c: &RecordedCall| c.wheels.iter().map(input_bits).collect::<Vec<_>>();
        assert_eq!(bits(got), bits(want));
    }

    let replayed = read.model().unwrap();
    for (call, want) in calls.iter().zip(&solved) {
        let got = solve_at_markers(&replayed, &call.wheels[0], &mut ContactWorkspace::default());
        assert_eq!(bits(&got.unwrap()), bits(want));
    }

    // 承载的车轮各解了切向问题并数了扫描；第二次与第一次同输入，法向解来自工作区的缓存。
    let first = &calls[0].work.workspace;
    let again = &calls[1].work.workspace;
    assert!(!solved[0].is_empty() && first.normal_solves > 0 && first.normal_hits == 0);
    assert_eq!(
        (again.normal_solves, again.normal_hits),
        (0, first.normal_solves)
    );
    for work in [first, again] {
        assert!(work.tangential_solves > 0);
        assert!(work.steady_gs_sweeps + work.convex_gs_sweeps > 0);
    }
    assert_eq!(
        (
            again.tangential_solves,
            again.steady_gs_sweeps,
            again.convex_gs_sweeps
        ),
        (
            first.tangential_solves,
            first.steady_gs_sweeps,
            first.convex_gs_sweeps
        )
    );
    let sum = &calls.last().unwrap().work;
    assert_eq!(
        sum.workspace.tangential_solves,
        first.tangential_solves + again.tangential_solves
    );
    assert_eq!(sum.device.tangential_returned_iterations, 31);

    // 常数摩擦的记录，以及不合格式的文件。
    let constant = RecordHeader {
        friction_law: None,
        loads_on_device: false,
        ..header
    };
    SolveRecorder::create(&path, &constant)
        .unwrap()
        .finish()
        .unwrap();
    assert_eq!(read_record(&path).unwrap(), (constant, Vec::new()));
    let text = std::fs::read_to_string(&path).unwrap();
    std::fs::write(&path, text.replacen("record 1", "record 0", 1)).unwrap();
    assert!(matches!(
        read_record(&path),
        Err(RecordError::Format { line: 1, .. })
    ));
    std::fs::write(&path, text + "call loads host 1 0\n").unwrap();
    assert!(matches!(
        read_record(&path),
        Err(RecordError::Format { line: 9, .. })
    ));
    std::fs::remove_file(&path).unwrap();
}

/// 一个车轮的输入与此前各次调用的车轮相比：全同，只有速度不同，或标记是新的。同一次调用里的
/// 车轮互不相比。
#[test]
fn recorded_inputs_are_told_from_those_of_earlier_calls() {
    let (rail, wheel) = profiles();
    let all = states();
    let (_, side, state) = &all[0];
    let base = markers(&rail, &wheel, *side, state).0;
    let mut faster = base;
    faster.angular_velocity.y += 1e-6;
    let mut moved = base;
    moved.wheel.origin.y += 1e-9;
    let mut other_side = base;
    other_side.side = if base.side == Side::Left {
        Side::Right
    } else {
        Side::Left
    };
    let call = |wheels: &[WheelMarkers]| RecordedCall {
        kind: "differences".to_string(),
        route: Route::Host,
        wheels: wheels.to_vec(),
        work: CallWork::default(),
    };
    let seen = seen_before(&[
        call(&[base, base]),
        call(&[faster]),
        call(&[base, moved]),
        call(&[faster, other_side]),
    ]);
    assert_eq!(
        seen,
        [
            vec![Seen::New, Seen::New],
            vec![Seen::SameMarkers],
            vec![Seen::Same, Seen::New],
            vec![Seen::Same, Seen::New],
        ]
    );
}
