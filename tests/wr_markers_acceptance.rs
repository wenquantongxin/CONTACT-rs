//! 验收：按轮轨型面标记求解的入口 `solve_at_markers`。
//!
//! 参照是给定位姿的入口 `solve_at_position`，它已对 Fortran 库验收。同一放置和运动换成标记后，两个入口
//! 应给出相同的接触斑、蠕滑率和载荷，差别只来自换算的舍入。状态取自
//! `tests/data/wr_solve/{mbench,sweep,sep}/n0/states.csv`，其中 sep 的状态有两个斑。每个状态连同它在另一侧
//! 的镜像各算一次，并补上横向、垂向、侧滚和摇头速度。其余各项检查入口自身的约定：钢轨切向不沿轨道
//! x 轴、左右镜像、换工作区、不接触、静止和未收敛。带观测的入口 `observe_at_markers` 另查三件事：
//! 各斑的作用与不带观测时逐位相同；场与给定位姿入口的场一致；场在接触系里积分得回该斑的力和力矩。
//! 成批的两个入口 `solve_wheels_in_batches`、`observe_wheels_in_batches` 与逐轮求解逐位相同。
//!
//! 运行 `cargo test --release --test wr_markers_acceptance -- --nocapture` 查看统计结果。

mod support;

use contact_rs::module3::{
    BatchDevice, ContactWorkspace, HostDevice, NormalRequest, SharedNormalCache, TangentialOutcome,
    TangentialRequest,
};
use contact_rs::normal::{NormalError, NormalSolution};
use contact_rs::profile::{read_simpack_file, Profile, ProfileOptions};
use contact_rs::tangential::{ElementState, TangentialError};
use contact_rs::wheelrail::marker::{Marker, RotMat, Vec3};
use contact_rs::wheelrail::{
    observe_at_markers, observe_wheels_in_batches, place, solve_at_markers, solve_at_position,
    solve_wheels_in_batches, MarkerField, MarkerModel, MarkerObservation, MarkerPatch,
    MarkerSettings, Module1Params, SearchParams, Side, TrackParams, WheelMarkers, WheelRailError,
    WheelRailProblem, WheelsetParams, WheelsetState,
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

            assert_field_integrates_to_the_loads(&name, &o.patch, field);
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
        assert_field_integrates_to_the_loads(&name, &o.patch, field);
    }
}

/// 在接触系里对场独立积分：钢轨对车轮的单元力，和它对斑参考点的力矩，应是该斑的力和力矩。
fn assert_field_integrates_to_the_loads(name: &str, p: &MarkerPatch, field: &MarkerField) {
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
    if moment.z.abs() < 0.5e-3 * EPS * FRICTION * -force.z {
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
