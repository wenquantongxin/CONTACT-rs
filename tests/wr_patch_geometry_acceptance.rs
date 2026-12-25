//! 验收：轮轨放置、未变形距离 h 与蠕滑率（module 1）。
//!
//! 数据：`tests/data/wr_geometry/`（L11、R11、R14、R21），由 `tools/fortran_ref/gen_wr_geometry_golden.py`
//! 通过 CONTACT 库接口生成：在 N=1 收敛的 z 上做一次 N=0 计算。设环境变量 `CONTACT_WR_GEOMETRY_DIR`
//! 指向完整数据（42 个接触斑）即可全部检查。型面取 `tests/data/wr_profile/profiles/` 中的 MBench 副本。
//! 判据与容差依据见 `docs/migration/specs/wr_patch_geometry.md` 第 4 节。
//! 运行 `cargo test --release --test wr_patch_geometry_acceptance -- --nocapture` 查看统计结果。

mod support;

use contact_rs::profile::{read_simpack_file, Profile, ProfileOptions};
use contact_rs::wheelrail::{
    contact_location, patch_geometry, place, PatchFrame, Side, TrackParams, WheelsetParams,
    WheelsetState,
};
use std::collections::HashMap;
use std::f64::consts::PI;
use std::path::PathBuf;
use support::{exceeds, gap, worst};

const EPS: f64 = f64::EPSILON;

fn data_dir() -> PathBuf {
    match std::env::var("CONTACT_WR_GEOMETRY_DIR") {
        Ok(d) => PathBuf::from(d),
        Err(_) => [env!("CARGO_MANIFEST_DIR"), "tests", "data", "wr_geometry"]
            .iter()
            .collect(),
    }
}

fn profiles() -> (Profile, Profile) {
    let dir: PathBuf = [
        env!("CARGO_MANIFEST_DIR"),
        "tests",
        "data",
        "wr_profile",
        "profiles",
    ]
    .iter()
    .collect();
    let o = ProfileOptions::default();
    (
        read_simpack_file(&dir.join("MBench_UIC60_v3.prr"), &o).expect("钢轨型面"),
        read_simpack_file(&dir.join("MBench_S1002_v3.prw"), &o).expect("车轮型面"),
    )
}

struct Table {
    cols: HashMap<String, usize>,
    rows: Vec<Vec<String>>,
}

impl Table {
    fn read(name: &str) -> Table {
        let path = data_dir().join(name);
        let text = std::fs::read_to_string(&path)
            .unwrap_or_else(|e| panic!("无法读取 {}: {e}", path.display()));
        let mut lines = text
            .lines()
            .filter(|l| !l.starts_with('#') && !l.trim().is_empty());
        let cols = lines
            .next()
            .expect("缺少表头")
            .split(',')
            .enumerate()
            .map(|(i, c)| (c.to_string(), i))
            .collect();
        let rows = lines
            .map(|l| l.split(',').map(str::to_string).collect())
            .collect();
        Table { cols, rows }
    }

    fn s<'a>(&self, r: &'a [String], c: &str) -> &'a str {
        &r[*self.cols.get(c).unwrap_or_else(|| panic!("缺少列 {c}"))]
    }

    fn f(&self, r: &[String], c: &str) -> f64 {
        self.s(r, c)
            .parse()
            .unwrap_or_else(|e| panic!("列 {c}: {e}"))
    }

    fn u(&self, r: &[String], c: &str) -> usize {
        self.s(r, c)
            .parse()
            .unwrap_or_else(|e| panic!("列 {c}: {e}"))
    }
}

struct Patch {
    key: String,
    side: Side,
    state: WheelsetState,
    frame: PatchFrame,
    loc: [f64; 43],
    h: Vec<f64>,
    pen: f64,
    veloc: f64,
    chi: f64,
    dq: f64,
    cksi: f64,
    ceta: f64,
    cphi: f64,
}

fn load() -> Vec<Patch> {
    let st = Table::read("states.csv");
    let states: HashMap<String, (Side, WheelsetState)> = st
        .rows
        .iter()
        .map(|r| {
            let side = if st.s(r, "side") == "L" {
                Side::Left
            } else {
                Side::Right
            };
            let s = WheelsetState {
                s: 0.0,
                y: st.f(r, "y_ws"),
                z: st.f(r, "z_ws"),
                roll: st.f(r, "roll_ws"),
                yaw: st.f(r, "yaw_ws"),
                pitch: 0.0,
                vs: st.f(r, "vs"),
                vy: 0.0,
                vz: 0.0,
                vroll: 0.0,
                vyaw: 0.0,
                vpitch: st.f(r, "vpitch"),
            };
            (st.s(r, "state").to_string(), (side, s))
        })
        .collect();
    let ht = Table::read("h.csv");
    let mut h: HashMap<String, Vec<(usize, usize, f64)>> = HashMap::new();
    for r in &ht.rows {
        h.entry(format!("{}_{}", ht.s(r, "state"), ht.s(r, "icp")))
            .or_default()
            .push((ht.u(r, "ix"), ht.u(r, "iy"), ht.f(r, "h")));
    }
    let pt = Table::read("patches.csv");
    pt.rows
        .iter()
        .map(|r| {
            let key = format!("{}_{}", pt.s(r, "state"), pt.s(r, "icp"));
            let (side, state) = states[pt.s(r, "state")];
            let (mx, my) = (pt.u(r, "mx"), pt.u(r, "my"));
            let mut loc = [0.0; 43];
            for (i, v) in loc.iter_mut().enumerate() {
                *v = pt.f(r, &format!("loc{}", i + 1));
            }
            let mut hv = vec![f64::NAN; mx * my];
            for &(ix, iy, v) in &h[&key] {
                hv[ix + mx * iy] = v;
            }
            Patch {
                side,
                state,
                frame: PatchFrame {
                    x: loc[0],
                    y: loc[1],
                    z: loc[2],
                    delta: loc[3],
                    mx,
                    my,
                    xc1: pt.f(r, "xc1"),
                    yc1: pt.f(r, "yc1"),
                    dx: pt.f(r, "dx"),
                    dy: pt.f(r, "dy"),
                },
                loc,
                h: hv,
                pen: pt.f(r, "pen"),
                veloc: pt.f(r, "veloc"),
                chi: pt.f(r, "chi"),
                dq: pt.f(r, "dq"),
                cksi: pt.f(r, "cksi"),
                ceta: pt.f(r, "ceta"),
                cphi: pt.f(r, "cphi"),
                key,
            }
        })
        .collect()
}

fn track() -> TrackParams {
    TrackParams {
        gauge_height: 14.0,
        track_gauge: 1435.0,
        cant: 0.0,
        rail_dy: 0.0,
        rail_dz: 0.0,
        rail_roll: 0.0,
    }
}

fn wheelset() -> WheelsetParams {
    WheelsetParams {
        flange_back_dist: 1360.0,
        flange_back_pos: -70.0,
        nominal_radius: 460.0,
    }
}

fn report(errs: Vec<String>) {
    assert!(
        errs.is_empty(),
        "{} 处不符:\n{}",
        errs.len(),
        errs.join("\n")
    );
}

/// getContactLocation 中的角度项（1 起编号）。
const ANGLE_ITEMS: [usize; 9] = [4, 9, 14, 24, 25, 28, 33, 38, 43];

// ---------------------------------------------------------------------------------------------
// T-H1、T-H2：放置与接触参考点的其它坐标

#[test]
fn t_h1_h2_placement_and_contact_location() {
    let (rail, wheel) = profiles();
    let mut errs = Vec::new();
    let (mut w1, mut w2): (f64, f64) = (0.0, 0.0);
    for p in load() {
        let pl = place(p.side, &rail, &wheel, &track(), &wheelset(), &p.state).expect("放置");
        let loc = contact_location(&pl, p.side, &rail, &wheel, &p.frame).expect("接触位置");
        for item in (21..=28).chain(5..=14).chain(30..=38).chain(40..=43) {
            let (a, b) = (loc[item - 1], p.loc[item - 1]);
            let d = gap(a, b);
            if (21..=28).contains(&item) {
                let scale = if ANGLE_ITEMS.contains(&item) {
                    PI
                } else {
                    1000.0
                };
                let u = d / (EPS * scale);
                w1 = worst(w1, u);
                if u > 16.0 {
                    errs.push(format!("{}: 第 {item} 项 {a} vs {b}（{u:.1} ulp）", p.key));
                }
            } else {
                w2 = worst(w2, d);
                // 标定（规格附录）：5e-12 mm 或 rad。轮对旋转矩阵的三角函数与库相差约 3e-16，
                // 经约 750 mm 力臂放大，再经样条按 y 反求弧长（除以 |dy/ds|）。实测最大 8.6e-13
                if d > 5e-12 {
                    errs.push(format!("{}: 第 {item} 项 {a} vs {b}（差 {d:e}）", p.key));
                }
            }
        }
    }
    println!("T-H1 放置最大 {w1:.1} ulp；T-H2 接触参考点其它坐标最大差 {w2:e}");
    report(errs);
}

// ---------------------------------------------------------------------------------------------
// T-H3、T-H4：h、pen 与蠕滑率

#[test]
fn t_h3_h4_undeformed_distance_and_creepage() {
    let (rail, wheel) = profiles();
    let mut errs = Vec::new();
    for p in load() {
        let pl = place(p.side, &rail, &wheel, &track(), &wheelset(), &p.state).expect("放置");
        let g = patch_geometry(
            &pl,
            p.side,
            &rail,
            &wheel,
            &wheelset(),
            &p.state,
            &p.frame,
            1.0,
        )
        .unwrap_or_else(|e| panic!("{}: {e:?}", p.key));
        if g.h.len() != p.h.len() {
            errs.push(format!("{}: h 长度 {} vs {}", p.key, g.h.len(), p.h.len()));
            continue;
        }
        let dh =
            g.h.iter()
                .zip(&p.h)
                .filter(|(_, &f)| f < 1e29)
                .map(|(a, b)| gap(*a, *b))
                .fold(0.0, worst);
        let dpen = gap(g.pen, p.pen);
        if dh > 1e-12 || dpen > 1e-12 {
            errs.push(format!("{}: max|Δh| {dh:e}，|Δpen| {dpen:e}", p.key));
        }
        if g.chi != p.chi || g.dq != p.dq {
            errs.push(format!(
                "{}: chi/dq {}/{} vs {}/{}",
                p.key, g.chi, g.dq, p.chi, p.dq
            ));
        }
        // 标定（规格附录）：蠕滑率 = 速度差 / veloc。速度约 2000 mm/s，旋转矩阵的舍入约 3e-16，
        // 所以 cksi、ceta 的绝对差约 1e-15，cphi（rad/mm）约 1e-18。按绝对差判定：cksi、ceta ≤ 1e-13，
        // cphi ≤ 1e-16 rad/mm；veloc 相对差 ≤ 1e-13。实测最大 1.7e-15、2.1e-17、4.3e-19、9.0e-16
        let dv = gap(g.veloc, p.veloc) / p.veloc.abs();
        let dk = worst(gap(g.cksi, p.cksi), gap(g.ceta, p.ceta));
        let dp = gap(g.cphi, p.cphi);
        if dv > 1e-13 || dk > 1e-13 || dp > 1e-16 {
            errs.push(format!(
                "{}: 蠕滑率 veloc/cksi/ceta/cphi = {}/{}/{}/{}，库 {}/{}/{}/{}",
                p.key, g.veloc, g.cksi, g.ceta, g.cphi, p.veloc, p.cksi, p.ceta, p.cphi
            ));
        }
        println!(
            "{:8} {}x{}  max|Δh| {dh:.1e}  |Δpen| {dpen:.1e}  veloc {dv:.1e}  cksi/ceta {dk:.1e}  cphi {dp:.1e}",
            p.key, p.frame.mx, p.frame.my
        );
    }
    report(errs);
}

// ---------------------------------------------------------------------------------------------
// T-H5：不依赖 Fortran 的检查

#[test]
fn t_h5_independent_properties() {
    let (rail, wheel) = profiles();
    let mut errs = Vec::new();
    let mut by_key: HashMap<String, (usize, usize, Vec<f64>)> = HashMap::new();
    for p in load() {
        let pl = place(p.side, &rail, &wheel, &track(), &wheelset(), &p.state).expect("放置");
        let g = patch_geometry(
            &pl,
            p.side,
            &rail,
            &wheel,
            &wheelset(),
            &p.state,
            &p.frame,
            1.0,
        )
        .expect("几何");
        // h ≥ 0，最小值恰为 0
        let hmin = g.h.iter().cloned().fold(f64::INFINITY, f64::min);
        if g.h.iter().any(|h| h.is_nan()) || hmin != 0.0 || !g.pen.is_normal() || g.pen < 0.0 {
            errs.push(format!("{}: min h = {hmin}，pen = {}", p.key, g.pen));
        }
        // 蠕滑率闭式（库的输出约定，与左右无关）：cphi = vpitch·cos ψ·sin(δ − φ)/veloc。
        // 在库的数据上实测相对差 5.8e-16
        let cf =
            p.state.vpitch * p.state.yaw.cos() * (p.frame.delta - p.state.roll).sin() / g.veloc;
        if exceeds(gap(cf, g.cphi), 1e-13 * g.cphi.abs()) {
            errs.push(format!("{}: cphi {} 与闭式 {cf} 不符", p.key, g.cphi));
        }
        by_key.insert(p.key.clone(), (p.frame.mx, p.frame.my, g.h));
    }
    // 对称状态（横移、摇头、侧滚均为零）下，左右两轮互为镜像：左轮 h 按行倒序后与右轮逐位相同。
    // 库的数据上同样逐位相同。只在完整数据中有 L01、R01
    if let (Some((mx, my, l)), Some((_, _, r))) = (by_key.get("L01_1"), by_key.get("R01_1")) {
        let same =
            (0..*my).all(|iy| (0..*mx).all(|ix| l[ix + mx * iy] == r[ix + mx * (my - 1 - iy)]));
        if !same {
            errs.push("L01 与 R01 不互为镜像".into());
        }
        println!("L01/R01 镜像：{}", if same { "逐位相同" } else { "不同" });
    }
    report(errs);
}
