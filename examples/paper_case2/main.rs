//! 论文算例 2（Vollebregt, Weidemann, Kienberger, IAVSD 2011）：以 SIMPACK RE_083 的结果为输入，
//! 用 CONTACT-rs 计算右轮的接触。CONTACT-rs 不做动力学计算，只接收多体软件给出的轮对状态与逐斑量。
//!
//! 输入（SIMPACK 导出的表，单位为 SI）：
//! - contact_inputs.csv：轮对位姿、速度、每侧竖向轮载（已换成 module 1 的约定，长度 mm）；
//! - wheelset.csv：轨道平面处的横移（论文的横轴）；
//! - patches.csv：RE 79/80 的逐斑量，如参考点、接触角、法向力、蠕滑率、等效椭圆、等效压入量。
//!
//! 五种计算（右轮）：
//! - A：module 1，给定竖向轮载 Q（N = 1）。CONTACT-rs 自己的接触位置，与 SIMPACK 的作对照；
//! - B：论文的 "CONTACT non-Hertzian"。在 SIMPACK 每个接触斑的参考点与切平面上，由型面算 h（0.5 mm 网格），
//!   给定 SIMPACK 的法向力与蠕滑率。蠕滑率定义在 SIMPACK 的参考点上，所以网格原点取在该点；
//! - D：同 B 的 h 与网格，改为给定 SIMPACK 的等效压入量；
//! - C：论文的 "CONTACT Hertzian"。Hertz 模式，a = lp/2、b = wp/2，给定法向力与 SIMPACK 的蠕滑率；
//! - CP：同 C，改为给定等效压入量。
//!
//! 符号：右轮上，SIMPACK 导出的 νx、νy、φz 等于 CONTACT 输出约定的蠕滑率取反；
//! 导出的 Tx、Ty 与 CONTACT 的 Fx、Fy 同号。
//!
//! 两斑同时出现时（y = 5 mm），两斑各在自己的切平面上求 h，在两斑中心之间按逐行最小 h 的鞍部切开，
//! 朝另一斑一侧的行置为 1e30，鞍部所在行留给本斑。两斑分别求解，不计相互的弹性影响。
//!
//! 用法（在仓库根目录）：
//!
//! ```sh
//! cargo run --release --example paper_case2 -- <输出目录> [SIMPACK 数据目录] [型面目录]
//! python3 examples/paper_case2/plot.py <输出目录>
//! ```
//!
//! 数据目录缺省为 examples/paper_case2/data；型面缺省为 tests/data/wr_profile/profiles 中
//! CONTACT 自带的 MBench 型面，与 RE_083 模型所用的相同（钢轨多两个远离接触区的点）。
//! 方法与结果见 examples/paper_case2/README.md 和 docs/migration/SIMPACK_COUPLING.md 8.7 节。
use contact_rs::module3::{
    solve_patch, HertzGeometry, PatchProblem, PatchResult, PotentialContact, Wear,
};
use contact_rs::normal::{NormalControl, UniformGrid};
use contact_rs::profile::{read_simpack_file, Profile, ProfileOptions};
use contact_rs::tangential::Creepage;
use contact_rs::wheelrail::marker::{Marker, RotMat, Vec3};
use contact_rs::wheelrail::{
    patch_geometry, place, solve_vertical_force, Module1Params, PatchFrame, PatchSolution,
    Placement, SearchParams, Side, TrackParams, WheelRailProblem, WheelsetParams, WheelsetState,
};
use std::collections::HashMap;
use std::io::Write;
use std::path::Path;

/// E = 2.1e5 N/mm²、ν = 0.28（RE_083 模型数据），两体相同。
const G: f64 = 82031.25;
const NU: f64 = 0.28;
const MU: f64 = 0.3;
const EPS: f64 = 1e-5;
/// 非 Hertz 网格的单元边长（mm），取 RE_083 模型中 RE 83 的设置。
const STEP: f64 = 0.5;
/// 网格相对半轴的覆盖倍数；接触触到网格边缘时依次放大。
const PADS: [f64; 3] = [2.05, 3.0, 4.0];
/// 写出场量的时刻（s）：y = 1、5、5.5、6.5、7、10 mm。
const FIELD_TIMES: [f64; 6] = [29.0, 109.0, 119.0, 139.0, 149.0, 209.0];

struct Csv {
    cols: HashMap<String, usize>,
    rows: Vec<Vec<String>>,
}
impl Csv {
    fn read(path: &Path) -> Self {
        let text =
            std::fs::read_to_string(path).unwrap_or_else(|e| panic!("{}: {e}", path.display()));
        let mut lines = text
            .lines()
            .filter(|l| !l.starts_with('#') && !l.trim().is_empty());
        let cols = lines
            .next()
            .unwrap()
            .split(',')
            .enumerate()
            .map(|(i, c)| (c.trim().to_string(), i))
            .collect();
        let rows = lines
            .map(|l| l.split(',').map(|s| s.trim().to_string()).collect())
            .collect();
        Self { cols, rows }
    }
    fn s<'a>(&self, r: &'a [String], c: &str) -> &'a str {
        &r[*self.cols.get(c).unwrap_or_else(|| panic!("缺少列 {c}"))]
    }
    fn f(&self, r: &[String], c: &str) -> f64 {
        self.s(r, c).parse().unwrap_or_else(|e| panic!("{c}: {e}"))
    }
}

/// SIMPACK 的一个承载接触斑，已换成 mm、N、N/mm²、rad/mm。
#[derive(Clone, Copy, Debug)]
struct SPatch {
    id: usize,
    n: f64,
    pen: f64,
    a: f64,
    b: f64,
    nux: f64,
    nuy: f64,
    phi: f64,
    xw: f64,
    yw: f64,
    rw: f64,
    xr: f64,
    yr: f64,
    zr: f64,
    delta: f64,
    vref: f64,
}

struct State {
    time: f64,
    y_tl: f64,
    ws: WheelsetState,
    q: f64,
    patches: Vec<SPatch>,
}

fn load_states(dir: &Path) -> Vec<State> {
    let ci = Csv::read(&dir.join("contact_inputs.csv"));
    let ws = Csv::read(&dir.join("wheelset.csv"));
    let pt = Csv::read(&dir.join("patches.csv"));
    ci.rows
        .iter()
        .map(|r| {
            let time = ci.f(r, "time");
            let w = ws
                .rows
                .iter()
                .find(|w| ws.f(w, "time") == time)
                .expect("wheelset 行");
            let patches = pt
                .rows
                .iter()
                .filter(|p| {
                    pt.f(p, "time") == time && pt.s(p, "side") == "R" && pt.f(p, "active") > 0.5
                })
                .map(|p| SPatch {
                    id: pt.f(p, "patch") as usize,
                    n: pt.f(p, "N"),
                    pen: pt.f(p, "pen_eq") * 1e3,
                    a: pt.f(p, "lp") * 500.0,
                    b: pt.f(p, "wp") * 500.0,
                    nux: pt.f(p, "nu_x"),
                    nuy: pt.f(p, "nu_y"),
                    phi: pt.f(p, "phi_z") * 1e-3,
                    xw: pt.f(p, "xw") * 1e3,
                    yw: pt.f(p, "yw") * 1e3,
                    rw: pt.f(p, "rw") * 1e3,
                    xr: pt.f(p, "xr") * 1e3,
                    yr: pt.f(p, "yr") * 1e3,
                    zr: pt.f(p, "zr") * 1e3,
                    delta: pt.f(p, "delta"),
                    vref: pt.f(p, "vref") * 1e3,
                })
                .collect();
            State {
                time,
                y_tl: ws.f(w, "y_track_level") * 1e3,
                ws: WheelsetState {
                    s: 0.0,
                    y: ci.f(r, "y_ws"),
                    z: ci.f(r, "z_ws"),
                    roll: ci.f(r, "roll"),
                    yaw: ci.f(r, "yaw"),
                    pitch: 0.0,
                    vs: ci.f(r, "vs"),
                    vy: ci.f(r, "vy"),
                    vz: ci.f(r, "vz"),
                    vroll: ci.f(r, "vroll"),
                    vyaw: ci.f(r, "vyaw"),
                    vpitch: ci.f(r, "vpitch"),
                },
                q: ci.f(r, "Q_right"),
                patches,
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
fn problem<'a>(rail: &'a Profile, wheel: &'a Profile, ws: WheelsetState) -> WheelRailProblem<'a> {
    WheelRailProblem {
        side: Side::Right,
        rail,
        wheel,
        track: track(),
        wheelset: wheelset(),
        state: ws,
        search: SearchParams {
            dx: 0.2,
            ds: 0.2,
            a_sep: std::f64::consts::FRAC_PI_2,
            d_sep: 8.0,
            d_comb: 4.0,
            d_turn: None,
            g_miss: -1.0,
            npot_max: 40000,
        },
        params: Module1Params {
            shear_modulus: G,
            poisson: NU,
            fstat: MU,
            fkin: MU,
            maxgs: 999,
            maxin: 100,
            maxnr: 30,
            maxout: 1,
            eps: EPS,
            dqrel: 1.0,
        },
    }
}

fn patch_problem(
    potential: PotentialContact<'_>,
    control: NormalControl,
    c: Creepage,
    veloc: f64,
) -> PatchProblem<'_> {
    PatchProblem {
        potential,
        control,
        creepage: c,
        veloc,
        chi: 0.0,
        shear_modulus: G,
        poisson: NU,
        fstat: MU,
        fkin: MU,
        maxgs: 999,
        maxin: 100,
        maxout: 1,
        eps: EPS,
    }
}

/// SIMPACK 蠕滑率换成 CONTACT 输出约定（右轮）：三项都取反。
fn creepage(q: &SPatch) -> Creepage {
    Creepage {
        cksi: -q.nux,
        ceta: -q.nuy,
        cphi: -q.phi,
    }
}

/// SIMPACK 接触斑的参考点（轨道坐标）与切平面转角。
/// 原点取钢轨接触点；纵向坐标改取车轮接触点，使摇头时两者在同一横断面上。
/// RE 79 的接触角在车轮型面坐标中给出，把法向换到轨道坐标后再取角。
fn simpack_frame(m: &Placement, q: &SPatch) -> (Vec3, f64) {
    let mut origin = m.rail_in_track.point_to_global(Vec3::new(q.xr, q.yr, q.zr));
    let wheel = m.wheel_in_track();
    let wheel_point = wheel.point_to_global(Vec3::new(
        q.xw,
        q.yw,
        (q.rw * q.rw - q.xw * q.xw).sqrt() - 460.0,
    ));
    origin.x = wheel_point.x;
    let n = wheel.point_to_global(Vec3::new(0.0, -q.delta.sin(), q.delta.cos()))
        - wheel.point_to_global(Vec3::default());
    (origin, (-n.y).atan2(n.z))
}

/// 非 Hertz 的潜在接触区：网格原点在 SIMPACK 参考点所在单元的中心。
struct Geo {
    frame: PatchFrame,
    h: Vec<f64>,
    cut: Option<f64>,
}

fn nonhertz_geometry(rail: &Profile, wheel: &Profile, st: &State, q: &SPatch, pad: f64) -> Geo {
    let m = place(Side::Right, rail, wheel, &track(), &wheelset(), &st.ws).expect("放置");
    let (origin, delta) = simpack_frame(&m, q);
    let nx = 2 * ((pad * q.a + 1.0) / STEP).ceil() as usize + 1;
    let ny = 2 * ((pad * q.b + 2.0) / STEP).ceil() as usize + 1;
    let frame = PatchFrame {
        x: origin.x,
        y: origin.y,
        z: origin.z,
        delta,
        mx: nx,
        my: ny,
        xc1: -((nx / 2) as f64) * STEP,
        yc1: -((ny / 2) as f64) * STEP,
        dx: STEP,
        dy: STEP,
    };
    let g = patch_geometry(
        &m,
        Side::Right,
        rail,
        wheel,
        &wheelset(),
        &st.ws,
        &frame,
        1.0,
    )
    .expect("h");
    let mut h = g.h;
    // 另一接触斑的中心在本切平面上的横坐标：在两中心之间找逐行最小 h 的鞍部并切开。
    let local = Marker::new(origin, RotMat::rx(delta));
    let mut cut = None;
    for other in st.patches.iter().filter(|o| o.id != q.id) {
        let (o2, _) = simpack_frame(&m, other);
        let yo = local.point_to_local(o2).y;
        let row = |y: f64| (((y - frame.yc1) / STEP).round().max(0.0) as usize).min(ny - 1);
        let hmin: Vec<f64> = (0..ny)
            .map(|j| (0..nx).map(|i| h[i + j * nx]).fold(f64::INFINITY, f64::min))
            .collect();
        let (lo, hi) = if yo < 0.0 {
            (row(yo), row(0.0))
        } else {
            (row(0.0), row(yo))
        };
        let peak = (lo + 1..hi)
            .filter(|&j| hmin[j] >= hmin[j - 1] && hmin[j] >= hmin[j + 1])
            .max_by(|&a, &b| hmin[a].partial_cmp(&hmin[b]).unwrap());
        let j = peak.unwrap_or_else(|| row(0.5 * yo));
        let yc = frame.yc1 + j as f64 * STEP;
        for jj in 0..ny {
            let y = frame.yc1 + jj as f64 * STEP;
            if (yo < 0.0 && y < yc) || (yo > 0.0 && y > yc) {
                h[jj * nx..(jj + 1) * nx].fill(1e30);
            }
        }
        cut = Some(yc);
    }
    let min = h
        .iter()
        .cloned()
        .filter(|v| *v < 1e29)
        .fold(f64::INFINITY, f64::min);
    for v in h.iter_mut().filter(|v| **v < 1e29) {
        *v -= min;
    }
    Geo { frame, h, cut }
}

fn grid_of(g: &Geo) -> PotentialContact<'_> {
    let f = &g.frame;
    PotentialContact::Grid {
        grid: UniformGrid {
            mx: f.mx,
            my: f.my,
            dx: f.dx,
            dy: f.dy,
        },
        xc1: f.xc1,
        yc1: f.yc1,
        h: &g.h,
    }
}

fn touches_edge(eldiv: &[u8], mx: usize, my: usize) -> bool {
    (0..my).any(|j| eldiv[j * mx] > 0 || eldiv[j * mx + mx - 1] > 0)
        || (0..mx).any(|i| eldiv[i] > 0 || eldiv[(my - 1) * mx + i] > 0)
}

#[derive(Default)]
struct Row {
    time: f64,
    y_tl: f64,
    method: &'static str,
    spatch: usize,
    n: f64,
    fx: f64,
    fy: f64,
    mz: f64,
    pen: f64,
    pmax: f64,
    ptmax: f64,
    areas: [f64; 3],
    wear: f64,
    frpow: f64,
    ycp_w: f64,
    zcp_w: f64,
    delta: f64,
    note: String,
}

fn row_from(st: &State, method: &'static str, q: &SPatch, r: &PatchResult, note: String) -> Row {
    Row {
        time: st.time,
        y_tl: st.y_tl,
        method,
        spatch: q.id,
        n: r.contact_forces[0],
        fx: r.contact_forces[1],
        fy: r.contact_forces[2],
        mz: r.contact_forces[3],
        pen: r.pen,
        pmax: r.pmax,
        ptmax: r.ptmax,
        areas: r.areas,
        wear: r.wear.number,
        frpow: r.frictional_power,
        ycp_w: q.yw,
        zcp_w: f64::NAN,
        delta: q.delta,
        note,
    }
}

fn row_from_m1(st: &State, k: usize, p: &PatchSolution, z: f64) -> Row {
    Row {
        time: st.time,
        y_tl: st.y_tl,
        method: "A",
        spatch: k + 1,
        n: p.contact_forces[0],
        fx: p.contact_forces[1],
        fy: p.contact_forces[2],
        mz: p.contact_forces[3],
        pen: p.approach,
        pmax: p.pmax,
        ptmax: p.ptmax,
        areas: p.areas,
        wear: p.wear.number,
        frpow: p.frictional_power,
        ycp_w: p.location[10],
        zcp_w: p.location[11],
        delta: p.location[13],
        note: format!("z={z}"),
    }
}

fn failed(st: &State, method: &'static str, q: &SPatch, note: String) -> Row {
    Row {
        time: st.time,
        y_tl: st.y_tl,
        method,
        spatch: q.id,
        n: f64::NAN,
        note,
        ..Default::default()
    }
}

/// 场量：网格、pn、px、py、eldiv（x 最快），以及逐行磨耗密度。yw0 为 SIMPACK 参考点在车轮型面上的横坐标。
fn dump(out: &Path, tag: &str, r: &PatchResult, yw0: f64) {
    let g = r.grid;
    let mut w = std::fs::File::create(out.join(format!("field_{tag}.csv"))).unwrap();
    writeln!(
        w,
        "# mx={} my={} dx={} dy={} xc1={} yc1={} yw0={}",
        g.mx, g.my, g.dx, g.dy, r.xc1, r.yc1, yw0
    )
    .unwrap();
    writeln!(w, "i,j,x,y,pn,px,py,eldiv").unwrap();
    for j in 0..g.my {
        for i in 0..g.mx {
            let k = i + j * g.mx;
            let (x, y) = (r.xc1 + i as f64 * g.dx, r.yc1 + j as f64 * g.dy);
            writeln!(
                w,
                "{i},{j},{x},{y},{},{},{},{}",
                r.pn[k], r.px[k], r.py[k], r.eldiv[k]
            )
            .unwrap();
        }
    }
    dump_wear(out, tag, &r.wear, yw0);
}

fn dump_wear(out: &Path, tag: &str, wear: &Wear, yw0: f64) {
    let mut w = std::fs::File::create(out.join(format!("wear_{tag}.csv"))).unwrap();
    writeln!(w, "# number={} yw0={}", wear.number, yw0).unwrap();
    writeln!(w, "row_y,creep_density,slip_density").unwrap();
    for j in 0..wear.row_y.len() {
        writeln!(
            w,
            "{},{},{}",
            wear.row_y[j], wear.creep_density[j], wear.slip_density[j]
        )
        .unwrap();
    }
}

fn run(rail: &Profile, wheel: &Profile, states: &[State], out: &Path) {
    std::fs::create_dir_all(out).unwrap();
    let mut rows = Vec::new();
    for st in states {
        eprintln!("t = {:.0} s, y = {:.2} mm", st.time, st.y_tl);
        let dump_here = FIELD_TIMES.contains(&st.time);
        // A：module 1，给定竖向轮载
        match solve_vertical_force(&problem(rail, wheel, st.ws), st.q) {
            Ok(a) => {
                for (k, p) in a.solution.patches.iter().enumerate() {
                    rows.push(row_from_m1(st, k, p, a.z));
                }
            }
            Err(e) => eprintln!("  A 失败 {e:?}"),
        }
        for q in &st.patches {
            let c = creepage(q);
            // B、D：SIMPACK 参考面上的非 Hertz 几何，两种法向条件共用同一组 h
            let mut done = false;
            for pad in PADS {
                let geo = nonhertz_geometry(rail, wheel, st, q, pad);
                let b = solve_patch(&patch_problem(
                    grid_of(&geo),
                    NormalControl::Force(q.n),
                    c,
                    q.vref,
                ));
                let d = solve_patch(&patch_problem(
                    grid_of(&geo),
                    NormalControl::Penetration(q.pen),
                    c,
                    q.vref,
                ));
                let (Ok(b), Ok(d)) = (b, d) else {
                    eprintln!("  B/D pad {pad} 失败");
                    continue;
                };
                let (mx, my) = (geo.frame.mx, geo.frame.my);
                if touches_edge(&b.eldiv, mx, my) || touches_edge(&d.eldiv, mx, my) {
                    eprintln!("  B/D pad {pad}：接触触到网格边缘，放大网格");
                    continue;
                }
                let note = format!(
                    "pad={pad} grid={mx}x{my} delta_tr={:.5}{}",
                    geo.frame.delta,
                    geo.cut.map_or(String::new(), |y| format!(" cut_y={y}"))
                );
                if dump_here {
                    dump(out, &format!("B_{:.0}_{}", st.time, q.id), &b, q.yw);
                }
                rows.push(row_from(st, "B", q, &b, note.clone()));
                rows.push(row_from(st, "D", q, &d, note));
                done = true;
                break;
            }
            if !done {
                rows.push(failed(st, "B", q, "failed".into()));
                rows.push(failed(st, "D", q, "failed".into()));
            }
            // C、CP：Hertz 模式，椭圆中心即 SIMPACK 参考点
            for (method, control) in [
                ("C", NormalControl::Force(q.n)),
                ("CP", NormalControl::Penetration(q.pen)),
            ] {
                let hz = PotentialContact::Hertz {
                    geometry: HertzGeometry::SemiAxes { aa: q.a, bb: q.b },
                    mx: 60,
                    my: 60,
                    scale: 1.15,
                };
                match solve_patch(&patch_problem(hz, control, c, q.vref)) {
                    Ok(r) if !touches_edge(&r.eldiv, r.grid.mx, r.grid.my) => {
                        if dump_here && method == "C" {
                            dump(out, &format!("C_{:.0}_{}", st.time, q.id), &r, q.yw);
                        }
                        rows.push(row_from(st, method, q, &r, "mx=60 scale=1.15".into()));
                    }
                    Ok(_) => rows.push(failed(st, method, q, "edge".into())),
                    Err(e) => rows.push(failed(st, method, q, format!("{e:?}"))),
                }
            }
        }
    }
    let mut w = std::fs::File::create(out.join("results.csv")).unwrap();
    writeln!(w, "time,y_tl,method,spatch,N,Fx,Fy,Mz,pen,pmax,ptmax,carea,harea,sarea,wear,frpow,ycp_w,zcp_w,delta,note").unwrap();
    for r in &rows {
        writeln!(
            w,
            "{},{},{},{},{},{},{},{},{},{},{},{},{},{},{},{},{},{},{},\"{}\"",
            r.time,
            r.y_tl,
            r.method,
            r.spatch,
            r.n,
            r.fx,
            r.fy,
            r.mz,
            r.pen,
            r.pmax,
            r.ptmax,
            r.areas[0],
            r.areas[1],
            r.areas[2],
            r.wear,
            r.frpow,
            r.ycp_w,
            r.zcp_w,
            r.delta,
            r.note
        )
        .unwrap();
    }
}

fn main() {
    let args: Vec<String> = std::env::args().collect();
    if !(2..=4).contains(&args.len()) {
        eprintln!("用法：cargo run --release --example paper_case2 -- <输出目录> [SIMPACK 数据目录] [型面目录]");
        std::process::exit(2);
    }
    let root = Path::new(env!("CARGO_MANIFEST_DIR"));
    let data = args.get(2).map_or_else(
        || root.join("examples/paper_case2/data"),
        |a| Path::new(a).to_path_buf(),
    );
    let prof = args.get(3).map_or_else(
        || root.join("tests/data/wr_profile/profiles"),
        |a| Path::new(a).to_path_buf(),
    );
    let o = ProfileOptions::default();
    let rail = read_simpack_file(&prof.join("MBench_UIC60_v3.prr"), &o).expect("钢轨型面");
    let wheel = read_simpack_file(&prof.join("MBench_S1002_v3.prw"), &o).expect("车轮型面");
    let states = load_states(&data);
    run(&rail, &wheel, &states, Path::new(&args[1]));
}
