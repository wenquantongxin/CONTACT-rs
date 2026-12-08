//! C12 验收：module 1 的求解、总力与轮对高度迭代（module 1 第 3 步）。
//!
//! 参照数据由 `tools/fortran_ref/gen_wr_solve_golden.py` 生成，状态与第 2 步相同（mbench、sweep、sep）：
//! - `n0/`：N = 0，z 取 N = 1 收敛的值，各接触斑从零开始求解；
//! - `n1/`：N = 1，Fz = 10 kN，含 x_force = 3 打印的 8 位迭代表（`brent.csv`）与幂律各项（`powerlaw.csv`）。
//!
//! 仓库子集在 `tests/data/wr_solve/{mbench,sweep,sep}/`；完整数据用环境变量 `CONTACT_WR_SOLVE_DIR`
//! 指向本地工作目录中的完整数据，如 `$CONTACT_WORK/runs/wr_solve_full`。官方参考在 `tests/data/wr_official/`，由
//! `tools/fortran_ref/parse_ref_out.py` 从 CONTACT 的 `examples/mbench_a22_{left,right}.ref_out` 转出。
//!
//! 判据与容差依据见 `docs/migration/specs/wr_module1_solve.md` 第 4 节。
//! 运行 `cargo test --release --test wr_module1_acceptance -- --nocapture` 查看统计结果。

use contact_rs::profile::{read_simpack_file, Profile, ProfileOptions};
use contact_rs::wheelrail::{
    solve_at_position, solve_vertical_force, BrentBranch, Module1Params, PositionSolution,
    SearchParams, Side, SolverCounts, TrackParams, VerticalForceSolution, WheelRailProblem,
    WheelsetParams, WheelsetState, ZStatus, ZStep,
};
use std::collections::{BTreeMap, HashMap};
use std::path::{Path, PathBuf};

/// 给定的竖向力（N）。
const FZ: f64 = 10_000.0;
/// 求解容差，同库的设置。
const EPS: f64 = 1e-5;
/// 库仑摩擦系数（fstat = fkin）。
const MU: f64 = 0.3;
/// 组合剪切模量（两体相同）。
const GG: f64 = 82_000.0;
/// IPLAN = 4 的合并接触斑所在状态。
const MERGED: [&str; 3] = ["R11", "R5.0", "L-5.0"];

fn repo(parts: &[&str]) -> PathBuf {
    let mut p = PathBuf::from(env!("CARGO_MANIFEST_DIR"));
    for s in parts {
        p.push(s);
    }
    p
}

fn sets() -> Vec<(&'static str, PathBuf)> {
    let root = std::env::var("CONTACT_WR_SOLVE_DIR")
        .map(PathBuf::from)
        .unwrap_or_else(|_| repo(&["tests", "data", "wr_solve"]));
    ["mbench", "sweep", "sep"]
        .into_iter()
        .map(|s| (s, root.join(s)))
        .filter(|(_, d)| d.join("n1").join("states.csv").exists())
        .collect()
}

fn profiles() -> (Profile, Profile) {
    let dir = repo(&["tests", "data", "wr_profile", "profiles"]);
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
    fn read(dir: &Path, name: &str) -> Table {
        let path = dir.join(name);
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

    fn i(&self, r: &[String], c: &str) -> i64 {
        self.s(r, c)
            .parse()
            .unwrap_or_else(|e| panic!("列 {c}: {e}"))
    }

    fn arr<const N: usize>(&self, r: &[String], prefix: &str) -> [f64; N] {
        std::array::from_fn(|i| self.f(r, &format!("{prefix}{}", i + 1)))
    }
}

/// 库的一个接触斑（库的输出约定）。
struct RefPatch {
    mx: usize,
    my: usize,
    /// cntc_getContactForces：fn、tx、ty、mz
    cf: [f64; 4],
    /// 接触、粘着、滑动面积
    areas: [f64; 3],
    pmax: f64,
    gf: [f64; 24],
    loc: [f64; 43],
    pn: Vec<f64>,
    px: Vec<f64>,
    py: Vec<f64>,
    sx: Vec<f64>,
    sy: Vec<f64>,
    eldiv: Vec<u8>,
}

/// 迭代表中的一个点（brent.csv）。
struct RefIterate {
    k: usize,
    how: String,
    branch: String,
    is_complete: String,
    z: String,
    fz: String,
    np: usize,
}

/// 幂律估计的一项（powerlaw.csv）。
struct RefTerm {
    near_miss: bool,
    idx: usize,
    alph: String,
    c: String,
    fs: String,
    zshft: String,
}

struct RefCase {
    set: String,
    key: String,
    step: i64,
    side: Side,
    state: WheelsetState,
    search: SearchParams,
    z: f64,
    gf: [f64; 24],
    patches: Vec<RefPatch>,
    /// k → 各接触斑的求解计数（n0 的 k = −1）
    history: HashMap<i64, Vec<[usize; 10]>>,
    brent: Vec<RefIterate>,
    powerlaw: HashMap<usize, Vec<RefTerm>>,
}

impl RefCase {
    fn tag(&self) -> String {
        format!("{}/{}", self.set, self.key)
    }
}

fn load(set: &str, dir: &Path) -> Vec<RefCase> {
    let st = Table::read(dir, "states.csv");
    let pt = Table::read(dir, "patches.csv");
    let ft = Table::read(dir, "fields.csv");
    let ht = Table::read(dir, "history.csv");
    // 场量：完整数据含全部单元；仓库子集只含接触单元，其余为外部、零值
    type Fields = (Vec<f64>, Vec<f64>, Vec<f64>, Vec<f64>, Vec<f64>, Vec<u8>);
    // (状态, 接触斑号) → (mx, 单元数)
    let mut sizes: HashMap<(String, usize), (usize, usize)> = HashMap::new();
    for r in &pt.rows {
        sizes.insert(
            (pt.s(r, "state").to_string(), pt.u(r, "icp")),
            (pt.u(r, "mx"), pt.u(r, "mx") * pt.u(r, "my")),
        );
    }
    let mut fields: HashMap<(String, usize), Fields> = HashMap::new();
    for r in &ft.rows {
        let key = (ft.s(r, "state").to_string(), ft.u(r, "icp"));
        let (mx, n) = sizes[&key];
        let e = fields.entry(key).or_insert_with(|| {
            (
                vec![0.0; n],
                vec![0.0; n],
                vec![0.0; n],
                vec![0.0; n],
                vec![0.0; n],
                vec![0; n],
            )
        });
        let k = ft.u(r, "ix") + mx * ft.u(r, "iy");
        e.0[k] = ft.f(r, "pn");
        e.1[k] = ft.f(r, "px");
        e.2[k] = ft.f(r, "py");
        e.3[k] = ft.f(r, "sx");
        e.4[k] = ft.f(r, "sy");
        e.5[k] = ft.u(r, "eldiv") as u8;
    }
    let mut patches: HashMap<String, Vec<(usize, RefPatch)>> = HashMap::new();
    for r in &pt.rows {
        let key = pt.s(r, "state").to_string();
        let icp = pt.u(r, "icp");
        let (mx, my) = (pt.u(r, "mx"), pt.u(r, "my"));
        let (pn, px, py, sx, sy, eldiv) = fields.remove(&(key.clone(), icp)).unwrap_or_else(|| {
            let n = mx * my;
            (
                vec![0.0; n],
                vec![0.0; n],
                vec![0.0; n],
                vec![0.0; n],
                vec![0.0; n],
                vec![0; n],
            )
        });
        patches.entry(key).or_default().push((
            icp,
            RefPatch {
                mx,
                my,
                cf: [pt.f(r, "fn"), pt.f(r, "fx"), pt.f(r, "fy"), pt.f(r, "mz")],
                areas: [pt.f(r, "carea"), pt.f(r, "harea"), pt.f(r, "sarea")],
                pmax: pt.f(r, "pmax"),
                gf: pt.arr(r, "gf"),
                loc: pt.arr(r, "loc"),
                pn,
                px,
                py,
                sx,
                sy,
                eldiv,
            },
        ));
    }
    let mut history: HashMap<String, HashMap<i64, Vec<[usize; 10]>>> = HashMap::new();
    for r in &ht.rows {
        if ht.u(r, "icp") == 0 {
            continue;
        }
        let c = ["c0", "e0", "c", "e", "itcg", "a0", "s0", "a", "s", "itgs"].map(|n| ht.u(r, n));
        history
            .entry(ht.s(r, "state").to_string())
            .or_default()
            .entry(ht.i(r, "k"))
            .or_default()
            .push(c);
    }
    let mut brent: HashMap<String, Vec<RefIterate>> = HashMap::new();
    let mut powerlaw: HashMap<String, HashMap<usize, Vec<RefTerm>>> = HashMap::new();
    if dir.join("brent.csv").exists() {
        let bt = Table::read(dir, "brent.csv");
        for r in &bt.rows {
            brent
                .entry(bt.s(r, "state").to_string())
                .or_default()
                .push(RefIterate {
                    k: bt.u(r, "k"),
                    how: bt.s(r, "how").to_string(),
                    branch: bt.s(r, "branch").to_string(),
                    is_complete: bt.s(r, "is_complete").to_string(),
                    z: bt.s(r, "z_ws").to_string(),
                    fz: bt.s(r, "fz").to_string(),
                    np: bt.u(r, "np"),
                });
        }
        let pl = Table::read(dir, "powerlaw.csv");
        for r in &pl.rows {
            powerlaw
                .entry(pl.s(r, "state").to_string())
                .or_default()
                .entry(pl.u(r, "k"))
                .or_default()
                .push(RefTerm {
                    near_miss: pl.s(r, "kind") == "mis",
                    idx: pl.u(r, "idx"),
                    alph: pl.s(r, "alph").to_string(),
                    c: pl.s(r, "c").to_string(),
                    fs: pl.s(r, "fs").to_string(),
                    zshft: pl.s(r, "zshft").to_string(),
                });
        }
    }
    st.rows
        .iter()
        .map(|r| {
            let key = st.s(r, "state").to_string();
            let mut ps = patches.remove(&key).unwrap_or_default();
            ps.sort_by_key(|(icp, _)| *icp);
            assert_eq!(st.u(r, "npatch"), ps.len(), "{key}: npatch");
            assert_eq!(st.i(r, "ierror"), 0, "{key}: 库的 ierror");
            let mut b = brent.remove(&key).unwrap_or_default();
            b.sort_by_key(|it| it.k);
            RefCase {
                set: set.to_string(),
                step: st.i(r, "step"),
                side: if st.s(r, "side") == "L" {
                    Side::Left
                } else {
                    Side::Right
                },
                state: WheelsetState {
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
                },
                search: SearchParams {
                    dx: st.f(r, "dx"),
                    ds: st.f(r, "ds"),
                    a_sep: st.f(r, "a_sep"),
                    d_sep: st.f(r, "d_sep"),
                    d_comb: st.f(r, "d_comb"),
                    d_turn: None,
                    g_miss: -1.0,
                    npot_max: 20000,
                },
                z: st.f(r, "z_ws"),
                gf: st.arr(r, "gf"),
                patches: ps.into_iter().map(|(_, p)| p).collect(),
                history: history.remove(&key).unwrap_or_default(),
                brent: b,
                powerlaw: powerlaw.remove(&key).unwrap_or_default(),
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

fn params() -> Module1Params {
    Module1Params {
        shear_modulus: GG,
        poisson: 0.28,
        fstat: MU,
        fkin: MU,
        maxgs: 999,
        maxin: 100,
        maxnr: 30,
        maxout: 1,
        eps: EPS,
        dqrel: 1.0,
    }
}

fn problem<'a>(rail: &'a Profile, wheel: &'a Profile, c: &RefCase) -> WheelRailProblem<'a> {
    WheelRailProblem {
        side: c.side,
        rail,
        wheel,
        track: track(),
        wheelset: wheelset(),
        state: c.state,
        search: c.search,
        params: params(),
    }
}

/// 打印值末位的半个单位（按小数位与指数推出）。
fn half_unit(s: &str) -> f64 {
    let t = s.trim().to_ascii_uppercase().replace('D', "E");
    let (mant, exp) = match t.split_once('E') {
        Some((m, e)) => (m.to_string(), e.parse::<i32>().expect("指数")),
        None => (t.clone(), 0),
    };
    let dec = mant.split_once('.').map_or(0, |(_, d)| d.len()) as i32;
    0.5 * 10f64.powi(exp - dec)
}

fn printed(s: &str) -> f64 {
    s.trim()
        .to_ascii_uppercase()
        .replace('D', "E")
        .parse()
        .unwrap_or_else(|e| panic!("打印值 {s}: {e}"))
}

/// |v − 打印值| 与末位半个单位之比；≤ 1 即与打印一致。另留 1e-12 的相对余量，避免舍入边界上的误判。
fn print_ratio(v: f64, s: &str) -> f64 {
    let p = printed(s);
    (v - p).abs() / (half_unit(s) + 1e-12 * p.abs())
}

fn max_abs_diff(a: &[f64], b: &[f64]) -> f64 {
    a.iter()
        .zip(b)
        .map(|(x, y)| (x - y).abs())
        .fold(0.0, f64::max)
}

fn max_abs(a: &[f64]) -> f64 {
    a.iter().fold(0.0, |m, v| m.max(v.abs()))
}

fn counts_array(c: &SolverCounts) -> [usize; 10] {
    [
        c.contact0,
        c.exterior0,
        c.contact,
        c.exterior,
        c.cg_iterations,
        c.adhesion0,
        c.slip0,
        c.adhesion,
        c.slip,
        c.gs_iterations,
    ]
}

/// 24 项总力中力的分量（其余为力矩）。
const FORCE_ITEMS: [usize; 12] = [0, 1, 2, 6, 7, 8, 12, 13, 14, 18, 19, 20];

/// 各判据的最大相对量（实测值/判据），以及出现位置。
#[derive(Default)]
struct Worst(BTreeMap<&'static str, (f64, f64, String)>);

impl Worst {
    /// 记录 value，判据为 limit；超出时同时记一条错误。
    fn check(
        &mut self,
        errs: &mut Vec<String>,
        name: &'static str,
        value: f64,
        limit: f64,
        at: &str,
    ) {
        let e = self.0.entry(name).or_insert((0.0, limit, String::new()));
        if value > e.0 || value.is_nan() {
            *e = (value, limit, at.to_string());
        }
        if value > limit || value.is_nan() {
            errs.push(format!("{at}: {name} = {value:e}，判据 {limit:e}"));
        }
    }

    fn print(&self, title: &str) {
        println!("{title}");
        for (name, (v, lim, at)) in &self.0 {
            println!("  {name:<28} 最大 {v:<12.3e} 判据 {lim:<9.1e} 于 {at}");
        }
    }
}

/// 比较一个位置上的解与库的结果（T-M1 的全部连续量与离散量）。counts 为空时不比计数。
fn compare_position(
    tag: &str,
    sol: &PositionSolution,
    c: &RefCase,
    counts: Option<&Vec<[usize; 10]>>,
    w: &mut Worst,
    errs: &mut Vec<String>,
) {
    if sol.patches.len() != c.patches.len() {
        errs.push(format!(
            "{tag}: 接触斑数 {} vs {}",
            sol.patches.len(),
            c.patches.len()
        ));
        return;
    }
    for (k, (p, r)) in sol.patches.iter().zip(&c.patches).enumerate() {
        let at = format!("{tag}#{}", k + 1);
        let f = &p.patch.frame;
        if (f.mx, f.my) != (r.mx, r.my) {
            errs.push(format!("{at}: 网格 {}x{} vs {}x{}", f.mx, f.my, r.mx, r.my));
            continue;
        }
        let flips = p.eldiv.iter().zip(&r.eldiv).filter(|(a, b)| a != b).count();
        if flips > 0 {
            errs.push(format!("{at}: eldiv 有 {flips} 个单元不同"));
        }
        if let Some(rows) = counts {
            match rows.get(k) {
                Some(rc) if *rc == counts_array(&p.counts) => {}
                Some(rc) => errs.push(format!(
                    "{at}: 求解计数 {:?} vs {rc:?}",
                    counts_array(&p.counts)
                )),
                None => errs.push(format!("{at}: 库的日志缺少计数")),
            }
        }
        // 标定（规格附录 v1.1）：场量与力 1e-9（相对）。误差来自几何输入：把 h 与 pen 换成库的值后，
        // max|Δpn|/pmax 从 1.55e-10 降到 1e-13 量级（C12 的 replay.json）。T-S3 允许 h 差到 1e-12 mm，
        // 为实测 2.3e-13 的 4.3 倍，按比例对应约 7e-10，故取 1e-9。实测最大：pn/px/py 1.55e-10（L02）
        let scale = max_abs(&r.pn).max(1e-300);
        let dp = max_abs_diff(&p.pn, &r.pn)
            .max(max_abs_diff(&p.px, &r.px))
            .max(max_abs_diff(&p.py, &r.py));
        w.check(errs, "pn/px/py ÷ max pn", dp / scale, 1e-9, &at);
        let sscale = max_abs(&r.sx).max(max_abs(&r.sy));
        if sscale > 0.0 {
            let ds = max_abs_diff(&p.sx, &r.sx).max(max_abs_diff(&p.sy, &r.sy));
            // 原为 1e-8；依据同压力，实测最大 4.5e-11（R02）
            w.check(errs, "sx/sy ÷ max|s|", ds / sscale, 1e-9, &at);
        }
        let fnr = r.cf[0].abs().max(1e-300);
        for (i, name) in ["fn ÷ fn", "tx ÷ fn", "ty ÷ fn"].into_iter().enumerate() {
            w.check(
                errs,
                name,
                (p.contact_forces[i] - r.cf[i]).abs() / fnr,
                1e-9,
                &at,
            );
        }
        w.check(
            errs,
            "mz ÷ (fn·10 mm)",
            (p.contact_forces[3] - r.cf[3]).abs() / (10.0 * fnr),
            1e-9,
            &at,
        );
        compare_global(&at, &p.global_forces, &r.gf, w, errs);
        let dl = (14..17)
            .map(|i| (p.location[i] - r.loc[i]).abs())
            .fold(0.0, f64::max);
        w.check(errs, "位置 15–17（mm）", dl, 1e-9, &at);
        for i in 0..3 {
            w.check(
                errs,
                "面积（相对）",
                (p.areas[i] - r.areas[i]).abs() / r.areas[i].abs().max(1e-300),
                1e-14,
                &at,
            );
        }
        w.check(
            errs,
            "pmax（相对）",
            (p.pmax - r.pmax).abs() / r.pmax.abs().max(1e-300),
            1e-9,
            &at,
        );
    }
    compare_global(&format!("{tag}/总"), &sol.global_forces, &c.gf, w, errs);
}

/// 24 项力与力矩：力 ≤ 1e-9·1e4 N，力矩 ≤ 1e-9·1e4 N·1000 mm。
fn compare_global(
    at: &str,
    mine: &[f64; 24],
    theirs: &[f64; 24],
    w: &mut Worst,
    errs: &mut Vec<String>,
) {
    for i in 0..24 {
        let d = (mine[i] - theirs[i]).abs();
        if FORCE_ITEMS.contains(&i) {
            w.check(
                errs,
                "总力 力（÷1e4 N）",
                d / 1e4,
                1e-9,
                &format!("{at} gf{}", i + 1),
            );
        } else {
            w.check(
                errs,
                "总力 力矩（÷1e7 N·mm）",
                d / 1e7,
                1e-9,
                &format!("{at} gf{}", i + 1),
            );
        }
    }
}

fn load_all(mode: &str) -> Vec<RefCase> {
    let mut out = Vec::new();
    for (set, dir) in sets() {
        out.extend(load(set, &dir.join(mode)));
    }
    out
}

#[test]
fn t_m1_m2_solve_at_position() {
    let (rail, wheel) = profiles();
    let cases = load_all("n0");
    assert!(!cases.is_empty(), "没有参照数据");
    let (mut w1, mut w2) = (Worst::default(), Worst::default());
    let mut errs = Vec::new();
    for c in &cases {
        let tag = c.tag();
        let sol = solve_at_position(&problem(&rail, &wheel, c))
            .unwrap_or_else(|e| panic!("{tag}: 求解失败 {e:?}"));
        compare_position(&tag, &sol, c, c.history.get(&-1), &mut w1, &mut errs);
        if MERGED.contains(&c.key.as_str()) {
            let mut e2 = Vec::new();
            compare_position(&tag, &sol, c, c.history.get(&-1), &mut w2, &mut e2);
        }
    }
    w1.print(&format!("T-M1：N = 0，{} 个状态", cases.len()));
    w2.print("T-M2：IPLAN = 4 的合并接触斑（R11、R5.0、L-5.0 中在数据里的）");
    assert!(
        errs.is_empty(),
        "{} 处不符:\n{}",
        errs.len(),
        errs.join("\n")
    );
}

/// ZStep 换成 brent.csv 的 (how, branch)。1.b 与 1.c 都记作 extrap（日志不区分）。
fn step_name(s: &ZStep) -> (&'static str, &'static str) {
    match s {
        ZStep::Start => ("start", ""),
        ZStep::PowerLaw => ("powerlaw", ""),
        ZStep::Brent(b) => (
            "brent",
            match b {
                BrentBranch::DoubleStep => "1a",
                BrentBranch::ExtrapolateSlope | BrentBranch::ExtrapolateTable => "extrap",
                BrentBranch::InverseQuadratic => "iqi",
                BrentBranch::SecantSlope => "secant_slope",
                BrentBranch::SecantBc => "secant_bc",
                BrentBranch::Linear => "linear",
                BrentBranch::Bisection => "bisect",
            },
        ),
    }
}

/// 比较 N = 1 的迭代轨迹与库的 8 位迭代表、求解计数和幂律各项（T-M3）。
fn compare_iterates(
    tag: &str,
    sol: &VerticalForceSolution,
    c: &RefCase,
    w: &mut Worst,
    errs: &mut Vec<String>,
) {
    if sol.iterates.len() != c.brent.len() {
        errs.push(format!(
            "{tag}: 迭代点 {} 个 vs {} 个",
            sol.iterates.len(),
            c.brent.len()
        ));
    }
    for (it, r) in sol.iterates.iter().zip(&c.brent) {
        let at = format!("{tag} k={}", r.k);
        if it.k != r.k {
            errs.push(format!("{at}: 迭代号 {}", it.k));
            return;
        }
        let (how, branch) = step_name(&it.step);
        if (how, branch) != (r.how.as_str(), r.branch.as_str()) {
            errs.push(format!(
                "{at}: 来源 {how}/{branch} vs {}/{}（第一个分歧点）",
                r.how, r.branch
            ));
            return;
        }
        let comp = match it.is_complete {
            Some(true) => "T",
            Some(false) => "F",
            None => "",
        };
        if comp != r.is_complete {
            errs.push(format!("{at}: is_complete {comp} vs {}", r.is_complete));
        }
        if it.npatch != r.np {
            errs.push(format!("{at}: 接触斑数 {} vs {}", it.npatch, r.np));
        }
        w.check(
            errs,
            "迭代 z（÷末位半单位）",
            print_ratio(it.z, &r.z),
            1.0,
            &at,
        );
        w.check(
            errs,
            "迭代 Fz（÷末位半单位）",
            print_ratio(it.fz, &r.fz),
            1.0,
            &at,
        );
        let mine: Vec<[usize; 10]> = it.counts.iter().map(counts_array).collect();
        let theirs = c.history.get(&(r.k as i64)).cloned().unwrap_or_default();
        if mine != theirs {
            errs.push(format!("{at}: 求解计数 {mine:?} vs {theirs:?}"));
        }
        let terms = c.powerlaw.get(&r.k).map(Vec::as_slice).unwrap_or(&[]);
        if it.power_law.len() != terms.len() {
            errs.push(format!(
                "{at}: 幂律项 {} 个 vs {} 个",
                it.power_law.len(),
                terms.len()
            ));
            continue;
        }
        for (m, t) in it.power_law.iter().zip(terms) {
            if (m.near_miss, m.index) != (t.near_miss, t.idx) {
                errs.push(format!(
                    "{at}: 幂律项 ({}, {}) vs ({}, {})",
                    m.near_miss, m.index, t.near_miss, t.idx
                ));
                continue;
            }
            let r1 = print_ratio(m.alpha, &t.alph)
                .max(print_ratio(m.c, &t.c))
                .max(print_ratio(m.fs, &t.fs))
                .max(print_ratio(m.z_contact, &t.zshft));
            w.check(errs, "幂律项（÷末位半单位）", r1, 1.0, &at);
        }
    }
}

#[test]
fn t_m3_vertical_force() {
    let (rail, wheel) = profiles();
    let cases = load_all("n1");
    assert!(!cases.is_empty(), "没有参照数据");
    let mut w = Worst::default();
    let mut errs = Vec::new();
    let mut n_it = 0;
    for c in &cases {
        let tag = c.tag();
        let sol = solve_vertical_force(&problem(&rail, &wheel, c), FZ)
            .unwrap_or_else(|e| panic!("{tag}: 求解失败 {e:?}"));
        if !matches!(sol.status, ZStatus::Converged) {
            errs.push(format!("{tag}: 状态 {:?}", sol.status));
        }
        compare_iterates(&tag, &sol, c, &mut w, &mut errs);
        n_it += sol.iterates.len();
        // 原为 1e-10 mm。按力的判据 1e-9·1e4 N 除以数据中最小的 dFz/dz（约 2.5e5 N/mm，R17）得 4e-11 mm，
        // 取 5e-11。实测最大 7.4e-13（R14）
        w.check(&mut errs, "最终 z（mm）", (sol.z - c.z).abs(), 5e-11, &tag);
        // 最终计数已在迭代轨迹中比较（删除空接触斑之前），这里只比最终的量
        compare_position(&tag, &sol.solution, c, None, &mut w, &mut errs);
    }
    w.print(&format!(
        "T-M3：N = 1，{} 个状态，{n_it} 个迭代点",
        cases.len()
    ));
    assert!(
        errs.is_empty(),
        "{} 处不符:\n{}",
        errs.len(),
        errs.join("\n")
    );
}

/// 库的 filt：|v| < t 时印 0（m_print_output.f90:507-521）。
fn filt(v: f64, t: f64) -> f64 {
    if v.abs() < t {
        0.0
    } else {
        v
    }
}

#[test]
fn t_m4_official() {
    let (rail, wheel) = profiles();
    let dir = repo(&["tests", "data", "wr_official"]);
    let oc = Table::read(&dir, "official_cases.csv");
    let oh = Table::read(&dir, "official_history.csv");
    let op = Table::read(&dir, "official_patches.csv");
    let cases: Vec<RefCase> = sets()
        .into_iter()
        .filter(|(s, _)| *s == "mbench")
        .flat_map(|(s, d)| load(s, &d.join("n1")))
        .collect();
    assert!(!cases.is_empty(), "没有 mbench 数据");
    let mut w = Worst::default();
    let mut errs = Vec::new();
    for c in &cases {
        let tag = c.tag();
        let side = if matches!(c.side, Side::Left) {
            "left"
        } else {
            "right"
        };
        let case = c.step.to_string();
        let sel = |t: &Table, r: &[String]| t.s(r, "side") == side && t.s(r, "case") == case;
        let crow = oc.rows.iter().find(|r| sel(&oc, r)).expect("官方工况");
        let sol = solve_vertical_force(&problem(&rail, &wheel, c), FZ)
            .unwrap_or_else(|e| panic!("{tag}: 求解失败 {e:?}"));
        // 每行 "k, NR"：z_ws（f12.4）与 Fz（4 位有效数字）
        let lines: Vec<&Vec<String>> = oh.rows.iter().filter(|r| sel(&oh, r)).collect();
        if lines.len() != sol.iterates.len() {
            errs.push(format!(
                "{tag}: 迭代行 {} vs 官方 {}",
                sol.iterates.len(),
                lines.len()
            ));
        }
        for (it, r) in sol.iterates.iter().zip(&lines) {
            let at = format!("{tag} k={}", it.k);
            w.check(
                &mut errs,
                "迭代行 z_ws",
                print_ratio(it.z, oh.s(r, "z_ws")),
                1.0,
                &at,
            );
            w.check(
                &mut errs,
                "迭代行 Fz",
                print_ratio(it.fz, oh.s(r, "fz")),
                1.0,
                &at,
            );
        }
        // 最终量
        let g = &sol.solution.global_forces;
        let totals = [
            ("z_ws", sol.z),
            ("fx_tr", g[0]),
            ("fy_tr", g[1]),
            ("fz_tr", g[2]),
            ("fx_ws", g[6]),
            ("fy_ws", g[7]),
            ("fz_ws", g[8]),
        ];
        for (name, v) in totals {
            w.check(
                &mut errs,
                "总量",
                print_ratio(v, oc.s(crow, name)),
                1.0,
                &format!("{tag} {name}"),
            );
        }
        let prows: Vec<&Vec<String>> = op.rows.iter().filter(|r| sel(&op, r)).collect();
        if prows.len() != sol.solution.patches.len() {
            errs.push(format!(
                "{tag}: 接触斑 {} vs 官方 {}",
                sol.solution.patches.len(),
                prows.len()
            ));
            continue;
        }
        let sgn = if matches!(c.side, Side::Left) {
            -1.0
        } else {
            1.0
        };
        for (p, r) in sol.solution.patches.iter().zip(prows) {
            let at = format!("{tag}#{}", op.s(r, "icp"));
            let l = &p.location;
            let gm = &p.geometry;
            let [fnv, tx, ty, mz] = p.contact_forces;
            let tf = 0.5 * EPS * fnv * MU;
            let ncon = p.eldiv.iter().filter(|&&e| e != 0).count();
            let nadh = p.eldiv.iter().filter(|&&e| e == 1).count();
            let nslip = p.eldiv.iter().filter(|&&e| e == 2).count();
            let vals = [
                ("xcp_tr", l[0]),
                ("ycp_tr", l[1]),
                ("zcp_tr", l[2]),
                ("deltcp_tr", l[3]),
                ("ycp_r", l[5]),
                ("zcp_r", l[6]),
                ("xcp_w", l[9]),
                ("ycp_w", l[10]),
                ("zcp_w", l[11]),
                ("chi", sgn * gm.chi),
                ("dq", gm.dq),
                ("veloc", gm.veloc),
                ("cksi", gm.cksi),
                ("ceta", gm.ceta),
                ("cphi", gm.cphi),
                ("fn", fnv),
                ("fx", filt(tx, tf)),
                ("fs", filt(ty, tf)),
                ("mn", mz),
                ("elen", p.elastic_energy),
                ("frpow", p.frictional_power),
                ("fn_g", fnv / GG),
                ("fx_mu_fn", filt(tx / (fnv * MU), 0.5 * EPS)),
                ("fs_mu_fn", filt(ty / (fnv * MU), 0.5 * EPS)),
                ("approach", gm.pen),
                ("pmax", p.pmax),
            ];
            for (name, v) in vals {
                w.check(
                    &mut errs,
                    "接触斑量",
                    print_ratio(v, op.s(r, name)),
                    1.0,
                    &format!("{at} {name}"),
                );
            }
            let f = &p.patch.frame;
            let ints = [
                ("npot", f.mx * f.my),
                ("ncon", ncon),
                ("nadh", nadh),
                ("nslip", nslip),
            ];
            for (name, v) in ints {
                if v != op.u(r, name) {
                    errs.push(format!("{at}: {name} {v} vs 官方 {}", op.s(r, name)));
                }
            }
        }
    }
    w.print(&format!("T-M4：官方算例 {} 个工况", cases.len()));
    assert!(
        errs.is_empty(),
        "{} 处不符:\n{}",
        errs.len(),
        errs.join("\n")
    );
}

#[test]
fn t_m5_mirror() {
    let (rail, wheel) = profiles();
    let Some((_, dir)) = sets().into_iter().find(|(s, _)| *s == "sweep") else {
        return;
    };
    let cases = load("sweep", &dir.join("n1"));
    let by_key: HashMap<&str, &RefCase> = cases.iter().map(|c| (c.key.as_str(), c)).collect();
    let mut errs = Vec::new();
    let mut pairs = 0;
    for c in cases.iter().filter(|c| c.key.starts_with('R')) {
        let y: f64 = c.key[1..].parse().expect("状态名");
        let lk = format!("L{:.1}", if y == 0.0 { 0.0 } else { -y });
        let Some(l) = by_key.get(lk.as_str()) else {
            continue;
        };
        pairs += 1;
        let r1 = solve_vertical_force(&problem(&rail, &wheel, c), FZ).expect("右轮 N = 1");
        let l1 = solve_vertical_force(&problem(&rail, &wheel, l), FZ).expect("左轮 N = 1");
        if r1.z.to_bits() != l1.z.to_bits() {
            errs.push(format!("{} 与 {lk}: z {} vs {}", c.key, r1.z, l1.z));
        }
        // N = 0 在库的 z 上（两侧逐位相同）
        let r0 = solve_at_position(&problem(&rail, &wheel, c)).expect("右轮 N = 0");
        let l0 = solve_at_position(&problem(&rail, &wheel, l)).expect("左轮 N = 0");
        for (name, a, b) in [
            (
                "N=1",
                &r1.solution.global_forces,
                &l1.solution.global_forces,
            ),
            ("N=0", &r0.global_forces, &l0.global_forces),
        ] {
            let bad: Vec<usize> = (0..24)
                .filter(|&i| a[i].abs().to_bits() != b[i].abs().to_bits())
                .map(|i| i + 1)
                .collect();
            if !bad.is_empty() {
                errs.push(format!(
                    "{} 与 {lk}（{name}）: 总力第 {bad:?} 项绝对值不同",
                    c.key
                ));
            }
        }
    }
    println!("T-M5：镜像 {pairs} 对");
    assert!(pairs > 0, "没有镜像对");
    assert!(
        errs.is_empty(),
        "{} 处不符:\n{}",
        errs.len(),
        errs.join("\n")
    );
}
