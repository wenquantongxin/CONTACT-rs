//! 验收：论文算例 2 的 CONTACT 一侧——Hertz 模式、按接触斑给定法向力、磨耗输出。
//!
//! 参照数据（各文件头有来源说明）：
//! - Hertz 模式：`tools/fortran_ref/gen_hertz_patch_golden.py`，仓库子集 `tests/data/hertz_patch/`，
//!   完整数据用环境变量 `CONTACT_HERTZ_PATCH_DIR` 指定；
//! - 按接触斑给定法向力：`tools/fortran_ref/gen_patch_force_golden.py`，仓库子集
//!   `tests/data/patch_force/{mbench,sep}/`，完整数据用 `CONTACT_PATCH_FORCE_DIR`（其下 mbench、sweep、sep）；
//! - module 1 的新输出：`tests/data/wr_solve/`，完整数据用 `CONTACT_WR_SOLVE_DIR`；
//! - 官方参考：`tests/data/wr_official/`。
//!
//! 判据与容差依据见 `docs/migration/specs/paper_case2_contact.md` 第 4 节及附录。
//! 运行 `cargo test --release --test paper_case2_acceptance -- --nocapture` 查看统计结果。

mod support;

use contact_rs::module3::{
    solve_patch, HertzGeometry, PatchProblem, PatchResult, PotentialContact, SolverCounts, Wear,
};
use contact_rs::normal::{NormalControl, UniformGrid};
use contact_rs::profile::{read_simpack_file, Profile, ProfileOptions};
use contact_rs::tangential::Creepage;
use contact_rs::wheelrail::{
    solve_at_position, solve_at_position_with_patch_forces, solve_vertical_force, Module1Params,
    PatchSolution, SearchParams, Side, TrackParams, WheelRailProblem, WheelsetParams,
    WheelsetState,
};
use std::collections::{BTreeMap, HashMap};
use std::path::{Path, PathBuf};
use support::{exceeds, gap, worst};

const EPS: f64 = 1e-5;
const MU: f64 = 0.3;
const GG: f64 = 82_000.0;
const NU: f64 = 0.28;
const MERGED: [&str; 3] = ["R11", "R5.0", "L-5.0"];

fn repo(parts: &[&str]) -> PathBuf {
    let mut p = PathBuf::from(env!("CARGO_MANIFEST_DIR"));
    for s in parts {
        p.push(s);
    }
    p
}

fn env_or(var: &str, default: &[&str]) -> PathBuf {
    std::env::var(var)
        .map(PathBuf::from)
        .unwrap_or_else(|_| repo(default))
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

    fn has(&self, c: &str) -> bool {
        self.cols.contains_key(c)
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
}

/// 库给出的一个接触斑的场量（库的输出约定，x 最快）。仓库子集只含接触单元，其余为外部、零值。
#[derive(Clone, Default)]
struct RefFields {
    pn: Vec<f64>,
    px: Vec<f64>,
    py: Vec<f64>,
    sx: Vec<f64>,
    sy: Vec<f64>,
    /// 子集中外部单元的 wx、wy 未知，记为 NaN，比较时跳过。
    wx: Vec<f64>,
    wy: Vec<f64>,
    eldiv: Vec<u8>,
    /// 只有完整的 Hertz 数据有 h。
    h: Option<Vec<f64>>,
}

impl RefFields {
    fn new(n: usize, with_h: bool) -> Self {
        Self {
            pn: vec![0.0; n],
            px: vec![0.0; n],
            py: vec![0.0; n],
            sx: vec![0.0; n],
            sy: vec![0.0; n],
            wx: vec![f64::NAN; n],
            wy: vec![f64::NAN; n],
            eldiv: vec![0; n],
            h: with_h.then(|| vec![0.0; n]),
        }
    }

    fn set(&mut self, t: &Table, r: &[String], k: usize) {
        self.pn[k] = t.f(r, "pn");
        self.px[k] = t.f(r, "px");
        self.py[k] = t.f(r, "py");
        self.sx[k] = t.f(r, "sx");
        self.sy[k] = t.f(r, "sy");
        self.wx[k] = t.f(r, "wx");
        self.wy[k] = t.f(r, "wy");
        self.eldiv[k] = t.u(r, "eldiv") as u8;
        if let Some(h) = self.h.as_mut() {
            h[k] = t.f(r, "h");
        }
    }
}

/// 库的标量结果（module 3 单接触斑）。
struct RefScalars {
    pen: f64,
    cf: [f64; 4],
    pmax: f64,
    ptmax: f64,
    areas: [f64; 3],
    counts: [usize; 10],
}

fn scalars(t: &Table, r: &[String]) -> RefScalars {
    RefScalars {
        pen: t.f(r, "pen"),
        cf: [t.f(r, "fn"), t.f(r, "fx"), t.f(r, "fy"), t.f(r, "mz")],
        pmax: t.f(r, "pmax"),
        ptmax: t.f(r, "ptmax"),
        areas: [t.f(r, "carea"), t.f(r, "harea"), t.f(r, "sarea")],
        counts: ["c0", "e0", "c", "e", "itcg", "a0", "s0", "a", "s", "itgs"].map(|n| t.u(r, n)),
    }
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

fn max_abs_diff(a: &[f64], b: &[f64]) -> f64 {
    assert_eq!(a.len(), b.len(), "两列数的长度");
    a.iter()
        .zip(b)
        .filter(|(_, y)| y.is_finite())
        .map(|(x, y)| gap(*x, *y))
        .fold(0.0, worst)
}

fn max_abs(a: &[f64]) -> f64 {
    a.iter()
        .filter(|v| v.is_finite())
        .fold(0.0, |m, v| worst(m, v.abs()))
}

fn rel(a: f64, b: f64) -> f64 {
    (a - b).abs() / b.abs().max(1e-300)
}

/// 打印值末位的半个单位。
fn half_unit(s: &str) -> f64 {
    let t = s.trim().to_ascii_uppercase().replace('D', "E");
    let (mant, exp) = match t.split_once('E') {
        Some((m, e)) => (m.to_string(), e.parse::<i32>().expect("指数")),
        None => (t.clone(), 0),
    };
    let dec = mant.split_once('.').map_or(0, |(_, d)| d.len()) as i32;
    0.5 * 10f64.powi(exp - dec)
}

fn print_ratio(v: f64, s: &str) -> f64 {
    let p: f64 = s.trim().parse().expect("打印值");
    (v - p).abs() / (half_unit(s) + 1e-12 * p.abs())
}

#[derive(Default)]
struct Worst(BTreeMap<&'static str, (f64, f64, String)>);

impl Worst {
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
            println!("  {name:<30} 最大 {v:<12.3e} 判据 {lim:<9.1e} 于 {at}");
        }
    }
}

/// 按第 3 节第 4 条，用库的场量复算磨耗数与两种磨耗密度。
struct WearRef {
    number: f64,
    creep: Vec<f64>,
    slip: Vec<f64>,
    scale_creep: f64,
    scale_slip: f64,
}

fn wear_from_fields(f: &RefFields, mx: usize, my: usize, dx: f64, dy: f64) -> WearRef {
    let mut creep = vec![0.0; my];
    let mut slip = vec![0.0; my];
    let (mut sc, mut ss) = (0.0, 0.0);
    for j in 0..my {
        for i in 0..mx {
            let k = i + mx * j;
            if f.eldiv[k] == 0 {
                continue;
            }
            let (wx, wy) = (f.wx[k], f.wy[k]);
            creep[j] += (f.px[k] * wx + f.py[k] * wy) * dx;
            slip[j] -= (f.px[k] * f.sx[k] + f.py[k] * f.sy[k]) * dx;
            sc += ((f.px[k] * wx).abs() + (f.py[k] * wy).abs()) * dx * dy;
            ss += ((f.px[k] * f.sx[k]).abs() + (f.py[k] * f.sy[k]).abs()) * dx * dy;
        }
    }
    WearRef {
        number: creep.iter().sum::<f64>() * dy,
        creep,
        slip,
        scale_creep: sc,
        scale_slip: ss,
    }
}

/// T-O3：磨耗数与两种密度对库的场量复算值，以及两条恒等式。
#[allow(clippy::too_many_arguments)]
fn check_wear(
    at: &str,
    wear: &Wear,
    frictional_power: f64,
    veloc: f64,
    f: &RefFields,
    grid: (usize, usize, f64, f64),
    yc1: f64,
    w: &mut Worst,
    errs: &mut Vec<String>,
) {
    let (mx, my, dx, dy) = grid;
    let r = wear_from_fields(f, mx, my, dx, dy);
    if wear.creep_density.len() != my || wear.slip_density.len() != my || wear.row_y.len() != my {
        errs.push(format!("{at}: 磨耗密度的行数不是 {my}"));
        return;
    }
    let sc = r.scale_creep.max(1e-300);
    w.check(
        errs,
        "磨耗数（÷尺度）",
        (wear.number - r.number).abs() / sc,
        1e-9,
        at,
    );
    let dc = max_abs_diff(&wear.creep_density, &r.creep) * dy / sc;
    w.check(errs, "蠕滑功密度（÷尺度）", dc, 1e-9, at);
    if r.scale_slip > 0.0 {
        let ds = max_abs_diff(&wear.slip_density, &r.slip) * dy / r.scale_slip;
        w.check(errs, "滑移功密度（÷尺度）", ds, 1e-9, at);
    }
    let sum_c: f64 = wear.creep_density.iter().sum::<f64>() * dy;
    w.check(
        errs,
        "恒等式 Σc·dy = W",
        (sum_c - wear.number).abs() / sc,
        1e-12,
        at,
    );
    let sum_s: f64 = wear.slip_density.iter().sum::<f64>() * dy;
    let target = -frictional_power * 1000.0 / veloc;
    w.check(
        errs,
        "恒等式 Σs·dy = −P·1000/V",
        (sum_s - target).abs() / r.scale_slip.max(sum_s.abs()).max(1e-300),
        1e-12,
        at,
    );
    let dyr = wear
        .row_y
        .iter()
        .enumerate()
        .map(|(j, &y)| (y - (yc1 + j as f64 * dy)).abs())
        .fold(0.0, worst);
    w.check(errs, "行坐标 row_y（mm）", dyr, 1e-12, at);
}

/// T-Z2、T-F1：module 3 单接触斑的结果对库。
#[allow(clippy::too_many_arguments)]
fn compare_patch(
    at: &str,
    p: &PatchResult,
    s: &RefScalars,
    f: &RefFields,
    force_control: bool,
    veloc: f64,
    w: &mut Worst,
    errs: &mut Vec<String>,
) {
    assert_eq!(p.eldiv.len(), f.eldiv.len(), "{at}：单元数");
    let flips = p.eldiv.iter().zip(&f.eldiv).filter(|(a, b)| a != b).count();
    if flips > 0 {
        errs.push(format!("{at}: eldiv 有 {flips} 个单元不同"));
    }
    if counts_array(&p.counts) != s.counts {
        errs.push(format!(
            "{at}: 求解计数 {:?} vs {:?}",
            counts_array(&p.counts),
            s.counts
        ));
    }
    let pm = max_abs(&f.pn).max(1e-300);
    let dp = max_abs_diff(&p.pn, &f.pn)
        .max(max_abs_diff(&p.px, &f.px))
        .max(max_abs_diff(&p.py, &f.py));
    w.check(errs, "pn/px/py ÷ max pn", dp / pm, 1e-11, at);
    let ssc = max_abs(&f.sx).max(max_abs(&f.sy));
    if ssc > 0.0 {
        let ds = max_abs_diff(&p.sx, &f.sx).max(max_abs_diff(&p.sy, &f.sy));
        w.check(errs, "sx/sy ÷ max|s|", ds / ssc, 1e-10, at);
    }
    if force_control {
        w.check(errs, "pen（相对，给定力）", rel(p.pen, s.pen), 1e-11, at);
    } else {
        w.check(
            errs,
            "fn（相对，给定压入量）",
            rel(p.contact_forces[0], s.cf[0]),
            1e-11,
            at,
        );
    }
    let fnr = s.cf[0].abs().max(1e-300);
    for (i, name) in ["tx ÷ fn", "ty ÷ fn", "mz ÷ (fn·10 mm)"]
        .into_iter()
        .enumerate()
    {
        let scale = if i == 2 { 10.0 * fnr } else { fnr };
        w.check(
            errs,
            name,
            (p.contact_forces[i + 1] - s.cf[i + 1]).abs() / scale,
            1e-11,
            at,
        );
    }
    w.check(errs, "pmax（相对）", rel(p.pmax, s.pmax), 1e-11, at);
    w.check(errs, "ptmax（相对）", rel(p.ptmax, s.ptmax), 1e-11, at);
    for i in 0..3 {
        if exceeds(gap(p.areas[i], s.areas[i]), 1e-14 * s.areas[i].abs()) {
            errs.push(format!("{at}: 面积 {i} {} vs {}", p.areas[i], s.areas[i]));
        }
    }
    let dw = max_abs_diff(&p.wx, &f.wx).max(max_abs_diff(&p.wy, &f.wy));
    w.check(errs, "wx/wy（module 3）", dw, 1e-14, at);
    check_wear(
        at,
        &p.wear,
        p.frictional_power,
        veloc,
        f,
        (p.grid.mx, p.grid.my, p.grid.dx, p.grid.dy),
        p.yc1,
        w,
        errs,
    );
}

fn creep(t: &Table, r: &[String]) -> Creepage {
    Creepage {
        cksi: t.f(r, "cksi"),
        ceta: t.f(r, "ceta"),
        cphi: t.f(r, "cphi"),
    }
}

#[test]
fn t_z_hertz_mode() {
    let dir = env_or("CONTACT_HERTZ_PATCH_DIR", &["tests", "data", "hertz_patch"]);
    let ct = Table::read(&dir, "cases.csv");
    let ft = Table::read(&dir, "fields.csv");
    let with_h = ft.has("h");
    let mut fields: HashMap<usize, RefFields> = HashMap::new();
    let sizes: HashMap<usize, usize> = ct
        .rows
        .iter()
        .map(|r| (ct.u(r, "case"), ct.u(r, "mx") * ct.u(r, "my")))
        .collect();
    let mxs: HashMap<usize, usize> = ct
        .rows
        .iter()
        .map(|r| (ct.u(r, "case"), ct.u(r, "mx")))
        .collect();
    for r in &ft.rows {
        let c = ft.u(r, "case");
        let e = fields
            .entry(c)
            .or_insert_with(|| RefFields::new(sizes[&c], with_h));
        let k = ft.u(r, "ix") + mxs[&c] * ft.u(r, "iy");
        e.set(&ft, r, k);
    }
    let mut w = Worst::default();
    let mut errs = Vec::new();
    for r in &ct.rows {
        let case = ct.u(r, "case");
        let at = format!("hertz/{case}:{}", ct.s(r, "tag"));
        assert_eq!(ct.i(r, "ierror"), 0, "{at}: 库的 ierror");
        let (x, y) = (ct.f(r, "p3"), ct.f(r, "p4"));
        let geometry = match ct.i(r, "ipotcn") {
            -1 => HertzGeometry::Curvatures { a1: x, b1: y },
            -2 => HertzGeometry::Ellipticity { a1: x, aob: y },
            -3 => HertzGeometry::SemiAxes { aa: x, bb: y },
            v => panic!("{at}: ipotcn {v}"),
        };
        let force = ct.u(r, "norm") == 1;
        let value = ct.f(r, "value");
        let veloc = ct.f(r, "veloc");
        let prob = PatchProblem {
            potential: PotentialContact::Hertz {
                geometry,
                mx: ct.f(r, "p1") as usize,
                my: ct.f(r, "p2") as usize,
                scale: ct.f(r, "p5"),
            },
            control: if force {
                NormalControl::Force(value)
            } else {
                NormalControl::Penetration(value)
            },
            creepage: creep(&ct, r),
            veloc,
            chi: ct.f(r, "chi"),
            shear_modulus: GG,
            poisson: NU,
            fstat: MU,
            fkin: MU,
            // 上游样例（fastsim1、caddon1）用自己的求解参数
            maxgs: ct.u(r, "maxgs"),
            maxin: ct.u(r, "maxin"),
            maxout: 1,
            eps: ct.f(r, "eps"),
        };
        let p = solve_patch(&prob).unwrap_or_else(|e| panic!("{at}: 求解失败 {e:?}"));
        // T-Z1：网格与 Hertz 量
        if (p.grid.mx, p.grid.my) != (ct.u(r, "mx"), ct.u(r, "my")) {
            errs.push(format!("{at}: 网格 {}x{}", p.grid.mx, p.grid.my));
            continue;
        }
        let dg = [
            rel(p.xc1, ct.f(r, "xc1")),
            rel(p.yc1, ct.f(r, "yc1")),
            rel(p.grid.dx, ct.f(r, "dx")),
            rel(p.grid.dy, ct.f(r, "dy")),
        ]
        .into_iter()
        .fold(0.0, worst);
        w.check(&mut errs, "网格 xc1/yc1/dx/dy（相对）", dg, 1e-14, &at);
        let hz = p.hertz.as_ref().expect("Hertz 量");
        let dh = [
            rel(hz.a1, ct.f(r, "hz_a1")),
            rel(hz.b1, ct.f(r, "hz_b1")),
            rel(hz.aa, ct.f(r, "hz_aa")),
            rel(hz.bb, ct.f(r, "hz_bb")),
            rel(hz.rho, ct.f(r, "hz_rho")),
            rel(hz.cp, ct.f(r, "hz_cp")),
            rel(hz.aob, ct.f(r, "hz_aob")),
        ]
        .into_iter()
        .fold(0.0, worst);
        w.check(&mut errs, "Hertz 量（相对）", dh, 1e-13, &at);
        let f = &fields[&case];
        if let Some(h) = &f.h {
            let d = max_abs_diff(&p.h, h) / max_abs(h).max(1e-300);
            w.check(&mut errs, "h ÷ max h", d, 1e-14, &at);
        }
        compare_patch(
            &at,
            &p,
            &scalars(&ct, r),
            f,
            force,
            veloc,
            &mut w,
            &mut errs,
        );
    }
    w.print(&format!("T-Z：Hertz 模式 {} 个算例", ct.rows.len()));
    assert!(
        errs.is_empty(),
        "{} 处不符:\n{}",
        errs.len(),
        errs.join("\n")
    );
}

/// 按接触斑给定法向力的一组参照：(数据组, 状态, 接触斑号, 系数) → (标量, 场量)。
type ForceKey = (String, String, usize, String);

struct ForceData {
    /// 每个键的标量结果、场量与库的 module 1 接触斑参数行（n0/patches.csv）。
    cases: Vec<(ForceKey, RefScalars, RefFields, f64)>,
    /// (数据组, 状态, 接触斑号) → 库的 h（全部单元）。
    h: HashMap<(String, String, usize), Vec<f64>>,
}

fn force_sets() -> Vec<(&'static str, PathBuf)> {
    let root = env_or("CONTACT_PATCH_FORCE_DIR", &["tests", "data", "patch_force"]);
    ["mbench", "sweep", "sep"]
        .into_iter()
        .map(|s| (s, root.join(s)))
        .filter(|(_, d)| d.join("cases.csv").exists())
        .collect()
}

fn solve_sets() -> Vec<(&'static str, PathBuf)> {
    let root = env_or("CONTACT_WR_SOLVE_DIR", &["tests", "data", "wr_solve"]);
    ["mbench", "sweep", "sep"]
        .into_iter()
        .map(|s| (s, root.join(s)))
        .filter(|(_, d)| d.join("n0").join("states.csv").exists())
        .collect()
}

fn load_force(set: &str, dir: &Path, n0: &Table) -> ForceData {
    let ct = Table::read(dir, "cases.csv");
    let ft = Table::read(dir, "fields.csv");
    let ht = Table::read(dir, "h.csv");
    let mut grid: HashMap<(String, usize), (usize, usize)> = HashMap::new();
    for r in &n0.rows {
        grid.insert(
            (n0.s(r, "state").to_string(), n0.u(r, "icp")),
            (n0.u(r, "mx"), n0.u(r, "my")),
        );
    }
    let mut h: HashMap<(String, String, usize), Vec<f64>> = HashMap::new();
    for r in &ht.rows {
        let (st, icp) = (ht.s(r, "state").to_string(), ht.u(r, "icp"));
        let (mx, my) = grid[&(st.clone(), icp)];
        let v = h
            .entry((set.to_string(), st, icp))
            .or_insert_with(|| vec![f64::NAN; mx * my]);
        v[ht.u(r, "ix") + mx * ht.u(r, "iy")] = ht.f(r, "h");
    }
    let mut fields: HashMap<ForceKey, RefFields> = HashMap::new();
    for r in &ft.rows {
        let (st, icp) = (ft.s(r, "state").to_string(), ft.u(r, "icp"));
        let (mx, my) = grid[&(st.clone(), icp)];
        let key = (set.to_string(), st, icp, ft.s(r, "factor").to_string());
        let e = fields
            .entry(key)
            .or_insert_with(|| RefFields::new(mx * my, false));
        e.set(&ft, r, ft.u(r, "ix") + mx * ft.u(r, "iy"));
    }
    let cases = ct
        .rows
        .iter()
        .map(|r| {
            let (st, icp) = (ct.s(r, "state").to_string(), ct.u(r, "icp"));
            let (mx, my) = grid[&(st.clone(), icp)];
            let key = (set.to_string(), st, icp, ct.s(r, "factor").to_string());
            assert_eq!(ct.i(r, "ierror"), 0, "{key:?}: 库的 ierror");
            let f = fields
                .remove(&key)
                .unwrap_or_else(|| RefFields::new(mx * my, false));
            (key, scalars(&ct, r), f, ct.f(r, "fn_target"))
        })
        .collect();
    ForceData { cases, h }
}

#[test]
fn t_f1_module3_grid_force() {
    let mut w = Worst::default();
    let mut errs = Vec::new();
    let mut n = 0;
    let solve: HashMap<&str, PathBuf> = solve_sets().into_iter().collect();
    for (set, dir) in force_sets() {
        let Some(sdir) = solve.get(set) else {
            continue;
        };
        let n0 = Table::read(&sdir.join("n0"), "patches.csv");
        let data = load_force(set, &dir, &n0);
        let prow: HashMap<(String, usize), &Vec<String>> = n0
            .rows
            .iter()
            .map(|r| ((n0.s(r, "state").to_string(), n0.u(r, "icp")), r))
            .collect();
        for ((_, st, icp, factor), s, f, target) in &data.cases {
            let at = format!("{set}/{st}#{icp} ×{factor}");
            let p = prow[&(st.clone(), *icp)];
            let h = &data.h[&(set.to_string(), st.clone(), *icp)];
            let veloc = n0.f(p, "veloc");
            let prob = PatchProblem {
                potential: PotentialContact::Grid {
                    grid: UniformGrid {
                        mx: n0.u(p, "mx"),
                        my: n0.u(p, "my"),
                        dx: n0.f(p, "dx"),
                        dy: n0.f(p, "dy"),
                    },
                    xc1: n0.f(p, "xc1"),
                    yc1: n0.f(p, "yc1"),
                    h,
                },
                control: NormalControl::Force(*target),
                creepage: creep(&n0, p),
                veloc,
                chi: n0.f(p, "chi"),
                shear_modulus: GG,
                poisson: NU,
                fstat: MU,
                fkin: MU,
                maxgs: 999,
                maxin: 100,
                maxout: 1,
                eps: EPS,
            };
            let res = solve_patch(&prob).unwrap_or_else(|e| panic!("{at}: 求解失败 {e:?}"));
            compare_patch(&at, &res, s, f, true, veloc, &mut w, &mut errs);
            n += 1;
        }
    }
    w.print(&format!("T-F1：module 3 显式网格、给定法向力，{n} 次"));
    assert!(n > 0, "没有参照数据");
    assert!(
        errs.is_empty(),
        "{} 处不符:\n{}",
        errs.len(),
        errs.join("\n")
    );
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
        poisson: NU,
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

/// states.csv 中的一个状态。
struct StateRow {
    key: String,
    side: Side,
    state: WheelsetState,
    search: SearchParams,
}

fn states(dir: &Path) -> Vec<StateRow> {
    let st = Table::read(dir, "states.csv");
    st.rows
        .iter()
        .map(|r| StateRow {
            key: st.s(r, "state").to_string(),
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
        })
        .collect()
}

fn problem<'a>(rail: &'a Profile, wheel: &'a Profile, s: &StateRow) -> WheelRailProblem<'a> {
    WheelRailProblem {
        side: s.side,
        rail,
        wheel,
        track: track(),
        wheelset: wheelset(),
        state: s.state,
        search: s.search,
        params: params(),
    }
}

#[test]
fn t_f2_module1_patch_forces() {
    let (rail, wheel) = profiles();
    let mut w = Worst::default();
    let mut errs = Vec::new();
    let mut n = 0;
    let solve: HashMap<&str, PathBuf> = solve_sets().into_iter().collect();
    for (set, dir) in force_sets() {
        let Some(sdir) = solve.get(set) else {
            continue;
        };
        let n0 = Table::read(&sdir.join("n0"), "patches.csv");
        let data = load_force(set, &dir, &n0);
        let rows = states(&sdir.join("n0"));
        // 状态 × 系数 → 各接触斑（按编号）的参照
        type PatchRef<'a> = (usize, &'a RefScalars, &'a RefFields, f64);
        let mut by_state: BTreeMap<(String, String), Vec<PatchRef>> = BTreeMap::new();
        for ((_, st, icp, factor), s, f, target) in &data.cases {
            by_state
                .entry((st.clone(), factor.clone()))
                .or_default()
                .push((*icp, s, f, *target));
        }
        for ((st, factor), mut refs) in by_state {
            refs.sort_by_key(|r| r.0);
            let at = format!("{set}/{st} ×{factor}");
            let srow = rows.iter().find(|r| r.key == st).expect("状态");
            let forces: Vec<f64> = refs.iter().map(|r| r.3).collect();
            let sol = solve_at_position_with_patch_forces(&problem(&rail, &wheel, srow), &forces)
                .unwrap_or_else(|e| panic!("{at}: 求解失败 {e:?}"));
            if sol.patches.len() != refs.len() {
                errs.push(format!(
                    "{at}: 接触斑数 {} vs {}",
                    sol.patches.len(),
                    refs.len()
                ));
                continue;
            }
            for (p, (icp, s, f, _)) in sol.patches.iter().zip(&refs) {
                let at = format!("{at}#{icp}");
                compare_module1_patch(&at, p, s, f, &mut w, &mut errs);
                n += 1;
            }
        }
        // 合并斑：库无参照，改查自洽（给定 module 1 在 N = 0 时的法向力，应回到几何压入量与 N = 0 的解）
        for srow in rows.iter().filter(|r| MERGED.contains(&r.key.as_str())) {
            let at = format!("{set}/{} 合并斑自洽", srow.key);
            let pos = solve_at_position(&problem(&rail, &wheel, srow)).expect("N = 0");
            let forces: Vec<f64> = pos.patches.iter().map(|p| p.contact_forces[0]).collect();
            let sol = solve_at_position_with_patch_forces(&problem(&rail, &wheel, srow), &forces)
                .unwrap_or_else(|e| panic!("{at}: 求解失败 {e:?}"));
            for (a, b) in sol.patches.iter().zip(&pos.patches) {
                w.check(
                    &mut errs,
                    "合并斑 approach（÷pen）",
                    (a.approach - b.geometry.pen).abs() / b.geometry.pen.abs(),
                    1e-4,
                    &at,
                );
                let pm = max_abs(&b.pn).max(1e-300);
                w.check(
                    &mut errs,
                    "合并斑 pn（÷pmax）",
                    max_abs_diff(&a.pn, &b.pn) / pm,
                    1e-4,
                    &at,
                );
            }
        }
    }
    w.print(&format!(
        "T-F2：module 1 按接触斑给定法向力，{n} 个接触斑解"
    ));
    assert!(n > 0, "没有参照数据");
    assert!(
        errs.is_empty(),
        "{} 处不符:\n{}",
        errs.len(),
        errs.join("\n")
    );
}

/// T-F2：module 1 的一个接触斑（Rust 几何）对库 module 3 的解。
fn compare_module1_patch(
    at: &str,
    p: &PatchSolution,
    s: &RefScalars,
    f: &RefFields,
    w: &mut Worst,
    errs: &mut Vec<String>,
) {
    assert_eq!(p.eldiv.len(), f.eldiv.len(), "{at}：单元数");
    let flips = p.eldiv.iter().zip(&f.eldiv).filter(|(a, b)| a != b).count();
    if flips > 0 {
        errs.push(format!("{at}: eldiv 有 {flips} 个单元不同"));
    }
    if counts_array(&p.counts) != s.counts {
        errs.push(format!(
            "{at}: 求解计数 {:?} vs {:?}",
            counts_array(&p.counts),
            s.counts
        ));
    }
    let pm = max_abs(&f.pn).max(1e-300);
    let dp = max_abs_diff(&p.pn, &f.pn)
        .max(max_abs_diff(&p.px, &f.px))
        .max(max_abs_diff(&p.py, &f.py));
    w.check(errs, "pn/px/py ÷ max pn", dp / pm, 1e-9, at);
    w.check(errs, "approach（相对）", rel(p.approach, s.pen), 1e-9, at);
    let fnr = s.cf[0].abs().max(1e-300);
    for i in 0..3 {
        w.check(
            errs,
            "接触力 ÷ fn",
            (p.contact_forces[i] - s.cf[i]).abs() / fnr,
            1e-9,
            at,
        );
    }
    w.check(
        errs,
        "mz ÷ (fn·10 mm)",
        (p.contact_forces[3] - s.cf[3]).abs() / (10.0 * fnr),
        1e-9,
        at,
    );
    w.check(
        errs,
        "pmax/ptmax（相对）",
        worst(rel(p.pmax, s.pmax), rel(p.ptmax, s.ptmax)),
        1e-9,
        at,
    );
    let dw = max_abs_diff(&p.wx, &f.wx).max(max_abs_diff(&p.wy, &f.wy));
    w.check(errs, "wx/wy（module 1）", dw, 1e-12, at);
    let fr = &p.patch.frame;
    check_wear(
        at,
        &p.wear,
        p.frictional_power,
        p.geometry.veloc,
        f,
        (fr.mx, fr.my, fr.dx, fr.dy),
        fr.yc1,
        w,
        errs,
    );
}

/// module 1 的 N = 0、N = 1 数据中一个接触斑的场量与标量。
fn load_module1(dir: &Path) -> HashMap<(String, usize), (RefFields, f64, f64)> {
    let pt = Table::read(dir, "patches.csv");
    let ft = Table::read(dir, "fields.csv");
    let mut size: HashMap<(String, usize), usize> = HashMap::new();
    let mut out: HashMap<(String, usize), (RefFields, f64, f64)> = HashMap::new();
    for r in &pt.rows {
        let key = (pt.s(r, "state").to_string(), pt.u(r, "icp"));
        let (mx, my) = (pt.u(r, "mx"), pt.u(r, "my"));
        size.insert(key.clone(), mx);
        out.insert(
            key,
            (
                RefFields::new(mx * my, false),
                pt.f(r, "ptmax"),
                pt.f(r, "pmax"),
            ),
        );
    }
    for r in &ft.rows {
        let key = (ft.s(r, "state").to_string(), ft.u(r, "icp"));
        let mx = size[&key];
        let k = ft.u(r, "ix") + mx * ft.u(r, "iy");
        out.get_mut(&key).expect("接触斑").0.set(&ft, r, k);
    }
    out
}

#[test]
fn t_o_module1_outputs() {
    let (rail, wheel) = profiles();
    let mut w = Worst::default();
    let mut errs = Vec::new();
    let mut n = 0;
    for (set, dir) in solve_sets() {
        for mode in ["n0", "n1"] {
            let d = dir.join(mode);
            let refs = load_module1(&d);
            for s in states(&d) {
                let prob = problem(&rail, &wheel, &s);
                let sol = if mode == "n0" {
                    solve_at_position(&prob).expect("N = 0")
                } else {
                    solve_vertical_force(&prob, 10_000.0)
                        .expect("N = 1")
                        .solution
                };
                for (k, p) in sol.patches.iter().enumerate() {
                    let at = format!("{set}/{mode}/{}#{}", s.key, k + 1);
                    let Some((f, ptmax, _pmax)) = refs.get(&(s.key.clone(), k + 1)) else {
                        errs.push(format!("{at}: 库没有这个接触斑"));
                        continue;
                    };
                    if p.approach != p.geometry.pen {
                        errs.push(format!("{at}: 给定位置时 approach 应等于 geometry.pen"));
                    }
                    let dw = max_abs_diff(&p.wx, &f.wx).max(max_abs_diff(&p.wy, &f.wy));
                    w.check(&mut errs, "wx/wy（module 1）", dw, 1e-12, &at);
                    w.check(&mut errs, "ptmax（相对）", rel(p.ptmax, *ptmax), 1e-9, &at);
                    let fr = &p.patch.frame;
                    check_wear(
                        &at,
                        &p.wear,
                        p.frictional_power,
                        p.geometry.veloc,
                        f,
                        (fr.mx, fr.my, fr.dx, fr.dy),
                        fr.yc1,
                        &mut w,
                        &mut errs,
                    );
                    n += 1;
                }
            }
        }
    }
    w.print(&format!("T-O1–O3：module 1 的新输出，{n} 个接触斑解"));
    assert!(n > 0, "没有参照数据");
    assert!(
        errs.is_empty(),
        "{} 处不符:\n{}",
        errs.len(),
        errs.join("\n")
    );
}

#[test]
fn t_o4_official_frictional_power() {
    let (rail, wheel) = profiles();
    let dir = repo(&["tests", "data", "wr_official"]);
    let op = Table::read(&dir, "official_patches.csv");
    let Some((_, sdir)) = solve_sets().into_iter().find(|(s, _)| *s == "mbench") else {
        return;
    };
    let st = Table::read(&sdir.join("n1"), "states.csv");
    let mut w = Worst::default();
    let mut errs = Vec::new();
    let rows = states(&sdir.join("n1"));
    for s in &rows {
        let r = st
            .rows
            .iter()
            .find(|r| st.s(r, "state") == s.key)
            .expect("状态");
        let side = if matches!(s.side, Side::Left) {
            "left"
        } else {
            "right"
        };
        let case = st.s(r, "step");
        let sol = solve_vertical_force(&problem(&rail, &wheel, s), 10_000.0).expect("N = 1");
        for (k, p) in sol.solution.patches.iter().enumerate() {
            let o = op
                .rows
                .iter()
                .find(|o| {
                    op.s(o, "side") == side && op.s(o, "case") == case && op.u(o, "icp") == k + 1
                })
                .expect("官方接触斑");
            let fr = &p.patch.frame;
            let work: f64 = p.wear.slip_density.iter().sum::<f64>() * fr.dy;
            let power = -work * p.geometry.veloc / 1000.0;
            w.check(
                &mut errs,
                "摩擦功率（÷末位半单位）",
                print_ratio(power, op.s(o, "frpow")),
                1.0,
                &format!("{} #{}", s.key, k + 1),
            );
        }
    }
    w.print(&format!("T-O4：官方算例 {} 个工况", rows.len()));
    assert!(
        errs.is_empty(),
        "{} 处不符:\n{}",
        errs.len(),
        errs.join("\n")
    );
}
