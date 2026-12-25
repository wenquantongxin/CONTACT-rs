//! 稳态滚动（SteadyGS，T=3）验收：对照 Fortran 库基线，并做不依赖 Fortran 的独立检查。
//!
//! 数据来源：`tests/data/rolling/*.csv`，由 `tools/fortran_ref/gen_roll_golden.py`
//! 通过 CONTACT 库接口生成。每个算例两次运行：r1（eps = 1e-8）和 r2（eps = 1e-12）。
//!
//! 判据与容差依据见 `docs/migration/specs/steady_rolling.md` 第 6 节。
//! 运行 `cargo test --release --test rolling_acceptance -- --nocapture` 查看统计结果。

mod support;

use contact_rs::influence::{
    elastic_piecewise_constant, Convolution, ElasticParams, GridSpec, InfluenceMatrix,
};
use contact_rs::normal::{
    solve_normal, NormalControl, NormalProblem, Preconditioner, SolverParams, UniformGrid,
};
use contact_rs::tangential::{
    solve_steady_rolling, solve_steady_rolling_from, Creepage, ElementState, SteadyRollingProblem,
    SteadyRollingSolverParams, TangentialError, TangentialSolution,
};
use std::collections::HashMap;
use std::path::PathBuf;
use support::{assert_full, check_warm_started_sliding, difference, exceeds, gap, largest, worst};

const EPS: f64 = f64::EPSILON;

struct Table {
    cols: HashMap<String, usize>,
    rows: Vec<Vec<String>>,
}

impl Table {
    fn read(name: &str) -> Table {
        let path: PathBuf = [env!("CARGO_MANIFEST_DIR"), "tests", "data", "rolling", name]
            .iter()
            .collect();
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
        self.s(r, c).parse().expect("整数列")
    }
}

struct Problem {
    a1: f64,
    b1: f64,
    mx: usize,
    my: usize,
    dx: f64,
    dy: f64,
    x0: f64,
    y0: f64,
    ga: f64,
    nu: f64,
    ak: f64,
    fn_: f64,
}

struct Case {
    name: String,
    problem: String,
    normal: String,
    mu: f64,
    creep: Creepage,
    chi: f64,
    maxgs: usize,
    maxin: usize,
}

struct RunResult {
    eps: f64,
    fn_: f64,
    fx: f64,
    fy: f64,
    mz: f64,
    nhist: usize,
    ittang: usize,
    nadh: usize,
    nslip: usize,
    convexgs: bool,
    reference: Option<(String, f64)>,
}

#[derive(Clone, Copy)]
struct FieldRow {
    i: usize,
    el: u8,
    px: f64,
    py: f64,
    sx: f64,
    sy: f64,
}

#[derive(Clone, Copy)]
struct HistRow {
    itgs: usize,
    nadh: usize,
    nslip: usize,
    dif: f64,
    difid: f64,
}

struct Data {
    problems: HashMap<String, Problem>,
    cases: Vec<Case>,
    results: HashMap<(String, String), RunResult>,
    normal: HashMap<(String, String), Vec<(usize, f64)>>,
    fields: HashMap<(String, String), Vec<FieldRow>>,
    history: HashMap<(String, String), Vec<HistRow>>,
}

fn key(a: &str, b: &str) -> (String, String) {
    (a.to_string(), b.to_string())
}

fn load() -> Data {
    let t = Table::read("problems.csv");
    let mut problems = HashMap::new();
    for r in &t.rows {
        problems.insert(
            t.s(r, "problem").to_string(),
            Problem {
                a1: t.f(r, "a1"),
                b1: t.f(r, "b1"),
                mx: t.u(r, "mx"),
                my: t.u(r, "my"),
                dx: t.f(r, "dx"),
                dy: t.f(r, "dy"),
                x0: t.f(r, "x0"),
                y0: t.f(r, "y0"),
                ga: t.f(r, "ga"),
                nu: t.f(r, "nu"),
                ak: t.f(r, "ak"),
                fn_: t.f(r, "fn"),
            },
        );
    }
    let t = Table::read("cases.csv");
    let cases: Vec<Case> = t
        .rows
        .iter()
        .map(|r| Case {
            name: t.s(r, "case").to_string(),
            problem: t.s(r, "problem").to_string(),
            normal: t.s(r, "normal").to_string(),
            mu: t.f(r, "mu"),
            creep: Creepage {
                cksi: t.f(r, "cksi"),
                ceta: t.f(r, "ceta"),
                cphi: t.f(r, "cphi"),
            },
            chi: t.f(r, "chi"),
            maxgs: t.u(r, "maxgs"),
            maxin: t.u(r, "maxin"),
        })
        .collect();
    let t = Table::read("results.csv");
    let mut results = HashMap::new();
    for r in &t.rows {
        let kind = t.s(r, "ref");
        results.insert(
            key(t.s(r, "case"), t.s(r, "run")),
            RunResult {
                eps: t.f(r, "eps"),
                fn_: t.f(r, "fn"),
                fx: t.f(r, "fx"),
                fy: t.f(r, "fy"),
                mz: t.f(r, "mz"),
                nhist: t.u(r, "nhist"),
                ittang: t.u(r, "ittang"),
                nadh: t.u(r, "nadh"),
                nslip: t.u(r, "nslip"),
                convexgs: t.s(r, "convexgs") == "1",
                reference: (!kind.is_empty()).then(|| (kind.to_string(), t.f(r, "refval"))),
            },
        );
    }
    let mx_of_normal = |k: &str| problems[k.split("_maxgs").next().unwrap()].mx;
    let mut normal: HashMap<(String, String), Vec<(usize, f64)>> = HashMap::new();
    let t = Table::read("normal_fields.csv");
    for r in &t.rows {
        let k = t.s(r, "problem");
        let mx = mx_of_normal(k);
        normal
            .entry(key(k, t.s(r, "run")))
            .or_default()
            .push((t.u(r, "ix") + mx * t.u(r, "iy"), t.f(r, "pn")));
    }
    let case_problem: HashMap<&str, &str> = cases
        .iter()
        .map(|c| (c.name.as_str(), c.problem.as_str()))
        .collect();
    let mut fields: HashMap<(String, String), Vec<FieldRow>> = HashMap::new();
    let t = Table::read("fields.csv");
    for r in &t.rows {
        let c = t.s(r, "case");
        let mx = problems[case_problem[c]].mx;
        fields
            .entry(key(c, t.s(r, "run")))
            .or_default()
            .push(FieldRow {
                i: t.u(r, "ix") + mx * t.u(r, "iy"),
                el: t.u(r, "el") as u8,
                px: t.f(r, "px"),
                py: t.f(r, "py"),
                sx: t.f(r, "sx"),
                sy: t.f(r, "sy"),
            });
    }
    let mut history: HashMap<(String, String), Vec<HistRow>> = HashMap::new();
    let t = Table::read("history.csv");
    for r in &t.rows {
        history
            .entry(key(t.s(r, "case"), t.s(r, "run")))
            .or_default()
            .push(HistRow {
                itgs: t.u(r, "itgs"),
                nadh: t.u(r, "nadh"),
                nslip: t.u(r, "nslip"),
                dif: t.f(r, "dif"),
                difid: t.f(r, "difid"),
            });
    }
    Data {
        problems,
        cases,
        results,
        normal,
        fields,
        history,
    }
}

fn grid(p: &Problem) -> UniformGrid {
    UniformGrid {
        mx: p.mx,
        my: p.my,
        dx: p.dx,
        dy: p.dy,
    }
}

fn influence_with(p: &Problem, ak: f64) -> InfluenceMatrix {
    elastic_piecewise_constant(
        ElasticParams { ak, nu: p.nu },
        GridSpec {
            mx: p.mx,
            my: p.my,
            dx: p.dx,
            dy: p.dy,
            xshift: 0.0,
            yshift: 0.0,
        },
    )
    .expect("影响系数")
}

fn influence(p: &Problem) -> InfluenceMatrix {
    influence_with(p, p.ak)
}

fn build_h(p: &Problem) -> Vec<f64> {
    let mut h = Vec::with_capacity(p.mx * p.my);
    for iy in 0..p.my {
        let y = p.y0 + iy as f64 * p.dy;
        for ix in 0..p.mx {
            let x = p.x0 + ix as f64 * p.dx;
            h.push(p.a1 * x * x + p.b1 * y * y);
        }
    }
    h
}

fn fortran_normal(d: &Data, c: &Case, run: &str, n: usize) -> Option<(Vec<f64>, Vec<bool>)> {
    let rows = d.normal.get(&key(&c.normal, run))?;
    let mut pn = vec![0.0; n];
    let mut con = vec![false; n];
    for &(i, v) in rows {
        pn[i] = v;
        con[i] = true;
    }
    Some((pn, con))
}

fn rust_normal(p: &Problem, c: &Case, cf: &InfluenceMatrix, eps: f64) -> (Vec<f64>, Vec<bool>) {
    let h = build_h(p);
    let s = solve_normal(&NormalProblem {
        grid: grid(p),
        h: &h,
        influence: cf,
        shear_modulus: p.ga,
        control: NormalControl::Force(p.fn_),
        solver: SolverParams {
            maxcg: c.maxgs,
            eps,
            preconditioner: Preconditioner::Fft,
            convolution: Convolution::Fft,
        },
        initial: None,
    })
    .expect("法向求解");
    (s.pressure, s.in_contact)
}

fn problem<'a>(
    p: &'a Problem,
    c: &Case,
    cf: &'a InfluenceMatrix,
    pn: &'a [f64],
    con: &'a [bool],
    eps: f64,
) -> SteadyRollingProblem<'a> {
    SteadyRollingProblem {
        grid: grid(p),
        x0: p.x0,
        y0: p.y0,
        influence: cf,
        shear_modulus: p.ga,
        normal_pressure: pn,
        in_contact: con,
        friction: c.mu,
        creepage: c.creep,
        chi: c.chi,
        solver: SteadyRollingSolverParams {
            maxgs: c.maxgs,
            maxin: c.maxin,
            eps,
        },
    }
}

fn solve(
    p: &Problem,
    c: &Case,
    cf: &InfluenceMatrix,
    pn: &[f64],
    con: &[bool],
    eps: f64,
) -> TangentialSolution {
    let sol = solve_steady_rolling(&problem(p, c, cf, pn, con, eps))
        .unwrap_or_else(|e| panic!("{}: solve_steady_rolling 失败: {e}", c.name));
    assert_full(&sol, p.mx * p.my);
    sol
}

fn state_code(s: ElementState) -> u8 {
    match s {
        ElementState::Exterior => 0,
        ElementState::Adhesion => 1,
        ElementState::Slip => 2,
    }
}

/// 测试内独立按 dp 定义计算的相对滑移 s/dq：s = W + (1/G)·Σ cs(i−j)·dp_j，
/// dp_j = p_j − p_{j+ixinc}（前缘列取 p_j），W 按规格 3.3 节。
fn slip_field(
    p: &Problem,
    c: &Case,
    cf: &InfluenceMatrix,
    con: &[bool],
    px: &[f64],
    py: &[f64],
) -> (Vec<f64>, Vec<f64>) {
    let (mx, my) = (p.mx, p.my);
    let n = mx * my;
    let (ixinc, ixend): (isize, usize) = if (c.chi - std::f64::consts::PI).abs() < 0.01 {
        (-1, 0)
    } else {
        (1, mx - 1)
    };
    let mut dp = vec![[0.0; 2]; n];
    for iy in 0..my {
        for ix in 0..mx {
            let i = ix + mx * iy;
            dp[i] = if ix == ixend {
                [px[i], py[i]]
            } else {
                let j = (ix as isize + ixinc) as usize + mx * iy;
                [px[i] - px[j], py[i] - py[j]]
            };
        }
    }
    let dq = p.dx;
    let xofs = c.chi.cos() * dq * (1.0 / 6.0);
    let yofs = c.chi.sin() * dq * (1.0 / 6.0);
    let (mut sx, mut sy) = (vec![0.0; n], vec![0.0; n]);
    for i in (0..n).filter(|&i| con[i]) {
        let (ix, iy) = ((i % mx) as isize, (i / mx) as isize);
        let x = p.x0 + (ix as f64) * p.dx + xofs;
        let y = p.y0 + (iy as f64) * p.dy + yofs;
        let (mut ux, mut uy) = (0.0, 0.0);
        for (j, d) in dp.iter().enumerate() {
            if d[0] == 0.0 && d[1] == 0.0 {
                continue;
            }
            let (ddx, ddy) = (ix - (j % mx) as isize, iy - (j / mx) as isize);
            ux += cf.get(ddx, ddy, 1, 1) * d[0] + cf.get(ddx, ddy, 1, 2) * d[1];
            uy += cf.get(ddx, ddy, 2, 1) * d[0] + cf.get(ddx, ddy, 2, 2) * d[1];
        }
        sx[i] = ((-y) * c.creep.cphi + c.creep.cksi) + ux / p.ga / dq;
        sy[i] = (x * c.creep.cphi + c.creep.ceta) + uy / p.ga / dq;
    }
    (sx, sy)
}

fn rigid_max(p: &Problem, c: &Case, con: &[bool]) -> f64 {
    let mut w: f64 = 0.0;
    for i in (0..p.mx * p.my).filter(|&i| con[i]) {
        let x = p.x0 + ((i % p.mx) as f64) * p.dx;
        let y = p.y0 + ((i / p.mx) as f64) * p.dy;
        w = w.max(((-y) * c.creep.cphi + c.creep.cksi).abs());
        w = w.max((x * c.creep.cphi + c.creep.ceta).abs());
    }
    w
}

/// (滑移区 max(1+cos(q,s))，粘着区 max|s|，滑移区 max||q|−μp|/(μp)，粘着区 max|q|/(μp))
fn coulomb(
    pn: &[f64],
    mu: f64,
    el: &[u8],
    px: &[f64],
    py: &[f64],
    sx: &[f64],
    sy: &[f64],
) -> (f64, f64, f64, f64) {
    let (mut cos1, mut sadh, mut bound, mut adh): (f64, f64, f64, f64) = (0.0, 0.0, 0.0, 0.0);
    for i in 0..pn.len() {
        let q = px[i].hypot(py[i]);
        let s = sx[i].hypot(sy[i]);
        let g = mu * pn[i];
        match el[i] {
            2 => {
                bound = worst(bound, (q - g).abs() / g);
                if q != 0.0 && s != 0.0 {
                    cos1 = worst(cos1, 1.0 + (px[i] * sx[i] + py[i] * sy[i]) / (q * s));
                }
            }
            1 => {
                sadh = worst(sadh, s);
                adh = worst(adh, q / g);
            }
            _ => {}
        }
    }
    (cos1, sadh, bound, adh)
}

struct Grid {
    el: Vec<u8>,
    px: Vec<f64>,
    py: Vec<f64>,
    sx: Vec<f64>,
    sy: Vec<f64>,
}

fn fortran_fields(rows: &[FieldRow], n: usize) -> Grid {
    let mut g = Grid {
        el: vec![0u8; n],
        px: vec![0.0; n],
        py: vec![0.0; n],
        sx: vec![0.0; n],
        sy: vec![0.0; n],
    };
    for r in rows {
        g.el[r.i] = r.el;
        g.px[r.i] = r.px;
        g.py[r.i] = r.py;
        g.sx[r.i] = r.sx;
        g.sy[r.i] = r.sy;
    }
    g
}

fn r_max(p: &Problem, con: &[bool]) -> f64 {
    let mut r: f64 = 0.0;
    for i in (0..p.mx * p.my).filter(|&i| con[i]) {
        r = r.max((p.x0 + ((i % p.mx) as f64) * p.dx).abs());
        r = r.max((p.y0 + ((i / p.mx) as f64) * p.dy).abs());
    }
    r
}

fn check_forces(
    tag: &str,
    p: &Problem,
    c: &Case,
    res: &RunResult,
    sol: &TangentialSolution,
    con: &[bool],
    errs: &mut Vec<String>,
) {
    let tol = 100.0 * res.eps * c.mu * res.fn_;
    if exceeds(gap(sol.fx, res.fx), tol + 4.0 * EPS * res.fx.abs()) {
        errs.push(format!("{tag}: fx {} vs {}", sol.fx, res.fx));
    }
    if exceeds(gap(sol.fy, res.fy), tol + 4.0 * EPS * res.fy.abs()) {
        errs.push(format!("{tag}: fy {} vs {}", sol.fy, res.fy));
    }
    let tolm = tol * r_max(p, con);
    let zeroed = 0.5 * res.eps * c.mu * res.fn_;
    let ok = if res.mz == 0.0 {
        sol.mz.abs() <= zeroed + tolm
    } else {
        (sol.mz - res.mz).abs() <= tolm
    };
    if !ok {
        errs.push(format!("{tag}: mz {} vs {}", sol.mz, res.mz));
    }
}

fn counts(sol: &TangentialSolution) -> (usize, usize) {
    (
        sol.state
            .iter()
            .filter(|&&s| s == ElementState::Adhesion)
            .count(),
        sol.state
            .iter()
            .filter(|&&s| s == ElementState::Slip)
            .count(),
    )
}

// ---------------------------------------------------------------------------------------------
// T-R1：以 Fortran 的法向解为输入

#[test]
fn t_r1_rolling_given_fortran_normal() {
    let d = load();
    let mut errs = Vec::new();
    let mut ncmp = 0;
    for c in &d.cases {
        let p = &d.problems[&c.problem];
        let n = p.mx * p.my;
        let cf = influence(p);
        for run in ["r1", "r2"] {
            let k = key(&c.name, run);
            let res = &d.results[&k];
            if res.convexgs {
                continue;
            }
            let Some((pn, con)) = fortran_normal(&d, c, run, n) else {
                continue;
            };
            let tag = format!("{}/{run}", c.name);
            let sol = solve(p, c, &cf, &pn, &con, res.eps);
            ncmp += 1;
            if counts(&sol) != (res.nadh, res.nslip) {
                errs.push(format!(
                    "{tag}: A/S {:?}，Fortran {}/{}",
                    counts(&sol),
                    res.nadh,
                    res.nslip
                ));
            }
            if sol.inner_iterations.abs_diff(res.nhist) > 1 || sol.tang_iterations != res.ittang {
                errs.push(format!(
                    "{tag}: 迭代 {}/{}，Fortran {}/{}",
                    sol.inner_iterations, sol.tang_iterations, res.nhist, res.ittang
                ));
            }
            let mut qmax = c.mu * pn.iter().cloned().fold(0.0, worst);
            let mut line = format!("{tag:22} it {:3} (F {:3})", sol.inner_iterations, res.nhist);
            if let Some(rows) = d.fields.get(&k) {
                let f = fortran_fields(rows, n);
                qmax =
                    f.px.iter()
                        .zip(&f.py)
                        .map(|(a, b)| a.hypot(*b))
                        .fold(0.0, worst)
                        .max(f64::MIN_POSITIVE);
                if (0..n).any(|i| state_code(sol.state[i]) != f.el[i]) {
                    errs.push(format!("{tag}: 单元状态不同"));
                }
                let dq = difference(&sol.px, &f.px).max(difference(&sol.py, &f.py));
                if exceeds(dq, 100.0 * res.eps * qmax) {
                    errs.push(format!("{tag}: max|Δq| = {dq:e}"));
                }
                let smax =
                    f.sx.iter()
                        .zip(&f.sy)
                        .map(|(a, b)| a.hypot(*b))
                        .fold(0.0, worst)
                        .max(rigid_max(p, c, &con));
                let ds = (0..n)
                    .filter(|&i| f.el[i] == 2 && sol.state[i] == ElementState::Slip)
                    .map(|i| worst(gap(sol.sx[i], f.sx[i]), gap(sol.sy[i], f.sy[i])))
                    .fold(0.0, worst);
                if exceeds(ds, 100.0 * res.eps * smax) {
                    errs.push(format!("{tag}: max|Δs| = {ds:e}"));
                }
                line += &format!(
                    " |Δq|/qmax {:.2e} |Δs|/s {:.2e}",
                    dq / qmax,
                    ds / smax.max(f64::MIN_POSITIVE)
                );
            }
            check_forces(&tag, p, c, res, &sol, &con, &mut errs);
            let mut nh = 0;
            if let Some(hist) = d.history.get(&k) {
                if sol.history.len() != sol.inner_iterations {
                    errs.push(format!("{tag}: 扫描记录 {} 条", sol.history.len()));
                }
                for (h, r) in hist.iter().zip(&sol.history) {
                    nh += 1;
                    if (r.adhesion, r.slip) != (h.nadh, h.nslip) || r.iteration != h.itgs {
                        errs.push(format!(
                            "{tag}: 扫描 {} A/S {}/{}，Fortran 第 {} 次 {}/{}",
                            r.iteration, r.adhesion, r.slip, h.itgs, h.nadh, h.nslip
                        ));
                    }
                    let stable = h.dif >= 1e-6 * h.difid / res.eps;
                    let limit = 0.006 * h.dif.abs() + 100.0 * res.eps * qmax;
                    if stable && exceeds(gap(r.dif, h.dif), limit) {
                        errs.push(format!("{tag}: 扫描 {} dif {} vs {}", h.itgs, r.dif, h.dif));
                    }
                }
            }
            println!(
                "{line} history {nh} fx {:+.2e}",
                (sol.fx - res.fx) / (c.mu * res.fn_)
            );
        }
    }
    assert!(ncmp >= 30, "只比较了 {ncmp} 次运行");
    assert!(
        errs.is_empty(),
        "{} 处不符:\n{}",
        errs.len(),
        errs.join("\n")
    );
}

// ---------------------------------------------------------------------------------------------
// T-R2：端到端（r2），判据见 steady_rolling.md 附录

#[test]
fn t_r2_end_to_end_tight() {
    let d = load();
    let mut errs = Vec::new();
    for c in d.cases.iter().filter(|c| c.maxgs == 999) {
        let res = &d.results[&key(&c.name, "r2")];
        if res.convexgs {
            continue;
        }
        let p = &d.problems[&c.problem];
        let n = p.mx * p.my;
        let cf = influence(p);
        let (pn, con) = rust_normal(p, c, &cf, res.eps);
        let tag = format!("{}/r2 端到端", c.name);
        // 法向解的起点不同（库先调用 eldiv0，见 L-034），停在 eps 处的压力随起点而异。
        // Carter 条带上，Fortran 自身的两种起点就相差 1.3e-10·pmax（规格附录），所以法向差限为
        // 1000·eps·pmax；切向差再加上法向差经 q = μ·pn 传入的部分。见 steady_rolling.md 附录。
        let mut dpn = 0.0;
        let mut pmax = f64::MIN_POSITIVE;
        if let Some((fpn, fcon)) = fortran_normal(&d, c, "r2", n) {
            if con != fcon {
                errs.push(format!("{tag}: 接触集不同"));
            }
            pmax = fpn.iter().cloned().fold(0.0, worst);
            dpn = difference(&pn, &fpn);
            if exceeds(dpn, 1000.0 * res.eps * pmax) {
                errs.push(format!("{tag}: max|Δpn| = {dpn:e}"));
            }
        }
        let sol = solve(p, c, &cf, &pn, &con, res.eps);
        if counts(&sol) != (res.nadh, res.nslip) || sol.inner_iterations.abs_diff(res.nhist) > 1 {
            errs.push(format!(
                "{tag}: A/S {:?} it {}，Fortran {}/{} it {}",
                counts(&sol),
                sol.inner_iterations,
                res.nadh,
                res.nslip,
                res.nhist
            ));
        }
        if let Some(rows) = d.fields.get(&key(&c.name, "r2")) {
            let f = fortran_fields(rows, n);
            let qmax =
                f.px.iter()
                    .zip(&f.py)
                    .map(|(a, b)| a.hypot(*b))
                    .fold(0.0, worst);
            if (0..n).any(|i| state_code(sol.state[i]) != f.el[i]) {
                errs.push(format!("{tag}: 单元状态不同"));
            }
            let dq = difference(&sol.px, &f.px).max(difference(&sol.py, &f.py));
            let limit = 100.0 * res.eps * qmax + 2.0 * c.mu * dpn;
            if exceeds(dq, limit) {
                errs.push(format!("{tag}: max|Δq| = {dq:e} > {limit:e}"));
            }
            println!(
                "{tag:30} |Δpn|/pmax {:.2e}  |Δq|/qmax {:.2e}  |Δq|/(μ|Δpn|) {:.2}  占限值 {:.2}",
                dpn / pmax,
                dq / qmax,
                dq / (c.mu * dpn).max(f64::MIN_POSITIVE),
                dq / limit
            );
        }
        check_forces(&tag, p, c, res, &sol, &con, &mut errs);
    }
    assert!(
        errs.is_empty(),
        "{} 处不符:\n{}",
        errs.len(),
        errs.join("\n")
    );
}

// ---------------------------------------------------------------------------------------------
// T-R3：独立的库仑条件

#[test]
fn t_r3_coulomb_conditions_independent() {
    let d = load();
    let mut errs = Vec::new();
    for c in &d.cases {
        let p = &d.problems[&c.problem];
        let n = p.mx * p.my;
        let cf = influence(p);
        for run in ["r1", "r2"] {
            let k = key(&c.name, run);
            let (Some((pn, con)), Some(rows)) = (fortran_normal(&d, c, run, n), d.fields.get(&k))
            else {
                continue;
            };
            let res = &d.results[&k];
            let tag = format!("{}/{run}", c.name);
            let sol = solve(p, c, &cf, &pn, &con, res.eps);
            let el: Vec<u8> = sol.state.iter().map(|&s| state_code(s)).collect();
            let (rsx, rsy) = slip_field(p, c, &cf, &con, &sol.px, &sol.py);
            let f = fortran_fields(rows, n);
            let (fsx, fsy) = slip_field(p, c, &cf, &con, &f.px, &f.py);
            let (rc, rs, rb, ra) = coulomb(&pn, c.mu, &el, &sol.px, &sol.py, &rsx, &rsy);
            let (fc, fs, _, _) = coulomb(&pn, c.mu, &f.el, &f.px, &f.py, &fsx, &fsy);
            let wmax = rigid_max(p, c, &con).max(f64::MIN_POSITIVE);
            if (0..n).any(|i| !con[i] && (sol.px[i] != 0.0 || sol.py[i] != 0.0)) {
                errs.push(format!("{tag}: 外部单元面力非零"));
            }
            if exceeds(rb, 8.0 * EPS) {
                errs.push(format!("{tag}: 滑移区 ||q|-μp|/(μp) = {rb:e}"));
            }
            if exceeds(ra, 1.0 + 8.0 * EPS) {
                errs.push(format!("{tag}: 粘着区 |q|/(μp) = {ra}"));
            }
            if exceeds(rc, 2.0 * fc + 1e-12) {
                errs.push(format!("{tag}: 滑移方向 1+cos = {rc:e}，Fortran {fc:e}"));
            }
            if exceeds(rs, 2.0 * fs + 1e-12 * wmax) {
                errs.push(format!("{tag}: 粘着区 |s| = {rs:e}，Fortran {fs:e}"));
            }
            println!(
                "{tag:22} 1+cos {rc:.1e} (F {fc:.1e})  |s_H|/W {:.1e} (F {:.1e})  bound {rb:.1e}",
                rs / wmax,
                fs / wmax
            );
        }
    }
    assert!(
        errs.is_empty(),
        "{} 处不符:\n{}",
        errs.len(),
        errs.join("\n")
    );
}

// ---------------------------------------------------------------------------------------------
// T-R4：Carter 与 Kalker 线性理论

fn analytic(p: &Problem, c: &Case, kind: &str, fn_: f64, fx: f64, fy: f64) -> f64 {
    if kind == "carter" {
        return fx.abs() / (c.mu * fn_);
    }
    // 两体材料相同：E* = G/(1-ν)，a = (3Fn/(8·a1·E*))^(1/3)，c² = a²（圆形）
    let a = (3.0 * p.fn_ / (8.0 * p.a1 * p.ga / (1.0 - p.nu))).cbrt();
    match kind {
        "c11" => -fx / (p.ga * a * a * c.creep.cksi),
        "c22" => -fy / (p.ga * a * a * c.creep.ceta),
        _ => -fy / (p.ga * a * a * a * c.creep.cphi),
    }
}

fn carter_reference(p: &Problem, c: &Case) -> f64 {
    let estar = p.ga / (1.0 - p.nu);
    let r = 1.0 / (2.0 * p.a1);
    let a = (4.0 * (p.fn_ / p.dy) * r / (std::f64::consts::PI * estar)).sqrt();
    let t = c.creep.cksi.abs() * r / (c.mu * a);
    if t >= 1.0 {
        1.0
    } else {
        1.0 - (1.0 - t) * (1.0 - t)
    }
}

#[test]
fn t_r4_carter_and_kalker() {
    let d = load();
    let mut errs = Vec::new();
    let mut dev = HashMap::new();
    for c in &d.cases {
        let p = &d.problems[&c.problem];
        let n = p.mx * p.my;
        for run in ["r1", "r2"] {
            let res = &d.results[&key(&c.name, run)];
            let Some((kind, refval)) = res.reference.clone() else {
                continue;
            };
            if kind == "carter" {
                let m = carter_reference(p, c);
                assert!(
                    (m - refval).abs() <= 1e-13,
                    "{}: Carter 参照不一致 {m} vs {refval}",
                    c.name
                );
            } else {
                let table = match kind.as_str() {
                    "c11" => 4.12,
                    "c22" => 3.67,
                    _ => 1.47,
                };
                assert_eq!(refval, table, "{}: Kalker 表值不一致", c.name);
            }
            let cf = influence(p);
            let (pn, con) = match fortran_normal(&d, c, run, n) {
                Some(v) => v,
                None if run == "r2" => rust_normal(p, c, &cf, res.eps),
                None => continue,
            };
            let sol = solve(p, c, &cf, &pn, &con, res.eps);
            let vr = analytic(p, c, &kind, res.fn_, sol.fx, sol.fy);
            let vf = analytic(p, c, &kind, res.fn_, res.fx, res.fy);
            let (er, ef) = ((vr - refval).abs(), (vf - refval).abs());
            println!("{:16}/{run} {kind:6}: Rust {vr:.6}  Fortran {vf:.6}  参照 {refval:.6}  偏离 {:.2e}", c.name, er / refval);
            if exceeds(er, ef + 100.0 * res.eps * refval.max(1.0)) {
                errs.push(format!(
                    "{}/{run}: 偏离 {er:e} 大于 Fortran 的 {ef:e}",
                    c.name
                ));
            }
            dev.insert(key(&c.name, run), er);
        }
    }
    let r1 = |a: &str| dev[&key(a, "r1")];
    if !(r1("C8_carter_dx01") <= r1("C7_carter_dx02") && r1("C7_carter_dx02") <= r1("C2_carter064"))
    {
        errs.push("Carter 偏离没有随网格加密不增".to_string());
    }
    if dev[&key("K4_c11_n48", "r2")] >= dev[&key("K1_c11", "r2")] {
        errs.push("C11 在 48×48 上没有比 24×24 更接近表值".to_string());
    }
    assert!(
        errs.is_empty(),
        "{} 处不符:\n{}",
        errs.len(),
        errs.join("\n")
    );
}

// ---------------------------------------------------------------------------------------------
// T-R5：错误路径

#[test]
fn t_r5_error_paths() {
    let d = load();
    let find = |name: &str| d.cases.iter().find(|c| c.name == name).expect("算例");
    // G1：接触区触及尾缘列，与 Fortran 一样改用 ConvexGS（规格 convexgs.md）
    let c = find("G1_guard");
    let p = &d.problems[&c.problem];
    let cf = influence(p);
    let (pn, con) = rust_normal(p, c, &cf, 1e-8);
    let sol = solve(p, c, &cf, &pn, &con, 1e-8);
    let res = &d.results[&key(&c.name, "r1")];
    let mut errs = Vec::new();
    check_forces("G1_guard/r1", p, c, res, &sol, &con, &mut errs);
    assert!(res.convexgs && errs.is_empty(), "{}", errs.join("\n"));
    assert_eq!(counts(&sol), (res.nadh, res.nslip));
    // χ 不在 0 或 π 附近
    let c = find("C2_carter064");
    let p = &d.problems[&c.problem];
    let cf = influence(p);
    let (pn, con) = fortran_normal(&d, c, "r1", p.mx * p.my).expect("法向解");
    let mut q = problem(p, c, &cf, &pn, &con, 1e-8);
    q.chi = 1.0;
    assert_eq!(
        solve_steady_rolling(&q).unwrap_err(),
        TangentialError::InvalidRollingDirection
    );
    // K≠0
    let coupled = influence_with(p, 0.01);
    let q = problem(p, c, &coupled, &pn, &con, 1e-8);
    assert_eq!(
        solve_steady_rolling(&q).unwrap_err(),
        TangentialError::CouplingNotSupported
    );
}

// ---------------------------------------------------------------------------------------------
// T-R6：很长的接触区

/// 2,048 列的单行接触，冷启动。按库的判据第一次扫描后就算收敛，Fx 为 10.68 N，应为 7.02 N（LEDGER
/// L-062）。
#[test]
fn t_r6_long_contact() {
    let n = 2048;
    let grid = UniformGrid {
        mx: n + 2,
        my: 1,
        dx: 0.01,
        dy: 0.01,
    };
    let influence = elastic_piecewise_constant(
        ElasticParams { ak: 0., nu: 0.28 },
        GridSpec {
            mx: grid.mx,
            my: 1,
            dx: grid.dx,
            dy: grid.dy,
            xshift: 0.,
            yshift: 0.,
        },
    )
    .expect("影响系数");
    let in_contact: Vec<bool> = (0..grid.mx).map(|i| i > 0 && i <= n).collect();
    let pressure: Vec<f64> = in_contact
        .iter()
        .map(|&inside| if inside { 900. } else { 0. })
        .collect();
    let solve = |eps| {
        let sol = solve_steady_rolling(&SteadyRollingProblem {
            grid,
            x0: -0.005 * (n + 1) as f64,
            y0: 0.,
            influence: &influence,
            shear_modulus: 82_000.,
            normal_pressure: &pressure,
            in_contact: &in_contact,
            friction: 0.3,
            creepage: Creepage {
                cksi: -2e-6,
                ceta: 0.,
                cphi: 0.,
            },
            chi: 0.,
            solver: SteadyRollingSolverParams {
                eps,
                ..Default::default()
            },
        })
        .expect("稳态滚动求解");
        assert_full(&sol, grid.mx);
        assert!(sol.converged, "eps = {eps:e}");
        sol
    };
    let (sol, exact) = (solve(1e-3), solve(1e-9));
    let error = worst(
        difference(&sol.px, &exact.px),
        difference(&sol.py, &exact.py),
    ) / largest(exact.px.iter().chain(&exact.py));
    println!(
        "T-R6：{} 次扫描，Fx = {:.4} N，应为 {:.4} N，面力误差 {:.1} eps",
        sol.inner_iterations,
        sol.fx,
        exact.fx,
        error / 1e-3
    );
    assert!(!exceeds(error, 100. * 1e-3), "面力误差 {error:.1e}");
    let off = (sol.fx - exact.fx).hypot(sol.fy - exact.fy) / exact.fx.hypot(exact.fy);
    assert!(!exceeds(off, 0.01), "合力误差 {off:.1e}");
}

/// 整行刚好都在滑移，由另一蠕滑方向的解热启动。两端各留一个空列，用 SteadyGS。
#[test]
fn t_r7_sliding_direction_after_a_warm_start() {
    check_warm_started_sliding(1, |p, initial| match initial {
        Some(initial) => solve_steady_rolling_from(p, initial).expect("稳态滚动求解"),
        None => solve_steady_rolling(p).expect("稳态滚动求解"),
    });
}
