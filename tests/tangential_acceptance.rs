//! 切向平移问题（TangCG，T=1）验收：对照 Fortran 库基线，并做不依赖 Fortran 的独立检查。
//!
//! 数据来源：`tests/data/tangential/*.csv`，由 `tools/fortran_ref/gen_tang_golden.py`
//! 通过 CONTACT 库接口生成。每个算例两次运行：r1（eps = 1e-8）和 r2（eps = 1e-12）。
//!
//! 判据与容差依据见 `docs/migration/specs/tangential_shift.md` 第 6 节。
//! 运行 `cargo test --release --test tangential_acceptance -- --nocapture` 查看统计结果。

mod support;

use contact_rs::influence::{
    elastic_piecewise_constant, Convolution, ElasticParams, GridSpec, InfluenceMatrix,
};
use contact_rs::normal::{
    solve_normal, NormalControl, NormalProblem, Preconditioner, SolverParams, UniformGrid,
};
use contact_rs::tangential::{
    solve_shift, ElementState, RigidShift, ShiftProblem, TangentialSolution, TangentialSolverParams,
};
use std::collections::HashMap;
use std::path::PathBuf;
use support::{assert_full, difference, exceeds, gap, worst};

const EPS: f64 = f64::EPSILON;

// ---------------------------------------------------------------------------------------------
// 数据读取

struct Table {
    cols: HashMap<String, usize>,
    rows: Vec<Vec<String>>,
}

impl Table {
    fn read(name: &str) -> Table {
        let path: PathBuf = [
            env!("CARGO_MANIFEST_DIR"),
            "tests",
            "data",
            "tangential",
            name,
        ]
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

#[derive(Clone)]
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

#[derive(Clone)]
struct Case {
    name: String,
    problem: String,
    normal: String,
    mu: f64,
    shift: RigidShift,
    maxgs: usize,
    maxin: usize,
}

#[derive(Clone)]
struct RunResult {
    eps: f64,
    fn_: f64,
    fx: f64,
    fy: f64,
    mz: f64,
    itcg: usize,
    ittang: usize,
    nadh: usize,
    nslip: usize,
    mindlin: Option<f64>,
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
    call: usize,
    itcg: usize,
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

fn load() -> Data {
    let t = Table::read("problems.csv");
    let problems = t
        .rows
        .iter()
        .map(|r| {
            (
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
            )
        })
        .collect::<HashMap<_, _>>();
    let t = Table::read("cases.csv");
    let cases = t
        .rows
        .iter()
        .map(|r| Case {
            name: t.s(r, "case").to_string(),
            problem: t.s(r, "problem").to_string(),
            normal: t.s(r, "normal").to_string(),
            mu: t.f(r, "mu"),
            shift: RigidShift {
                cksi: t.f(r, "cksi"),
                ceta: t.f(r, "ceta"),
                cphi: t.f(r, "cphi"),
            },
            maxgs: t.u(r, "maxgs"),
            maxin: t.u(r, "maxin"),
        })
        .collect();
    let t = Table::read("results.csv");
    let results = t
        .rows
        .iter()
        .map(|r| {
            let m = t.s(r, "mindlin");
            (
                (t.s(r, "case").to_string(), t.s(r, "run").to_string()),
                RunResult {
                    eps: t.f(r, "eps"),
                    fn_: t.f(r, "fn"),
                    fx: t.f(r, "fx"),
                    fy: t.f(r, "fy"),
                    mz: t.f(r, "mz"),
                    itcg: t.u(r, "itcg"),
                    ittang: t.u(r, "ittang"),
                    nadh: t.u(r, "nadh"),
                    nslip: t.u(r, "nslip"),
                    mindlin: (!m.is_empty()).then(|| m.parse().expect("mindlin")),
                },
            )
        })
        .collect();
    let mut normal: HashMap<(String, String), Vec<(usize, f64)>> = HashMap::new();
    let t = Table::read("normal_fields.csv");
    for r in &t.rows {
        let key = t.s(r, "problem").to_string();
        let mx = problems[key.split("_maxgs").next().unwrap()].mx;
        normal
            .entry((key, t.s(r, "run").to_string()))
            .or_default()
            .push((t.u(r, "ix") + mx * t.u(r, "iy"), t.f(r, "pn")));
    }
    let case_problem: HashMap<String, String> = Table::read("cases.csv")
        .rows
        .iter()
        .map(|r| (r[0].clone(), r[1].clone()))
        .collect();
    let mut fields: HashMap<(String, String), Vec<FieldRow>> = HashMap::new();
    let t = Table::read("fields.csv");
    for r in &t.rows {
        let case = t.s(r, "case").to_string();
        let mx = problems[&case_problem[&case]].mx;
        fields
            .entry((case, t.s(r, "run").to_string()))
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
            .entry((t.s(r, "case").to_string(), t.s(r, "run").to_string()))
            .or_default()
            .push(HistRow {
                call: t.u(r, "call"),
                itcg: t.u(r, "itcg"),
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

// ---------------------------------------------------------------------------------------------
// 求解与独立计算

fn grid(p: &Problem) -> UniformGrid {
    UniformGrid {
        mx: p.mx,
        my: p.my,
        dx: p.dx,
        dy: p.dy,
    }
}

fn influence(p: &Problem) -> InfluenceMatrix {
    elastic_piecewise_constant(
        ElasticParams { ak: p.ak, nu: p.nu },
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

/// 与生成器相同的 IEEE 运算：h = (a1*x)*x + (b1*y)*y。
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
    let rows = d.normal.get(&(c.normal.clone(), run.to_string()))?;
    let mut pn = vec![0.0; n];
    let mut con = vec![false; n];
    for &(i, v) in rows {
        pn[i] = v;
        con[i] = true;
    }
    Some((pn, con))
}

fn solve(
    p: &Problem,
    c: &Case,
    cf: &InfluenceMatrix,
    pn: &[f64],
    con: &[bool],
    eps: f64,
    pre: Preconditioner,
) -> TangentialSolution {
    let sol = solve_shift(&ShiftProblem {
        grid: grid(p),
        x0: p.x0,
        y0: p.y0,
        influence: cf,
        shear_modulus: p.ga,
        normal_pressure: pn,
        in_contact: con,
        friction: c.mu,
        shift: c.shift,
        solver: TangentialSolverParams {
            maxcg: c.maxgs,
            maxin: c.maxin,
            eps,
            preconditioner: pre,
            convolution: Convolution::Fft,
        },
    })
    .unwrap_or_else(|e| panic!("{}: solve_shift 失败: {e}", c.name));
    assert_full(&sol, p.mx * p.my);
    sol
}

/// 测试内独立的直接卷积：s = W + usn + (1/G)·Σ A·q，只对接触单元。
fn slip_field(
    p: &Problem,
    c: &Case,
    cf: &InfluenceMatrix,
    pn: &[f64],
    con: &[bool],
    px: &[f64],
    py: &[f64],
) -> (Vec<f64>, Vec<f64>) {
    let mx = p.mx;
    let n = mx * p.my;
    let mut sx = vec![0.0; n];
    let mut sy = vec![0.0; n];
    for i in (0..n).filter(|&i| con[i]) {
        let (ix, iy) = ((i % mx) as isize, (i / mx) as isize);
        let x = p.x0 + (ix as f64) * p.dx;
        let y = p.y0 + (iy as f64) * p.dy;
        let mut ux = 0.0;
        let mut uy = 0.0;
        for j in (0..n).filter(|&j| con[j]) {
            let (dx, dy) = (ix - (j % mx) as isize, iy - (j / mx) as isize);
            ux += cf.get(dx, dy, 1, 1) * px[j]
                + cf.get(dx, dy, 1, 2) * py[j]
                + cf.get(dx, dy, 1, 3) * pn[j];
            uy += cf.get(dx, dy, 2, 1) * px[j]
                + cf.get(dx, dy, 2, 2) * py[j]
                + cf.get(dx, dy, 2, 3) * pn[j];
        }
        sx[i] = (-y) * c.shift.cphi + c.shift.cksi + ux / p.ga;
        sy[i] = x * c.shift.cphi + c.shift.ceta + uy / p.ga;
    }
    (sx, sy)
}

fn rigid_max(p: &Problem, c: &Case, con: &[bool]) -> f64 {
    let mut w: f64 = 0.0;
    for i in (0..p.mx * p.my).filter(|&i| con[i]) {
        let x = p.x0 + ((i % p.mx) as f64) * p.dx;
        let y = p.y0 + ((i / p.mx) as f64) * p.dy;
        w = w.max(((-y) * c.shift.cphi + c.shift.cksi).abs());
        w = w.max((x * c.shift.cphi + c.shift.ceta).abs());
    }
    w
}

fn state_code(s: ElementState) -> u8 {
    match s {
        ElementState::Exterior => 0,
        ElementState::Adhesion => 1,
        ElementState::Slip => 2,
    }
}

/// 库仑条件的统计：(滑移区 max(1+cos(q,s))，粘着区 max|s|，滑移区 max||q|-μp|/(μp)，粘着区 max|q|/(μp))。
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

fn r_max(p: &Problem, con: &[bool]) -> f64 {
    let mut r: f64 = 0.0;
    for i in (0..p.mx * p.my).filter(|&i| con[i]) {
        r = r.max((p.x0 + ((i % p.mx) as f64) * p.dx).abs());
        r = r.max((p.y0 + ((i / p.mx) as f64) * p.dy).abs());
    }
    r
}

/// 整网格上的 Fortran 场，外部单元为零。
struct Grid {
    el: Vec<u8>,
    px: Vec<f64>,
    py: Vec<f64>,
    sx: Vec<f64>,
    sy: Vec<f64>,
}

/// Fortran 场数据展开成整网格数组。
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

/// 力与力矩的判据（第 6 节 T-T1）。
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

fn check_history(
    tag: &str,
    d: &Data,
    key: &(String, String),
    sol: &TangentialSolution,
    qmax: f64,
    eps: f64,
    errs: &mut Vec<String>,
) -> usize {
    let Some(hist) = d.history.get(key) else {
        errs.push(format!("{tag}: 缺少 history"));
        return 0;
    };
    let mut compared = 0;
    for h in hist {
        if let Some(r) = sol
            .history
            .iter()
            .find(|r| r.call == h.call && r.iteration == h.itcg)
        {
            compared += 1;
            if (r.adhesion, r.slip) != (h.nadh, h.nslip) {
                errs.push(format!(
                    "{tag}: 第 {} 次调用第 {} 次迭代 A/S = {}/{}，Fortran {}/{}",
                    h.call, h.itcg, r.adhesion, r.slip, h.nadh, h.nslip
                ));
            }
            // dif 只在更新量不小于 1e-6·|Pt| 时比较（difid = eps·|Pt|）。更晚的迭代中，
            // Fortran 自身在 1 ulp 输入扰动下的 dif 就会越出三位有效数字的范围（实测，S4/r2）。
            let stable = h.dif >= 1e-6 * h.difid / eps;
            let limit = 0.006 * h.dif.abs() + 100.0 * eps * qmax;
            if stable && exceeds(gap(r.dif, h.dif), limit) {
                errs.push(format!("{tag}: 迭代 {} dif {} vs {}", h.itcg, r.dif, h.dif));
            }
        }
    }
    compared
}

// ---------------------------------------------------------------------------------------------
// T-T1：用 Fortran 的法向解作输入

#[test]
fn t_t1_tangential_given_fortran_normal() {
    let d = load();
    let mut errs = Vec::new();
    let mut ncmp = 0;
    for c in &d.cases {
        let p = &d.problems[&c.problem];
        let n = p.mx * p.my;
        let cf = influence(p);
        for run in ["r1", "r2"] {
            let key = (c.name.clone(), run.to_string());
            let res = &d.results[&key];
            let Some((pn, con)) = fortran_normal(&d, c, run, n) else {
                continue;
            };
            let tag = format!("{}/{run}", c.name);
            let sol = solve(p, c, &cf, &pn, &con, res.eps, Preconditioner::Fft);
            ncmp += 1;
            let nadh = sol
                .state
                .iter()
                .filter(|&&s| s == ElementState::Adhesion)
                .count();
            let nslip = sol
                .state
                .iter()
                .filter(|&&s| s == ElementState::Slip)
                .count();
            if (nadh, nslip) != (res.nadh, res.nslip) {
                errs.push(format!(
                    "{tag}: A/S {nadh}/{nslip}，Fortran {}/{}",
                    res.nadh, res.nslip
                ));
            }
            if sol.inner_iterations.abs_diff(res.itcg) > 1 || sol.tang_iterations != res.ittang {
                errs.push(format!(
                    "{tag}: 迭代 {}/{}，Fortran {}/{}",
                    sol.inner_iterations, sol.tang_iterations, res.itcg, res.ittang
                ));
            }
            let mut qmax: f64 = 0.0;
            let mut line = format!("{tag:20} it {:3} (F {:3})", sol.inner_iterations, res.itcg);
            if let Some(rows) = d.fields.get(&key) {
                let Grid {
                    el,
                    px: fpx,
                    py: fpy,
                    sx: fsx,
                    sy: fsy,
                } = fortran_fields(rows, n);
                qmax = fpx
                    .iter()
                    .zip(&fpy)
                    .map(|(a, b)| a.hypot(*b))
                    .fold(0.0, worst)
                    .max(f64::MIN_POSITIVE);
                for i in 0..n {
                    if state_code(sol.state[i]) != el[i] {
                        errs.push(format!(
                            "{tag}: 单元 {i} 状态 {:?}，Fortran {}",
                            sol.state[i], el[i]
                        ));
                    }
                }
                let dq = difference(&sol.px, &fpx).max(difference(&sol.py, &fpy));
                if exceeds(dq, 100.0 * res.eps * qmax) {
                    errs.push(format!(
                        "{tag}: max|Δq| = {dq:e} > 100·eps·qmax = {:e}",
                        100.0 * res.eps * qmax
                    ));
                }
                let smax = fsx
                    .iter()
                    .zip(&fsy)
                    .map(|(a, b)| a.hypot(*b))
                    .fold(0.0, worst);
                let sscale = smax.max(rigid_max(p, c, &con));
                let ds = (0..n)
                    .filter(|&i| el[i] == 2 && sol.state[i] == ElementState::Slip)
                    .map(|i| worst(gap(sol.sx[i], fsx[i]), gap(sol.sy[i], fsy[i])))
                    .fold(0.0, worst);
                if exceeds(ds, 100.0 * res.eps * sscale) {
                    errs.push(format!("{tag}: max|Δs| = {ds:e}"));
                }
                line += &format!(
                    " |Δq|/qmax {:.2e} |Δs|/s {:.2e}",
                    dq / qmax,
                    ds / sscale.max(f64::MIN_POSITIVE)
                );
            }
            check_forces(&tag, p, c, res, &sol, &con, &mut errs);
            let nh = check_history(
                &tag,
                &d,
                &key,
                &sol,
                qmax.max(c.mu * pn.iter().cloned().fold(0.0, worst)),
                res.eps,
                &mut errs,
            );
            println!(
                "{line} history {nh} fx {:+.3e}",
                (sol.fx - res.fx) / (c.mu * res.fn_)
            );
        }
    }
    assert!(ncmp >= 20, "只比较了 {ncmp} 次运行");
    assert!(
        errs.is_empty(),
        "{} 处不符:\n{}",
        errs.len(),
        errs.join("\n")
    );
}

// ---------------------------------------------------------------------------------------------
// T-T2：端到端（r2）

#[test]
fn t_t2_end_to_end_tight() {
    let d = load();
    let mut errs = Vec::new();
    for c in d.cases.iter().filter(|c| c.maxgs == 999) {
        let p = &d.problems[&c.problem];
        let n = p.mx * p.my;
        let key = (c.name.clone(), "r2".to_string());
        let res = &d.results[&key];
        let cf = influence(p);
        let h = build_h(p);
        let nsol = solve_normal(&NormalProblem {
            grid: grid(p),
            h: &h,
            influence: &cf,
            shear_modulus: p.ga,
            control: NormalControl::Force(p.fn_),
            solver: SolverParams {
                maxcg: c.maxgs,
                eps: res.eps,
                preconditioner: Preconditioner::Fft,
                convolution: Convolution::Fft,
            },
            initial: None,
        })
        .expect("法向求解");
        let tag = format!("{}/r2 端到端", c.name);
        let ncon = nsol.in_contact.iter().filter(|&&b| b).count();
        if ncon != res.nadh + res.nslip {
            errs.push(format!(
                "{tag}: 接触单元数 {ncon}，Fortran {}",
                res.nadh + res.nslip
            ));
        }
        if let Some((fpn, fcon)) = fortran_normal(&d, c, "r2", n) {
            if nsol.in_contact != fcon {
                errs.push(format!("{tag}: 接触集不同"));
            }
            let pmax = fpn.iter().cloned().fold(0.0, worst);
            let dp = difference(&nsol.pressure, &fpn);
            if exceeds(dp, 100.0 * res.eps * pmax) {
                errs.push(format!("{tag}: max|Δpn| = {dp:e}"));
            }
        }
        let sol = solve(
            p,
            c,
            &cf,
            &nsol.pressure,
            &nsol.in_contact,
            res.eps,
            Preconditioner::Fft,
        );
        let nadh = sol
            .state
            .iter()
            .filter(|&&s| s == ElementState::Adhesion)
            .count();
        let nslip = sol
            .state
            .iter()
            .filter(|&&s| s == ElementState::Slip)
            .count();
        if (nadh, nslip) != (res.nadh, res.nslip) || sol.inner_iterations.abs_diff(res.itcg) > 1 {
            errs.push(format!(
                "{tag}: A/S {nadh}/{nslip} it {}，Fortran {}/{} it {}",
                sol.inner_iterations, res.nadh, res.nslip, res.itcg
            ));
        }
        if let Some(rows) = d.fields.get(&key) {
            let Grid {
                el,
                px: fpx,
                py: fpy,
                ..
            } = fortran_fields(rows, n);
            let qmax = fpx
                .iter()
                .zip(&fpy)
                .map(|(a, b)| a.hypot(*b))
                .fold(0.0, worst);
            if (0..n).any(|i| state_code(sol.state[i]) != el[i]) {
                errs.push(format!("{tag}: 单元状态不同"));
            }
            let dq = difference(&sol.px, &fpx).max(difference(&sol.py, &fpy));
            if exceeds(dq, 100.0 * res.eps * qmax) {
                errs.push(format!("{tag}: max|Δq| = {dq:e}"));
            }
            println!("{tag:28} |Δq|/qmax {:.2e}", dq / qmax);
        }
        check_forces(&tag, p, c, res, &sol, &nsol.in_contact, &mut errs);
    }
    assert!(
        errs.is_empty(),
        "{} 处不符:\n{}",
        errs.len(),
        errs.join("\n")
    );
}

// ---------------------------------------------------------------------------------------------
// T-T3：独立的库仑条件

#[test]
fn t_t3_coulomb_conditions_independent() {
    let d = load();
    let mut errs = Vec::new();
    for c in &d.cases {
        let p = &d.problems[&c.problem];
        let n = p.mx * p.my;
        let cf = influence(p);
        for run in ["r1", "r2"] {
            let key = (c.name.clone(), run.to_string());
            let (Some((pn, con)), Some(rows)) = (fortran_normal(&d, c, run, n), d.fields.get(&key))
            else {
                continue;
            };
            let res = &d.results[&key];
            let tag = format!("{}/{run}", c.name);
            let sol = solve(p, c, &cf, &pn, &con, res.eps, Preconditioner::Fft);
            let el: Vec<u8> = sol.state.iter().map(|&s| state_code(s)).collect();
            let (rsx, rsy) = slip_field(p, c, &cf, &pn, &con, &sol.px, &sol.py);
            let Grid {
                el: fel,
                px: fpx,
                py: fpy,
                ..
            } = fortran_fields(rows, n);
            let (fsx, fsy) = slip_field(p, c, &cf, &pn, &con, &fpx, &fpy);
            let (rc, rs, rb, ra) = coulomb(&pn, c.mu, &el, &sol.px, &sol.py, &rsx, &rsy);
            let (fc, fs, _, _) = coulomb(&pn, c.mu, &fel, &fpx, &fpy, &fsx, &fsy);
            let wmax = rigid_max(p, c, &con);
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
            // 输出的 sx、sy 与独立重算的滑移量一致
            let dso = (0..n)
                .filter(|&i| el[i] == 2)
                .map(|i| worst(gap(sol.sx[i], rsx[i]), gap(sol.sy[i], rsy[i])))
                .fold(0.0, worst);
            if exceeds(dso, 1e-12 * wmax.max(f64::MIN_POSITIVE)) {
                errs.push(format!("{tag}: 输出滑移量与重算值相差 {dso:e}"));
            }
            println!(
                "{tag:20} 1+cos {rc:.1e} (F {fc:.1e})  |s_H| {:.1e} (F {:.1e})  bound {rb:.1e}",
                rs / wmax.max(f64::MIN_POSITIVE),
                fs / wmax.max(f64::MIN_POSITIVE)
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
// T-T4：Cattaneo–Mindlin 解析关系

fn mindlin(p: &Problem, mu: f64, delta: f64) -> f64 {
    // 两体材料相同：E* = G/(1-ν)，a = (3Fn/(8·a1·E*))^(1/3)，δ* = 3μFn(2-ν)/(8Ga)
    let estar = p.ga / (1.0 - p.nu);
    let a = (3.0 * p.fn_ / (8.0 * p.a1 * estar)).cbrt();
    let ds = 3.0 * mu * p.fn_ * (2.0 - p.nu) / (8.0 * p.ga * a);
    if delta >= ds {
        1.0
    } else {
        1.0 - (1.0 - delta / ds).powf(1.5)
    }
}

#[test]
fn t_t4_mindlin() {
    let d = load();
    let mut errs = Vec::new();
    let mut dev = HashMap::new();
    for c in &d.cases {
        let p = &d.problems[&c.problem];
        let n = p.mx * p.my;
        for run in ["r1", "r2"] {
            let key = (c.name.clone(), run.to_string());
            let res = &d.results[&key];
            let Some(m_csv) = res.mindlin else { continue };
            let m = mindlin(p, c.mu, c.shift.cksi);
            assert!(
                (m - m_csv).abs() <= 1e-13,
                "{}: Mindlin 参照不一致 {m} vs {m_csv}",
                c.name
            );
            let cf = influence(p);
            let (pn, con) = match fortran_normal(&d, c, run, n) {
                Some(v) => v,
                None if run == "r2" => {
                    let h = build_h(p);
                    let ns = solve_normal(&NormalProblem {
                        grid: grid(p),
                        h: &h,
                        influence: &cf,
                        shear_modulus: p.ga,
                        control: NormalControl::Force(p.fn_),
                        solver: SolverParams {
                            maxcg: c.maxgs,
                            eps: res.eps,
                            preconditioner: Preconditioner::Fft,
                            convolution: Convolution::Fft,
                        },
                        initial: None,
                    })
                    .expect("法向求解");
                    (ns.pressure, ns.in_contact)
                }
                None => continue,
            };
            let sol = solve(p, c, &cf, &pn, &con, res.eps, Preconditioner::Fft);
            let rr = -sol.fx / (c.mu * res.fn_);
            let rf = -res.fx / (c.mu * res.fn_);
            let (er, ef) = ((rr - m).abs(), (rf - m).abs());
            println!(
                "{:10}/{run}: Rust {rr:.6}  Fortran {rf:.6}  Mindlin {m:.6}  偏离 {:.2e}",
                c.name,
                er / m
            );
            if exceeds(er, ef + 100.0 * res.eps) {
                errs.push(format!(
                    "{}/{run}: 偏离 {er:e} 大于 Fortran 的 {ef:e}",
                    c.name
                ));
            }
            if p.mx == 24 && exceeds(er / m, 1e-3) {
                errs.push(format!("{}/{run}: 相对偏离 {:e} > 1e-3", c.name, er / m));
            }
            if c.name == "S5_full" && !(1.0 - 5e-4..=1.0 + 1e-12).contains(&rr) {
                errs.push(format!("S5_full/{run}: 全滑移力比 {rr}"));
            }
            dev.insert((c.name.clone(), run.to_string()), er / m);
        }
    }
    let k = |a: &str| (a.to_string(), "r2".to_string());
    assert!(
        dev[&k("S13_n48")] < dev[&k("S2_cat28")],
        "48×48 的偏离没有小于 24×24"
    );
    assert!(
        errs.is_empty(),
        "{} 处不符:\n{}",
        errs.len(),
        errs.join("\n")
    );
}

// ---------------------------------------------------------------------------------------------
// T-T5：两种预条件器自洽（只用 r1：不用预条件器时 eps = 1e-12 可能在 999 次内达不到，参见 L-027）

#[test]
fn t_t5_preconditioner_none_consistent() {
    let d = load();
    let mut errs = Vec::new();
    for name in ["S2_cat28", "S6_mixed", "S10_ellipse"] {
        let c = d.cases.iter().find(|c| c.name == name).expect("算例");
        let p = &d.problems[&c.problem];
        let n = p.mx * p.my;
        let cf = influence(p);
        {
            let run = "r1";
            let res = &d.results[&(c.name.clone(), run.to_string())];
            let (pn, con) = fortran_normal(&d, c, run, n).expect("法向解");
            let a = solve(p, c, &cf, &pn, &con, res.eps, Preconditioner::Fft);
            let b = solve(p, c, &cf, &pn, &con, res.eps, Preconditioner::None);
            let qmax =
                a.px.iter()
                    .zip(&a.py)
                    .map(|(x, y)| x.hypot(*y))
                    .fold(0.0, worst);
            let dq = difference(&a.px, &b.px).max(difference(&a.py, &b.py));
            println!(
                "{name}/{run}: Fft {} 次，None {} 次，|Δq|/qmax {:.2e}",
                a.inner_iterations,
                b.inner_iterations,
                dq / qmax
            );
            if a.state != b.state {
                errs.push(format!("{name}/{run}: 状态不同"));
            }
            if exceeds(dq, 100.0 * res.eps * qmax) {
                errs.push(format!("{name}/{run}: |Δq| = {dq:e}"));
            }
            if !b.converged {
                errs.push(format!("{name}/{run}: None 未收敛"));
            }
            let el: Vec<u8> = b.state.iter().map(|&s| state_code(s)).collect();
            let (sx, sy) = slip_field(p, c, &cf, &pn, &con, &b.px, &b.py);
            let (_, _, rb, ra) = coulomb(&pn, c.mu, &el, &b.px, &b.py, &sx, &sy);
            if exceeds(rb, 8.0 * EPS) || exceeds(ra, 1.0 + 8.0 * EPS) {
                errs.push(format!("{name}/{run}: None 解不满足库仑条件"));
            }
        }
    }
    assert!(
        errs.is_empty(),
        "{} 处不符:\n{}",
        errs.len(),
        errs.join("\n")
    );
}
