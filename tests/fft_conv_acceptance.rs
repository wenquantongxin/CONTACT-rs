//! FFT 卷积与 eldiv0 的验收：FFT 卷积与直接求和对照、eldiv0 对照库、以 eldiv0 为初值的端到端严格对照。
//!
//! 数据：`tests/data/eldiv0/initial.csv`（`tools/fortran_ref/gen_eldiv0_golden.py`），
//! 以及 `tests/data/tangential/`、`tests/data/rolling/` 中的问题、法向场和切向场。
//! 判据见 `docs/migration/specs/fft_convolution.md` 第 6 节。
//! 运行 `cargo test --release --test fft_conv_acceptance -- --nocapture` 查看统计结果。

mod support;

use contact_rs::influence::{
    elastic_piecewise_constant, Convolution, ElasticParams, GridSpec, InfluenceMatrix,
};
use contact_rs::normal::{
    estimate_initial_contact, solve_normal, ContactEstimate, InitialState, NormalControl,
    NormalProblem, NormalSolution, Preconditioner, SolverParams, UniformGrid,
};
use contact_rs::tangential::{
    solve_shift, solve_steady_rolling, Creepage, ElementState, RigidShift, ShiftProblem,
    SteadyRollingProblem, SteadyRollingSolverParams, TangentialSolution, TangentialSolverParams,
};
use std::collections::HashMap;
use std::path::PathBuf;
use support::{assert_full, difference, exceeds, gap, largest};

struct Table {
    cols: HashMap<String, usize>,
    rows: Vec<Vec<String>>,
}

impl Table {
    fn read(dir: &str, name: &str) -> Table {
        let path: PathBuf = [env!("CARGO_MANIFEST_DIR"), "tests", "data", dir, name]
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

fn problems(dir: &str) -> HashMap<String, Problem> {
    let t = Table::read(dir, "problems.csv");
    t.rows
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
        .collect()
}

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

/// 库 I=0 路径的法向解：eldiv0 的掩码、零压力起步（逐单元给 h，rm = 1）。
fn library_normal(
    p: &Problem,
    cf: &InfluenceMatrix,
    control: NormalControl,
    maxcg: usize,
    eps: f64,
    conv: Convolution,
) -> (Vec<bool>, NormalSolution) {
    let h = build_h(p);
    let mask = estimate_initial_contact(&ContactEstimate {
        grid: grid(p),
        h: &h,
        control,
        shear_modulus: p.ga,
        nu: p.nu,
        radius: 1.0,
    })
    .expect("eldiv0");
    let zeros = vec![0.0; h.len()];
    let sol = solve_normal(&NormalProblem {
        grid: grid(p),
        h: &h,
        influence: cf,
        shear_modulus: p.ga,
        control,
        solver: SolverParams {
            maxcg,
            eps,
            preconditioner: Preconditioner::Fft,
            convolution: conv,
        },
        initial: Some(InitialState {
            in_contact: &mask,
            pressure: &zeros,
        }),
    })
    .expect("法向求解");
    (mask, sol)
}

fn qmax(px: &[f64], py: &[f64]) -> f64 {
    let q: Vec<f64> = px.iter().zip(py).map(|(a, b)| a.hypot(*b)).collect();
    largest(&q).max(f64::MIN_POSITIVE)
}

fn state_code(s: ElementState) -> u8 {
    match s {
        ElementState::Exterior => 0,
        ElementState::Adhesion => 1,
        ElementState::Slip => 2,
    }
}

// ---------------------------------------------------------------------------------------------
// T-P3：eldiv0 对照库

#[test]
fn t_p3_eldiv0_matches_library() {
    let probs: HashMap<&str, HashMap<String, Problem>> = [
        ("tangential", problems("tangential")),
        ("rolling", problems("rolling")),
    ]
    .into_iter()
    .collect();
    let t = Table::read("eldiv0", "initial.csv");
    let mut errs = Vec::new();
    for r in &t.rows {
        let p = &probs[t.s(r, "source")][t.s(r, "problem")];
        let eps = t.f(r, "eps");
        let control = if t.s(r, "norm") == "1" {
            NormalControl::Force(t.f(r, "load"))
        } else {
            NormalControl::Penetration(t.f(r, "load"))
        };
        let cf = influence(p);
        let (mask, sol) = library_normal(p, &cf, control, 999, eps, Convolution::Fft);
        let tag = format!(
            "{}/{}/{}/{}",
            t.s(r, "source"),
            t.s(r, "problem"),
            t.s(r, "norm"),
            t.s(r, "run")
        );
        let ncon0 = mask.iter().filter(|&&b| b).count();
        let ncon = sol.in_contact.iter().filter(|&&b| b).count();
        println!(
            "{tag:40} 初始 {ncon0:5} (F {:5})  迭代 {:3} (F {:3})  终了 {ncon:5} (F {:5})",
            t.u(r, "ncon_initial"),
            sol.iterations,
            t.u(r, "itnorm"),
            t.u(r, "ncon_final")
        );
        if ncon0 != t.u(r, "ncon_initial") {
            errs.push(format!(
                "{tag}: 初始接触数 {ncon0}，库 {}",
                t.u(r, "ncon_initial")
            ));
        }
        if sol.iterations != t.u(r, "itnorm") || ncon != t.u(r, "ncon_final") {
            errs.push(format!(
                "{tag}: 迭代 {}/接触 {ncon}，库 {}/{}",
                sol.iterations,
                t.u(r, "itnorm"),
                t.u(r, "ncon_final")
            ));
        }
        let (got, want) = match control {
            NormalControl::Force(_) => (sol.pen, t.f(r, "pen")),
            NormalControl::Penetration(_) => (sol.fn_total, t.f(r, "fn")),
        };
        if exceeds(gap(got, want), 100.0 * eps * want.abs()) {
            errs.push(format!("{tag}: {got} vs {want}"));
        }
    }
    assert_eq!(t.rows.len(), 38);
    assert!(
        errs.is_empty(),
        "{} 处不符:\n{}",
        errs.len(),
        errs.join("\n")
    );
}

// ---------------------------------------------------------------------------------------------
// T-P2：Direct 与 Fft 对照

#[test]
fn t_p2_direct_and_fft_agree() {
    let mut errs = Vec::new();
    // 法向：全部 19 个法向问题，两档 eps
    for dir in ["tangential", "rolling"] {
        for (name, p) in problems(dir) {
            let cf = influence(&p);
            for eps in [1e-8, 1e-12] {
                let (_, a) = library_normal(
                    &p,
                    &cf,
                    NormalControl::Force(p.fn_),
                    999,
                    eps,
                    Convolution::Fft,
                );
                let (_, b) = library_normal(
                    &p,
                    &cf,
                    NormalControl::Force(p.fn_),
                    999,
                    eps,
                    Convolution::Direct,
                );
                let pmax = largest(&a.pressure);
                let dp = difference(&a.pressure, &b.pressure);
                if a.in_contact != b.in_contact
                    || a.iterations.abs_diff(b.iterations) > 1
                    || exceeds(dp, 100.0 * eps * pmax)
                {
                    errs.push(format!(
                        "法向 {dir}/{name}/{eps:e}: 迭代 {}/{}，|Δp|/pmax {:.2e}",
                        a.iterations,
                        b.iterations,
                        dp / pmax
                    ));
                }
                println!(
                    "法向 {dir:10} {name:22} eps {eps:e}: 迭代 {:3}/{:3} |Δp|/pmax {:.2e}",
                    a.iterations,
                    b.iterations,
                    dp / pmax
                );
            }
        }
    }
    // 平移：以 Fortran 法向解为输入的全部运行
    let t = Table::read("tangential", "cases.csv");
    let probs = problems("tangential");
    let nf = Table::read("tangential", "normal_fields.csv");
    let res = Table::read("tangential", "results.csv");
    for r in &t.rows {
        let p = &probs[t.s(r, "problem")];
        let n = p.mx * p.my;
        let cf = influence(p);
        for run in ["r1", "r2"] {
            let rows: Vec<_> = nf
                .rows
                .iter()
                .filter(|x| nf.s(x, "problem") == t.s(r, "normal") && nf.s(x, "run") == run)
                .collect();
            if rows.is_empty() {
                continue;
            }
            let (mut pn, mut con) = (vec![0.0; n], vec![false; n]);
            for x in rows {
                let i = nf.u(x, "ix") + p.mx * nf.u(x, "iy");
                pn[i] = nf.f(x, "pn");
                con[i] = true;
            }
            let eps = res
                .rows
                .iter()
                .find(|x| res.s(x, "case") == t.s(r, "case") && res.s(x, "run") == run)
                .map(|x| res.f(x, "eps"))
                .expect("结果");
            let solve = |conv| {
                solve_shift(&ShiftProblem {
                    grid: grid(p),
                    x0: p.x0,
                    y0: p.y0,
                    influence: &cf,
                    shear_modulus: p.ga,
                    normal_pressure: &pn,
                    in_contact: &con,
                    friction: t.f(r, "mu"),
                    shift: RigidShift {
                        cksi: t.f(r, "cksi"),
                        ceta: t.f(r, "ceta"),
                        cphi: t.f(r, "cphi"),
                    },
                    solver: TangentialSolverParams {
                        maxcg: t.u(r, "maxgs"),
                        maxin: t.u(r, "maxin"),
                        eps,
                        preconditioner: Preconditioner::Fft,
                        convolution: conv,
                    },
                })
                .expect("平移求解")
            };
            let (a, b) = (solve(Convolution::Fft), solve(Convolution::Direct));
            for sol in [&a, &b] {
                assert_full(sol, p.mx * p.my);
            }
            let q = qmax(&a.px, &a.py);
            let dq = difference(&a.px, &b.px).max(difference(&a.py, &b.py));
            let tag = format!("平移 {}/{run}", t.s(r, "case"));
            println!(
                "{tag:28} 迭代 {:3}/{:3} |Δq|/qmax {:.2e}",
                a.inner_iterations,
                b.inner_iterations,
                dq / q
            );
            if a.state != b.state
                || a.inner_iterations.abs_diff(b.inner_iterations) > 1
                || exceeds(dq, 100.0 * eps * q)
            {
                errs.push(format!(
                    "{tag}: 迭代 {}/{}，|Δq|/qmax {:.2e}",
                    a.inner_iterations,
                    b.inner_iterations,
                    dq / q
                ));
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

// ---------------------------------------------------------------------------------------------
// T-P4：以 eldiv0 为初值的端到端严格对照

struct Fortran {
    el: Vec<u8>,
    px: Vec<f64>,
    py: Vec<f64>,
    pn: Vec<f64>,
}

fn fortran(dir: &str, case: &str, normal: &str, run: &str, p: &Problem) -> Fortran {
    let n = p.mx * p.my;
    let mut f = Fortran {
        el: vec![0; n],
        px: vec![0.0; n],
        py: vec![0.0; n],
        pn: vec![0.0; n],
    };
    let t = Table::read(dir, "fields.csv");
    for r in t
        .rows
        .iter()
        .filter(|r| t.s(r, "case") == case && t.s(r, "run") == run)
    {
        let i = t.u(r, "ix") + p.mx * t.u(r, "iy");
        f.el[i] = t.u(r, "el") as u8;
        f.px[i] = t.f(r, "px");
        f.py[i] = t.f(r, "py");
    }
    let t = Table::read(dir, "normal_fields.csv");
    for r in t
        .rows
        .iter()
        .filter(|r| t.s(r, "problem") == normal && t.s(r, "run") == run)
    {
        f.pn[t.u(r, "ix") + p.mx * t.u(r, "iy")] = t.f(r, "pn");
    }
    assert!(
        f.el.iter().any(|&e| e > 0),
        "{dir}/{case}/{run}: 缺少场数据"
    );
    f
}

fn compare(
    tag: &str,
    eps: f64,
    sol: &TangentialSolution,
    normal: &NormalSolution,
    f: &Fortran,
    errs: &mut Vec<String>,
) {
    assert_full(sol, f.el.len());
    let pmax = largest(&f.pn);
    let dpn = difference(&normal.pressure, &f.pn);
    let q = qmax(&f.px, &f.py);
    let dq = difference(&sol.px, &f.px).max(difference(&sol.py, &f.py));
    let states = sol
        .state
        .iter()
        .zip(&f.el)
        .filter(|(s, e)| state_code(**s) != **e)
        .count();
    println!(
        "{tag:30} |Δpn|/pmax {:.2e}  |Δq|/qmax {:.2e}  状态差 {states}",
        dpn / pmax,
        dq / q
    );
    if states > 0 || exceeds(dpn, 100.0 * eps * pmax) || exceeds(dq, 100.0 * eps * q) {
        errs.push(format!(
            "{tag}: 状态差 {states}，|Δpn|/pmax {:.2e}，|Δq|/qmax {:.2e}",
            dpn / pmax,
            dq / q
        ));
    }
}

#[test]
fn t_p4_end_to_end_with_eldiv0() {
    let mut errs = Vec::new();
    // 平移：r2 存场的算例，以及截断的 S14（r1）
    let t = Table::read("tangential", "cases.csv");
    let probs = problems("tangential");
    for (case, run, eps) in [
        ("S2_cat28", "r2", 1e-12),
        ("S5_full", "r2", 1e-12),
        ("S6_mixed", "r2", 1e-12),
        ("S10_ellipse", "r2", 1e-12),
        ("S12_dissimilar", "r2", 1e-12),
        ("S14_maxgs4", "r1", 1e-8),
    ] {
        let r = t
            .rows
            .iter()
            .find(|r| t.s(r, "case") == case)
            .expect("算例");
        let p = &probs[t.s(r, "problem")];
        let cf = influence(p);
        let (_, normal) = library_normal(
            p,
            &cf,
            NormalControl::Force(p.fn_),
            t.u(r, "maxgs"),
            eps,
            Convolution::Fft,
        );
        let sol = solve_shift(&ShiftProblem {
            grid: grid(p),
            x0: p.x0,
            y0: p.y0,
            influence: &cf,
            shear_modulus: p.ga,
            normal_pressure: &normal.pressure,
            in_contact: &normal.in_contact,
            friction: t.f(r, "mu"),
            shift: RigidShift {
                cksi: t.f(r, "cksi"),
                ceta: t.f(r, "ceta"),
                cphi: t.f(r, "cphi"),
            },
            solver: TangentialSolverParams {
                maxcg: t.u(r, "maxgs"),
                maxin: t.u(r, "maxin"),
                eps,
                preconditioner: Preconditioner::Fft,
                convolution: Convolution::Fft,
            },
        })
        .expect("平移求解");
        let f = fortran("tangential", case, t.s(r, "normal"), run, p);
        compare(
            &format!("平移 {case}/{run}"),
            eps,
            &sol,
            &normal,
            &f,
            &mut errs,
        );
    }
    // 稳态滚动：r2 存场的算例，以及截断的 D10（r1）
    let t = Table::read("rolling", "cases.csv");
    let probs = problems("rolling");
    for (case, run, eps) in [
        ("C2_carter064", "r2", 1e-12),
        ("C6_carter_chipi", "r2", 1e-12),
        ("D1_xi", "r2", 1e-12),
        ("D2_mixed", "r2", 1e-12),
        ("D6_ellipse", "r2", 1e-12),
        ("D10_maxgs10", "r1", 1e-8),
    ] {
        let r = t
            .rows
            .iter()
            .find(|r| t.s(r, "case") == case)
            .expect("算例");
        let p = &probs[t.s(r, "problem")];
        let cf = influence(p);
        let (_, normal) = library_normal(
            p,
            &cf,
            NormalControl::Force(p.fn_),
            t.u(r, "maxgs"),
            eps,
            Convolution::Fft,
        );
        let sol = solve_steady_rolling(&SteadyRollingProblem {
            grid: grid(p),
            x0: p.x0,
            y0: p.y0,
            influence: &cf,
            shear_modulus: p.ga,
            normal_pressure: &normal.pressure,
            in_contact: &normal.in_contact,
            friction: t.f(r, "mu"),
            creepage: Creepage {
                cksi: t.f(r, "cksi"),
                ceta: t.f(r, "ceta"),
                cphi: t.f(r, "cphi"),
            },
            chi: t.f(r, "chi"),
            solver: SteadyRollingSolverParams {
                maxgs: t.u(r, "maxgs"),
                maxin: t.u(r, "maxin"),
                eps,
            },
        })
        .expect("稳态滚动求解");
        let f = fortran("rolling", case, t.s(r, "normal"), run, p);
        compare(
            &format!("滚动 {case}/{run}"),
            eps,
            &sol,
            &normal,
            &f,
            &mut errs,
        );
    }
    assert!(
        errs.is_empty(),
        "{} 处不符:\n{}",
        errs.len(),
        errs.join("\n")
    );
}
