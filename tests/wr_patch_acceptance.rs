//! 验收：用 module 3 求解器重算 module 1 的轮轨接触斑。
//!
//! 数据：`tests/data/wr_patch/*.csv`，由 `tools/fortran_ref/gen_wr_patch_golden.py` 通过 CONTACT 库接口生成。
//! 算例为 CONTACT 官方的 Manchester A-2.2（上游库测试 `src/test_mbench.f90`），左右轮各 21 个状态。
//! 仓库内只收其中几个接触斑；设环境变量 `CONTACT_WR_PATCH_DIR` 指向完整数据目录即可全部检查。
//! 每个接触斑运行两次：r1 用算例原有的 eps = 1e-5，r2 用 eps = 1e-12。
//!
//! 判据与容差依据见 `docs/migration/specs/wr_patch_replay.md` 第 4 节。
//! 运行 `cargo test --release --test wr_patch_acceptance -- --nocapture` 查看统计结果。

mod support;

use contact_rs::influence::{
    elastic_piecewise_constant, Convolution, ElasticParams, GridSpec, InfluenceMatrix,
};
use contact_rs::normal::{
    estimate_initial_contact, solve_normal, ContactEstimate, InitialState, NormalControl,
    NormalProblem, NormalSolution, Preconditioner, SolverParams, UniformGrid,
};
use contact_rs::tangential::{
    solve_steady_rolling, Creepage, ElementState, SteadyRollingProblem, SteadyRollingSolverParams,
    TangentialSolution,
};
use std::collections::HashMap;
use std::path::PathBuf;
use support::{assert_full, difference, exceeds, gap, worst};

const EPS: f64 = f64::EPSILON;
/// module 1 用 h = 1e30 标出平面形状之外的单元（`m_sdis.f90:466-473`，IPLAN = 4）。
const PLANFORM_H: f64 = 1e29;

fn data_dir() -> PathBuf {
    match std::env::var("CONTACT_WR_PATCH_DIR") {
        Ok(d) => PathBuf::from(d),
        Err(_) => [env!("CARGO_MANIFEST_DIR"), "tests", "data", "wr_patch"]
            .iter()
            .collect(),
    }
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

type Key = (String, String);

struct Scalars {
    fn_: f64,
    fx: f64,
    fy: f64,
    mz: f64,
}

struct Patch {
    name: String,
    run: String,
    eps: f64,
    mx: usize,
    my: usize,
    xc1: f64,
    yc1: f64,
    dx: f64,
    dy: f64,
    ga: f64,
    nu: f64,
    ak: f64,
    mu: f64,
    creep: Creepage,
    chi: f64,
    xcp_pot: f64,
    ycp_pot: f64,
    pen: f64,
    m1: Scalars,
    m3: Scalars,
    m3_itnorm: usize,
    m3_itgs: usize,
    m3_ntang: usize,
}

impl Patch {
    fn key(&self) -> Key {
        (self.name.clone(), self.run.clone())
    }

    fn tag(&self) -> String {
        format!("{}/{}", self.name, self.run)
    }

    fn n(&self) -> usize {
        self.mx * self.my
    }

    fn grid(&self) -> UniformGrid {
        UniformGrid {
            mx: self.mx,
            my: self.my,
            dx: self.dx,
            dy: self.dy,
        }
    }
}

/// 接触单元上的解（其余单元为外部、面力为零）。
struct Fields {
    el: Vec<u8>,
    pn: Vec<f64>,
    px: Vec<f64>,
    py: Vec<f64>,
}

struct Data {
    patches: Vec<Patch>,
    h: HashMap<Key, Vec<f64>>,
    m1: HashMap<Key, Fields>,
    m3: HashMap<Key, Fields>,
}

fn read_fields(name: &str, sizes: &HashMap<Key, (usize, usize)>) -> HashMap<Key, Fields> {
    let t = Table::read(name);
    let mut out: HashMap<Key, Fields> = HashMap::new();
    for r in &t.rows {
        let k = (t.s(r, "patch").to_string(), t.s(r, "run").to_string());
        let (mx, my) = sizes[&k];
        let f = out.entry(k).or_insert_with(|| Fields {
            el: vec![0; mx * my],
            pn: vec![0.0; mx * my],
            px: vec![0.0; mx * my],
            py: vec![0.0; mx * my],
        });
        let i = t.u(r, "ix") + mx * t.u(r, "iy");
        f.el[i] = t.u(r, "el") as u8;
        f.pn[i] = t.f(r, "pn");
        f.px[i] = t.f(r, "px");
        f.py[i] = t.f(r, "py");
    }
    out
}

fn load() -> Data {
    let t = Table::read("patches.csv");
    let scalars = |r: &[String], pfx: &str| Scalars {
        fn_: t.f(r, &format!("{pfx}_fn")),
        fx: t.f(r, &format!("{pfx}_fx")),
        fy: t.f(r, &format!("{pfx}_fy")),
        mz: t.f(r, &format!("{pfx}_mz")),
    };
    let patches: Vec<Patch> = t
        .rows
        .iter()
        .map(|r| {
            assert_eq!(t.s(r, "m1_ierror"), "0", "module 1 报错");
            assert_eq!(t.s(r, "m3_ierror"), "0", "module 3 重算报错");
            Patch {
                name: t.s(r, "patch").to_string(),
                run: t.s(r, "run").to_string(),
                eps: t.f(r, "eps"),
                mx: t.u(r, "mx"),
                my: t.u(r, "my"),
                xc1: t.f(r, "xc1"),
                yc1: t.f(r, "yc1"),
                dx: t.f(r, "dx"),
                dy: t.f(r, "dy"),
                ga: t.f(r, "ga"),
                nu: t.f(r, "nu"),
                ak: t.f(r, "ak"),
                mu: t.f(r, "mu"),
                creep: Creepage {
                    cksi: t.f(r, "cksi"),
                    ceta: t.f(r, "ceta"),
                    cphi: t.f(r, "cphi"),
                },
                chi: t.f(r, "chi"),
                xcp_pot: t.f(r, "xcp_pot"),
                ycp_pot: t.f(r, "ycp_pot"),
                pen: t.f(r, "pen"),
                m1: scalars(r, "m1"),
                m3: scalars(r, "m3"),
                m3_itnorm: t.u(r, "m3_itnorm"),
                m3_itgs: t.u(r, "m3_itgs"),
                m3_ntang: t.u(r, "m3_ntang"),
            }
        })
        .collect();
    let sizes: HashMap<Key, (usize, usize)> =
        patches.iter().map(|p| (p.key(), (p.mx, p.my))).collect();
    let ht = Table::read("h.csv");
    let mut h: HashMap<Key, Vec<f64>> = HashMap::new();
    for r in &ht.rows {
        let k = (ht.s(r, "patch").to_string(), ht.s(r, "run").to_string());
        let (mx, my) = sizes[&k];
        let v = h.entry(k).or_insert_with(|| vec![f64::NAN; mx * my]);
        v[ht.u(r, "ix") + mx * ht.u(r, "iy")] = ht.f(r, "h");
    }
    for (k, v) in &h {
        assert!(v.iter().all(|x| !x.is_nan()), "{k:?}: h 不完整");
    }
    Data {
        m1: read_fields("m1_fields.csv", &sizes),
        m3: read_fields("m3_fields.csv", &sizes),
        patches,
        h,
    }
}

/// 子接触斑合并后的计算接触斑（IPLAN = 4）不在本步范围内，以 h 中是否有 1e30 判别。
fn single_region(d: &Data, p: &Patch) -> bool {
    d.h[&p.key()].iter().all(|&v| v < PLANFORM_H)
}

fn influence(p: &Patch) -> InfluenceMatrix {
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

struct Solution {
    normal: NormalSolution,
    roll: TangentialSolution,
}

/// 与库的 module 3 路径相同：I = 0 时先用 eldiv0 估计初始接触集，再以给定压入量求法向解，
/// 然后做稳态滚动。自旋中心并入网格原点（规格 3 节）。
fn solve(p: &Patch, h: &[f64], cf: &InfluenceMatrix) -> Solution {
    let mask = estimate_initial_contact(&ContactEstimate {
        grid: p.grid(),
        h,
        control: NormalControl::Penetration(p.pen),
        shear_modulus: p.ga,
        nu: p.nu,
        radius: 1.0,
    })
    .unwrap_or_else(|e| panic!("{}: eldiv0 失败: {e:?}", p.tag()));
    let zeros = vec![0.0; p.n()];
    let normal = solve_normal(&NormalProblem {
        grid: p.grid(),
        h,
        influence: cf,
        shear_modulus: p.ga,
        control: NormalControl::Penetration(p.pen),
        solver: SolverParams {
            maxcg: 999,
            eps: p.eps,
            preconditioner: Preconditioner::Fft,
            convolution: Convolution::Fft,
        },
        initial: Some(InitialState {
            in_contact: &mask,
            pressure: &zeros,
        }),
    })
    .unwrap_or_else(|e| panic!("{}: 法向求解失败: {e:?}", p.tag()));
    let roll = solve_steady_rolling(&SteadyRollingProblem {
        grid: p.grid(),
        x0: p.xc1 - p.xcp_pot,
        y0: p.yc1 - p.ycp_pot,
        influence: cf,
        shear_modulus: p.ga,
        normal_pressure: &normal.pressure,
        in_contact: &normal.in_contact,
        friction: p.mu,
        creepage: p.creep,
        chi: p.chi,
        solver: SteadyRollingSolverParams {
            maxgs: 999,
            maxin: 100,
            eps: p.eps,
        },
    })
    .unwrap_or_else(|e| panic!("{}: 稳态滚动求解失败: {e}", p.tag()));
    assert_full(&roll, p.n());
    Solution { normal, roll }
}

fn state_code(s: ElementState) -> u8 {
    match s {
        ElementState::Exterior => 0,
        ElementState::Adhesion => 1,
        ElementState::Slip => 2,
    }
}

/// 接触单元到滚动方向原点与自旋中心的最大距离，用于 Mz 的容差。
fn r_max(p: &Patch, con: &[bool]) -> f64 {
    let mut r: f64 = 0.0;
    for i in (0..p.n()).filter(|&i| con[i]) {
        r = r.max((p.xc1 - p.xcp_pot + ((i % p.mx) as f64) * p.dx).abs());
        r = r.max((p.yc1 - p.ycp_pot + ((i / p.mx) as f64) * p.dy).abs());
    }
    r
}

struct Diff {
    states: usize,
    dpn: f64,
    dq: f64,
    pmax: f64,
}

/// 统一判据（规格 4.3 节）：单元状态相同；|Δpn| ≤ 100·eps·pmax，|Δq| ≤ 100·eps·μ·pmax；
/// Fn 相对差 ≤ 100·eps，Fx、Fy ≤ 100·eps·μ·Fn，Mz ≤ 100·eps·μ·Fn·r_max。eps 为本次运行的求解器容差。
fn compare(
    tag: &str,
    p: &Patch,
    sol: &Solution,
    f: &Fields,
    s: &Scalars,
    errs: &mut Vec<String>,
) -> Diff {
    let n = p.n();
    let states = (0..n)
        .filter(|&i| state_code(sol.roll.state[i]) != f.el[i])
        .count();
    let pmax = f.pn.iter().cloned().fold(0.0, worst);
    let dpn = difference(&sol.normal.pressure, &f.pn);
    let dq = difference(&sol.roll.px, &f.px).max(difference(&sol.roll.py, &f.py));
    if states != 0 {
        errs.push(format!("{tag}: {states} 个单元状态不同"));
    }
    if exceeds(dpn, 100.0 * p.eps * pmax) {
        errs.push(format!("{tag}: |Δpn|/pmax = {:e}", dpn / pmax));
    }
    if exceeds(dq, 100.0 * p.eps * p.mu * pmax) {
        errs.push(format!("{tag}: |Δq|/(μ·pmax) = {:e}", dq / (p.mu * pmax)));
    }
    let tf = 100.0 * p.eps * p.mu * s.fn_;
    if exceeds(gap(sol.normal.fn_total, s.fn_), 100.0 * p.eps * s.fn_) {
        errs.push(format!("{tag}: Fn {} vs {}", sol.normal.fn_total, s.fn_));
    }
    if exceeds(gap(sol.roll.fx, s.fx), tf) {
        errs.push(format!("{tag}: Fx {} vs {}", sol.roll.fx, s.fx));
    }
    if exceeds(gap(sol.roll.fy, s.fy), tf) {
        errs.push(format!("{tag}: Fy {} vs {}", sol.roll.fy, s.fy));
    }
    if exceeds(
        gap(sol.roll.mz, s.mz),
        tf * r_max(p, &sol.normal.in_contact),
    ) {
        errs.push(format!("{tag}: Mz {} vs {}", sol.roll.mz, s.mz));
    }
    Diff {
        states,
        dpn,
        dq,
        pmax,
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

// ---------------------------------------------------------------------------------------------
// T-W1：对照 Fortran 的 module 3 重算（同一问题、同一起点）

#[test]
fn t_w1_matches_fortran_module3_replay() {
    let d = load();
    let mut errs = Vec::new();
    let mut checked = 0;
    for p in d.patches.iter().filter(|p| single_region(&d, p)) {
        let cf = influence(p);
        let sol = solve(p, &d.h[&p.key()], &cf);
        let tag = format!("{} 对 module 3", p.tag());
        let df = compare(&tag, p, &sol, &d.m3[&p.key()], &p.m3, &mut errs);
        let (itn, itgs, ntang) = (
            sol.normal.iterations,
            sol.roll.inner_iterations,
            sol.roll.tang_iterations,
        );
        if itn.abs_diff(p.m3_itnorm) > 1
            || itgs.abs_diff(p.m3_itgs) > 1
            || ntang.abs_diff(p.m3_ntang) > 1
        {
            errs.push(format!(
                "{tag}: 迭代 NormCG {itn} / SteadyGS {itgs} / TANG {ntang}，Fortran {} / {} / {}",
                p.m3_itnorm, p.m3_itgs, p.m3_ntang
            ));
        }
        println!(
            "{tag:22} |Δpn|/pmax {:.2e}  |Δq|/(μ·pmax) {:.2e}  占限值 {:.1e}  it {itn}/{itgs}/{ntang}（F {}/{}/{}）",
            df.dpn / df.pmax,
            df.dq / (p.mu * df.pmax),
            (df.dpn / df.pmax).max(df.dq / (p.mu * df.pmax)) / (100.0 * p.eps),
            p.m3_itnorm,
            p.m3_itgs,
            p.m3_ntang
        );
        checked += 1;
    }
    assert!(checked > 0, "没有可检查的接触斑");
    println!("T-W1：检查 {checked} 个接触斑运行");
    report(errs);
}

// ---------------------------------------------------------------------------------------------
// T-W2：对照 module 1 自己的解（起点不同：module 1 在轮对高度的迭代中热启动）

#[test]
fn t_w2_consistent_with_module1() {
    let d = load();
    let mut errs = Vec::new();
    let mut checked = 0;
    for p in d.patches.iter().filter(|p| single_region(&d, p)) {
        let cf = influence(p);
        let sol = solve(p, &d.h[&p.key()], &cf);
        let tag = format!("{} 对 module 1", p.tag());
        let df = compare(&tag, p, &sol, &d.m1[&p.key()], &p.m1, &mut errs);
        println!(
            "{tag:22} 状态差 {}  |Δpn|/pmax {:.2e}  |Δq|/(μ·pmax) {:.2e}  ΔFn/Fn {:.1e}",
            df.states,
            df.dpn / df.pmax,
            df.dq / (p.mu * df.pmax),
            (sol.normal.fn_total - p.m1.fn_).abs() / p.m1.fn_
        );
        checked += 1;
    }
    assert!(checked > 0, "没有可检查的接触斑");
    println!("T-W2：检查 {checked} 个接触斑运行");
    report(errs);
}

// ---------------------------------------------------------------------------------------------
// T-W3：不依赖 Fortran 的物理检查（r2）

/// 独立的离散法向位移：u_i = Σ_j cf(i−j,3,3)·p_j / G，直接求和。
fn displacement(p: &Patch, cf: &InfluenceMatrix, pn: &[f64]) -> Vec<f64> {
    let (mx, my) = (p.mx, p.my);
    let loaded: Vec<(isize, isize, f64)> = pn
        .iter()
        .enumerate()
        .filter(|(_, &v)| v != 0.0)
        .map(|(j, &v)| ((j % mx) as isize, (j / mx) as isize, v))
        .collect();
    (0..mx * my)
        .map(|i| {
            let (ix, iy) = ((i % mx) as isize, (i / mx) as isize);
            loaded
                .iter()
                .map(|&(jx, jy, v)| cf.get(ix - jx, iy - jy, 3, 3) * v)
                .sum::<f64>()
                / p.ga
        })
        .collect()
}

#[test]
fn t_w3_contact_conditions_independent() {
    let d = load();
    let mut errs = Vec::new();
    for p in d
        .patches
        .iter()
        .filter(|p| p.run == "r2" && single_region(&d, p))
    {
        let h = &d.h[&p.key()];
        let cf = influence(p);
        let sol = solve(p, h, &cf);
        let tag = p.tag();
        let pn = &sol.normal.pressure;
        let con = &sol.normal.in_contact;
        let u = displacement(p, &cf, pn);
        // 变形后间隙 e = h − pen + u：接触单元 e = 0，外部单元 e ≥ 0
        let (mut e_con, mut e_ext): (f64, f64) = (0.0, f64::NEG_INFINITY);
        for i in 0..p.n() {
            let e = h[i] - p.pen + u[i];
            if con[i] {
                e_con = worst(e_con, e.abs());
                if pn[i].is_nan() || pn[i] <= 0.0 {
                    errs.push(format!("{tag}: 接触单元 {i} 压力 {}", pn[i]));
                }
            } else {
                e_ext = if e.is_nan() {
                    f64::INFINITY
                } else {
                    e_ext.max(-e)
                };
                if pn[i] != 0.0 || sol.roll.px[i] != 0.0 || sol.roll.py[i] != 0.0 {
                    errs.push(format!("{tag}: 外部单元 {i} 面力非零"));
                }
            }
        }
        let tol_e = 100.0 * p.eps * p.pen;
        if exceeds(e_con, tol_e) || exceeds(e_ext, tol_e) {
            errs.push(format!(
                "{tag}: 间隙 max|e|接触 {e_con:e}，max(−e)外部 {e_ext:e}，限值 {tol_e:e}"
            ));
        }
        let fsum: f64 = pn.iter().sum::<f64>() * p.dx * p.dy;
        if exceeds(gap(fsum, sol.normal.fn_total), 16.0 * EPS * fsum) {
            errs.push(format!(
                "{tag}: Fn {} 与 Σpn·dA {fsum} 不符",
                sol.normal.fn_total
            ));
        }
        // 库仑条件：滑移区 |q| = μ·p，粘着区 |q| ≤ μ·p
        let (mut bound, mut adh): (f64, f64) = (0.0, 0.0);
        for i in (0..p.n()).filter(|&i| con[i]) {
            let q = sol.roll.px[i].hypot(sol.roll.py[i]);
            let g = p.mu * pn[i];
            match sol.roll.state[i] {
                ElementState::Slip => bound = worst(bound, (q - g).abs() / g),
                ElementState::Adhesion => adh = worst(adh, q / g),
                ElementState::Exterior => errs.push(format!("{tag}: 接触单元 {i} 切向状态为外部")),
            }
        }
        if exceeds(bound, 8.0 * EPS) || exceeds(adh, 1.0 + 8.0 * EPS) {
            errs.push(format!(
                "{tag}: 滑移区 ||q|-μp|/(μp) {bound:e}，粘着区 |q|/(μp) {adh}"
            ));
        }
        println!(
            "{tag:10} 间隙 |e|接触/pen {:.1e}  max(−e)外部/pen {:.1e}  滑移区偏差 {bound:.1e}  粘着区 |q|/(μp) {adh:.4}",
            e_con / p.pen,
            e_ext / p.pen
        );
    }
    report(errs);
}

// ---------------------------------------------------------------------------------------------
// T-W4：范围检查。子接触斑合并的计算接触斑（IPLAN = 4）不在本步范围内，须逐一列出。

#[test]
fn t_w4_scope_is_explicit() {
    let d = load();
    let skipped: Vec<String> = d
        .patches
        .iter()
        .filter(|p| !single_region(&d, p))
        .map(Patch::tag)
        .collect();
    let total = d.patches.len();
    println!(
        "共 {total} 个接触斑运行，单区域 {}，跳过（IPLAN = 4）{}：{skipped:?}",
        total - skipped.len(),
        skipped.len()
    );
    // 跳过的只能是含平面形状限制的接触斑；单区域的接触斑在 h 中不得出现 1e30
    for p in &d.patches {
        let h = &d.h[&p.key()];
        let n_plan = h.iter().filter(|&&v| v >= PLANFORM_H).count();
        assert!(
            n_plan == 0 || n_plan < h.len(),
            "{}: 全部单元都在平面形状之外",
            p.tag()
        );
    }
    assert!(total > skipped.len(), "没有单区域的接触斑");
}
