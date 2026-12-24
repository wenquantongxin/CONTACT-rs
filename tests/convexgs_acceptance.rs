//! 稳态滚动 ConvexGS 验收：对照 Fortran 库基线，并与 SteadyGS 互校。
//!
//! 数据来源：`tests/data/convexgs/*.csv`，由 `tools/fortran_ref/gen_convexgs_golden.py`
//! 通过 CONTACT 库接口生成。A、D 组指定使用 ConvexGS（G = 2），B、C 组的接触区触及尾缘，
//! 库自动由 SteadyGS 改用 ConvexGS（G = 0）。
//!
//! 判据与容差依据见 `docs/migration/specs/convexgs.md` 第 6 节。
//! 运行 `cargo test --release --test convexgs_acceptance -- --nocapture` 查看统计结果。

use contact_rs::influence::{elastic_piecewise_constant, ElasticParams, GridSpec, InfluenceMatrix};
use contact_rs::module3::{
    solve_patch, HertzGeometry, NormalControl, PatchProblem, PotentialContact, UniformGrid,
};
use contact_rs::profile::{read_simpack_file, ProfileOptions};
use contact_rs::tangential::{
    solve_steady_rolling, solve_steady_rolling_with_algorithm, Creepage, ElementState, GdParams,
    GdStats, RollingAlgorithm, SteadyRollingProblem, SteadyRollingSolverParams, TangentialError,
    TangentialSolution,
};
use contact_rs::wheelrail::{
    solve_at_position_with_patch_forces, Module1Params, SearchParams, Side, TrackParams,
    WheelRailProblem, WheelsetParams, WheelsetState,
};
use std::collections::HashMap;
use std::f64::consts::PI;
use std::path::PathBuf;

fn repo(parts: &[&str]) -> PathBuf {
    let mut path = PathBuf::from(env!("CARGO_MANIFEST_DIR"));
    path.extend(parts);
    path
}

type Row = HashMap<String, String>;

fn table(name: &str) -> Vec<Row> {
    let path = repo(&["tests", "data", "convexgs", name]);
    let text = std::fs::read_to_string(&path)
        .unwrap_or_else(|e| panic!("无法读取 {}: {e}", path.display()));
    let mut lines = text
        .lines()
        .filter(|l| !l.starts_with('#') && !l.trim().is_empty());
    let cols: Vec<_> = lines.next().expect("表头").split(',').collect();
    lines
        .map(|l| {
            cols.iter()
                .map(|c| c.to_string())
                .zip(l.split(',').map(str::to_string))
                .collect()
        })
        .collect()
}

fn f(r: &Row, c: &str) -> f64 {
    r[c].parse()
        .unwrap_or_else(|e| panic!("列 {c} = {:?}: {e}", r[c]))
}

fn u(r: &Row, c: &str) -> usize {
    r[c].parse()
        .unwrap_or_else(|e| panic!("列 {c} = {:?}: {e}", r[c]))
}

/// 一次运行的全部参照量。场按全网格展开。
struct Run {
    case: Row,
    tag: String,
    eps: f64,
    result: Row,
    grid: UniformGrid,
    el: Vec<u8>,
    /// 依次为 pn、px、py、sx、sy。
    fields: [Vec<f64>; 5],
    history: Vec<Row>,
}

fn runs() -> Vec<Run> {
    let cases: HashMap<String, Row> = table("cases.csv")
        .into_iter()
        .map(|r| (r["case"].clone(), r))
        .collect();
    let mut runs: Vec<Run> = table("results.csv")
        .into_iter()
        .map(|result| {
            let case = cases[&result["case"]].clone();
            let grid = UniformGrid {
                mx: u(&case, "mx"),
                my: u(&case, "my"),
                dx: f(&case, "dx"),
                dy: f(&case, "dy"),
            };
            let n = grid.mx * grid.my;
            Run {
                tag: format!("{}/{}", result["case"], result["run"]),
                eps: f(&result, "eps"),
                case,
                result,
                grid,
                el: vec![0; n],
                fields: std::array::from_fn(|_| vec![0.; n]),
                history: vec![],
            }
        })
        .collect();
    let index: HashMap<String, usize> = runs
        .iter()
        .enumerate()
        .map(|(i, r)| (r.tag.clone(), i))
        .collect();
    for row in table("fields.csv") {
        let run = &mut runs[index[&format!("{}/{}", row["case"], row["run"])]];
        let i = u(&row, "ix") + run.grid.mx * u(&row, "iy");
        run.el[i] = u(&row, "el") as u8;
        for (field, name) in run.fields.iter_mut().zip(["pn", "px", "py", "sx", "sy"]) {
            field[i] = f(&row, name);
        }
    }
    for row in table("history.csv") {
        runs[index[&format!("{}/{}", row["case"], row["run"])]]
            .history
            .push(row);
    }
    runs
}

fn elastic(g: UniformGrid, nu: f64) -> InfluenceMatrix {
    elastic_piecewise_constant(
        ElasticParams { ak: 0., nu },
        GridSpec {
            mx: g.mx,
            my: g.my,
            dx: g.dx,
            dy: g.dy,
            xshift: 0.,
            yshift: 0.,
        },
    )
    .expect("影响系数")
}

fn creepage(r: &Row) -> Creepage {
    Creepage {
        cksi: f(r, "cksi"),
        ceta: f(r, "ceta"),
        cphi: f(r, "cphi"),
    }
}

impl Run {
    fn requested(&self) -> Option<RollingAlgorithm> {
        (self.case["g_digit"] == "2").then(|| RollingAlgorithm::ConvexGs {
            omegah: f(&self.case, "omegah"),
            omegas: f(&self.case, "omegas"),
        })
    }

    fn mask(&self) -> Vec<bool> {
        self.el.iter().map(|&e| e != 0).collect()
    }

    fn problem<'a>(
        &'a self,
        influence: &'a InfluenceMatrix,
        mask: &'a [bool],
    ) -> SteadyRollingProblem<'a> {
        SteadyRollingProblem {
            grid: self.grid,
            x0: f(&self.case, "x0"),
            y0: f(&self.case, "y0"),
            influence,
            shear_modulus: f(&self.case, "ga"),
            normal_pressure: &self.fields[0],
            in_contact: mask,
            friction: f(&self.case, "mu"),
            creepage: creepage(&self.case),
            chi: f(&self.case, "chi"),
            solver: SteadyRollingSolverParams {
                maxgs: u(&self.case, "maxgs"),
                maxin: u(&self.case, "maxin"),
                eps: self.eps,
            },
        }
    }
}

/// 尾缘有接触的问题由缺省算法自动转用 ConvexGS，G = 2 的问题指定 ConvexGS。
fn solve(p: &SteadyRollingProblem<'_>, algorithm: Option<RollingAlgorithm>) -> TangentialSolution {
    match algorithm {
        None => solve_steady_rolling(p),
        Some(a) => solve_steady_rolling_with_algorithm(p, None, a, &mut GdStats::default()),
    }
    .expect("稳态滚动求解")
}

fn code(s: ElementState) -> u8 {
    match s {
        ElementState::Exterior => 0,
        ElementState::Adhesion => 1,
        ElementState::Slip => 2,
    }
}

fn largest(v: &[f64]) -> f64 {
    v.iter().fold(0., |a, x| x.abs().max(a))
}

fn difference(a: &[f64], b: &[f64]) -> f64 {
    a.iter()
        .zip(b)
        .map(|(x, y)| (x - y).abs())
        .fold(0., f64::max)
}

// ---------------------------------------------------------------------------------------------
// T-V1、T-V2：给定库的法向解

const LIMIT: f64 = 1e-11;

#[test]
fn t_v1_solution_matches_library() {
    let mut worst = 0f64;
    let mut count = 0;
    for run in runs().iter().filter(|r| r.case["case"] != "D2_diverge") {
        let tag = &run.tag;
        let cs = elastic(run.grid, f(&run.case, "nu"));
        let mask = run.mask();
        let p = run.problem(&cs, &mask);
        let sol = solve(&p, run.requested());
        let el: Vec<_> = sol.state.iter().map(|&s| code(s)).collect();
        let changed = el.iter().zip(&run.el).filter(|(a, b)| a != b).count();
        assert_eq!(changed, 0, "{tag}：{changed} 个单元的状态不同");
        assert_eq!(sol.tang_iterations, u(&run.result, "ittang"), "{tag}：TANG");
        assert_eq!(sol.history.len(), run.history.len(), "{tag}：扫描数");
        let [_, px, py, sx, sy] = &run.fields;
        let qmax = largest(px).max(largest(py));
        for (h, row) in sol.history.iter().zip(&run.history) {
            assert_eq!(
                (h.iteration, h.adhesion, h.slip),
                (u(row, "itgs"), u(row, "nadh"), u(row, "nslip")),
                "{tag}：第 {} 次扫描",
                h.iteration
            );
            // 日志只有三位有效数字
            for (value, logged) in [(h.dif, f(row, "dif")), (h.difid, f(row, "difid"))] {
                assert!(
                    (value - logged).abs() <= 6e-3 * logged + LIMIT * qmax,
                    "{tag}：第 {} 次扫描的收敛量 {value} 与日志 {logged}",
                    h.iteration
                );
            }
        }
        let dq = difference(&sol.px, px).max(difference(&sol.py, py)) / qmax;
        let c = creepage(&run.case);
        let reach =
            0.5 * (run.grid.mx as f64 * run.grid.dx).hypot(run.grid.my as f64 * run.grid.dy);
        let smax = largest(sx)
            .max(largest(sy))
            .max(c.cksi.abs().max(c.ceta.abs()) + reach * c.cphi.abs());
        let ds = difference(&sol.sx, sx).max(difference(&sol.sy, sy)) / smax;
        let friction = f(&run.case, "mu") * f(&run.result, "fn");
        let df = (sol.fx - f(&run.result, "fx"))
            .abs()
            .max((sol.fy - f(&run.result, "fy")).abs())
            / friction;
        // 库把很小的力矩输出为零
        let dm = (sol.mz - f(&run.result, "mz")).abs() / (friction * reach);
        println!("T-V1 {tag}：|Δq| {dq:.1e}，|Δs| {ds:.1e}，|ΔF| {df:.1e}，|ΔM| {dm:.1e}");
        for (what, value) in [("面力", dq), ("滑移", ds), ("力", df)] {
            assert!(value <= LIMIT, "{tag}：{what}相差 {value:e}");
        }
        assert!(dm <= LIMIT.max(0.5 * run.eps), "{tag}：力矩相差 {dm:e}");
        assert_eq!(sol.converged, u(&run.case, "maxgs") >= 999, "{tag}");
        worst = worst.max(dq);
        count += 1;
    }
    assert_eq!(count, 23, "运行数");
    println!("T-V1：{count} 次运行，面力最多相差 {worst:.1e}·qmax");
}

#[test]
fn t_v2_divergence_is_reported() {
    let runs = runs();
    let run = runs
        .iter()
        .find(|r| r.case["case"] == "D2_diverge")
        .expect("发散算例");
    let cs = elastic(run.grid, f(&run.case, "nu"));
    let mask = run.mask();
    let sol = solve(&run.problem(&cs, &mask), run.requested());
    assert!(!sol.converged);
    // 每次调用都达到扫描上限，TANG 循环按 T5、T7 改变划分后重新求解
    assert_eq!(sol.tang_iterations, u(&run.result, "ittang"));
    assert_eq!(sol.history.len(), run.history.len());
    for (h, row) in sol.history.iter().zip(&run.history) {
        assert_eq!(
            (h.iteration, h.adhesion, h.slip),
            (u(row, "itgs"), u(row, "nadh"), u(row, "nslip")),
            "第 {} 轮第 {} 次扫描",
            h.call,
            h.iteration
        );
    }
    let el: Vec<_> = sol.state.iter().map(|&s| code(s)).collect();
    assert_eq!(el, run.el, "单元状态");
    let [_, px, py, _, _] = &run.fields;
    let qmax = largest(px).max(largest(py));
    let dq = difference(&sol.px, px).max(difference(&sol.py, py)) / qmax;
    println!(
        "T-V2：{} 轮共 {} 次扫描，计数与库相同，面力相差 {dq:.1e}·qmax",
        sol.tang_iterations,
        sol.history.len()
    );
    assert!(dq <= 1e-9, "面力相差 {dq:e}");
}

// ---------------------------------------------------------------------------------------------
// T-V3、T-V4：与 SteadyGS 互校

struct Random(u64);

impl Random {
    fn unit(&mut self) -> f64 {
        self.0 ^= self.0 << 13;
        self.0 ^= self.0 >> 7;
        self.0 ^= self.0 << 17;
        (self.0 >> 11) as f64 / (1u64 << 53) as f64
    }
    fn range(&mut self, a: f64, b: f64) -> f64 {
        a + (b - a) * self.unit()
    }
    fn int(&mut self, a: usize, b: usize) -> usize {
        a + (self.unit() * (b - a + 1) as f64) as usize
    }
}

/// 随机接触区：一到三个椭圆压力分布之和，去掉零散单元。`free` 列留在接触区外。
fn contact(r: &mut Random, g: UniformGrid, free: &[usize]) -> (Vec<f64>, Vec<bool>) {
    let mut pn = vec![0.; g.mx * g.my];
    for _ in 0..r.int(1, 3) {
        let (cx, cy) = (r.range(0., g.mx as f64), r.range(0., g.my as f64));
        let (ax, ay) = (r.range(2., g.mx as f64), r.range(1., g.my as f64));
        let p0 = r.range(200., 1500.);
        for (i, p) in pn.iter_mut().enumerate() {
            let x = ((i % g.mx) as f64 + 0.5 - cx) / ax;
            let y = ((i / g.mx) as f64 + 0.5 - cy) / ay;
            *p += p0 * (1. - x * x - y * y).max(0.).sqrt();
        }
    }
    for (i, p) in pn.iter_mut().enumerate() {
        if free.contains(&(i % g.mx)) || r.unit() < 0.02 {
            *p = 0.;
        }
    }
    let mask = pn.iter().map(|&p| p > 0.).collect();
    (pn, mask)
}

/// 两个解的面力在容差内相同。粘滑状态只允许在两解都处于库仑界上、滑移都可忽略时不同。
fn assert_same(tag: &str, bound: &[f64], a: &TangentialSolution, b: &TangentialSolution) -> f64 {
    assert!(a.converged && b.converged, "{tag}：未收敛");
    let qmax = largest(&b.px).max(largest(&b.py));
    let smax = largest(&b.sx).max(largest(&b.sy));
    let dq = difference(&a.px, &b.px).max(difference(&a.py, &b.py)) / qmax;
    assert!(dq <= 1e-9, "{tag}：面力相差 {dq:e}");
    for i in 0..bound.len() {
        if a.state[i] == b.state[i] {
            continue;
        }
        println!("{tag}：单元 {i} 处于粘滑分界上，两解的状态不同");
        for s in [a, b] {
            let gap = (s.px[i].hypot(s.py[i]) - bound[i]).abs();
            let slip = s.sx[i].hypot(s.sy[i]);
            assert!(
                gap <= 1e-8 * bound[i] && slip <= 1e-8 * smax,
                "{tag}：单元 {i} 的状态不同，{:?} 与 {:?}",
                a.state[i],
                b.state[i]
            );
        }
    }
    dq
}

fn random_problem<'a>(
    r: &mut Random,
    grid: UniformGrid,
    influence: &'a InfluenceMatrix,
    pn: &'a [f64],
    mask: &'a [bool],
    chi: f64,
) -> SteadyRollingProblem<'a> {
    let s = 10f64.powf(r.range(-4., -2.5));
    SteadyRollingProblem {
        grid,
        x0: r.range(-5., 0.),
        y0: r.range(-5., 0.),
        influence,
        shear_modulus: 82_000.,
        normal_pressure: pn,
        in_contact: mask,
        friction: r.range(0.1, 0.5),
        creepage: Creepage {
            cksi: s * r.range(-1., 1.),
            ceta: s * r.range(-1., 1.),
            cphi: 0.1 * s * r.range(-1., 1.),
        },
        chi,
        solver: SteadyRollingSolverParams {
            maxgs: 5000,
            maxin: 50,
            eps: 1e-12,
        },
    }
}

fn random_grid(r: &mut Random) -> UniformGrid {
    UniformGrid {
        mx: r.int(5, 34),
        my: r.int(1, 26),
        dx: 0.3,
        dy: 0.3 * r.range(0.5, 2.),
    }
}

#[test]
fn t_v3_agrees_with_steady_gs() {
    let half = RollingAlgorithm::ConvexGs {
        omegah: 0.5,
        omegas: 0.5,
    };
    let mut worst = 0f64;
    let mut count = 0;
    for seed in 1..=60 {
        let mut r = Random(seed * 7919);
        let g = random_grid(&mut r);
        let chi = if seed % 2 == 0 { 0. } else { PI };
        let tail = if seed % 2 == 0 { 0 } else { g.mx - 1 };
        let (pn, mask) = contact(&mut r, g, &[tail]);
        if !mask.contains(&true) {
            continue;
        }
        let cs = elastic(g, 0.28);
        let p = random_problem(&mut r, g, &cs, &pn, &mask, chi);
        let bound: Vec<_> = pn.iter().map(|v| p.friction * v).collect();
        let (steady, convex) = (solve(&p, None), solve(&p, Some(half)));
        worst = worst.max(assert_same(
            &format!("种子 {seed}"),
            &bound,
            &convex,
            &steady,
        ));
        count += 1;
    }
    assert!(count >= 50, "有接触的问题只有 {count} 个");
    println!("T-V3：{count} 个随机问题，面力最多相差 {worst:.1e}·qmax");
}

#[test]
fn t_v4_agrees_with_steady_gs_on_padded_grid() {
    let mut worst = 0f64;
    let mut count = 0;
    for seed in 1..=60 {
        let mut r = Random(seed * 104_729);
        let g = random_grid(&mut r);
        let forward = seed % 2 == 0;
        let (chi, tail) = if forward { (0., 0) } else { (PI, g.mx - 1) };
        let (pn, mask) = contact(&mut r, g, &[]);
        if !(0..g.my).any(|iy| mask[tail + g.mx * iy]) {
            continue;
        }
        let cs = elastic(g, 0.28);
        let p = random_problem(&mut r, g, &cs, &pn, &mask, chi);
        // 尾缘外补一列空单元，接触区就有了护带
        let wide = UniformGrid { mx: g.mx + 1, ..g };
        let shift = usize::from(forward);
        let cell = |ix: usize, iy: usize| ix + shift + wide.mx * iy;
        let (mut pn2, mut mask2) = (vec![0.; wide.mx * g.my], vec![false; wide.mx * g.my]);
        for iy in 0..g.my {
            for ix in 0..g.mx {
                pn2[cell(ix, iy)] = pn[ix + g.mx * iy];
                mask2[cell(ix, iy)] = mask[ix + g.mx * iy];
            }
        }
        let cs2 = elastic(wide, 0.28);
        let padded = SteadyRollingProblem {
            grid: wide,
            x0: p.x0 - shift as f64 * g.dx,
            influence: &cs2,
            normal_pressure: &pn2,
            in_contact: &mask2,
            ..p
        };
        let convex = solve(&p, None);
        let mut steady = solve(&padded, None);
        // 取回原网格上的部分
        let kept: Vec<_> = (0..g.my)
            .flat_map(|iy| (0..g.mx).map(move |ix| (ix, iy)))
            .map(|(ix, iy)| cell(ix, iy))
            .collect();
        for v in [
            &mut steady.px,
            &mut steady.py,
            &mut steady.sx,
            &mut steady.sy,
        ] {
            *v = kept.iter().map(|&i| v[i]).collect();
        }
        steady.state = kept.iter().map(|&i| steady.state[i]).collect();
        let bound: Vec<_> = pn.iter().map(|v| p.friction * v).collect();
        worst = worst.max(assert_same(
            &format!("种子 {seed}"),
            &bound,
            &convex,
            &steady,
        ));
        count += 1;
    }
    assert!(count >= 30, "触及尾缘的问题只有 {count} 个");
    println!("T-V4：{count} 个随机问题，面力最多相差 {worst:.1e}·qmax");
}

// ---------------------------------------------------------------------------------------------
// T-V5：module 3 全路径

fn gap(run: &Run) -> Vec<f64> {
    let (c, g) = (&run.case, run.grid);
    let bumps: Vec<[f64; 5]> = [
        ["a1", "b1", "xc1", "yc1", "d1"],
        ["a2", "b2", "xc2", "yc2", "d2"],
    ]
    .iter()
    .filter(|names| !c[names[0]].is_empty())
    .map(|names| names.map(|n| f(c, n)))
    .collect();
    (0..g.mx * g.my)
        .map(|i| {
            let x = f(c, "x0") + (i % g.mx) as f64 * g.dx;
            let y = f(c, "y0") + (i / g.mx) as f64 * g.dy;
            bumps
                .iter()
                .map(|[a, b, xc, yc, d]| d + a * (x - xc) * (x - xc) + b * (y - yc) * (y - yc))
                .fold(f64::INFINITY, f64::min)
        })
        .collect()
}

#[test]
fn t_v5_module3_matches_library() {
    let mut count = 0;
    for run in runs().iter().filter(|r| r.case["g_digit"] == "0") {
        let (c, tag) = (&run.case, &run.tag);
        let h = gap(run);
        let potential = if c["geometry"] == "hertz" {
            PotentialContact::Hertz {
                geometry: HertzGeometry::SemiAxes {
                    aa: f(c, "aa"),
                    bb: f(c, "bb"),
                },
                mx: run.grid.mx,
                my: run.grid.my,
                scale: f(c, "scale"),
            }
        } else {
            PotentialContact::Grid {
                grid: run.grid,
                xc1: f(c, "x0"),
                yc1: f(c, "y0"),
                h: &h,
            }
        };
        let control = if c["control"] == "fn" {
            NormalControl::Force(f(c, "value"))
        } else {
            NormalControl::Penetration(f(c, "value"))
        };
        let mu = f(c, "mu");
        let out = solve_patch(&PatchProblem {
            potential,
            control,
            creepage: creepage(c),
            veloc: 30_000.,
            chi: f(c, "chi"),
            shear_modulus: 82_000.,
            poisson: 0.28,
            fstat: mu,
            fkin: mu,
            maxgs: u(c, "maxgs"),
            maxin: u(c, "maxin"),
            maxout: 1,
            eps: run.eps,
        })
        .unwrap_or_else(|e| panic!("{tag}：{e:?}"));
        assert_eq!(out.eldiv, run.el, "{tag}：单元状态");
        assert_eq!(
            out.counts.edge_contacts,
            u(&run.result, "ierror"),
            "{tag}：边界上的接触单元数"
        );
        let [pn, px, py, _, _] = &run.fields;
        let (pmax, qmax) = (largest(pn), largest(px).max(largest(py)));
        let dpn = difference(&out.pn, pn);
        let dq = difference(&out.px, px).max(difference(&out.py, py));
        println!(
            "T-V5 {tag}：|Δpn| {:.1e}·pmax，|Δq| {:.1e}·qmax，边界 {}",
            dpn / pmax,
            dq / qmax,
            out.counts.edge_contacts
        );
        assert!(dpn <= 1e3 * run.eps * pmax, "{tag}：压力相差 {dpn:e}");
        assert!(
            dq <= 1e2 * run.eps * qmax + 2. * mu * dpn,
            "{tag}：面力相差 {dq:e}"
        );
        let load = f(&run.result, "fn");
        for (k, name) in ["fn", "fx", "fy"].iter().enumerate() {
            let d = (out.contact_forces[k] - f(&run.result, name)).abs();
            assert!(d <= 1e3 * run.eps * load, "{tag}：{name} 相差 {d:e}");
        }
        let dpen = (out.pen - f(&run.result, "pen")).abs();
        assert!(
            dpen <= 1e3 * run.eps * out.pen,
            "{tag}：压入量相差 {dpen:e}"
        );
        count += 1;
    }
    assert_eq!(count, 14, "运行数");
}

// ---------------------------------------------------------------------------------------------
// T-V6：入口与算法选择

#[test]
fn t_v6_algorithm_selection() {
    let runs = runs();
    let find = |tag: &str| runs.iter().find(|r| r.tag == tag).expect("运行");
    let run = find("B2_cut/r2");
    let cs = elastic(run.grid, 0.28);
    let mask = run.mask();
    let p = run.problem(&cs, &mask);
    let default = solve(&p, None);

    // GDsteady 遇尾缘接触时与缺省算法相同，并记入统计
    let mut stats = GdStats::default();
    let gd = solve_steady_rolling_with_algorithm(
        &p,
        None,
        RollingAlgorithm::GdSteady(GdParams::default()),
        &mut stats,
    )
    .expect("GDsteady");
    assert_eq!(gd, default);
    assert_eq!(
        (stats.calls, stats.unsupported, stats.fallbacks),
        (0, 1, 1),
        "GDsteady 的统计"
    );

    let convex = |omegah, omegas| RollingAlgorithm::ConvexGs { omegah, omegas };
    assert_eq!(solve(&p, Some(convex(0.5, 0.5))), default);
    let small = find("B6_small/r2");
    let cs6 = elastic(small.grid, 0.28);
    let mask6 = small.mask();
    let p6 = small.problem(&cs6, &mask6);
    assert_eq!(solve(&p6, Some(convex(1., 1.))), solve(&p6, None));

    let refused = |problem: &SteadyRollingProblem<'_>, algorithm| {
        solve_steady_rolling_with_algorithm(problem, None, algorithm, &mut GdStats::default())
            .unwrap_err()
    };
    for (h, s) in [(0., 0.5), (0.5, -1.), (f64::NAN, 0.5), (0.5, f64::INFINITY)] {
        assert_eq!(
            refused(&p, convex(h, s)),
            TangentialError::InvalidSolverParams
        );
    }
    let shifted = elastic_piecewise_constant(
        ElasticParams { ak: 0., nu: 0.28 },
        GridSpec {
            mx: run.grid.mx,
            my: run.grid.my,
            dx: run.grid.dx,
            dy: run.grid.dy,
            xshift: run.grid.dx,
            yshift: 0.,
        },
    )
    .expect("带平移的影响系数");
    assert_eq!(
        refused(
            &SteadyRollingProblem {
                influence: &shifted,
                ..p
            },
            convex(0.5, 0.5)
        ),
        TangentialError::InfluenceNotPlain
    );
    // K ≠ 0 时，无论用哪种求解器都报同一个错误
    let coupled = elastic_piecewise_constant(
        ElasticParams { ak: 0.01, nu: 0.28 },
        GridSpec {
            mx: run.grid.mx,
            my: run.grid.my,
            dx: run.grid.dx,
            dy: run.grid.dy,
            xshift: 0.,
            yshift: 0.,
        },
    )
    .expect("异种材料的影响系数");
    let q = SteadyRollingProblem {
        influence: &coupled,
        ..p
    };
    for algorithm in [RollingAlgorithm::SteadyGs, convex(0.5, 0.5)] {
        assert_eq!(
            refused(&q, algorithm),
            TangentialError::CouplingNotSupported
        );
    }
}

// ---------------------------------------------------------------------------------------------
// T-V7：module 1 按接触斑给定法向力

#[test]
fn t_v7_prescribed_patch_force_reaching_the_edge() {
    let dir = repo(&["tests", "data", "wr_profile", "profiles"]);
    let o = ProfileOptions::default();
    let rail = read_simpack_file(&dir.join("MBench_UIC60_v3.prr"), &o).expect("钢轨型面");
    let wheel = read_simpack_file(&dir.join("MBench_S1002_v3.prw"), &o).expect("车轮型面");
    let problem = WheelRailProblem {
        side: Side::Right,
        rail: &rail,
        wheel: &wheel,
        track: TrackParams {
            gauge_height: 14.,
            track_gauge: 1435.,
            cant: 0.,
            rail_dy: 0.,
            rail_dz: 0.,
            rail_roll: 0.,
        },
        wheelset: WheelsetParams {
            flange_back_dist: 1360.,
            flange_back_pos: -70.,
            nominal_radius: 460.,
        },
        state: WheelsetState {
            s: 0.,
            y: 2.,
            z: 0.1,
            roll: 0.,
            yaw: 0.005,
            pitch: 0.,
            vs: 2000.,
            vy: 0.,
            vz: 0.,
            vroll: 0.,
            vyaw: 0.,
            vpitch: -4.348,
        },
        search: SearchParams {
            dx: 0.4,
            ds: 0.4,
            a_sep: std::f64::consts::FRAC_PI_2,
            d_sep: 8.,
            d_comb: 4.,
            d_turn: None,
            g_miss: -1.,
            npot_max: 20000,
        },
        params: Module1Params {
            shear_modulus: 82_000.,
            poisson: 0.28,
            fstat: 0.3,
            fkin: 0.3,
            maxgs: 999,
            maxin: 100,
            maxnr: 30,
            maxout: 1,
            eps: 1e-8,
            dqrel: 1.,
        },
    };
    // 该位置本身只产生约 29 kN，给定 120 kN 时接触区超出搜索得到的网格
    let load = 120_000.;
    let out = solve_at_position_with_patch_forces(&problem, &[load]).expect("求解");
    let patch = &out.patches[0];
    let [fnorm, fx, fy, _] = patch.contact_forces;
    println!(
        "T-V7：法向 {fnorm:.1} N，切向 {:.1} N，边界上 {} 个单元，{} 次扫描",
        fx.hypot(fy),
        patch.counts.edge_contacts,
        patch.counts.gs_iterations
    );
    assert!((fnorm - load).abs() <= 1e-6 * load);
    assert!(fx.hypot(fy) <= 0.3 * load && fx.hypot(fy) > 0.);
    assert!(patch.counts.edge_contacts > 0);
    assert!(patch.counts.gs_iterations < 999);
}
