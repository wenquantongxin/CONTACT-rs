//! 稳态滚动 ConvexGS 验收：对照 Fortran 库基线，并与 SteadyGS 互校。
//!
//! 数据来源：`tests/data/convexgs/*.csv`，由 `tools/fortran_ref/gen_convexgs_golden.py`
//! 通过 CONTACT 库接口生成。A、D 组指定使用 ConvexGS（G = 2），B、C 组的接触区触及尾缘，
//! 库自动由 SteadyGS 改用 ConvexGS（G = 0）。
//!
//! 判据与容差依据见 `docs/migration/specs/convexgs.md` 第 6 节。
//! 运行 `cargo test --release --test convexgs_acceptance -- --nocapture` 查看统计结果。

mod support;

use contact_rs::influence::{
    elastic_piecewise_constant, Convolution, ElasticParams, GridSpec, InfluenceMatrix,
};
use contact_rs::module3::{
    solve_patch, HertzGeometry, NormalControl, PatchProblem, PotentialContact, UniformGrid,
};
use contact_rs::profile::{read_simpack_file, ProfileOptions};
use contact_rs::tangential::{
    solve_steady_rolling, solve_steady_rolling_from, solve_steady_rolling_with_algorithm, Creepage,
    ElementState, GdStats, RollingAlgorithm, SteadyRollingInitial, SteadyRollingProblem,
    SteadyRollingSolverParams, TangentialError, TangentialSolution,
};
use contact_rs::wheelrail::{
    solve_at_position_with_patch_forces, Module1Params, SearchParams, Side, TrackParams,
    WheelRailProblem, WheelsetParams, WheelsetState,
};
use std::collections::HashMap;
use std::f64::consts::PI;
use std::path::PathBuf;
use support::{assert_full, check_warm_started_sliding, difference, gap, largest, worst};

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
    let sol = match algorithm {
        None => solve_steady_rolling(p),
        Some(a) => solve_steady_rolling_with_algorithm(p, None, a, &mut GdStats::default()),
    }
    .expect("稳态滚动求解");
    assert_full(&sol, p.in_contact.len());
    sol
}

fn code(s: ElementState) -> u8 {
    match s {
        ElementState::Exterior => 0,
        ElementState::Adhesion => 1,
        ElementState::Slip => 2,
    }
}

/// 网格的半对角线，力矩的长度尺度。
fn reach(g: UniformGrid) -> f64 {
    0.5 * (g.mx as f64 * g.dx).hypot(g.my as f64 * g.dy)
}

// ---------------------------------------------------------------------------------------------
// T-V1、T-V2：给定库的法向解

const LIMIT: f64 = 1e-11;

/// 解与参照的相对差，依次为面力、滑移、Fx、Fy 与力矩。参照为 px、py、sx、sy 与 Fx、Fy、Mz。
fn deviations(
    run: &Run,
    sol: &TangentialSolution,
    fields: [&[f64]; 4],
    forces: [f64; 3],
) -> [(&'static str, f64); 5] {
    let [px, py, sx, sy] = fields;
    let c = creepage(&run.case);
    let reach = reach(run.grid);
    let rigid = c.cksi.abs().max(c.ceta.abs()) + reach * c.cphi.abs();
    let qmax = largest(px.iter().chain(py));
    let smax = largest(sx.iter().chain(sy).chain(&[rigid]));
    let friction = f(&run.case, "mu") * f(&run.result, "fn");
    [
        (
            "面力",
            worst(difference(&sol.px, px), difference(&sol.py, py)) / qmax,
        ),
        (
            "滑移",
            worst(difference(&sol.sx, sx), difference(&sol.sy, sy)) / smax,
        ),
        ("Fx", gap(sol.fx, forces[0]) / friction),
        ("Fy", gap(sol.fy, forces[1]) / friction),
        ("力矩", gap(sol.mz, forces[2]) / (friction * reach)),
    ]
}

/// 库的日志中每一次扫描的计数与收敛量。
fn assert_same_history(run: &Run, sol: &TangentialSolution) {
    let tag = &run.tag;
    let qmax = largest(run.fields[1].iter().chain(&run.fields[2]));
    assert!(sol.history.len() >= run.history.len(), "{tag}：扫描数");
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
}

/// 各项相对差，用于输出。
fn list(deviations: &[(&str, f64)]) -> String {
    let items: Vec<_> = deviations
        .iter()
        .map(|(what, value)| format!("{what} {value:.1e}"))
        .collect();
    items.join("、")
}

fn library_forces(run: &Run) -> [f64; 3] {
    ["fx", "fy", "mz"].map(|name| f(&run.result, name))
}

#[test]
fn t_v1_solution_matches_library() {
    let (mut count, mut sweeps) = (0, 0);
    let mut most = [0f64; 5];
    for run in runs().iter().filter(|r| !r.case["case"].starts_with('D')) {
        let tag = &run.tag;
        let cs = elastic(run.grid, f(&run.case, "nu"));
        let mask = run.mask();
        let sol = solve(&run.problem(&cs, &mask), run.requested());
        let el: Vec<_> = sol.state.iter().map(|&s| code(s)).collect();
        assert_eq!(el, run.el, "{tag}：单元状态");
        assert_eq!(sol.tang_iterations, u(&run.result, "ittang"), "{tag}：TANG");
        assert_eq!(sol.history.len(), run.history.len(), "{tag}：扫描数");
        assert_same_history(run, &sol);
        let [_, px, py, sx, sy] = &run.fields;
        let forces = library_forces(run);
        for (k, (what, value)) in deviations(run, &sol, [px, py, sx, sy], forces)
            .into_iter()
            .enumerate()
        {
            // 库把小于 0.5·eps·μFn 的力矩输出为零
            let zeroed = if what == "力矩" && forces[2] == 0. {
                0.5 * run.eps / reach(run.grid)
            } else {
                most[k] = worst(most[k], value);
                0.
            };
            assert!(value <= LIMIT + zeroed, "{tag}：{what}相差 {value:e}");
        }
        assert_eq!(sol.converged, u(&run.case, "maxgs") >= 999, "{tag}");
        count += 1;
        sweeps += sol.history.len();
    }
    assert_eq!(count, 23, "运行数");
    println!(
        "T-V1：{count} 次运行、{sweeps} 次扫描，面力、滑移、Fx、Fy、力矩最多相差 {}",
        most.map(|v| format!("{v:.1e}")).join("、")
    );
}

/// 松弛参数为 0.015 的 D1：库在一次跳过滑移单元的扫描后停止，那些单元还没有收敛。这里前 1939 次
/// 扫描与库相同，随后继续到收敛，与 SteadyGS 的解对照。
#[test]
fn t_v1_slow_case_continues_to_convergence() {
    let runs = runs();
    let run = runs
        .iter()
        .find(|r| r.case["case"] == "D1_slow")
        .expect("慢收敛算例");
    let cs = elastic(run.grid, f(&run.case, "nu"));
    let mask = run.mask();
    let p = run.problem(&cs, &mask);
    let sol = solve(&p, run.requested());
    assert!(sol.converged);
    assert_eq!(run.history.len(), 1939);
    assert!(sol.history.len() > 1939);
    assert_same_history(run, &sol);
    let el: Vec<_> = sol.state.iter().map(|&s| code(s)).collect();
    assert_eq!(el, run.el, "单元状态");
    let [_, px, py, sx, sy] = &run.fields;
    let library = deviations(run, &sol, [px, py, sx, sy], library_forces(run));
    let steady = solve(&p, None);
    assert_eq!(sol.state, steady.state);
    let fields = [&steady.px[..], &steady.py, &steady.sx, &steady.sy];
    let exact = deviations(run, &sol, fields, [steady.fx, steady.fy, steady.mz]);
    println!(
        "T-V1 D1_slow：{} 次扫描；与库相差 {}，与 SteadyGS 相差 {}",
        sol.history.len(),
        list(&library),
        list(&exact)
    );
    // 库提前停止时的误差：面力 7e-9，合力 1e-11
    for ((what, value), limit) in library.into_iter().zip([1e-8, 1e-8, 5e-11, 5e-11, 5e-11]) {
        assert!(value <= limit, "{what}与库相差 {value:e}");
    }
    for ((what, value), limit) in exact.into_iter().zip([5e-10, 5e-10, 5e-12, 5e-12, 5e-12]) {
        assert!(value <= limit, "{what}与 SteadyGS 相差 {value:e}");
    }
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
    let qmax = worst(largest(px), largest(py));
    let dq = worst(difference(&sol.px, px), difference(&sol.py, py)) / qmax;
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
    /// 小的种子要先空转几次，否则最初几个数都接近零。
    fn new(seed: u64) -> Self {
        let mut r = Self(seed.wrapping_mul(0x9E37_79B9_7F4A_7C15) ^ 0x5DEE_CE66_D1CE_4E5B);
        for _ in 0..8 {
            r.unit();
        }
        r
    }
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

/// 两个解的单元状态相同，外部单元就是压力为零的单元，面力在容差内相同。
fn assert_same(tag: &str, bound: &[f64], a: &TangentialSolution, b: &TangentialSolution) -> f64 {
    assert!(a.converged && b.converged, "{tag}：未收敛");
    for sol in [a, b] {
        assert_full(sol, bound.len());
        let exterior = sol.state.iter().map(|&s| s == ElementState::Exterior);
        assert!(exterior.eq(bound.iter().map(|&g| g == 0.)), "{tag}：接触集");
    }
    assert_eq!(a.state, b.state, "{tag}：单元状态");
    let qmax = worst(largest(&b.px), largest(&b.py));
    let dq = worst(difference(&a.px, &b.px), difference(&a.py, &b.py)) / qmax;
    assert!(dq <= 1e-9, "{tag}：面力相差 {dq:e}");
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

/// 行求和在 16 列及以上按 16 列一块成组计算，所以列数在它的两侧都要取到，尾块也要有长有短。
const COLUMNS: [usize; 9] = [5, 9, 15, 16, 17, 24, 31, 32, 33];

fn random_grid(r: &mut Random, seed: u64) -> UniformGrid {
    UniformGrid {
        mx: COLUMNS[(seed / 2) as usize % COLUMNS.len()],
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
        let mut r = Random::new(seed);
        let g = random_grid(&mut r, seed);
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
        let mut r = Random::new(seed + 1000);
        let g = random_grid(&mut r, seed);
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

fn undeformed(run: &Run) -> Vec<f64> {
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
        let h = undeformed(run);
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
        // 上限 10 也限制 NormCG 的步数
        let converged = c["case"] != "B9_maxgs10";
        assert_eq!(
            (out.normal_converged, out.tangential_converged),
            (converged, converged),
            "{tag}：收敛标志"
        );
        let (pmax, qmax) = (largest(pn), worst(largest(px), largest(py)));
        let dpn = difference(&out.pn, pn);
        let dq = worst(difference(&out.px, px), difference(&out.py, py));
        println!(
            "T-V5 {tag}：|Δpn| {:.1e}·pmax，|Δq| {:.1e}·qmax，边界 {}",
            dpn / pmax,
            dq / qmax,
            out.counts.edge_contacts
        );
        assert!(dpn <= 1e-9 * pmax, "{tag}：压力相差 {dpn:e}");
        // 压力差经 q = μ·pn 传入面力
        assert!(dq <= LIMIT * qmax + 2. * mu * dpn, "{tag}：面力相差 {dq:e}");
        let friction = mu * f(&run.result, "fn");
        let limit = LIMIT * friction;
        let mz = f(&run.result, "mz");
        let zeroed = if mz == 0. {
            0.5 * run.eps * friction
        } else {
            0.
        };
        for (name, value, tolerance) in [
            ("fn", out.contact_forces[0], 1e-9 * friction / mu),
            ("fx", out.contact_forces[1], limit),
            ("fy", out.contact_forces[2], limit),
            (
                "mz",
                out.contact_forces[3],
                limit * reach(run.grid) + zeroed,
            ),
            ("pen", out.pen, 1e-9 * f(&run.result, "pen")),
        ] {
            let d = gap(value, f(&run.result, name));
            assert!(
                d <= tolerance,
                "{tag}：{name} 相差 {d:e}，容差 {tolerance:e}"
            );
        }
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
        RollingAlgorithm::GdSteady(Convolution::Fft),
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
    for (h, s) in [
        (0., 0.5),
        (0.5, -1.),
        (0.0009, 0.5),
        (0.5, 1e-17),
        (1., 2.),
        (1.91, 1.),
        (f64::NAN, 0.5),
        (0.5, f64::INFINITY),
    ] {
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
// T-V8、T-V9：库不加提示就出错的情形

fn small_problem<'a>(
    grid: UniformGrid,
    influence: &'a InfluenceMatrix,
    pn: &'a [f64],
    mask: &'a [bool],
    creepage: Creepage,
) -> SteadyRollingProblem<'a> {
    SteadyRollingProblem {
        grid,
        x0: 0.,
        y0: 0.,
        influence,
        shear_modulus: 80_000.,
        normal_pressure: pn,
        in_contact: mask,
        friction: 0.3,
        creepage,
        chi: 0.,
        solver: SteadyRollingSolverParams {
            maxgs: 2000,
            maxin: 4,
            eps: 1e-8,
        },
    }
}

/// 第 1000 次之后隔一次跳过滑移单元。两个单元都在滑移时，库在第 1001 次报告收敛，合力为
/// (46.704, −804.234) N；松弛参数取 1 时的正确解为 (163.599, −1154.252) N。
#[test]
fn t_v8_skipped_sweeps_are_not_convergence() {
    let grid = UniformGrid {
        mx: 2,
        my: 1,
        dx: 1.,
        dy: 2.,
    };
    let cs = elastic(grid, 0.28);
    let creepage = Creepage {
        cksi: -0.0005,
        ceta: 0.004,
        cphi: 0.,
    };
    let p = small_problem(grid, &cs, &[1000.; 2], &[true; 2], creepage);
    let relaxed = |omega| {
        solve(
            &p,
            Some(RollingAlgorithm::ConvexGs {
                omegah: omega,
                omegas: omega,
            }),
        )
    };
    let sol = relaxed(1.);
    assert!(sol.converged);
    assert!((sol.fx - 163.599).abs() < 1e-3 && (sol.fy + 1154.252).abs() < 1e-3);
    let sol = relaxed(1.5);
    assert!(!sol.converged, "合力 ({}, {})", sol.fx, sol.fy);
    assert!(sol.history.len() > 1001);
}

/// 滑移的解作初值，蠕滑率变为零：自由滑移恰为零时没有滑移方向。
#[test]
fn t_v8_restart_from_slip_without_creepage() {
    // 单个单元的自由滑移是否恰为零取决于舍入，所以取一系列剪切模量
    let moduli = (70..=90).map(|k| 1000. * f64::from(k));
    for (mx, my) in [(1, 1), (1, 3), (4, 3)] {
        let grid = UniformGrid {
            mx,
            my,
            dx: 1.,
            dy: 1.,
        };
        let cs = elastic(grid, 0.28);
        let (pn, mask) = (vec![900.; mx * my], vec![true; mx * my]);
        for shear_modulus in moduli.clone() {
            let problem = |cksi| {
                let creepage = Creepage {
                    cksi,
                    ceta: 0.,
                    cphi: 0.,
                };
                SteadyRollingProblem {
                    shear_modulus,
                    ..small_problem(grid, &cs, &pn, &mask, creepage)
                }
            };
            let moving = solve(&problem(-0.1), None);
            assert!(moving.state.contains(&ElementState::Slip));
            let initial = SteadyRollingInitial {
                px: &moving.px,
                py: &moving.py,
                state: &moving.state,
            };
            let still = solve_steady_rolling_from(&problem(0.), &initial).expect("稳态滚动求解");
            assert!(still.converged, "{mx}×{my}，G = {shear_modulus}");
            let q = worst(largest(&still.px), largest(&still.py));
            assert!(
                q <= 1e-6 * 270.,
                "{mx}×{my}，G = {shear_modulus}：剩余面力 {q:e}"
            );
        }
    }
}

/// 滑移的解作初值，自由滑移小到平方下溢：同样没有滑移方向。
#[test]
fn t_v8_tiny_free_slip_is_finite() {
    let grid = UniformGrid {
        mx: 1,
        my: 1,
        dx: 1.,
        dy: 1.,
    };
    let cs = elastic(grid, 0.28);
    for tiny in [1e-150, 1e-165, 1e-200, 1e-300] {
        let creepage = Creepage {
            cksi: 0.,
            ceta: tiny,
            cphi: 0.,
        };
        let p = SteadyRollingProblem {
            shear_modulus: 82_000.,
            ..small_problem(grid, &cs, &[900.], &[true], creepage)
        };
        let initial = SteadyRollingInitial {
            px: &[270.],
            py: &[0.],
            state: &[ElementState::Slip],
        };
        let sol = solve_steady_rolling_from(&p, &initial).expect("稳态滚动求解");
        assert!(sol.converged, "η = {tiny:e}");
        let q = worst(largest(&sol.px), largest(&sol.py));
        assert!(q <= 1e-6 * 270., "η = {tiny:e}：剩余面力 {q:e}");
    }
}

/// 2,048 列的接触，从另一蠕滑率的解热启动，蠕滑率变小或反向。一次扫描中各单元的修正都很小，整行的面力
/// 却要改变三成以上，这时不应报告收敛。没有滑移时面力与蠕滑率成正比，由此得到应有的解。
#[test]
fn t_v8_long_contact_is_not_reported_converged_early() {
    const SWEEPS: usize = 20;
    let n = 2048;
    let grid = UniformGrid {
        mx: n + 2,
        my: 1,
        dx: 0.01,
        dy: 0.01,
    };
    let cs = elastic(grid, 0.28);
    let mask: Vec<bool> = (0..grid.mx).map(|i| i > 0 && i <= n).collect();
    let pn: Vec<f64> = mask.iter().map(|&c| if c { 900. } else { 0. }).collect();
    let problem = |scale: f64, maxgs, eps| SteadyRollingProblem {
        shear_modulus: 82_000.,
        solver: SteadyRollingSolverParams {
            maxgs,
            maxin: 4,
            eps,
        },
        ..small_problem(
            grid,
            &cs,
            &pn,
            &mask,
            Creepage {
                cksi: -2e-6 * scale,
                ceta: 0.,
                cphi: 0.,
            },
        )
    };
    let start = solve(&problem(1., 999, 1e-9), None);
    assert!(start.converged && !start.state.contains(&ElementState::Slip));
    let initial = SteadyRollingInitial {
        px: &start.px,
        py: &start.py,
        state: &start.state,
    };
    let algorithm = RollingAlgorithm::ConvexGs {
        omegah: 0.5,
        omegas: 0.5,
    };
    for scale in [0.7, -0.7] {
        let p = problem(scale, SWEEPS, 1e-3);
        let stats = &mut GdStats::default();
        let sol = solve_steady_rolling_with_algorithm(&p, Some(&initial), algorithm, stats)
            .expect("稳态滚动求解");
        assert_full(&sol, grid.mx);
        for (state, &contact) in sol.state.iter().zip(&mask) {
            assert_eq!(*state != ElementState::Exterior, contact, "接触区");
        }
        let exact: Vec<f64> = start.px.iter().map(|v| scale * v).collect();
        let error = worst(difference(&sol.px, &exact), largest(&sol.py)) / largest(&exact);
        println!(
            "T-V8 长条热启动，蠕滑率 {scale} 倍：{} 次扫描，收敛 {}，Fx = {:.3} N，应为 {:.3} N",
            sol.inner_iterations,
            sol.converged,
            sol.fx,
            scale * start.fx
        );
        assert!(error.is_finite() && sol.fx.is_finite());
        if sol.converged {
            assert!(error <= 0.05, "蠕滑率 {scale} 倍：面力误差 {error:.1e}");
            assert!(sol.state == start.state, "蠕滑率 {scale} 倍：应全部粘着");
        } else {
            assert_eq!(sol.inner_iterations, SWEEPS, "蠕滑率 {scale} 倍");
        }
    }
}

/// 整行刚好都在滑移，由另一蠕滑方向的解热启动。接触区触及尾缘时缺省的入口自动改用 ConvexGS；留有空列
/// 时也可以指定使用。
#[test]
fn t_v9_sliding_direction_after_a_warm_start() {
    let explicit = RollingAlgorithm::ConvexGs {
        omegah: 0.5,
        omegas: 0.5,
    };
    for (margin, algorithm) in [(0, RollingAlgorithm::SteadyGs), (1, explicit)] {
        check_warm_started_sliding(margin, |p, initial| {
            let stats = &mut GdStats::default();
            solve_steady_rolling_with_algorithm(p, initial, algorithm, stats).expect("稳态滚动求解")
        });
    }
}

/// 松弛参数很小时，一次扫描的改变量也很小，不说明已经收敛。前两个问题库在头几次扫描就报告收敛，
/// 横向力只有正确值的 0.2% 与 0.1%；第三个在库中面力相差 0.07·qmax。
#[test]
fn t_v8_small_relaxation_is_not_convergence() {
    let grid = UniformGrid {
        mx: 1,
        my: 1,
        dx: 1.,
        dy: 1.,
    };
    let cs = elastic(grid, 0.28);
    let creepage = |cksi, ceta| Creepage {
        cksi,
        ceta,
        cphi: 0.,
    };
    let problem = |c, eps| SteadyRollingProblem {
        shear_modulus: 82_000.,
        solver: SteadyRollingSolverParams {
            maxgs: 100_000,
            maxin: 4,
            eps,
        },
        ..small_problem(grid, &cs, &[900.], &[true], c)
    };
    let relaxed = |omegah, omegas| RollingAlgorithm::ConvexGs { omegah, omegas };
    let compare = |tag: &str, sol: &TangentialSolution, exact: &TangentialSolution, eps: f64| {
        assert!(sol.converged && exact.converged, "{tag}");
        let q = largest(exact.px.iter().chain(&exact.py));
        let e = worst(
            difference(&sol.px, &exact.px),
            difference(&sol.py, &exact.py),
        ) / q;
        println!(
            "T-V8 {tag}：{} 次扫描，误差 {:.0} eps",
            sol.inner_iterations,
            e / eps
        );
        assert!(e <= 300. * eps, "{tag}：误差 {e:e}");
    };

    let cold = problem(creepage(-0.01, -0.0008), 1e-4);
    let sol = solve(&cold, Some(relaxed(1., 0.001)));
    compare("冷启动", &sol, &solve(&cold, None), 1e-4);

    let start = solve(&problem(creepage(-0.01, 0.), 1e-5), None);
    let initial = SteadyRollingInitial {
        px: &start.px,
        py: &start.py,
        state: &start.state,
    };
    let warm = problem(creepage(-0.01, -0.00008), 1e-5);
    let algorithm = relaxed(0.001, 0.001);
    let mut stats = GdStats::default();
    let sol = solve_steady_rolling_with_algorithm(&warm, Some(&initial), algorithm, &mut stats)
        .expect("稳态滚动求解");
    compare("热启动", &sol, &solve(&warm, None), 1e-5);

    let runs = runs();
    let run = runs.iter().find(|r| r.tag == "A3_circle/r2").expect("算例");
    let (cs, mask) = (elastic(run.grid, f(&run.case, "nu")), run.mask());
    let exact = solve(&run.problem(&cs, &mask), None);
    let mut circle = run.problem(&cs, &mask);
    circle.solver = SteadyRollingSolverParams {
        maxgs: 20_000,
        maxin: 100,
        eps: 1e-4,
    };
    let sol = solve(&circle, Some(relaxed(0.01, 0.01)));
    compare("圆形接触", &sol, &exact, 1e-4);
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
    let solve = |maxgs| {
        let mut limited = problem;
        limited.params.maxgs = maxgs;
        solve_at_position_with_patch_forces(&limited, &[load]).expect("求解")
    };
    // 迭代上限不够时，收敛标志传到各斑的解
    for (maxgs, expected) in [
        (3, (false, false)),
        (40, (true, false)),
        (999, (true, true)),
    ] {
        let patch = &solve(maxgs).patches[0];
        assert_eq!(
            (patch.normal_converged, patch.tangential_converged),
            expected,
            "上限 {maxgs}"
        );
    }
    let out = solve(999);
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
