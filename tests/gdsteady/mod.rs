//! GDsteady 的参照数据与随机问题，主机验收（`tests/gdsteady_acceptance.rs`）与 CUDA 设备验收
//! （`cuda/tests/library.rs`）共用。
//!
//! 数据来源：`tests/data/gdsteady/*.csv`，由 `tools/fortran_ref/gen_gdsteady_golden.py` 通过 CONTACT
//! 库接口生成。E、S 两组以库的 SteadyGS 为参照，其余以库的 GDsteady 为参照。
#![allow(dead_code)] // 两处验收各用其中一部分

#[path = "../support/mod.rs"]
mod support;

use contact_rs::influence::{elastic_piecewise_constant, ElasticParams, GridSpec, InfluenceMatrix};
use contact_rs::module3::{TangentialRequest, UniformGrid};
use contact_rs::tangential::{
    solve_steady_rolling, Creepage, ElementState, SteadyRollingProblem, SteadyRollingSolverParams,
    TangentialSolution,
};
use std::collections::HashMap;
use std::path::Path;
use std::sync::Arc;
pub use support::{assert_balance, assert_full, difference, gap, largest, worst};
use support::{load_error, sliding_limits};

pub type Row = HashMap<String, String>;

fn table(name: &str) -> Vec<Row> {
    // 设备验收在 `cuda/` 下编译，数据都在主库里
    let root = Path::new(env!("CARGO_MANIFEST_DIR"));
    let path = [root, &root.join("..")]
        .map(|r| r.join("tests/data/gdsteady").join(name))
        .into_iter()
        .find(|p| p.exists())
        .expect("参照数据");
    let text = std::fs::read_to_string(&path)
        .unwrap_or_else(|e| panic!("无法读取 {}: {e}", path.display()));
    let mut lines = text.lines().filter(|l| !l.starts_with('#'));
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

pub fn f(r: &Row, c: &str) -> f64 {
    r[c].parse()
        .unwrap_or_else(|e| panic!("列 {c} = {:?}: {e}", r[c]))
}

pub fn u(r: &Row, c: &str) -> usize {
    r[c].parse()
        .unwrap_or_else(|e| panic!("列 {c} = {:?}: {e}", r[c]))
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

pub fn problem(r: &TangentialRequest) -> SteadyRollingProblem<'_> {
    SteadyRollingProblem {
        grid: r.grid,
        x0: r.x0,
        y0: r.y0,
        influence: &r.influence,
        shear_modulus: r.shear_modulus,
        normal_pressure: &r.normal_pressure,
        in_contact: &r.in_contact,
        friction: r.friction,
        creepage: r.creepage,
        chi: r.chi,
        solver: r.solver,
    }
}

/// 一次运行的全部参照量。场按全网格展开。
pub struct Run {
    pub case: Row,
    pub tag: String,
    pub eps: f64,
    pub result: Row,
    pub grid: UniformGrid,
    pub el: Vec<u8>,
    /// 依次为 pn、px、py、sx、sy。
    pub fields: [Vec<f64>; 5],
    pub history: Vec<Row>,
}

pub fn runs() -> Vec<Run> {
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

impl Run {
    /// 算例的组别，即名称的首字母。
    pub fn group(&self) -> char {
        self.tag.chars().next().expect("算例名")
    }

    pub fn creepage(&self) -> Creepage {
        Creepage {
            cksi: f(&self.case, "cksi"),
            ceta: f(&self.case, "ceta"),
            cphi: f(&self.case, "cphi"),
        }
    }

    /// 以库的正压力与接触集为输入的切向问题。
    pub fn request(&self) -> TangentialRequest {
        let nu = f(&self.case, "nu");
        TangentialRequest {
            grid: self.grid,
            x0: f(&self.case, "x0"),
            y0: f(&self.case, "y0"),
            influence: Arc::new(elastic(self.grid, nu)),
            shear_modulus: f(&self.case, "ga"),
            poisson: nu,
            normal_pressure: self.fields[0].clone(),
            in_contact: self.el.iter().map(|&e| e != 0).collect(),
            friction: f(&self.case, "mu"),
            creepage: self.creepage(),
            chi: 0.,
            solver: SteadyRollingSolverParams {
                maxgs: u(&self.case, "maxgs"),
                maxin: u(&self.case, "maxin"),
                eps: self.eps,
            },
        }
    }

    /// 输入有 2⁻⁵² 的相对扰动时，库的解的变化，相对于最大面力。
    pub fn spread(&self) -> f64 {
        f(&self.result, "pert")
    }

    /// 与库走同一条迭代路径时，解的容差。
    pub fn tolerance(&self) -> f64 {
        1e-11 + 3. * self.spread()
    }

    /// 步数在库的输入受扰动时的范围内。eps = 1e-12 时末尾几步只有舍入误差，再放宽 3 步。
    pub fn assert_steps(&self, steps: usize) {
        let slack = if self.eps <= 1e-12 { 3 } else { 0 };
        let [low, high] = ["steps_min", "steps_max"].map(|c| u(&self.result, c));
        assert!(
            steps + slack >= low && steps <= high + slack,
            "{}：{steps} 步，库 {low} 至 {high} 步",
            self.tag
        );
    }

    /// 对照参照解：单元状态相同，面力、滑移与合力的相对差不超过 `limit`。返回面力的相对差。
    pub fn compare(&self, sol: &TangentialSolution, limit: f64) -> f64 {
        let tag = &self.tag;
        assert_full(sol, self.el.len());
        let state: Vec<_> = sol.state.iter().map(|&s| code(s)).collect();
        let changed = state.iter().zip(&self.el).filter(|(a, b)| a != b).count();
        assert_eq!(changed, 0, "{tag}：{changed} 个单元的状态不同");
        let [_, px, py, sx, sy] = &self.fields;
        let qmax = largest(px.iter().chain(py));
        let g = self.grid;
        let reach = 0.5 * (g.mx as f64 * g.dx).hypot(g.my as f64 * g.dy);
        let c = self.creepage();
        let rigid = c.cksi.abs().max(c.ceta.abs()) + reach * c.cphi.abs();
        let smax = worst(largest(sx.iter().chain(sy)), rigid);
        let friction = f(&self.case, "mu") * f(&self.result, "fn");
        let dq = worst(difference(&sol.px, px), difference(&sol.py, py)) / qmax;
        let ds = worst(difference(&sol.sx, sx), difference(&sol.sy, sy)) / smax;
        for (what, value) in [
            ("面力", dq),
            ("滑移", ds),
            ("Fx", gap(sol.fx, f(&self.result, "fx")) / friction),
            ("Fy", gap(sol.fy, f(&self.result, "fy")) / friction),
        ] {
            assert!(
                value <= limit,
                "{tag}：{what} 相差 {value:e}，容差 {limit:e}"
            );
        }
        let mz = f(&self.result, "mz");
        let dm = gap(sol.mz, mz) / (friction * reach);
        // 库把小于 0.5·eps·μFn 的力矩输出为零
        let zeroed = if mz == 0. { 0.5 * self.eps / reach } else { 0. };
        assert!(dm <= limit + zeroed, "{tag}：力矩相差 {dm:e}");
        dq
    }
}

pub fn code(s: ElementState) -> u8 {
    match s {
        ElementState::Exterior => 0,
        ElementState::Adhesion => 1,
        ElementState::Slip => 2,
    }
}

// ---------------------------------------------------------------------------------------------
// 随机问题

pub struct Random(u64);

impl Random {
    pub fn new(seed: u64) -> Self {
        let mut r = Self(seed.wrapping_mul(0x9E37_79B9_7F4A_7C15) ^ 0x5DEE_CE66_D1CE_4E5B);
        for _ in 0..8 {
            r.unit();
        }
        r
    }
    pub fn unit(&mut self) -> f64 {
        self.0 ^= self.0 << 13;
        self.0 ^= self.0 >> 7;
        self.0 ^= self.0 << 17;
        (self.0 >> 11) as f64 / (1u64 << 53) as f64
    }
    pub fn range(&mut self, a: f64, b: f64) -> f64 {
        a + (b - a) * self.unit()
    }
    pub fn int(&mut self, a: usize, b: usize) -> usize {
        a + (self.unit() * (b - a + 1) as f64) as usize
    }
}

/// 问题的种类。对称问题的面力方向恰好沿坐标轴，滑移单元的缩放系数可以几乎为零。
#[derive(Clone, Copy, Debug, PartialEq)]
pub enum Kind {
    /// 一到三个椭圆压力分布之和，去掉零散单元，纵横向蠕滑与自旋。
    General,
    /// 椭圆接触区居中，纯纵向或纯横向蠕滑。
    Symmetric,
    /// 单行网格的条带，纯纵向蠕滑。
    Strip,
}

/// 只用停滞判据的前三条时，收敛到错误解的问题。前四个的投影缺陷远大于 τ，后五个较难发现，是 τ 的
/// 34 至 430 倍。
pub const HARD: [(Kind, u64); 9] = [
    (Kind::Symmetric, 2_067_644),
    (Kind::Strip, 111),
    (Kind::Strip, 1031),
    (Kind::Strip, 1386),
    (Kind::Strip, 2_058_721),
    (Kind::Strip, 2_052_844),
    (Kind::Strip, 2_074_943),
    (Kind::Symmetric, 2_081_686),
    (Kind::Symmetric, 2_009_573),
];

/// 随机的切向问题，网格两端各留一列空单元。eps 在 1e-9 与 1e-4 之间。
pub fn random_request(r: &mut Random, kind: Kind) -> TangentialRequest {
    let (mx, my) = match kind {
        Kind::General => (r.int(6, 34), r.int(1, 20)),
        Kind::Symmetric => (r.int(8, 34), r.int(3, 19)),
        Kind::Strip => (r.int(8, 80), 1),
    };
    let dx = r.range(0.05, 0.5);
    let dy = if kind == Kind::Strip {
        200.
    } else {
        dx * r.range(0.4, 2.5)
    };
    let mut pn = vec![0f64; mx * my];
    let spots = if kind == Kind::General {
        r.int(1, 3)
    } else {
        1
    };
    for _ in 0..spots {
        let (cx, cy, ax, ay) = if kind == Kind::General {
            (
                r.range(0.3, 0.7) * mx as f64,
                r.range(0.3, 0.7) * my as f64,
                r.range(0.2, 0.55) * mx as f64,
                r.range(0.2, 0.7) * my as f64,
            )
        } else {
            (
                0.5 * mx as f64,
                0.5 * my as f64,
                0.5 * (mx - 2) as f64 * r.range(0.4, 1.),
                0.475 * my as f64,
            )
        };
        let p0 = r.range(300., 1500.);
        for (i, p) in pn.iter_mut().enumerate() {
            let x = ((i % mx) as f64 + 0.5 - cx) / ax;
            let y = ((i / mx) as f64 + 0.5 - cy) / ay;
            *p += p0 * (1. - x * x - y * y).max(0.).sqrt();
        }
    }
    for (i, p) in pn.iter_mut().enumerate() {
        let end = i % mx == 0 || i % mx == mx - 1;
        if end || (kind == Kind::General && r.unit() < 0.01) {
            *p = 0.;
        }
    }
    let size = 10f64.powf(r.range(-4.5, -2.));
    let creepage = if kind == Kind::General {
        Creepage {
            cksi: size * r.range(-1., 1.),
            ceta: size * r.range(-1., 1.),
            cphi: 0.1 * size * r.range(-1., 1.),
        }
    } else {
        let c = if r.unit() < 0.5 { -size } else { size };
        let lateral = kind == Kind::Symmetric && r.unit() < 0.5;
        Creepage {
            cksi: if lateral { 0. } else { c },
            ceta: if lateral { c } else { 0. },
            cphi: 0.,
        }
    };
    let grid = UniformGrid { mx, my, dx, dy };
    let nu = 0.28;
    TangentialRequest {
        grid,
        x0: -0.5 * dx * (mx - 1) as f64,
        y0: -0.5 * dy * (my - 1) as f64,
        influence: Arc::new(elastic(grid, nu)),
        shear_modulus: 82_000.,
        poisson: nu,
        in_contact: pn.iter().map(|&p| p > 0.).collect(),
        normal_pressure: pn,
        friction: r.range(0.1, 0.5),
        creepage,
        chi: 0.,
        solver: SteadyRollingSolverParams {
            maxgs: 999,
            maxin: 100,
            eps: 10f64.powf(r.range(-9., -4.)),
        },
    }
}

/// 接触集由 `inside(列, 行)` 给出的问题，单元边长 0.1 × dy，网格左右各留一列空单元，eps = 1e-5。压力沿
/// 滚动方向按半椭圆分布，横向不变。
fn shaped(
    (nx, ny): (usize, usize),
    dy: f64,
    [cksi, ceta, cphi]: [f64; 3],
    inside: impl Fn(usize, usize) -> bool,
) -> TangentialRequest {
    let grid = UniformGrid {
        mx: nx + 2,
        my: ny,
        dx: 0.1,
        dy,
    };
    let middle = 0.5 * (grid.mx - 1) as f64;
    let normal_pressure: Vec<f64> = (0..grid.mx * grid.my)
        .map(|i| {
            let (ix, iy) = (i % grid.mx, i / grid.mx);
            let x = (ix as f64 - middle) / (0.5 * nx as f64);
            if (1..=nx).contains(&ix) && inside(ix - 1, iy) {
                900. * (1. - x * x).sqrt()
            } else {
                0.
            }
        })
        .collect();
    TangentialRequest {
        grid,
        x0: -middle * grid.dx,
        y0: -0.5 * dy * (ny - 1) as f64,
        influence: Arc::new(elastic(grid, 0.28)),
        shear_modulus: 82_000.,
        poisson: 0.28,
        in_contact: normal_pressure.iter().map(|&p| p > 0.).collect(),
        normal_pressure,
        friction: 0.3,
        creepage: Creepage { cksi, ceta, cphi },
        chi: 0.,
        solver: SteadyRollingSolverParams {
            maxgs: 999,
            maxin: 100,
            eps: 1e-5,
        },
    }
}

/// 列数多、行数少的接触区，由几条窄带或细长尾巴组成的接触区，以及作对照的普通形状。依次为名称、
/// 残余滑移是否沿行累积到门槛以上（这时停滞）、问题。
pub fn shapes() -> Vec<(String, bool, TangentialRequest)> {
    let mut all = vec![];
    for (nx, ny, dy, creepage, stalls) in [
        (253, 5, 0.27, [3e-5, 1e-4, -8e-5], true),
        (250, 6, 0.33, [-3e-5, -1e-5, -2e-5], true),
        (163, 9, 0.17, [-6e-5, 7e-6, 3e-5], true),
        (60, 20, 0.1, [-2e-4, 1e-4, 0.], false),
        (20, 60, 0.1, [-2e-4, 1e-4, 0.], false),
        (40, 1, 0.1, [-2e-4, 1e-4, 0.], false),
        (1, 1, 0.1, [-2e-4, 1e-4, 0.], false),
    ] {
        let request = shaped((nx, ny), dy, creepage, |_, _| true);
        all.push((format!("{nx} × {ny}"), stalls, request));
    }
    let tail = |ix: usize, iy: usize| ix < 30 || (8..12).contains(&iy);
    let request = shaped((200, 20), 0.1, [-4e-5, -1e-5, -1e-5], tail);
    all.push(("带尾巴的矩形".into(), true, request));
    // 五条三行的带，分开或由一个单元相连
    for joined in [false, true] {
        let bands = |ix: usize, iy: usize| iy % 4 != 3 || (joined && ix == 80);
        let request = shaped((160, 19), 0.06, [3e-5, -4e-5, 7e-5], bands);
        all.push((format!("五条窄带，相连 {joined}"), true, request));
    }
    all
}

/// 单行接触，首尾各留一个空列。压力由 `pressure(i)` 给出，i 从 1 数到 `n`。
fn row(
    n: usize,
    dy: f64,
    creepage: [f64; 2],
    eps: f64,
    pressure: impl Fn(usize) -> f64,
) -> TangentialRequest {
    let mut r = shaped((n, 1), dy, [creepage[0], creepage[1], 0.], |_, _| true);
    for (i, p) in r.normal_pressure.iter_mut().enumerate().take(n + 1).skip(1) {
        *p = pressure(i);
    }
    r.solver.eps = eps;
    r
}

/// 刚好全部滑移的单行接触，横向蠕滑率远小于纵向。库的 GDsteady 停止时横向力的符号相反（LEDGER L-063）。
pub fn sliding() -> Vec<(String, TangentialRequest)> {
    let wedge = |i: usize| 800. * (241 - i) as f64 / 240.;
    [
        (0.1, [-6.29e-5, 1.258e-9], 1e-5),
        (0.05, [-8.75e-5, 2.625e-7], 1e-3),
    ]
    .map(|(dy, creepage, eps)| {
        let tag = format!("240 × 1，δy = {dy}，eps = {eps:e}");
        (tag, row(240, dy, creepage, eps, wedge))
    })
    .into()
}

/// 蠕滑率小到初始残差低于 1e-12 的单行接触。逐个单元看不出面力还没有求解，沿行累积才看得出。
pub fn creeping() -> TangentialRequest {
    row(318, 0.01, [0., -1.44e-14], 1e-3, |_| 900.)
}

/// 零蠕滑率、冷启动，接触单元全部粘着，零步返回完整的零场。
pub fn assert_still(r: &TangentialRequest, sol: &TangentialSolution) {
    assert_balance(&problem(r), sol);
    assert!(sol.converged);
    assert_eq!(sol.inner_iterations, 0);
    for field in [&sol.px, &sol.py, &sol.sx, &sol.sy] {
        assert!(field.iter().all(|&x| x == 0.));
    }
    assert!(!sol.state.contains(&ElementState::Slip));
}

/// 面力误差与合力误差都在全滑移长条的验收标准之内。
pub fn within_limits(r: &TangentialRequest, (field, load): (f64, f64)) -> bool {
    let limits = sliding_limits(r.solver.eps);
    field <= limits.0 && load <= limits.1
}

/// 解的误差，以 SteadyGS 在 eps = 1e-12 下的解为准，相对于最大面力。
pub fn error(r: &TangentialRequest, sol: &TangentialSolution) -> f64 {
    errors(r, sol).0
}

/// 面力误差同 [`error`]；合力误差相对于摩擦力上限，力矩以接触区的半长为臂。
pub fn errors(r: &TangentialRequest, sol: &TangentialSolution) -> (f64, f64) {
    let exact = solve_steady_rolling(&SteadyRollingProblem {
        solver: SteadyRollingSolverParams {
            maxgs: 9999,
            maxin: 100,
            eps: 1e-12,
        },
        ..problem(r)
    })
    .expect("SteadyGS");
    assert!(exact.converged);
    assert_full(sol, r.in_contact.len());
    for (state, &inside) in sol.state.iter().zip(&r.in_contact) {
        assert_eq!(*state != ElementState::Exterior, inside, "接触集");
    }
    let qmax = worst(1e-300, largest(exact.px.iter().chain(&exact.py)));
    let field = worst(
        difference(&sol.px, &exact.px),
        difference(&sol.py, &exact.py),
    ) / qmax;
    let g = r.grid;
    let bound = r.friction * r.normal_pressure.iter().sum::<f64>() * g.dx * g.dy;
    let arm = 0.5 * (g.mx as f64 * g.dx).hypot(g.my as f64 * g.dy);
    (field, load_error(sol, &exact, bound, arm))
}
