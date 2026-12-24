//! GDsteady 的参照数据与随机问题，主机验收（`tests/gdsteady_acceptance.rs`）与 CUDA 设备验收
//! （`cuda/tests/library.rs`）共用。
//!
//! 数据来源：`tests/data/gdsteady/*.csv`，由 `tools/fortran_ref/gen_gdsteady_golden.py` 通过 CONTACT
//! 库接口生成。E、S 两组以库的 SteadyGS 为参照，其余以库的 GDsteady 为参照。
#![allow(dead_code)] // 两处验收各用其中一部分

use contact_rs::influence::{
    elastic_piecewise_constant, Convolution, ElasticParams, GridSpec, InfluenceMatrix,
};
use contact_rs::module3::{TangentialRequest, UniformGrid};
use contact_rs::tangential::{
    solve_steady_rolling, Creepage, ElementState, GdParams, GdProjection, SteadyRollingProblem,
    SteadyRollingSolverParams, TangentialSolution,
};
use std::collections::HashMap;
use std::path::Path;
use std::sync::Arc;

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

pub fn largest<'a>(v: impl IntoIterator<Item = &'a f64>) -> f64 {
    v.into_iter().fold(0., |a, x| x.abs().max(a))
}

pub fn difference(a: &[f64], b: &[f64]) -> f64 {
    a.iter().zip(b).fold(0., |m, (x, y)| (x - y).abs().max(m))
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

    pub fn params(&self, convolution: Convolution) -> GdParams {
        let fdecay = f(&self.case, "fdecay");
        GdParams {
            projection: if fdecay >= 0.999 {
                GdProjection::Trailing
            } else if fdecay <= 0.001 {
                GdProjection::Down((-fdecay).round().max(1.) as usize)
            } else {
                GdProjection::Keep(fdecay)
            },
            betath: f(&self.case, "betath"),
            kdowfb: u(&self.case, "kdowfb"),
            d_ifc: f(&self.case, "d_ifc"),
            d_lin: f(&self.case, "d_lin"),
            d_cns: f(&self.case, "d_cns"),
            d_slp: f(&self.case, "d_slp"),
            pow_s: f(&self.case, "pow_s"),
            convolution,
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

    /// 库的解随 1 ulp 输入扰动的变化，相对于最大面力。
    pub fn spread(&self) -> f64 {
        f(&self.result, "pert")
    }

    /// 与库走同一条迭代路径时，解的容差。
    pub fn tolerance(&self) -> f64 {
        1e-11 + 3. * self.spread()
    }

    /// 步数在库的输入有 1 ulp 扰动时的范围内。eps = 1e-12 时末尾几步只有舍入误差，再放宽 3 步。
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
        let changed = sol
            .state
            .iter()
            .zip(&self.el)
            .filter(|(&s, &e)| code(s) != e)
            .count();
        assert_eq!(changed, 0, "{tag}：{changed} 个单元的状态不同");
        let [_, px, py, sx, sy] = &self.fields;
        let qmax = largest(px.iter().chain(py));
        let dq = difference(&sol.px, px).max(difference(&sol.py, py)) / qmax;
        let g = self.grid;
        let reach = 0.5 * (g.mx as f64 * g.dx).hypot(g.my as f64 * g.dy);
        let c = self.creepage();
        let rigid = c.cksi.abs().max(c.ceta.abs()) + reach * c.cphi.abs();
        let smax = largest(sx.iter().chain(sy)).max(rigid);
        let ds = difference(&sol.sx, sx).max(difference(&sol.sy, sy)) / smax;
        let friction = f(&self.case, "mu") * f(&self.result, "fn");
        let df = (sol.fx - f(&self.result, "fx"))
            .abs()
            .max((sol.fy - f(&self.result, "fy")).abs())
            / friction;
        for (what, value) in [("面力", dq), ("滑移", ds), ("力", df)] {
            assert!(
                value <= limit,
                "{tag}：{what}相差 {value:e}，容差 {limit:e}"
            );
        }
        // 库把很小的力矩输出为零
        let dm = (sol.mz - f(&self.result, "mz")).abs() / (friction * reach);
        assert!(dm <= limit.max(0.5 * self.eps), "{tag}：力矩相差 {dm:e}");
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

/// 只用停滞判据的前三条时，收敛到错误解的问题：种类，是否取随机参数，种子。前八个中转回粘着的
/// 单元缩放系数接近零，后五个的末步为零。
pub const HARD: [(Kind, bool, u64); 13] = [
    (Kind::Symmetric, false, 155),
    (Kind::Strip, false, 111),
    (Kind::Strip, false, 1031),
    (Kind::Strip, false, 1386),
    (Kind::Symmetric, true, 1358),
    (Kind::Symmetric, true, 1527),
    (Kind::Strip, true, 243),
    (Kind::Strip, true, 396),
    (Kind::General, true, 26_432),
    (Kind::General, true, 30_245),
    (Kind::Strip, true, 3595),
    (Kind::Strip, true, 8417),
    (Kind::Strip, true, 8901),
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

/// 解的误差，以 SteadyGS 在 eps = 1e-12 下的解为准，相对于最大面力。
pub fn error(r: &TangentialRequest, sol: &TangentialSolution) -> f64 {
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
    let qmax = largest(exact.px.iter().chain(&exact.py)).max(1e-300);
    difference(&sol.px, &exact.px).max(difference(&sol.py, &exact.py)) / qmax
}

/// 随机的求解参数，粘着单元的缩放系数恒为正。
pub fn random_params(r: &mut Random) -> GdParams {
    let d_ifc = r.range(1., 3.);
    GdParams {
        projection: match r.int(0, 2) {
            0 => GdProjection::Trailing,
            1 => GdProjection::Down(r.int(2, 6)),
            _ => GdProjection::Keep(r.range(0.8, 0.97)),
        },
        betath: r.range(0., 0.2),
        kdowfb: r.int(1, 3),
        d_ifc,
        d_lin: r.range(-1., 0.7) * d_ifc,
        d_cns: r.range(0.7, 3.),
        d_slp: r.range(1., 3.),
        pow_s: r.range(0.8, 1.),
        convolution: Convolution::Direct,
    }
}
