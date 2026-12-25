//! T-D5、T-V5 的 module 3 输入和输出。求解入口、算法、计数和收敛标志由各验收项核对。
use crate::reference::{f, u, Run};
use crate::support::{difference, gap, largest, worst};
use contact_rs::module3::{
    HertzGeometry, NormalControl, PatchError, PatchProblem, PatchResult, PotentialContact,
};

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

pub fn solve(
    run: &Run,
    chi: f64,
    solver: impl FnOnce(&PatchProblem<'_>) -> Result<PatchResult, PatchError>,
) -> PatchResult {
    let c = &run.case;
    let h;
    let potential = match c.get("geometry").map(String::as_str) {
        Some("hertz") => PotentialContact::Hertz {
            geometry: HertzGeometry::SemiAxes {
                aa: f(c, "aa"),
                bb: f(c, "bb"),
            },
            mx: run.grid.mx,
            my: run.grid.my,
            scale: f(c, "scale"),
        },
        Some("grid") | None => {
            h = undeformed(run);
            PotentialContact::Grid {
                grid: run.grid,
                xc1: f(c, "x0"),
                yc1: f(c, "y0"),
                h: &h,
            }
        }
        other => panic!("{}：不支持的几何 {other:?}", run.tag),
    };
    let value = f(c, "value");
    let control = match c["control"].as_str() {
        "fn" => NormalControl::Force(value),
        "pen" => NormalControl::Penetration(value),
        other => panic!("{}：不支持的法向控制 {other}", run.tag),
    };
    let mu = f(c, "mu");
    solver(&PatchProblem {
        potential,
        control,
        creepage: run.creepage(),
        veloc: 30_000.,
        chi,
        shear_modulus: f(c, "ga"),
        poisson: f(c, "nu"),
        fstat: mu,
        fkin: mu,
        maxgs: u(c, "maxgs"),
        maxin: u(c, "maxin"),
        maxout: 1,
        eps: run.eps,
    })
    .unwrap_or_else(|e| panic!("{}：{e:?}", run.tag))
}

/// 核对逐格状态、压力、面力、合力、力矩和压入量。返回压力与面力的相对差。
pub fn check(run: &Run, out: &PatchResult, tolerance: f64) -> (f64, f64) {
    let tag = &run.tag;
    let mu = f(&run.case, "mu");
    assert_eq!(out.eldiv, run.el, "{tag}：单元状态");
    let [pn, px, py, _, _] = &run.fields;
    let (pmax, qmax) = (largest(pn), largest(px.iter().chain(py)));
    let dpn = difference(&out.pn, pn);
    let dq = worst(difference(&out.px, px), difference(&out.py, py));
    assert!(dpn <= 1e-9 * pmax, "{tag}：压力相差 {dpn:e}");
    // 压力差经 q = μ·pn 传入面力
    assert!(
        dq <= tolerance * qmax + 2. * mu * dpn,
        "{tag}：面力相差 {dq:e}"
    );
    let friction = mu * f(&run.result, "fn");
    let g = run.grid;
    let reach = 0.5 * (g.mx as f64 * g.dx).hypot(g.my as f64 * g.dy);
    let limit = tolerance * friction;
    let mz = f(&run.result, "mz");
    // 库把小于 0.5·eps·μFn 的力矩输出为零
    let zeroed = if mz == 0. {
        0.5 * run.eps * friction
    } else {
        0.
    };
    for (name, value, tolerance) in [
        ("fn", out.contact_forces[0], 1e-9 * friction / mu),
        ("fx", out.contact_forces[1], limit),
        ("fy", out.contact_forces[2], limit),
        ("mz", out.contact_forces[3], limit * reach + zeroed),
        ("pen", out.pen, 1e-9 * f(&run.result, "pen")),
    ] {
        let d = gap(value, f(&run.result, name));
        assert!(
            d <= tolerance,
            "{tag}：{name} 相差 {d:e}，容差 {tolerance:e}"
        );
    }
    (dpn / pmax, dq / qmax)
}
