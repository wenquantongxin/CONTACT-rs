//! 弹性影响系数验收测试：与 Fortran 基线及数值积分真值对照。
//!
//! 数据：`tests/data/inflcf/*.csv`，由 `tools/fortran_ref/gen_inflcf_golden.py` 生成，
//! 生成方式见各文件头。各列含义：
//! - f：Fortran `elascf_pcwcns` 的结果，通过 `tools/fortran_ref/drivers/` 中的驱动程序调用编译后的二进制得到；
//! - t：把点力解在单元上做 mpmath 数值积分得到的真值；
//! - s：闭式公式的误差尺度，即累加时各项的量级，计入了 y+r、x+r 相消带来的放大。
//!
//! 容差依据见 `docs/migration/dossiers/inflcf_elastic.md`。运行
//! `cargo test --test inflcf_acceptance -- --nocapture` 可以看到统计结果。

mod support;

use contact_rs::influence::{elastic_piecewise_constant, ElasticParams, GridSpec};
use std::collections::HashMap;
use std::path::PathBuf;
use support::{exceeds, gap, worst};

const EPS: f64 = f64::EPSILON;

struct Table {
    cols: HashMap<String, usize>,
    rows: Vec<Vec<String>>,
}

impl Table {
    fn read(name: &str) -> Table {
        let path: PathBuf = [env!("CARGO_MANIFEST_DIR"), "tests", "data", "inflcf", name]
            .iter()
            .collect();
        let text = std::fs::read_to_string(&path)
            .unwrap_or_else(|e| panic!("无法读取 {}: {e}", path.display()));
        let mut lines = text
            .lines()
            .filter(|l| !l.starts_with('#') && !l.trim().is_empty());
        let header = lines.next().expect("缺少表头");
        let cols = header
            .split(',')
            .enumerate()
            .map(|(i, c)| (c.to_string(), i))
            .collect();
        let rows = lines
            .map(|l| l.split(',').map(str::to_string).collect())
            .collect();
        Table { cols, rows }
    }

    fn s<'a>(&self, row: &'a [String], col: &str) -> &'a str {
        &row[*self.cols.get(col).unwrap_or_else(|| panic!("缺少列 {col}"))]
    }

    fn f(&self, row: &[String], col: &str) -> f64 {
        let s = self.s(row, col);
        s.parse::<f64>()
            .unwrap_or_else(|e| panic!("列 {col} 的值 {s:?} 无法解析: {e}"))
    }

    fn u(&self, row: &[String], col: &str) -> usize {
        self.s(row, col).parse().expect("整数列")
    }

    fn i(&self, row: &[String], col: &str) -> isize {
        self.s(row, col).parse().expect("整数列")
    }
}

/// T1：Rust 与 Fortran 对照，|Δ| ≤ 8ε·s；误差尺度为零的条目要求逐位相等。
/// 依据：两边执行同一闭式算法，角点坐标、r 和 y+r 都按相同的双精度运算得到，判定条件也相同。
/// 两者只在 ln、atan 的末位实现上有差异，再经过累加放大，所以差异上界是 c·ε·s。
/// T3：Rust 与真值对照，|rust−t| ≤ |f−t| + 8ε·s，即 Rust 不比 Fortran 离真值更远（舍入噪声除外）。
/// |f−t| 本身反映了闭式算法的方法误差（相消，以及 tolx、|K|<1e-6 两条规则），兼容实现会继承它，
/// 档案中另有量化。
/// NaN：Fortran 为 NaN 的条目（观测点落在角点、K≠0 时出现 0·ln 0），Rust 也必须是 NaN。
#[test]
fn coefficients_vs_fortran_and_truth() {
    let cases = Table::read("cases.csv");
    let coef = Table::read("coefficients.csv");
    let mut matrices = HashMap::new();
    for r in &cases.rows {
        let params = ElasticParams {
            ak: cases.f(r, "ak"),
            nu: cases.f(r, "nu"),
        };
        let grid = GridSpec {
            mx: cases.u(r, "mx"),
            my: cases.u(r, "my"),
            dx: cases.f(r, "dx"),
            dy: cases.f(r, "dy"),
            xshift: cases.f(r, "xshift"),
            yshift: cases.f(r, "yshift"),
        };
        let m = elastic_piecewise_constant(params, grid)
            .unwrap_or_else(|e| panic!("{}: {e:?}", cases.s(r, "case")));
        matrices.insert(cases.s(r, "case").to_string(), m);
    }
    let mut fails = Vec::new();
    let mut stats: HashMap<String, (usize, usize, f64, f64, f64)> = HashMap::new();
    for r in &coef.rows {
        let case = coef.s(r, "case");
        let m = &matrices[case];
        let (ix, iy) = (coef.i(r, "ix"), coef.i(r, "iy"));
        let (ik, jk) = (coef.u(r, "ik"), coef.u(r, "jk"));
        let v = m.get(ix, iy, ik, jk);
        let (fv, tv, s) = (coef.f(r, "f"), coef.f(r, "t"), coef.f(r, "s"));
        let e = stats
            .entry(case.to_string())
            .or_insert((0, 0, 0.0, 0.0, 0.0));
        e.0 += 1;
        let tag = format!("{case} cf({ix},{iy},{ik},{jk})");
        if fv.is_nan() {
            if !v.is_nan() {
                fails.push(format!("{tag}: Fortran 为 NaN，Rust 为 {v:e}"));
            }
            continue;
        }
        if v.is_nan() {
            fails.push(format!("{tag}: Rust 为 NaN，Fortran 为 {fv:e}"));
            continue;
        }
        if v == fv {
            e.1 += 1;
        }
        let d_f = (v - fv).abs();
        if s == 0.0 || !s.is_finite() {
            if d_f != 0.0 && !(s.is_infinite()) {
                fails.push(format!(
                    "{tag}: s=0 时应逐位相等，Rust {v:e}，Fortran {fv:e}"
                ));
            }
            continue;
        }
        let rf = d_f / (EPS * s);
        let rt = (v - tv).abs() / (EPS * s);
        let ft = (fv - tv).abs() / (EPS * s);
        e.2 = worst(e.2, rf);
        e.3 = worst(e.3, rt);
        e.4 = e.4.max(ft);
        if exceeds(rf, 8.0) {
            fails.push(format!(
                "{tag}: 对 Fortran {d_f:.3e} = {rf:.1}·ε·s（T1 限 8）"
            ));
        }
        if exceeds(gap(v, tv), (fv - tv).abs() + 8.0 * EPS * s) {
            fails.push(format!(
                "{tag}: 对真值 {:.3e} 超出 |f−t|+8εs = {:.3e}",
                (v - tv).abs(),
                (fv - tv).abs() + 8.0 * EPS * s
            ));
        }
    }
    let mut names: Vec<_> = stats.keys().cloned().collect();
    names.sort();
    println!("案例 | 条目 | 与 Fortran 逐位相同 | max|r−f|/(εs) | max|r−t|/(εs) | max|f−t|/(εs)");
    for n in names {
        let (cnt, eq, rf, rt, ft) = stats[&n];
        println!("{n} | {cnt} | {eq} | {rf:.2} | {rt:.3e} | {ft:.3e}");
    }
    assert!(
        fails.is_empty(),
        "超出容差（{} 条）:\n{}",
        fails.len(),
        fails.join("\n")
    );
}

/// 对称赋值逐位成立（:595-601），不依赖 Fortran。
#[test]
fn symmetry_assignments_are_exact() {
    let cases = Table::read("cases.csv");
    for r in &cases.rows {
        let (mx, my) = (cases.u(r, "mx"), cases.u(r, "my"));
        let m = elastic_piecewise_constant(
            ElasticParams {
                ak: cases.f(r, "ak"),
                nu: cases.f(r, "nu"),
            },
            GridSpec {
                mx,
                my,
                dx: cases.f(r, "dx"),
                dy: cases.f(r, "dy"),
                xshift: cases.f(r, "xshift"),
                yshift: cases.f(r, "yshift"),
            },
        )
        .unwrap();
        for iy in -(my as isize)..(my as isize) {
            for ix in -(mx as isize)..(mx as isize) {
                let same = |a: f64, b: f64| a == b || (a.is_nan() && b.is_nan());
                assert!(same(m.get(ix, iy, 1, 2), m.get(ix, iy, 2, 1)));
                assert!(same(m.get(ix, iy, 3, 1), -m.get(ix, iy, 1, 3)));
                assert!(same(m.get(ix, iy, 3, 2), -m.get(ix, iy, 2, 3)));
            }
        }
    }
}

/// 错误契约（规格第 4 节）。
#[test]
fn invalid_inputs_are_rejected() {
    let ok = GridSpec {
        mx: 2,
        my: 2,
        dx: 1.0,
        dy: 1.0,
        xshift: 0.0,
        yshift: 0.0,
    };
    let p = ElasticParams { ak: 0.0, nu: 0.28 };
    let err = |p: ElasticParams, g: GridSpec| {
        format!(
            "{:?}",
            elastic_piecewise_constant(p, g).expect_err("应返回错误")
        )
    };
    assert!(err(p, GridSpec { mx: 0, ..ok }).starts_with("EmptyGrid"));
    assert!(err(p, GridSpec { my: 0, ..ok }).starts_with("EmptyGrid"));
    assert!(err(p, GridSpec { dx: 0.0, ..ok }).starts_with("NonPositiveSpacing"));
    assert!(err(p, GridSpec { dy: -1.0, ..ok }).starts_with("NonPositiveSpacing"));
    assert!(err(ElasticParams { nu: f64::NAN, ..p }, ok).starts_with("NonFiniteInput"));
    assert!(err(
        p,
        GridSpec {
            xshift: f64::INFINITY,
            ..ok
        }
    )
    .starts_with("NonFiniteInput"));
}
