//! Hertz 三维核验收测试：对照 Fortran 基线和 mpmath 参照。
//!
//! 数据来源：`tests/data/hertz3d/*.csv`。这些文件由 `tools/fortran_ref/gen_hertz_golden.py`
//! 生成，文件头写明了生成方式。容差的依据见 `docs/migration/README.md` 的 T1–T5，
//! 以及 `docs/migration/dossiers/hertz3d.md`。
//!
//! 运行 `cargo test --test hertz3d_acceptance -- --nocapture` 可以看到各组误差的统计。

mod support;

use contact_rs::hertz::{
    self, elliptic, Geometry, Hertz3dInput, Hertz3dSolution, NormalLoad, PENMIN,
};
use std::collections::HashMap;
use std::path::PathBuf;
use support::{exceeds, worst};

const EPS: f64 = f64::EPSILON;
const KEYS: [&str; 8] = ["a1", "b1", "aa", "bb", "pen", "fn", "cp", "rho"];

// ---------------------------------------------------------------- 数据读取

struct Table {
    cols: HashMap<String, usize>,
    rows: Vec<Vec<String>>,
}

impl Table {
    fn read(name: &str) -> Table {
        let path: PathBuf = [env!("CARGO_MANIFEST_DIR"), "tests", "data", "hertz3d", name]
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
}

/// |x| 处相邻浮点数的间距（与 Python `math.ulp` 一致）
fn ulp(x: f64) -> f64 {
    let a = x.abs();
    if a == 0.0 {
        f64::MIN_POSITIVE
    } else {
        f64::from_bits(a.to_bits() + 1) - a
    }
}

fn ulps(a: f64, b: f64) -> f64 {
    if a == b {
        0.0
    } else {
        (a - b).abs() / ulp(b)
    }
}

fn rel(a: f64, b: f64) -> f64 {
    if a == b {
        0.0
    } else {
        (a - b).abs() / b.abs()
    }
}

fn get(sol: &Hertz3dSolution, key: &str) -> f64 {
    match key {
        "a1" => sol.a1,
        "b1" => sol.b1,
        "aa" => sol.aa,
        "bb" => sol.bb,
        "pen" => sol.pen,
        "fn" => sol.fn_total,
        "cp" => sol.cp,
        "rho" => sol.rho,
        _ => unreachable!(),
    }
}

fn case_input(t: &Table, r: &[String]) -> Hertz3dInput {
    let geometry = if t.s(r, "ipotcn") == "-1" {
        Geometry::Curvatures {
            a1: t.f(r, "a1_in"),
            b1: t.f(r, "b1_in"),
        }
    } else {
        Geometry::SemiAxes {
            aa: t.f(r, "aa_in"),
            bb: t.f(r, "bb_in"),
        }
    };
    let load = if t.s(r, "norm") == "1" {
        NormalLoad::Force(t.f(r, "fn_in"))
    } else {
        NormalLoad::Penetration(t.f(r, "pen_in"))
    };
    Hertz3dInput {
        e_star: t.f(r, "e_star"),
        epshz: t.f(r, "epshz"),
        geometry,
        load,
    }
}

fn decisions_string(trace: &hertz::Hertz3dTrace) -> String {
    trace
        .bisection
        .as_ref()
        .map(|b| {
            b.decisions
                .iter()
                .map(|&d| if d { '1' } else { '0' })
                .collect()
        })
        .unwrap_or_default()
}

// ------------------------------------------------------------ H0 椭圆积分

/// T3/T1：B、D 对照 mpmath 不超过 4 ulp（规格第 4 节的目标）。对照 Fortran 不超过
/// 16 ulp：Fortran 的 ellip_bd 在 mc≈1.11e-16 附近的渐近分支本身就偏离真值约 9 ulp
/// （【运行】gen_hertz_golden 报告），再加上 Rust 自身的 4 ulp，留出余量。
#[test]
fn h0_assoc_bd_vs_oracle_and_fortran() {
    let t = Table::read("elliptic_bd.csv");
    let (mut worst_o, mut worst_f) = ([0.0f64; 2], [0.0f64; 2]);
    let mut fails = Vec::new();
    for r in &t.rows {
        let mc = t.f(r, "mc");
        let (b, d) = elliptic::assoc_bd(mc);
        let vo = [ulps(b, t.f(r, "oracle_b")), ulps(d, t.f(r, "oracle_d"))];
        let vf = [ulps(b, t.f(r, "fortran_b")), ulps(d, t.f(r, "fortran_d"))];
        for i in 0..2 {
            worst_o[i] = worst(worst_o[i], vo[i]);
            worst_f[i] = worst(worst_f[i], vf[i]);
        }
        if exceeds(worst(vo[0], vo[1]), 4.0) || exceeds(worst(vf[0], vf[1]), 16.0) {
            fails.push(format!(
                "{} mc={mc:e}: oracle ulps {vo:?}, fortran ulps {vf:?}",
                t.s(r, "case")
            ));
        }
    }
    println!(
        "H0 assoc_bd ({} 点): 对 mpmath 最大 ulp B={:.0} D={:.0}; 对 Fortran 最大 ulp B={:.0} D={:.0}",
        t.rows.len(), worst_o[0], worst_o[1], worst_f[0], worst_f[1]
    );
    assert!(fails.is_empty(), "超出容差:\n{}", fails.join("\n"));
}

/// eli 按二进制行为计算，即 mc·D/B（规格附录；源码写作 (E−B)/B）。用绝对容差比较：
/// 极扁时 eli 很小，按源码写法的舍入误差约为 1ε（绝对量）。容差为：对 mpmath 不超过 8ε，
/// 对 Fortran 不超过 16ε。K、E 对 mpmath 不超过 8 ulp，对 Fortran 不超过 16 ulp。
#[test]
fn h0_eli_vs_oracle_and_fortran() {
    let t = Table::read("eli.csv");
    let mut fails = Vec::new();
    let mut most = [0.0f64; 3];
    for r in &t.rows {
        let k = t.f(r, "k");
        let e = hertz::eli(k);
        let d_eli_o = (e.eli - t.f(r, "oracle_eli")).abs() / EPS;
        let d_eli_f = (e.eli - t.f(r, "fortran_eli")).abs() / EPS;
        let uk = [
            ulps(e.ellipk, t.f(r, "oracle_k")),
            ulps(e.ellipk, t.f(r, "fortran_k")),
        ];
        let ue = [
            ulps(e.ellipe, t.f(r, "oracle_e")),
            ulps(e.ellipe, t.f(r, "fortran_e")),
        ];
        most[0] = worst(most[0], d_eli_f);
        most[1] = worst(most[1], uk[1]);
        most[2] = worst(most[2], ue[1]);
        if exceeds(d_eli_o, 8.0)
            || exceeds(d_eli_f, 16.0)
            || exceeds(uk[0], 8.0)
            || exceeds(uk[1], 16.0)
            || exceeds(ue[0], 8.0)
            || exceeds(ue[1], 16.0)
        {
            fails.push(format!(
                "k={k:e}: |Δeli|/ε o={d_eli_o:.1} f={d_eli_f:.1}, K ulps {uk:?}, E ulps {ue:?}"
            ));
        }
    }
    assert_eq!(
        hertz::eli(0.0).eli,
        1.0,
        "eli(0) 必须恰为 1（圆形工况的二分依赖这一点）"
    );
    assert_eq!(hertz::eli(1.0).eli, 0.0, "eli(1) 必须恰为 0");
    println!(
        "H0 eli ({} 点): 对 Fortran 最大 |Δeli|/ε={:.1}, K {:.0} ulp, E {:.0} ulp",
        t.rows.len(),
        most[0],
        most[1],
        most[2]
    );
    assert!(fails.is_empty(), "超出容差:\n{}", fails.join("\n"));
}

// ---------------------------------------------------------- H1-H6 hzcalc3d

/// T1：二分判定序列与 Fortran 相同时，8 个输出对 Fortran 不超过 16 ulp。Fortran 自身算术链
/// 对"同一中间量下的精确值"不超过 6 ulp（【运行】），Rust 与之相当，再加上椭圆积分差异。
/// T2/T3：所有输出对精确真值的相对差不超过 1.05·band + 32ε。band 是真值在二分步长
/// 2^-n（含 eli 舍入导致的根偏移）和 mc 舍入扰动下的相对变化，由 mpmath 逐例计算。
#[test]
fn h1_h6_hertz3d_vs_fortran_and_truth() {
    let t = Table::read("cases.csv");
    let mut fails = Vec::new();
    let mut flips = Vec::new();
    let mut worst_f: HashMap<&str, f64> = HashMap::new();
    let mut worst_t: HashMap<&str, f64> = HashMap::new();
    let mut bitwise = 0usize;
    for r in &t.rows {
        let id = t.s(r, "case");
        let input = case_input(&t, r);
        let (sol, trace) = match hertz::hertz3d_traced(&input) {
            Ok(v) => v,
            Err(e) => {
                fails.push(format!("{id}: 返回错误 {e:?}"));
                continue;
            }
        };
        let same_path = decisions_string(&trace) == t.s(r, "f_decisions");
        if !same_path {
            let fd = t.s(r, "f_decisions");
            let rd = decisions_string(&trace);
            let first = fd.chars().zip(rd.chars()).position(|(a, b)| a != b);
            flips.push(format!(
                "{id}: 首个不同判定 {first:?}（Fortran {fd}，Rust {rd}）"
            ));
        }
        let mut all_equal = true;
        for k in KEYS {
            let v = get(&sol, k);
            let vf = t.f(r, &format!("f_{k}"));
            let vt = t.f(r, &format!("t_{k}"));
            let band = t.f(r, &format!("band_{k}"));
            let u = ulps(v, vf);
            all_equal &= u == 0.0;
            if same_path {
                let w = worst_f.entry(k).or_insert(0.0);
                *w = worst(*w, u);
                if exceeds(u, 16.0) {
                    fails.push(format!(
                        "{id} {k}: 对 Fortran {u:.0} ulp（同判定序列，T1 限 16）"
                    ));
                }
            }
            if vt != 0.0 {
                let allowed = 1.05 * band + 32.0 * EPS;
                let ratio = rel(v, vt) / allowed;
                let w = worst_t.entry(k).or_insert(0.0);
                *w = worst(*w, ratio);
                if exceeds(ratio, 1.0) {
                    fails.push(format!(
                        "{id} {k}: 对真值相对差 {:.3e} 超出 {allowed:.3e}",
                        rel(v, vt)
                    ));
                }
            }
        }
        bitwise += usize::from(all_equal);
    }
    println!(
        "H1-H6 ({} 例): 与 Fortran 8 个输出逐位相同 {bitwise} 例；判定序列不同 {} 例",
        t.rows.len(),
        flips.len()
    );
    for f in &flips {
        println!("  判定翻转 {f}");
    }
    let mut keys: Vec<_> = worst_f.iter().collect();
    keys.sort_by(|a, b| a.0.cmp(b.0));
    println!("  同序列时对 Fortran 最大 ulp: {keys:?}");
    let mut keys: Vec<_> = worst_t
        .iter()
        .map(|(k, v)| (k, (v * 1000.0).round() / 1000.0))
        .collect();
    keys.sort_by(|a, b| a.0.cmp(b.0));
    println!("  对真值误差 / 容差 的最大比值: {keys:?}");
    assert!(fails.is_empty(), "超出容差:\n{}", fails.join("\n"));
}

/// T3'：算术精度的独立验收，与 Fortran 无关。a_* 是 mpmath 在 Fortran 的同一组 double 中间量上
/// 计算的精确公式值：曲率分支取二分末点 x，半轴分支取 fl(1−fl(k·k))。Rust 与 Fortran 的判定
/// 序列相同时（见 H1–H6），两者的中间量逐位相同，所以 a_* 也就是 Rust 的"无舍入"值。
/// 容差 8 ulp 的依据：Fortran 对 a_* 的实测最大偏差为 6 ulp；独立核查测得半轴分支的 Rust 最大 3 ulp。
/// 这一项与 T2/T3 不同：T2/T3 对照的是"精确输入的物理解"，其中计入了 mc 舍入和二分步长。
#[test]
fn h1_h6_arithmetic_vs_oracle_at_same_intermediates() {
    let t = Table::read("cases.csv");
    let mut most: HashMap<&str, f64> = HashMap::new();
    let mut fails = Vec::new();
    for r in &t.rows {
        let id = t.s(r, "case");
        let (sol, trace) = hertz::hertz3d_traced(&case_input(&t, r)).expect("合法输入");
        if decisions_string(&trace) != t.s(r, "f_decisions") {
            continue; // 中间量不同，a_* 不适用；这种情况由 T2 的误差带覆盖
        }
        for k in KEYS {
            let want = t.f(r, &format!("a_{k}"));
            let u = ulps(get(&sol, k), want);
            let w = most.entry(k).or_insert(0.0);
            *w = worst(*w, u);
            if exceeds(u, 8.0) {
                fails.push(format!("{id} {k}: 对同中间量精确值 {u:.0} ulp（T3' 限 8）"));
            }
        }
    }
    let mut keys: Vec<_> = most.iter().collect();
    keys.sort_by(|a, b| a.0.cmp(b.0));
    println!("T3' 对同中间量精确值的最大 ulp: {keys:?}");
    assert!(fails.is_empty(), "超出容差:\n{}", fails.join("\n"));
}

// --------------------------------------------------------------- H3 关系

fn solve(input: &Hertz3dInput) -> (Hertz3dSolution, hertz::Hertz3dTrace) {
    hertz::hertz3d_traced(input).expect("合法输入")
}

const E_STAR: f64 = 82000.0 / (1.0 - 0.28);
const WA: f64 = 1.0 / (2.0 * 460.0);
const WB: f64 = 1.0 / (2.0 * 300.0);

fn curv(a1: f64, b1: f64, load: NormalLoad) -> Hertz3dInput {
    Hertz3dInput {
        e_star: E_STAR,
        epshz: hertz::EPSHZ_HZSOL,
        geometry: Geometry::Curvatures { a1, b1 },
        load,
    }
}

/// T5：交换 a1、b1（或 aa、bb）后结果逐位对称。Fortran 源码中两条路径做的是同一个除法和
/// 交换律加法，所以应逐位相同。
#[test]
fn h3_swap_symmetry_is_bitwise() {
    for (a1, b1) in [(WA, WB), (1e-5, 1e-2), (1.0, 1.0 + 1e-12)] {
        for load in [NormalLoad::Force(1e5), NormalLoad::Penetration(0.05)] {
            let (s, _) = solve(&curv(a1, b1, load));
            let (w, _) = solve(&curv(b1, a1, load));
            assert_eq!(
                (s.aa, s.bb, s.pen, s.fn_total, s.cp, s.rho),
                (w.bb, w.aa, w.pen, w.fn_total, w.cp, w.rho)
            );
        }
    }
    let semi = |aa, bb| Hertz3dInput {
        e_star: E_STAR,
        epshz: hertz::EPSHZ_HZSOL,
        geometry: Geometry::SemiAxes { aa, bb },
        load: NormalLoad::Force(82000.0),
    };
    let (s, _) = solve(&semi(8.0, 4.0));
    let (w, _) = solve(&semi(4.0, 8.0));
    assert_eq!(
        (s.a1, s.b1, s.pen, s.cp, s.rho),
        (w.b1, w.a1, w.pen, w.cp, w.rho)
    );
}

/// T5：载荷齐次。Fn×8 时半轴×2、pen×4、p0×2，误差不超过 8 ulp；形状量 k、K、E 逐位不变。
/// 这条检查抓不到常数因子错误，需要配合 H1、H2 一起使用。
#[test]
fn h3_load_homogeneity() {
    let (s1, t1) = solve(&curv(WA, WB, NormalLoad::Force(1e5)));
    let (s8, t8) = solve(&curv(WA, WB, NormalLoad::Force(8e5)));
    assert_eq!((t1.k, t1.ellipk, t1.ellipe), (t8.k, t8.ellipk, t8.ellipe));
    for (name, got, want) in [
        ("aa", s8.aa, 2.0 * s1.aa),
        ("bb", s8.bb, 2.0 * s1.bb),
        ("cp", s8.cp, 2.0 * s1.cp),
        ("pen", s8.pen, 4.0 * s1.pen),
        ("p0", s8.max_pressure(), 2.0 * s1.max_pressure()),
    ] {
        assert!(
            ulps(got, want) <= 8.0,
            "{name}: {got:e} vs {want:e} ({:.1} ulp)",
            ulps(got, want)
        );
    }
}

/// T5：N=1 与 N=0 往返（同一条曲率分支，k 相同），Fn 回到原值，误差不超过 8 ulp。
/// 分支往返（先走 -1 再走 -3）的误差界由二分误差带决定：a1、b1 的相对差不超过
/// 4·max(band_aa, band_bb)（band 取自 cases.csv 的 H2e 行；系数 4 来自 y 对 g 的局部
/// 幂次约 1.5，再乘以 aa、bb 两项之和）。
#[test]
fn h3_round_trips() {
    let (s, _) = solve(&curv(WA, WB, NormalLoad::Force(1e5)));
    let (back, _) = solve(&curv(WA, WB, NormalLoad::Penetration(s.pen)));
    assert!(
        ulps(back.fn_total, 1e5) <= 8.0,
        "Fn 往返 {:e}",
        back.fn_total
    );

    let t = Table::read("cases.csv");
    let row = t
        .rows
        .iter()
        .find(|r| t.s(r, "case") == "H2e")
        .expect("H2e");
    let band = t.f(row, "band_aa").max(t.f(row, "band_bb"));
    let semi = Hertz3dInput {
        e_star: E_STAR,
        epshz: hertz::EPSHZ_HZSOL,
        geometry: Geometry::SemiAxes { aa: s.aa, bb: s.bb },
        load: NormalLoad::Force(1e5),
    };
    let (b, _) = solve(&semi);
    for (name, got, want) in [("a1", b.a1, WA), ("b1", b.b1, WB)] {
        assert!(
            rel(got, want) <= 4.0 * band + 32.0 * EPS,
            "{name}: 相对差 {:e}，限 {:e}",
            rel(got, want),
            4.0 * band
        );
    }
}

/// T5：单位缩放（mm→m：长度×1e-3，曲率×1e3，E*×1e6，力不变）后，各量按量纲缩放，误差
/// 不超过 16 ulp。依据：Fortran 在同一工况下 pen 的误差已达 8 ulp（【运行】），原因是缩放后
/// 的输入各自经过一次舍入。隐藏的带单位常数（PENMIN、TINY）在这个工况下不起作用。
#[test]
fn h3_unit_scaling() {
    let (mm, tm) = solve(&curv(WA, WB, NormalLoad::Force(1e5)));
    let inp = Hertz3dInput {
        e_star: E_STAR * 1e6,
        epshz: hertz::EPSHZ_HZSOL,
        geometry: Geometry::Curvatures {
            a1: WA * 1e3,
            b1: WB * 1e3,
        },
        load: NormalLoad::Force(1e5),
    };
    let (m, tmm) = solve(&inp);
    if decisions_string(&tm) == decisions_string(&tmm) {
        for (name, got, want) in [
            ("aa", m.aa, mm.aa * 1e-3),
            ("bb", m.bb, mm.bb * 1e-3),
            ("pen", m.pen, mm.pen * 1e-3),
            ("rho", m.rho, mm.rho * 1e-3),
        ] {
            assert!(
                ulps(got, want) <= 16.0,
                "{name}: {:.1} ulp",
                ulps(got, want)
            );
        }
    } else {
        println!("单位缩放：y 的舍入改变了二分判定，退回到误差带检查");
        assert!(rel(m.aa, mm.aa * 1e-3) < 1e-8);
    }
}

// ------------------------------------------------------------- -2 路径

/// elliptic_to_curv：与 Fortran 对照（Python 复刻的外层迭代，内层调用 Fortran 的 hzcalc3d）。
/// 收敛状态必须与 Fortran 相同。Fortran 跑满 101 次即视为未收敛，见 LEDGER L-020。
/// 收敛的工况：b1、aa、bb 等量的相对差不超过 1e-7。依据是两边都满足
/// |aa/bb−aob| ≤ 10·epshz·aob ≈ 1e-8，aob 对 b1 的局部幂次约 0.65，所以 b1 之差不超过约 3e-8。
/// 未收敛的工况：放宽到 1e-6。依据是两边都停在内层二分的噪声底附近，g≈0.1 时约 1e-7。
#[test]
fn h4_from_aspect_vs_fortran() {
    let t = Table::read("aspect_cases.csv");
    for r in &t.rows {
        let id = t.s(r, "case");
        let load = if t.s(r, "norm") == "1" {
            NormalLoad::Force(t.f(r, "fn_in"))
        } else {
            NormalLoad::Penetration(t.f(r, "pen_in"))
        };
        let aob = t.f(r, "aob");
        let epshz = t.f(r, "epshz");
        let res = hertz::hertz3d_from_aspect(t.f(r, "e_star"), epshz, t.f(r, "a1"), aob, load)
            .unwrap_or_else(|e| panic!("{id}: {e:?}"));
        let fortran_converged = t.s(r, "f_iterations").parse::<u32>().expect("迭代数") <= 100;
        assert_eq!(
            res.converged, fortran_converged,
            "{id}: 收敛状态与 Fortran 不同"
        );
        let s = res.solution;
        let limit = if fortran_converged {
            assert!(
                (s.aa / s.bb - aob).abs() <= 10.0 * epshz * aob,
                "{id}: aa/bb={}",
                s.aa / s.bb
            );
            1e-7
        } else {
            assert_eq!(res.iterations, 101, "{id}");
            1e-6
        };
        for (name, got, col) in [
            ("b1", s.b1, "f_b1"),
            ("aa", s.aa, "f_aa"),
            ("bb", s.bb, "f_bb"),
            ("pen", s.pen, "f_pen"),
            ("fn", s.fn_total, "f_fn"),
            ("cp", s.cp, "f_cp"),
            ("rho", s.rho, "f_rho"),
        ] {
            let want = t.f(r, col);
            assert!(rel(got, want) <= limit, "{id} {name}: {got:e} vs {want:e}");
        }
        println!(
            "{id}: 迭代 Rust {} / Fortran {}",
            res.iterations,
            t.s(r, "f_iterations")
        );
    }
}

// ---------------------------------------------------------- H7 非法输入

/// 错误契约（规格第 5 节）：与 Fortran 比较行为类别，不比较数值。
#[test]
fn h7_invalid_inputs_follow_the_contract() {
    let t = Table::read("invalid_cases.csv");
    for r in &t.rows {
        let id = t.s(r, "case");
        let geometry = if t.s(r, "ipotcn") == "-1" {
            Geometry::Curvatures {
                a1: t.f(r, "a1"),
                b1: t.f(r, "b1"),
            }
        } else {
            Geometry::SemiAxes {
                aa: t.f(r, "aa"),
                bb: t.f(r, "bb"),
            }
        };
        let load = if t.s(r, "norm") == "1" {
            NormalLoad::Force(t.f(r, "fn"))
        } else {
            NormalLoad::Penetration(t.f(r, "pen"))
        };
        let input = Hertz3dInput {
            e_star: t.f(r, "e_star"),
            epshz: t.f(r, "epshz"),
            geometry,
            load,
        };
        let expected = t.s(r, "expected_rust");
        let got = hertz::hertz3d_traced(&input);
        match expected {
            "Ok_zero" => {
                let (s, _) = got.unwrap_or_else(|e| panic!("{id}: 应为零接触解，得到 {e:?}"));
                assert_eq!((s.cp, s.aa, s.bb), (0.0, 0.0, 0.0), "{id}");
                match load {
                    NormalLoad::Force(_) => assert_eq!(s.pen, 0.0, "{id}"),
                    NormalLoad::Penetration(p) => assert_eq!((s.pen, s.fn_total), (p, 0.0), "{id}"),
                }
            }
            "Ok_clamped" => {
                let (s, tr) = got.unwrap_or_else(|e| panic!("{id}: 应为钳位解，得到 {e:?}"));
                assert!(tr.penetration_clamped, "{id}");
                assert_eq!(s.pen, PENMIN, "{id}");
            }
            variant => {
                let err = got
                    .err()
                    .unwrap_or_else(|| panic!("{id}: 应返回 {variant}"));
                assert!(
                    format!("{err:?}").starts_with(variant),
                    "{id}: 应为 {variant}，得到 {err:?}"
                );
                assert!(!err.to_string().is_empty());
            }
        }
    }
    let nan = Hertz3dInput {
        e_star: E_STAR,
        epshz: hertz::EPSHZ_HZSOL,
        geometry: Geometry::Curvatures {
            a1: f64::NAN,
            b1: 1e-3,
        },
        load: NormalLoad::Force(1e4),
    };
    assert!(format!("{:?}", hertz::hertz3d(&nan).unwrap_err()).starts_with("NonFiniteInput"));
}
