//! 验收：SIMPACK 型面的读取、处理与样条（module 1）。
//!
//! 数据：`tests/data/wr_profile/`，由 `tools/fortran_ref/gen_profile_golden.py` 通过 CONTACT 库接口生成：
//! cntc_setProfileInputFname 之后直接用 cntc_getProfileValues 读回，不经过 calculate。
//! 判据与容差依据见 `docs/migration/specs/wr_profile.md` 第 4 节。
//! 运行 `cargo test --release --test wr_profile_acceptance -- --nocapture` 查看统计结果。

mod support;

use contact_rs::profile::{gauge_point, read_simpack_file, Profile, ProfileOptions};
use std::collections::HashMap;
use std::f64::consts::PI;
use std::path::PathBuf;
use support::{exceeds, worst};

const EPS: f64 = f64::EPSILON;
/// 标定后的容差（规格附录）：s、y、z 与轨距点逐位相同；倾角 ≤ 2 ulp(π)，
/// 来自 atan2 的实现差异（Rust 标准库对 Intel SVML）。
const ANGLE_ULPS: f64 = 2.0;

fn data_dir() -> PathBuf {
    [env!("CARGO_MANIFEST_DIR"), "tests", "data", "wr_profile"]
        .iter()
        .collect()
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

    fn i(&self, r: &[String], c: &str) -> i64 {
        self.s(r, c)
            .parse()
            .unwrap_or_else(|e| panic!("列 {c}: {e}"))
    }
}

struct Case {
    name: String,
    file: String,
    iparam: Vec<i32>,
    rparam: Vec<f64>,
    code: i64,
    ierror: i64,
    nodes: usize,
}

#[derive(Default, Clone)]
struct Sample {
    s: Vec<f64>,
    y: Vec<f64>,
    z: Vec<f64>,
    angle: Vec<f64>,
}

struct Data {
    cases: Vec<Case>,
    /// (case, isampl, ds_out) → 采样
    samples: HashMap<(String, i64, String), Sample>,
    gauge: HashMap<String, [f64; 6]>,
}

fn load() -> Data {
    let t = Table::read("cases.csv");
    let cases = t
        .rows
        .iter()
        .map(|r| Case {
            name: t.s(r, "case").to_string(),
            file: t.s(r, "file").to_string(),
            iparam: t
                .s(r, "iparam")
                .split_whitespace()
                .map(|v| v.parse().expect("iparam"))
                .collect(),
            rparam: t
                .s(r, "rparam")
                .split_whitespace()
                .map(|v| v.parse().expect("rparam"))
                .collect(),
            code: t.i(r, "code"),
            ierror: t.i(r, "ierror"),
            nodes: t.i(r, "nodes") as usize,
        })
        .collect();
    let st = Table::read("samples.csv");
    let mut samples: HashMap<(String, i64, String), Sample> = HashMap::new();
    for r in &st.rows {
        let k = (
            st.s(r, "case").to_string(),
            st.i(r, "isampl"),
            st.s(r, "ds_out").to_string(),
        );
        let e = samples.entry(k).or_default();
        assert_eq!(e.s.len() as i64, st.i(r, "i"), "samples.csv 行序");
        e.s.push(st.f(r, "s"));
        e.y.push(st.f(r, "y"));
        e.z.push(st.f(r, "z"));
        e.angle.push(st.f(r, "angle"));
    }
    let gt = Table::read("gauge.csv");
    let gauge = gt
        .rows
        .iter()
        .map(|r| {
            let mut v = [0.0; 6];
            for (j, x) in v.iter_mut().enumerate() {
                *x = gt.f(r, &format!("v{}", j + 1));
            }
            (gt.s(r, "case").to_string(), v)
        })
        .collect();
    Data {
        cases,
        samples,
        gauge,
    }
}

fn options(c: &Case) -> ProfileOptions {
    let mut o = ProfileOptions::default();
    if let Some(&m) = c.iparam.get(2) {
        o.mirror_y = m;
    }
    if let Some(&v) = c.rparam.first() {
        o.scale = v;
    }
    if let Some(&v) = c.rparam.get(1) {
        o.smooth = v;
    }
    o
}

fn read(c: &Case) -> Result<Profile, i32> {
    read_simpack_file(&data_dir().join(&c.file), &options(c)).map_err(|e| e.code())
}

/// 以 scale 为量级的 ulp 数。
fn ulps(a: f64, b: f64, scale: f64) -> f64 {
    (a - b).abs() / (EPS * scale.max(f64::MIN_POSITIVE))
}

fn wrap(d: f64) -> f64 {
    if d > PI {
        d - 2.0 * PI
    } else if d < -PI {
        d + 2.0 * PI
    } else {
        d
    }
}

fn max_abs(v: &[f64]) -> f64 {
    v.iter().fold(0.0, |m, x| worst(m, x.abs()))
}

#[derive(Default)]
struct Worst {
    s: f64,
    yz: f64,
    angle: f64,
}

/// 与 Fortran 的一组采样比较（T-PF1、T-PF2）。
fn compare_sampling(
    tag: &str,
    p: &Profile,
    isampl: i64,
    ds_out: f64,
    f: &Sample,
    w: &mut Worst,
    errs: &mut Vec<String>,
) {
    let pos = p.sample_positions(isampl as i32, ds_out);
    if pos.len() != f.s.len() {
        errs.push(format!("{tag}: 采样点数 {} vs {}", pos.len(), f.s.len()));
        return;
    }
    let ss = max_abs(&f.s);
    let sy = max_abs(&f.y).max(max_abs(&f.z));
    for i in 0..pos.len() {
        if pos[i] != f.s[i] {
            w.s = worst(w.s, ulps(pos[i], f.s[i], ss));
        }
        let (y, z) = p.values_at(pos[i]);
        w.yz = worst(w.yz, worst(ulps(y, f.y[i], sy), ulps(z, f.z[i], sy)));
        let a = p.inclination_at(pos[i]);
        w.angle = worst(w.angle, wrap(a - f.angle[i]).abs() / (EPS * PI));
    }
    // T-PF1、T-PF2：s（含节点上的弧长）与采样位置逐位相同
    if w.s > 0.0 {
        errs.push(format!("{tag}: s 差 {:.1} ulp", w.s));
    }
    if w.yz > 0.0 {
        errs.push(format!("{tag}: y/z 差 {:.1} ulp", w.yz));
    }
    if w.angle > ANGLE_ULPS {
        errs.push(format!("{tag}: 倾角差 {:.1} ulp", w.angle));
    }
}

// ---------------------------------------------------------------------------------------------
// T-PF1 至 T-PF3：MBench 与合成算例对照库

#[test]
fn t_pf1_to_pf3_profiles_match_library() {
    let d = load();
    let mut errs = Vec::new();
    for c in &d.cases {
        match (read(c), c.code) {
            (Err(code), 0) => errs.push(format!("{}: Rust 报错 {code}，库正常", c.name)),
            (Err(code), _) => {
                if i64::from(code) != c.ierror {
                    errs.push(format!("{}: 错误码 {code}，库为 {}", c.name, c.ierror));
                }
                println!("{:18} 错误码 {code}（库 {}）", c.name, c.ierror);
            }
            (Ok(p), code) if code != 0 => {
                errs.push(format!(
                    "{}: Rust 正常（{} 个节点），库报错 {}",
                    c.name,
                    p.y.len(),
                    c.ierror
                ));
            }
            (Ok(p), _) => {
                if p.y.len() != c.nodes {
                    errs.push(format!("{}: 节点数 {} vs {}", c.name, p.y.len(), c.nodes));
                    continue;
                }
                let nodes = &d.samples[&(c.name.clone(), -1, "1.0".to_string())];
                // 节点坐标逐位相同（末节点由上一段多项式求值，不在此列）
                let n = p.y.len();
                let bad = (0..n - 1)
                    .filter(|&i| p.y[i] != nodes.y[i] || p.z[i] != nodes.z[i])
                    .count();
                if bad > 0 {
                    errs.push(format!("{}: {bad} 个节点坐标不逐位相同", c.name));
                }
                let mut line = format!("{:18} 节点 {n:4}", c.name);
                for ((name, isampl, ds), f) in d.samples.iter().filter(|(k, _)| k.0 == c.name) {
                    let ds_out: f64 = ds.parse().expect("ds_out");
                    let mut w = Worst::default();
                    let tag = format!("{name}/isampl={isampl}");
                    compare_sampling(&tag, &p, *isampl, ds_out, f, &mut w, &mut errs);
                    line += &format!(
                        "  [{isampl:2}] s {:.1} yz {:.1} 角 {:.1}",
                        w.s, w.yz, w.angle
                    );
                }
                println!("{line}（ulp）");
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
// T-PF4：轨距点

#[test]
fn t_pf4_gauge_point() {
    let d = load();
    let mut errs = Vec::new();
    for c in d.cases.iter().filter(|c| d.gauge.contains_key(&c.name)) {
        let p = read(c).unwrap_or_else(|e| panic!("{}: 读型面失败 {e}", c.name));
        let g = gauge_point(&p, 14.0, 0.0).unwrap_or_else(|e| panic!("{}: {}", c.name, e.code()));
        let mine = [
            g.y_gauge0,
            g.y_gauge1,
            1435.0 / 2.0 - g.y_gauge0,
            -g.z_min,
            g.z_gauge1,
            14.0 + g.z_min,
        ];
        let f = d.gauge[&c.name];
        let scale = max_abs(&f[..3]).max(14.0);
        let worst = (0..6).map(|j| ulps(mine[j], f[j], scale)).fold(0.0, worst);
        if worst > 0.0 {
            errs.push(format!("{}: 轨距点 {mine:?} vs {f:?}", c.name));
        }
        println!("{:18} 轨距点最大差 {worst:.1} ulp", c.name);
    }
    assert!(
        errs.is_empty(),
        "{} 处不符:\n{}",
        errs.len(),
        errs.join("\n")
    );
}

// ---------------------------------------------------------------------------------------------
// T-PF5：不依赖 Fortran 的检查

#[test]
fn t_pf5_spline_and_processing_properties() {
    let d = load();
    let by_name: HashMap<&str, &Case> = d.cases.iter().map(|c| (c.name.as_str(), c)).collect();
    let mut errs = Vec::new();
    for c in d.cases.iter().filter(|c| c.code == 0) {
        let p = read(c).expect("读型面");
        let n = p.y.len();
        let (ay, az) = p.spline.coefficients();
        let scale = max_abs(&p.y).max(max_abs(&p.z));
        // 节点处插值准确
        for i in 0..n - 1 {
            let (y, z) = p.values_at(p.s[i]);
            if y != p.y[i] || z != p.z[i] {
                errs.push(format!("{}: 节点 {i} 处插值不准确", c.name));
                break;
            }
        }
        // 分段内部节点处一、二阶导数连续；分段两端二阶导数为零。
        // 一阶导数 a1 = Δf/h − …，其舍入约为 ε·|f|/h，节点很密处会放大（UIC60 末端 h = 1.9e-5 mm），
        // 所以斜率的判据按相邻两段中较短者 h 计：16ε·(|f|max/h + |a1|)。二阶导数 c 由 LDLᵀ 解出，前一段的终点值
        // 6·a3·h + 2·a2 = 2·c(k+1) 只差舍入，判据取 1e-12·max|2a2|（实测不超过 1.2e-16）。
        let s2 = ay
            .iter()
            .chain(az.iter())
            .map(|a| (2.0 * a[2]).abs())
            .fold(0.0, worst);
        let (mut worst_c1, mut worst_c2, mut worst_end): (f64, f64, f64) = (0.0, 0.0, 0.0);
        for sec in p.sections.windows(2) {
            let (i0, i1) = (sec[0], sec[1]);
            for a in [ay, az] {
                for k in i0 + 1..i1 {
                    let h = p.s[k] - p.s[k - 1];
                    let c1 = (3.0 * a[k - 1][3] * h + 2.0 * a[k - 1][2]) * h + a[k - 1][1];
                    let c2 = 6.0 * a[k - 1][3] * h + 2.0 * a[k - 1][2];
                    // 右侧的 a1 由右段 Δf/h 算出：舍入按相邻两段中较短的一段放大
                    let hmin = h.min(p.s[k + 1] - p.s[k]);
                    let lim1 = 16.0 * EPS * (scale / hmin + a[k][1].abs());
                    worst_c1 = worst(worst_c1, (c1 - a[k][1]).abs() / lim1);
                    worst_c2 = worst(
                        worst_c2,
                        (c2 - 2.0 * a[k][2]).abs() / s2.max(f64::MIN_POSITIVE),
                    );
                }
                let h = p.s[i1] - p.s[i1 - 1];
                let end = (6.0 * a[i1 - 1][3] * h + 2.0 * a[i1 - 1][2]).abs() * h;
                worst_end = worst(worst_end, worst(a[i0][2].abs(), end));
            }
        }
        if worst_c1 > 1.0 || worst_c2 > 1e-12 || worst_end > 1e-12 {
            errs.push(format!(
                "{}: 斜率连续性占限值 {worst_c1:.2}，曲率连续性 {worst_c2:e}，端点二阶导数 {worst_end:e}",
                c.name
            ));
        }
        // 无大角修正时，s 的差等于弦长
        if c.name != "rail_bigangle" {
            let smax = max_abs(&p.s);
            let worst = (0..n - 1)
                .map(|i| {
                    let ds = ((p.y[i + 1] - p.y[i]).powi(2) + (p.z[i + 1] - p.z[i]).powi(2)).sqrt();
                    ulps(p.s[i + 1] - p.s[i], ds, smax)
                })
                .fold(0.0, worst);
            if worst > 8.0 {
                errs.push(format!("{}: s 差与弦长相差 {worst:.1} ulp", c.name));
            }
        }
        // 整体顺序（库的规则，m_profile.f90:2707-2747）：钢轨 y(1) < y(n)，车轮 y(1) > y(n)；
        // MBench 型面另外严格单调
        let is_rail = c.file.ends_with(".prr");
        if (is_rail && p.y[0] >= p.y[n - 1]) || (!is_rail && p.y[0] <= p.y[n - 1]) {
            errs.push(format!("{}: 整体顺序不对", c.name));
        }
        if c.name.starts_with("mbench") {
            let strict = if is_rail {
                p.y.windows(2).all(|w| w[1] > w[0])
            } else {
                p.y.windows(2).all(|w| w[1] < w[0])
            };
            if !strict {
                errs.push(format!("{}: y 不严格单调", c.name));
            }
        }
    }
    // 合成算例之间的关系
    let get = |name: &str| read(by_name[name]).expect(name);
    let base = get("rail_coarse");
    if get("rail_dup").y != base.y {
        errs.push("rail_dup: 去重后应与 rail_coarse 相同".into());
    }
    let s2 = get("rail_scale2");
    let sh = get("rail_shift");
    for i in 0..base.y.len() {
        let sc = base.y[i].abs().max(base.z[i].abs()).max(1.0);
        if exceeds(ulps(s2.y[i], 2.0 * base.y[i], sc), 4.0)
            || exceeds(ulps(s2.z[i], 2.0 * base.z[i], sc), 4.0)
        {
            errs.push(format!("rail_scale2: 节点 {i} 不是两倍"));
            break;
        }
        if exceeds(ulps(sh.y[i], base.y[i] + 1.5, sc), 4.0)
            || exceeds(ulps(sh.z[i], base.z[i] - 0.25, sc), 4.0)
        {
            errs.push(format!("rail_shift: 节点 {i} 未平移"));
            break;
        }
    }
    let by = get("rail_bound_y");
    if by.y.iter().any(|&y| !(-35.0..=25.0).contains(&y)) {
        errs.push("rail_bound_y: 有节点超出 [-35, 25]".into());
    }
    let bz = get("rail_bound_z");
    if bz.z.iter().any(|&z| !(0.0..=30.0).contains(&z)) {
        errs.push("rail_bound_z: 有节点超出 [0, 30]".into());
    }
    // 设计的 45° 角（节点 86）是折点；70°、20° 的相邻转角（节点 86、87）不是折点。
    // 插入段与粗化钢轨的衔接处另有尖角，也被判为折点（见 cases.csv 的说明）。
    if !get("rail_kink").sections.contains(&86) {
        errs.push("rail_kink: 节点 86 应为分段点".into());
    }
    let big = get("rail_bigangle").sections;
    if big.contains(&86) || big.contains(&87) {
        errs.push("rail_bigangle: 节点 86、87 不应为分段点".into());
    }
    if get("rail_comment_end").y != base.y {
        errs.push("rail_comment_end: 整行注释中的 spline.end 不应结束读取".into());
    }
    assert!(
        errs.is_empty(),
        "{} 处不符:\n{}",
        errs.len(),
        errs.join("\n")
    );
}
