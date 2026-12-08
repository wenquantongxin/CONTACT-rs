//! 验收：材料常数的组合（combin_mater，LEDGER L-051）。
//!
//! - T-C1：`module3::combined_material` 与编译后的库逐位相同。参照数据 `tests/data/material/combin_mater.csv`
//!   由 `tools/fortran_ref/gen_combin_mater_golden.py` 生成：1503 组 (G, ν) 经 cntc_setMaterialParameters
//!   组合后，用 cntc_getParameters itask 2 读回。
//! - T-C2：module 1 先组合再求解。库把 ν* = 0.282（G = 82000）组合成 ν′ = 0.28200000000000003，ν′ 再组合
//!   不变；以 ν* 和 ν′ 求解同一状态，N = 0 与 N = 1 的全部输出逐位相同。
//! - T-C3：module 3 同理，Hertz 模式与显式网格各一例。
//!
//! 判据见 `docs/migration/specs/paper_case2_contact.md` 附录第 4 条。

use contact_rs::module3::{
    combined_material, solve_patch, Creepage, HertzGeometry, NormalControl, PatchProblem,
    PotentialContact,
};
use contact_rs::normal::UniformGrid;
use contact_rs::profile::{read_simpack_file, Profile, ProfileOptions};
use contact_rs::wheelrail::{
    solve_at_position, solve_vertical_force, Module1Params, SearchParams, Side, TrackParams,
    WheelRailProblem, WheelsetParams, WheelsetState,
};
use std::path::PathBuf;

/// 两体相同的剪切模量（N/mm²），同 module 1 的参照数据。
const GG: f64 = 82_000.0;
/// 经组合改变的泊松比。
const NU_STAR: f64 = 0.282;
/// 库对 NU_STAR 的组合结果，也是组合的不动点。
const NU_COMB: f64 = 0.282_000_000_000_000_03;

fn repo(parts: &[&str]) -> PathBuf {
    let mut p = PathBuf::from(env!("CARGO_MANIFEST_DIR"));
    for s in parts {
        p.push(s);
    }
    p
}

/// 读入 (g, ν, ga, ν_comb) 四列。
fn library_samples() -> Vec<[f64; 4]> {
    let path = repo(&["tests", "data", "material", "combin_mater.csv"]);
    let text = std::fs::read_to_string(&path).expect("读取 combin_mater.csv");
    let mut lines = text.lines().filter(|l| !l.starts_with('#'));
    assert_eq!(lines.next(), Some("g,nu,ga,nu_comb"), "表头");
    lines
        .map(|l| {
            let v: Vec<f64> = l.split(',').map(|s| s.parse().expect("数值")).collect();
            [v[0], v[1], v[2], v[3]]
        })
        .collect()
}

/// 两段 Debug 输出须逐字相同。浮点数的 Debug 输出可以无损往返，相同即逐位相同；
/// 不同时报告第一处差异附近的内容。
fn assert_same_bits(label: &str, a: &str, b: &str) {
    if a == b {
        return;
    }
    let at = a
        .bytes()
        .zip(b.bytes())
        .position(|(x, y)| x != y)
        .unwrap_or(a.len().min(b.len()));
    let window = |s: &str| {
        let mut lo = at.saturating_sub(120).min(s.len());
        while !s.is_char_boundary(lo) {
            lo -= 1;
        }
        let mut hi = (at + 120).min(s.len());
        while !s.is_char_boundary(hi) {
            hi += 1;
        }
        s[lo..hi].to_string()
    };
    panic!(
        "{label}：输出在第 {at} 个字节处不同\n  ν*：…{}…\n  ν′：…{}…",
        window(a),
        window(b)
    );
}

#[test]
fn t_c1_combination_matches_library() {
    let samples = library_samples();
    assert_eq!(samples.len(), 1503, "样本数");
    let mut changed = 0;
    for [g, nu, ga, nu_comb] in &samples {
        let (rga, rnu) = combined_material(*g, *nu);
        assert_eq!(
            (rga.to_bits(), rnu.to_bits()),
            (ga.to_bits(), nu_comb.to_bits()),
            "G = {g:?}，ν = {nu:?}：Rust ({rga:?}, {rnu:?})，库 ({ga:?}, {nu_comb:?})"
        );
        changed += usize::from(nu_comb != nu);
    }
    println!(
        "T-C1：{} 组与库逐位相同，其中 {changed} 组的 ν 经组合改变",
        samples.len()
    );
    // 本文件所用的测试值：ν* 组合成 ν′，ν′ 是不动点（库实测）
    let lookup = |nu: f64| {
        samples
            .iter()
            .find(|s| s[0] == GG && s[1] == nu)
            .map(|s| s[3])
            .expect("参照数据含测试值")
    };
    assert_eq!(lookup(NU_STAR).to_bits(), NU_COMB.to_bits());
    assert_eq!(lookup(NU_COMB).to_bits(), NU_COMB.to_bits());
}

fn profiles() -> (Profile, Profile) {
    let dir = repo(&["tests", "data", "wr_profile", "profiles"]);
    let o = ProfileOptions::default();
    (
        read_simpack_file(&dir.join("MBench_UIC60_v3.prr"), &o).expect("钢轨型面"),
        read_simpack_file(&dir.join("MBench_S1002_v3.prw"), &o).expect("车轮型面"),
    )
}

/// Manchester A-2.2 的两个状态（`tests/data/wr_solve/mbench/n1/states.csv`）：
/// 名称、侧别、y、摇头、侧滚、vpitch、N = 1 收敛的 z。R11 含合并子接触斑（IPLAN = 4）。
const STATES: [(&str, Side, f64, f64, f64, f64, f64); 2] = [
    (
        "L01",
        Side::Left,
        0.0,
        0.0,
        0.0,
        -4.3481181,
        0.198092170804673,
    ),
    (
        "R11",
        Side::Right,
        5.0,
        0.011999999999999999,
        -0.0003554,
        -4.3353637,
        0.001519286262634645,
    ),
];

fn problem<'a>(
    rail: &'a Profile,
    wheel: &'a Profile,
    s: &(&str, Side, f64, f64, f64, f64, f64),
    poisson: f64,
) -> WheelRailProblem<'a> {
    let (_, side, y, yaw, roll, vpitch, z) = *s;
    WheelRailProblem {
        side,
        rail,
        wheel,
        track: TrackParams {
            gauge_height: 14.0,
            track_gauge: 1435.0,
            cant: 0.0,
            rail_dy: 0.0,
            rail_dz: 0.0,
            rail_roll: 0.0,
        },
        wheelset: WheelsetParams {
            flange_back_dist: 1360.0,
            flange_back_pos: -70.0,
            nominal_radius: 460.0,
        },
        state: WheelsetState {
            s: 0.0,
            y,
            z,
            roll,
            yaw,
            pitch: 0.0,
            vs: 2000.0,
            vy: 0.0,
            vz: 0.0,
            vroll: 0.0,
            vyaw: 0.0,
            vpitch,
        },
        search: SearchParams {
            dx: 0.2,
            ds: 0.2,
            a_sep: std::f64::consts::FRAC_PI_2,
            d_sep: 8.0,
            d_comb: 4.0,
            d_turn: None,
            g_miss: -1.0,
            npot_max: 20000,
        },
        params: Module1Params {
            shear_modulus: GG,
            poisson,
            fstat: 0.3,
            fkin: 0.3,
            maxgs: 999,
            maxin: 100,
            maxnr: 30,
            maxout: 1,
            eps: 1e-5,
            dqrel: 1.0,
        },
    }
}

#[test]
fn t_c2_module1_combines_first() {
    let (rail, wheel) = profiles();
    for s in &STATES {
        let a = problem(&rail, &wheel, s, NU_STAR);
        let b = problem(&rail, &wheel, s, NU_COMB);
        let pa = solve_at_position(&a).expect("N = 0，ν*");
        let pb = solve_at_position(&b).expect("N = 0，ν′");
        assert_same_bits(
            &format!("{} N = 0", s.0),
            &format!("{pa:?}"),
            &format!("{pb:?}"),
        );
        let va = solve_vertical_force(&a, 10_000.0).expect("N = 1，ν*");
        let vb = solve_vertical_force(&b, 10_000.0).expect("N = 1，ν′");
        assert_same_bits(
            &format!("{} N = 1", s.0),
            &format!("{va:?}"),
            &format!("{vb:?}"),
        );
        println!(
            "T-C2 {}：N = 0 与 N = 1 逐位相同（{} 个接触斑，{} 个迭代点）",
            s.0,
            pa.patches.len(),
            va.iterates.len()
        );
    }
}

fn patch_problem(potential: PotentialContact<'_>, poisson: f64) -> PatchProblem<'_> {
    PatchProblem {
        potential,
        control: NormalControl::Force(80_000.0),
        creepage: Creepage {
            cksi: 4.5e-4,
            ceta: 2.4e-3,
            cphi: 1.1e-4,
        },
        veloc: 2000.0,
        chi: 0.0,
        shear_modulus: GG,
        poisson,
        fstat: 0.3,
        fkin: 0.3,
        maxgs: 999,
        maxin: 100,
        maxout: 1,
        eps: 1e-5,
    }
}

#[test]
fn t_c3_module3_combines_first() {
    // 显式网格：二次型 h，网格中心在原点
    let (mx, my, dx, dy) = (40, 40, 0.5, 0.5);
    let (xc1, yc1) = (-0.5 * dx * (mx as f64 - 1.0), -0.5 * dy * (my as f64 - 1.0));
    let h: Vec<f64> = (0..mx * my)
        .map(|k| {
            let x = xc1 + dx * (k % mx) as f64;
            let y = yc1 + dy * (k / mx) as f64;
            0.0011 * x * x + 0.0045 * y * y
        })
        .collect();
    let cases = [
        (
            "Hertz",
            PotentialContact::Hertz {
                geometry: HertzGeometry::SemiAxes { aa: 6.6, bb: 9.3 },
                mx: 60,
                my: 60,
                scale: 1.15,
            },
        ),
        (
            "显式网格",
            PotentialContact::Grid {
                grid: UniformGrid { mx, my, dx, dy },
                xc1,
                yc1,
                h: &h,
            },
        ),
    ];
    for (label, potential) in cases {
        let ra = solve_patch(&patch_problem(potential, NU_STAR)).expect(label);
        let rb = solve_patch(&patch_problem(potential, NU_COMB)).expect(label);
        assert_same_bits(label, &format!("{ra:?}"), &format!("{rb:?}"));
        println!("T-C3 {label}：逐位相同");
    }
}
