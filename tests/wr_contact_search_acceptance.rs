//! 验收：轮轨接触搜索（module 1）。
//!
//! 数据由 `tools/fortran_ref/gen_wr_geometry_golden.py` 生成，格式与 wr_patch_geometry 的数据相同。三组状态：
//! - mbench：`tests/data/wr_geometry/`（环境变量 `CONTACT_WR_GEOMETRY_DIR` 可指向完整数据）；
//! - sweep、sep：`tests/data/wr_search/{sweep,sep}/`（环境变量 `CONTACT_WR_SEARCH_DIR` 可指向完整数据的上级目录）。
//!
//! 判据与容差依据见 `docs/migration/specs/wr_contact_search.md` 第 4 节。
//! 运行 `cargo test --release --test wr_contact_search_acceptance -- --nocapture` 查看统计结果。

mod support;

use contact_rs::profile::{read_simpack_file, Profile, ProfileOptions};
use contact_rs::wheelrail::{
    contact_search, place, planform_mask, SearchParams, Side, TrackParams, WheelsetParams,
    WheelsetState,
};
use std::collections::HashMap;
use std::path::{Path, PathBuf};
use support::{gap, worst};

/// (状态, 接触斑号) → [(ix, iy, h)]
type HRows = HashMap<(String, usize), Vec<(usize, usize, f64)>>;
/// (数据组, 状态) → 各接触斑的 (mx, my, h)
type PatchH = HashMap<(String, String), Vec<(usize, usize, Vec<f64>)>>;

fn repo(parts: &[&str]) -> PathBuf {
    let mut p = PathBuf::from(env!("CARGO_MANIFEST_DIR"));
    for s in parts {
        p.push(s);
    }
    p
}

fn data_dirs() -> Vec<(&'static str, PathBuf)> {
    let geo = std::env::var("CONTACT_WR_GEOMETRY_DIR")
        .map(PathBuf::from)
        .unwrap_or_else(|_| repo(&["tests", "data", "wr_geometry"]));
    let search = std::env::var("CONTACT_WR_SEARCH_DIR")
        .map(PathBuf::from)
        .unwrap_or_else(|_| repo(&["tests", "data", "wr_search"]));
    vec![
        ("mbench", geo),
        ("sweep", search.join("sweep")),
        ("sep", search.join("sep")),
    ]
}

fn profiles() -> (Profile, Profile) {
    let dir = repo(&["tests", "data", "wr_profile", "profiles"]);
    let o = ProfileOptions::default();
    (
        read_simpack_file(&dir.join("MBench_UIC60_v3.prr"), &o).expect("钢轨型面"),
        read_simpack_file(&dir.join("MBench_S1002_v3.prw"), &o).expect("车轮型面"),
    )
}

struct Table {
    cols: HashMap<String, usize>,
    rows: Vec<Vec<String>>,
}

impl Table {
    fn read(dir: &Path, name: &str) -> Table {
        let path = dir.join(name);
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

struct RefPatch {
    mx: usize,
    my: usize,
    grid: [f64; 4],
    loc: [f64; 4],
    h: Vec<f64>,
    pen: f64,
    creep: [f64; 4],
}

struct RefState {
    key: String,
    side: Side,
    state: WheelsetState,
    params: SearchParams,
    patches: Vec<RefPatch>,
}

fn load(dir: &Path) -> Vec<RefState> {
    let st = Table::read(dir, "states.csv");
    let pt = Table::read(dir, "patches.csv");
    let ht = Table::read(dir, "h.csv");
    let mut h: HRows = HashMap::new();
    for r in &ht.rows {
        h.entry((ht.s(r, "state").to_string(), ht.u(r, "icp")))
            .or_default()
            .push((ht.u(r, "ix"), ht.u(r, "iy"), ht.f(r, "h")));
    }
    let mut patches: HashMap<String, Vec<(usize, RefPatch)>> = HashMap::new();
    for r in &pt.rows {
        let key = pt.s(r, "state").to_string();
        let icp = pt.u(r, "icp");
        let (mx, my) = (pt.u(r, "mx"), pt.u(r, "my"));
        let mut hv = vec![f64::NAN; mx * my];
        for &(ix, iy, v) in &h[&(key.clone(), icp)] {
            hv[ix + mx * iy] = v;
        }
        patches.entry(key).or_default().push((
            icp,
            RefPatch {
                mx,
                my,
                grid: [pt.f(r, "xc1"), pt.f(r, "yc1"), pt.f(r, "dx"), pt.f(r, "dy")],
                loc: [
                    pt.f(r, "loc1"),
                    pt.f(r, "loc2"),
                    pt.f(r, "loc3"),
                    pt.f(r, "loc4"),
                ],
                h: hv,
                pen: pt.f(r, "pen"),
                creep: [
                    pt.f(r, "veloc"),
                    pt.f(r, "cksi"),
                    pt.f(r, "ceta"),
                    pt.f(r, "cphi"),
                ],
            },
        ));
    }
    st.rows
        .iter()
        .map(|r| {
            let key = st.s(r, "state").to_string();
            let mut ps = patches.remove(&key).unwrap_or_default();
            ps.sort_by_key(|(icp, _)| *icp);
            assert_eq!(st.u(r, "npatch"), ps.len(), "{key}: npatch");
            RefState {
                side: if st.s(r, "side") == "L" {
                    Side::Left
                } else {
                    Side::Right
                },
                state: WheelsetState {
                    s: 0.0,
                    y: st.f(r, "y_ws"),
                    z: st.f(r, "z_ws"),
                    roll: st.f(r, "roll_ws"),
                    yaw: st.f(r, "yaw_ws"),
                    pitch: 0.0,
                    vs: st.f(r, "vs"),
                    vy: 0.0,
                    vz: 0.0,
                    vroll: 0.0,
                    vyaw: 0.0,
                    vpitch: st.f(r, "vpitch"),
                },
                params: SearchParams {
                    dx: st.f(r, "dx"),
                    ds: st.f(r, "ds"),
                    a_sep: st.f(r, "a_sep"),
                    d_sep: st.f(r, "d_sep"),
                    d_comb: st.f(r, "d_comb"),
                    d_turn: None,
                    g_miss: -1.0,
                    npot_max: 20000,
                },
                patches: ps.into_iter().map(|(_, p)| p).collect(),
                key,
            }
        })
        .collect()
}

fn track() -> TrackParams {
    TrackParams {
        gauge_height: 14.0,
        track_gauge: 1435.0,
        cant: 0.0,
        rail_dy: 0.0,
        rail_dz: 0.0,
        rail_roll: 0.0,
    }
}

fn wheelset() -> WheelsetParams {
    WheelsetParams {
        flange_back_dist: 1360.0,
        flange_back_pos: -70.0,
        nominal_radius: 460.0,
    }
}

#[test]
fn t_s1_to_s4_contact_search() {
    let (rail, wheel) = profiles();
    let mut errs = Vec::new();
    let (mut w_ref, mut w_h, mut w_pen): (f64, f64, f64) = (0.0, 0.0, 0.0);
    // (数据组, 状态) → 各接触斑的 h，供左右镜像检查
    let mut hs: PatchH = HashMap::new();
    let mut counted = 0;
    for (set, dir) in data_dirs() {
        if !dir.join("states.csv").exists() {
            continue;
        }
        for s in load(&dir) {
            let tag = format!("{set}/{}", s.key);
            let pl = place(s.side, &rail, &wheel, &track(), &wheelset(), &s.state).expect("放置");
            let res = contact_search(&pl, s.side, &rail, &wheel, &wheelset(), &s.state, &s.params)
                .unwrap_or_else(|e| panic!("{tag}: 接触搜索失败 {e:?}"));
            // T-S1：接触斑数
            if res.patches.len() != s.patches.len() {
                errs.push(format!(
                    "{tag}: 接触斑数 {} vs {}",
                    res.patches.len(),
                    s.patches.len()
                ));
                continue;
            }
            let mut mine = Vec::new();
            for (k, (cp, r)) in res.patches.iter().zip(&s.patches).enumerate() {
                let f = &cp.frame;
                if (f.mx, f.my) != (r.mx, r.my) {
                    errs.push(format!(
                        "{tag}#{k}: 网格 {}x{} vs {}x{}",
                        f.mx, f.my, r.mx, r.my
                    ));
                    continue;
                }
                let planform_ref: Vec<bool> = r.h.iter().map(|&v| v < 1e29).collect();
                match &cp.planform {
                    None if planform_ref.iter().any(|&b| !b) => {
                        errs.push(format!("{tag}#{k}: 库有平面形状，Rust 没有"))
                    }
                    Some(_) if planform_ref.iter().all(|&b| b) => {
                        errs.push(format!("{tag}#{k}: Rust 有平面形状，库没有"))
                    }
                    Some(pf) => {
                        let m = planform_mask(f, pf, s.side);
                        assert_eq!(m.len(), planform_ref.len(), "{tag}#{k}：单元数");
                        let diff = m.iter().zip(&planform_ref).filter(|(a, b)| a != b).count();
                        if diff > 0 {
                            errs.push(format!("{tag}#{k}: 平面形状掩码有 {diff} 个单元不同"));
                        }
                    }
                    None => {}
                }
                // T-S2：参考点与网格
                let mine_ref = [f.x, f.y, f.z, f.delta, f.xc1, f.yc1, f.dx, f.dy];
                let theirs = [
                    r.loc[0], r.loc[1], r.loc[2], r.loc[3], r.grid[0], r.grid[1], r.grid[2],
                    r.grid[3],
                ];
                let d = mine_ref
                    .iter()
                    .zip(&theirs)
                    .map(|(a, b)| gap(*a, *b))
                    .fold(0.0, worst);
                w_ref = worst(w_ref, d);
                // 标定（规格附录）：5e-12 mm 或 rad，同 wr_patch_geometry 的 T-H2。轮对旋转矩阵的三角函数与库相差
                // 不到 4.4e-16，经间隙函数、加权中心与接触角放大；换用库的旋转矩阵后差异回到 8.4e-13 以内，
                // sep 组逐位相同。原生实测最大 2.7e-12（S6.50b）
                if d > 5e-12 {
                    errs.push(format!("{tag}#{k}: 参考点/网格 {mine_ref:?} vs {theirs:?}"));
                }
                // T-S3：端到端，从搜索得到的接触斑出发（用保存的 s_rail，平面形状之外置 1e30）
                let g = cp
                    .geometry(&pl, &rail, &wheelset(), &s.state, 1.0)
                    .unwrap_or_else(|e| panic!("{tag}#{k}: {e:?}"));
                assert_eq!(g.h.len(), r.h.len(), "{tag}#{k}：单元数");
                let n_mask =
                    g.h.iter()
                        .zip(&r.h)
                        .filter(|(a, b)| (**a >= 1e29) != (**b >= 1e29))
                        .count();
                if n_mask > 0 {
                    errs.push(format!("{tag}#{k}: {n_mask} 个单元的 1e30 标记与库不同"));
                }
                let dh =
                    g.h.iter()
                        .zip(&r.h)
                        .filter(|(_, &v)| v < 1e29)
                        .map(|(a, b)| gap(*a, *b))
                        .fold(0.0, worst);
                let dpen = gap(g.pen, r.pen);
                w_h = worst(w_h, dh);
                w_pen = worst(w_pen, dpen);
                if dh > 1e-12 || dpen > 1e-12 {
                    errs.push(format!("{tag}#{k}: max|Δh| {dh:e}，|Δpen| {dpen:e}"));
                }
                let dv = gap(g.veloc, r.creep[0]) / r.creep[0].abs();
                let dk = worst(gap(g.cksi, r.creep[1]), gap(g.ceta, r.creep[2]));
                let dp = gap(g.cphi, r.creep[3]);
                // cphi 标定为 2e-15 rad/mm：参考角由 Rust 自己算出，误差约 2e-13 rad，按 vpitch·Δδ/veloc
                // 传到 cphi 约 5e-16（原生实测最大 4.4e-16）；wr_patch_geometry 的 1e-16 以库的参考角为输入，不适用于此
                if dv > 1e-13 || dk > 1e-13 || dp > 2e-15 {
                    errs.push(format!("{tag}#{k}: 蠕滑率差 {dv:e}/{dk:e}/{dp:e}"));
                }
                mine.push((f.mx, f.my, g.h));
            }
            // T-S4：接触斑按 y 从线路外侧到轨道中心排列（右轮 y 递减，左轮按库的输出约定 y 递增）
            let ys: Vec<f64> = res.patches.iter().map(|p| p.frame.y).collect();
            let ordered = match s.side {
                Side::Right => ys.windows(2).all(|w| w[0] >= w[1]),
                Side::Left => ys.windows(2).all(|w| w[0] <= w[1]),
            };
            if !ordered {
                errs.push(format!("{tag}: 接触斑顺序 {ys:?}"));
            }
            hs.insert((set.to_string(), s.key.clone()), mine);
            counted += 1;
        }
    }
    // T-S4：sweep 中 R(y) 与 L(−y) 互为镜像（库的数据上 33 对全部逐位相同）
    let mut pairs = 0;
    for ((set, key), r) in hs
        .iter()
        .filter(|((set, k), _)| set == "sweep" && k.starts_with('R'))
    {
        let y: f64 = key[1..].parse().expect("状态名");
        let lk = format!("L{:.1}", if y == 0.0 { 0.0 } else { -y });
        if let Some(l) = hs.get(&(set.clone(), lk.clone())) {
            pairs += 1;
            let same = l.len() == r.len()
                && l.iter().zip(r).all(|((lmx, lmy, lh), (rmx, rmy, rh))| {
                    lmx == rmx
                        && lmy == rmy
                        && (0..*lmy).all(|iy| {
                            (0..*lmx).all(|ix| lh[ix + lmx * iy] == rh[ix + lmx * (lmy - 1 - iy)])
                        })
                });
            if !same {
                errs.push(format!("{key} 与 {lk} 不互为镜像"));
            }
        }
    }
    println!(
        "检查 {counted} 个状态；参考点/网格最大差 {w_ref:e}；h 最大差 {w_h:e}；pen 最大差 {w_pen:e}；镜像 {pairs} 对"
    );
    assert!(counted > 0);
    assert!(
        errs.is_empty(),
        "{} 处不符:\n{}",
        errs.len(),
        errs.join("\n")
    );
}
