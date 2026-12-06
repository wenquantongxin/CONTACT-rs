//! 性能计时（默认忽略）：圆形 Hertz 接触在 n×n 网格上的各段耗时，与 Fortran 库的计时对照。
//!
//! 运行：`CONTACT_PERF_SIZES=24,48,96 cargo test --release --test perf_timing -- --ignored --nocapture`
//! 环境变量 `CONTACT_CONVOLUTION=Direct|Fft`（缺省 Fft）选择卷积方式；`CONTACT_INITIAL=none|eldiv0`
//! （缺省 eldiv0，与库 I=0 的路径一致）选择法向初值。法向一栏含 eldiv0 的耗时。
//! 问题与 `tools/fortran_ref` 中的 Fortran 计时相同：a1 = b1 = 1/920，Fn = 1e4，G = 82000，ν = 0.28，
//! μ = 0.3，网格边长 2.2a；平移 (cksi, ceta, cphi) = (0.0028, 0.0005, 0.0002)，
//! 稳态滚动 (0.001, 0.0005, 0.0002)，χ = 0；eps = 1e-8。

use contact_rs::influence::{elastic_piecewise_constant, Convolution, ElasticParams, GridSpec};
use contact_rs::normal::{
    estimate_initial_contact, solve_normal, ContactEstimate, InitialState, NormalControl,
    NormalProblem, Preconditioner, SolverParams, UniformGrid,
};
use contact_rs::tangential::{
    solve_shift, solve_steady_rolling, Creepage, RigidShift, ShiftProblem, SteadyRollingProblem,
    SteadyRollingSolverParams, TangentialSolverParams,
};
use std::time::Instant;

fn sizes() -> Vec<usize> {
    std::env::var("CONTACT_PERF_SIZES")
        .unwrap_or_else(|_| "24,48,96".to_string())
        .split(',')
        .map(|s| {
            s.trim()
                .parse()
                .expect("CONTACT_PERF_SIZES 应为逗号分隔的整数")
        })
        .collect()
}

fn convolution() -> Convolution {
    match std::env::var("CONTACT_CONVOLUTION").as_deref() {
        Ok("Direct") => Convolution::Direct,
        Ok("Fft") | Err(_) => Convolution::Fft,
        Ok(other) => panic!("CONTACT_CONVOLUTION 应为 Direct 或 Fft，而不是 {other}"),
    }
}

fn eldiv0() -> bool {
    match std::env::var("CONTACT_INITIAL").as_deref() {
        Ok("none") => false,
        Ok("eldiv0") | Err(_) => true,
        Ok(other) => panic!("CONTACT_INITIAL 应为 none 或 eldiv0，而不是 {other}"),
    }
}

#[test]
#[ignore = "计时用，手动以 --release --ignored 运行"]
fn perf_circle() {
    let conv = convolution();
    println!(
        "卷积 {conv:?}，法向初值 {}",
        if eldiv0() { "eldiv0" } else { "无" }
    );
    let (a1, fn_, g, nu, mu, eps): (f64, f64, f64, f64, f64, f64) =
        (1.0 / 920.0, 1e4, 82000.0, 0.28, 0.3, 1e-8);
    let a = (3.0 * fn_ / (8.0 * a1 * g / (1.0 - nu))).cbrt();
    println!("n     影响系数     法向(it)          平移(it)          稳态滚动(it)");
    for n in sizes() {
        let half = 1.1 * a;
        let dx = 2.0 * half / n as f64;
        let x0 = -half + dx / 2.0;
        let mut h = Vec::with_capacity(n * n);
        for j in 0..n {
            let y = x0 + j as f64 * dx;
            for i in 0..n {
                let x = x0 + i as f64 * dx;
                h.push(a1 * x * x + a1 * y * y);
            }
        }
        let grid = UniformGrid {
            mx: n,
            my: n,
            dx,
            dy: dx,
        };
        let t = Instant::now();
        let cf = elastic_piecewise_constant(
            ElasticParams { ak: 0.0, nu },
            GridSpec {
                mx: n,
                my: n,
                dx,
                dy: dx,
                xshift: 0.0,
                yshift: 0.0,
            },
        )
        .expect("影响系数");
        let t_cf = t.elapsed().as_secs_f64();
        let t = Instant::now();
        let zeros = vec![0.0; n * n];
        let mask = if eldiv0() {
            Some(
                estimate_initial_contact(&ContactEstimate {
                    grid,
                    h: &h,
                    control: NormalControl::Force(fn_),
                    shear_modulus: g,
                    nu,
                    radius: 1.0,
                })
                .expect("eldiv0"),
            )
        } else {
            None
        };
        let normal = solve_normal(&NormalProblem {
            grid,
            h: &h,
            influence: &cf,
            shear_modulus: g,
            control: NormalControl::Force(fn_),
            solver: SolverParams {
                maxcg: 999,
                eps,
                preconditioner: Preconditioner::Fft,
                convolution: conv,
            },
            initial: mask.as_deref().map(|m| InitialState {
                in_contact: m,
                pressure: &zeros,
            }),
        })
        .expect("法向求解");
        let t_n = t.elapsed().as_secs_f64();
        let t = Instant::now();
        let shift = solve_shift(&ShiftProblem {
            grid,
            x0,
            y0: x0,
            influence: &cf,
            shear_modulus: g,
            normal_pressure: &normal.pressure,
            in_contact: &normal.in_contact,
            friction: mu,
            shift: RigidShift {
                cksi: 0.0028,
                ceta: 0.0005,
                cphi: 0.0002,
            },
            solver: TangentialSolverParams {
                maxcg: 999,
                maxin: 100,
                eps,
                preconditioner: Preconditioner::Fft,
                convolution: conv,
            },
        })
        .expect("平移求解");
        let t_s = t.elapsed().as_secs_f64();
        let t = Instant::now();
        let roll = solve_steady_rolling(&SteadyRollingProblem {
            grid,
            x0,
            y0: x0,
            influence: &cf,
            shear_modulus: g,
            normal_pressure: &normal.pressure,
            in_contact: &normal.in_contact,
            friction: mu,
            creepage: Creepage {
                cksi: 0.001,
                ceta: 0.0005,
                cphi: 0.0002,
            },
            chi: 0.0,
            solver: SteadyRollingSolverParams {
                maxgs: 999,
                maxin: 100,
                eps,
            },
        })
        .expect("稳态滚动求解");
        let t_r = t.elapsed().as_secs_f64();
        println!(
            "{n:<5} {t_cf:>9.4} s  {t_n:>9.4} s ({:>3})  {t_s:>9.4} s ({:>3})  {t_r:>9.4} s ({:>3})  平移端到端 {:.4} s",
            normal.iterations,
            shift.inner_iterations,
            roll.inner_iterations,
            t_cf + t_n + t_s
        );
    }
}
