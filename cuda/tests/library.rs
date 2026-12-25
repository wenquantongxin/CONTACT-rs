//! 验收：设备上的 GDsteady 直接对照 Fortran 库的 GDsteady。
//!
//! 要有 GPU，编译方法同 `tests/device.rs`。参照数据与随机问题见主库的 `tests/gdsteady/mod.rs`，
//! 判据见 `docs/migration/specs/gdsteady.md` 第 6 节。
#![cfg(feature = "kernels")]

#[path = "../../tests/gdsteady/mod.rs"]
mod gdsteady;
#[path = "../../tests/support/random.rs"]
mod random;
#[path = "../../tests/support/reference.rs"]
mod reference;
#[path = "../../tests/support/rolling.rs"]
mod rolling;
#[path = "../../tests/support/mod.rs"]
mod support;

use contact_rs::module3::{BatchDevice, TangentialRequest};
use contact_rs_cuda::CudaDevice;
use gdsteady::{assert_still, creeping, error, random_request, runs, shapes, sliding, Kind, HARD};
use random::Random;
use reference::Run;
use support::worst;

/// T-D7：给定库的法向解，设备与库的单元状态相同，步数与面力之差同主机的验收。库报告停滞的
/// 问题，设备交回主机。
#[test]
fn iterations_match_the_library() {
    let runs = runs();
    let runs: Vec<_> = runs.iter().filter(|r| "ACW".contains(r.group())).collect();
    let requests: Vec<_> = runs.iter().map(|r| r.request()).collect();
    let solutions = CudaDevice::new().unwrap().tangential(&requests);
    assert_eq!(solutions.len(), runs.len());
    let (mut solved, mut most) = (0, 0f64);
    for (run, solution) in runs.iter().zip(solutions) {
        let tag = &run.tag;
        if run.result["ending"] != "ok" {
            assert!(solution.is_none(), "{tag}：停滞的问题交回主机");
            continue;
        }
        let (sol, _) = solution.expect(tag).expect(tag);
        let dq = run.compare(&sol, run.tolerance());
        run.assert_steps(sol.inner_iterations);
        assert_eq!(sol.converged, run.case["case"] != "C3_limit", "{tag}");
        println!(
            "T-D7 {tag}：{} 步，库 {} 步，|Δq| {dq:.1e}",
            sol.inner_iterations, run.result["steps"]
        );
        solved += 1;
        most = worst(most, dq / run.tolerance());
    }
    assert_eq!(solved, 41, "运行数");
    println!("T-D7：{solved} 次运行，面力差最多为容差的 {most:.2}");
}

/// T-D8：设备或者交回主机，或者给出正确的解。其中有库的 GDsteady 不加提示就出错的问题。
#[test]
fn accepted_solutions_are_correct() {
    let known = runs();
    let silent = known.iter().filter(|r| r.group() == 'S').map(Run::request);
    let kinds = [Kind::General, Kind::Symmetric, Kind::Strip];
    let random = HARD
        .into_iter()
        .chain((0..1200).map(|i| (kinds[i % 3], i as u64)))
        .map(|(kind, seed)| random_request(&mut Random::new(seed), kind))
        .filter(|r| r.in_contact.contains(&true));
    let requests: Vec<TangentialRequest> = silent.chain(random).collect();
    let solutions = CudaDevice::new().unwrap().tangential(&requests);
    assert_eq!(solutions.len(), requests.len());
    let (mut solved, mut most) = (0, 0f64);
    for (i, (request, solution)) in requests.iter().zip(solutions).enumerate() {
        let Some(solution) = solution else { continue };
        let (sol, _) = solution.unwrap();
        assert!(sol.converged, "第 {i} 个问题未收敛");
        let e = error(request, &sol) / request.solver.eps;
        assert!(e <= 300., "第 {i} 个问题：误差 {e:.1e} eps");
        solved += 1;
        most = worst(most, e);
    }
    println!(
        "T-D8：{} 个问题，设备解出 {solved} 个，其余交回主机，误差不超过 {most:.0} eps",
        requests.len()
    );
    assert!(10 * solved >= 8 * requests.len(), "设备只解出 {solved} 个");
}

/// T-D10：残余滑移沿行累积到门槛以上时交回主机，其余由设备求解。
#[test]
fn slip_accumulated_along_the_rows_is_checked() {
    let shapes = shapes();
    let requests: Vec<_> = shapes.iter().map(|(_, _, r)| r.clone()).collect();
    let solutions = CudaDevice::new().unwrap().tangential(&requests);
    assert_eq!(solutions.len(), requests.len());
    for ((name, stalls, request), solution) in shapes.iter().zip(solutions) {
        assert_eq!(solution.is_none(), *stalls, "{name}");
        let Some(solution) = solution else { continue };
        let (sol, _) = solution.unwrap_or_else(|e| panic!("{name}：{e:?}"));
        let e = error(request, &sol) / request.solver.eps;
        assert!(sol.converged && e <= 300., "{name}：误差 {e:.1e} eps");
    }
}

/// T-D14：整行刚好都在滑移而方向没有收敛的问题，以及蠕滑率极小、初始残差已低于 1e-12 的问题，
/// 都交回主机。蠕滑率为零时设备直接给出零面力。
#[test]
fn unfinished_solutions_are_returned() {
    let mut requests: Vec<_> = sliding().into_iter().map(|(_, r)| r).collect();
    requests.push(creeping());
    let mut still = creeping();
    still.creepage.ceta = 0.;
    requests.push(still);
    assert_eq!(requests.len(), 4);
    // 唯一由设备直接完成的请求先放在末尾，再换到中间，逐槽核对响应。
    let mut device = CudaDevice::new().unwrap();
    for slot in [3, 1] {
        requests.swap(3, slot);
        let solutions = device.tangential(&requests);
        assert_eq!(solutions.len(), requests.len(), "设备响应数");
        for (i, response) in solutions.into_iter().enumerate() {
            if i == slot {
                let (sol, work) = response.expect("零蠕滑").unwrap();
                assert_still(&requests[i], &sol);
                assert_eq!(work, 0.);
            } else {
                assert!(response.is_none(), "第 {i} 项应交回主机");
            }
        }
    }
}
