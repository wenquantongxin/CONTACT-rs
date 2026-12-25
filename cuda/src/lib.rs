//! CONTACT-rs 的 CUDA 批设备：NormCG 和稳态滚动的 GDsteady 在 GPU 上成批求解。
//!
//! `CudaDevice` 实现主库的 `BatchDevice`，交给 `solve_wheels_in_batches` 一类的成批入口使用。
//! 核的源码在 `kernels/`，由 `build.rs` 用 nvcc 编译；本文件只做请求与 C 任务之间的转换。
//!
//! 设备只接影响系数是零平移、无材料耦合的分片常数弹性核的问题，成批入口给出的都是这一种。
//! 此外不接、由主机求解的：法向不是给定压入量、不用 FFT 的预条件和卷积、不多于 400 格或一维
//! 超过 768 格的；切向不是正向滚动、接触区贴着网格的 x 两端、活动窗口高于 256 行或一维超过
//! 320 格、接触集与正压力的单元不一致的。接下的切向问题在迭代中停滞、
//! 线搜索失败或出现非有限值时也交回主机求解，同主机上的 GDsteady 在这些情形下改用 SteadyGS 一样。
//!
//! 一个斑的 FFT 尺寸只由它自己的网格（切向是活动窗口）决定，同批里尺寸相同的斑才合成一组，
//! 所以同一个问题的解与同批的其他问题无关。
#![cfg(feature = "kernels")]

use contact_rs::influence::{Convolution, InfluenceMatrix};
use contact_rs::module3::{
    BatchDevice, NormalRequest, TangentialOutcome, TangentialRequest, UniformGrid,
};
use contact_rs::normal::{NormalControl, NormalError, NormalSolution, Preconditioner};
use contact_rs::tangential::{ElementState, TangentialError};
use std::ffi::{c_char, c_int, c_void, CStr};
use std::ptr::NonNull;

// 两个任务结构与 kernels/dispatch.cu 里的同名结构逐字段对应。
#[repr(C)]
struct NormalJob {
    mx: c_int,
    my: c_int,
    maxcg: c_int,
    dx: f64,
    dy: f64,
    g: f64,
    nu: f64,
    pen: f64,
    eps: f64,
    h: *const f64,
    mask: *const u8,
    a: *const f64,
    pn: *mut f64,
    active: *mut u8,
    status: c_int,
    code: c_int,
    steps: c_int,
    count: c_int,
    err: f64,
    rms: f64,
    first: f64,
}

#[repr(C)]
struct TangentialJob {
    mx: c_int,
    my: c_int,
    maxgs: c_int,
    maxin: c_int,
    dx: f64,
    dy: f64,
    x0: f64,
    y0: f64,
    g: f64,
    nu: f64,
    mu: f64,
    cksi: f64,
    ceta: f64,
    cphi: f64,
    chi: f64,
    eps: f64,
    pn: *const f64,
    cs: *const f64,
    px: *mut f64,
    py: *mut f64,
    sx: *mut f64,
    sy: *mut f64,
    state: *mut u8,
    status: c_int,
    code: c_int,
    steps: c_int,
    calls: c_int,
    dif: f64,
}

extern "C" {
    fn contact_rs_cuda_create(error: *mut c_char, capacity: usize) -> *mut c_void;
    fn contact_rs_cuda_destroy(device: *mut c_void);
    fn contact_rs_cuda_solve_normal(
        device: *mut c_void,
        count: c_int,
        jobs: *mut NormalJob,
        error: *mut c_char,
        capacity: usize,
    ) -> c_int;
    fn contact_rs_cuda_solve_tangential(
        device: *mut c_void,
        count: c_int,
        jobs: *mut TangentialJob,
        error: *mut c_char,
        capacity: usize,
    ) -> c_int;
}

// 任务的 status；其余的值是迭代失败。
const DECLINED: c_int = 0;
const SOLVED: c_int = 1;
const AT_LIMIT: c_int = 2;

/// 当前 CUDA 设备上的批设备。它持有两个核的工作区，跨调用复用内存、FFT 计划和核的频谱；每次
/// 求解都从冷启动开始。一次只供一条线程使用。
pub struct CudaDevice {
    raw: NonNull<c_void>,
}

impl CudaDevice {
    /// 没有可用的 CUDA 设备时给出原因。
    pub fn new() -> Result<Self, String> {
        let mut error = [0; 256];
        // SAFETY: error 可写 error.len() 个字节。
        let raw = unsafe { contact_rs_cuda_create(error.as_mut_ptr(), error.len()) };
        NonNull::new(raw)
            .map(|raw| Self { raw })
            .ok_or_else(|| message(&error))
    }

    /// 调用一个 C 入口。它报告运行出错时给出原因，此时交去的任务全部作废。
    fn call(
        &mut self,
        entry: impl FnOnce(*mut c_void, *mut c_char, usize) -> c_int,
    ) -> Option<String> {
        let mut error = [0; 256];
        (entry(self.raw.as_ptr(), error.as_mut_ptr(), error.len()) != 0).then(|| message(&error))
    }
}

impl Drop for CudaDevice {
    fn drop(&mut self) {
        // SAFETY: raw 来自 contact_rs_cuda_create，只在这里释放一次。
        unsafe { contact_rs_cuda_destroy(self.raw.as_ptr()) }
    }
}

fn message(error: &[c_char]) -> String {
    // SAFETY: C 一侧写入的原因以零结尾，没有写入时首字节为零。
    unsafe { CStr::from_ptr(error.as_ptr()) }
        .to_string_lossy()
        .into_owned()
}

/// 网格的两维，在核的前提成立时给出：各场的长度都等于单元数；影响系数与问题同一网格和间距，
/// 并且是泊松比为 `poisson` 的零平移、无材料耦合的分片常数弹性核。核的频谱按网格、间距和材料
/// 复用，靠的是最后一条。
fn extent(
    grid: UniformGrid,
    influence: &InfluenceMatrix,
    poisson: f64,
    fields: [usize; 2],
) -> Option<[c_int; 2]> {
    let n = grid.mx.checked_mul(grid.my)?;
    let same_grid = influence.mx() == grid.mx
        && influence.my() == grid.my
        && influence.dx() == grid.dx
        && influence.dy() == grid.dy;
    (same_grid && influence.plain_elastic_poisson() == Some(poisson) && fields == [n; 2]).then_some(
        [
            c_int::try_from(grid.mx).ok()?,
            c_int::try_from(grid.my).ok()?,
        ],
    )
}

fn limit(count: usize) -> c_int {
    c_int::try_from(count).unwrap_or(c_int::MAX)
}

impl BatchDevice for CudaDevice {
    fn normal(
        &mut self,
        requests: &[NormalRequest],
    ) -> Vec<Option<Result<NormalSolution, NormalError>>> {
        // 设备接下的请求各有一个任务和一组输出，三者同序。
        let mut taken = Vec::new();
        let mut fields = Vec::new();
        let mut jobs = Vec::new();
        for (i, r) in requests.iter().enumerate() {
            let NormalControl::Penetration(pen) = r.control else {
                continue;
            };
            let lengths = [r.h.len(), r.in_contact.len()];
            let Some([mx, my]) = extent(r.grid, &r.influence, r.poisson, lengths) else {
                continue;
            };
            if r.solver.preconditioner != Preconditioner::Fft
                || r.solver.convolution != Convolution::Fft
            {
                continue;
            }
            let n = r.h.len();
            let mut pressure = vec![0.; n];
            let mut active = vec![0u8; n];
            jobs.push(NormalJob {
                mx,
                my,
                maxcg: limit(r.solver.maxcg),
                dx: r.grid.dx,
                dy: r.grid.dy,
                g: r.shear_modulus,
                nu: r.poisson,
                pen,
                eps: r.solver.eps,
                h: r.h.as_ptr(),
                mask: r.in_contact.as_ptr().cast(),
                // 九个平面里的最后一个，每个平面 4n 个系数。
                a: r.influence.as_fortran_slice()[32 * n..].as_ptr(),
                pn: pressure.as_mut_ptr(),
                active: active.as_mut_ptr(),
                status: DECLINED,
                code: 0,
                steps: 0,
                count: 0,
                err: 0.,
                rms: 0.,
                first: 0.,
            });
            fields.push((pressure, active));
            taken.push((i, pen));
        }
        let failure = (!jobs.is_empty())
            .then(|| {
                // SAFETY: 各任务的指针指向请求里的场和上面分配的输出，长度都是该任务的单元数，
                // 在本次调用内不动。
                self.call(|device, error, capacity| unsafe {
                    contact_rs_cuda_solve_normal(
                        device,
                        limit(jobs.len()),
                        jobs.as_mut_ptr(),
                        error,
                        capacity,
                    )
                })
            })
            .flatten();

        let mut results: Vec<_> = requests.iter().map(|_| None).collect();
        for ((job, (pressure, active)), (i, pen)) in jobs.iter().zip(fields).zip(taken) {
            let grid = requests[i].grid;
            results[i] = match (&failure, job.status) {
                (Some(reason), _) => Some(Err(NormalError::Device(reason.clone()))),
                (None, DECLINED) => None,
                (None, SOLVED | AT_LIMIT) => {
                    Some(normal_solution(grid, pen, job, pressure, active))
                }
                (None, _) => Some(Err(NormalError::Device(format!(
                    "NormCG 第 {} 次迭代出现非有限值",
                    job.steps
                )))),
            };
        }
        results
    }

    fn tangential(
        &mut self,
        requests: &[TangentialRequest],
    ) -> Vec<Option<Result<TangentialOutcome, TangentialError>>> {
        let mut taken = Vec::new();
        let mut fields = Vec::new();
        let mut jobs = Vec::new();
        for (i, r) in requests.iter().enumerate() {
            let grid = r.grid;
            let lengths = [r.normal_pressure.len(), r.in_contact.len()];
            let Some([mx, my]) = extent(grid, &r.influence, r.poisson, lengths) else {
                continue;
            };
            // 核把压力为正的单元当作接触集。两者不一致的问题留给主机。
            if r.in_contact
                .iter()
                .zip(&r.normal_pressure)
                .any(|(&inside, &pn)| inside != (pn > 0.))
            {
                continue;
            }
            let n = r.in_contact.len();
            let mut traction = [vec![0.; n], vec![0.; n]];
            let mut slip = [vec![0.; n], vec![0.; n]];
            let mut state = vec![0u8; n];
            jobs.push(TangentialJob {
                mx,
                my,
                maxgs: limit(r.solver.maxgs),
                maxin: limit(r.solver.maxin),
                dx: r.grid.dx,
                dy: r.grid.dy,
                x0: r.x0,
                y0: r.y0,
                g: r.shear_modulus,
                nu: r.poisson,
                mu: r.friction,
                cksi: r.creepage.cksi,
                ceta: r.creepage.ceta,
                cphi: r.creepage.cphi,
                chi: r.chi,
                eps: r.solver.eps,
                pn: r.normal_pressure.as_ptr(),
                cs: r.influence.as_fortran_slice().as_ptr(),
                px: traction[0].as_mut_ptr(),
                py: traction[1].as_mut_ptr(),
                sx: slip[0].as_mut_ptr(),
                sy: slip[1].as_mut_ptr(),
                state: state.as_mut_ptr(),
                status: DECLINED,
                code: 0,
                steps: 0,
                calls: 0,
                dif: 0.,
            });
            fields.push((traction, slip, state));
            taken.push(i);
        }
        let failure = (!jobs.is_empty())
            .then(|| {
                // SAFETY: 同法向。
                self.call(|device, error, capacity| unsafe {
                    contact_rs_cuda_solve_tangential(
                        device,
                        limit(jobs.len()),
                        jobs.as_mut_ptr(),
                        error,
                        capacity,
                    )
                })
            })
            .flatten();

        let mut results: Vec<_> = requests.iter().map(|_| None).collect();
        for ((job, (traction, slip, state)), i) in jobs.iter().zip(fields).zip(taken) {
            results[i] = match (&failure, job.status) {
                (Some(reason), _) => Some(Err(TangentialError::Device(reason.clone()))),
                (None, SOLVED | AT_LIMIT) => {
                    let state: Vec<_> = state
                        .iter()
                        .map(|&s| match s {
                            0 => ElementState::Exterior,
                            1 => ElementState::Adhesion,
                            _ => ElementState::Slip,
                        })
                        .collect();
                    let (mut solution, work) = requests[i].outcome(
                        &traction[0],
                        &traction[1],
                        &state,
                        [&slip[0], &slip[1]],
                    );
                    solution.inner_iterations = job.steps as usize;
                    solution.tang_iterations = job.calls as usize;
                    solution.err = job.dif;
                    solution.converged = job.status == SOLVED;
                    Some(Ok((solution, work)))
                }
                // 不接的，以及迭代走不下去的：停滞、线搜索失败或出现非有限值。后者同主机上的
                // GDsteady（`src/tangential/gd/mod.rs`），改由主机求解。
                (None, _) => None,
            };
        }
        results
    }
}

/// 收敛或到迭代上限时的法向解。到上限时照主机的判据（`src/normal/solve.rs`）区分发散。
fn normal_solution(
    grid: UniformGrid,
    pen: f64,
    job: &NormalJob,
    pressure: Vec<f64>,
    active: Vec<u8>,
) -> Result<NormalSolution, NormalError> {
    let iterations = job.steps as usize;
    let converged = job.status == SOLVED;
    if !converged {
        let conv = if job.err * job.first > 0. && iterations > 1 {
            ((job.err / job.first).ln() / (iterations - 1) as f64).exp()
        } else {
            1.
        };
        if job.err > job.rms && conv > 1. {
            return Err(NormalError::Diverged {
                iterations,
                rms_upd: job.err,
                rms_xk: job.rms,
            });
        }
    }
    Ok(NormalSolution {
        fn_total: grid.dx * grid.dy * pressure.iter().sum::<f64>(),
        in_contact: active.iter().map(|&inside| inside != 0).collect(),
        pressure,
        pen,
        iterations,
        err: job.err,
        converged,
    })
}

#[cfg(test)]
mod tests {
    use super::*;
    use contact_rs::influence::{elastic_piecewise_constant, ElasticParams, GridSpec};
    use contact_rs::tangential::{Creepage, SteadyRollingSolverParams};
    use std::sync::Arc;

    fn strip(pn: Vec<f64>, dy: f64, creepage: Creepage, eps: f64) -> TangentialRequest {
        let grid = UniformGrid {
            mx: pn.len(),
            my: 1,
            dx: 0.1,
            dy,
        };
        let influence = elastic_piecewise_constant(
            ElasticParams { ak: 0., nu: 0.28 },
            GridSpec {
                mx: grid.mx,
                my: grid.my,
                dx: grid.dx,
                dy: grid.dy,
                xshift: 0.,
                yshift: 0.,
            },
        )
        .unwrap();
        TangentialRequest {
            grid,
            x0: -0.5 * (grid.mx - 1) as f64 * grid.dx,
            y0: 0.,
            influence: Arc::new(influence),
            shear_modulus: 82_000.,
            poisson: 0.28,
            in_contact: pn.iter().map(|&v| v > 0.).collect(),
            normal_pressure: pn,
            friction: 0.3,
            creepage,
            chi: 0.,
            solver: SteadyRollingSolverParams {
                maxgs: 999,
                maxin: 100,
                eps,
            },
        }
    }

    #[test]
    fn rounded_spin_returns_to_host_when_the_corrections_accumulate() {
        let mut pn = vec![900.; 130];
        pn[0] = 0.;
        pn[129] = 0.;
        let request = strip(
            pn,
            0.01,
            Creepage {
                cksi: -1.029e-5,
                ceta: 0.,
                cphi: 4.82e-6,
            },
            1e-3,
        );
        // 同一网格的零蠕滑问题可由设备解出，排除因尺寸或输入检查被拒。
        let mut control = request.clone();
        control.creepage = Creepage {
            cksi: 0.,
            ceta: 0.,
            cphi: 0.,
        };
        let out = CudaDevice::new().unwrap().tangential(&[control, request]);
        assert!(out[0].as_ref().unwrap().as_ref().unwrap().0.converged);
        assert!(out[1].is_none());
    }

    #[test]
    fn sliding_direction_and_zero_step_are_checked_in_the_same_batch() {
        let pn = (0..242)
            .map(|i| {
                if i == 0 {
                    0.
                } else {
                    800. * (241 - i) as f64 / 240.
                }
            })
            .collect();
        let square = strip(
            pn,
            0.1,
            Creepage {
                cksi: -6.29e-5,
                ceta: 1.258e-9,
                cphi: 0.,
            },
            1e-5,
        );
        let mut pn = vec![900.; 320];
        pn[0] = 0.;
        pn[319] = 0.;
        let zero = strip(
            pn,
            0.01,
            Creepage {
                cksi: 0.,
                ceta: 0.,
                cphi: 0.,
            },
            1e-3,
        );
        let mut tiny = zero.clone();
        tiny.creepage.ceta = -1.44e-14;
        let out = CudaDevice::new().unwrap().tangential(&[square, zero, tiny]);
        assert!(out[0].is_none());
        let control = &out[1].as_ref().unwrap().as_ref().unwrap().0;
        assert!(control.converged && control.inner_iterations == 0);
        // 设备可以把数值退化的问题交回主机，但不能把非零响应当作零步收敛。
        if let Some(result) = &out[2] {
            let sol = &result.as_ref().unwrap().0;
            assert!(sol.converged && sol.inner_iterations > 0);
            assert!((sol.fy - 1.48196762e-7).abs() < 1e-10);
        }
    }
}
