//! 把斑的法向、切向求解交给主机之外的设备，并在一次调用内把一组车轮的问题成批交出。
//!
//! 设备只见冷启动、无子斑耦合的问题：法向从零压力开始，切向从零面力、全黏着开始。
//! 显式指定 ConvexGS 或尾缘接触时，切向问题留在主机上，法向问题照常交出。
//! 它可以把其中的某个问题留给主机，那个问题随后照常在主机上求解。设备求出的法向解不进主机的
//! 法向解缓存：两处的解可能不逐位相同，不能互相顶替。
use super::{workspace::ContactWorkspace, Creepage, NormalControl, UniformGrid};
use crate::influence::InfluenceMatrix;
use crate::normal::{
    solve_normal, InitialState, NormalError, NormalProblem, NormalSolution, SolverParams,
};
use crate::tangential::{
    steady_rolling_algorithm, ElementState, GdStats, GsSweeps, RollingAlgorithm, RollingWorkspace,
    SteadyRollingProblem, SteadyRollingSolverParams, TangentialError, TangentialSolution,
};
use std::borrow::BorrowMut;
use std::sync::mpsc::{channel, Receiver, Sender};
use std::sync::Arc;

/// 一个斑的法向问题，从零压力开始。数据归请求所有。
#[derive(Clone, Debug)]
pub struct NormalRequest {
    pub grid: UniformGrid,
    /// 未变形距离，x 最快。
    pub h: Vec<f64>,
    pub influence: Arc<InfluenceMatrix>,
    /// 组合剪切模量。
    pub shear_modulus: f64,
    /// 组合泊松比。
    pub poisson: f64,
    pub control: NormalControl,
    pub solver: SolverParams,
    /// 初始接触集。
    pub in_contact: Vec<bool>,
}

/// 一个斑的稳态滚动切向问题，从零面力、全黏着开始。数据归请求所有。
#[derive(Clone, Debug)]
pub struct TangentialRequest {
    pub grid: UniformGrid,
    /// 首个单元中心的坐标（mm）。
    pub x0: f64,
    pub y0: f64,
    pub influence: Arc<InfluenceMatrix>,
    /// 组合剪切模量。
    pub shear_modulus: f64,
    /// 组合泊松比。
    pub poisson: f64,
    pub normal_pressure: Vec<f64>,
    pub in_contact: Vec<bool>,
    pub friction: f64,
    pub creepage: Creepage,
    pub chi: f64,
    pub solver: SteadyRollingSolverParams,
}

/// 切向解和滑移功。
pub type TangentialOutcome = (TangentialSolution, f64);

impl TangentialRequest {
    /// 由设备交回的全网格面力、状态和滑动单元的原始滑移组成切向解和滑移功，收尾与主机求解
    /// 相同。迭代数、误差和收敛标志由设备另填。
    pub fn outcome(
        &self,
        px: &[f64],
        py: &[f64],
        state: &[ElementState],
        slip: [&[f64]; 2],
    ) -> TangentialOutcome {
        TangentialSolution::from_fields(self.grid, [self.x0, self.y0], px, py, state, slip)
    }
}

/// 批设备自建立或上次清零以来怎样处置交来的问题。留给主机的问题随后在主机上的求解不在其内。
#[derive(Clone, Copy, Debug, Default, PartialEq, Eq)]
pub struct DeviceWork {
    /// 没有接下的法向问题数。
    pub normal_declined: usize,
    /// 给出解的法向问题数。
    pub normal_solved: usize,
    /// 这些解的迭代总数。
    pub normal_iterations: usize,
    /// 没有接下的切向问题数。
    pub tangential_declined: usize,
    /// 给出解的切向问题数。
    pub tangential_solved: usize,
    /// 这些解的内层迭代总数。
    pub tangential_iterations: usize,
    /// 接下之后解不下去、交回主机的切向问题数。
    pub tangential_returned: usize,
    /// 交回之前已用的内层迭代总数。
    pub tangential_returned_iterations: usize,
}

/// 成批求解的设备。每个请求各得一个结果，次序与请求相同；`None` 表示设备把这个问题留给主机：
/// 它不接，或者接下之后解不下去。这个问题随后照常在主机上求解。
pub trait BatchDevice {
    fn normal(
        &mut self,
        requests: &[NormalRequest],
    ) -> Vec<Option<Result<NormalSolution, NormalError>>>;

    fn tangential(
        &mut self,
        requests: &[TangentialRequest],
    ) -> Vec<Option<Result<TangentialOutcome, TangentialError>>>;

    /// 自建立或上次 [`Self::reset_work`] 以来的处置计数。不计数的设备给出全零。
    fn work(&self) -> DeviceWork {
        DeviceWork::default()
    }

    /// 清零处置计数。
    fn reset_work(&mut self) {}
}

/// 在主机上逐个求解的批设备。切向算法与主机工作区的相同时，它的解与不经设备的求解逐位相同。
#[derive(Default)]
pub struct HostDevice {
    /// 切向算法。
    pub algorithm: RollingAlgorithm,
}

impl BatchDevice for HostDevice {
    fn normal(
        &mut self,
        requests: &[NormalRequest],
    ) -> Vec<Option<Result<NormalSolution, NormalError>>> {
        requests
            .iter()
            .map(|r| {
                Some(solve_normal(&NormalProblem {
                    grid: r.grid,
                    h: &r.h,
                    influence: &r.influence,
                    shear_modulus: r.shear_modulus,
                    control: r.control,
                    solver: r.solver,
                    initial: Some(InitialState {
                        in_contact: &r.in_contact,
                        pressure: &vec![0.; r.h.len()],
                    }),
                }))
            })
            .collect()
    }

    fn tangential(
        &mut self,
        requests: &[TangentialRequest],
    ) -> Vec<Option<Result<TangentialOutcome, TangentialError>>> {
        requests
            .iter()
            .map(|r| {
                Some(steady_rolling_algorithm(
                    &SteadyRollingProblem {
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
                    },
                    None,
                    self.algorithm,
                    &mut GdStats::default(),
                    &mut GsSweeps::default(),
                    &mut RollingWorkspace::default(),
                ))
            })
            .collect()
    }
}

enum Offer {
    Normal(NormalRequest),
    Tangential(TangentialRequest),
}

enum Reply {
    Normal(Option<Result<NormalSolution, NormalError>>),
    Tangential(Option<Result<TangentialOutcome, TangentialError>>),
}

/// 一个车轮的工作区在一次成批调用内通往协调线程的那一端。交出问题后等它的结果；
/// 这一端被丢弃，即告知这个车轮已经结束。
pub(super) struct BatchEnd {
    wheel: usize,
    offers: Sender<(usize, Option<Offer>)>,
    replies: Receiver<Reply>,
}

impl BatchEnd {
    pub fn normal(&self, request: NormalRequest) -> Option<Result<NormalSolution, NormalError>> {
        match self.exchange(Offer::Normal(request)) {
            Reply::Normal(result) => result,
            Reply::Tangential(_) => unreachable!("法向问题得到切向结果"),
        }
    }

    pub fn tangential(
        &self,
        request: TangentialRequest,
    ) -> Option<Result<TangentialOutcome, TangentialError>> {
        match self.exchange(Offer::Tangential(request)) {
            Reply::Tangential(result) => result,
            Reply::Normal(_) => unreachable!("切向问题得到法向结果"),
        }
    }

    fn exchange(&self, offer: Offer) -> Reply {
        self.offers
            .send((self.wheel, Some(offer)))
            .expect("协调线程在本次调用内一直在");
        self.replies.recv().expect("交出的问题都有结果")
    }
}

impl Drop for BatchEnd {
    fn drop(&mut self) {
        // 协调线程已经离开时无人可告知。
        let _ = self.offers.send((self.wheel, None));
    }
}

/// 在车轮自己的线程上持有它的工作区；无论怎样结束，都把通往协调线程的那一端摘下。
struct Attached<'a>(&'a mut ContactWorkspace);

impl Drop for Attached<'_> {
    fn drop(&mut self) {
        self.0.batch = None;
    }
}

/// 每个工作区一条线程执行 `solve`，它们交出的法向、切向问题由调用线程成批交给 `device`。
///
/// 调用线程知道每条线程是在算、在等还是已结束：没有线程在算时，把在等的问题按法向、切向各作
/// 一批交出，再让它们继续。结果按工作区的次序给出。
pub(crate) fn in_batches<T: Send, W: BorrowMut<ContactWorkspace>>(
    device: &mut dyn BatchDevice,
    works: &mut [W],
    solve: impl Fn(usize, &mut ContactWorkspace) -> T + Sync,
) -> Vec<T> {
    let (offers, offered) = channel();
    std::thread::scope(|scope| {
        let mut replies = Vec::with_capacity(works.len());
        let threads: Vec<_> = works
            .iter_mut()
            .enumerate()
            .map(|(wheel, work)| {
                let work = work.borrow_mut();
                let (reply, received) = channel();
                replies.push(reply);
                work.batch = Some(BatchEnd {
                    wheel,
                    offers: offers.clone(),
                    replies: received,
                });
                let solve = &solve;
                scope.spawn(move || {
                    let attached = Attached(work);
                    solve(wheel, &mut *attached.0)
                })
            })
            .collect();
        drop(offers);

        let mut running = threads.len();
        let mut normal = Vec::new();
        let mut tangential = Vec::new();
        let mut waiting = 0;
        while running > 0 {
            match offered.recv().expect("在算的车轮各持一端") {
                (_, None) => running -= 1,
                (wheel, Some(Offer::Normal(request))) => {
                    normal.push((wheel, request));
                    waiting += 1;
                }
                (wheel, Some(Offer::Tangential(request))) => {
                    tangential.push((wheel, request));
                    waiting += 1;
                }
            }
            if waiting < running || waiting == 0 {
                continue;
            }
            // 没有车轮在算。各批按车轮的次序排，交给设备的批因而与线程的快慢无关。结果送不出去，
            // 只在那个车轮的线程已经中止时发生，它的中止随后由 join 报告。
            normal.sort_by_key(|&(wheel, _)| wheel);
            let (wheels, requests): (Vec<_>, Vec<_>) = normal.drain(..).unzip();
            if !requests.is_empty() {
                let results = device.normal(&requests);
                assert_eq!(results.len(), requests.len(), "每个请求各得一个结果");
                for (wheel, result) in wheels.into_iter().zip(results) {
                    let _ = replies[wheel].send(Reply::Normal(result));
                }
            }
            tangential.sort_by_key(|&(wheel, _)| wheel);
            let (wheels, requests): (Vec<_>, Vec<_>) = tangential.drain(..).unzip();
            if !requests.is_empty() {
                let results = device.tangential(&requests);
                assert_eq!(results.len(), requests.len(), "每个请求各得一个结果");
                for (wheel, result) in wheels.into_iter().zip(results) {
                    let _ = replies[wheel].send(Reply::Tangential(result));
                }
            }
            waiting = 0;
        }
        threads
            .into_iter()
            .map(|thread| match thread.join() {
                Ok(result) => result,
                Err(panic) => std::panic::resume_unwind(panic),
            })
            .collect()
    })
}
