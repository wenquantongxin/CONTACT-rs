//! 验收：CUDA 批设备 `CudaDevice`。
//!
//! 要有 GPU，随特性 `kernels` 编译：
//! `CUDAFLAGS="…" cargo test -p contact-rs-cuda --features kernels --release`。
//!
//! 型面是解析的：圆柱踏面压在同半径的圆轨头上，同 `ffi/examples/wheel_on_rail.c`。改变压入量、
//! 蠕滑和自旋，得到大小和滑动区各不相同的斑。参照是主机上的 NormCG、FFT 卷积的 GDsteady 和
//! SteadyGS。设备的法向解与主机只差舍入；切向解与主机的 GDsteady 走同一种迭代，三角函数的舍入
//! 不同，迭代数可以差几次，解的差别见各测试里的实测值。逐位相同的断言按位模式比较浮点数。
#![cfg(feature = "kernels")]

use contact_rs::influence::{elastic_piecewise_constant, Convolution, ElasticParams, GridSpec};
use contact_rs::module3::{
    BatchDevice, ContactWorkspace, HostDevice, NormalRequest, TangentialOutcome, TangentialRequest,
    UniformGrid,
};
use contact_rs::normal::{NormalControl, NormalError, NormalSolution};
use contact_rs::profile::{from_points, ProfileKind, ProfileOptions};
use contact_rs::tangential::{RollingAlgorithm, TangentialError};
use contact_rs::wheelrail::marker::{Marker, RotMat, Vec3};
use contact_rs::wheelrail::{
    solve_at_markers, solve_wheels_in_batches, MarkerModel, MarkerPatch, MarkerSettings, Side,
    WheelMarkers, WheelRailError,
};
use contact_rs_cuda::CudaDevice;
use std::sync::Arc;

const RADIUS: f64 = 0.3;
const SPEED: f64 = 20.;
const FRICTION: f64 = 0.3;
const STEP: f64 = 2e-4;

fn model(step: f64, maxgs: usize) -> MarkerModel {
    // 右侧视图里的 (y, z)，z 向下。
    let profile = |kind, z: fn(f64) -> f64| {
        let points = (-60..=60)
            .map(|i| {
                let y = 5e-4 * f64::from(i);
                (y, z(y))
            })
            .collect();
        from_points(points, kind, &ProfileOptions::default()).unwrap()
    };
    MarkerModel::new(
        &MarkerSettings {
            nominal_radius: RADIUS,
            youngs_modulus: 210e9,
            poisson: 0.28,
            friction: FRICTION,
            dx: step,
            ds: step,
            eps: 1e-5,
            maxgs,
            maxin: 100,
            npot_max: 200_000,
        },
        profile(ProfileKind::Rail, |y| {
            RADIUS - (RADIUS * RADIUS - y * y).sqrt()
        }),
        profile(ProfileKind::Wheel, |_| 0.),
    )
    .unwrap()
}

/// 压入量（m）和纵向、横向蠕滑率与自旋（1/m）给定的车轮，沿 x 正向滚动。
fn wheel(approach: f64, [longitudinal, lateral, spin]: [f64; 3]) -> WheelMarkers {
    WheelMarkers {
        side: Side::Right,
        rail: Marker::new(Vec3::default(), RotMat::IDENTITY),
        wheel: Marker::new(Vec3::new(0., 0., approach - RADIUS), RotMat::IDENTITY),
        velocity: Vec3::new(SPEED, lateral * SPEED, 0.),
        angular_velocity: Vec3::new(0., -(1. + longitudinal) * SPEED / RADIUS, spin * SPEED),
    }
}

/// 大小不同的六个斑：纯滚动的、部分滑动的和接近全滑动的。
fn mixed() -> Vec<WheelMarkers> {
    vec![
        wheel(0.6e-4, [0.001, 0.0005, 0.2]),
        wheel(1.0e-4, [0.001, 0.0005, 0.2]),
        wheel(1.3e-4, [0.002, -0.001, 0.]),
        wheel(1.6e-4, [0.; 3]),
        wheel(1.9e-4, [-0.004, 0.002, -0.3]),
        wheel(2.6e-4, [0.02, 0.01, 0.]),
    ]
}

/// 在主机上求解的批设备，留下交来的问题。
#[derive(Default)]
struct Recorder {
    host: HostDevice,
    normal: Vec<NormalRequest>,
    tangential: Vec<TangentialRequest>,
}

impl BatchDevice for Recorder {
    fn normal(
        &mut self,
        requests: &[NormalRequest],
    ) -> Vec<Option<Result<NormalSolution, NormalError>>> {
        self.normal.extend_from_slice(requests);
        self.host.normal(requests)
    }

    fn tangential(
        &mut self,
        requests: &[TangentialRequest],
    ) -> Vec<Option<Result<TangentialOutcome, TangentialError>>> {
        self.tangential.extend_from_slice(requests);
        self.host.tangential(requests)
    }
}

/// 各车轮的法向问题和以主机法向解为输入的切向问题，按车轮的次序。每个车轮一个斑。
fn problems(model: &MarkerModel, wheels: &[WheelMarkers]) -> Recorder {
    let mut recorder = Recorder::default();
    let mut works: Vec<_> = wheels.iter().map(|_| ContactWorkspace::default()).collect();
    for patches in solve_wheels_in_batches(model, wheels, &mut works, &mut recorder) {
        assert_eq!(patches.unwrap().len(), 1);
    }
    assert_eq!(recorder.tangential.len(), wheels.len());
    recorder
}

/// 主机上 FFT 卷积的 GDsteady，迭代与设备上的核相同。
fn gdsteady() -> HostDevice {
    HostDevice {
        algorithm: RollingAlgorithm::GdSteady(Convolution::Fft),
    }
}

fn solved<T, E: std::fmt::Debug>(result: &Option<Result<T, E>>) -> &T {
    result
        .as_ref()
        .expect("设备接下")
        .as_ref()
        .expect("求解成功")
}

fn largest(values: impl IntoIterator<Item = f64>) -> f64 {
    values.into_iter().fold(0., |m, v| {
        if v.is_nan() {
            f64::INFINITY
        } else {
            m.max(v.abs())
        }
    })
}

fn difference(a: &[f64], b: &[f64]) -> f64 {
    assert_eq!(a.len(), b.len(), "两列数的长度");
    largest(a.iter().zip(b).map(|(a, b)| a - b))
}

fn length(v: Vec3) -> f64 {
    v.dot(v).sqrt()
}

type Normal = Option<Result<NormalSolution, NormalError>>;
type Tangential = Option<Result<TangentialOutcome, TangentialError>>;

/// 两个法向解全等，浮点数按位模式比较，区分正负零。
fn assert_same_normal(a: &Normal, b: &Normal, context: &str) {
    assert_eq!(a, b, "{context}");
    let bits = |result: &Normal| -> Vec<u64> {
        let s = solved(result);
        let scalars = [s.pen, s.fn_total, s.err];
        s.pressure
            .iter()
            .chain(&scalars)
            .map(|v| v.to_bits())
            .collect()
    };
    assert_eq!(bits(a), bits(b), "{context}");
}

/// 两个切向解和滑移功全等，浮点数按位模式比较。
fn assert_same_tangential(a: &Tangential, b: &Tangential, context: &str) {
    assert_eq!(a, b, "{context}");
    let bits = |result: &Tangential| -> Vec<u64> {
        let (s, work) = solved(result);
        let scalars = [s.fx, s.fy, s.mz, s.err, *work];
        let fields = s.px.iter().chain(&s.py).chain(&s.sx).chain(&s.sy);
        fields.chain(&scalars).map(|v| v.to_bits()).collect()
    };
    assert_eq!(bits(a), bits(b), "{context}");
}

/// 各斑全部数值的位模式。
fn bits(patches: &[MarkerPatch]) -> Vec<u64> {
    patches
        .iter()
        .flat_map(|p| {
            let [x, y, z] = p.frame.rotation.columns;
            [p.frame.origin, p.force, p.moment, x, y, z]
                .into_iter()
                .flat_map(|v| [v.x, v.y, v.z])
                .chain(p.creepage)
                .chain([p.speed])
                .chain(p.step)
        })
        .map(f64::to_bits)
        .collect()
}

/// 切向核的活动窗口：接触区连同它两端各一列，过大时取整个网格。
fn window(request: &TangentialRequest) -> [usize; 2] {
    let (mx, my) = (request.grid.mx, request.grid.my);
    let inside = |x: usize, y: usize| request.in_contact[x + mx * y];
    let columns = (0..mx).filter(|&x| (0..my).any(|y| inside(x, y)));
    let rows = (0..my).filter(|&y| (0..mx).any(|x| inside(x, y)));
    let size = [
        columns.clone().max().unwrap() - columns.min().unwrap() + 3,
        rows.clone().max().unwrap() - rows.min().unwrap() + 1,
    ];
    if 11 * size[0] * size[1] > 10 * mx * my {
        [mx, my]
    } else {
        size
    }
}

/// 法向：接触集和迭代数与主机相同，压力只差舍入。实测压力差不超过 1e-10 MPa。
#[test]
fn normal_solutions_match_the_host() {
    let mut problems = problems(&model(STEP, 999), &mixed());
    let mut device = CudaDevice::new().unwrap();
    let on_device = device.normal(&problems.normal);
    let on_host = problems.host.normal(&problems.normal);
    for (device, host) in on_device.iter().zip(&on_host) {
        let (device, host) = (solved(device), solved(host));
        assert!(device.converged && host.converged);
        assert_eq!(device.iterations, host.iterations);
        assert_eq!(device.in_contact, host.in_contact);
        assert!(difference(&device.pressure, &host.pressure) < 1e-9);
        assert!((device.fn_total - host.fn_total).abs() < 1e-12 * host.fn_total);
        assert_eq!(device.pen, host.pen);
    }
}

/// 切向：给定同一个法向解，单元状态与主机的 GDsteady 相同，面力、滑移率、合力、力矩和滑移功
/// 接近。实测的相对差：面力不超过 1.2e-4，滑移率 3.7e-5，合力、力矩和滑移功 3.3e-6。门槛取
/// 场 1e-3、积分量 1e-4。
#[test]
fn tangential_solutions_match_gdsteady_on_the_host() {
    let problems = problems(&model(STEP, 999), &mixed());
    let mut device = CudaDevice::new().unwrap();
    let on_device = device.tangential(&problems.tangential);
    let on_host = gdsteady().tangential(&problems.tangential);
    let mut slipping = 0;
    for ((device, host), request) in on_device.iter().zip(&on_host).zip(&problems.tangential) {
        let ((device, device_work), (host, host_work)) = (solved(device), solved(host));
        assert!(device.converged && host.converged);
        assert_eq!(device.state, host.state);
        let traction = largest(host.px.iter().chain(&host.py).copied());
        let slip = largest(host.sx.iter().chain(&host.sy).copied());
        assert!(difference(&device.px, &host.px) <= 1e-3 * traction);
        assert!(difference(&device.py, &host.py) <= 1e-3 * traction);
        assert!(difference(&device.sx, &host.sx) <= 1e-3 * slip);
        assert!(difference(&device.sy, &host.sy) <= 1e-3 * slip);
        // 合力以摩擦力的上限为尺度，力矩再乘接触区的尺寸。
        let area = request.grid.dx * request.grid.dy;
        let bound = FRICTION * area * request.normal_pressure.iter().sum::<f64>();
        let size = (area * request.in_contact.iter().filter(|&&c| c).count() as f64).sqrt();
        assert!((device.fx - host.fx).abs() <= 1e-4 * bound);
        assert!((device.fy - host.fy).abs() <= 1e-4 * bound);
        assert!((device.mz - host.mz).abs() <= 1e-4 * bound * size);
        assert!((device_work - host_work).abs() <= 1e-4 * host_work.abs());
        slipping += usize::from(slip > 0.);
    }
    assert!(slipping >= 4, "多数斑有滑动区，滑移率和滑移功才有可比的值");
}

/// 整轮：设备上求解的车轮与主机上 SteadyGS 求解的车轮，力和力矩接近。实测的相对差不超过
/// 1.2e-6（力矩以 1 mm 的力臂为尺度），门槛取 1e-4。
#[test]
fn wheels_on_the_device_match_steadygs_within_the_tolerance() {
    let model = model(STEP, 999);
    let wheels = mixed();
    let mut device = CudaDevice::new().unwrap();
    let mut works: Vec<_> = wheels.iter().map(|_| ContactWorkspace::default()).collect();
    let on_device = solve_wheels_in_batches(&model, &wheels, &mut works, &mut device);
    for (wheel, on_device) in wheels.iter().zip(on_device) {
        let on_device = on_device.unwrap();
        let on_host = solve_at_markers(&model, wheel, &mut ContactWorkspace::default()).unwrap();
        assert_eq!((on_device.len(), on_host.len()), (1, 1));
        let (device, host) = (on_device[0], on_host[0]);
        let force = length(host.force);
        assert!(length(device.force - host.force) <= 1e-4 * force);
        // 力矩以 1 mm 的力臂为尺度。
        assert!(length(device.moment - host.moment) <= 1e-4 * force * 1e-3);
        assert_eq!(device.frame, host.frame);
        assert_eq!(device.creepage, host.creepage);
    }
}

/// 同一个问题单独求解，与 1、6、7 个别的问题同批、处在批内不同位置，解逐位相同。八个斑的法向
/// 网格和切向窗口各在同一个尺寸档里，所以确实同组求解；其中有比它先收敛的。
#[test]
fn a_problem_is_solved_alike_in_any_batch() {
    let wheels: Vec<_> = [
        [0.003, -0.002, 0.3],
        [0.; 3],
        [0.001, 0.0005, 0.2],
        [0.0002, 0., 0.],
        [-0.004, 0.002, -0.3],
        [0.02, 0.01, 0.],
        [0.002, -0.001, 0.],
        [0., 0.0015, 0.1],
    ]
    .iter()
    .enumerate()
    .map(|(i, &creep)| wheel(1.6e-4 + 5e-6 * i as f64, creep))
    .collect();
    let problems = problems(&model(STEP, 999), &wheels);
    for (normal, tangential) in problems.normal.iter().zip(&problems.tangential) {
        let grid = [normal.grid.mx, normal.grid.my];
        assert!(grid.iter().all(|&m| m > 96 && m <= 192), "{grid:?}");
        let window = window(tangential);
        assert!(window.iter().all(|&m| m > 40 && m <= 80), "{window:?}");
    }

    let mut device = CudaDevice::new().unwrap();
    let alone = (
        device.normal(&problems.normal[..1]),
        device.tangential(&problems.tangential[..1]),
    );
    let together = (
        device.normal(&problems.normal),
        device.tangential(&problems.tangential),
    );
    assert!(together.0[1..]
        .iter()
        .any(|other| solved(other).iterations < solved(&alone.0[0]).iterations));
    assert!(together.1[1..]
        .iter()
        .any(|other| solved(other).0.inner_iterations < solved(&alone.1[0]).0.inner_iterations));

    for order in [
        vec![1, 0],
        vec![0, 1],
        vec![0, 1, 2, 3, 4, 5, 6],
        vec![1, 2, 3, 0, 4, 5, 6],
        vec![2, 3, 4, 5, 6, 7, 0],
        vec![0, 1, 2, 3, 4, 5, 6, 7],
        vec![7, 6, 5, 4, 0, 3, 2, 1],
        vec![1, 2, 3, 4, 5, 6, 7, 0],
    ] {
        let place = order.iter().position(|&i| i == 0).unwrap();
        let normal: Vec<_> = order.iter().map(|&i| problems.normal[i].clone()).collect();
        let context = format!("{order:?}");
        assert_same_normal(&device.normal(&normal)[place], &alone.0[0], &context);
        let tangential: Vec<_> = order
            .iter()
            .map(|&i| problems.tangential[i].clone())
            .collect();
        assert_same_tangential(
            &device.tangential(&tangential)[place],
            &alone.1[0],
            &context,
        );
    }

    // 整轮也一样：单独求解与同其余七个一起求解。
    let model = model(STEP, 999);
    let mut works: Vec<_> = wheels.iter().map(|_| ContactWorkspace::default()).collect();
    let single = solve_wheels_in_batches(&model, &wheels[..1], &mut works, &mut device);
    let all = solve_wheels_in_batches(&model, &wheels, &mut works, &mut device);
    assert_eq!(
        bits(all[0].as_ref().unwrap()),
        bits(single[0].as_ref().unwrap())
    );
}

/// 设备不接的问题：不多于 400 格的法向问题，影响系数带平移的问题，倒着滚的和接触集里有零压力
/// 单元的切向问题。两个问题都不接的车轮在主机上求解，与不经设备逐位相同。
#[test]
fn declined_problems_are_solved_on_the_host() {
    let mut device = CudaDevice::new().unwrap();
    let coarse = model(1e-3, 999);
    let small = problems(&coarse, &[wheel(1.0e-4, [0.001, 0.0005, 0.2])]);
    assert!(small.normal[0].h.len() <= 400);
    assert!(device.normal(&small.normal)[0].is_none());

    let fine = model(STEP, 999);
    let backward = WheelMarkers {
        velocity: Vec3::new(-SPEED, 0., 0.),
        angular_velocity: Vec3::new(0., 1.001 * SPEED / RADIUS, 0.),
        ..wheel(1.0e-4, [0.; 3])
    };
    let reversed = problems(&fine, &[backward]);
    assert_ne!(reversed.tangential[0].chi, 0.);
    assert!(device.tangential(&reversed.tangential)[0].is_none());

    let mut ordinary = problems(&fine, &[wheel(1.0e-4, [0.001, 0.0005, 0.2])]);
    let mut shifted = ordinary.normal.remove(0);
    shifted.influence = Arc::new(
        elastic_piecewise_constant(
            ElasticParams {
                ak: 0.,
                nu: shifted.poisson,
            },
            GridSpec {
                mx: shifted.grid.mx,
                my: shifted.grid.my,
                dx: shifted.grid.dx,
                dy: shifted.grid.dy,
                xshift: 0.5 * shifted.grid.dx,
                yshift: 0.,
            },
        )
        .unwrap(),
    );
    assert!(device.normal(&[shifted])[0].is_none());

    let mut odd = ordinary.tangential.remove(0);
    let inside = odd.in_contact.iter().position(|&c| c).unwrap();
    odd.normal_pressure[inside] = 0.;
    assert!(device.tangential(&[odd])[0].is_none());

    let on_host = solve_at_markers(&coarse, &backward, &mut ContactWorkspace::default()).unwrap();
    let batched = solve_wheels_in_batches(
        &coarse,
        &[backward],
        &mut [ContactWorkspace::default()],
        &mut device,
    );
    assert_eq!(bits(batched[0].as_ref().unwrap()), bits(&on_host));
}

/// 迭代上限用调用者给的。法向在上限 1、2、3 次时与主机同样结束：未收敛的当前解，或发散。切向
/// 的上限比收敛所需少一次时给出未收敛的当前解。上限只有 3 次时设备上的切向迭代停滞，设备把
/// 这个问题交回；这个上限对法向和主机的切向也太小，车轮以未收敛结束。
#[test]
fn iteration_limits_end_as_on_the_host() {
    let mut problems = problems(&model(STEP, 999), &[wheel(1.3e-4, [0.002, -0.001, 0.])]);
    let mut device = CudaDevice::new().unwrap();
    let mut kinds = [0; 2];
    for maxcg in 1..=3 {
        let mut request = problems.normal[0].clone();
        request.solver.maxcg = maxcg;
        let request = [request];
        let on_device = device.normal(&request).remove(0).expect("设备接下");
        let on_host = problems.host.normal(&request).remove(0).unwrap();
        match (on_device, on_host) {
            (Ok(device), Ok(host)) => {
                assert!(!device.converged && !host.converged);
                assert_eq!((device.iterations, host.iterations), (maxcg, maxcg));
                assert!(difference(&device.pressure, &host.pressure) < 1e-9);
                kinds[0] += 1;
            }
            (
                Err(NormalError::Diverged { iterations, .. }),
                Err(NormalError::Diverged {
                    iterations: host, ..
                }),
            ) => {
                assert_eq!((iterations, host), (maxcg, maxcg));
                kinds[1] += 1;
            }
            other => panic!("上限 {maxcg} 次时设备与主机的结局不同：{other:?}"),
        }
    }
    assert!(kinds.iter().all(|&count| count > 0), "两种结局都出现过");

    let request = &problems.tangential[0];
    let needed = solved(&device.tangential(std::slice::from_ref(request))[0])
        .0
        .inner_iterations;
    let mut limited = request.clone();
    limited.solver.maxgs = needed - 1;
    let limited = [limited];
    let on_device = device.tangential(&limited);
    let on_host = gdsteady().tangential(&limited);
    for outcome in [&on_device[0], &on_host[0]] {
        let (solution, _) = solved(outcome);
        assert!(!solution.converged);
        assert_eq!(solution.inner_iterations, needed - 1);
    }

    let mut stalled = request.clone();
    stalled.solver.maxgs = 3;
    assert!(device.tangential(&[stalled])[0].is_none());

    let hurried = model(STEP, 3);
    let wheel = [wheel(1.3e-4, [0.002, -0.001, 0.])];
    let outcome = solve_wheels_in_batches(
        &hurried,
        &wheel,
        &mut [ContactWorkspace::default()],
        &mut device,
    );
    assert!(matches!(outcome[0], Err(WheelRailError::NotConverged)));
}

/// 法向交给 CUDA、切向一律不接的设备。
struct NormalOnly<'a>(&'a mut CudaDevice);

impl BatchDevice for NormalOnly<'_> {
    fn normal(&mut self, requests: &[NormalRequest]) -> Vec<Normal> {
        self.0.normal(requests)
    }

    fn tangential(&mut self, requests: &[TangentialRequest]) -> Vec<Tangential> {
        requests.iter().map(|_| None).collect()
    }
}

/// 设备上的切向迭代走不下去时，这个问题交回主机，与设备不接它时同样求解：法向解沿用设备的，
/// 切向由工作区的算法从零面力求出。算例的切向问题在上限 999 次时设备能解；上限 40 次时设备
/// 上的迭代停滞，主机的 SteadyGS 在这个上限内收敛。
#[test]
fn stalled_problems_are_solved_on_the_host() {
    let rolling = [wheel(1.9e-4, [-0.004, 0.002, -0.3])];
    let mut device = CudaDevice::new().unwrap();
    let request = problems(&model(STEP, 999), &rolling).tangential.remove(0);
    let on_device = device.tangential(std::slice::from_ref(&request));
    assert!(solved(&on_device[0]).0.converged);
    let mut limited = request;
    limited.solver.maxgs = 40;
    let limited = [limited];
    assert!(device.tangential(&limited)[0].is_none());
    let on_host = HostDevice::default().tangential(&limited);
    assert!(solved(&on_host[0]).0.converged);

    let model = model(STEP, 40);
    let mut work = [ContactWorkspace::default()];
    device.reset_work();
    let handed_back = solve_wheels_in_batches(&model, &rolling, &mut work, &mut device);
    // 设备数下这一次交回和交回前的迭代；主机的扫描照常计入，这个切向问题只算一次。
    let (device_work, host_work) = (device.work(), work[0].stats());
    assert_eq!(
        (
            device_work.tangential_returned,
            device_work.tangential_declined,
            device_work.tangential_solved
        ),
        (1, 0, 0)
    );
    assert!(device_work.tangential_returned_iterations > 0);
    assert_eq!(
        (
            host_work.device_tangential_offers,
            host_work.device_tangential_solved,
            host_work.tangential_solves
        ),
        (1, 0, 1)
    );
    assert!(host_work.steady_gs_sweeps > 0);
    let declined = solve_wheels_in_batches(
        &model,
        &rolling,
        &mut [ContactWorkspace::default()],
        &mut NormalOnly(&mut device),
    );
    let handed_back = handed_back[0].as_ref().unwrap();
    assert_eq!(handed_back.len(), 1);
    assert_eq!(bits(handed_back), bits(declined[0].as_ref().unwrap()));
}

/// 压入量够不到两体时没有接触：设备交回全零的解，与主机相同。
#[test]
fn a_patch_out_of_contact_has_the_zero_solution() {
    let mut problems = problems(&model(STEP, 999), &[wheel(1.0e-4, [0.; 3])]);
    let mut request = problems.normal.remove(0);
    let nearest = request.h.iter().copied().fold(f64::INFINITY, f64::min);
    request.control = NormalControl::Penetration(nearest - 1e-3);
    let request = [request];
    let on_device = CudaDevice::new().unwrap().normal(&request);
    assert!(solved(&on_device[0]).pressure.iter().all(|&p| p == 0.));
    assert_eq!(on_device, problems.host.normal(&request));
}

/// 核的频谱随步长和材料变：同一个设备先后求 A、B、A，B 与 A 单元数相同而步长或泊松比不同。
/// 第二次的 A 与第一次逐位相同，B 与在新设备上单独求解逐位相同。
#[test]
fn spectra_follow_the_step_and_the_material() {
    let problems = problems(&model(STEP, 999), &[wheel(1.3e-4, [0.002, -0.001, 0.])]);
    let influence = |grid: UniformGrid, poisson| {
        Arc::new(
            elastic_piecewise_constant(
                ElasticParams {
                    ak: 0.,
                    nu: poisson,
                },
                GridSpec {
                    mx: grid.mx,
                    my: grid.my,
                    dx: grid.dx,
                    dy: grid.dy,
                    xshift: 0.,
                    yshift: 0.,
                },
            )
            .unwrap(),
        )
    };
    let mut device = CudaDevice::new().unwrap();

    let a = problems.normal[0].clone();
    let wider = UniformGrid {
        dx: 2. * a.grid.dx,
        dy: 2. * a.grid.dy,
        ..a.grid
    };
    let b = NormalRequest {
        grid: wider,
        influence: influence(wider, a.poisson),
        ..a.clone()
    };
    let (a, b) = ([a], [b]);
    let first = device.normal(&a);
    let other = device.normal(&b);
    assert_same_normal(&device.normal(&a)[0], &first[0], "A 再求一次");
    let fresh = CudaDevice::new().unwrap().normal(&b);
    assert_same_normal(&other[0], &fresh[0], "B 在新设备上");
    assert_ne!(solved(&other[0]).pressure, solved(&first[0]).pressure);

    let a = problems.tangential[0].clone();
    let b = TangentialRequest {
        poisson: 0.35,
        influence: influence(a.grid, 0.35),
        ..a.clone()
    };
    let (a, b) = ([a], [b]);
    let first = device.tangential(&a);
    let other = device.tangential(&b);
    assert_same_tangential(&device.tangential(&a)[0], &first[0], "A 再求一次");
    let fresh = CudaDevice::new().unwrap().tangential(&b);
    assert_same_tangential(&other[0], &fresh[0], "B 在新设备上");
    assert_ne!(solved(&other[0]).0.px, solved(&first[0]).0.px);
}
