//! C 接口与主库的直接调用逐位相同，失败时带回原因。成批的两个入口配上在主机上求解的批设备，与
//! 逐轮的两个入口逐位相同。带整斑下降摩擦律的构造入口同样与主库逐位相同。经 C 接口记下的调用，
//! 读回后重放，与当时返回的逐位相同。
use super::*;
use contact_rs::module3::{HostDevice, NormalRequest, TangentialOutcome, TangentialRequest};
use contact_rs::normal::{NormalError, NormalSolution};
use contact_rs::profile::{
    from_points, gauge_point, read_simpack_file, Profile, ProfileKind, ProfileOptions,
};
use contact_rs::tangential::TangentialError;
use contact_rs::wheelrail::read_record;
use std::cell::Cell;
use std::ffi::CStr;
use std::ffi::CString;
use std::path::PathBuf;
use std::rc::Rc;

fn settings() -> Settings {
    Settings {
        nominal_radius: 0.46,
        youngs_modulus: 210e9,
        poisson_ratio: 0.28,
        friction_coefficient: 0.3,
        longitudinal_step: 0.0002,
        lateral_step: 0.0002,
        tolerance: 1e-5,
        inner_iteration_limit: 999,
        outer_iteration_limit: 100,
        element_limit: 20000,
    }
}

/// 主库验收用的型面点列（m），以及钢轨型面标记原点：轨距 1435 mm，量规高度 14 mm，无轨底坡。
fn profiles() -> (Vec<[f64; 2]>, Vec<[f64; 2]>, [f64; 3]) {
    let dir = PathBuf::from(env!("CARGO_MANIFEST_DIR")).join("../tests/data/wr_profile/profiles");
    let o = ProfileOptions::default();
    let rail = read_simpack_file(&dir.join("MBench_UIC60_v3.prr"), &o).unwrap();
    let wheel = read_simpack_file(&dir.join("MBench_S1002_v3.prw"), &o).unwrap();
    let gauge = gauge_point(&rail, 14., 0.).unwrap();
    let points = |p: &Profile| -> Vec<[f64; 2]> {
        p.y.iter()
            .zip(&p.z)
            .map(|(y, z)| [0.001 * y, 0.001 * z])
            .collect()
    };
    (
        points(&rail),
        points(&wheel),
        [0., 0.001 * (717.5 - gauge.y_gauge0), -0.001 * gauge.z_min],
    )
}

/// 右轮贴靠轮缘、轮缘与踏面各有一斑的位置，以及它在左侧的镜像。
fn wheels(rail_origin: [f64; 3]) -> [Wheel; 2] {
    let (sin, cos) = 0.0156_f64.sin_cos();
    // 车轮型面基准距轮对中心 0.75 m，轮对中心横移 6.5 mm，绕车轴转动。
    let (arm, spin) = (0.75, -4.3481181);
    let right = Wheel {
        side: 1,
        rail_origin,
        rail_rotation: [1., 0., 0., 0., 1., 0., 0., 0., 1.],
        wheel_origin: [-sin * arm, 0.0065 + cos * arm, -0.460743154430944],
        wheel_rotation: [cos, sin, 0., -sin, cos, 0., 0., 0., 1.],
        wheel_velocity: [2., 0.012, -0.005],
        wheel_angular_velocity: [-sin * spin, cos * spin, 0.004],
    };
    let polar = |v: [f64; 3]| [v[0], -v[1], v[2]];
    let axial = |v: [f64; 3]| [-v[0], v[1], -v[2]];
    let turned = |r: [f64; 9]| [r[0], -r[1], r[2], -r[3], r[4], -r[5], r[6], -r[7], r[8]];
    let left = Wheel {
        side: 0,
        rail_origin: polar(right.rail_origin),
        rail_rotation: turned(right.rail_rotation),
        wheel_origin: polar(right.wheel_origin),
        wheel_rotation: turned(right.wheel_rotation),
        wheel_velocity: polar(right.wheel_velocity),
        wheel_angular_velocity: axial(right.wheel_angular_velocity),
    };
    [right, left]
}

struct Call {
    status: i32,
    /// 每个车轮写出的斑。
    patches: Vec<Vec<Patch>>,
    error: String,
}

/// 用验收的型面和设置建一个模型和一个工作区，交给 `call`，随后释放。
fn with_model<T>(call: impl FnOnce(*const Model, *mut Workspace) -> T) -> T {
    let (rail, wheel, _) = profiles();
    let mut error = [0; 200];
    // SAFETY: 各指针指向上面的局部对象，长度相符。
    unsafe {
        let model = contact_rs_model_create(
            &settings(),
            rail.as_ptr().cast(),
            rail.len(),
            wheel.as_ptr().cast(),
            wheel.len(),
            error.as_mut_ptr(),
            error.len(),
        );
        assert!(!model.is_null());
        let workspace = contact_rs_workspace_create();
        let result = call(model, workspace);
        contact_rs_workspace_destroy(workspace);
        contact_rs_model_destroy(model);
        result
    }
}

/// 在主机上求解的批设备，数着交来的问题。
struct Counting {
    host: HostDevice,
    problems: Rc<Cell<usize>>,
}

impl BatchDevice for Counting {
    fn normal(
        &mut self,
        requests: &[NormalRequest],
    ) -> Vec<Option<Result<NormalSolution, NormalError>>> {
        self.problems.set(self.problems.get() + requests.len());
        self.host.normal(requests)
    }

    fn tangential(
        &mut self,
        requests: &[TangentialRequest],
    ) -> Vec<Option<Result<TangentialOutcome, TangentialError>>> {
        self.problems.set(self.problems.get() + requests.len());
        self.host.tangential(requests)
    }
}

/// 一个在主机上求解的设备句柄，和它收到的问题数。用完由调用方释放。
fn host_device() -> (*mut Device, Rc<Cell<usize>>) {
    let problems = Rc::new(Cell::new(0));
    let device = Counting {
        host: HostDevice::default(),
        problems: problems.clone(),
    };
    (Box::into_raw(Box::new(Device(Box::new(device)))), problems)
}

/// 比车轮多一个的工作区交给 `call`，随后释放多建的那些。
///
/// # Safety
/// `first` 须是有效的工作区。
unsafe fn with_workspaces<T>(
    first: *mut Workspace,
    wheel_count: usize,
    call: impl FnOnce(*const *mut Workspace) -> T,
) -> T {
    let mut workspaces = vec![first];
    workspaces.extend((0..wheel_count).map(|_| contact_rs_workspace_create()));
    let result = call(workspaces.as_ptr());
    for &workspace in &workspaces[1..] {
        // SAFETY: 这些工作区都是上面建的。
        unsafe { contact_rs_workspace_destroy(workspace) };
    }
    result
}

/// 逐轮求解。输出缓冲区交出去时未赋值，成功后只读写入的部分。
fn solve(wheels: &[Wheel], capacity: usize) -> Call {
    solve_with(wheels, capacity, std::ptr::null_mut())
}

/// `device` 为空时逐轮求解，否则在它上面成批求解。
fn solve_with(wheels: &[Wheel], capacity: usize, device: *mut Device) -> Call {
    let mut patches = Vec::<Patch>::with_capacity(wheels.len() * capacity);
    let mut counts = Vec::<usize>::with_capacity(wheels.len());
    let mut error = [0; 200];
    // SAFETY: 各指针指向上面的局部对象，长度相符。
    let status = with_model(|model, workspace| unsafe {
        if device.is_null() {
            return contact_rs_solve(
                model,
                workspace,
                wheels.as_ptr(),
                wheels.len(),
                patches.as_mut_ptr(),
                capacity,
                counts.as_mut_ptr(),
                error.as_mut_ptr(),
                error.len(),
            );
        }
        with_workspaces(workspace, wheels.len(), |workspaces| {
            contact_rs_solve_on_device(
                model,
                device,
                workspaces,
                wheels.as_ptr(),
                wheels.len(),
                patches.as_mut_ptr(),
                capacity,
                counts.as_mut_ptr(),
                error.as_mut_ptr(),
                error.len(),
            )
        })
    });
    let mut written = Vec::new();
    if status == 0 {
        // SAFETY: 成功的调用写了每个车轮的斑数，以及各自那么多个斑。
        unsafe {
            counts.set_len(wheels.len());
            for (i, &count) in counts.iter().enumerate() {
                let first = patches.as_ptr().add(i * capacity);
                written.push(std::slice::from_raw_parts(first, count).to_vec());
            }
        }
    }
    // SAFETY: 缓冲区初值为零，写入的原因以零结尾。
    let error = unsafe { CStr::from_ptr(error.as_ptr()) }
        .to_str()
        .unwrap()
        .to_owned();
    Call {
        status,
        patches: written,
        error,
    }
}

/// 主库里与 [`with_model`] 相同的模型。
fn direct_model() -> MarkerModel {
    let (rail, wheel, _) = profiles();
    let profile = |points: &[[f64; 2]], kind| {
        from_points(
            points.iter().map(|p| (p[0], p[1])).collect(),
            kind,
            &ProfileOptions::default(),
        )
        .unwrap()
    };
    let s = settings();
    MarkerModel::new(
        &MarkerSettings {
            nominal_radius: s.nominal_radius,
            youngs_modulus: s.youngs_modulus,
            poisson: s.poisson_ratio,
            friction: s.friction_coefficient,
            dx: s.longitudinal_step,
            ds: s.lateral_step,
            eps: s.tolerance,
            maxgs: s.inner_iteration_limit,
            maxin: s.outer_iteration_limit,
            npot_max: s.element_limit,
        },
        profile(&rail, ProfileKind::Rail),
        profile(&wheel, ProfileKind::Wheel),
    )
    .unwrap()
}

/// 一个斑全部数值的位模式。
fn bits(p: &Patch) -> Vec<u64> {
    [&p.point[..], &p.force, &p.moment, &p.rotation, &p.creepage]
        .concat()
        .into_iter()
        .chain([p.speed])
        .chain(p.step)
        .map(f64::to_bits)
        .collect()
}

/// 主库对同一个车轮的直接调用所得各斑的位模式，次序同 [`bits`]。
fn direct_bits(model: &MarkerModel, w: &Wheel) -> Vec<Vec<u64>> {
    solve_at_markers(
        model,
        &WheelMarkers {
            side: if w.side == 0 { Side::Left } else { Side::Right },
            rail: marker(w.rail_origin, w.rail_rotation),
            wheel: marker(w.wheel_origin, w.wheel_rotation),
            velocity: vector(w.wheel_velocity),
            angular_velocity: vector(w.wheel_angular_velocity),
        },
        &mut ContactWorkspace::default(),
    )
    .unwrap()
    .iter()
    .map(|d| {
        let [x, y, z] = d.frame.rotation.columns;
        [d.frame.origin, d.force, d.moment, x, y, z]
            .into_iter()
            .flat_map(components)
            .chain(d.creepage)
            .chain([d.speed])
            .chain(d.step)
            .map(f64::to_bits)
            .collect()
    })
    .collect()
}

#[test]
fn the_c_interface_returns_the_bits_of_the_direct_call() {
    let wheels = wheels(profiles().2);
    let got = solve(&wheels, 4);
    assert_eq!(got.status, 0);

    let model = direct_model();
    for (i, w) in wheels.iter().enumerate() {
        let direct = direct_bits(&model, w);
        assert_eq!((got.patches[i].len(), direct.len()), (2, 2));
        for (p, want) in got.patches[i].iter().zip(&direct) {
            assert_eq!(&bits(p), want, "wheel {i}");
        }
    }
    // 左轮是右轮的镜像：力的横向分量反号，其余两个分量相同。
    let (right, left) = (got.patches[0][0].force, got.patches[1][0].force);
    assert_eq!(left, [right[0], -right[1], right[2]]);
}

/// 带整斑下降摩擦律的构造入口建的模型，与主库里取同样两个参数的模型逐位相同，不同于常数摩擦的；
/// 参数不在定义域内时带回原因。
#[test]
fn a_model_created_with_a_patch_friction_law_returns_the_bits_of_the_direct_one() {
    const LAW: [f64; 2] = [0.4, 0.55];
    let (rail, wheel, origin) = profiles();
    let wheels = wheels(origin);
    let mut patches = [Patch::default(); 8];
    let mut counts = [0; 2];
    let mut error = [0; 200];
    let create = |[fraction, decay]: [f64; 2], error: &mut [c_char; 200]| {
        // SAFETY: 各指针指向上面的局部对象，长度相符。
        unsafe {
            contact_rs_model_create_with_exponential_patch_friction(
                &settings(),
                fraction,
                decay,
                rail.as_ptr().cast(),
                rail.len(),
                wheel.as_ptr().cast(),
                wheel.len(),
                error.as_mut_ptr(),
                error.len(),
            )
        }
    };
    let model = create(LAW, &mut error);
    assert!(!model.is_null());
    // SAFETY: 模型和工作区刚建好，输出缓冲区够两个车轮各四个斑。
    let status = unsafe {
        let workspace = contact_rs_workspace_create();
        let status = contact_rs_solve(
            model,
            workspace,
            wheels.as_ptr(),
            wheels.len(),
            patches.as_mut_ptr(),
            4,
            counts.as_mut_ptr(),
            error.as_mut_ptr(),
            error.len(),
        );
        contact_rs_workspace_destroy(workspace);
        contact_rs_model_destroy(model);
        status
    };
    assert_eq!((status, counts), (0, [2; 2]));

    let falling = direct_model()
        .with_exponential_patch_friction(LAW[0], LAW[1])
        .unwrap();
    let constant = direct_model();
    for (i, w) in wheels.iter().enumerate() {
        let got: Vec<_> = patches[4 * i..4 * i + 2].iter().map(bits).collect();
        assert_eq!(got, direct_bits(&falling, w), "wheel {i}");
        assert_ne!(got, direct_bits(&constant, w), "wheel {i}");
    }

    assert!(create([1.5, LAW[1]], &mut error).is_null());
    // SAFETY: 失败的调用写了以零结尾的原因。
    assert!(!unsafe { CStr::from_ptr(error.as_ptr()) }
        .to_bytes()
        .is_empty());
}

/// 接收函数收到的一个斑的场，数组已拷出。
#[derive(Debug, PartialEq)]
struct Received {
    wheel: usize,
    patch: usize,
    field: contact_rs::wheelrail::MarkerField,
}

unsafe extern "C" fn receive(user: *mut c_void, field: *const Field) {
    // SAFETY: 调用方把 `Vec<Received>` 交作 user；field 及其数组在本次调用期间有效。
    unsafe {
        let f = &*field;
        let n = f.counts[0] * f.counts[1];
        let values = |data: *const f64| std::slice::from_raw_parts(data, n).to_vec();
        (*user.cast::<Vec<Received>>()).push(Received {
            wheel: f.wheel,
            patch: f.patch,
            field: contact_rs::wheelrail::MarkerField {
                mx: f.counts[0],
                my: f.counts[1],
                first: f.first,
                pressure: values(f.pressure),
                traction_x: values(f.traction_x),
                traction_y: values(f.traction_y),
                state: std::slice::from_raw_parts(f.state, n)
                    .iter()
                    .map(|s| match s {
                        0 => ElementState::Exterior,
                        1 => ElementState::Adhesion,
                        _ => ElementState::Slip,
                    })
                    .collect(),
            },
        });
    }
}

#[test]
fn the_observed_solve_adds_observations_and_the_fields_asked_for() {
    let wheels = wheels(profiles().2);
    let plain = solve(&wheels, 4);
    const CAPACITY: usize = 4;
    // 只要第二个车轮的场。
    for wanted in [Some([0u8, 1]), None] {
        let mut patches = Vec::<Patch>::with_capacity(wheels.len() * CAPACITY);
        let mut observations = Vec::<Observation>::with_capacity(wheels.len() * CAPACITY);
        let mut counts = Vec::<usize>::with_capacity(wheels.len());
        let mut received = Vec::<Received>::new();
        let mut error = [0; 200];
        // SAFETY: 各指针指向上面的局部对象，长度相符；接收函数把 user 当作 `Vec<Received>`。
        let status = with_model(|model, workspace| unsafe {
            contact_rs_solve_observed(
                model,
                workspace,
                wheels.as_ptr(),
                wheels.len(),
                patches.as_mut_ptr(),
                observations.as_mut_ptr(),
                CAPACITY,
                counts.as_mut_ptr(),
                wanted.as_ref().map_or(std::ptr::null(), |w| w.as_ptr()),
                Some(receive),
                (&mut received as *mut Vec<Received>).cast(),
                error.as_mut_ptr(),
                error.len(),
            )
        });
        assert_eq!(status, 0);
        // SAFETY: 成功的调用写了每个车轮的斑数。
        unsafe { counts.set_len(wheels.len()) };

        let model = direct_model();
        let mut expected_fields = Vec::new();
        for (i, w) in wheels.iter().enumerate() {
            let with_fields = wanted.is_some_and(|w| w[i] != 0);
            let direct = observe_at_markers(
                &model,
                &markers(w).unwrap(),
                &mut ContactWorkspace::default(),
                with_fields,
            )
            .unwrap();
            assert_eq!((counts[i], direct.len()), (2, 2));
            for (k, d) in direct.into_iter().enumerate() {
                // SAFETY: 成功的调用写了每个车轮那么多个斑和观测。
                let (p, o) = unsafe {
                    (
                        patches.as_ptr().add(i * CAPACITY + k).read(),
                        observations.as_ptr().add(i * CAPACITY + k).read(),
                    )
                };
                assert_eq!(bits(&p), bits(&plain.patches[i][k]), "wheel {i}");
                assert_eq!(
                    o,
                    Observation {
                        peak_pressure: d.peak_pressure,
                        pressure_regions: d.pressure_regions,
                        contact_elements: d.contact_elements,
                        slip_elements: d.slip_elements,
                    }
                );
                assert!(o.peak_pressure > 0. && o.contact_elements >= o.slip_elements);
                expected_fields.extend(d.field.map(|field| Received {
                    wheel: i,
                    patch: k,
                    field,
                }));
            }
        }
        assert_eq!(received, expected_fields);
        assert_eq!(received.len(), if wanted.is_some() { 2 } else { 0 });
    }
}

#[test]
fn workspaces_that_share_a_cache_take_each_other_s_normal_solutions() {
    let [right, _] = wheels(profiles().2);
    const CAPACITY: usize = 4;
    // SAFETY: 各指针指向局部对象，或来自本接口的创建函数；长度相符。
    let (plain, shared, seen) = with_model(|model, workspace| unsafe {
        let cache = contact_rs_normal_cache_create(CAPACITY);
        let sharing = [(); 2].map(|()| contact_rs_workspace_create_sharing(1, cache));
        // 工作区各持一份克隆，句柄可以先释放。
        contact_rs_normal_cache_destroy(cache);
        let solve = |workspace: *mut Workspace| {
            let mut patches = Vec::<Patch>::with_capacity(CAPACITY);
            let mut count = 0;
            let status = contact_rs_solve(
                model,
                workspace,
                &right,
                1,
                patches.as_mut_ptr(),
                CAPACITY,
                &mut count,
                std::ptr::null_mut(),
                0,
            );
            assert_eq!(status, 0);
            patches.set_len(count);
            patches
        };
        let plain = solve(workspace);
        let shared = sharing.map(solve);
        // 每个共享工作区只解了这一次：第二个的法向解全部取自第一个留下的。
        let seen = sharing.map(|w| (*w).0.stats());
        for w in sharing {
            contact_rs_workspace_destroy(w);
        }
        (plain, shared, seen)
    });
    assert_eq!(plain.len(), 2);
    for patches in &shared {
        assert_eq!(patches.len(), 2);
        for (got, expected) in patches.iter().zip(&plain) {
            assert_eq!(bits(got), bits(expected));
        }
    }
    let [first, second] = seen;
    assert_eq!((first.normal_solves, first.normal_hits), (2, 0));
    assert_eq!((second.normal_solves, second.normal_hits), (0, 2));
}

#[test]
fn a_failure_comes_back_with_its_reason() {
    let [right, left] = wheels(profiles().2);
    let short = solve(&[left, right], 1);
    assert_eq!(short.status, 1);
    assert_eq!(short.error, "wheel 0: 2 loaded patches, room for 1");

    let sideless = Wheel { side: 2, ..right };
    let refused = solve(&[sideless], 4);
    assert_eq!(refused.status, 1);
    assert_eq!(
        refused.error,
        "wheel 0: side 2 is neither left (0) nor right (1)"
    );

    let mut error = [0; 12];
    // SAFETY: 点列为空，其余指针指向局部对象。
    let model = unsafe {
        contact_rs_model_create(
            &settings(),
            std::ptr::null(),
            0,
            std::ptr::null(),
            0,
            error.as_mut_ptr(),
            error.len(),
        )
    };
    assert!(model.is_null());
    // SAFETY: 写入的原因以零结尾。
    let reason = unsafe { CStr::from_ptr(error.as_ptr()) }.to_str().unwrap();
    assert_eq!(reason, "Rail profil");
}

/// 带观测的一次求解写出的全部内容：各车轮各斑的位模式和观测，以及接收函数依次收到的场。
#[derive(Debug, PartialEq)]
struct Observed {
    patches: Vec<Vec<(Vec<u64>, Observation)>>,
    received: Vec<Received>,
}

/// `device` 为空时逐轮求解，否则在它上面成批求解。`wanted` 指明要哪些车轮的场。
fn observe(wheels: &[Wheel], wanted: &[u8], device: *mut Device) -> Observed {
    const CAPACITY: usize = 4;
    let mut patches = Vec::<Patch>::with_capacity(wheels.len() * CAPACITY);
    let mut observations = Vec::<Observation>::with_capacity(wheels.len() * CAPACITY);
    let mut counts = Vec::<usize>::with_capacity(wheels.len());
    let mut received = Vec::<Received>::new();
    let user = (&mut received as *mut Vec<Received>).cast();
    // SAFETY: 各指针指向上面的局部对象，长度相符；接收函数把 user 当作 `Vec<Received>`。
    let status = with_model(|model, workspace| unsafe {
        if device.is_null() {
            return contact_rs_solve_observed(
                model,
                workspace,
                wheels.as_ptr(),
                wheels.len(),
                patches.as_mut_ptr(),
                observations.as_mut_ptr(),
                CAPACITY,
                counts.as_mut_ptr(),
                wanted.as_ptr(),
                Some(receive),
                user,
                std::ptr::null_mut(),
                0,
            );
        }
        with_workspaces(workspace, wheels.len(), |workspaces| {
            contact_rs_solve_observed_on_device(
                model,
                device,
                workspaces,
                wheels.as_ptr(),
                wheels.len(),
                patches.as_mut_ptr(),
                observations.as_mut_ptr(),
                CAPACITY,
                counts.as_mut_ptr(),
                wanted.as_ptr(),
                Some(receive),
                user,
                std::ptr::null_mut(),
                0,
            )
        })
    });
    assert_eq!(status, 0);
    // SAFETY: 成功的调用写了每个车轮的斑数，以及各自那么多个斑和观测。
    let patches = unsafe {
        counts.set_len(wheels.len());
        counts
            .iter()
            .enumerate()
            .map(|(i, &count)| {
                (0..count)
                    .map(|k| {
                        let at = i * CAPACITY + k;
                        (
                            bits(&patches.as_ptr().add(at).read()),
                            observations.as_ptr().add(at).read(),
                        )
                    })
                    .collect()
            })
            .collect()
    };
    Observed { patches, received }
}

/// 成批的两个入口与逐轮的两个入口逐位相同：各斑、观测，以及接收函数收到的场和它们的次序。
/// 工作区比车轮多一个。设备确实收到了各斑的问题。
#[test]
fn the_batched_entries_return_the_bits_of_the_entries_wheel_by_wheel() {
    let wheels = wheels(profiles().2);
    let (device, problems) = host_device();
    let batched = solve_with(&wheels, 4, device);
    let one_by_one = solve(&wheels, 4);
    assert_eq!((batched.status, one_by_one.status), (0, 0));
    let pattern = |call: &Call| -> Vec<Vec<Vec<u64>>> {
        let wheel = |patches: &Vec<Patch>| patches.iter().map(bits).collect();
        call.patches.iter().map(wheel).collect()
    };
    assert_eq!(pattern(&batched), pattern(&one_by_one));
    assert!(problems.get() > 0, "各斑的问题交给了设备");

    for wanted in [[0, 1], [1, 1], [0, 0]] {
        let batched = observe(&wheels, &wanted, device);
        assert_eq!(batched, observe(&wheels, &wanted, std::ptr::null_mut()));
        assert_eq!(batched.patches.len(), 2);
    }

    let sideless = Wheel {
        side: 2,
        ..wheels[1]
    };
    let refused = solve_with(&[wheels[0], sideless], 4, device);
    assert_eq!(refused.status, 1);
    assert_eq!(
        refused.error,
        "wheel 1: side 2 is neither left (0) nor right (1)"
    );
    // SAFETY: 设备句柄来自 host_device，只释放这一次。
    unsafe { contact_rs_device_destroy(device) };
}

/// 没有带 CUDA 构建的库建不出设备，并说明原因。
#[cfg(not(feature = "cuda"))]
#[test]
fn a_library_without_cuda_makes_no_device() {
    let mut error = [0; 64];
    // SAFETY: error 可写 error.len() 个字节。
    let device = unsafe { contact_rs_device_create(error.as_mut_ptr(), error.len()) };
    assert!(device.is_null());
    // SAFETY: 写入的原因以零结尾。
    let reason = unsafe { CStr::from_ptr(error.as_ptr()) }.to_str().unwrap();
    assert_eq!(reason, "this library was built without CUDA");
}

/// 经 C 接口记下的调用，读回后由记录重建的模型重放，与当时返回的各斑逐位相同。每次调用的工作量
/// 从清零算起：同一工作区再解同一车轮，法向解取自缓存。成批的调用连同它的各工作区和设备一起记，
/// 不给工作区和设备的只记输入。
#[test]
fn calls_recorded_through_the_c_interface_replay_to_the_bits_returned() {
    let (rail, wheel, origin) = profiles();
    let wheels = wheels(origin);
    let path = std::env::temp_dir().join(format!("contact_rs_c_record_{}.txt", std::process::id()));
    let name = CString::new(path.to_str().unwrap()).unwrap();
    let kind = |text: &str| CString::new(text).unwrap();
    let mut error = [0; 200];
    let mut returned: Vec<Vec<Vec<u64>>> = Vec::new();
    // SAFETY: 各指针指向上面的局部对象或由本接口建立的句柄，长度相符；句柄各释放一次。
    unsafe {
        let create = |name: &CString, fraction: f64, error: &mut [c_char; 200]| {
            contact_rs_record_create(
                name.as_ptr(),
                &settings(),
                fraction,
                0.55,
                rail.as_ptr().cast(),
                rail.len(),
                wheel.as_ptr().cast(),
                wheel.len(),
                6,
                144,
                1,
                error.as_mut_ptr(),
                error.len(),
            )
        };
        let record = create(&name, 0.4, &mut error);
        assert!(!record.is_null());
        let model = contact_rs_model_create_with_exponential_patch_friction(
            &settings(),
            0.4,
            0.55,
            rail.as_ptr().cast(),
            rail.len(),
            wheel.as_ptr().cast(),
            wheel.len(),
            error.as_mut_ptr(),
            error.len(),
        );
        let workspace = contact_rs_workspace_create();
        let (device, _) = host_device();
        let mut patches = [Patch::default(); 8];
        let mut counts = [0; 2];
        let mut keep = |patches: &[Patch], counts: &[usize]| {
            for (i, &count) in counts.iter().enumerate() {
                returned.push(patches[4 * i..4 * i + count].iter().map(bits).collect());
            }
        };
        for wheel in [&wheels[0], &wheels[0], &wheels[1]] {
            contact_rs_work_clear(&workspace, 1, std::ptr::null_mut());
            let status = contact_rs_solve(
                model,
                workspace,
                wheel,
                1,
                patches.as_mut_ptr(),
                4,
                counts.as_mut_ptr(),
                error.as_mut_ptr(),
                error.len(),
            );
            let appended = contact_rs_record_append(
                record,
                kind("loads").as_ptr(),
                wheel,
                1,
                &workspace,
                1,
                std::ptr::null(),
                error.as_mut_ptr(),
                error.len(),
            );
            assert_eq!((status, appended), (0, 0));
            keep(&patches, &counts[..1]);
        }
        with_workspaces(workspace, 2, |workspaces| {
            contact_rs_work_clear(workspaces, 2, device);
            let status = contact_rs_solve_on_device(
                model,
                device,
                workspaces,
                wheels.as_ptr(),
                2,
                patches.as_mut_ptr(),
                4,
                counts.as_mut_ptr(),
                error.as_mut_ptr(),
                error.len(),
            );
            let appended = contact_rs_record_append(
                record,
                kind("batch").as_ptr(),
                wheels.as_ptr(),
                2,
                workspaces,
                2,
                device,
                error.as_mut_ptr(),
                error.len(),
            );
            assert_eq!((status, appended), (0, 0));
        });
        keep(&patches, &counts);
        // 同样两个车轮只记输入：重放出的仍是上面返回的斑。
        let appended = contact_rs_record_append(
            record,
            kind("fields:3:left").as_ptr(),
            wheels.as_ptr(),
            2,
            std::ptr::null(),
            0,
            std::ptr::null(),
            error.as_mut_ptr(),
            error.len(),
        );
        assert_eq!(appended, 0);
        keep(&patches, &counts);
        // 类别是一个词。
        let refused = contact_rs_record_append(
            record,
            kind("two words").as_ptr(),
            wheels.as_ptr(),
            1,
            &workspace,
            1,
            std::ptr::null(),
            error.as_mut_ptr(),
            error.len(),
        );
        assert_eq!(refused, 1);
        assert!(!CStr::from_ptr(error.as_ptr()).to_bytes().is_empty());
        assert_eq!(
            contact_rs_record_finish(record, error.as_mut_ptr(), error.len()),
            0
        );
        drop(Box::from_raw(device));
        contact_rs_workspace_destroy(workspace);
        contact_rs_model_destroy(model);

        // 建不了文件时带回原因。
        let nowhere = CString::new(path.join("nowhere").to_str().unwrap()).unwrap();
        error[0] = 0;
        assert!(create(&nowhere, 0.4, &mut error).is_null());
        assert!(!CStr::from_ptr(error.as_ptr()).to_bytes().is_empty());
    }

    let (header, calls) = read_record(&path).unwrap();
    assert_eq!(header.friction_law, Some([0.4, 0.55]));
    assert_eq!(
        (
            header.grid_capacity,
            header.normal_solution_capacity,
            header.loads_on_device
        ),
        (6, 144, true)
    );
    let kinds: Vec<_> = calls
        .iter()
        .map(|c| (c.kind.as_str(), c.route, c.wheels.len()))
        .collect();
    assert_eq!(
        kinds,
        [
            ("loads", Route::Host, 1),
            ("loads", Route::Host, 1),
            ("loads", Route::Host, 1),
            ("batch", Route::Device, 2),
            ("fields:3:left", Route::InputsOnly, 2)
        ]
    );
    assert_eq!(calls[4].work, Default::default());
    let model = header.model().unwrap();
    let replayed: Vec<Vec<Vec<u64>>> = calls
        .iter()
        .flat_map(|call| &call.wheels)
        .map(|wheel| {
            solve_at_markers(&model, wheel, &mut ContactWorkspace::default())
                .unwrap()
                .iter()
                .map(|p| bits(&patch(p)))
                .collect()
        })
        .collect();
    assert!(returned.iter().all(|wheel| !wheel.is_empty()));
    assert_eq!(replayed, returned);

    let work = |i: usize| calls[i].work.workspace;
    assert!(work(0).normal_solves > 0 && work(0).normal_hits == 0);
    assert_eq!(
        (work(1).normal_solves, work(1).normal_hits),
        (0, work(0).normal_solves)
    );
    assert_eq!(work(1).tangential_solves, work(0).tangential_solves);
    // 在主机上求解的批设备接下了全部问题，它自己不计数。
    assert!(work(3).device_normal_offers > 0);
    assert_eq!(work(3).device_normal_solved, work(3).device_normal_offers);
    assert_eq!(
        work(3).device_tangential_solved,
        work(3).device_tangential_offers
    );
    assert_eq!(calls[3].work.device, Default::default());

    // 比例为 1 就是常数摩擦，记录里也这样写。
    let mut error = [0; 200];
    // SAFETY: 同上。
    unsafe {
        let record = contact_rs_record_create(
            name.as_ptr(),
            &settings(),
            1.,
            0.55,
            rail.as_ptr().cast(),
            rail.len(),
            wheel.as_ptr().cast(),
            wheel.len(),
            2,
            0,
            0,
            error.as_mut_ptr(),
            error.len(),
        );
        assert_eq!(
            contact_rs_record_finish(record, error.as_mut_ptr(), error.len()),
            0
        );
    }
    let (header, calls) = read_record(&path).unwrap();
    assert!(header.friction_law.is_none() && !header.loads_on_device && calls.is_empty());
    std::fs::remove_file(&path).unwrap();
}

/// 带 CUDA 的库经 C 接口在设备上求解：力与主机的解相差不到万分之一，接触系和蠕滑率不变；带观测
/// 与不带观测逐位相同。要有 GPU。
#[cfg(feature = "cuda")]
#[test]
fn the_cuda_device_solves_through_the_c_interface() {
    let wheels = wheels(profiles().2);
    let mut error = [0; 200];
    // SAFETY: error 可写 error.len() 个字节。
    let device = unsafe { contact_rs_device_create(error.as_mut_ptr(), error.len()) };
    assert!(!device.is_null());
    let on_device = solve_with(&wheels, 4, device);
    let on_host = solve(&wheels, 4);
    assert_eq!((on_device.status, on_host.status), (0, 0));
    let mut differing = 0;
    for (device, host) in on_device.patches.iter().zip(&on_host.patches) {
        assert_eq!(device.len(), host.len());
        for (d, h) in device.iter().zip(host) {
            let norm = |v: [f64; 3]| v.iter().map(|x| x * x).sum::<f64>().sqrt();
            let apart = |a: [f64; 3], b: [f64; 3]| norm([a[0] - b[0], a[1] - b[1], a[2] - b[2]]);
            assert!(apart(d.force, h.force) <= 1e-4 * norm(h.force));
            assert!(apart(d.moment, h.moment) <= 1e-4 * norm(h.force) * 1e-3);
            assert_eq!(
                (d.point, d.rotation, d.creepage),
                (h.point, h.rotation, h.creepage)
            );
            differing += usize::from(bits(d) != bits(h));
        }
    }
    assert!(differing > 0, "至少有一个斑是设备求解的");
    // 设备数着它给出的解。
    // SAFETY: 设备句柄有效，没有别的调用在用它。
    let work = unsafe { (*device).0.work() };
    assert!(work.normal_solved > 0 && work.tangential_solved > 0);
    assert!(work.normal_iterations > 0 && work.tangential_iterations > 0);

    let observed = observe(&wheels, &[1, 1], device);
    for (seen, plain) in observed.patches.iter().zip(&on_device.patches) {
        let seen: Vec<_> = seen.iter().map(|(pattern, _)| pattern.clone()).collect();
        assert_eq!(seen, plain.iter().map(bits).collect::<Vec<_>>());
    }
    assert_eq!(observed.received.len(), 4);
    // SAFETY: 设备句柄来自 contact_rs_device_create，由建它的线程释放这一次。
    unsafe { contact_rs_device_destroy(device) };
}
