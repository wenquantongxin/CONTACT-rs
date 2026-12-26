//! CONTACT-rs 的 C 接口（`include/contact_rs.h`）。这里只搬运参数，力学在主库的
//! `wheelrail::solve_at_markers`、`wheelrail::observe_at_markers` 和它们成批的两个入口。批设备
//! 随特性 `cuda` 取自 `contact-rs-cuda`。
#![deny(unsafe_op_in_unsafe_fn)]

use contact_rs::module3::{BatchDevice, ContactWorkspace, SharedNormalCache};
use contact_rs::tangential::ElementState;
use contact_rs::wheelrail::marker::{Marker, RotMat, Vec3};
use contact_rs::wheelrail::{
    marker_profiles, observe_at_markers, observe_wheels_in_batches, solve_at_markers,
    solve_wheels_in_batches, CallWork, MarkerModel, MarkerObservation, MarkerPatch, MarkerSettings,
    RecordHeader, RecordedCall, Route, Side, SolveRecorder, WheelMarkers,
};
use std::ffi::{c_char, c_void, CStr};
use std::path::Path;

/// `contact_rs_settings`。
#[repr(C)]
#[derive(Clone, Copy)]
pub struct Settings {
    pub nominal_radius: f64,
    pub youngs_modulus: f64,
    pub poisson_ratio: f64,
    pub friction_coefficient: f64,
    pub longitudinal_step: f64,
    pub lateral_step: f64,
    pub tolerance: f64,
    pub inner_iteration_limit: usize,
    pub outer_iteration_limit: usize,
    pub element_limit: usize,
}

/// `contact_rs_wheel`。
#[repr(C)]
#[derive(Clone, Copy)]
pub struct Wheel {
    pub side: i32,
    pub rail_origin: [f64; 3],
    pub rail_rotation: [f64; 9],
    pub wheel_origin: [f64; 3],
    pub wheel_rotation: [f64; 9],
    pub wheel_velocity: [f64; 3],
    pub wheel_angular_velocity: [f64; 3],
}

/// `contact_rs_patch`。
#[repr(C)]
#[derive(Clone, Copy, Debug, Default, PartialEq)]
pub struct Patch {
    pub point: [f64; 3],
    pub force: [f64; 3],
    pub moment: [f64; 3],
    pub rotation: [f64; 9],
    pub creepage: [f64; 3],
    pub speed: f64,
    pub step: [f64; 2],
}

/// `contact_rs_observation`。
#[repr(C)]
#[derive(Clone, Copy, Debug, Default, PartialEq)]
pub struct Observation {
    pub peak_pressure: f64,
    pub pressure_regions: usize,
    pub contact_elements: usize,
    pub slip_elements: usize,
}

/// `contact_rs_field`。各数组只在接收函数被调用期间有效。
#[repr(C)]
pub struct Field {
    pub wheel: usize,
    pub patch: usize,
    pub counts: [usize; 2],
    pub first: [f64; 2],
    pub pressure: *const f64,
    pub traction_x: *const f64,
    pub traction_y: *const f64,
    pub state: *const u8,
}

/// `contact_rs_field_sink`。
pub type FieldSink = Option<unsafe extern "C" fn(user: *mut c_void, field: *const Field)>;

/// `contact_rs_model`。
pub struct Model(MarkerModel);
/// `contact_rs_normal_cache`。
pub struct NormalCache(SharedNormalCache);
/// `contact_rs_workspace`。
pub struct Workspace(ContactWorkspace);
/// `contact_rs_device`。
pub struct Device(Box<dyn BatchDevice>);
/// `contact_rs_record`。
pub struct Record(SolveRecorder);

fn vector(v: [f64; 3]) -> Vec3 {
    Vec3::new(v[0], v[1], v[2])
}
fn marker(origin: [f64; 3], r: [f64; 9]) -> Marker {
    Marker::new(
        vector(origin),
        RotMat {
            columns: [
                vector([r[0], r[1], r[2]]),
                vector([r[3], r[4], r[5]]),
                vector([r[6], r[7], r[8]]),
            ],
        },
    )
}
fn components(v: Vec3) -> [f64; 3] {
    [v.x, v.y, v.z]
}
fn markers(w: &Wheel) -> Result<WheelMarkers, String> {
    Ok(WheelMarkers {
        side: match w.side {
            0 => Side::Left,
            1 => Side::Right,
            other => return Err(format!("side {other} is neither left (0) nor right (1)")),
        },
        rail: marker(w.rail_origin, w.rail_rotation),
        wheel: marker(w.wheel_origin, w.wheel_rotation),
        velocity: vector(w.wheel_velocity),
        angular_velocity: vector(w.wheel_angular_velocity),
    })
}
fn marker_settings(s: &Settings) -> MarkerSettings {
    MarkerSettings {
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
    }
}
fn patch(p: &MarkerPatch) -> Patch {
    let [x, y, z] = p.frame.rotation.columns.map(components);
    Patch {
        point: components(p.frame.origin),
        force: components(p.force),
        moment: components(p.moment),
        rotation: [x[0], x[1], x[2], y[0], y[1], y[2], z[0], z[1], z[2]],
        creepage: p.creepage,
        speed: p.speed,
        step: p.step,
    }
}

/// C 的数组。空数组的指针可以为空。
///
/// # Safety
/// `count` 不为零时，`data` 须指向 `count` 个对象，在 `'a` 内有效且不被改写。
unsafe fn array<'a, T>(data: *const T, count: usize) -> &'a [T] {
    if count == 0 {
        return &[];
    }
    // SAFETY: 由调用方保证。
    unsafe { std::slice::from_raw_parts(data, count) }
}

/// 把失败原因写入调用方的缓冲区，在字符边界截断并以零结尾。
///
/// # Safety
/// `capacity` 不为零时，`buffer` 须指向至少 `capacity` 个可写字节。
unsafe fn report(message: &str, buffer: *mut c_char, capacity: usize) {
    if capacity == 0 {
        return;
    }
    let mut length = message.len().min(capacity - 1);
    while !message.is_char_boundary(length) {
        length -= 1;
    }
    // SAFETY: length < capacity，调用方保证缓冲区可写。
    unsafe {
        std::ptr::copy_nonoverlapping(message.as_ptr(), buffer.cast::<u8>(), length);
        *buffer.add(length) = 0;
    }
}

/// # Safety
/// 指针须指向头文件所述的对象：`settings` 一个设置，两组点列各 `2 * point_count` 个数，
/// `error` 至少 `error_capacity` 个可写字节。
#[no_mangle]
pub unsafe extern "C" fn contact_rs_model_create(
    settings: *const Settings,
    rail_points: *const f64,
    rail_point_count: usize,
    wheel_points: *const f64,
    wheel_point_count: usize,
    error: *mut c_char,
    error_capacity: usize,
) -> *mut Model {
    // SAFETY: 同一组指针原样交出，调用方已保证。比例取 1 就是常数摩擦。
    unsafe {
        contact_rs_model_create_with_exponential_patch_friction(
            settings,
            1.,
            0.,
            rail_points,
            rail_point_count,
            wheel_points,
            wheel_point_count,
            error,
            error_capacity,
        )
    }
}

/// # Safety
/// 同 [`contact_rs_model_create`]。
#[no_mangle]
#[allow(clippy::too_many_arguments)]
pub unsafe extern "C" fn contact_rs_model_create_with_exponential_patch_friction(
    settings: *const Settings,
    limiting_fraction: f64,
    decay_seconds_per_meter: f64,
    rail_points: *const f64,
    rail_point_count: usize,
    wheel_points: *const f64,
    wheel_point_count: usize,
    error: *mut c_char,
    error_capacity: usize,
) -> *mut Model {
    // SAFETY: 调用方保证各指针与长度相符。
    let (s, rail, wheel) = unsafe {
        (
            &*settings,
            array(rail_points.cast::<[f64; 2]>(), rail_point_count),
            array(wheel_points.cast::<[f64; 2]>(), wheel_point_count),
        )
    };
    let model = (|| {
        let [rail, wheel] =
            marker_profiles(rail, wheel).map_err(|(kind, e)| format!("{kind:?} profile: {e}"))?;
        MarkerModel::new(&marker_settings(s), rail, wheel)
            .and_then(|m| {
                m.with_exponential_patch_friction(limiting_fraction, decay_seconds_per_meter)
            })
            .map_err(|e| e.to_string())
    })();
    match model {
        Ok(model) => Box::into_raw(Box::new(Model(model))),
        Err(message) => {
            // SAFETY: 调用方保证 error 可写 error_capacity 个字节。
            unsafe { report(&message, error, error_capacity) };
            std::ptr::null_mut()
        }
    }
}

/// # Safety
/// `model` 须来自 [`contact_rs_model_create`] 或
/// [`contact_rs_model_create_with_exponential_patch_friction`] 且尚未释放，或为空。
#[no_mangle]
pub unsafe extern "C" fn contact_rs_model_destroy(model: *mut Model) {
    if !model.is_null() {
        // SAFETY: 调用方保证指针来自 Box::into_raw 且只释放一次。
        drop(unsafe { Box::from_raw(model) });
    }
}

#[no_mangle]
pub extern "C" fn contact_rs_normal_cache_create(capacity: usize) -> *mut NormalCache {
    Box::into_raw(Box::new(NormalCache(SharedNormalCache::new(capacity))))
}

/// # Safety
/// `cache` 须来自 [`contact_rs_normal_cache_create`] 且尚未释放，或为空。
#[no_mangle]
pub unsafe extern "C" fn contact_rs_normal_cache_destroy(cache: *mut NormalCache) {
    if !cache.is_null() {
        // SAFETY: 调用方保证指针来自 Box::into_raw 且只释放一次。
        drop(unsafe { Box::from_raw(cache) });
    }
}

#[no_mangle]
pub extern "C" fn contact_rs_workspace_create() -> *mut Workspace {
    Box::into_raw(Box::new(Workspace(ContactWorkspace::default())))
}

/// 工作区取走缓存的一份克隆，此后不再依赖这个句柄。
///
/// # Safety
/// `cache` 须来自 [`contact_rs_normal_cache_create`] 且尚未释放。
#[no_mangle]
pub unsafe extern "C" fn contact_rs_workspace_create_sharing(
    grid_capacity: usize,
    cache: *const NormalCache,
) -> *mut Workspace {
    // SAFETY: 调用方保证缓存有效。
    let cache = unsafe { (*cache).0.clone() };
    Box::into_raw(Box::new(Workspace(ContactWorkspace::with_shared_normals(
        grid_capacity,
        cache,
    ))))
}

/// # Safety
/// `workspace` 须来自 [`contact_rs_workspace_create`] 或 [`contact_rs_workspace_create_sharing`]
/// 且尚未释放，或为空。
#[no_mangle]
pub unsafe extern "C" fn contact_rs_workspace_destroy(workspace: *mut Workspace) {
    if !workspace.is_null() {
        // SAFETY: 调用方保证指针来自 Box::into_raw 且只释放一次。
        drop(unsafe { Box::from_raw(workspace) });
    }
}

#[cfg(feature = "cuda")]
fn device() -> Result<Box<dyn BatchDevice>, String> {
    Ok(Box::new(contact_rs_cuda::CudaDevice::new()?))
}
#[cfg(not(feature = "cuda"))]
fn device() -> Result<Box<dyn BatchDevice>, String> {
    Err("this library was built without CUDA".into())
}

/// # Safety
/// `error` 至少 `error_capacity` 个可写字节。
#[no_mangle]
pub unsafe extern "C" fn contact_rs_device_create(
    error: *mut c_char,
    error_capacity: usize,
) -> *mut Device {
    match device() {
        Ok(device) => Box::into_raw(Box::new(Device(device))),
        Err(message) => {
            // SAFETY: 由调用方保证。
            unsafe { report(&message, error, error_capacity) };
            std::ptr::null_mut()
        }
    }
}

/// # Safety
/// `device` 须来自 [`contact_rs_device_create`] 且尚未释放，或为空；由建它的线程释放。
#[no_mangle]
pub unsafe extern "C" fn contact_rs_device_destroy(device: *mut Device) {
    if !device.is_null() {
        // SAFETY: 调用方保证指针来自 Box::into_raw 且只释放一次。
        drop(unsafe { Box::from_raw(device) });
    }
}

/// # Safety
/// 指针须指向头文件所述的对象：`wheels` 有 `wheel_count` 个；`patch_counts` 可写 `wheel_count` 个，
/// `patches` 可写 `wheel_count * patch_capacity` 个，两者不必已赋值；`error` 至少 `error_capacity`
/// 个可写字节。同一工作区不得同时用于两次调用。
#[no_mangle]
#[allow(clippy::too_many_arguments)]
pub unsafe extern "C" fn contact_rs_solve(
    model: *const Model,
    workspace: *mut Workspace,
    wheels: *const Wheel,
    wheel_count: usize,
    patches: *mut Patch,
    patch_capacity: usize,
    patch_counts: *mut usize,
    error: *mut c_char,
    error_capacity: usize,
) -> i32 {
    // SAFETY: 调用方保证各指针与长度相符，工作区由本次调用独占。
    let (model, work, wheels) =
        unsafe { (&(*model).0, &mut (*workspace).0, array(wheels, wheel_count)) };
    let solve = |i: usize| -> Result<(), String> {
        let found =
            solve_at_markers(model, &markers(&wheels[i])?, work).map_err(|e| e.to_string())?;
        // SAFETY: i < wheel_count，调用方保证这个车轮的输出可写。
        unsafe { write_patches(i, found.iter(), patches, patch_capacity, patch_counts) }
    };
    // SAFETY: 调用方保证 error 可写 error_capacity 个字节。
    unsafe { each_wheel(wheel_count, solve, error, error_capacity) }
}

/// # Safety
/// 同 [`contact_rs_solve`]。另外 `observations` 可写 `wheel_count * patch_capacity` 个，不必已赋值；
/// `fields_wanted` 为空，或指向 `wheel_count` 个字节；`sink` 为空，或可用 `user` 调用，且不得经本
/// 函数展开。
#[no_mangle]
#[allow(clippy::too_many_arguments)]
pub unsafe extern "C" fn contact_rs_solve_observed(
    model: *const Model,
    workspace: *mut Workspace,
    wheels: *const Wheel,
    wheel_count: usize,
    patches: *mut Patch,
    observations: *mut Observation,
    patch_capacity: usize,
    patch_counts: *mut usize,
    fields_wanted: *const u8,
    sink: FieldSink,
    user: *mut c_void,
    error: *mut c_char,
    error_capacity: usize,
) -> i32 {
    // SAFETY: 调用方保证各指针与长度相符，工作区由本次调用独占。
    let (model, work, wheels) =
        unsafe { (&(*model).0, &mut (*workspace).0, array(wheels, wheel_count)) };
    let solve = |i: usize| -> Result<(), String> {
        // SAFETY: fields_wanted 不为空时，调用方保证它有 wheel_count 个字节。
        let sink = unsafe { sink_of(i, fields_wanted, sink) };
        let found = observe_at_markers(model, &markers(&wheels[i])?, work, sink.is_some())
            .map_err(|e| e.to_string())?;
        // SAFETY: i < wheel_count，调用方保证这个车轮的输出可写、接收函数可用 user 调用。
        unsafe {
            write_observations(
                i,
                &found,
                patches,
                observations,
                patch_capacity,
                patch_counts,
                sink,
                user,
            )
        }
    };
    // SAFETY: 调用方保证 error 可写 error_capacity 个字节。
    unsafe { each_wheel(wheel_count, solve, error, error_capacity) }
}

/// # Safety
/// 同 [`contact_rs_solve`]。`device` 须来自 [`contact_rs_device_create`] 且尚未释放，由建它的线程
/// 调用；`workspaces` 指向 `wheel_count` 个互不相同的工作区，都由本次调用独占。
#[no_mangle]
#[allow(clippy::too_many_arguments)]
pub unsafe extern "C" fn contact_rs_solve_on_device(
    model: *const Model,
    device: *mut Device,
    workspaces: *const *mut Workspace,
    wheels: *const Wheel,
    wheel_count: usize,
    patches: *mut Patch,
    patch_capacity: usize,
    patch_counts: *mut usize,
    error: *mut c_char,
    error_capacity: usize,
) -> i32 {
    // SAFETY: 调用方保证各指针与长度相符，设备和各工作区由本次调用独占。
    let (model, device, wheels, mut works) = unsafe {
        (
            &(*model).0,
            &mut *(*device).0,
            array(wheels, wheel_count),
            borrowed(workspaces, wheel_count),
        )
    };
    let mut tasks = Vec::with_capacity(wheel_count);
    let convert = |i: usize| markers(&wheels[i]).map(|task| tasks.push(task));
    // SAFETY: 调用方保证 error 可写 error_capacity 个字节。
    if unsafe { each_wheel(wheel_count, convert, error, error_capacity) } != 0 {
        return 1;
    }
    let solved = solve_wheels_in_batches(model, &tasks, &mut works, device);
    let write = |i: usize| -> Result<(), String> {
        let found = solved[i].as_ref().map_err(|e| e.to_string())?;
        // SAFETY: i < wheel_count，调用方保证这个车轮的输出可写。
        unsafe { write_patches(i, found.iter(), patches, patch_capacity, patch_counts) }
    };
    // SAFETY: 同上。
    unsafe { each_wheel(wheel_count, write, error, error_capacity) }
}

/// # Safety
/// 同 [`contact_rs_solve_observed`] 和 [`contact_rs_solve_on_device`]。
#[no_mangle]
#[allow(clippy::too_many_arguments)]
pub unsafe extern "C" fn contact_rs_solve_observed_on_device(
    model: *const Model,
    device: *mut Device,
    workspaces: *const *mut Workspace,
    wheels: *const Wheel,
    wheel_count: usize,
    patches: *mut Patch,
    observations: *mut Observation,
    patch_capacity: usize,
    patch_counts: *mut usize,
    fields_wanted: *const u8,
    sink: FieldSink,
    user: *mut c_void,
    error: *mut c_char,
    error_capacity: usize,
) -> i32 {
    // SAFETY: 调用方保证各指针与长度相符，设备和各工作区由本次调用独占。
    let (model, device, wheels, mut works) = unsafe {
        (
            &(*model).0,
            &mut *(*device).0,
            array(wheels, wheel_count),
            borrowed(workspaces, wheel_count),
        )
    };
    let mut tasks = Vec::with_capacity(wheel_count);
    let convert = |i: usize| markers(&wheels[i]).map(|task| tasks.push(task));
    // SAFETY: 调用方保证 error 可写 error_capacity 个字节。
    if unsafe { each_wheel(wheel_count, convert, error, error_capacity) } != 0 {
        return 1;
    }
    // SAFETY: fields_wanted 不为空时，调用方保证它有 wheel_count 个字节。
    let sinks: Vec<FieldSink> = (0..wheel_count)
        .map(|i| unsafe { sink_of(i, fields_wanted, sink) })
        .collect();
    let fields: Vec<bool> = sinks.iter().map(Option::is_some).collect();
    let solved = observe_wheels_in_batches(model, &tasks, &fields, &mut works, device);
    // 各车轮都已求完。在调用线程上按车轮、斑的次序交出。
    let write = |i: usize| -> Result<(), String> {
        let found = solved[i].as_ref().map_err(|e| e.to_string())?;
        // SAFETY: i < wheel_count，调用方保证这个车轮的输出可写、接收函数可用 user 调用。
        unsafe {
            write_observations(
                i,
                found,
                patches,
                observations,
                patch_capacity,
                patch_counts,
                sinks[i],
                user,
            )
        }
    };
    // SAFETY: 同上。
    unsafe { each_wheel(wheel_count, write, error, error_capacity) }
}

/// C 的字符串，须是 UTF-8。
///
/// # Safety
/// `text` 须指向以零结尾的字节串，在 `'a` 内有效且不被改写。
unsafe fn text<'a>(text: *const c_char) -> Result<&'a str, String> {
    // SAFETY: 由调用方保证。
    unsafe { CStr::from_ptr(text) }
        .to_str()
        .map_err(|_| "a string is not UTF-8".to_string())
}

/// 新建一份求解记录并写下头部：建立模型的输入同 [`contact_rs_model_create_with_exponential_patch_friction`]，
/// 另有原运行的两个容量和载荷是否交给设备。
///
/// # Safety
/// 同 [`contact_rs_model_create`]；`path` 是以零结尾的字节串。
#[no_mangle]
#[allow(clippy::too_many_arguments)]
pub unsafe extern "C" fn contact_rs_record_create(
    path: *const c_char,
    settings: *const Settings,
    limiting_fraction: f64,
    decay_seconds_per_meter: f64,
    rail_points: *const f64,
    rail_point_count: usize,
    wheel_points: *const f64,
    wheel_point_count: usize,
    grid_capacity: usize,
    normal_solution_capacity: usize,
    loads_on_device: i32,
    error: *mut c_char,
    error_capacity: usize,
) -> *mut Record {
    // SAFETY: 调用方保证各指针与长度相符。
    let (s, rail, wheel) = unsafe {
        (
            &*settings,
            array(rail_points.cast::<[f64; 2]>(), rail_point_count),
            array(wheel_points.cast::<[f64; 2]>(), wheel_point_count),
        )
    };
    let header = RecordHeader {
        settings: marker_settings(s),
        // 同模型：比例为 1 或衰减为零就是常数摩擦。
        friction_law: (limiting_fraction != 1. && decay_seconds_per_meter != 0.)
            .then_some([limiting_fraction, decay_seconds_per_meter]),
        rail: rail.to_vec(),
        wheel: wheel.to_vec(),
        grid_capacity,
        normal_solution_capacity,
        loads_on_device: loads_on_device != 0,
    };
    // SAFETY: 调用方保证 path 以零结尾。
    let record = unsafe { text(path) }.and_then(|path| {
        SolveRecorder::create(Path::new(path), &header).map_err(|e| e.to_string())
    });
    match record {
        Ok(record) => Box::into_raw(Box::new(Record(record))),
        Err(message) => {
            // SAFETY: 调用方保证 error 可写 error_capacity 个字节。
            unsafe { report(&message, error, error_capacity) };
            std::ptr::null_mut()
        }
    }
}

/// 清零这些工作区和设备的计数，在要记下的调用之前。
///
/// # Safety
/// `workspaces` 指向 `workspace_count` 个互不相同、未释放的工作区，都由本次调用独占；`device` 为空，
/// 或来自 [`contact_rs_device_create`] 且尚未释放，由建它的线程调用。
#[no_mangle]
pub unsafe extern "C" fn contact_rs_work_clear(
    workspaces: *const *mut Workspace,
    workspace_count: usize,
    device: *mut Device,
) {
    // SAFETY: 由调用方保证。
    for work in unsafe { borrowed(workspaces, workspace_count) } {
        work.reset_stats();
    }
    // SAFETY: 由调用方保证。
    if let Some(device) = unsafe { device.as_mut() } {
        device.0.reset_work();
    }
}

/// 往记录里追加一次调用：`kind` 是它的类别，各车轮是当时交去求解的，工作量取这些工作区和设备
/// 眼下的计数。给了设备的是成批交给设备的调用，没给的是主机上的；工作区和设备都不给时只记输入。
/// 可由多条线程对同一份记录同时调用。
///
/// # Safety
/// `record` 须来自 [`contact_rs_record_create`] 且尚未结束；`kind` 以零结尾；`wheels` 有
/// `wheel_count` 个；工作区与设备同 [`contact_rs_work_clear`]；`error` 至少 `error_capacity` 个
/// 可写字节。
#[no_mangle]
#[allow(clippy::too_many_arguments)]
pub unsafe extern "C" fn contact_rs_record_append(
    record: *const Record,
    kind: *const c_char,
    wheels: *const Wheel,
    wheel_count: usize,
    workspaces: *const *mut Workspace,
    workspace_count: usize,
    device: *const Device,
    error: *mut c_char,
    error_capacity: usize,
) -> i32 {
    // SAFETY: 调用方保证各指针与长度相符。
    let (record, wheels, works, device) = unsafe {
        (
            &(*record).0,
            array(wheels, wheel_count),
            borrowed(workspaces, workspace_count),
            device.as_ref(),
        )
    };
    let route = match device {
        Some(_) => Route::Device,
        None if works.is_empty() => Route::InputsOnly,
        None => Route::Host,
    };
    let work = CallWork::of(
        works.iter().map(|work| work.stats()),
        device.map(|device| device.0.work()).unwrap_or_default(),
    );
    let appended = (|| {
        let call = RecordedCall {
            // SAFETY: 调用方保证 kind 以零结尾。
            kind: unsafe { text(kind) }?.to_string(),
            route,
            wheels: wheels.iter().map(markers).collect::<Result<_, _>>()?,
            work,
        };
        record.append(&call).map_err(|e| e.to_string())
    })();
    match appended {
        Ok(()) => 0,
        Err(message) => {
            // SAFETY: 调用方保证 error 可写 error_capacity 个字节。
            unsafe { report(&message, error, error_capacity) };
            1
        }
    }
}

/// 写出缓冲的各行、关闭文件并释放记录。失败时记录同样已释放。
///
/// # Safety
/// `record` 须来自 [`contact_rs_record_create`] 且尚未结束，没有别的调用正在用它；`error` 至少
/// `error_capacity` 个可写字节。
#[no_mangle]
pub unsafe extern "C" fn contact_rs_record_finish(
    record: *mut Record,
    error: *mut c_char,
    error_capacity: usize,
) -> i32 {
    // SAFETY: 调用方保证指针来自 Box::into_raw 且只结束一次。
    match unsafe { Box::from_raw(record) }.0.finish() {
        Ok(()) => 0,
        Err(e) => {
            // SAFETY: 调用方保证 error 可写 error_capacity 个字节。
            unsafe { report(&e.to_string(), error, error_capacity) };
            1
        }
    }
}

/// 各车轮的工作区。
///
/// # Safety
/// `workspaces` 须指向 `count` 个互不相同的工作区句柄，在 `'a` 内都由调用方独占。
unsafe fn borrowed<'a>(
    workspaces: *const *mut Workspace,
    count: usize,
) -> Vec<&'a mut ContactWorkspace> {
    // SAFETY: 由调用方保证。
    unsafe { array(workspaces, count) }
        .iter()
        .map(|&workspace| unsafe { &mut (*workspace).0 })
        .collect()
}

/// 第 `i` 个车轮的场交给谁：调用方要它的场时是 `sink`，否则没有。
///
/// # Safety
/// `fields_wanted` 为空，或至少有 `i + 1` 个字节。
unsafe fn sink_of(i: usize, fields_wanted: *const u8, sink: FieldSink) -> FieldSink {
    // SAFETY: 由调用方保证。
    sink.filter(|_| !fields_wanted.is_null() && unsafe { *fields_wanted.add(i) } != 0)
}

/// 把一个车轮的各斑写到调用方给它留的位置。
///
/// # Safety
/// `patches` 自 `i * patch_capacity` 起可写 `patch_capacity` 个，`patch_counts` 的第 `i` 个可写。
/// 输出不必已赋值，只写不读。
unsafe fn write_patches<'a>(
    i: usize,
    found: impl ExactSizeIterator<Item = &'a MarkerPatch>,
    patches: *mut Patch,
    patch_capacity: usize,
    patch_counts: *mut usize,
) -> Result<(), String> {
    let count = found.len();
    if count > patch_capacity {
        return Err(format!("{count} loaded patches, room for {patch_capacity}"));
    }
    for (k, p) in found.enumerate() {
        // SAFETY: k < patch_capacity，由调用方保证可写。
        unsafe { patches.add(i * patch_capacity + k).write(patch(p)) };
    }
    // SAFETY: 由调用方保证。
    unsafe { patch_counts.add(i).write(count) };
    Ok(())
}

/// 同 [`write_patches`]，并在各斑旁边写它的观测；`sink` 不为空时把各斑的场依次交给它。
///
/// # Safety
/// 同 [`write_patches`]，`observations` 与 `patches` 同样可写；`sink` 可用 `user` 调用。
#[allow(clippy::too_many_arguments)]
unsafe fn write_observations(
    i: usize,
    found: &[MarkerObservation],
    patches: *mut Patch,
    observations: *mut Observation,
    patch_capacity: usize,
    patch_counts: *mut usize,
    sink: FieldSink,
    user: *mut c_void,
) -> Result<(), String> {
    let loads = found.iter().map(|o| &o.patch);
    // SAFETY: 由调用方保证。
    unsafe { write_patches(i, loads, patches, patch_capacity, patch_counts)? };
    for (k, o) in found.iter().enumerate() {
        let observation = Observation {
            peak_pressure: o.peak_pressure,
            pressure_regions: o.pressure_regions,
            contact_elements: o.contact_elements,
            slip_elements: o.slip_elements,
        };
        // SAFETY: 上面已核对 k < patch_capacity，由调用方保证可写。
        unsafe { observations.add(i * patch_capacity + k).write(observation) };
        if let (Some(sink), Some(f)) = (sink, &o.field) {
            let state: Vec<u8> = f
                .state
                .iter()
                .map(|s| match s {
                    ElementState::Exterior => 0,
                    ElementState::Adhesion => 1,
                    ElementState::Slip => 2,
                })
                .collect();
            let field = Field {
                wheel: i,
                patch: k,
                counts: [f.mx, f.my],
                first: f.first,
                pressure: f.pressure.as_ptr(),
                traction_x: f.traction_x.as_ptr(),
                traction_y: f.traction_y.as_ptr(),
                state: state.as_ptr(),
            };
            // SAFETY: 调用方保证接收函数可用 user 调用。各数组在它返回之前有效。
            unsafe { sink(user, &field) };
        }
    }
    Ok(())
}

/// 逐轮执行，第一个失败的车轮连同原因写入调用方的缓冲区。
///
/// # Safety
/// 同 [`report`]。
unsafe fn each_wheel(
    count: usize,
    mut step: impl FnMut(usize) -> Result<(), String>,
    error: *mut c_char,
    error_capacity: usize,
) -> i32 {
    for i in 0..count {
        if let Err(message) = step(i) {
            // SAFETY: 由调用方保证。
            unsafe { report(&format!("wheel {i}: {message}"), error, error_capacity) };
            return 1;
        }
    }
    0
}

#[cfg(test)]
mod tests;
