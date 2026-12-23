//! CONTACT-rs 的 C 接口（`include/contact_rs.h`）。这里只搬运参数，力学在主库的
//! `wheelrail::solve_at_markers` 和 `wheelrail::observe_at_markers`。
#![deny(unsafe_op_in_unsafe_fn)]

use contact_rs::module3::{ContactWorkspace, SharedNormalCache};
use contact_rs::profile::{from_points, Profile, ProfileKind, ProfileOptions};
use contact_rs::tangential::ElementState;
use contact_rs::wheelrail::marker::{Marker, RotMat, Vec3};
use contact_rs::wheelrail::{
    observe_at_markers, solve_at_markers, MarkerModel, MarkerPatch, MarkerSettings, Side,
    WheelMarkers,
};
use std::ffi::{c_char, c_void};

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
    // SAFETY: 调用方保证各指针与长度相符。
    let (s, rail, wheel) = unsafe {
        (
            &*settings,
            array(rail_points.cast::<[f64; 2]>(), rail_point_count),
            array(wheel_points.cast::<[f64; 2]>(), wheel_point_count),
        )
    };
    let profile = |points: &[[f64; 2]], kind| -> Result<Profile, String> {
        from_points(
            points.iter().map(|p| (p[0], p[1])).collect(),
            kind,
            &ProfileOptions::default(),
        )
        .map_err(|e| format!("{kind:?} profile: {e}"))
    };
    let model = (|| {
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
            profile(rail, ProfileKind::Rail)?,
            profile(wheel, ProfileKind::Wheel)?,
        )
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
/// `model` 须来自 [`contact_rs_model_create`] 且尚未释放，或为空。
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
    Box::into_raw(Box::new(Workspace(
        ContactWorkspace::with_shared_normals(grid_capacity, cache),
    )))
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
    let solve = |i: usize, w: &Wheel| -> Result<(), String> {
        let found = solve_at_markers(model, &markers(w)?, work).map_err(|e| e.to_string())?;
        if found.len() > patch_capacity {
            return Err(format!(
                "{} loaded patches, room for {patch_capacity}",
                found.len()
            ));
        }
        for (k, p) in found.iter().enumerate() {
            // SAFETY: k < patch_capacity，调用方保证这一段可写。输出不必已赋值，只写不读。
            unsafe { patches.add(i * patch_capacity + k).write(patch(p)) };
        }
        // SAFETY: i < wheel_count，调用方保证可写。
        unsafe { patch_counts.add(i).write(found.len()) };
        Ok(())
    };
    // SAFETY: 调用方保证 error 可写 error_capacity 个字节。
    unsafe { each_wheel(wheels, solve, error, error_capacity) }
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
    let solve = |i: usize, w: &Wheel| -> Result<(), String> {
        // SAFETY: 不为空时，调用方保证它有 wheel_count 个字节。
        let sink =
            sink.filter(|_| !fields_wanted.is_null() && unsafe { *fields_wanted.add(i) } != 0);
        let found = observe_at_markers(model, &markers(w)?, work, sink.is_some())
            .map_err(|e| e.to_string())?;
        if found.len() > patch_capacity {
            return Err(format!(
                "{} loaded patches, room for {patch_capacity}",
                found.len()
            ));
        }
        for (k, o) in found.iter().enumerate() {
            let observation = Observation {
                peak_pressure: o.peak_pressure,
                pressure_regions: o.pressure_regions,
                contact_elements: o.contact_elements,
                slip_elements: o.slip_elements,
            };
            // SAFETY: k < patch_capacity，调用方保证这两段可写。输出不必已赋值，只写不读。
            unsafe {
                patches.add(i * patch_capacity + k).write(patch(&o.patch));
                observations.add(i * patch_capacity + k).write(observation);
            }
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
        // SAFETY: i < wheel_count，调用方保证可写。
        unsafe { patch_counts.add(i).write(found.len()) };
        Ok(())
    };
    // SAFETY: 调用方保证 error 可写 error_capacity 个字节。
    unsafe { each_wheel(wheels, solve, error, error_capacity) }
}

/// 逐轮求解，第一个失败的车轮连同原因写入调用方的缓冲区。
///
/// # Safety
/// 同 [`report`]。
unsafe fn each_wheel(
    wheels: &[Wheel],
    mut solve: impl FnMut(usize, &Wheel) -> Result<(), String>,
    error: *mut c_char,
    error_capacity: usize,
) -> i32 {
    for (i, w) in wheels.iter().enumerate() {
        if let Err(message) = solve(i, w) {
            // SAFETY: 由调用方保证。
            unsafe { report(&format!("wheel {i}: {message}"), error, error_capacity) };
            return 1;
        }
    }
    0
}

#[cfg(test)]
mod tests;
