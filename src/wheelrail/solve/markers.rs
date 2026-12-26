//! 由轮轨型面标记和车轮的刚体运动求解一侧车轮，供多体程序逐轮调用。
//!
//! 输入输出用 SI 单位，在调用方的轨道系里表达：x 向前，y 向右，z 向下。标记的旋转矩阵把局部分量
//! 变到轨道系，速度是相对惯性空间的运动在轨道系里的分量。求解在以钢轨切向为 x 的局部轨道系里进行，
//! 钢轨在其中等截面，轮对系取在车轮型面标记上。搜索和逐斑求解与给定位姿的入口相同。左右镜像、
//! 作用侧、蠕滑率的符号和单位在这里换好。摩擦系数缺省是常数；只有本入口可改按整斑下降律逐斑取值。
use super::super::search::{search, SearchMode};
use super::{
    position::{solve_patch, PatchFriction, SolvedPatch},
    *,
};
use crate::module3::{in_batches, BatchDevice, ContactWorkspace};
use crate::profile::{from_points, ProfileError, ProfileKind, ProfileOptions};
use crate::tangential::ElementState;
use std::borrow::BorrowMut;

/// 一种轮轨配对的名义半径、材料、摩擦、网格与求解设置（SI）。
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct MarkerSettings {
    /// 车轮名义滚动半径（m）：车轮型面原点到车轴的距离。
    pub nominal_radius: f64,
    /// 两体的弹性模量（Pa）。
    pub youngs_modulus: f64,
    /// 两体的泊松比。
    pub poisson: f64,
    /// 摩擦系数。模型取整斑下降律时，是滑动速度为零时的摩擦系数，见
    /// [`MarkerModel::with_exponential_patch_friction`]。
    pub friction: f64,
    /// 潜在网格的纵向步长（m）。
    pub dx: f64,
    /// 潜在网格的横向步长（m）。
    pub ds: f64,
    /// 求解相对容差。
    pub eps: f64,
    /// 每次法向或切向求解的内迭代上限。
    pub maxgs: usize,
    /// 外层切向迭代上限。
    pub maxin: usize,
    /// 单斑潜在网格的单元上限。不小于 100 时起作用：网格达到上限，就把多于 10 格的方向的步长
    /// 加倍，直到少于上限。
    pub npot_max: usize,
}

/// 一种轮轨配对：型面、换成库内单位的设置和摩擦系数的取法。构造后不变，可供多个工作区同时使用。
#[derive(Clone, Debug)]
pub struct MarkerModel {
    rail: Profile,
    wheel: Profile,
    wheelset: WheelsetParams,
    search: SearchParams,
    params: Module1Params,
    friction: PatchFriction,
}

impl MarkerModel {
    /// 型面为处理后的右侧视图，由 [`crate::profile::from_points`] 或型面文件得到。
    pub fn new(
        settings: &MarkerSettings,
        rail: Profile,
        wheel: Profile,
    ) -> Result<Self, WheelRailError> {
        let s = settings;
        let params = Module1Params {
            shear_modulus: s.youngs_modulus / 1e6 / (2. * (1. + s.poisson)),
            poisson: s.poisson,
            fstat: s.friction,
            fkin: s.friction,
            maxgs: s.maxgs,
            maxin: s.maxin,
            // 本路径给定位姿，不做高度迭代，也不用几何阶段的滚动步长。
            maxnr: 1,
            maxout: 1,
            eps: s.eps,
            dqrel: 1.,
        };
        params.settings()?;
        let radius = 1000. * s.nominal_radius;
        if !(radius.is_finite() && radius > 0.) {
            return Err(WheelRailError::InvalidInput);
        }
        Ok(Self {
            rail,
            wheel,
            // 轮对系取在车轮型面标记上，车轮型面在其正下方一个名义半径处。
            wheelset: WheelsetParams {
                flange_back_dist: 0.,
                flange_back_pos: 0.,
                nominal_radius: radius,
            },
            search: SearchParams {
                dx: 1000. * s.dx,
                ds: 1000. * s.ds,
                npot_max: s.npot_max,
                ..Default::default()
            },
            params,
            friction: PatchFriction::Constant,
        })
    }

    /// 改取整斑的指数下降摩擦律：每个求解斑各取一个摩擦系数
    /// μ = μ₀·[(1 − A)·e^(−B·w) + A]，斑内各单元都用它。μ₀ 是 [`MarkerSettings::friction`]，A 是
    /// `limiting_fraction`（0 到 1），B 是 `decay_seconds_per_meter`（s/m，不小于零）。w 是该斑的
    /// 参考速度 [`MarkerPatch::speed`] 乘纵向、横向蠕滑率的模长（m/s）；自旋蠕滑率不计入，静止时
    /// w 为零。μ₀ 和按上式算出的 μ 小于 1e-6 时都取 1e-6，同常数摩擦的下限。A 为 1 或 B 为零
    /// 就是常数摩擦。
    pub fn with_exponential_patch_friction(
        mut self,
        limiting_fraction: f64,
        decay_seconds_per_meter: f64,
    ) -> Result<Self, WheelRailError> {
        let (a, b) = (limiting_fraction, decay_seconds_per_meter);
        if !((0. ..=1.).contains(&a) && b.is_finite() && b >= 0.) {
            return Err(WheelRailError::InvalidInput);
        }
        self.friction = if a == 1. || b == 0. {
            PatchFriction::Constant
        } else {
            PatchFriction::Exponential {
                limiting_fraction: a,
                decay_seconds_per_meter: b,
            }
        };
        Ok(self)
    }
}

/// 由钢轨和车轮进入型面处理之前的点列 (y, z)（m）得到两个型面，型面选项取缺省。失败时指出是
/// 哪一个型面。
pub fn marker_profiles(
    rail: &[[f64; 2]],
    wheel: &[[f64; 2]],
) -> Result<[Profile; 2], (ProfileKind, ProfileError)> {
    let profile = |points: &[[f64; 2]], kind| {
        from_points(
            points.iter().map(|p| (p[0], p[1])).collect(),
            kind,
            &ProfileOptions::default(),
        )
        .map_err(|error| (kind, error))
    };
    Ok([
        profile(rail, ProfileKind::Rail)?,
        profile(wheel, ProfileKind::Wheel)?,
    ])
}

/// 一侧车轮和它的钢轨在调用方轨道系里的位置与运动（SI）。钢轨静止。
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct WheelMarkers {
    /// 左轮或右轮。型面按侧别镜像，标记不镜像。
    pub side: Side,
    /// 钢轨型面标记：x 沿钢轨切向，y 向右，z 向下。
    pub rail: Marker,
    /// 车轮型面标记：原点在车轴上，y 沿车轴向右，姿态不含自转。
    pub wheel: Marker,
    /// 车轮型面标记原点的速度（m/s）。
    pub velocity: Vec3,
    /// 车轮的角速度，含自转（rad/s）。
    pub angular_velocity: Vec3,
}

/// 一个承载斑对车轮的作用，在调用方的轨道系里表达（SI）。
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct MarkerPatch {
    /// 力和力矩的参考点及接触系：x 沿钢轨切向，z 指向钢轨内部。
    pub frame: Marker,
    /// 钢轨对车轮的力（N）。
    pub force: Vec3,
    /// 钢轨对车轮、对参考点的力矩（N·m）。
    pub moment: Vec3,
    /// 接触系里车轮相对钢轨的纵向、横向蠕滑率和自旋蠕滑率（1/m）。静止时为零。
    pub creepage: [f64; 3],
    /// 蠕滑率的参考速度（m/s）。
    pub speed: f64,
    /// 实际的纵向、横向网格步长（m）。
    pub step: [f64; 2],
}

/// 一个承载斑在其网格上的场，在该斑的接触系 [`MarkerPatch::frame`] 里表达（SI）。单元下标为
/// `ix + mx * iy`，中心在 `first + (ix * step[0], iy * step[1])`，步长见 [`MarkerPatch::step`]。
/// 钢轨对车轮的单元力是 `(traction_x, traction_y, -pressure)` 乘单元面积。
#[derive(Clone, Debug, PartialEq)]
pub struct MarkerField {
    /// 纵向的单元数。
    pub mx: usize,
    /// 横向的单元数。
    pub my: usize,
    /// 首个单元中心在接触系里的纵向、横向坐标（m）。
    pub first: [f64; 2],
    /// 法向压力（Pa）。
    pub pressure: Vec<f64>,
    /// 车轮受到的纵向切向面力（Pa）。
    pub traction_x: Vec<f64>,
    /// 车轮受到的横向切向面力（Pa）。
    pub traction_y: Vec<f64>,
    /// 单元在接触区外、粘着或滑动。
    pub state: Vec<ElementState>,
}

/// 一个承载斑的作用，连同这次求解的观测量。
#[derive(Clone, Debug, PartialEq)]
pub struct MarkerObservation {
    /// 该斑对车轮的作用。
    pub patch: MarkerPatch,
    /// 法向压力的峰值（Pa）。
    pub peak_pressure: f64,
    /// 承压区的个数：压力为正的单元按边或角相邻连成的块数。
    pub pressure_regions: usize,
    /// 接触单元数。
    pub contact_elements: usize,
    /// 其中滑动的单元数。
    pub slip_elements: usize,
    /// 要求时给出的场。
    pub field: Option<MarkerField>,
}

/// 在给定的标记和运动下搜索并求解一侧车轮，返回各承载斑，不接触时为空。相同的输入在切向算法
/// 相同的任何工作区里给出逐位相同的结果。法向或切向迭代未达到容差时返回
/// [`WheelRailError::NotConverged`]。
pub fn solve_at_markers(
    model: &MarkerModel,
    wheel: &WheelMarkers,
    work: &mut ContactWorkspace,
) -> Result<Vec<MarkerPatch>, WheelRailError> {
    solve_patches(model, wheel, work, |patch, _| patch)
}

/// 一组车轮成批求解：各车轮照 [`solve_at_markers`] 求解，其中各斑的法向、切向问题成批交给
/// `device`，设备不接的仍在主机上求解。每个车轮用 `works` 里与它同序的工作区，`works` 可以比
/// 车轮多，各项可以是工作区，也可以是对工作区的可变引用；结果按车轮的次序给出。
pub fn solve_wheels_in_batches<W: BorrowMut<ContactWorkspace>>(
    model: &MarkerModel,
    wheels: &[WheelMarkers],
    works: &mut [W],
    device: &mut dyn BatchDevice,
) -> Vec<Result<Vec<MarkerPatch>, WheelRailError>> {
    in_batches(device, &mut works[..wheels.len()], |wheel, work| {
        solve_at_markers(model, &wheels[wheel], work)
    })
}

/// 同 [`solve_wheels_in_batches`]，各车轮照 [`observe_at_markers`] 求解；`fields` 逐轮指明是否
/// 连同它的场。
pub fn observe_wheels_in_batches<W: BorrowMut<ContactWorkspace>>(
    model: &MarkerModel,
    wheels: &[WheelMarkers],
    fields: &[bool],
    works: &mut [W],
    device: &mut dyn BatchDevice,
) -> Vec<Result<Vec<MarkerObservation>, WheelRailError>> {
    in_batches(device, &mut works[..wheels.len()], |wheel, work| {
        observe_at_markers(model, &wheels[wheel], work, fields[wheel])
    })
}

/// 同 [`solve_at_markers`]，并给出每个承载斑的观测量；`fields` 为真时连同它的场。各斑的作用与
/// [`solve_at_markers`] 逐位相同。
pub fn observe_at_markers(
    model: &MarkerModel,
    wheel: &WheelMarkers,
    work: &mut ContactWorkspace,
    fields: bool,
) -> Result<Vec<MarkerObservation>, WheelRailError> {
    solve_patches(model, wheel, work, |patch, solved| {
        let found = solved.grid.fields();
        MarkerObservation {
            patch,
            peak_pressure: 1e6 * found.pressure.iter().copied().fold(0., f64::max),
            pressure_regions: pressure_regions(found.pressure, found.grid.mx),
            contact_elements: solved.grid.counts.contact,
            slip_elements: solved.grid.counts.slip,
            field: fields.then(|| {
                // 求解在内部右侧视图里进行。左轮换回调用方的接触系：横向坐标 y 反号，网格行序倒置。
                let (mx, my) = (found.grid.mx, found.grid.my);
                let left = wheel.side == Side::Left;
                let rows = move |j: usize| {
                    let j = if left { my - 1 - j } else { j };
                    j * mx..(j + 1) * mx
                };
                let scaled = |values: &[f64], scale: f64| {
                    (0..my)
                        .flat_map(|j| values[rows(j)].iter().map(move |v| scale * v))
                        .collect()
                };
                let frame = solved.patch.frame;
                MarkerField {
                    mx,
                    my,
                    first: [0.001 * frame.xc1, 0.001 * frame.yc1],
                    pressure: scaled(found.pressure, 1e6),
                    // 求解给出车轮对钢轨的面力。
                    traction_x: scaled(found.px, -1e6),
                    traction_y: scaled(found.py, -1e6 * wheel.side.sign()),
                    state: (0..my)
                        .flat_map(|j| found.state[rows(j)].iter().copied())
                        .collect(),
                }
            }),
        }
    })
}

/// 压力为正的单元按边或角相邻连成的块数。
fn pressure_regions(pressure: &[f64], mx: usize) -> usize {
    let my = pressure.len() / mx;
    let mut seen = vec![false; pressure.len()];
    let mut stack = Vec::new();
    let mut regions = 0;
    for start in 0..pressure.len() {
        if seen[start] || pressure[start] <= 0. {
            continue;
        }
        regions += 1;
        seen[start] = true;
        stack.push(start);
        while let Some(k) = stack.pop() {
            let (x, y) = (k % mx, k / mx);
            for ny in y.saturating_sub(1)..(y + 2).min(my) {
                for nx in x.saturating_sub(1)..(x + 2).min(mx) {
                    let n = nx + mx * ny;
                    if !seen[n] && pressure[n] > 0. {
                        seen[n] = true;
                        stack.push(n);
                    }
                }
            }
        }
    }
    regions
}

/// 搜索并逐斑求解，把每个承载斑的作用连同它的求解结果交给 `record`。
fn solve_patches<T>(
    model: &MarkerModel,
    wheel: &WheelMarkers,
    work: &mut ContactWorkspace,
    mut record: impl FnMut(MarkerPatch, &SolvedPatch<'_>) -> T,
) -> Result<Vec<T>, WheelRailError> {
    let w = wheel;
    let finite = |v: &Vec3| v.x.is_finite() && v.y.is_finite() && v.z.is_finite();
    if ![w.rail, w.wheel]
        .iter()
        .flat_map(|m| m.rotation.columns.iter().chain([&m.origin]))
        .chain([&w.velocity, &w.angular_velocity])
        .all(finite)
    {
        return Err(WheelRailError::InvalidInput);
    }
    // 局部轨道系：x 沿钢轨切向，原点在过钢轨型面标记原点的切线上，与车轮型面标记同一纵向位置。
    // 钢轨型面于是落在局部原点，结果与调用方轨道系的原点无关。只是同一时刻的换基和换原点，
    // 不引入坐标系自身的运动。
    let tangent = w.rail.rotation.columns[0];
    let basis = RotMat::rz(tangent.y.atan2(tangent.x))
        * RotMat::ry((-tangent.z).atan2(tangent.x.hypot(tangent.y)));
    let rail = w.rail.origin * 1000.;
    let datum = w.wheel.origin * 1000.;
    let local = Marker::new(
        rail + basis.columns[0] * basis.columns[0].dot(datum - rail),
        basis,
    );
    let to_local = basis.transpose();
    let wheel_origin = local.point_to_local(datum);
    let rail_y = (to_local * w.rail.rotation).columns[1];
    let rail_roll = rail_y.z.atan2(rail_y.y);
    // 旋转对称的车轮只由车轴方向确定姿态。
    let axle = (to_local * w.wheel.rotation).columns[1];
    let roll = axle.z.atan2(axle.y);
    let yaw = (-axle.x).atan2(axle.y.hypot(axle.z));
    let velocity = to_local * (w.velocity * 1000.);
    let rates = (RotMat::rx(roll) * RotMat::rz(yaw)).transpose() * (to_local * w.angular_velocity);

    // 内部右侧视图：左轮对 xz 平面取镜像。
    let s = w.side.sign();
    let placement = Placement {
        rail_in_track: Marker::new(Vec3::default(), RotMat::rx(s * rail_roll)),
        wheel_in_wheelset: Marker::new(
            Vec3::new(0., 0., model.wheelset.nominal_radius),
            RotMat::IDENTITY,
        ),
        wheelset_in_track: Marker::new(
            Vec3::new(0., s * wheel_origin.y, wheel_origin.z),
            RotMat::rx(s * roll) * RotMat::rz(s * yaw),
        ),
    };
    let state = WheelsetState {
        vs: velocity.x,
        vy: velocity.y,
        vz: velocity.z,
        vroll: rates.x,
        vpitch: rates.y,
        vyaw: rates.z,
        ..Default::default()
    };
    // 逐斑求解只读侧别、型面、名义半径和求解设置。钢轨由标记直接放置，轨道尺寸不参与。
    let problem = WheelRailProblem {
        side: w.side,
        rail: &model.rail,
        wheel: &model.wheel,
        track: TrackParams {
            gauge_height: 0.,
            track_gauge: 0.,
            cant: 0.,
            rail_dy: 0.,
            rail_dz: 0.,
            rail_roll: 0.,
        },
        wheelset: model.wheelset,
        state,
        search: model.search,
        params: model.params,
    }
    .checked()?;
    let (found, _) = search(
        &placement,
        w.side,
        &model.rail,
        &model.wheel,
        model.wheelset.nominal_radius,
        &model.search,
        SearchMode::Position,
    )?;

    // 镜像回原侧：力和位置是极矢量，力矩是轴矢量。
    let polar = |v: Vec3| Vec3::new(v.x, s * v.y, v.z);
    let axial = |v: Vec3| Vec3::new(s * v.x, v.y, s * v.z);
    let mut patches = Vec::with_capacity(found.patches.len());
    for patch in found.patches {
        let solved = solve_patch(
            &problem,
            &state,
            &placement,
            patch,
            None,
            None,
            model.friction,
            work,
        )?;
        if !solved.grid.converged() {
            return Err(WheelRailError::NotConverged);
        }
        if solved.grid.counts.contact == 0 && solved.contact_forces[0] <= 0. {
            continue;
        }
        let reference = solved.patch.reference();
        let [x, y, z] = reference.rotation.columns;
        let [force, torque] = solved.wrench.map(|v| reference.rotation * v);
        let geometry = &solved.geom;
        let grid = solved.patch.frame;
        let patch = MarkerPatch {
            frame: Marker::new(
                local.point_to_global(polar(reference.origin)) * 0.001,
                basis
                    * RotMat {
                        columns: [polar(x), polar(y) * s, polar(z)],
                    },
            ),
            // 求解给出车轮对钢轨的作用，蠕滑率是钢轨相对车轮的。
            force: -(basis * polar(force)),
            moment: -(basis * axial(torque)) * 0.001,
            creepage: [-geometry.cksi, -geometry.ceta, -1000. * geometry.cphi],
            speed: 0.001 * geometry.veloc,
            step: [0.001 * grid.dx, 0.001 * grid.dy],
        };
        patches.push(record(patch, &solved));
    }
    Ok(patches)
}

#[cfg(test)]
mod tests {
    use super::pressure_regions;

    #[test]
    fn pressure_regions_join_along_edges_and_corners_only() {
        let count = |rows: &[&str]| {
            let mx = rows[0].len();
            let pressure: Vec<f64> = rows
                .iter()
                .flat_map(|row| row.bytes())
                .map(|c| match c {
                    b'#' => 1.,
                    b'-' => -1.,
                    _ => 0.,
                })
                .collect();
            pressure_regions(&pressure, mx)
        };
        assert_eq!(count(&["....", "...."]), 0);
        assert_eq!(count(&["##..", "##.."]), 1);
        // 只在角上相接也算一块。
        assert_eq!(count(&["#...", ".#..", "..##"]), 1);
        // 隔着一行或一列零压力就是两块；零压力和负压力的单元不连接。
        assert_eq!(count(&["##.#", "##.#"]), 2);
        assert_eq!(count(&["###", "...", "###"]), 2);
        assert_eq!(count(&["#-#", "#-#"]), 2);
        assert_eq!(count(&["#.#", ".#.", "#.#"]), 1);
        assert_eq!(count(&["#.#", "...", "#.#"]), 4);
    }
}
