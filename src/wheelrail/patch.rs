use super::{
    grid::{buffer, Axis, Grid},
    interpolate, GeometryError, Marker, PatchFrame, PatchGeometry, Placement, RotMat, Side, Vec3,
    WheelsetParams, WheelsetState,
};
use crate::{profile::Profile, spline::Spline2};

// m_spline_get.f90:535-665。先在原样条上选窗口，再变换整组多项式。
fn rail_heights(
    rail: &Spline2,
    mut pot_in_rail: Marker,
    axis: Axis,
) -> Result<Vec<f64>, GeometryError> {
    pot_in_rail.origin.x = 0.;
    let (ay, az) = rail.coefficients();
    let s = rail.s();
    let mut nearest = 0;
    let mut best = 1e10;
    for i in 0..s.len() {
        let dy = ay[i][0] - pot_in_rail.origin.y;
        let dz = az[i][0] - pot_in_rail.origin.z;
        let dist = (dy * dy + dz * dz).sqrt();
        if dist < best {
            nearest = i;
            best = dist;
        }
    }
    let yloc = |i: usize| {
        pot_in_rail
            .point_to_local(Vec3::new(0., ay[i][0], az[i][0]))
            .y
    };
    let sr = s[nearest] - yloc(nearest);
    let first = axis.first;
    let last = axis.at(axis.len - 1);
    let margin = (1.001 - 1.) * (last - first);
    let (low, high) = (first - margin, last + margin);
    let (mut i, mut j) = (nearest, nearest);
    while i > 0 && s[i] >= sr + low {
        i -= 1;
    }
    while j + 1 < s.len() && s[j] <= sr + high {
        j += 1;
    }
    while i > 0 && yloc(i) >= low {
        i -= 1;
    }
    while j + 1 < s.len() && yloc(j) <= high {
        j += 1;
    }
    let mut local = rail.trim(i, j)?;
    let inv = pot_in_rail.transpose();
    let axis_y = inv.rotation.columns[1];
    local.rotate_components((axis_y.z, axis_y.y), 0., 0.);
    local.translate(inv.origin.y, inv.origin.z);
    let mut z = buffer(axis.len)?;
    for iy in 0..axis.len {
        z.push(local.eval(local.s_at_y(axis.at(iy))?, None).z);
    }
    Ok(z)
}

// 搜索阶段保存的嵌入区边界与实际采样锚点（m_wr_undefdist.f90:273-365）。
#[derive(Clone, Debug)]
pub(super) struct SearchSampling {
    pub x_track: [f64; 2],
    pub y_track: [f64; 2],
    pub sp: [f64; 2],
    pub sw: f64,
}

// C10 用整个潜在区的四个边角代替搜索产生的嵌入区范围，采样锚点仍为 mpot 原点。
fn wheel_nodes(
    wheel: &Spline2,
    wheel_in_track: Marker,
    pot: Marker,
    grid: &Grid,
    radius: f64,
    sampling: Option<&SearchSampling>,
) -> Result<(Vec<Vec3>, usize), GeometryError> {
    let center = if sampling.is_some() {
        pot.to_local(wheel_in_track).origin
    } else {
        wheel_in_track.point_to_local(pot.origin)
    };
    let mut xmin = f64::INFINITY;
    let mut xmax = f64::NEG_INFINITY;
    let mut ymin = f64::INFINITY;
    let mut ymax = f64::NEG_INFINITY;
    let xe = grid.x.edges();
    let ye = grid.y.edges();
    for (i, x) in xe.into_iter().enumerate() {
        for (j, y) in ye.into_iter().enumerate() {
            let point = if let Some(b) = sampling {
                Vec3::new(
                    b.x_track[i],
                    b.y_track[j],
                    pot.origin.z + b.sp[j] * pot.rotation.columns[1].z,
                )
            } else {
                pot.point_to_global(Vec3::new(x, y, 0.))
            };
            let p = wheel_in_track.point_to_local(point);
            xmin = xmin.min(p.x);
            xmax = xmax.max(p.x);
            ymin = ymin.min(p.y);
            ymax = ymax.max(p.y);
        }
    }
    let (dx, ds) = (grid.x.step, grid.y.step);
    let sw_sta = wheel.s_at_y(ymin - 2. * ds)?;
    let sw_mid = match sampling {
        Some(b) => b.sw,
        None => wheel.s_at_y(center.y)?,
    };
    let sw_end = wheel.s_at_y(ymax + 2. * ds)?;
    let k1 = ((sw_sta - sw_mid) / ds).round();
    let k2 = ((sw_mid - sw_end) / ds).round();
    let nlow = ((center.x - (xmin - 2. * dx)) / dx).round();
    let nhigh = (((xmax + 2. * dx) - center.x) / dx).round();
    let count = |n: f64| {
        if n.is_finite() && n >= 1. && n < usize::MAX as f64 {
            Ok(n as usize)
        } else {
            Err(GeometryError::InvalidGrid)
        }
    };
    let ns = count(k1 + k2 + 3.)?;
    let nx = count(nlow + nhigh + 1.)?;
    let start = center.x - nlow * dx;
    let wheel_in_pot = wheel_in_track.to_local(pot);
    let mut nodes = buffer(ns.checked_mul(nx).ok_or(GeometryError::InvalidGrid)?)?;
    for k in 0..ns {
        // m_wr_undefdist.f90:986，real(is-is_mid) 的默认种类为单精度。
        let offset = f64::from((k as f64 - (k1 + 1.)) as f32);
        let p = wheel.eval(sw_mid - offset * ds, None);
        let ry = p.z + radius;
        for l in 0..nx {
            let x = start + l as f64 * dx;
            let square = ry * ry - x * x;
            let z = if square > 0. {
                -radius + square.sqrt()
            } else {
                -999.
            };
            let node = Vec3::new(x, p.y, z);
            // cartgrid_2glob 显式先旋转网格、再平移。
            nodes.push(wheel_in_pot.rotation * node + wheel_in_pot.origin);
        }
    }
    Ok((nodes, nx))
}

// m_wr_rigslip.f90:215-365。非滚轮、静止钢轨、刚性轮对。
fn kinematics(
    ws: Marker,
    state: &WheelsetState,
    pot: Marker,
    sgn: f64,
    pen: f64,
    solution: &mut PatchGeometry,
) {
    let q = Marker::new(Vec3::new(0., 0., pen), RotMat::IDENTITY).to_global(pot);
    let arm = ws.rotation * q.to_local(ws).origin;
    let omega = ws.rotation * Vec3::new(sgn * state.vroll, state.vpitch, sgn * state.vyaw);
    let v = Vec3::new(state.vs, sgn * state.vy, state.vz) + omega.cross(arm);
    let pitch = (ws.rotation * Vec3::new(0., state.vpitch, 0.)).cross(arm).x;
    let vs_est = v.x - pitch;
    let speed = (vs_est.abs() + pitch.abs()) / 2.;
    solution.veloc = speed;
    solution.chi = if (vs_est.abs() >= pitch.abs() && vs_est >= 0.)
        || (pitch.abs() > vs_est.abs() && pitch <= 0.)
    {
        0.
    } else {
        std::f64::consts::PI
    };
    if speed >= 1e-6 {
        let to_cp = pot.rotation.transpose();
        let velocity = to_cp * v;
        solution.cksi = -velocity.x / speed;
        solution.ceta = sgn * (-velocity.y / speed);
        solution.cphi = sgn * (-(to_cp * omega).z / speed);
    }
}

pub(super) fn validate_motion(
    radius: f64,
    state: &WheelsetState,
    dqrel: f64,
) -> Result<(), GeometryError> {
    if radius <= 0.
        || [
            radius,
            state.vs,
            state.vy,
            state.vz,
            state.vroll,
            state.vyaw,
            state.vpitch,
            dqrel,
        ]
        .iter()
        .any(|v| !v.is_finite())
    {
        return Err(GeometryError::InvalidInput);
    }
    Ok(())
}

/// 对等截面钢轨和旋转对称车轮计算平面接触斑的 h、pen 与刚体蠕滑率。
/// 输入和结果采用库的输出约定（m_wr_undefdist.f90:25-735、m_wr_rigslip.f90:67-428）。
#[allow(clippy::too_many_arguments)]
pub fn patch_geometry(
    placement: &Placement,
    side: Side,
    rail: &Profile,
    wheel: &Profile,
    wheelset: &WheelsetParams,
    state: &WheelsetState,
    frame: &PatchFrame,
    dqrel: f64,
) -> Result<PatchGeometry, GeometryError> {
    validate_motion(wheelset.nominal_radius, state, dqrel)?;
    geometry_on_grid(
        placement,
        side,
        &rail.spline,
        &wheel.spline,
        wheelset.nominal_radius,
        state,
        frame.marker(side)?,
        Grid::new(frame, side)?,
        dqrel,
        None,
    )
}
#[allow(clippy::too_many_arguments)]
pub(super) fn geometry_on_grid(
    placement: &Placement,
    side: Side,
    rail: &Spline2,
    wheel: &Spline2,
    radius: f64,
    state: &WheelsetState,
    pot: Marker,
    grid: Grid,
    dqrel: f64,
    sampling: Option<&SearchSampling>,
) -> Result<PatchGeometry, GeometryError> {
    let rail_z = rail_heights(rail, pot.to_local(placement.rail_in_track), grid.y)?;
    let (nodes, nx) = wheel_nodes(
        wheel,
        placement.wheel_in_track(),
        pot,
        &grid,
        radius,
        sampling,
    )?;
    let wheel_z = interpolate::heights(&nodes, nx, &grid)?;
    let mut hmin: f64 = 999.;
    let mut h = buffer(grid.len)?;
    for iy in 0..grid.y.len {
        let j = if side == Side::Left {
            grid.y.len - 1 - iy
        } else {
            iy
        };
        for z in &wheel_z[j * grid.x.len..(j + 1) * grid.x.len] {
            let gap = rail_z[j] - z.unwrap_or(-999.);
            hmin = hmin.min(gap);
            h.push(gap);
        }
    }
    for gap in &mut h {
        *gap -= hmin;
    }
    let pen = -hmin;
    let mut solution = PatchGeometry {
        h,
        pen,
        veloc: 0.,
        chi: 0.,
        dq: dqrel * grid.x.step,
        cksi: 0.,
        ceta: 0.,
        cphi: 0.,
    };
    kinematics(
        placement.wheelset_in_track,
        state,
        pot,
        side.sign(),
        pen,
        &mut solution,
    );
    Ok(solution)
}
