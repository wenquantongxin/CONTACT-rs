use super::{
    GeometryError, Marker, PatchFrame, Placement, RotMat, Side, TrackParams, Vec3, WheelsetParams,
    WheelsetState,
};
use crate::profile::{gauge_point, Profile, ProfileKind};

/// 放置钢轨、车轮和轮对，取量规高度交点及三参数轮对尺寸
/// （m_wr_profiles.f90:22-222、contact_addon.f90:3051-3065）。
pub fn place(
    side: Side,
    rail: &Profile,
    wheel: &Profile,
    track: &TrackParams,
    wheelset: &WheelsetParams,
    state: &WheelsetState,
) -> Result<Placement, GeometryError> {
    if rail.kind != ProfileKind::Rail
        || wheel.kind != ProfileKind::Wheel
        || wheelset.nominal_radius <= 0.0
        || [
            track.track_gauge,
            track.rail_dy,
            track.rail_dz,
            track.rail_roll,
            wheelset.nominal_radius,
            wheelset.flange_back_dist,
            wheelset.flange_back_pos,
            state.y,
            state.z,
            state.roll,
            state.yaw,
        ]
        .iter()
        .any(|v| !v.is_finite())
    {
        return Err(GeometryError::InvalidInput);
    }
    let s = side.sign();
    let gauge = gauge_point(rail, track.gauge_height, track.cant)?;
    let rail_in_track = Marker::new(
        Vec3::new(
            0.,
            track.track_gauge / 2. - gauge.y_gauge0 + s * track.rail_dy,
            -gauge.z_min + track.rail_dz,
        ),
        RotMat::rx(-track.cant + s * track.rail_roll),
    );
    let wheel_in_wheelset = Marker::new(
        Vec3::new(
            0.,
            wheelset.flange_back_dist / 2. - wheelset.flange_back_pos,
            wheelset.nominal_radius,
        ),
        RotMat::IDENTITY,
    );
    let wheelset_in_track = Marker::new(
        Vec3::new(0., s * state.y, state.z - wheelset.nominal_radius),
        RotMat::rx(s * state.roll) * RotMat::rz(s * state.yaw),
    );
    Ok(Placement {
        rail_in_track,
        wheel_in_wheelset,
        wheelset_in_track,
    })
}

/// 返回 getContactLocation 的几何分量，非几何或未赋值项填 NaN
/// （m_wr_solvecp.f90:658-731、contact_addon.f90:4828-5013）。
pub fn contact_location(
    placement: &Placement,
    side: Side,
    rail: &Profile,
    wheel: &Profile,
    frame: &PatchFrame,
) -> Result<[f64; 43], GeometryError> {
    let reference = frame.marker(side)?;
    let (mut values, yr, yw) = location_coordinates(placement, side, frame, reference);
    values[7] = rail.spline.s_at_evaluated_y(yr)?;
    values[12] = wheel.spline.s_at_y(yw)?;
    Ok(values)
}

pub(super) fn location_coordinates(
    placement: &Placement,
    side: Side,
    frame: &PatchFrame,
    reference: Marker,
) -> ([f64; 43], f64, f64) {
    let sign = side.sign();
    let wheel_in_track = placement.wheel_in_track();
    // 接触点在车轮中的坐标先减去轮心再旋转（vec_2loc）；反求弧长与车轮切片共用这个锚点。
    let ref_in_wheel = Marker::new(
        wheel_in_track.point_to_local(reference.origin),
        wheel_in_track.rotation.transpose() * reference.rotation,
    );
    let ref_in_rail = reference.to_local(placement.rail_in_track);
    let rail_in_track = placement.rail_in_track;
    let ref_in_wheelset = reference.to_local(placement.wheelset_in_track);
    let wheel_in_wheelset = placement.wheel_in_wheelset;
    let ref_in_pot = reference.to_local(reference);
    let coords = |reference: Marker| {
        [
            reference.origin.x,
            sign * reference.origin.y,
            reference.origin.z,
        ]
    };
    let mut values = [f64::NAN; 43];
    values[..4].copy_from_slice(&[frame.x, frame.y, frame.z, frame.delta]);
    for (i, p) in [(4, ref_in_rail), (9, ref_in_wheel)] {
        values[i..i + 3].copy_from_slice(&coords(p));
        values[i + 4] = sign * p.rotation.roll();
    }
    values[20..23].copy_from_slice(&coords(wheel_in_track));
    values[23..28].copy_from_slice(&[
        sign * wheel_in_track.rotation.roll(),
        sign * wheel_in_track.rotation.yaw(),
        sign * rail_in_track.origin.y,
        rail_in_track.origin.z,
        sign * rail_in_track.rotation.roll(),
    ]);
    for (i, p) in [
        (29, ref_in_wheelset),
        (33, wheel_in_wheelset),
        (39, ref_in_pot),
    ] {
        values[i..i + 3].copy_from_slice(&coords(p));
        values[i + 3] = sign * p.rotation.roll();
    }
    values[37] = sign * wheel_in_wheelset.rotation.yaw();
    (values, ref_in_rail.origin.y, ref_in_wheel.origin.y)
}
