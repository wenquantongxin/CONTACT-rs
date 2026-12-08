use super::*;

/// 依次为轨道系的力、对钢轨原点的力矩，以及轮对系的力、对车轮原点的力矩。
#[derive(Default)]
pub(super) struct Loads([Vec3; 4]);

impl Loads {
    pub(super) fn new(m: &Placement, reference: Marker, force: Vec3, torque: Vec3) -> Self {
        let f = reference.rotation * force;
        let t = reference.rotation * torque;
        let ws = m.wheelset_in_track.rotation.transpose();
        Self([
            f,
            (reference.origin - m.rail_in_track.origin).cross(f) + t,
            ws * f,
            ws * ((reference.origin - m.wheel_in_track().origin).cross(f) + t),
        ])
    }

    pub fn add(&mut self, patch: &Self) {
        for (total, part) in self.0.iter_mut().zip(patch.0) {
            *total = *total + part;
        }
    }

    pub fn output(&self, m: &Placement, side: Side) -> [f64; 24] {
        let [f, t, fw, tw] = self.0;
        let rail = m.rail_in_track.rotation.transpose();
        let wheel = m.wheel_in_wheelset.rotation.transpose();
        let sign = side.sign();
        let mut out = [0.; 24];
        for (i, v) in [f, t, fw, tw, rail * f, rail * t, wheel * fw, wheel * tw]
            .into_iter()
            .enumerate()
        {
            let xyz = if i % 2 == 0 {
                [v.x, sign * v.y, v.z]
            } else {
                [sign * v.x, v.y, sign * v.z]
            };
            out[3 * i..3 * i + 3].copy_from_slice(&xyz);
        }
        out
    }
}
