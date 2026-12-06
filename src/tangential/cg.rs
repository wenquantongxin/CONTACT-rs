use super::operators::{dot, length, rms, scalar, Kernel};
use super::{ElementState, Pair, TangCgIteration, TangentialSolverParams};
use crate::influence::InfluenceMatrix;

pub(super) struct Fields {
    pub traction: Vec<Pair>,
    pub state: Vec<ElementState>,
    pub slip: Vec<Pair>,
}

impl Fields {
    pub fn new(n: usize) -> Self {
        Self {
            traction: vec![[0.0; 2]; n],
            state: vec![ElementState::Adhesion; n],
            slip: vec![[0.0; 2]; n],
        }
    }

    fn compute_slip(&mut self, kernel: &Kernel<'_>, rhs: &[Pair]) {
        kernel.apply(&self.traction, &mut self.slip);
        for (s, w) in self.slip.iter_mut().zip(rhs) {
            s[0] += w[0];
            s[1] += w[1];
        }
    }

    // m_solvpt.f90:1742–1793，先检查摩擦界限，再用更新过的面力检查滑移方向。
    fn check_constraints(&mut self, kernel: &Kernel<'_>, rhs: &[Pair]) -> bool {
        let mut changed = false;
        for ((state, p), site) in self
            .state
            .iter_mut()
            .zip(&mut self.traction)
            .zip(&kernel.sites)
        {
            if *state == ElementState::Adhesion {
                let norm = length(*p);
                if norm > site.bound {
                    *state = ElementState::Slip;
                    pull_back(p, site.bound, norm);
                    changed = true;
                }
            }
        }
        self.compute_slip(kernel, rhs);
        for ((state, s), p) in self.state.iter_mut().zip(&self.slip).zip(&self.traction) {
            if *state == ElementState::Slip && scalar(*s, *p) > 0.0 {
                *state = ElementState::Adhesion;
                changed = true;
            }
        }
        changed
    }

    fn slip_count(&self) -> usize {
        self.state
            .iter()
            .filter(|&&s| s == ElementState::Slip)
            .count()
    }
}

// TangCG 以 p*g/|p| 拉回；T5 对摩擦系数和法向压力的乘法顺序另有规定。
fn pull_back(p: &mut Pair, bound: f64, norm: f64) {
    p[0] = p[0] * bound / norm;
    p[1] = p[1] * bound / norm;
}

fn tangent_projection(n: Pair, v: Pair) -> Pair {
    let t = [-n[1], n[0]];
    let v_t = scalar(t, v);
    [v_t * t[0], v_t * t[1]]
}

// 约束检查后同时重算方向和残差（m_solvpt.f90:1475–1503,1827–1878）。
fn refresh(fields: &Fields, normals: &mut [Pair], residual: &mut [Pair]) {
    for (i, normal) in normals.iter_mut().enumerate() {
        let [px, py] = fields.traction[i];
        let theta = py.atan2(px);
        *normal = [theta.cos(), theta.sin()];
        let [sx, sy] = fields.slip[i];
        let r = [-sx, -sy];
        residual[i] = if fields.state[i] == ElementState::Slip {
            tangent_projection(*normal, r)
        } else {
            r
        };
    }
}

fn scale_residual(kernel: &Kernel<'_>, fields: &Fields, normals: &[Pair], z: &mut [Pair]) {
    let [xx, yy] = kernel.self_terms;
    for (i, v) in z.iter_mut().enumerate() {
        if fields.state[i] == ElementState::Slip {
            let [sx, sy] = fields.slip[i];
            let n = normals[i];
            let snrm = (-sx) * n[0] - sy * n[1];
            let shift = kernel.modulus * snrm / kernel.sites[i].bound;
            *v = tangent_projection(n, [v[0] / (xx + shift), v[1] / (yy + shift)]);
        } else {
            v[0] /= xx;
            v[1] /= yy;
        }
    }
}

// A·v 在滑移区还含切线投影和方向随面力变化的贡献（m_solvpt.f90:1595–1615）。
fn apply_direction(
    kernel: &Kernel<'_>,
    fields: &Fields,
    normals: &[Pair],
    direction: &[Pair],
    product: &mut [Pair],
) {
    kernel.apply(direction, product);
    for (i, q) in product.iter_mut().enumerate() {
        if fields.state[i] == ElementState::Slip {
            let n = normals[i];
            let proj = tangent_projection(n, *q);
            let sn = scalar(n, fields.slip[i]) / kernel.sites[i].bound;
            *q = [
                proj[0] - sn * direction[i][0],
                proj[1] - sn * direction[i][1],
            ];
        }
    }
}

/// 执行一次 TangCG，保留面力与单元划分供下一轮 TANG 使用（m_solvpt.f90:1342–1943）。
pub(super) fn run(
    kernel: &Kernel<'_>,
    rhs: &[Pair],
    fields: &mut Fields,
    params: TangentialSolverParams,
    preconditioner: Option<&InfluenceMatrix>,
    call: usize,
    history: &mut Vec<TangCgIteration>,
) -> (f64, bool) {
    let n = kernel.sites.len();
    let facnel = f64::from(((kernel.npot as f32) / (n as f32)).sqrt());
    let mut fft = preconditioner;
    let mut nslip = fields.slip_count();
    let mut normals = vec![[0.0; 2]; n];
    let mut residual = vec![[0.0; 2]; n];
    let mut z = vec![[0.0; 2]; n];
    let mut direction = vec![[0.0; 2]; n];
    let mut product = vec![[0.0; 2]; n];
    let mut old = vec![[0.0; 2]; n];
    fields.compute_slip(kernel, rhs);
    refresh(fields, &mut normals, &mut residual);
    let (mut it, mut inner) = (0, 0);
    let (mut dif, mut difid, mut difinn, mut trsinn) = (2.0, 1.0, 0.0, 0.0);
    let mut changed = false;
    while (changed || dif > difid) && it < params.maxcg {
        it += 1;
        inner += 1;
        if fft.is_some() && ((nslip > 3 * (n - nslip) && kernel.my > 1) || it >= params.maxcg / 2) {
            fft = None;
            changed = true;
        }
        if let Some(m) = fft {
            kernel.precondition(m, &residual, &mut z);
        } else {
            z.copy_from_slice(&residual);
        }
        scale_residual(kernel, fields, &normals, &mut z);
        if it == 1 || changed {
            direction.copy_from_slice(&z);
        } else {
            let zq = dot(&z, &product);
            let vq = dot(&direction, &product);
            let beta = if zq.abs() < 1e-60 || vq.abs() < 1e-6 * zq.abs() {
                0.0
            } else {
                -zq / vq
            };
            for (v, z) in direction.iter_mut().zip(&z) {
                v[0] = beta * v[0] + z[0];
                v[1] = beta * v[1] + z[1];
            }
        }
        apply_direction(kernel, fields, &normals, &direction, &mut product);
        let rv = dot(&residual, &direction);
        let vq = dot(&direction, &product);
        let alpha = if rv.abs() < 1e-60 {
            0.0
        } else if vq.abs() < 1e-6 * rv.abs() {
            1.0
        } else {
            rv / vq
        };

        old.copy_from_slice(&fields.traction);
        for (i, p) in fields.traction.iter_mut().enumerate() {
            p[0] += alpha * direction[i][0];
            p[1] += alpha * direction[i][1];
            if fields.state[i] == ElementState::Slip {
                let norm = length(*p);
                pull_back(p, kernel.sites[i].bound, norm);
            }
        }
        dif = alpha * facnel * rms(&direction, kernel.npot);
        difinn += dif;
        if it <= 5 || it % 5 == 1 {
            let ptang = facnel * rms(&fields.traction, kernel.npot);
            difid = params.eps * ptang.max(1e-6);
            trsinn = f64::from(0.01_f32) * ptang;
        }
        if inner >= 4 || dif <= difid || difinn > trsinn {
            changed = fields.check_constraints(kernel, rhs);
            for (delta, p) in old.iter_mut().zip(&fields.traction) {
                delta[0] -= p[0];
                delta[1] -= p[1];
            }
            dif = facnel * rms(&old, kernel.npot);
            inner = 0;
            difinn = 0.0;
            if changed {
                nslip = fields.slip_count();
            }
        }
        history.push(TangCgIteration {
            call,
            iteration: it,
            adhesion: n - nslip,
            slip: nslip,
            dif,
            difid,
        });
        if (changed || dif > difid) && it < params.maxcg {
            if inner == 0 {
                refresh(fields, &mut normals, &mut residual);
            } else {
                for (r, q) in residual.iter_mut().zip(&product) {
                    r[0] -= alpha * q[0];
                    r[1] -= alpha * q[1];
                }
            }
        }
    }
    (dif, !changed && dif <= difid)
}
