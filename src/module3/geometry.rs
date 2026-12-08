//! hzsol、potcon_hertz 与 init_curr_data（m_hertz.f90:30–92，m_sdis.f90:643–711）。
use super::*;
use crate::hertz::{self, Geometry, Hertz3dInput, Hertz3dSolution, NormalLoad, EPSHZ_HZSOL};

pub(super) struct Prepared {
    pub mesh: Mesh,
    pub control: NormalControl,
    pub seed: Seed,
    pub hertz: Option<HertzValues>,
}

fn positive(x: f64) -> bool {
    x.is_finite() && x > 0.
}

fn size(mx: usize, my: usize) -> Result<usize, PatchError> {
    // elastic_piecewise_constant 为 2mx × 2my 个偏移各分配 3×3 个系数。
    mx.checked_mul(my)
        .filter(|&n| n > 0 && n <= isize::MAX as usize / std::mem::size_of::<[f64; 36]>())
        .ok_or(PatchError::InvalidInput)
}

impl Prepared {
    pub fn new(p: &PatchProblem<'_>, settings: &Settings) -> Result<Self, PatchError> {
        match p.potential {
            PotentialContact::Grid { grid, xc1, yc1, h } => {
                if size(grid.mx, grid.my)? != h.len()
                    || !positive(grid.dx)
                    || !positive(grid.dy)
                    || !xc1.is_finite()
                    || !yc1.is_finite()
                    || !(xc1 + (grid.mx - 1) as f64 * grid.dx).is_finite()
                    || !(yc1 + (grid.my - 1) as f64 * grid.dy).is_finite()
                    || !h.iter().all(|v| v.is_finite())
                {
                    return Err(PatchError::InvalidInput);
                }
                let mesh = Mesh {
                    grid,
                    xc1,
                    yc1,
                    h: h.to_vec(),
                };
                let seed = Seed::estimated(&mesh.estimate(p.control, settings))?;
                Ok(Self {
                    mesh,
                    control: p.control,
                    seed,
                    hertz: None,
                })
            }
            PotentialContact::Hertz {
                geometry,
                mx,
                my,
                scale,
            } => Self::hertz(geometry, [mx, my], scale, p.control, settings),
        }
    }

    fn hertz(
        geometry: HertzGeometry,
        [mx, my]: [usize; 2],
        scale: f64,
        control: NormalControl,
        settings: &Settings,
    ) -> Result<Self, PatchError> {
        let n = size(mx, my)?;
        let load = match control {
            NormalControl::Force(v) if positive(v) => NormalLoad::Force(v),
            NormalControl::Penetration(v) if positive(v) => NormalLoad::Penetration(v),
            _ => return Err(PatchError::InvalidInput),
        };
        if !positive(scale) {
            return Err(PatchError::InvalidInput);
        }
        let scale = scale.max(1e-6);
        let e_star = settings.shear_modulus / (1. - settings.poisson);
        let (hz, aob) = geometry.solve(load, e_star)?;
        let values = HertzValues {
            a1: hz.a1,
            b1: hz.b1,
            aa: hz.aa,
            bb: hz.bb,
            rho: hz.rho,
            cp: hz.cp,
            scale,
            aob,
        };
        let axis = |a: f64, m: usize| {
            let lo = -(scale * a.max(1e-9));
            let d = (-lo - lo) / m as f64;
            (lo + 0.5 * d, d)
        };
        let (xc1, dx) = axis(hz.aa, mx);
        let (yc1, dy) = axis(hz.bb, my);
        let peak = (3. * hz.fn_total) / (((2. * std::f64::consts::PI) * hz.aa) * hz.bb);
        if ![dx, dy, peak].into_iter().all(positive) {
            return Err(PatchError::InvalidInput);
        }
        let mut seed = Seed::empty(n);
        let mut h = Vec::with_capacity(n);
        for j in 0..my {
            let y = yc1 + j as f64 * dy;
            let ry = y / hz.bb;
            for i in 0..mx {
                let x = xc1 + i as f64 * dx;
                let rx = x / hz.aa;
                let pn = peak * ((1. - rx * rx) - ry * ry).max(0.).sqrt();
                let k = h.len();
                seed.pn[k] = pn;
                seed.mask[k] = pn > f64::from(1e-20_f32);
                h.push(hz.a1 * (x * x) + hz.b1 * (y * y));
            }
        }
        let control = match load {
            NormalLoad::Penetration(_) => NormalControl::Penetration(hz.pen),
            NormalLoad::Force(v) => NormalControl::Force(v),
        };
        Ok(Self {
            mesh: Mesh {
                grid: UniformGrid { mx, my, dx, dy },
                xc1,
                yc1,
                h,
            },
            seed,
            control,
            hertz: Some(values),
        })
    }
}

impl HertzGeometry {
    // cntc_setHertzContact 的下限按用户单位执行；此入口的用户长度单位为 mm。
    fn solve(self, load: NormalLoad, e_star: f64) -> Result<(Hertz3dSolution, f64), PatchError> {
        let solve = |geometry| {
            hertz::hertz3d(&Hertz3dInput {
                geometry,
                e_star,
                epshz: EPSHZ_HZSOL,
                load,
            })
        };
        let hz = match self {
            HertzGeometry::Curvatures { a1, b1 } if positive(a1) && positive(b1) => {
                solve(Geometry::Curvatures {
                    a1: a1.max(1e-12),
                    b1: b1.max(1e-12),
                })?
            }
            HertzGeometry::SemiAxes { aa, bb } if positive(aa) && positive(bb) => {
                solve(Geometry::SemiAxes {
                    aa: aa.max(1e-6),
                    bb: bb.max(1e-6),
                })?
            }
            HertzGeometry::Ellipticity { a1, aob } if positive(a1) && positive(aob) => {
                hertz::hertz3d_from_aspect(e_star, EPSHZ_HZSOL, a1.max(1e-12), aob.max(1e-6), load)?
                    .solution
            }
            _ => return Err(PatchError::InvalidInput),
        };
        // hzsol 在 −2 下保留给定的比值；两次二分后的 aa/bb 可能略有不同。
        let aob = match self {
            HertzGeometry::Ellipticity { aob, .. } => aob.max(1e-6),
            _ => hz.aspect_ratio(),
        };
        Ok((hz, aob))
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::tangential::SteadyRollingSolverParams;

    #[test]
    fn hertz_contact_mask_uses_single_precision_cutoff() {
        let s = Settings::new(
            82000.,
            0.28,
            0.3,
            0.3,
            1,
            SteadyRollingSolverParams::default(),
        )
        .unwrap();
        let cutoff = f64::from(1e-20_f32);
        let peak = (cutoff + 1e-20) * 0.5;
        let control = NormalControl::Force(peak * (2. * std::f64::consts::PI) / 3.);
        let data = Prepared::hertz(
            HertzGeometry::SemiAxes { aa: 1., bb: 1. },
            [1, 1],
            2.,
            control,
            &s,
        )
        .unwrap();
        assert!(cutoff < data.seed.pn[0] && data.seed.pn[0] < 1e-20);
        assert_eq!(data.seed.mask, [true]);
    }
}
