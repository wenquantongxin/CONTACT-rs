use super::{geometry::Prepared, output, *};
use crate::influence::{elastic_piecewise_constant, ElasticParams, GridSpec};
use crate::normal::{
    estimate_initial_contact, solve_with_slip, ContactEstimate, InitialState, NormalError,
    NormalProblem, SolverParams, SubPatchInteraction,
};
use crate::tangential::{
    steady_rolling_with_work, ElementState, SteadyRollingInitial, SteadyRollingProblem,
    SteadyRollingSolverParams,
};

pub(crate) struct Mesh {
    pub grid: UniformGrid,
    pub xc1: f64,
    pub yc1: f64,
    pub h: Vec<f64>,
}
impl Mesh {
    pub fn estimate(&self, control: NormalControl, s: &Settings) -> ContactEstimate<'_> {
        // IBASE=9 在二维经验式中以 1 mm 作半径（m_sdis.f90:866–879）。
        ContactEstimate {
            grid: self.grid,
            h: &self.h,
            control,
            shear_modulus: s.shear_modulus,
            nu: s.poisson,
            radius: 1.,
        }
    }
}
pub(crate) struct Settings {
    pub shear_modulus: f64,
    pub poisson: f64,
    pub friction: f64,
    pub solver: SteadyRollingSolverParams,
}
impl Settings {
    pub(crate) fn new(
        g: f64,
        nu: f64,
        fstat: f64,
        fkin: f64,
        maxout: usize,
        solver: SteadyRollingSolverParams,
    ) -> Result<Self, PatchError> {
        if ![g, nu, fstat, fkin, solver.eps]
            .into_iter()
            .all(f64::is_finite)
            || g <= 0.
            || nu <= -1.
            || nu > 0.5
            || fstat != fkin
            || maxout != 1
            || solver.eps <= 0.
            || solver.eps >= 1.
            || solver.maxgs == 0
            || solver.maxin == 0
        {
            return Err(PatchError::InvalidInput);
        }
        Ok(Self {
            shear_modulus: g,
            poisson: nu,
            friction: fstat.max(1e-6),
            solver,
        })
    }
}
pub(crate) struct Motion {
    pub creepage: Creepage,
    pub chi: f64,
    pub veloc: f64,
    pub spin: [f64; 2],
}
pub(crate) struct Seed {
    pub mask: Vec<bool>,
    pub slip: Vec<bool>,
    pub pn: Vec<f64>,
    pub px: Vec<f64>,
    pub py: Vec<f64>,
}
impl Seed {
    pub fn empty(n: usize) -> Self {
        Self::from_mask(vec![false; n])
    }
    fn from_mask(mask: Vec<bool>) -> Self {
        let n = mask.len();
        Self {
            mask,
            slip: vec![false; n],
            pn: vec![0.; n],
            px: vec![0.; n],
            py: vec![0.; n],
        }
    }
    pub fn estimated(e: &ContactEstimate<'_>) -> Result<Self, NormalError> {
        Ok(Self::from_mask(estimate_initial_contact(e)?))
    }
}

/// 以 CONTACT 的冷启动方式求解一个给定力或压入量的平面接触斑
/// （m_scontc.f90:37–200、356–552，m_sdis.f90:643–711、818–1007）。
///
/// # 错误
///
/// 给定法向力和 Hertz 压入量须为有限正数。显式网格可指定使两体分离的压入量。
/// 尾缘列有接触时返回 [`TangentialError::TrailingEdgeContact`]（m_stang.f90:131–217）。
pub fn solve_patch(p: &PatchProblem<'_>) -> Result<PatchResult, PatchError> {
    let solver = SteadyRollingSolverParams {
        maxgs: p.maxgs,
        maxin: p.maxin,
        eps: p.eps,
    };
    let mut settings = Settings::new(
        p.shear_modulus,
        p.poisson,
        p.fstat,
        p.fkin,
        p.maxout,
        solver,
    )?;
    // combin_mater：输入为两个相同的材料；保留组合常数的浮点运算次序。
    settings.shear_modulus = 2. / (1. / p.shear_modulus + 1. / p.shear_modulus);
    settings.poisson =
        settings.shear_modulus * (p.poisson / p.shear_modulus + p.poisson / p.shear_modulus) / 2.;
    let valid_load = match p.control {
        NormalControl::Force(v) => v.is_finite() && v > 0.,
        NormalControl::Penetration(v) => v.is_finite(),
    };
    if !valid_load
        || ![
            p.veloc,
            p.chi,
            p.creepage.cksi,
            p.creepage.ceta,
            p.creepage.cphi,
        ]
        .into_iter()
        .all(f64::is_finite)
    {
        return Err(PatchError::InvalidInput);
    }
    let prep = Prepared::new(p, &settings)?;
    let motion = Motion {
        creepage: p.creepage,
        chi: p.chi,
        veloc: p.veloc.abs().max(1e-9),
        spin: [0.; 2],
    };
    let (mut out, _) = solve_grid(prep.mesh, prep.control, motion, &settings, prep.seed, None)?;
    out.hertz = prep.hertz;
    Ok(out)
}

/// 两个模块共用的 panprc、soutpt 路径，区分初值以及 IPLAN 子斑相互作用。
pub(crate) fn solve_grid(
    mesh: Mesh,
    control: NormalControl,
    motion: Motion,
    s: &Settings,
    mut seed: Seed,
    sub: Option<SubPatchInteraction<'_>>,
) -> Result<(PatchResult, output::Integrals), PatchError> {
    let grid = mesh.grid;
    let elastic = elastic_piecewise_constant(
        ElasticParams {
            ak: 0.,
            nu: s.poisson,
        },
        GridSpec {
            mx: grid.mx,
            my: grid.my,
            dx: grid.dx,
            dy: grid.dy,
            xshift: 0.,
            yshift: 0.,
        },
    )?;
    let contact0 = seed.mask.iter().filter(|&&v| v).count();
    let norm = NormalProblem {
        grid,
        h: &mesh.h,
        influence: &elastic,
        shear_modulus: s.shear_modulus,
        control,
        solver: SolverParams {
            maxcg: s.solver.maxgs,
            eps: s.solver.eps,
            ..SolverParams::default()
        },
        initial: Some(InitialState {
            in_contact: &seed.mask,
            pressure: &seed.pn,
        }),
    };
    let n = solve_with_slip(&norm, sub, Some(&mut seed.slip))?;
    let mut slip0 = 0;
    let mut contact = 0;
    let initial_state = n
        .in_contact
        .iter()
        .enumerate()
        .map(|(i, &inside)| {
            if !inside {
                seed.px[i] = 0.;
                seed.py[i] = 0.;
                ElementState::Exterior
            } else {
                contact += 1;
                if seed.slip[i] {
                    slip0 += 1;
                    ElementState::Slip
                } else {
                    ElementState::Adhesion
                }
            }
        })
        .collect::<Vec<_>>();
    let roll = SteadyRollingProblem {
        grid,
        x0: mesh.xc1 - motion.spin[0],
        y0: mesh.yc1 - motion.spin[1],
        influence: &elastic,
        shear_modulus: s.shear_modulus,
        normal_pressure: &n.pressure,
        in_contact: &n.in_contact,
        friction: s.friction,
        creepage: motion.creepage,
        chi: motion.chi,
        solver: s.solver,
    };
    let (t, slip_work) = steady_rolling_with_work(
        &roll,
        Some(&SteadyRollingInitial {
            state: &initial_state,
            px: &seed.px,
            py: &seed.py,
        }),
    )?;
    let eldiv: Vec<_> = t
        .state
        .iter()
        .map(|s| match s {
            ElementState::Exterior => 0,
            ElementState::Adhesion => 1,
            ElementState::Slip => 2,
        })
        .collect();
    let slip = eldiv.iter().filter(|&&s| s == 2).count();
    let area = grid.dx * grid.dy;
    let npot = mesh.h.len();
    // cntc_getContactPatchAreas 先将单元数转为默认 REAL（contact_addon.f90:5517–5519）。
    let patch_area = |n: usize| f64::from(n as f32) * area;
    let counts = SolverCounts {
        contact0,
        exterior0: npot - contact0,
        contact,
        exterior: npot - contact,
        cg_iterations: n.iterations,
        adhesion0: contact - slip0,
        slip0,
        adhesion: contact - slip,
        slip,
        gs_iterations: t.inner_iterations,
    };
    let sums = output::integrate(&mesh, s, &n, &t);
    let fields = output::surface(&mesh, &motion, &t);
    let elastic_energy = output::energy(&elastic, s.shear_modulus, &n, &t)?;
    let pmax = n.pressure.iter().fold(0f64, |a, v| a.max(v.abs()));
    Ok((
        PatchResult {
            grid,
            xc1: mesh.xc1,
            yc1: mesh.yc1,
            hertz: None,
            h: mesh.h,
            pen: n.pen,
            contact_forces: sums.force,
            pn: n.pressure,
            px: t.px,
            py: t.py,
            sx: t.sx,
            sy: t.sy,
            wx: fields.wx,
            wy: fields.wy,
            eldiv,
            pmax,
            ptmax: fields.ptmax,
            areas: [
                patch_area(contact),
                patch_area(contact - slip),
                patch_area(slip),
            ],
            elastic_energy,
            frictional_power: area * slip_work / (1e3 * (grid.dx / motion.veloc.max(1e-10))),
            wear: fields.wear,
            counts,
        },
        sums,
    ))
}
