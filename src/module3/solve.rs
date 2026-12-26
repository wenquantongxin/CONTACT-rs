use super::{geometry::Prepared, output, *};
use crate::normal::{
    estimate_initial_contact, ContactEstimate, InitialState, NormalError, NormalProblem,
    SolverParams, SubPatchInteraction,
};
use crate::tangential::{
    steady_rolling_algorithm, ElementState, GsSweeps, RollingChoice, SteadyRollingInitial,
    SteadyRollingProblem, SteadyRollingSolverParams,
};
use std::sync::Arc;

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
        let (shear_modulus, poisson) = combined_material(g, nu);
        Ok(Self {
            shear_modulus,
            poisson,
            friction: fstat.max(1e-6),
            solver,
        })
    }

    pub(crate) fn e_star(&self) -> f64 {
        self.shear_modulus / (1. - self.poisson)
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
/// 尾缘列有接触时转用 ConvexGS（`m_stang.f90:131–217`），边界接触数见 `SolverCounts::edge_contacts`。
/// `Ok` 也可能包含达到迭代上限的解，请检查 [`PatchResult::normal_converged`] 与
/// [`PatchResult::tangential_converged`]。
///
/// # 错误
///
/// 给定法向力和 Hertz 压入量须为有限正数。显式网格可指定使两体分离的压入量。
pub fn solve_patch(p: &PatchProblem<'_>) -> Result<PatchResult, PatchError> {
    solve_patch_with_workspace(p, &mut ContactWorkspace::new(1, 0))
}

/// 与 [`solve_patch`] 相同的组装与输出，使用调用方保留的工作区及其切向算法。
/// 返回 `Ok` 时仍需检查法向和切向的收敛标志。
pub fn solve_patch_with_workspace(
    p: &PatchProblem<'_>,
    work: &mut ContactWorkspace,
) -> Result<PatchResult, PatchError> {
    let solver = SteadyRollingSolverParams {
        maxgs: p.maxgs,
        maxin: p.maxin,
        eps: p.eps,
    };
    let settings = Settings::new(
        p.shear_modulus,
        p.poisson,
        p.fstat,
        p.fkin,
        p.maxout,
        solver,
    )?;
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
    let mut out = solve_grid(
        prep.mesh,
        prep.control,
        motion,
        &settings,
        prep.seed,
        None,
        work,
    )?
    .into_patch()?;
    out.hertz = prep.hertz;
    Ok(out)
}

/// 两个模块共用的 panprc、soutpt 路径，区分初值以及 IPLAN 子斑相互作用。
pub(crate) fn solve_grid<'w>(
    mesh: Mesh,
    control: NormalControl,
    motion: Motion,
    s: &Settings,
    mut seed: Seed,
    sub: Option<SubPatchInteraction<'_>>,
    work: &'w mut ContactWorkspace,
) -> Result<SolvedGrid<'w>, PatchError> {
    let grid = mesh.grid;
    let algorithm = work.algorithm;
    let (entry, stats, batch) = work.acquire(grid, s)?;
    let elastic = &entry.elastic;
    let contact0 = seed.mask.iter().filter(|&&v| v).count();
    // 成批调用都是冷启动。其中无子斑耦合的问题先交给设备，设备不接的照常在这里求解。
    let batch = batch.filter(|_| sub.is_none());
    let norm = NormalProblem {
        grid,
        h: &mesh.h,
        influence: elastic,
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
    stats.device_normal_offers += usize::from(batch.is_some());
    let on_device = batch.and_then(|end| {
        end.normal(NormalRequest {
            grid,
            h: mesh.h.clone(),
            influence: Arc::clone(elastic),
            shear_modulus: s.shear_modulus,
            poisson: s.poisson,
            control,
            solver: norm.solver,
            in_contact: seed.mask.clone(),
        })
    });
    let n = match on_device {
        // 设备的法向解不进主机的法向解缓存。
        Some(solved) => {
            let n = solved?;
            stats.device_normal_solved += 1;
            stats.normal_solves += 1;
            stats.normal_iterations += n.iterations;
            stats.normal_unconverged += usize::from(!n.converged);
            n
        }
        None => entry.normal.solve(&norm, sub, &mut seed.slip, stats)?,
    };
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
        influence: elastic,
        shear_modulus: s.shear_modulus,
        normal_pressure: &n.pressure,
        in_contact: &n.in_contact,
        friction: s.friction,
        creepage: motion.creepage,
        chi: motion.chi,
        solver: s.solver,
    };
    // 法向解确定后才知道尾缘是否有接触。ConvexGS 始终在主机上运行。
    let batch = if batch.is_some()
        && (contact == 0 || RollingChoice::new(&roll, algorithm)?.uses_convex())
    {
        None
    } else {
        batch
    };
    stats.device_tangential_offers += usize::from(batch.is_some());
    let on_device = batch.and_then(|end| {
        end.tangential(TangentialRequest {
            grid,
            x0: roll.x0,
            y0: roll.y0,
            influence: Arc::clone(elastic),
            shear_modulus: s.shear_modulus,
            poisson: s.poisson,
            normal_pressure: n.pressure.clone(),
            in_contact: n.in_contact.clone(),
            friction: s.friction,
            creepage: motion.creepage,
            chi: motion.chi,
            solver: s.solver,
        })
    });
    let (t, slip_work) = match on_device {
        Some(solved) => {
            let solved = solved?;
            stats.device_tangential_solved += 1;
            solved
        }
        None => {
            let mut sweeps = GsSweeps::default();
            let solved = steady_rolling_algorithm(
                &roll,
                Some(&SteadyRollingInitial {
                    state: &initial_state,
                    px: &seed.px,
                    py: &seed.py,
                }),
                algorithm,
                &mut stats.gd,
                &mut sweeps,
                &mut entry.rolling,
            )?;
            stats.steady_gs_sweeps += sweeps.steady;
            stats.convex_gs_sweeps += sweeps.convex;
            solved
        }
    };
    stats.tangential_solves += usize::from(contact > 0);
    stats.tangential_unconverged += usize::from(!t.converged);
    let slip = t.state.iter().filter(|&&s| s == ElementState::Slip).count();
    let npot = mesh.h.len();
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
        edge_contacts: counts::edge_contacts(grid, &n.in_contact),
    };
    let sums = output::integrate(&mesh, s, &n, &t);
    Ok(SolvedGrid {
        mesh,
        motion,
        normal: n,
        tangential: t,
        counts,
        sums,
        slip_work,
        elastic,
        shear_modulus: s.shear_modulus,
        energy: &mut entry.energy,
    })
}

// 先完成所有决定力和力矩的计算。请求完整场时才做储能的三分量卷积和磨耗积分。
pub(crate) struct SolvedGrid<'w> {
    mesh: Mesh,
    motion: Motion,
    normal: crate::normal::NormalSolution,
    tangential: crate::tangential::TangentialSolution,
    pub counts: SolverCounts,
    pub sums: output::Integrals,
    slip_work: f64,
    elastic: &'w crate::influence::InfluenceMatrix,
    shear_modulus: f64,
    energy: &'w mut Option<output::Energy>,
}

/// 求解所用网格上的场，只读。单元下标为 `ix + mx * iy`。
pub(crate) struct GridFields<'a> {
    pub grid: UniformGrid,
    /// 法向压力。
    pub pressure: &'a [f64],
    /// 切向面力，面积积分即切向合力。
    pub px: &'a [f64],
    pub py: &'a [f64],
    pub state: &'a [ElementState],
}

impl SolvedGrid<'_> {
    /// 本次法向与切向迭代是否都在上限内达到容差。
    pub fn converged(&self) -> bool {
        self.normal_converged() && self.tangential_converged()
    }

    pub fn normal_converged(&self) -> bool {
        self.normal.converged
    }

    pub fn tangential_converged(&self) -> bool {
        self.tangential.converged
    }

    /// 决定力和力矩的场。不做储能卷积和磨耗积分。
    pub fn fields(&self) -> GridFields<'_> {
        GridFields {
            grid: self.mesh.grid,
            pressure: &self.normal.pressure,
            px: &self.tangential.px,
            py: &self.tangential.py,
            state: &self.tangential.state,
        }
    }

    pub fn into_patch(self) -> Result<PatchResult, PatchError> {
        let Self {
            mesh,
            motion,
            normal: n,
            tangential: t,
            counts,
            sums,
            slip_work,
            elastic,
            shear_modulus,
            energy,
        } = self;
        let grid = mesh.grid;
        let contact = counts.contact;
        let slip = counts.slip;
        let eldiv: Vec<_> = t
            .state
            .iter()
            .map(|s| match s {
                ElementState::Exterior => 0,
                ElementState::Adhesion => 1,
                ElementState::Slip => 2,
            })
            .collect();
        let area = grid.dx * grid.dy;

        // cntc_getContactPatchAreas 先将单元数转为默认 REAL（contact_addon.f90:5517–5519）。
        let patch_area = |n: usize| f64::from(n as f32) * area;
        let fields = output::surface(&mesh, &motion, &t);
        let elastic_energy = output::energy(elastic, shear_modulus, &n, &t, energy)?;
        let pmax = n.pressure.iter().fold(0f64, |a, v| a.max(v.abs()));
        Ok(PatchResult {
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
            normal_converged: n.converged,
            tangential_converged: t.converged,
        })
    }
}
