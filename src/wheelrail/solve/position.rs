use super::super::search::{search, SearchMode};
use super::{
    forces,
    initial::{match_previous, Initial},
    *,
};
use crate::influence::{elastic_piecewise_constant, ElasticParams, GridSpec};
use crate::normal::{
    solve_with_slip, ContactEstimate, InitialState, NormalControl, NormalProblem, SolverParams,
    SubPatchInteraction, UniformGrid,
};
use crate::tangential::{
    steady_rolling_with_work, Creepage, ElementState, SteadyRollingInitial, SteadyRollingProblem,
    SteadyRollingSolverParams,
};

impl PositionSolution {
    pub(super) fn remove_empty(&mut self) {
        self.patches
            .retain(|p| p.counts.contact > 0 || p.contact_forces[0] > 0.);
    }
}

pub(super) struct Model {
    pub near: bool,
    pub index: usize,
    pub angle: f64,
    pub gap: f64,
    pub curvature: [f64; 2],
    pub solved: Option<(f64, f64)>,
}
pub(super) struct Evaluation {
    pub position: PositionSolution,
    pub models: Vec<Model>,
}

/// 给定轮对高度，搜索、求解并按库的定义汇总一侧车轮的力与力矩
/// （m_wr_totforce.f90:88–100、203–257，m_wr_solvecp.f90:40–182）。
pub fn solve_at_position(
    problem: &WheelRailProblem<'_>,
) -> Result<PositionSolution, WheelRailError> {
    let problem = &problem.checked()?;
    let mut out = evaluate(problem, problem.state.z, SearchMode::Position, &[])?.position;
    out.remove_empty();
    Ok(out)
}

pub(super) fn evaluate(
    p: &WheelRailProblem<'_>,
    z: f64,
    mode: SearchMode,
    previous: &[PatchSolution],
) -> Result<Evaluation, WheelRailError> {
    let state = WheelsetState { z, ..p.state };
    let m = place(p.side, p.rail, p.wheel, &p.track, &p.wheelset, &state)?;
    let (result, angles) = search(
        &m,
        p.side,
        p.rail,
        p.wheel,
        p.wheelset.nominal_radius,
        &p.search,
        mode,
    )?;
    let mut loads = forces::Loads::default();
    let mut patches = Vec::with_capacity(result.patches.len());
    let mut models = Vec::new();
    for (i, patch) in result.patches.into_iter().enumerate() {
        let mut model = Model {
            near: false,
            index: i + 1,
            angle: patch.angle,
            gap: patch.gap_min,
            curvature: [patch.a1, patch.b1],
            solved: None,
        };
        if mode != SearchMode::ForceStart {
            let old = match_previous(&patch, previous);
            let (sol, integrals) = solve_patch(p, &state, &m, patch, old)?;
            if sol.contact_forces[0] > 0. {
                model.solved = Some((
                    sol.contact_forces[0] / sol.geometry.pen.max(1e-9).powf(1.5),
                    integrals.fs_rel,
                ));
            }
            loads.add(&integrals.loads);
            patches.push(sol);
        }
        models.push(model);
    }
    for (i, (near, angle)) in result.near_misses.iter().zip(angles).enumerate() {
        models.push(Model {
            near: true,
            index: i + 1,
            angle,
            gap: near.gap_min,
            curvature: [near.a1, near.b1],
            solved: None,
        });
    }
    Ok(Evaluation {
        models,
        position: PositionSolution {
            patches,
            near_misses: result.near_misses,
            has_overlap: result.has_overlap,
            gap_min: result.gap_min,
            global_forces: loads.output(&m, p.side),
        },
    })
}

// 库的左轮只在读入、写出场量时倒置横向行序。
fn mirror_rows<T>(field: &mut [T], mx: usize) {
    let my = field.len() / mx;
    for y in 0..my / 2 {
        let (lo, hi) = field.split_at_mut((my - 1 - y) * mx);
        lo[y * mx..(y + 1) * mx].swap_with_slice(&mut hi[..mx]);
    }
}

fn solve_patch(
    p: &WheelRailProblem<'_>,
    state: &WheelsetState,
    m: &Placement,
    patch: ContactPatch,
    old: Option<&PatchSolution>,
) -> Result<(PatchSolution, forces::Integrals), WheelRailError> {
    let f = patch.frame;
    let pars = p.params;
    let grid = UniformGrid {
        mx: f.mx,
        my: f.my,
        dx: f.dx,
        dy: f.dy,
    };
    let mut geom = patch.geometry(m, p.rail, &p.wheelset, state, pars.dqrel)?;
    // SteadyGS 采用一个纵向单元的滚动步长（m_sdis.f90:160–186）。
    geom.dq = f.dx;
    let left = p.side == Side::Left;
    if left {
        mirror_rows(&mut geom.h, f.mx);
    }
    let elastic = elastic_piecewise_constant(
        ElasticParams {
            ak: 0.,
            nu: pars.poisson,
        },
        GridSpec {
            mx: f.mx,
            my: f.my,
            dx: f.dx,
            dy: f.dy,
            xshift: 0.,
            yshift: 0.,
        },
    )?;
    let estimate = ContactEstimate {
        grid,
        h: &geom.h,
        control: NormalControl::Penetration(geom.pen),
        shear_modulus: pars.shear_modulus,
        nu: pars.poisson,
        radius: p.wheelset.nominal_radius,
    };
    let mut seed = Initial::new(p, &patch, &estimate, old)?;
    let contact0 = seed.mask.iter().filter(|&&v| v).count();
    let norm = NormalProblem {
        grid,
        h: &geom.h,
        influence: &elastic,
        shear_modulus: pars.shear_modulus,
        control: estimate.control,
        solver: SolverParams {
            maxcg: pars.maxgs,
            eps: pars.eps,
            ..SolverParams::default()
        },
        initial: Some(InitialState {
            in_contact: &seed.mask,
            pressure: &seed.pn,
        }),
    };
    let labels = patch.planform.as_ref().map(|form| {
        planform_labels(
            &PatchFrame {
                yc1: patch.y_first,
                ..f
            },
            form,
            Side::Right,
        )
    });
    let sub = patch
        .planform
        .as_ref()
        .zip(labels.as_deref())
        .map(|(form, label)| SubPatchInteraction {
            label,
            facsep: &form.facsep,
        });
    let mut n = solve_with_slip(&norm, sub, Some(&mut seed.slip))?;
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
    let reference = patch.reference();
    let spin = reference.to_local(reference).origin;
    let sign = p.side.sign();
    let roll = SteadyRollingProblem {
        grid,
        x0: f.xc1 - spin.x,
        y0: patch.y_first - spin.y,
        influence: &elastic,
        shear_modulus: pars.shear_modulus,
        normal_pressure: &n.pressure,
        in_contact: &n.in_contact,
        friction: pars.fstat,
        creepage: Creepage {
            cksi: geom.cksi,
            ceta: sign * geom.ceta,
            cphi: sign * geom.cphi,
        },
        chi: geom.chi,
        solver: SteadyRollingSolverParams {
            maxgs: pars.maxgs,
            maxin: pars.maxin,
            eps: pars.eps,
        },
    };
    let (mut t, slip_work) = steady_rolling_with_work(
        &roll,
        Some(&SteadyRollingInitial {
            state: &initial_state,
            px: &seed.px,
            py: &seed.py,
        }),
    )?;
    let mut eldiv: Vec<_> = t
        .state
        .iter()
        .map(|&s| match s {
            ElementState::Exterior => 0,
            ElementState::Adhesion => 1,
            ElementState::Slip => 2,
        })
        .collect();
    let slip = eldiv.iter().filter(|&&v| v == 2).count();
    let area = f.dx * f.dy;
    let npot = geom.h.len();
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
    let sums = forces::integrate(p, m, &patch, &geom, &n, &t, slip_work);
    let elastic_energy = forces::energy(&elastic, pars.shear_modulus, &n, &t)?;
    let mut location = patch.contact_location(m);
    location[14..17].copy_from_slice(&sums.center);
    // F=0 的刚性钢轨无挠度，库同时把第 20 项设为零。
    location[17..20].fill(0.);
    let pmax = n.pressure.iter().fold(0f64, |a, v| a.max(v.abs()));
    if left {
        for field in [
            &mut geom.h,
            &mut n.pressure,
            &mut t.px,
            &mut t.py,
            &mut t.sx,
            &mut t.sy,
        ] {
            mirror_rows(field, f.mx);
        }
        mirror_rows(&mut eldiv, f.mx);
        for v in t.py.iter_mut().chain(&mut t.sy) {
            *v = -*v;
        }
    }
    let sol = PatchSolution {
        patch,
        geometry: geom,
        pn: n.pressure,
        px: t.px,
        py: t.py,
        sx: t.sx,
        sy: t.sy,
        eldiv,
        contact_forces: sums.contact,
        global_forces: sums.loads.output(m, p.side),
        location,
        areas: [
            contact as f64 * area,
            (contact - slip) as f64 * area,
            slip as f64 * area,
        ],
        pmax,
        elastic_energy,
        frictional_power: sums.power,
        counts,
    };
    Ok((sol, sums))
}
