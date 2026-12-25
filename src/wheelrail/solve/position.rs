use super::super::search::{search, SearchMode};
use super::{forces::Loads, initial, *};
use crate::{
    module3::{solve_grid, ContactWorkspace, Mesh, Motion},
    normal::{NormalControl, SubPatchInteraction, UniformGrid},
    tangential::Creepage,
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
/// `Ok` 也可能包含达到迭代上限的解，须逐斑检查 `normal_converged` 和 `tangential_converged`。
pub fn solve_at_position(
    problem: &WheelRailProblem<'_>,
) -> Result<PositionSolution, WheelRailError> {
    at_position(problem, None, &mut ContactWorkspace::new(1, 0))
}

/// 给定位姿，复用单斑算子及完全匹配的法向解。切向算法由工作区指定。
/// 求解保持冷启动语义，不继承上次试算的切向初值。
/// `Ok` 也可能包含达到迭代上限的解，须逐斑检查 `normal_converged` 和 `tangential_converged`。
pub fn solve_at_position_with_workspace(
    problem: &WheelRailProblem<'_>,
    work: &mut ContactWorkspace,
) -> Result<PositionSolution, WheelRailError> {
    at_position(problem, None, work)
}

/// 搜索给定位置的真实斑，按库编号对每一斑指定法向力（N）。
/// 几何和子斑取自 module 1，接触斑问题按 RE 83 的 module 3 约定求解
/// （m_wr_solvecp.f90:40–182、m_scontc.f90:37–200）。力数须与真实斑数相同。
/// `Ok` 也可能包含达到迭代上限的解，须逐斑检查 `normal_converged` 和 `tangential_converged`。
pub fn solve_at_position_with_patch_forces(
    problem: &WheelRailProblem<'_>,
    forces: &[f64],
) -> Result<PositionSolution, WheelRailError> {
    if forces.iter().any(|f| !f.is_finite() || *f <= 0.) {
        return Err(WheelRailError::InvalidInput);
    }
    at_position(problem, Some(forces), &mut ContactWorkspace::new(1, 0))
}

fn at_position(
    problem: &WheelRailProblem<'_>,
    forces: Option<&[f64]>,
    work: &mut ContactWorkspace,
) -> Result<PositionSolution, WheelRailError> {
    let problem = &problem.checked()?;
    let mut out = evaluate(
        problem,
        problem.state.z,
        SearchMode::Position,
        &[],
        forces,
        work,
    )?
    .position;
    out.remove_empty();
    Ok(out)
}

/// 单个承载斑的动力学输出，坐标与 [`PatchSolution`] 相同。
#[derive(Debug, Clone)]
pub struct PatchLoads {
    /// 法向力、两项切向力（N）和自旋力矩（N·mm）。
    pub contact_forces: [f64; 4],
    /// 初末划分与求解计数。
    pub counts: SolverCounts,
    /// 潜在网格边界上的接触单元数，非零时应复查网格范围。
    pub edge_contacts: usize,
    /// 法向迭代是否在上限内达到容差。无接触时为 `true`。
    pub normal_converged: bool,
    /// 切向迭代是否在上限内达到容差且划分稳定。无需切向求解时为 `true`。
    pub tangential_converged: bool,
}

/// 给定位姿的轻量输出。收敛与回退计数见 [`ContactWorkspace::stats`]。
#[derive(Debug, Clone)]
pub struct PositionLoads {
    /// 全部承载斑，顺序与 [`PositionSolution`] 相同。
    pub patches: Vec<PatchLoads>,
    /// 与 [`PositionSolution::global_forces`] 相同的四组力和力矩。
    pub global_forces: [f64; 24],
}

/// 只求动力学所需的力、力矩和计数，省略储能卷积、磨耗与场量输出。
/// 搜索、法向和稳态切向求解与 [`solve_at_position_with_workspace`] 完全相同。
/// `Ok` 也可能包含达到迭代上限的解，须逐斑检查 `normal_converged` 和 `tangential_converged`。
pub fn solve_at_position_loads(
    problem: &WheelRailProblem<'_>,
    work: &mut ContactWorkspace,
) -> Result<PositionLoads, WheelRailError> {
    let p = &problem.checked()?;
    let (m, result, _) = locate(p, &p.state, SearchMode::Position)?;
    let mut loads = Loads::default();
    let mut patches = Vec::with_capacity(result.patches.len());
    for patch in result.patches {
        let solved = solve_patch(
            p,
            &p.state,
            &m,
            patch,
            None,
            None,
            PatchFriction::Constant,
            work,
        )?;
        loads.add(&solved.loads);
        if solved.grid.counts.contact > 0 || solved.contact_forces[0] > 0. {
            patches.push(PatchLoads {
                contact_forces: solved.contact_forces,
                counts: solved.grid.counts,
                edge_contacts: solved.grid.counts.edge_contacts,
                normal_converged: solved.grid.normal_converged(),
                tangential_converged: solved.grid.tangential_converged(),
            });
        }
    }
    Ok(PositionLoads {
        patches,
        global_forces: loads.output(&m, p.side),
    })
}

fn locate(
    p: &WheelRailProblem<'_>,
    state: &WheelsetState,
    mode: SearchMode,
) -> Result<(Placement, SearchResult, Vec<f64>), WheelRailError> {
    let m = place(p.side, p.rail, p.wheel, &p.track, &p.wheelset, state)?;
    let (result, angles) = search(
        &m,
        p.side,
        p.rail,
        p.wheel,
        p.wheelset.nominal_radius,
        &p.search,
        mode,
    )?;
    Ok((m, result, angles))
}

pub(super) fn evaluate(
    p: &WheelRailProblem<'_>,
    z: f64,
    mode: SearchMode,
    previous: &[PatchSolution],
    forces: Option<&[f64]>,
    work: &mut ContactWorkspace,
) -> Result<Evaluation, WheelRailError> {
    let state = WheelsetState { z, ..p.state };
    let (m, result, angles) = locate(p, &state, mode)?;
    if forces.is_some_and(|f| f.len() != result.patches.len()) {
        return Err(WheelRailError::InvalidInput);
    }
    let mut loads = Loads::default();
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
            let old = initial::match_previous(&patch, previous);
            let solved = solve_patch(
                p,
                &state,
                &m,
                patch,
                old,
                forces.map(|f| f[i]),
                PatchFriction::Constant,
                work,
            )?;
            loads.add(&solved.loads);
            let fs_rel = solved.local_sign * solved.grid.sums.fs_rel;
            let sol = solved.into_solution(&m, p.side)?;
            if sol.contact_forces[0] > 0. {
                model.solved = Some((
                    sol.contact_forces[0] / sol.approach.max(1e-9).powf(1.5),
                    fs_rel,
                ));
            }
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

pub(super) struct SolvedPatch<'w> {
    pub patch: ContactPatch,
    pub geom: PatchGeometry,
    pub grid: crate::module3::SolvedGrid<'w>,
    local_sign: f64,
    mirror: bool,
    /// 车轮对钢轨的力（N）与对参考点的力矩（N·mm），在参考标记各轴上的分量，内部右侧视图。
    pub wrench: [Vec3; 2],
    loads: Loads,
    pub contact_forces: [f64; 4],
}

/// 一个求解斑的摩擦系数怎样取。取定后，该斑是常数摩擦的问题。
#[derive(Clone, Copy, Debug)]
pub(super) enum PatchFriction {
    /// [`Module1Params::fstat`]。
    Constant,
    /// μ₀·[(1 − A)·e^(−B·w) + A]。μ₀ 是 [`Module1Params::fstat`]；w 是该斑的参考速度乘纵向、横向
    /// 蠕滑率的模长（m/s）。自旋蠕滑率不计入。
    Exponential {
        /// A：w 无限大时上式与 μ₀ 之比。
        limiting_fraction: f64,
        /// B（s/m）。
        decay_seconds_per_meter: f64,
    },
}

#[allow(clippy::too_many_arguments)]
pub(super) fn solve_patch<'w>(
    p: &WheelRailProblem<'_>,
    state: &WheelsetState,
    m: &Placement,
    patch: ContactPatch,
    old: Option<&PatchSolution>,
    force: Option<f64>,
    friction: PatchFriction,
    work: &'w mut ContactWorkspace,
) -> Result<SolvedPatch<'w>, WheelRailError> {
    let f = patch.frame;
    let mut geom = patch.geometry(m, p.rail, &p.wheelset, state, p.params.dqrel)?;
    geom.dq = f.dx;
    // module 1 在内部右侧视图中续算；RE 83 将导出的网格和蠕滑率交给单斑求解器。
    // SteadyGS 的横向扫描有顺序，左轮须在与调用方相同的坐标系内求解。
    let left = p.side == Side::Left;
    let mirror = left && force.is_none();
    let solver_side = if left && force.is_some() {
        Side::Left
    } else {
        Side::Right
    };
    let local_sign = solver_side.sign();
    let sign = p.side.sign();
    let output_sign = sign * local_sign;
    if mirror {
        mirror_rows(&mut geom.h, f.mx);
    }
    let mesh = Mesh {
        grid: UniformGrid {
            mx: f.mx,
            my: f.my,
            dx: f.dx,
            dy: f.dy,
        },
        xc1: f.xc1,
        yc1: if solver_side == Side::Left {
            f.yc1
        } else {
            patch.y_first
        },
        h: std::mem::take(&mut geom.h),
    };
    let mut params = p.params;
    if let PatchFriction::Exponential {
        limiting_fraction: a,
        decay_seconds_per_meter: b,
    } = friction
    {
        let w = (0.001 * geom.veloc) * geom.cksi.hypot(geom.ceta);
        let mu = params.fstat * ((1. - a) * (-b * w).exp() + a);
        params.fstat = mu;
        params.fkin = mu;
    }
    let settings = params.settings()?;
    let control = force.map_or(NormalControl::Penetration(geom.pen), NormalControl::Force);
    let seed = initial::seed(p, &patch, &mesh.estimate(control, &settings), old)?;
    let labels = patch
        .planform
        .as_ref()
        .map(|form| planform_labels(&PatchFrame { yc1: mesh.yc1, ..f }, form, solver_side));
    let sub = patch
        .planform
        .as_ref()
        .zip(labels.as_deref())
        .map(|(form, label)| SubPatchInteraction {
            label,
            facsep: &form.facsep,
        });
    let reference = patch.reference();
    let spin = reference.to_local(reference).origin;
    let motion = Motion {
        creepage: Creepage {
            cksi: geom.cksi,
            ceta: output_sign * geom.ceta,
            cphi: output_sign * geom.cphi,
        },
        chi: geom.chi,
        veloc: geom.veloc,
        spin: if force.is_some() {
            [0.; 2]
        } else {
            [spin.x, spin.y]
        },
    };
    let grid = solve_grid(mesh, control, motion, &settings, seed, sub, work)?;
    let sums = &grid.sums;
    let [fnorm, fx, fy, mz] = sums.force;
    let [mx, my, _] = sums.torque;
    let wrench = [
        Vec3::new(fx, local_sign * fy, fnorm),
        Vec3::new(local_sign * mx, my, local_sign * mz),
    ];
    let loads = Loads::new(m, reference, wrench[0], wrench[1]);
    Ok(SolvedPatch {
        patch,
        geom,
        grid,
        local_sign,
        mirror,
        wrench,
        loads,
        contact_forces: [fnorm, fx, output_sign * fy, output_sign * mz],
    })
}

impl SolvedPatch<'_> {
    fn into_solution(self, m: &Placement, side: Side) -> Result<PatchSolution, WheelRailError> {
        let Self {
            patch,
            mut geom,
            grid,
            local_sign,
            mirror,
            wrench: _,
            loads,
            contact_forces,
        } = self;
        let sign = side.sign();
        let f = patch.frame;
        let reference = patch.reference();
        let sums = &grid.sums;
        let center =
            reference.point_to_global(Vec3::new(sums.center[0], local_sign * sums.center[1], 0.));
        let mut location = patch.contact_location(m);
        location[14..17].copy_from_slice(&[center.x, sign * center.y, center.z]);
        location[17..20].fill(0.);
        let mut result = grid.into_patch()?;
        if mirror {
            for field in [
                &mut result.h,
                &mut result.pn,
                &mut result.px,
                &mut result.py,
                &mut result.sx,
                &mut result.sy,
                &mut result.wx,
                &mut result.wy,
            ] {
                mirror_rows(field, f.mx);
            }
            mirror_rows(&mut result.eldiv, f.mx);
            for v in result
                .py
                .iter_mut()
                .chain(&mut result.sy)
                .chain(&mut result.wy)
            {
                *v = -*v;
            }
            result.wear.mirror_rows(f.yc1, f.dy);
        }
        geom.h = result.h;
        let sol = PatchSolution {
            patch,
            geometry: geom,
            approach: result.pen,
            pn: result.pn,
            px: result.px,
            py: result.py,
            sx: result.sx,
            sy: result.sy,
            wx: result.wx,
            wy: result.wy,
            eldiv: result.eldiv,
            contact_forces,
            global_forces: loads.output(m, side),
            location,
            areas: result.areas,
            pmax: result.pmax,
            ptmax: result.ptmax,
            elastic_energy: result.elastic_energy,
            frictional_power: result.frictional_power,
            wear: result.wear,
            counts: result.counts,
            normal_converged: result.normal_converged,
            tangential_converged: result.tangential_converged,
        };
        Ok(sol)
    }
}
