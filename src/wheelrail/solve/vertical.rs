use super::super::search::SearchMode;
use super::{
    brent::Table,
    position::{evaluate, Evaluation},
    *,
};
use crate::hertz::{hertz3d, Geometry, Hertz3dInput, NormalLoad};

struct Estimate {
    z: f64,
    slope: f64,
    use_power: bool,
    terms: Vec<PowerLawTerm>,
}

fn power_law(
    p: &WheelRailProblem<'_>,
    eval: &Evaluation,
    z: f64,
    table: &Table,
    k: usize,
    target: f64,
    was_complete: &mut bool,
) -> Result<Estimate, WheelRailError> {
    if eval.models.is_empty() {
        return Ok(Estimate {
            z: 0.,
            slope: 0.,
            use_power: false,
            terms: vec![],
        });
    }
    let mut terms = Vec::with_capacity(eval.models.len());
    let mut trig = Vec::with_capacity(eval.models.len());
    let limit = std::f64::consts::FRAC_PI_2 - 0.001;
    let e_star = p.params.settings()?.e_star();
    for model in &eval.models {
        let (c, fs) = if let Some(solved) = model.solved {
            solved
        } else {
            let [a1, b1] = model.curvature;
            let hz = hertz3d(&Hertz3dInput {
                e_star,
                epshz: p.params.eps,
                geometry: Geometry::Curvatures { a1, b1 },
                load: NormalLoad::Force(1e4),
            })?;
            (
                hz.fn_total / hz.pen.max(1e-9).powf(1.5),
                p.params.fstat * model.angle.sin(),
            )
        };
        terms.push(PowerLawTerm {
            near_miss: model.near,
            index: model.index,
            alpha: p.side.sign() * model.angle,
            c,
            fs,
            z_contact: z + model.gap,
        });
        trig.push(model.angle.clamp(-limit, limit).sin_cos());
    }
    let mut x = z.max(table.xmin() + 1e-3);
    let mut slope = 0.;
    let mut complete = false;
    for _ in 0..20 {
        complete = true;
        slope = 0.;
        let mut fz = 0.;
        for ((model, t), &(s, c)) in eval.models.iter().zip(&terms).zip(&trig) {
            let pen = (x - z - model.gap) * c;
            if pen >= 1e-9 {
                complete &= !model.near && model.solved.is_some();
            }
            let pen = pen.max(1e-9);
            fz += (t.fs * s + c) * t.c * pen.powf(1.5);
            slope += 1.5 * (t.fs * s + c) * t.c * pen.sqrt() * c;
        }
        let res = target - fz;
        x += res / slope;
        if res.abs() <= 1e-3 {
            break;
        }
    }
    let use_power = !table.bracketed() && (k <= 1 || x > z) && (!*was_complete || !complete);
    *was_complete = complete;
    if use_power && (x - z).abs() < p.params.eps {
        x = if x > z {
            z + 1.1 * p.params.eps
        } else {
            z - 1.1 * p.params.eps
        };
    }
    if use_power && !x.is_finite() {
        return Err(WheelRailError::NonFiniteIterate);
    }
    Ok(Estimate {
        z: x,
        slope,
        use_power,
        terms,
    })
}

/// 在指定轨道系竖向力下迭代一侧轮对高度。返回最后实际评估的解和每一步的分支、
/// 幂律项与逐斑计数（m_wr_totforce.f90:883–1235，m_wr_brentmeth.f90:659–864）。
/// 高度迭代返回 `Ok` 时，各斑仍可能未收敛，须逐斑检查 `normal_converged` 和 `tangential_converged`。
pub fn solve_vertical_force(
    p: &WheelRailProblem<'_>,
    fz: f64,
) -> Result<VerticalForceSolution, WheelRailError> {
    let p = &p.checked()?;
    if !fz.is_finite() {
        return Err(WheelRailError::InvalidInput);
    }
    if fz < 1e-9 {
        return Ok(VerticalForceSolution {
            z: 0.,
            solution: PositionSolution {
                patches: vec![],
                near_misses: vec![],
                has_overlap: false,
                gap_min: 0.,
                global_forces: [0.; 24],
            },
            iterates: vec![],
            status: ZStatus::ZeroForce,
            jump_detected: false,
        });
    }
    let mut z = 0.;
    let mut work = crate::module3::ContactWorkspace::new(1, 0);
    let mut eval = evaluate(p, z, SearchMode::ForceStart, &[], None, &mut work)?;
    let mut iterates = vec![];
    let mut jump = false;
    let mut status = ZStatus::NoContact;
    if eval.position.has_overlap {
        let start = eval.position.gap_min;
        let mut table = Table::start(start, fz)?;
        iterates.push(ZIterate {
            k: 0,
            step: ZStep::Start,
            is_complete: None,
            z: start,
            fz: 0.,
            npatch: eval.models.iter().filter(|m| !m.near).count(),
            counts: vec![],
            power_law: vec![],
        });
        let mut complete = false;
        let mut ftol = 0.;
        for k in 1..=p.params.maxnr.max(1) {
            let pred = power_law(p, &eval, z, &table, k, fz, &mut complete)?;
            let (x, step) = if k == 1 || pred.use_power {
                let x = if k == 1 {
                    pred.z.max(start + 0.001)
                } else {
                    pred.z
                };
                (
                    x,
                    if pred.use_power {
                        ZStep::PowerLaw
                    } else {
                        ZStep::Start
                    },
                )
            } else {
                let (x, b) = table.next(pred.slope, p.params.eps);
                (x, ZStep::Brent(b))
            };
            if !x.is_finite() {
                return Err(WheelRailError::NonFiniteIterate);
            }
            if x > 1.1 * p.wheelset.nominal_radius {
                return Err(WheelRailError::HeightLimit);
            }
            z = x;
            eval = evaluate(
                p,
                z,
                SearchMode::Force,
                &eval.position.patches,
                None,
                &mut work,
            )?;
            let force = eval.position.global_forces[2];
            let res = force - fz;
            table.add(z, res)?;
            iterates.push(ZIterate {
                k,
                step,
                is_complete: pred.use_power.then_some(complete),
                z,
                fz: res + fz,
                npatch: eval.position.patches.len(),
                counts: eval.position.patches.iter().map(|p| p.counts).collect(),
                power_law: pred.terms,
            });
            if k == 1 {
                if !eval.position.has_overlap
                    || !eval
                        .position
                        .patches
                        .first()
                        .is_some_and(|p| p.contact_forces[0] >= 1e-6)
                {
                    break;
                }
                ftol = table.force_tolerance(fz, p.params.eps);
            }
            jump = table.jump();
            if table.converged(ftol, p.params.eps) {
                status = ZStatus::Converged;
                break;
            }
            status = ZStatus::ToleranceNotMet;
            if jump {
                break;
            }
        }
    }
    eval.position.remove_empty();
    Ok(VerticalForceSolution {
        z,
        solution: eval.position,
        iterates,
        status,
        jump_detected: jump,
    })
}
