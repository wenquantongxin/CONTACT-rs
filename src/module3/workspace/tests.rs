use crate::{
    influence::Convolution,
    module3::*,
    tangential::{GdParams, RollingAlgorithm},
};

fn problem(h: &[f64]) -> PatchProblem<'_> {
    PatchProblem {
        potential: PotentialContact::Grid {
            grid: UniformGrid {
                mx: 13,
                my: 9,
                dx: 1.,
                dy: 1.,
            },
            h,
            xc1: -6.,
            yc1: -4.,
        },
        control: NormalControl::Penetration(0.02),
        creepage: Creepage {
            cksi: 0.0008,
            ceta: -0.001,
            cphi: 0.0002,
        },
        chi: 0.,
        veloc: 20_000.,
        shear_modulus: 82_000.,
        poisson: 0.28,
        fstat: 0.3,
        fkin: 0.3,
        maxgs: 999,
        maxin: 100,
        maxout: 1,
        eps: 1e-5,
    }
}

fn gaps() -> Vec<f64> {
    gaps_at(6.)
}

fn gaps_at(center: f64) -> Vec<f64> {
    (0..117)
        .map(|i| {
            let x = (i % 13) as f64 - center;
            let y = (i / 13) as f64 - 4.;
            0.001 * x * x + 0.003 * y * y
        })
        .collect()
}

fn assert_cold(p: &PatchProblem<'_>, work: &mut ContactWorkspace) {
    let mut cold = ContactWorkspace::new(1, 0);
    cold.algorithm = work.algorithm;
    let a = solve_patch_with_workspace(p, &mut cold).unwrap();
    let b = solve_patch_with_workspace(p, work).unwrap();
    assert_same_patch(&a, &b);
}

// 这些测试使用显式网格，所有输入与输出都应逐位一致。
fn assert_same_patch(a: &PatchResult, b: &PatchResult) {
    assert_eq!(a.grid, b.grid);
    assert_eq!(a.hertz, b.hertz);
    assert_eq!(a.counts, b.counts);
    assert_eq!(a.eldiv, b.eldiv);
    assert_eq!(
        a.contact_forces.map(f64::to_bits),
        b.contact_forces.map(f64::to_bits)
    );
    let scalars = |r: &PatchResult| {
        [
            r.xc1,
            r.yc1,
            r.pen,
            r.pmax,
            r.ptmax,
            r.elastic_energy,
            r.frictional_power,
            r.wear.number,
        ]
        .map(f64::to_bits)
    };
    assert_eq!(scalars(a), scalars(b));
    assert_eq!(a.areas.map(f64::to_bits), b.areas.map(f64::to_bits));
    for (x, y) in [
        (&a.h, &b.h),
        (&a.wx, &b.wx),
        (&a.wy, &b.wy),
        (&a.wear.row_y, &b.wear.row_y),
        (&a.wear.creep_density, &b.wear.creep_density),
        (&a.pn, &b.pn),
        (&a.px, &b.px),
        (&a.py, &b.py),
        (&a.sx, &b.sx),
        (&a.sy, &b.sy),
        (&a.wear.slip_density, &b.wear.slip_density),
    ] {
        assert!(super::same(x, y));
    }
}

#[test]
fn exact_normal_only_reuses_matching_inputs_and_converged_solutions() {
    let h = gaps();
    let mut other = h.clone();
    other[58] = -0.0;
    let mut p = problem(&h);
    let mut w = ContactWorkspace::new(2, 2);
    assert_cold(&p, &mut w);
    p.creepage.cksi = p.creepage.cksi.next_up();
    assert_cold(&p, &mut w);
    assert_eq!(w.stats().normal_hits, 1);
    assert_cold(&problem(&other), &mut w);
    assert_eq!(w.stats().normal_hits, 1);
    p.control = NormalControl::Penetration(0.02_f64.next_up());
    assert_cold(&p, &mut w);
    p.eps *= 0.5;
    assert_cold(&p, &mut w);
    p.maxgs += 1;
    assert_cold(&p, &mut w);
    assert_eq!(w.stats().normal_solves, 5);
    assert_eq!(w.stats().matrix_builds, 1);
    // 旧法向解已被逐出。未收敛的压力不得写入缓存。
    assert_cold(&problem(&h), &mut w);
    assert_eq!(w.stats().normal_hits, 1);
    p.maxgs = 1;
    for _ in 0..2 {
        assert_cold(&p, &mut w);
    }
    assert_eq!(w.stats().normal_unconverged, 2);
    assert_eq!(w.stats().normal_hits, 1);
}

#[test]
fn normals_cross_workers_but_matrices_and_iterations_are_private() {
    let pool = SharedNormalCache::new(4);
    let h = gaps();
    let p = problem(&h);
    let mut first = ContactWorkspace::with_shared_normals(1, pool.clone());
    assert_cold(&p, &mut first);
    std::thread::scope(|scope| {
        for _ in 0..2 {
            let shared = pool.clone();
            scope.spawn(move || {
                let mut w = ContactWorkspace::with_shared_normals(1, shared);
                let mut v = p;
                v.creepage.ceta = 0.;
                assert_cold(&v, &mut w);
                assert_eq!(
                    (
                        w.stats().matrix_builds,
                        w.stats().normal_hits,
                        w.stats().normal_iterations
                    ),
                    (1, 1, 0)
                );
            });
        }
    });
    first.clear();
    first.reset_stats();
    for q in [
        p,
        PatchProblem {
            shear_modulus: 81_000.,
            ..p
        },
        PatchProblem { poisson: 0.27, ..p },
        p,
    ] {
        assert_cold(&q, &mut first);
    }
    assert_eq!(
        (first.stats().matrix_builds, first.stats().normal_hits),
        (4, 2)
    );
    pool.clear();
    assert_cold(&p, &mut first);
    assert_eq!(first.stats().normal_solves, 3);
}

#[test]
fn gd_fft_rebuilds_active_offsets_after_grid_and_support_changes() {
    let h = gaps();
    let mut p = problem(&h);
    let mut w = ContactWorkspace::new(2, 1);
    w.algorithm = RollingAlgorithm::GdSteady(GdParams {
        convolution: Convolution::Fft,
        ..GdParams::performance()
    });
    for pen in [0.02, 0.004, 0.02, 0.017, 0.02] {
        p.control = NormalControl::Penetration(pen);
        assert_cold(&p, &mut w);
    }
    assert!(w.stats().gd.calls >= 5);
    assert_eq!(w.stats().gd.fallbacks, 0);
    w.algorithm = RollingAlgorithm::SteadyGs;
    assert_cold(&p, &mut w);
    assert_eq!(w.stats().normal_hits, 1);
}

const CONVEX: RollingAlgorithm = RollingAlgorithm::ConvexGs {
    omegah: 0.7,
    omegas: 0.9,
};

#[test]
fn interleaved_directions_materials_and_tail_contacts_match_fresh_workspaces() {
    use std::f64::consts::PI;
    let pool = SharedNormalCache::new(4);
    let mut works = [
        ContactWorkspace::new(2, 2),
        ContactWorkspace::with_shared_normals(2, pool.clone()),
        ContactWorkspace::with_shared_normals(1, pool),
    ];
    let gd = RollingAlgorithm::GdSteady(GdParams {
        convolution: Convolution::Fft,
        ..GdParams::performance()
    });
    // 同一网格下，接触区依次移出和移入两侧边界。近零角也要重建 csv。
    for (center, chi, nu) in [
        (6., 0., 0.28),
        (2., 0., 0.28),
        (6., PI, 0.28),
        (10., PI, 0.28),
        (6., 0., 0.28),
        (2., 0.001, 0.28),
        (2., 0., 0.28),
        (2., 0., 0.35),
        (10., PI, 0.35),
        (6., PI, 0.28),
        (6., 0., 0.28),
    ] {
        let h = gaps_at(center);
        let p = PatchProblem {
            chi,
            poisson: nu,
            ..problem(&h)
        };
        for algorithm in [CONVEX, RollingAlgorithm::SteadyGs, gd] {
            let mut cold = ContactWorkspace::new(1, 0);
            cold.algorithm = algorithm;
            let a = solve_patch_with_workspace(&p, &mut cold).unwrap();
            assert_eq!(a.counts.edge_contacts > 0, center != 6.);
            for w in &mut works {
                w.algorithm = algorithm;
                let b = solve_patch_with_workspace(&p, w).unwrap();
                assert_same_patch(&a, &b);
            }
        }
    }
    for w in works {
        assert!(w.stats().normal_hits > 0);
        assert!(w.stats().gd.calls > 0);
        assert!(w.stats().gd.unsupported > 0);
    }
}

#[test]
fn batch_passes_all_normals_but_keeps_both_convex_paths_on_host() {
    use crate::normal::{NormalError, NormalSolution};
    use crate::tangential::TangentialError;
    #[derive(Default)]
    struct Recorder {
        normal: usize,
        tangential: Vec<f64>,
    }
    impl BatchDevice for Recorder {
        fn normal(
            &mut self,
            req: &[NormalRequest],
        ) -> Vec<Option<Result<NormalSolution, NormalError>>> {
            self.normal += req.len();
            HostDevice::default().normal(req)
        }
        fn tangential(
            &mut self,
            req: &[TangentialRequest],
        ) -> Vec<Option<Result<TangentialOutcome, TangentialError>>> {
            self.tangential.extend(req.iter().map(|r| r.creepage.cksi));
            HostDevice::default().tangential(req)
        }
    }
    let h = gaps();
    let tail = gaps_at(2.);
    let mut problems = [problem(&h), problem(&tail), problem(&h), problem(&tail)];
    for (i, p) in problems.iter_mut().enumerate() {
        p.creepage.cksi *= (i + 1) as f64;
    }
    let mut works = problems.map(|_| ContactWorkspace::default());
    works[2].algorithm = CONVEX;
    works[3].algorithm = RollingAlgorithm::GdSteady(GdParams::default());
    let mut recorder = Recorder::default();
    let batch = in_batches(&mut recorder, &mut works, |i, w| {
        solve_patch_with_workspace(&problems[i], w).unwrap()
    });
    assert_eq!(recorder.normal, 4);
    assert_eq!(recorder.tangential, [problems[0].creepage.cksi]);
    assert_eq!(works[3].stats().gd.unsupported, 1);
    assert_eq!(works[3].stats().gd.fallbacks, 1);
    for (i, b) in batch.iter().enumerate() {
        let mut cold = ContactWorkspace {
            algorithm: works[i].algorithm,
            ..Default::default()
        };
        let a = solve_patch_with_workspace(&problems[i], &mut cold).unwrap();
        assert_same_patch(&a, b);
    }
}
