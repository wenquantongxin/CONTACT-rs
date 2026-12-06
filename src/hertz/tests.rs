use super::*;
use std::f64::consts::{FRAC_PI_2, FRAC_PI_4, PI};
use Geometry::{Curvatures, SemiAxes};
use NormalLoad::{Force, Penetration};

fn input(geometry: Geometry, load: NormalLoad) -> Hertz3dInput {
    Hertz3dInput {
        e_star: 12.0,
        epshz: EPSHZ_HZSOL,
        geometry,
        load,
    }
}

fn ulps(actual: f64, expected: f64, limit: u64) {
    assert!(actual.is_finite() && expected.is_finite());
    let distance = actual.to_bits().abs_diff(expected.to_bits());
    assert!(
        distance <= limit,
        "{actual:e} 与 {expected:e} 相差 {distance} ulp，上限 {limit}"
    );
}

fn final_interval(trace: &BisectionTrace) -> (f64, f64) {
    let (mut xl, mut xr) = (0.0, 1.0);
    for &keep_right in &trace.decisions {
        let x = (xl + xr) / 2.0;
        if keep_right {
            xl = x;
        } else {
            xr = x;
        }
    }
    (xl, xr)
}

#[test]
fn elliptic_reference_values_and_endpoints() {
    use elliptic::{assoc_bd, carlson_rd, carlson_rf};

    assert_eq!(assoc_bd(1.0), (FRAC_PI_4, FRAC_PI_4));
    assert_eq!(assoc_bd(0.0), assoc_bd(1.11e-32));
    assert_eq!(
        eli(0.0),
        EllipticTriple {
            eli: 1.0,
            ellipk: FRAC_PI_2,
            ellipe: FRAC_PI_2
        }
    );
    assert_eq!(eli(1.0).eli, 0.0);
    assert_eq!(eli(1.0).ellipe, assoc_bd(0.0).0);

    // 85 位 K、E 按 B=(E−mc·K)/m、D=(K−E)/m 换算后舍入。规格上限为 4 ulp。
    for (mc, b_ref, d_ref) in [
        (1.11e-32, 1.0, 37.1754758413625),
        (1.076173640404503e-25, 1.0, 29.131902111265198),
        (
            1.693205588478908e-14,
            0.9999999999998668,
            16.241078246977466,
        ),
        (0.125, 0.9319060610295248, 1.541690112721819),
        (0.5, 0.847213084793979, 1.006861592507393),
        (0.875, 0.7982858365063864, 0.825380856114641),
    ] {
        let (b, d) = assoc_bd(mc);
        ulps(b, b_ref, 4);
        ulps(d, d_ref, 4);
    }
    let (b, d) = assoc_bd(0.5);
    ulps(b + d, 1.8540746773013719, 4);
    ulps(b + 0.5 * d, 1.3506438810476755, 4);
    ulps(carlson_rf(0.0, 0.5, 1.0), 1.8540746773013719, 4);
    ulps(carlson_rf(1.0, 2.0, 4.0), 0.6850858166334359, 4);
    ulps(carlson_rd(1.0, 2.0, 4.0), 0.21838072549338966, 4);
}

#[test]
fn curvature_ratio_uses_mc_times_d_over_b() {
    let g = 1e-4_f64;
    let k = (1.0 - g * g).sqrt();
    let mc = 1.0 - k * k;
    let (b, d) = elliptic::assoc_bd(mc);
    let trip = eli(k);
    assert_eq!(trip.ellipk, b + d);
    assert_eq!(trip.ellipe, b + mc * d);
    assert_eq!(trip.eli, mc * d / b);
    // 在此轴比下，E 舍入后再减 B 会损失有效位。
    assert_ne!(trip.eli, (trip.ellipe - b) / b);
}

#[test]
fn carlson_domain_symmetry_and_scale() {
    use elliptic::{carlson_rd, carlson_rf};

    ulps(carlson_rf(1.0, 1.0, 0.0), FRAC_PI_2, 4);
    ulps(carlson_rd(0.0, 1.0, 1.0), 3.0 * FRAC_PI_4, 4);
    assert_eq!(carlson_rf(0.0, 0.0, 1.0), f64::INFINITY);
    assert_eq!(carlson_rd(1.0, 2.0, 0.0), f64::INFINITY);
    assert!(carlson_rf(-1.0, 2.0, 1.0).is_nan());
    assert!(carlson_rd(f64::NAN, 1.0, 1.0).is_nan());
    // R_F、R_D 各为 −1/2 和 −3/2 次齐次。二的整数次幂缩放没有舍入误差。
    let scale = 2.0_f64.powi(-600);
    ulps(
        carlson_rf(2.0 * scale, 4.0 * scale, scale),
        0.6850858166334359 * 2.0_f64.powi(300),
        4,
    );
    ulps(
        carlson_rd(2.0 * scale, scale, 4.0 * scale),
        0.21838072549338966 * 2.0_f64.powi(900),
        4,
    );
    assert_eq!(
        carlson_rf(f64::MAX, f64::MAX, f64::MAX),
        1.0 / f64::MAX.sqrt()
    );
}

#[test]
fn bisection_records_the_last_evaluated_midpoint() {
    let (trip, trace) = bisect_modulus(eli(0.5).eli, 0.125).unwrap();
    assert_eq!(trace.decisions, [true, false, false]);
    assert_eq!(trace.iterations, 3);
    assert_eq!(trace.x, 0.625);
    assert_eq!(trip, eli(trace.x));
    for (eps, count) in [(EPSHZ_HZSOL, 30), (EPSHZ_SNORM, 20)] {
        let (_, trace) = bisect_modulus(0.0, eps).unwrap();
        assert_eq!(trace.iterations, count);
        assert!(trace.decisions.iter().all(|&keep_right| keep_right));
    }
    let (_, trace) = bisect_modulus(0.5, f64::from_bits(1)).unwrap();
    let (xl, xr) = final_interval(&trace);
    assert!(xr.to_bits().abs_diff(xl.to_bits()) <= 1);
}

#[test]
fn circular_closed_form_for_all_four_controls() {
    // rho=8，c³=3F·rho/(8E*)=8，pen=2c²/rho=1。兼容二分的末点可能略偏离圆形。
    for geometry in [
        Curvatures {
            a1: 0.125,
            b1: 0.125,
        },
        SemiAxes { aa: 2.0, bb: 2.0 },
    ] {
        for load in [Force(32.0), Penetration(1.0)] {
            let args = input(geometry, load);
            let (s, t) = hertz3d_traced(&args).unwrap();
            assert_eq!(s, hertz3d(&args).unwrap());
            for (v, expected) in [
                (s.a1, 0.125),
                (s.b1, 0.125),
                (s.aa, 2.0),
                (s.bb, 2.0),
                (s.cp, 2.0),
                (s.rho, 8.0),
                (s.pen, 1.0),
                (s.fn_total, 32.0),
                (s.aspect_ratio(), 1.0),
                (s.max_pressure(), 12.0 / PI),
            ] {
                ulps(v, expected, 8);
            }
            assert!(t.zbla);
            assert!(!t.penetration_clamped);
            assert_eq!(t.bisection.is_some(), matches!(geometry, Curvatures { .. }));
        }
    }
}

#[test]
fn empty_contact_and_given_quantities() {
    for load in [
        Force(0.0),
        Force(-0.0),
        Penetration(-1.0),
        Penetration(-0.0),
    ] {
        let args = input(Curvatures { a1: TINY, b1: 0.01 }, load);
        let (s, t) = hertz3d_traced(&args).unwrap();
        assert_eq!((s.a1, s.b1), (TINY, 0.01));
        assert_eq!((s.cp, s.aa, s.bb, s.fn_total), (0.0, 0.0, 0.0, 0.0));
        assert_eq!((s.aspect_ratio(), s.max_pressure()), (1.0, 0.0));
        assert!(!t.penetration_clamped);
        match load {
            Penetration(p) => assert_eq!(s.pen.to_bits(), p.to_bits()),
            Force(f) => {
                assert_eq!(s.fn_total.to_bits(), f.to_bits());
                assert_eq!(s.pen, 0.0);
            }
        }
        assert_eq!(
            Hertz3dSolution {
                aa: TINY,
                bb: TINY / 2.0,
                ..s
            }
            .aspect_ratio(),
            1.0
        );
        assert_eq!(
            Hertz3dSolution {
                aa: 0.0,
                bb: 1.0,
                ..s
            }
            .max_pressure(),
            0.0
        );
        assert_eq!(
            Hertz3dSolution {
                aa: 1.0,
                bb: 0.0,
                ..s
            }
            .max_pressure(),
            0.0
        );
    }
}

#[test]
fn penetration_floor_is_specific_to_prescribed_axes() {
    let axes = SemiAxes { aa: 2.0, bb: 1.0 };
    for p in [PENMIN / 2.0, PENMIN, 2.0 * PENMIN] {
        let (s, t) = hertz3d_traced(&input(axes, Penetration(p))).unwrap();
        assert_eq!((s.aa, s.bb), (2.0, 1.0));
        assert_eq!(s.pen, p.max(PENMIN));
        assert_eq!(t.penetration_clamped, p < PENMIN);
        assert_eq!(t.bisection, None);
        let (s, t) =
            hertz3d_traced(&input(Curvatures { a1: 1.0, b1: 2.0 }, Penetration(p))).unwrap();
        assert_eq!(s.pen, p);
        assert!(!t.penetration_clamped);
    }
}

#[test]
fn geometry_round_trip_within_the_final_bisection_interval() {
    for load in [Force(32.0), Penetration(1.0)] {
        let (axes, reference) =
            hertz3d_traced(&input(SemiAxes { aa: 1.5, bb: 3.0 }, load)).unwrap();
        let args = input(
            Curvatures {
                a1: axes.a1,
                b1: axes.b1,
            },
            load,
        );
        let (recovered, trace) = hertz3d_traced(&args).unwrap();
        // 协议 T5：以实际二分区间限定模数，再通过 g=√(1−k²) 限定半轴比。
        let (xl, xr) = final_interval(trace.bisection.as_ref().unwrap());
        assert!((xl..=xr).contains(&reference.k));
        let low_g = (1.0 - xr * xr).sqrt();
        let high_g = (1.0 - xl * xl).sqrt();
        // 对 sqrtg 的乘除会让实际 aa/bb 在区间端点再舍入几次。
        let ratio = recovered.aspect_ratio();
        ulps(ratio, ratio.clamp(low_g, high_g), 4);
    }
    let (flat, trace) =
        hertz3d_traced(&input(SemiAxes { aa: 1.0, bb: 1e-12 }, Force(1.0))).unwrap();
    assert_eq!((trace.g, trace.k, trace.y), (1e-12, 1.0, 0.0));
    assert_eq!(flat.a1, 0.0);
}

// 固定种子的 SplitMix64。取高 53 位构造 [0,1) 内的双精度数。
struct Samples(u64);

impl Samples {
    fn next(&mut self) -> f64 {
        self.0 = self.0.wrapping_add(0x9e3779b97f4a7c15);
        let mut v = self.0;
        v = (v ^ (v >> 30)).wrapping_mul(0xbf58476d1ce4e5b9);
        v = (v ^ (v >> 27)).wrapping_mul(0x94d049bb133111eb);
        ((v ^ (v >> 31)) >> 11) as f64 / (1_u64 << 53) as f64
    }
}

#[test]
fn axis_exchange_force_homogeneity_and_load_round_trips() {
    let mut samples = Samples(20261206);
    for _ in 0..64 {
        let a1 = 0.001 + 0.02 * samples.next();
        let b1 = 0.001 + 0.02 * samples.next();
        let f = 500.0 + 4500.0 * samples.next();
        let args = Hertz3dInput {
            e_star: 80_000.0,
            ..input(Curvatures { a1, b1 }, Force(f))
        };
        let (s, t) = hertz3d_traced(&args).unwrap();
        let swapped = Hertz3dSolution {
            a1: b1,
            b1: a1,
            aa: s.bb,
            bb: s.aa,
            ..s
        };
        let (reverse, reverse_trace) = hertz3d_traced(&Hertz3dInput {
            geometry: Curvatures { a1: b1, b1: a1 },
            ..args
        })
        .unwrap();
        assert_eq!(reverse, swapped);
        assert_eq!(reverse_trace.bisection, t.bisection);
        assert_ne!(t.zbla, reverse_trace.zbla);
        assert_eq!(s.aa < s.bb, a1 > b1);
        let scaled = hertz3d(&Hertz3dInput {
            load: Force(8.0 * f),
            ..args
        })
        .unwrap();
        // 协议 T5：F×8 时半轴×2、压入量×4，载荷往返允许 8 ulp。
        for (v, expected) in [
            (scaled.aa, 2.0 * s.aa),
            (scaled.bb, 2.0 * s.bb),
            (scaled.cp, 2.0 * s.cp),
            (scaled.pen, 4.0 * s.pen),
        ] {
            ulps(v, expected, 8);
        }
        for geometry in [args.geometry, SemiAxes { aa: s.aa, bb: s.bb }] {
            let args = Hertz3dInput { geometry, ..args };
            let forced = hertz3d(&args).unwrap();
            let pressed = hertz3d(&Hertz3dInput {
                load: Penetration(forced.pen),
                ..args
            })
            .unwrap();
            for (v, expected) in [
                (pressed.fn_total, f),
                (pressed.rho, forced.rho),
                (pressed.cp, forced.cp),
                (pressed.aa, forced.aa),
                (pressed.bb, forced.bb),
                (pressed.a1, forced.a1),
                (pressed.b1, forced.b1),
            ] {
                ulps(v, expected, 8);
            }
            let restored = hertz3d(&Hertz3dInput {
                load: Force(pressed.fn_total),
                ..args
            })
            .unwrap();
            ulps(restored.pen, pressed.pen, 8);
        }
        for load in [Force(f), Penetration(s.pen)] {
            let solve_axes = |aa, bb| {
                hertz3d(&Hertz3dInput {
                    geometry: SemiAxes { aa, bb },
                    load,
                    ..args
                })
                .unwrap()
            };
            let axes = solve_axes(s.aa, s.bb);
            assert_eq!(
                solve_axes(s.bb, s.aa),
                Hertz3dSolution {
                    a1: axes.b1,
                    b1: axes.a1,
                    aa: s.bb,
                    bb: s.aa,
                    ..axes
                }
            );
        }
    }
}
