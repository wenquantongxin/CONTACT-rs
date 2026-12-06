use super::*;
use std::f64::consts::PI;

const MATERIAL: ElasticParams = ElasticParams { ak: 0.2, nu: 0.28 };
const GRID: GridSpec = GridSpec {
    mx: 4,
    my: 3,
    dx: 0.75,
    dy: 1.25,
    xshift: 0.0,
    yshift: 0.0,
};

#[test]
fn column_major_layout_and_component_signs() {
    let grid = GridSpec {
        xshift: 0.17,
        yshift: -0.23,
        ..GRID
    };
    let m = elastic_piecewise_constant(MATERIAL, grid).unwrap();
    assert_eq!((m.mx(), m.my()), (grid.mx, grid.my));
    let mx = grid.mx as isize;
    let my = grid.my as isize;
    let mut flat = m.as_fortran_slice().iter();
    for jk in 1..=3 {
        for ik in 1..=3 {
            for iy in -my..my {
                for ix in -mx..mx {
                    assert_eq!(
                        flat.next().unwrap().to_bits(),
                        m.get(ix, iy, ik, jk).to_bits()
                    );
                }
            }
        }
    }
    assert!(flat.next().is_none());
    for iy in -my..my {
        for ix in -mx..mx {
            assert_eq!(m.get(ix, iy, 1, 2).to_bits(), m.get(ix, iy, 2, 1).to_bits());
            for k in 1..=2 {
                assert_eq!(
                    m.get(ix, iy, 3, k).to_bits(),
                    (-m.get(ix, iy, k, 3)).to_bits()
                );
            }
        }
    }
    // 当整个单元位于观测点的左下方，uv 为正，正 K 的 uz、vz 均为负。
    assert!(m.get(2, 1, 2, 1) > 0.0);
    assert!(m.get(2, 1, 1, 3) < 0.0);
    assert!(m.get(2, 1, 2, 3) < 0.0);
}

#[test]
fn coupling_switch_includes_both_thresholds() {
    let threshold = 1e-6_f64;
    let below = f64::from_bits(threshold.to_bits() - 1);
    for ak in [0.0, below, -below] {
        let m = elastic_piecewise_constant(ElasticParams { ak, ..MATERIAL }, GRID).unwrap();
        for iy in -(GRID.my as isize)..GRID.my as isize {
            for ix in -(GRID.mx as isize)..GRID.mx as isize {
                for k in 1..=2 {
                    assert_eq!(m.get(ix, iy, k, 3).to_bits(), 0.0_f64.to_bits());
                    assert_eq!(m.get(ix, iy, 3, k).to_bits(), (-0.0_f64).to_bits());
                }
            }
        }
    }
    for ak in [threshold, -threshold] {
        let m = elastic_piecewise_constant(ElasticParams { ak, ..MATERIAL }, GRID).unwrap();
        for k in 1..=2 {
            assert!(m.get(1, 1, k, 3) * ak < 0.0);
        }
    }
}

#[test]
fn single_row_fft_padding_stays_positive_zero() {
    let grid = GridSpec { my: 1, ..GRID };
    let m = elastic_piecewise_constant(MATERIAL, grid).unwrap();
    for jk in 1..=3 {
        for ik in 1..=3 {
            for ix in -(grid.mx as isize)..grid.mx as isize {
                assert_eq!(m.get(ix, -1, ik, jk).to_bits(), 0.0_f64.to_bits());
            }
        }
    }
    assert!(m.get(0, 0, 3, 3) > 0.0);
}

#[test]
fn unshifted_rectangular_grid_has_spatial_reflection_symmetry() {
    let m = elastic_piecewise_constant(MATERIAL, GRID).unwrap();
    // 吸收角点对数、差分的舍入，并按系数的长度量纲缩放。
    let tol = 128.0 * f64::EPSILON * (GRID.dx + GRID.dy);
    let mx = GRID.mx as isize;
    let my = GRID.my as isize;
    for iy in (1 - my)..my {
        for ix in (1 - mx)..mx {
            for (ik, jk, sign) in [(3, 3, 1.0), (1, 1, 1.0), (2, 2, 1.0), (2, 1, -1.0)] {
                let reflected = sign * m.get(ix, iy, ik, jk);
                assert!((m.get(-ix, iy, ik, jk) - reflected).abs() <= tol);
                assert!((m.get(ix, -iy, ik, jk) - reflected).abs() <= tol);
            }
        }
    }
}

#[test]
fn square_self_coefficient_matches_closed_form() {
    for side in [0.125, 1.0, 2.5] {
        let grid = GridSpec {
            dx: side,
            dy: side,
            ..GRID
        };
        let m = elastic_piecewise_constant(MATERIAL, grid).unwrap();
        let wz = (1.0 - MATERIAL.nu) / PI * 4.0 * (1.0 + 2.0_f64.sqrt()).ln() * side;
        assert!((m.get(0, 0, 3, 3) - wz).abs() <= 8.0 * f64::EPSILON * wz);
    }
}

#[test]
fn half_cell_shifts_confine_the_origin_singularity_to_coupling() {
    let xshift = 0.5 * GRID.dx;
    let yshift = 0.5 * GRID.dy;
    for grid in [GridSpec { xshift, ..GRID }, GridSpec { yshift, ..GRID }] {
        let m = elastic_piecewise_constant(MATERIAL, grid).unwrap();
        assert!(m.as_fortran_slice().iter().all(|v| v.is_finite()));
    }
    let grid = GridSpec {
        xshift,
        yshift,
        ..GRID
    };
    let m = elastic_piecewise_constant(MATERIAL, grid).unwrap();
    for iy in -(grid.my as isize)..grid.my as isize {
        for ix in -(grid.mx as isize)..grid.mx as isize {
            let touches_origin = (-1..=0).contains(&ix) && (-1..=0).contains(&iy);
            for ik in 1..=3 {
                for jk in 1..=3 {
                    let value = m.get(ix, iy, ik, jk);
                    if touches_origin && ((ik == 3) != (jk == 3)) {
                        assert!(value.is_nan());
                    } else {
                        assert!(value.is_finite());
                    }
                }
            }
        }
    }
    let uncoupled = elastic_piecewise_constant(
        ElasticParams {
            ak: 0.0,
            ..MATERIAL
        },
        grid,
    )
    .unwrap();
    assert!(uncoupled.as_fortran_slice().iter().all(|v| v.is_finite()));
}

#[test]
fn input_errors_and_allocation_limits() {
    for v in [f64::NAN, f64::INFINITY, f64::NEG_INFINITY] {
        for (p, g) in [
            (ElasticParams { ak: v, ..MATERIAL }, GRID),
            (ElasticParams { nu: v, ..MATERIAL }, GRID),
            (MATERIAL, GridSpec { dx: v, ..GRID }),
            (MATERIAL, GridSpec { dy: v, ..GRID }),
            (MATERIAL, GridSpec { xshift: v, ..GRID }),
            (
                MATERIAL,
                GridSpec {
                    yshift: v,
                    mx: 0,
                    ..GRID
                },
            ),
        ] {
            assert_eq!(
                elastic_piecewise_constant(p, g),
                Err(InfluenceError::NonFiniteInput)
            );
        }
    }
    for (mx, my) in [(0, 1), (1, 0)] {
        let g = GridSpec {
            mx,
            my,
            dx: 0.0,
            ..GRID
        };
        assert_eq!(
            elastic_piecewise_constant(MATERIAL, g),
            Err(InfluenceError::EmptyGrid)
        );
    }
    for (dx, dy) in [(0.0, 1.0), (1.0, -0.0), (-0.1, 1.0), (1.0, -0.1)] {
        let g = GridSpec { dx, dy, ..GRID };
        assert_eq!(
            elastic_piecewise_constant(MATERIAL, g),
            Err(InfluenceError::NonPositiveSpacing)
        );
    }
    // 最后一组的元素数可用 usize 表示，但 f64 缓冲区的字节数超出容量上限。
    for (mx, my) in [(usize::MAX, 2), (1, usize::MAX), (usize::MAX / 36, 1)] {
        let g = GridSpec { mx, my, ..GRID };
        assert_eq!(
            elastic_piecewise_constant(MATERIAL, g),
            Err(InfluenceError::GridTooLarge)
        );
    }
    assert!(elastic_piecewise_constant(ElasticParams { nu: 1.5, ak: -2.0 }, GRID).is_ok());
}

#[test]
fn get_reports_the_invalid_index() {
    let m = elastic_piecewise_constant(MATERIAL, GRID).unwrap();
    for (ix, iy, ik, jk, name) in [
        (-5, 0, 1, 1, "ix="),
        (4, 0, 1, 1, "ix="),
        (0, -4, 1, 1, "iy="),
        (0, 3, 1, 1, "iy="),
        (0, 0, 0, 1, "ik="),
        (0, 0, 4, 1, "ik="),
        (0, 0, 1, 0, "jk="),
        (0, 0, 1, 4, "jk="),
    ] {
        let panic = std::panic::catch_unwind(|| m.get(ix, iy, ik, jk)).unwrap_err();
        assert!(panic.downcast_ref::<String>().unwrap().contains(name));
    }
}
