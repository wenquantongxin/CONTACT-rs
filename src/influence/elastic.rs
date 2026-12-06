use super::{ElasticParams, GridSpec, InfluenceError, InfluenceMatrix};
use std::f64::consts::PI;

#[derive(Clone, Copy, Default)]
struct Corner {
    x: f64,
    y: f64,
    r: f64,
    // uz、vz 存放带 e2·ak 的角点原函数，四角累加后才得到单元系数。
    uz: f64,
    vz: f64,
    ylx2x1: f64,
}

fn try_filled<T: Clone>(len: usize, value: T) -> Result<Vec<T>, InfluenceError> {
    let mut data = Vec::new();
    data.try_reserve_exact(len)
        .map_err(|_| InfluenceError::GridTooLarge)?;
    data.resize(len, value);
    Ok(data)
}

fn coordinate(index: isize, spacing: f64, shift: f64) -> f64 {
    // real(ix) 和 real(iy) 先转成 Fortran 默认实数，再与双精度间距相乘。
    f64::from(index as f32) * spacing + shift - 0.5 * spacing
}

fn edge_log(weight: f64, start: f64, end: f64, tolx: f64) -> f64 {
    if start.abs().min(end.abs()) < tolx {
        0.0
    } else {
        weight * (end / start).ln()
    }
}

fn fill_row(row: &mut [Corner], grid: GridSpec, iy: isize, coupling: Option<f64>, tolx: f64) {
    let y = coordinate(iy, grid.dy, grid.yshift);
    let tolx2 = grid.dx * 1e-20;
    for (i, corner) in row.iter_mut().enumerate() {
        let x = coordinate(i as isize - grid.mx as isize, grid.dx, grid.xshift);
        let r = (x * x + y * y).sqrt();
        let (uz, vz) = if let Some(scale) = coupling {
            let alr = r.ln();
            let atyx = (y / (x + tolx2)).atan();
            let atxy = (x / (y + tolx2)).atan();
            (scale * (y * alr + x * atyx), scale * (x * alr + y * atxy))
        } else {
            (0.0, 0.0)
        };
        *corner = Corner {
            x,
            y,
            r,
            uz,
            vz,
            ylx2x1: 0.0,
        };
    }
    // ylx2x1 属于从当前角点到右侧角点的水平边（:560–568）。
    for i in 0..row.len() - 1 {
        let start = row[i].x + row[i].r;
        let end = row[i + 1].x + row[i + 1].r;
        row[i].ylx2x1 = edge_log(y, start, end, tolx);
    }
}

fn xly2y1(lower: &Corner, upper: &Corner, tolx: f64) -> f64 {
    edge_log(lower.x, lower.y + lower.r, upper.y + upper.r, tolx)
}

fn corner_sum(lower_left: f64, upper_left: f64, lower_right: f64, upper_right: f64) -> f64 {
    // 从正零起，沿用 :500–503、523–542 的累加顺序，包括零的符号。
    0.0 - lower_left + upper_left + lower_right - upper_right
}

/// 计算单位均布面力作用下两体的相对位移系数（`m_visc.f90:431–604`）。
/// `my == 1` 时 `iy == -1` 的一行全为零。若角点与原点重合且耦合已开启，
/// 相邻单元的切向与法向耦合系数会出现 NaN（`m_visc.f90:472–475,507–542`）。
/// 输入不满足有限性、网格或分配要求时返回 [`InfluenceError`]。
pub fn elastic_piecewise_constant(
    params: ElasticParams,
    grid: GridSpec,
) -> Result<InfluenceMatrix, InfluenceError> {
    if ![
        params.ak,
        params.nu,
        grid.dx,
        grid.dy,
        grid.xshift,
        grid.yshift,
    ]
    .iter()
    .all(|v| v.is_finite())
    {
        return Err(InfluenceError::NonFiniteInput);
    }
    if grid.mx == 0 || grid.my == 0 {
        return Err(InfluenceError::EmptyGrid);
    }
    if grid.dx <= 0.0 || grid.dy <= 0.0 {
        return Err(InfluenceError::NonPositiveSpacing);
    }

    let cells = grid
        .mx
        .checked_mul(grid.my)
        .and_then(|n| n.checked_mul(4))
        .ok_or(InfluenceError::GridTooLarge)?;
    let len = cells.checked_mul(9).ok_or(InfluenceError::GridTooLarge)?;
    let mut cf = try_filled(len, 0.0)?;
    let width = 2 * grid.mx;
    let mut lower = try_filled(width + 1, Corner::default())?;
    let mut upper = try_filled(width + 1, Corner::default())?;

    let e1 = (1.0 - params.nu) / PI;
    let e2 = 1.0 / PI;
    let e3 = params.nu / PI;
    let coupling = (params.ak.abs() >= 1e-6).then_some(e2 * params.ak);
    let tolx = grid.dx * 1e-10;
    let my = grid.my as isize;
    let iy0 = if my == 1 { 0 } else { -my };

    // 相邻单元共享角点及边积分，只需保留当前行及上一行。
    fill_row(&mut lower, grid, iy0, coupling, tolx);
    for iy in iy0..my {
        fill_row(&mut upper, grid, iy + 1, coupling, tolx);
        let row_start = (iy + my) as usize * width;
        let mut left = xly2y1(&lower[0], &upper[0], tolx);
        for i in 0..width {
            let (lower_left, upper_left) = (&lower[i], &upper[i]);
            let (lower_right, upper_right) = (&lower[i + 1], &upper[i + 1]);
            let right = xly2y1(lower_right, upper_right, tolx);
            let (bottom, top) = (lower_left.ylx2x1, upper_left.ylx2x1);

            let vx = corner_sum(
                e3 * lower_left.r,
                e3 * upper_left.r,
                e3 * lower_right.r,
                e3 * upper_right.r,
            );
            let (uz, vz) = if coupling.is_some() {
                (
                    corner_sum(lower_left.uz, upper_left.uz, lower_right.uz, upper_right.uz),
                    corner_sum(lower_left.vz, upper_left.vz, lower_right.vz, upper_right.vz),
                )
            } else {
                (0.0, 0.0)
            };
            let wz = 0.0 - e1 * (left + bottom) + e1 * (right + top);
            let ux = 0.0 - (e1 * left + e2 * bottom) + (e1 * right + e2 * top);
            let vy = 0.0 - (e1 * bottom + e2 * left) + (e1 * top + e2 * right);

            // 每组三项共用同一面力分量 jk，组内依次为 x、y、z 位移。
            let components = [ux, vx, -uz, vx, vy, -vz, uz, vz, wz];
            for (plane, value) in cf.chunks_exact_mut(cells).zip(components) {
                plane[row_start + i] = value;
            }
            left = right;
        }
        std::mem::swap(&mut lower, &mut upper);
    }
    Ok(InfluenceMatrix {
        mx: grid.mx,
        my: grid.my,
        dx: grid.dx,
        dy: grid.dy,
        cf,
    })
}

#[cfg(test)]
mod tests {
    use super::{coordinate, edge_log};

    #[test]
    fn integer_offsets_use_fortran_default_real_precision() {
        for sign in [-1, 1] {
            let ix = sign * 16_777_217;
            assert_eq!(coordinate(ix, 1.0, 0.5), (sign * 16_777_216) as f64);
        }
    }

    #[test]
    fn edge_log_applies_a_strict_cutoff_at_either_endpoint() {
        let tol = 1e-10_f64;
        let below = f64::from_bits(tol.to_bits() - 1);
        assert_eq!(edge_log(1.0, tol, 2.0 * tol, tol), 2.0_f64.ln());
        assert_eq!(edge_log(1.0, 2.0 * tol, tol, tol), 0.5_f64.ln());
        assert_eq!(edge_log(1.0, below, 2.0 * tol, tol), 0.0);
        assert_eq!(edge_log(1.0, 2.0 * tol, below, tol), 0.0);
    }
}
