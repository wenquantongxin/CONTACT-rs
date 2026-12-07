use super::{
    grid::{buffer, Grid},
    GeometryError, Vec3,
};

// 角点顺序依次为左下、右下、右上、左上（m_interp_sub.f90:658-718）。
fn corners(nodes: &[Vec3], nx: usize, i: usize, j: usize) -> [Vec3; 4] {
    let k = j * nx + i;
    [nodes[k], nodes[k + 1], nodes[k + nx + 1], nodes[k + nx]]
}

fn logical_uv([a, b, c, d]: [Vec3; 4], x: f64, y: f64) -> Option<(f64, f64)> {
    let ab = b - a;
    let ad = d - a;
    let mix = (c - b) - ad;
    let (mut u, mut v) = (0.5, 0.5);
    for _ in 0..20 {
        let fx = a.x + ab.x * u + ad.x * v + mix.x * u * v - x;
        let fy = a.y + ab.y * u + ad.y * v + mix.y * u * v - y;
        let j11 = ab.x + mix.x * v;
        let j12 = ad.x + mix.x * u;
        let j21 = ab.y + mix.y * v;
        let j22 = ad.y + mix.y * u;
        let det = j11 * j22 - j21 * j12;
        if det == 0. {
            return None;
        }
        let du = -(j22 * fx - j12 * fy) / det;
        let dv = -(-j21 * fx + j11 * fy) / det;
        u += du;
        v += dv;
        if du.abs().max(dv.abs()) <= 1e-8 {
            break;
        }
    }
    (u.is_finite() && v.is_finite()).then_some((u, v))
}

pub(super) fn heights(
    nodes: &[Vec3],
    nx: usize,
    grid: &Grid,
) -> Result<Vec<Option<f64>>, GeometryError> {
    let ny = nodes.len() / nx;
    let mut out = buffer(grid.len)?;
    out.resize(grid.len, None);
    if nx < 2 || ny < 2 {
        return Ok(out);
    }
    let middle = |n: usize| ((n - 1) / 2).max(1) - 1;
    let [a, b, _, d] = corners(nodes, nx, middle(nx), middle(ny));
    let sense = if (b - a).cross(d - a).z >= 0. {
        1.
    } else {
        -1.
    };
    for j in 0..ny - 1 {
        for i in 0..nx - 1 {
            let cell = corners(nodes, nx, i, j);
            let mut xmin = cell[0].x;
            let mut xmax = xmin;
            let mut ymin = cell[0].y;
            let mut ymax = ymin;
            let mut edges = [(0., 0., 0.); 4];
            for (k, &p) in cell.iter().enumerate() {
                xmin = xmin.min(p.x);
                xmax = xmax.max(p.x);
                ymin = ymin.min(p.y);
                ymax = ymax.max(p.y);
                let delta = cell[(k + 1) % 4] - p;
                let (normal_x, normal_y) = (-delta.y, delta.x);
                edges[k] = (
                    normal_x,
                    normal_y,
                    sense * (p.x * normal_x + p.y * normal_y),
                );
            }
            let cols = grid.x.candidates(xmin, xmax);
            for iy in grid.y.candidates(ymin, ymax) {
                let y = grid.y.at(iy);
                for ix in cols.clone() {
                    let k = iy * grid.x.len + ix;
                    let x = grid.x.at(ix);
                    if out[k].is_some()
                        || !edges
                            .iter()
                            .all(|&(nx, ny, ofs)| sense * (x * nx + y * ny) >= ofs)
                    {
                        continue;
                    }
                    if let Some((u, v)) = logical_uv(cell, x, y) {
                        let weights = [(1. - u) * (1. - v), u * (1. - v), u * v, (1. - u) * v];
                        out[k] = Some(weights.iter().zip(cell).map(|(w, p)| w * p.z).sum());
                    }
                }
            }
        }
    }
    Ok(out)
}
