use super::{locus::Row, GeometryError, Vec3};

#[derive(Clone, Copy, Debug, Default)]
pub(super) struct Bounds {
    pub lo: Vec3,
    pub hi: Vec3,
}
#[derive(Clone, Debug)]
pub(super) struct Region {
    pub bounds: Bounds,
    pub minimum: Vec3,
    pub gap: f64,
    pub center: Vec3,
    pub angle: f64,
    pub weight: f64,
    pub subs: Vec<Bounds>,
}

fn minima(rows: &[Row]) -> Result<Vec<usize>, GeometryError> {
    let mut found = Vec::new();
    let mut plateau = false;
    for (i, r) in rows.iter().enumerate() {
        if r.gap < 777. && i > 0 && plateau && (rows[i - 1].gap - r.gap).abs() < 1e-6 {
            continue;
        }
        plateau = r.gap < 777.
            && (i == 0 || rows[i - 1].gap > r.gap)
            && (i + 1 == rows.len() || rows[i + 1].gap >= r.gap);
        if plateau {
            if found.len() >= 999 {
                return Err(GeometryError::TooManyMinima);
            }
            found.push(i);
        }
    }
    // 同值时保留第一个最小值（idmin）。
    found.sort_by(|&a, &b| {
        rows[a]
            .gap
            .partial_cmp(&rows[b].gap)
            .unwrap_or(std::cmp::Ordering::Equal)
    });
    Ok(found)
}

// :5111-5194。横向顶点偏移同时用于轨迹 x 和钢轨 z 的拟合。
fn fitted(rows: &[Row], i: usize) -> (Vec3, f64) {
    let r = rows[i];
    let sampled = (Vec3::new(r.x, r.y, r.z), r.gap);
    if i == 0 || i + 1 == rows.len() {
        return sampled;
    }
    let (l, h) = (rows[i - 1], rows[i + 1]);
    if l.gap >= 888. || h.gap >= 888. || (l.gap - r.gap).abs() >= 1. || (h.gap - r.gap).abs() >= 1.
    {
        return sampled;
    }
    let dy = r.y - l.y;
    let coeff = |lo: f64, mid: f64, hi: f64| {
        (
            (hi - 2. * mid + lo) / (2. * (dy * dy)),
            (hi - lo) / (2. * dy),
        )
    };
    let (a, b) = coeff(l.gap, r.gap, h.gap);
    if a == 0. {
        return sampled;
    }
    let t = -b / (2. * a);
    let eval = |lo, mid, hi| {
        let (a, b) = coeff(lo, mid, hi);
        a * (t * t) + b * t + mid
    };
    let point = Vec3::new(eval(l.x, r.x, h.x), r.y + t, eval(l.z, r.z, h.z));
    (point, a * (t * t) + b * t + r.gap)
}

fn zero(a: Row, b: Row) -> (f64, f64) {
    let dg = b.gap - a.gap;
    if a.gap * b.gap <= -1e-12 && dg.abs() >= 1e-9 {
        (
            a.y - a.gap * (b.y - a.y) / dg,
            a.z - a.gap * (b.z - a.z) / dg,
        )
    } else {
        (a.y, a.z)
    }
}

pub(super) fn find(rows: &[Row], dy: f64, radius: f64) -> Result<Vec<Region>, GeometryError> {
    let mut active = minima(rows)?;
    if active
        .first()
        .is_some_and(|&i| i == 0 || i + 1 == rows.len())
    {
        return Err(GeometryError::ProfileEndpoint);
    }
    let mut regions = Vec::new();
    let mut misses = 0;
    while let Some(&i) = active.first() {
        let r = rows[i];
        if r.gap >= 0. && misses == 2 {
            break;
        }
        if r.gap >= 0. {
            misses += 1;
        }
        let (minimum, mut gap) = fitted(rows, i);
        if gap < 0. && r.gap >= 0. {
            gap = 1e-10;
        }
        let mut region = Region {
            bounds: Bounds::default(),
            minimum,
            gap,
            center: minimum,
            angle: r.alpha,
            weight: 0.,
            subs: Vec::new(),
        };
        let (mut first, mut last) = (i, i);
        if gap >= 0. {
            let p = Vec3::new(r.x, r.y, r.z);
            region.bounds = Bounds { lo: p, hi: p };
        } else {
            while first > 0 && rows[first - 1].gap < 0. {
                first -= 1;
            }
            while last + 1 < rows.len() && rows[last + 1].gap < 0. {
                last += 1;
            }
            first = first.saturating_sub(1);
            last = (last + 1).min(rows.len() - 1);
            let a = 0.5 / radius;
            let inv_a = 1. / a;
            let quintic = (a * a) * (2. / 5.);
            let (mut xlo, mut xhi) = (999_f64, -999_f64);
            let (mut sum, mut angles) = (Vec3::default(), 0.);
            for r in &rows[first..=last] {
                if r.gap > 0. {
                    continue;
                }
                let pen = -r.gap;
                let t = (pen * inv_a).sqrt();
                // 平面正视时 m_vw%rot%r(5) = 1，纵向边界与权重共用 tzero。
                xlo = xlo.min(r.x - t);
                xhi = xhi.max(r.x + t);
                // 生产库先形成三个幂次的系数，坐标先乘网格步长，再乘该行权重。
                let t2 = t * t;
                let t3 = t * t2;
                let t5 = t2 * t2 * t;
                let w = ((((pen * 2.) * pen) * t - ((pen * a) * (4. / 3.)) * t3) + quintic * t5)
                    .max(1e-10);
                region.weight += dy * w;
                sum = sum + (Vec3::new(r.x, r.y, r.z) * dy) * w;
                angles += (r.alpha * dy) * w;
            }
            if xlo >= xhi || region.weight <= 0. {
                return Err(GeometryError::InvalidGrid);
            }
            let inv_weight = 1. / region.weight;
            region.center = sum * inv_weight;
            region.angle = angles * inv_weight;
            let (ylo, zlo) = zero(rows[first], rows[first + 1]);
            let (yhi, zhi) = zero(rows[last], rows[last - 1]);
            region.bounds = Bounds {
                lo: Vec3::new(xlo, ylo, zlo),
                hi: Vec3::new(xhi, yhi, zhi),
            };
        }
        let yc = region.center.y;
        if first == 0 {
            region.bounds.lo.y = region.bounds.lo.y.min(yc - (rows[last].y - yc));
        }
        if last + 1 == rows.len() {
            region.bounds.hi.y = region.bounds.hi.y.max(yc + (yc - rows[first].y));
        }
        active.retain(|j| !(first..=last).contains(j));
        regions.push(region);
    }
    Ok(regions)
}
