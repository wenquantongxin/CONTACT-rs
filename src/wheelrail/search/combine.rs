use super::{
    regions::{Bounds, Region},
    SearchParams,
};
use std::cmp::Ordering;

impl Bounds {
    pub(super) fn distance(self, b: Self) -> f64 {
        let x = (self.lo.x - b.hi.x).max(b.lo.x - self.hi.x).max(0.);
        let (y, z) = if self.lo.y > b.hi.y {
            (self.lo.y - b.hi.y, self.lo.z - b.hi.z)
        } else if b.lo.y > self.hi.y {
            (b.lo.y - self.hi.y, b.lo.z - self.hi.z)
        } else {
            (0., 0.)
        };
        (x * x + y * y + z * z).sqrt()
    }
    fn include(&mut self, b: Self) {
        self.lo.x = self.lo.x.min(b.lo.x);
        self.hi.x = self.hi.x.max(b.hi.x);
        if b.lo.y < self.lo.y {
            self.lo.y = b.lo.y;
            self.lo.z = b.lo.z;
        }
        if b.hi.y > self.hi.y {
            self.hi.y = b.hi.y;
            self.hi.z = b.hi.z;
        }
    }
    fn extend_toward(&mut self, b: Self, t: f64) {
        if b.lo.x < self.lo.x {
            self.lo.x = t * b.lo.x + (1. - t) * self.lo.x;
        } else if b.lo.x > self.hi.x {
            self.hi.x = (1. - t) * self.hi.x + t * b.lo.x;
        }
        if b.lo.y < self.lo.y {
            self.lo.y = t * b.lo.y + (1. - t) * self.lo.y;
            self.lo.z = t * b.lo.z + (1. - t) * self.lo.z;
        } else if b.lo.y > self.hi.y {
            self.hi.y = (1. - t) * self.hi.y + t * b.lo.y;
            self.hi.z = (1. - t) * self.hi.z + t * b.lo.z;
        }
    }
}
fn average(x: f64, w: f64, y: f64, v: f64) -> f64 {
    (x * w + y * v) / (w + v)
}

pub(super) fn combine(mut regions: Vec<Region>, p: &SearchParams) -> Vec<Region> {
    regions.sort_by(|a, b| match (a.gap < 0., b.gap < 0.) {
        (true, true) => b
            .center
            .y
            .partial_cmp(&a.center.y)
            .unwrap_or(Ordering::Equal),
        (false, false) => a.gap.partial_cmp(&b.gap).unwrap_or(Ordering::Equal),
        (true, false) => Ordering::Less,
        (false, true) => Ordering::Greater,
    });
    let n = regions.partition_point(|r| r.gap < 0.);
    let (contacts, misses) = regions.split_at_mut(n);
    for r in contacts {
        let initial = r.bounds;
        for m in misses.iter() {
            if m.gap < p.g_miss && initial.distance(m.bounds) <= p.d_comb {
                r.bounds
                    .extend_toward(m.bounds, (1. - m.gap / p.g_miss).max(0.));
            }
        }
    }
    for keep_subs in [false, true] {
        let mut i = 0;
        while i < regions.len() && regions[i].gap < 0. {
            if keep_subs {
                let b = regions[i].bounds;
                regions[i].subs.push(b);
            }
            let mut j = i + 1;
            while j < regions.len() && regions[j].gap < 0. {
                let r = &regions[i];
                let a = &regions[j];
                let d = r.bounds.distance(a.bounds);
                if (r.angle - a.angle).abs() > p.a_sep
                    || d > p.d_sep
                    || (!keep_subs && d > p.d_comb)
                {
                    j += 1;
                    continue;
                }
                // 移走 j，后面的活动指针依次前移，下一次仍检查 j。
                let a = regions.remove(j);
                let r = &mut regions[i];
                if a.gap < r.gap {
                    r.gap = a.gap;
                    r.minimum = a.minimum;
                }
                r.bounds.include(a.bounds);
                r.center.x = average(r.center.x, r.weight, a.center.x, a.weight);
                r.center.y = average(r.center.y, r.weight, a.center.y, a.weight);
                r.angle = average(r.angle, r.weight, a.angle, a.weight);
                r.weight += a.weight;
                if keep_subs {
                    r.subs.push(a.bounds);
                }
            }
            i += 1;
        }
    }
    let turn = p.d_turn.unwrap_or(2. * p.d_sep - p.d_comb);
    if turn > p.d_sep + 1e-12 {
        let original = regions.iter().map(|r| r.angle).collect::<Vec<_>>();
        for i in 1..regions.len() {
            let (prior, rest) = regions.split_at_mut(i);
            let (a, b) = (&mut prior[i - 1], &mut rest[0]);
            if b.gap >= 0. {
                break;
            }
            let dy = a.bounds.lo.y - b.bounds.hi.y;
            let dz = a.bounds.lo.z - b.bounds.hi.z;
            let d = (dy * dy + dz * dz).sqrt();
            let (aa, ab) = (original[i - 1], original[i]);
            if (aa - ab).abs() > p.a_sep || d < p.d_sep || d > turn {
                continue;
            }
            let both = average(aa, a.weight, ab, b.weight);
            let f = (turn - d) / (turn - p.d_sep);
            a.angle += f * (both - aa);
            b.angle += f * (both - ab);
        }
    }
    regions.truncate(10);
    regions
}
