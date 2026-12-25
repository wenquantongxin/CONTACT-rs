//! SteadyGS（cs·dp）和 ConvexGS（csv·p）的逐行位移计算，保留 AijPj 的浮点求和顺序。
use super::{Kernel, Pair, Site};
use std::ops::Range;

// 相邻的目标列共享同一组源，每次处理最多 16 列，便于编译器沿目标方向向量化。
const WIDTH: usize = 16;

// 每列的四个分量依次为 xx、yx、xy、yy。x、y 分别指两个切向方向。
type Block = [[f64; WIDTH]; 4];
pub(in crate::tangential) type Planes<'a> = [&'a [f64]; 4];

struct SourceRow {
    offset: usize,       // 影响系数矩阵中的行偏移
    end: usize,          // 最右侧源列的后一列
    range: Range<usize>, // 完整 dp 或 p 场中的下标范围
}

/// 一次 Sweep 的临时量。扫描某行时，两种算法都只改写本行，故其他行可一次为多列
/// 计算贡献。本行仍逐目标即时求和，更新面力、状态和传播的时机均不变。
pub(in crate::tangential) struct RollingRows<'a> {
    kernel: &'a Kernel<'a>,
    sources: Vec<SourceRow>,
    planes: Planes<'a>,
    reverse: bool,
    active: Range<usize>,
    current: usize,
    prefix: [[f64; WIDTH]; 2],
    local: Vec<[f64; 4]>,
    suffix: Vec<Block>,
}

impl<'a> RollingRows<'a> {
    pub(in crate::tangential) fn new(kernel: &'a Kernel<'a>, reverse: bool) -> Option<Self> {
        Self::with_planes(kernel, reverse, kernel.rolling_planes())
    }

    pub(in crate::tangential) fn with_planes(
        kernel: &'a Kernel<'a>,
        reverse: bool,
        planes: Planes<'a>,
    ) -> Option<Self> {
        // 单行或窄接触区继续逐目标求和。只有一行时也没有其他行的贡献可复用。
        let mx = kernel.mx;
        let count = kernel.rows.iter().filter(|r| !r.is_empty()).count();
        if mx < WIDTH || count < 2 || kernel.sites.len() < count * (WIDTH / 2) {
            return None;
        }
        let m = kernel.matrix;
        let sources = kernel
            .rows
            .iter()
            .enumerate()
            .filter(|(_, r)| !r.is_empty())
            .map(|(jy, r)| SourceRow {
                offset: jy * 2 * m.mx(),
                end: r.end,
                range: jy * mx + r.start..jy * mx + r.end,
            })
            .collect();
        let local = (kernel.center - mx..kernel.center + mx)
            .map(|d| planes.map(|v| v[d]))
            .collect();
        Some(Self {
            kernel,
            sources,
            planes,
            reverse,
            active: 0..0,
            current: 0,
            prefix: [[0.; WIDTH]; 2],
            local,
            suffix: vec![[[0.; WIDTH]; 4]; count],
        })
    }

    // 随 displacement 内联进扫描循环：前段和留在寄存器里，逐源行不经函数调用。
    #[inline]
    fn prepare(&mut self, site: &Site, field: &[Pair]) {
        let mx = self.kernel.mx;
        let x = site.index % mx;
        let y = site.index / mx;
        // 即使目标行有空隙，未使用列也只占用向量通道，不会进入任何其他列的和。
        let left = if self.reverse {
            (x + 1).saturating_sub(WIDTH)
        } else {
            x.min(mx - WIDTH)
        };
        self.active = y * mx + left..y * mx + left + WIDTH;
        let base = self.kernel.center + site.offset - x + left;
        let own = y * 2 * self.kernel.matrix.mx();
        self.prefix = [[0.; WIDTH]; 2];
        for (j, src) in self.sources.iter().enumerate() {
            if src.offset == own {
                self.current = j;
                continue;
            }
            let start = base - src.offset + 1 - src.end;
            let planes = self
                .planes
                .map(|a| &a[start..start + src.range.len() + WIDTH - 1]);
            let sums = block(planes, &field[src.range.clone()]);
            // jy 在本行以前的贡献可依次相加。本行以后的行必须先分别保留，
            // 待本行算完再按 jy、l 顺序逐个加上，不能先把整个后段相加。
            if src.offset < own {
                for i in 0..WIDTH {
                    self.prefix[0][i] += sums[0][i];
                    self.prefix[1][i] += sums[1][i];
                    self.prefix[0][i] += sums[2][i];
                    self.prefix[1][i] += sums[3][i];
                }
            } else {
                self.suffix[j] = sums;
            }
        }
    }

    #[inline]
    pub(in crate::tangential) fn displacement(&mut self, site: &Site, field: &[Pair]) -> Pair {
        if !self.active.contains(&site.index) {
            self.prepare(site, field);
        }
        let ix = site.index - self.active.start;
        let row = &self.sources[self.current].range;
        let start = site.index + self.kernel.mx + 1 - row.end;
        let mut sums = [0.; 4];
        for (k, v) in self.local[start..start + row.len()]
            .iter()
            .rev()
            .zip(&field[row.clone()])
        {
            sums[0] += k[0] * v[0];
            sums[1] += k[1] * v[0];
            sums[2] += k[2] * v[1];
            sums[3] += k[3] * v[1];
        }
        let mut total = [
            self.prefix[0][ix] + sums[0] + sums[2],
            self.prefix[1][ix] + sums[1] + sums[3],
        ];
        for sum in &self.suffix[self.current + 1..] {
            total[0] += sum[0][ix];
            total[1] += sum[1][ix];
            total[0] += sum[2][ix];
            total[1] += sum[3][ix];
        }
        total.map(|x| x * self.kernel.inverse_modulus)
    }
}

// 源列 jx 递增时偏移 ix−jx 递减。同一次乘法让各目标列取相邻系数，互不归约。
#[inline(always)]
fn block([xx, yx, xy, yy]: Planes<'_>, field: &[Pair]) -> Block {
    let mut r = [[0.; WIDTH]; 4];
    let n = field.len();
    assert_eq!(xx.len(), n + WIDTH - 1);
    assert_eq!(yx.len(), n + WIDTH - 1);
    assert_eq!(xy.len(), n + WIDTH - 1);
    assert_eq!(yy.len(), n + WIDTH - 1);
    for (j, v) in (0..n).rev().zip(field) {
        let a = xx[j..].first_chunk::<WIDTH>().unwrap();
        let b = yx[j..].first_chunk::<WIDTH>().unwrap();
        let c = xy[j..].first_chunk::<WIDTH>().unwrap();
        let d = yy[j..].first_chunk::<WIDTH>().unwrap();
        for i in 0..WIDTH {
            r[0][i] += a[i] * v[0];
            r[1][i] += b[i] * v[0];
            r[2][i] += c[i] * v[1];
            r[3][i] += d[i] * v[1];
        }
    }
    r
}
