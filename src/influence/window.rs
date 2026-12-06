//! CONTACT 的 FFT 外接矩形与零填充尺寸（m_aijpj.f90:774–801,1022–1119）。

#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub(crate) struct Window {
    pub width: usize,
    pub height: usize,
    stride: usize,
    origin: usize,
}

impl Window {
    pub(crate) fn full(mx: usize, my: usize) -> Self {
        Self {
            width: mx,
            height: my,
            stride: mx,
            origin: 0,
        }
    }

    // AllInt：目标与非零源的并集，x 方向各留一列。对应 m_aijpj.f90:774–801。
    pub(crate) fn enclosing(
        mx: usize,
        my: usize,
        indices: impl Iterator<Item = usize>,
    ) -> Option<Self> {
        let (mut xmin, mut ymin, mut xmax, mut ymax) = (mx, my, 0, 0);
        for i in indices {
            let (x, y) = (i % mx, i / mx);
            xmin = xmin.min(x);
            xmax = xmax.max(x);
            ymin = ymin.min(y);
            ymax = ymax.max(y);
        }
        if ymin == my {
            return None;
        }
        xmin = xmin.saturating_sub(1);
        xmax = (xmax + 1).min(mx - 1);
        let width = xmax - xmin + 1;
        let height = ymax - ymin + 1;
        if 1.1 * ((width * height) as f64) > (mx * my) as f64 {
            Some(Self::full(mx, my))
        } else {
            Some(Self {
                width,
                height,
                stride: mx,
                origin: xmin + ymin * mx,
            })
        }
    }

    pub(crate) fn shape(self) -> (usize, usize) {
        (2 * good(self.width), 2 * good(self.height))
    }

    pub(crate) fn offset(self, i: usize, pitch: usize) -> usize {
        let local = i - self.origin;
        local % self.stride + (local / self.stride) * pitch
    }
}

// 计算网格的两倍尺寸已由 InfluenceMatrix 的可分配长度约束。
fn good(mut n: usize) -> usize {
    loop {
        let mut rest = n;
        for factor in [2, 3, 5] {
            while rest.is_multiple_of(factor) {
                rest /= factor;
            }
        }
        if rest == 1 {
            return n;
        }
        n += 1;
    }
}
