use super::{GeometryError, PatchFrame, Side};

#[derive(Clone, Copy)]
pub(super) struct Axis {
    pub first: f64,
    pub step: f64,
    pub len: usize,
}
impl Axis {
    pub fn at(self, i: usize) -> f64 {
        self.first + (i as f64) * self.step
    }
    pub fn edges(self) -> [f64; 2] {
        let low = self.first - 0.5 * self.step;
        [low, low + self.len as f64 * self.step]
    }

    // m_interp_sub.f90:849-867。包围盒两侧的 0.1 是默认 REAL。
    pub fn candidates(self, min: f64, max: f64) -> std::ops::Range<usize> {
        let low = self.first - 0.5 * self.step;
        let pad = f64::from(0.1_f32) * self.step;
        let start = ((min - pad - low) / self.step).round() as usize;
        let end = ((max + pad - low) / self.step).round() as usize;
        start.min(self.len)..end.min(self.len)
    }
}

pub(super) struct Grid {
    pub x: Axis,
    pub y: Axis,
    pub len: usize,
}
impl Grid {
    pub fn new(f: &PatchFrame, side: Side) -> Result<Self, GeometryError> {
        if f.mx == 0
            || f.my == 0
            || f.dx <= 0.
            || f.dy <= 0.
            || [f.xc1, f.yc1, f.dx, f.dy].iter().any(|v| !v.is_finite())
        {
            return Err(GeometryError::InvalidGrid);
        }
        let len = f.mx.checked_mul(f.my).ok_or(GeometryError::InvalidGrid)?;
        let y0 = match side {
            Side::Right => f.yc1,
            Side::Left => -f.yc1 - (f.my - 1) as f64 * f.dy,
        };
        let x = Axis {
            first: f.xc1,
            step: f.dx,
            len: f.mx,
        };
        let y = Axis {
            first: y0,
            step: f.dy,
            len: f.my,
        };
        if x.edges()
            .into_iter()
            .chain(y.edges())
            .any(|v| !v.is_finite())
        {
            return Err(GeometryError::InvalidGrid);
        }
        Ok(Self { x, y, len })
    }
}

pub(super) fn buffer<T>(len: usize) -> Result<Vec<T>, GeometryError> {
    let mut v = Vec::new();
    v.try_reserve_exact(len)
        .map_err(|_| GeometryError::InvalidGrid)?;
    Ok(v)
}
