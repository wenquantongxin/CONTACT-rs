use super::elliptic::assoc_bd;
use super::error::{finite, valid_tolerance};
use super::HertzError;

/// 椭圆模数确定的曲率比与两个完全椭圆积分（`m_hertz.f90` 的 `eli:447–473`）。
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct EllipticTriple {
    /// 小曲率与大曲率之比（`eli:473`）。
    pub eli: f64,
    /// 第一类完全椭圆积分 K（`eli:471`）。
    pub ellipk: f64,
    /// 第二类完全椭圆积分 E（`eli:472`）。
    pub ellipe: f64,
}

/// 由模数 `k ∈ [0,1]` 求曲率比、K 和 E（`m_hertz.f90` 的 `eli:468–473`）。
/// 按规格附录 v1.1（以二进制为准），曲率比沿用本地 Fortran 二进制的求值顺序，先算 mc·D，再除以 B。
pub fn eli(k: f64) -> EllipticTriple {
    let mc = 1.0 - k * k;
    let (b, d) = assoc_bd(mc);
    let ellipk = b + d;
    let ellipe = b + mc * d;
    EllipticTriple {
        eli: mc * d / b,
        ellipk,
        ellipe,
    }
}

/// 模数二分的末次求值和完整判定顺序（`m_hertz.f90` 的 `bisec:408–441`）。
#[derive(Clone, Debug, PartialEq)]
pub struct BisectionTrace {
    /// 末次求值的中点（`bisec:420–421,442`）。
    pub x: f64,
    /// 二分循环执行次数（`bisec:408–437`）。
    pub iterations: u32,
    /// 依次记录是否保留右半区间，即以中点更新左端点（`bisec:426–435`）。
    pub decisions: Vec<bool>,
}

/// 在 `[0,1]` 内二分求解 eli(k) = y（`m_hertz.f90` 的 `bisec:387–443`）。
/// 相邻浮点端点之间已无可表示的中点时，返回末次求值。
pub fn bisect_modulus(y: f64, epshz: f64) -> Result<(EllipticTriple, BisectionTrace), HertzError> {
    finite("y", y)?;
    finite("epshz", epshz)?;
    valid_tolerance(epshz)?;
    let (mut xl, mut xr) = (0.0, 1.0);
    let mut elr = eli(xr).eli;
    let mut ell = eli(xl).eli;
    let mut decisions = Vec::new();
    loop {
        if (y - elr) * (y - ell) > 0.0 {
            return Err(HertzError::BracketLost);
        }
        let x = (xl + xr) / 2.0;
        let at_endpoint = x == xl || x == xr;
        let trip = eli(x);
        let keep_right = (y - elr) * (y - trip.eli) <= 0.0;
        decisions.push(keep_right);
        if keep_right {
            xl = x;
            ell = trip.eli;
        } else {
            xr = x;
            elr = trip.eli;
        }
        if (xr - xl).abs() <= epshz || at_endpoint {
            let iterations = decisions.len() as u32;
            return Ok((
                trip,
                BisectionTrace {
                    x,
                    iterations,
                    decisions,
                },
            ));
        }
    }
}
