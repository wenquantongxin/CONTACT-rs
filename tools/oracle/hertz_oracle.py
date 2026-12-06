#!/usr/bin/env python3
"""High-precision (mpmath) reference for the 3D Hertz problem.

Independent of CONTACT's code: complete elliptic integrals come from mpmath's
Carlson functions (B = mc*R_D(0,1,mc)/3, D = R_D(0,mc,1)/3, DLMF 19.25.1) and
the ellipse shape is solved to full working precision instead of by bisection.

Conventions follow CONTACT (m_hertz.f90): x rolling, y lateral; a1, b1 are the
combined curvatures A, B; e_star = G/(1-nu); rho = 2/(a1+b1); cp = sqrt(aa*bb);
g = min/max semi-axis ratio; mc = g^2 is the complementary parameter.

Three kinds of numbers are produced:
  * truth(...)      exact solution for exact inputs;
  * at_mc(...)      exact formulas evaluated at a given (double) mc, i.e. the
                    algorithm's own intermediate, to measure arithmetic error;
  * band(...)       relative spread of the truth when mc is perturbed by the
                    algorithm's intermediate errors (bisection step 2^-n on k,
                    plus ~2 eps absolute from forming 1-k*k in double).
"""
from __future__ import annotations

import math

import mpmath as mp

mp.mp.dps = 50
EPS = mp.mpf(2) ** -52
OUT_KEYS = ("a1", "b1", "aa", "bb", "pen", "fn", "cp", "rho")


def bd(mc) -> tuple:
    """Exact associate integrals (B, D) for complementary parameter mc."""
    mc = mp.mpf(mc)
    if mc == 1:
        return mp.pi / 4, mp.pi / 4
    if mc == 0:
        return mp.mpf(1), mp.inf
    return mc * mp.elliprd(0, 1, mc) / 3, mp.elliprd(0, mc, 1) / 3


def eli_mc(mc) -> tuple:
    """(eli, K, E) as functions of mc: eli = mc*D/B = Dmin/Dmax."""
    mc = mp.mpf(mc)
    b, d = bd(mc)
    if mc == 0:
        return mp.mpf(0), mp.inf, mp.mpf(1)
    return mc * d / b, b + d, b + mc * d


def solve_mc(y) -> mp.mpf:
    """Exact mc in (0, 1] with eli(mc) = y (y = min/max curvature ratio)."""
    y = mp.mpf(y)
    if y >= 1:
        return mp.mpf(1)
    if y <= 0:
        return mp.mpf(0)
    # eli(mc) is increasing in mc; solve eli/y - 1 = 0 in t = log(mc):
    # bisection to a narrow bracket, then a bracketing secant polish.
    def f(t):
        return eli_mc(mp.e ** t)[0] / y - 1

    lo, hi = mp.mpf(-300), mp.mpf(0)
    for _ in range(80):
        mid = (lo + hi) / 2
        if f(mid) < 0:
            lo = mid
        else:
            hi = mid
    try:
        t = mp.findroot(f, (lo, hi), solver="anderson", tol=mp.mpf(10) ** (-70), maxsteps=200)
    except ValueError:
        for _ in range(120):
            mid = (lo + hi) / 2
            if f(mid) < 0:
                lo = mid
            else:
                hi = mid
        t = (lo + hi) / 2
    return mp.e ** t


def _curv_outputs(e_star, a1, b1, load, mc) -> dict:
    a1, b1, e_star, mc = mp.mpf(a1), mp.mpf(b1), mp.mpf(e_star), mp.mpf(mc)
    kind, val = load
    val = mp.mpf(val)
    _, kk, ee = eli_mc(mc)
    g = mp.sqrt(mc)
    sg = mp.sqrt(g)
    rho = 2 / (a1 + b1)
    if kind == "force":
        fn = val
        cp = mp.cbrt(3 * max(mp.mpf(0), fn) * rho * ee / (4 * mp.pi * e_star * sg))
        pen = 2 * (cp * sg) ** 2 * kk / (rho * ee)
    else:
        pen = val
        cp = mp.sqrt(max(mp.mpf(0), pen) * rho * ee / (2 * kk * sg ** 2))
        fn = 4 * mp.pi * cp ** 3 * e_star * sg / (3 * rho * ee)
    zbla = b1 <= a1
    aa, bb = (cp * sg, cp / sg) if zbla else (cp / sg, cp * sg)
    return dict(a1=a1, b1=b1, aa=aa, bb=bb, pen=pen, fn=fn, cp=cp, rho=rho)


def _semi_outputs(e_star, aa, bb, load, mc, g=None) -> dict:
    aa, bb, e_star, mc = mp.mpf(aa), mp.mpf(bb), mp.mpf(e_star), mp.mpf(mc)
    kind, val = load
    val = mp.mpf(val)
    zbla = bb <= aa
    if g is None:
        g = bb / aa if zbla else aa / bb
    g = mp.mpf(g)
    sg = mp.sqrt(g)
    y, kk, ee = eli_mc(mc)
    cp = mp.sqrt(aa * bb)
    if kind == "force":
        fn = val
        rho = 4 * mp.pi * cp ** 3 * e_star * sg / (3 * fn * ee)
        pen = 2 * (cp * sg) ** 2 * kk / (rho * ee)
    else:
        pen = max(val, mp.mpf("1e-9"))
        rho = 2 * (cp * sg) ** 2 * kk / (pen * ee)
        fn = 4 * mp.pi * cp ** 3 * e_star * sg / (3 * rho * ee)
    apb = 2 / rho
    ama = apb / (y + 1)
    ami = y * ama
    a1, b1 = (ami, ama) if zbla else (ama, ami)
    return dict(a1=a1, b1=b1, aa=aa, bb=bb, pen=pen, fn=fn, cp=cp, rho=rho)


def truth(e_star, ipotcn, load, a1=0, b1=0, aa=0, bb=0) -> dict:
    """Exact solution for exact inputs (ipotcn -1: curvatures, -3: semi-axes)."""
    if ipotcn == -1:
        a1m, b1m = mp.mpf(a1), mp.mpf(b1)
        y = b1m / a1m if b1m <= a1m else a1m / b1m
        return _curv_outputs(e_star, a1, b1, load, solve_mc(y))
    aam, bbm = mp.mpf(aa), mp.mpf(bb)
    g = bbm / aam if bbm <= aam else aam / bbm
    return _semi_outputs(e_star, aa, bb, load, g * g, g)


def at_double_intermediates(e_star, ipotcn, load, a1=0, b1=0, aa=0, bb=0, x=None) -> dict:
    """Exact formulas evaluated at the algorithm's double intermediates.

    ipotcn -1: x is the bisection result; mc = fl(1 - fl(x*x)) as in eli.
    ipotcn -3: g = fl(bb/aa), k = fl(sqrt(fl(1 - fl(g*g)))), mc = fl(1 - fl(k*k)).
    """
    if ipotcn == -1:
        mc = 1.0 - x * x
        return _curv_outputs(e_star, a1, b1, load, max(1e-40, mc) if mc < 1e-40 else mc)
    g = bb / aa if bb <= aa else aa / bb
    k = math.sqrt(1.0 - g * g)
    mc = 1.0 - k * k
    return _semi_outputs(e_star, aa, bb, load, mc, g)


def bisection_steps(epshz: float) -> int:
    """Number of bisection steps on [0,1] until width <= epshz."""
    n, w = 0, 1.0
    while w > epshz:
        w /= 2.0
        n += 1
    return n


def band(e_star, ipotcn, load, epshz=None, a1=0, b1=0, aa=0, bb=0) -> dict:
    """Relative spread of the truth under the algorithm's intermediate errors."""
    t = truth(e_star, ipotcn, load, a1=a1, b1=b1, aa=aa, bb=bb)
    if ipotcn == -1:
        a1m, b1m = mp.mpf(a1), mp.mpf(b1)
        y = b1m / a1m if b1m <= a1m else a1m / b1m
        mc0 = solve_mc(y)
        k0 = mp.sqrt(1 - mc0)
        # bisection step, widened by how far rounding of eli (~8 eps) can move
        # the computed root: dk = 8 eps / |d eli/dk|, capped by the plateau
        # width sqrt(8 eps) near k = 0 where eli rounds to exactly 1.
        h = mp.mpf(10) ** -20
        deli_dmc = (eli_mc(mc0 * (1 + h))[0] - eli_mc(mc0 * (1 - h))[0]) / (2 * mc0 * h)
        deli_dk = abs(deli_dmc * 2 * k0)
        dk_round = mp.sqrt(8 * EPS) if deli_dk == 0 else min(8 * EPS / deli_dk, mp.sqrt(8 * EPS))
        step = mp.mpf(2) ** -bisection_steps(epshz) + dk_round
        mcs = []
        for kp in (k0 - step, k0 + step):
            kp = min(max(kp, mp.mpf(0)), mp.mpf(1) - mp.mpf(2) ** -60)
            mcs.append(1 - kp * kp)
        mcs += [mc0 + 2 * EPS, max(mc0 - 2 * EPS, mp.mpf(10) ** -40)]
        outs = [_curv_outputs(e_star, a1, b1, load, m) for m in mcs]
    else:
        aam, bbm = mp.mpf(aa), mp.mpf(bb)
        g = bbm / aam if bbm <= aam else aam / bbm
        mc0 = g * g
        mcs = [mc0 + 2 * EPS, max(mc0 - 2 * EPS, mp.mpf(10) ** -40)]
        outs = [_semi_outputs(e_star, aa, bb, load, m, g) for m in mcs]
    res = {}
    for key in OUT_KEYS:
        ref = t[key]
        spread = mp.mpf(0)
        for o in outs:
            if ref != 0:
                spread = max(spread, abs(o[key] - ref) / abs(ref))
        res[key] = spread
    return res


if __name__ == "__main__":
    es = mp.mpf(82000) / mp.mpf("0.72")
    print({k: mp.nstr(v, 17) for k, v in truth(es, -3, ("force", 82000), aa=8, bb=4).items()})
    print({k: mp.nstr(v, 3) for k, v in band(es, -1, ("force", 1e4), 1e-9, a1=1e-3, b1=1e-1).items()})
