#!/usr/bin/env python3
"""High-precision reference for CONTACT's elastic influence coefficients.

Independent of CONTACT's closed-form corner formulas: each coefficient is the
area integral, over one rectangular element, of the combined-body Boussinesq /
Cerruti point-load kernels, evaluated with mpmath's tanh-sinh quadrature.

Conventions (see docs/migration/specs/inflcf_elastic.md, section 1): the
loaded element is centred at the origin with size dx by dy; the observation
point is (ix*dx + xshift, iy*dy + yshift); u = x_obs - xi, v = y_obs - eta,
r = sqrt(u^2 + v^2). Component (ik, jk) is displacement ik due to traction jk,
with 1 = x, 2 = y, 3 = z; results are lengths (displacement * G / traction).
"""
from __future__ import annotations

import mpmath as mp

mp.mp.dps = 30


def kernel(ik: int, jk: int, u, v, nu, ak):
    r2 = u * u + v * v
    r = mp.sqrt(r2)
    if (ik, jk) == (3, 3):
        return (1 - nu) / (mp.pi * r)
    if (ik, jk) == (1, 1):
        return ((1 - nu) / r + nu * u * u / (r * r2)) / mp.pi
    if (ik, jk) == (2, 2):
        return ((1 - nu) / r + nu * v * v / (r * r2)) / mp.pi
    if (ik, jk) in ((2, 1), (1, 2)):
        return nu * u * v / (r * r2) / mp.pi
    if (ik, jk) == (1, 3):
        return -ak * u / (r2 * mp.pi)
    if (ik, jk) == (3, 1):
        return ak * u / (r2 * mp.pi)
    if (ik, jk) == (2, 3):
        return -ak * v / (r2 * mp.pi)
    if (ik, jk) == (3, 2):
        return ak * v / (r2 * mp.pi)
    raise ValueError((ik, jk))


def _breaks(lo, hi):
    """Integration nodes, splitting at the kernel singularity u = 0 (or v = 0)."""
    return [lo, mp.mpf(0), hi] if lo < 0 < hi else [lo, hi]


def coefficient(ik: int, jk: int, ix: int, iy: int, ak, nu, dx, dy, xshift, yshift):
    """Exact coefficient cf(ix, iy, ik, jk) for exact (double-valued) inputs."""
    ak, nu, dx, dy = mp.mpf(ak), mp.mpf(nu), mp.mpf(dx), mp.mpf(dy)
    xo = ix * dx + mp.mpf(xshift)
    yo = iy * dy + mp.mpf(yshift)
    us = _breaks(xo - dx / 2, xo + dx / 2)
    vs = _breaks(yo - dy / 2, yo + dy / 2)
    if ak == 0 and 3 in (ik, jk) and ik != jk:
        return mp.mpf(0)
    return mp.quad(lambda u, v: kernel(ik, jk, u, v, nu, ak), us, vs)


if __name__ == "__main__":
    # self term of a unit square: (1-nu)/pi * 4*ln(1+sqrt2)
    nu = mp.mpf("0.28")
    print("A_wz(0,0) quad  :", mp.nstr(coefficient(3, 3, 0, 0, 0, nu, 1, 1, 0, 0), 20))
    print("A_wz(0,0) closed:", mp.nstr((1 - nu) / mp.pi * 4 * mp.log(1 + mp.sqrt(2)), 20))
    print("A_vx(1,1) quad  :", mp.nstr(coefficient(2, 1, 1, 1, 0, nu, 1, 1, 0, 0), 20))
