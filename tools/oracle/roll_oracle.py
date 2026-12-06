#!/usr/bin/env python3
"""Independent references for steady rolling (T=3).

Carter (1926), two-dimensional rolling of identical elastic cylinders (Johnson, Contact Mechanics,
1985, section 8.3): with contact half-width a, relative radius R and creepage xi,

  |Fx| / (mu Fn) = 1 - (1 - |xi| R / (mu a))^2   for |xi| < mu a / R, and 1 beyond (full slip),

  a^2 = 4 P R / (pi E*),  P = Fn / dy (load per unit length),  1/E* = (1 - nu)/G for identical bodies.
CONTACT models the plane problem with one row of elements of length dy >> a (my = 1).

Kalker's linear theory of rolling contact (Kalker 1990, appendix E, table E.3; also Johnson 1985,
table 8.2): for small creepages the tangential force is linear in the creepages,

  Fx = -G c^2 C11 xi,   Fy = -G c^2 C22 eta - G c^3 C23 phi,   c = sqrt(a b).

The table gives C11, C22, C23 with three significant digits; this module uses only the circular
entry (a/b = 1) at nu = 0.25, which needs no interpolation: C11 = 4.12, C22 = 3.67, C23 = 1.47.
"""
from __future__ import annotations

import math

import tang_oracle

KALKER_CIRCLE_NU025 = {"c11": 4.12, "c22": 3.67, "c23": 1.47}
LINEAR_LIMIT = 1e-5


def carter_half_width(fn: float, dy: float, a1: float, g: float, nu: float) -> float:
    estar = g / (1.0 - nu)
    return math.sqrt(4.0 * (fn / dy) * (1.0 / (2.0 * a1)) / (math.pi * estar))


def carter_force_ratio(xi: float, mu: float, a: float, r: float) -> float:
    t = abs(xi) * r / (mu * a)
    return 1.0 if t >= 1.0 else 1.0 - (1.0 - t) ** 2


def reference(p: dict, mu: float, cksi: float, ceta: float, cphi: float) -> dict:
    """Analytic reference applicable to a case, or kind '' if none applies."""
    if p["my"] == 1 and ceta == 0.0 and cphi == 0.0:
        a = carter_half_width(p["fn"], p["dy"], p["a1"], p["g"], p["nu"])
        r = 1.0 / (2.0 * p["a1"])
        return {"kind": "carter", "value": carter_force_ratio(cksi, mu, a, r), "a": a, "R": r}
    nonzero = [k for k, v in (("c11", cksi), ("c22", ceta), ("c23", cphi)) if v != 0.0]
    if (p["a1"] == p["b1"] and p["nu"] == 0.25 and len(nonzero) == 1
            and max(abs(cksi), abs(ceta), abs(cphi)) <= LINEAR_LIMIT):
        return {"kind": nonzero[0], "value": KALKER_CIRCLE_NU025[nonzero[0]]}
    return {"kind": "", "value": float("nan")}


def measured(ref: dict, p: dict, mu: float, res: dict, cksi: float = None, ceta: float = None,
             cphi: float = None) -> float | None:
    """The quantity of a library or Rust result that corresponds to ref['kind'].

    res holds fn, fx, fy; the creepages are taken from res if given there (keys cksi, ceta, cphi)."""
    kind = ref["kind"]
    if not kind:
        return None
    if kind == "carter":
        return abs(res["fx"]) / (mu * res["fn"])
    a = tang_oracle.hertz_radius(p["a1"], p["fn"], p["g"], p["nu"], p["g"], p["nu"])
    c2 = a * a
    cr = {k: res.get(k, v) for k, v in (("cksi", cksi), ("ceta", ceta), ("cphi", cphi))}
    if kind == "c11":
        return -res["fx"] / (p["g"] * c2 * cr["cksi"])
    if kind == "c22":
        return -res["fy"] / (p["g"] * c2 * cr["ceta"])
    return -res["fy"] / (p["g"] * c2 * a * cr["cphi"])
