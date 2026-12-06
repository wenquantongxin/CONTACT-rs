#!/usr/bin/env python3
"""Independent references for the tangential shift problem (Cattaneo-Mindlin) and Coulomb checks.

Nothing here uses CONTACT's algorithms. The formulas are the classical continuum results for two
elastic bodies with a circular Hertzian contact that are shifted tangentially without rolling
(Johnson, Contact Mechanics, 1985, sections 4.2 and 7.1):

  contact radius     a  = (3 Fn R / (4 E*))^(1/3),  R = 1/(2A) for h = A (x^2 + y^2),
                     1/E* = (1-nu1)/(2 G1) + (1-nu2)/(2 G2)
  Mindlin            delta = delta* [1 - (1 - Q/(mu Fn))^(2/3)],
                     delta* = (3 mu Fn / (16 a)) ((2-nu1)/G1 + (2-nu2)/G2)
  inverted           Q/(mu Fn) = 1 - (1 - delta/delta*)^(3/2) for delta < delta*, 1 otherwise
  stick radius       c/a = (1 - Q/(mu Fn))^(1/3)

delta is the rigid tangential shift of body 1 relative to body 2 (CONTACT's CKSI for T=1), Q the
magnitude of the tangential force; the force opposes the shift. Mindlin's traction distribution
assumes the slip direction is parallel to the shift. That is exact for nu = 0; for nu > 0 the
Poisson coupling makes it an approximation, small for the force-shift relation.
"""
from __future__ import annotations

import math


def combined_estar(g1: float, nu1: float, g2: float, nu2: float) -> float:
    return 1.0 / ((1.0 - nu1) / (2.0 * g1) + (1.0 - nu2) / (2.0 * g2))


def hertz_radius(a1: float, fn: float, g1: float, nu1: float, g2: float, nu2: float) -> float:
    """Contact radius for h = a1 (x^2 + y^2), i.e. relative radius R = 1/(2 a1)."""
    return (3.0 * fn / (8.0 * a1 * combined_estar(g1, nu1, g2, nu2))) ** (1.0 / 3.0)


def mindlin_delta_star(mu: float, fn: float, a: float, g1: float, nu1: float, g2: float, nu2: float) -> float:
    return 3.0 * mu * fn / (16.0 * a) * ((2.0 - nu1) / g1 + (2.0 - nu2) / g2)


def mindlin_force_ratio(delta: float, delta_star: float) -> float:
    """|Q| / (mu Fn) for a shift delta >= 0."""
    t = delta / delta_star
    return 1.0 if t >= 1.0 else 1.0 - (1.0 - t) ** 1.5


def stick_radius_ratio(q_ratio: float) -> float:
    return max(0.0, 1.0 - q_ratio) ** (1.0 / 3.0)


def coulomb_slip_report(pn, px, py, sx, sy, el, mu):
    """Coulomb conditions that can be checked from the output fields alone.

    In slip elements (el == 2): |q| = mu p and q antiparallel to the slip s. In adhesion elements
    (el == 1): |q| <= mu p. Returns max relative bound violation in slip, the largest cos(q, s) in slip
    (-1 is ideal), and the largest |q|/(mu p) in adhesion."""
    bound, cos_max, adh = 0.0, -1.0, 0.0
    for p, qx, qy, s1, s2, e in zip(pn, px, py, sx, sy, el):
        q = math.hypot(qx, qy)
        if e == 2:
            s = math.hypot(s1, s2)
            bound = max(bound, abs(q - mu * p) / (mu * p))
            if q > 0.0 and s > 0.0:
                cos_max = max(cos_max, (qx * s1 + qy * s2) / (q * s))
        elif e == 1:
            adh = max(adh, q / (mu * p))
    return {"slip_bound_rel": bound, "slip_cos_max": cos_max, "adhesion_ratio_max": adh}


if __name__ == "__main__":
    g, nu, a1, fn, mu = 82000.0, 0.28, 1.0 / 920.0, 1e4, 0.3
    a = hertz_radius(a1, fn, g, nu, g, nu)
    ds = mindlin_delta_star(mu, fn, a, g, nu, g, nu)
    print(f"a = {a:.6f} mm, delta* = {ds:.7f} mm")
    for d in (0.0014, 0.0028, 0.0042, 0.0060):
        r = mindlin_force_ratio(d, ds)
        print(f"delta = {d}: Q/(mu Fn) = {r:.5f}, c/a = {stick_radius_ratio(r):.4f}")
