#!/usr/bin/env python3
"""Independent ConvexGS for steady rolling (T=3), checked against the library data.

Written from docs/migration/specs/convexgs.md without using the Rust or the Fortran code, with its
own influence coefficients: the surface displacements of a uniformly loaded rectangle follow from
integrating the Boussinesq-Cerruti kernels of identical bodies (inflcf_oracle.py),

  int int 1/r = x ln(y + r) + y ln(x + r),   int int x^2/r^3 = y ln(x + r),   int int x y/r^3 = -r.

For every run in tests/data/convexgs the script solves the first TANG iteration from the library's
normal pressure and compares, sweep by sweep, the numbers of adhesion and slip elements with the
library's log, and the final element states and tractions with the library's solution. It needs
numpy but no Fortran library.

Variants change one detail of the specification, to show that the data detects the difference:
  rows   chi = pi with the rows in ascending instead of descending order
  skip   all elements visited in every sweep, also after 1000 sweeps
  shift  cv from shifting the indices of cs instead of the shifted coordinates

Usage (repository root):
  python3 -B tools/oracle/convexgs_oracle.py [--variant rows|skip|shift] [CASE ...]
"""
from __future__ import annotations

import argparse
import csv
import math
import os

import numpy as np

ROOT = os.path.dirname(os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
DATA = os.path.join(ROOT, "tests", "data", "convexgs")
ADHESION, SLIP = 1, 2


def table(name: str) -> list[dict]:
    with open(os.path.join(DATA, name)) as fh:
        return list(csv.DictReader(ln for ln in fh if not ln.startswith("#")))


def coefficients(nu, mx, my, dx, dy, xs, ys):
    """xx, xy and yy for the offsets -mx..mx-1, -my..my-1 of the observer, moved by (xs, ys)."""
    def corner(x, y):
        r = np.sqrt(x * x + y * y)
        u = x * np.log(y + r)
        v = y * np.log(x + r)
        return np.stack([(1 - nu) * u + v, nu * r, u + (1 - nu) * v])

    x = np.arange(-mx, mx) * dx + xs
    y = np.arange(-my, my) * dy + ys
    total = sum(sign * corner((x + a * dx)[:, None], (y + b * dy)[None, :])
                for a, b, sign in ((.5, .5, 1), (.5, -.5, -1), (-.5, .5, -1), (-.5, -.5, 1)))
    return total[0] / math.pi, -total[1] / math.pi, total[2] / math.pi


def element(state, old, s, coef, bound, eps, omega):
    """Relaxed solution of one element: adhesion, else slip along the Coulomb circle."""
    (a, b), (c, d) = coef
    free = (s[0] - a * old[0] - b * old[1], s[1] - c * old[0] - d * old[1])

    def slip_at(p):
        return free[0] + a * p[0] + b * p[1], free[1] + c * p[0] + d * p[1]

    trial = {ADHESION: "H", SLIP: "S"}[state]
    for attempt in range(1, 5):
        if trial == "P":  # the plastic branch always fails for M = 0
            trial = "H"
            continue
        if trial == "H":
            inv = 1 / (a * d - b * c)
            step = ((-d * s[0] + b * s[1]) * inv, (c * s[0] - a * s[1]) * inv)
            p = (old[0] + omega[0] * step[0], old[1] + omega[0] * step[1])
            norm = math.hypot(*p)
            violated = norm > bound
            if violated and math.hypot(old[0] + step[0], old[1] + step[1]) <= bound:
                p, violated = (p[0] * bound / norm, p[1] * bound / norm), False
            result, trial = (p, ADHESION), "S"
        else:
            norm = math.hypot(*free)
            p = (-bound * free[0] / norm, -bound * free[1] / norm)
            si = slip_at(p)
            for it in range(10):
                f1 = p[1] * si[0] - p[0] * si[1]
                f2 = p[0] ** 2 + p[1] ** 2 - bound * bound
                if it and abs(f1) + abs(f2) < 1e-4 * eps * bound:
                    break
                g11 = -2 * c * p[0] - free[1] + (a - d) * p[1]
                g12 = 2 * b * p[1] + free[0] + (a - d) * p[0]
                det = g11 * 2 * p[1] - g12 * 2 * p[0]
                if det == 0:
                    break
                p = (p[0] - (2 * p[1] * f1 - g12 * f2) / det, p[1] - (-2 * p[0] * f1 + g11 * f2) / det)
                si = slip_at(p)
            start = math.atan2(old[1], old[0])
            turn = math.remainder(math.atan2(p[1], p[0]) - start, 2 * math.pi)
            angle = start + omega[1] * turn
            p = (bound * math.cos(angle), bound * math.sin(angle))
            k = 0 if abs(p[0]) > abs(p[1]) else 1
            violated = p[k] * si[k] > 0
            result, trial = (p, SLIP), "P"
        if not violated or attempt == 4:
            return result


def solve(case: dict, rows: list[dict], eps: float, variant: str):
    mx, my, dx, dy = int(case["mx"]), int(case["my"]), float(case["dx"]), float(case["dy"])
    g, nu, mu, chi = (float(case[k]) for k in ("ga", "nu", "mu", "chi"))
    cksi, ceta, cphi = (float(case[k]) for k in ("cksi", "ceta", "cphi"))
    ix = np.array([int(r["ix"]) for r in rows])
    iy = np.array([int(r["iy"]) for r in rows])
    bound = [mu * float(r["pn"]) for r in rows]
    n = len(rows)
    cs = coefficients(nu, mx, my, dx, dy, 0.0, 0.0)
    if variant == "shift":
        cv = [np.roll(p, -1 if chi < 1 else 1, axis=0) for p in cs]
    else:
        cv = coefficients(nu, mx, my, dx, dy, math.cos(chi) * dx, math.sin(chi) * dx)
    kx, ky = ix[:, None] - ix[None, :] + mx, iy[:, None] - iy[None, :] + my
    xx, xy, yy = ((s - v)[kx, ky] / g for s, v in zip(cs, cv))
    coef = ((xx[0, 0], xy[0, 0]), (xy[0, 0], yy[0, 0]))
    x = float(case["x0"]) + ix * dx + math.cos(chi) * dx / 6
    y = float(case["y0"]) + iy * dy + math.sin(chi) * dx / 6
    rigid = (dx * (cksi - y * cphi), dx * (ceta + x * cphi))
    if case["g_digit"] == "2":
        omega = (float(case["omegah"]), float(case["omegas"]))
    else:
        omega = (1.0, 1.0) if n <= 25 else (0.5, 0.5)
    order = list(range(n))
    if chi > 1:
        order = sorted(order, key=lambda i: (iy[i], -ix[i])) if variant == "rows" else order[::-1]
    scale = float(np.sqrt(np.float32(mx * my) / np.float32(n)))
    px, py, state, history = np.zeros(n), np.zeros(n), [ADHESION] * n, []
    dif, limit = 2.0, 1.0
    while dif >= limit and len(history) < int(case["maxgs"]):
        sweep = len(history) + 1
        total = 0.0
        for i in order:
            if sweep > 1000 and sweep % 2 and state[i] == SLIP and variant != "skip":
                continue
            s = (rigid[0][i] + xx[i] @ px + xy[i] @ py, rigid[1][i] + xy[i] @ px + yy[i] @ py)
            old = (px[i], py[i])
            (px[i], py[i]), state[i] = element(state[i], old, s, coef, bound[i], eps, omega)
            total += (px[i] - old[0]) ** 2 + (py[i] - old[1]) ** 2
        dif = math.sqrt(total / (2 * n))
        limit = eps * max(1e-6, scale * math.sqrt((px @ px + py @ py) / (2 * mx * my)))
        history.append((state.count(ADHESION), state.count(SLIP)))
    return px, py, state, history


def main() -> None:
    ap = argparse.ArgumentParser(description=__doc__.split("\n")[0])
    ap.add_argument("--variant", choices=["rows", "skip", "shift"], default="")
    ap.add_argument("case", nargs="*", help="case names or their first part, e.g. B2; default: all")
    args = ap.parse_args()
    cases = {r["case"]: r for r in table("cases.csv")}
    fields, logged = {}, {}
    for r in table("fields.csv"):
        fields.setdefault((r["case"], r["run"]), []).append(r)
    for r in table("history.csv"):
        logged.setdefault((r["case"], r["run"]), []).append((int(r["nadh"]), int(r["nslip"])))
    for (name, run), rows in fields.items():
        if args.case and name not in args.case and name.split("_")[0] not in args.case:
            continue
        px, py, state, history = solve(cases[name], rows, {"r1": 1e-8, "r2": 1e-12}[run], args.variant)
        maxgs = int(cases[name]["maxgs"])
        reference = logged[(name, run)]
        first = reference[:maxgs] if len(reference) > maxgs else reference
        same = sum(a == b for a, b in zip(history, first))
        line = f"{name}/{run}: {len(history)} sweeps ({len(first)} in the log), {same} with the same counts"
        if len(first) == len(reference):  # one TANG iteration: the final state is comparable
            lx, ly = (np.array([float(r[k]) for r in rows]) for k in ("px", "py"))
            qmax = max(abs(lx).max(), abs(ly).max())
            dq = max(abs(px - lx).max(), abs(py - ly).max()) / qmax
            wrong = sum(s != int(r["el"]) for s, r in zip(state, rows))
            line += f"; {wrong} states differ; |dq| = {dq:.1e} qmax"
        print(line, flush=True)


if __name__ == "__main__":
    main()
