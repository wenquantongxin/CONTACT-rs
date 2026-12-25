#!/usr/bin/env python3
"""Golden data for steady rolling with ConvexGS, T=3 (tests/data/convexgs/).

CONTACT solves steady rolling with ConvexGS (m_solvpt.f90:1947-2322) in two situations: when it is
requested (G=2, relaxation factors given), and when the contact reaches the trailing edge of the
potential contact area, where SteadyGS and GDsteady are replaced (m_stang.f90:176-184, default
relaxation factors). The cases cover both, for rolling in +x and -x (chi = 0, pi) and once at chi = 0.009:

  A*  G=2, exterior elements at the trailing edge: SteadyGS would do as well
  B*  G=0, contact at the trailing edge: the contact just touches the column, is cut by it, a 2D strip,
      k <= 25 (omega = 1), contact on the whole grid, two separate contact areas, maxgs reached
  C*  Hertzian grids with scale 1 (cntc_setHertzContact), which always reach the trailing edge
  D*  G=2: more than 1000 sweeps (after 1000 sweeps ConvexGS visits the slip elements only in the even
      ones), and a diverging iteration (omega = 1.5)

Set-up as gen_roll_golden.py: library API, I=0, P=2, F=0, L=0, M=0, maxout=1, dq = dx, flow=6 logs, one
process per run, runs r1: eps=1e-8 and r2: eps=1e-12, perturbation runs in which the input changes by 2^-52 of its value. For every B and C case the
generator also checks that G=2 with omega = 0.5 (1.0 for k <= 25) and G=5 return the same bits as G=0.

Usage (repository root):
  python3 -B tools/fortran_ref/gen_convexgs_golden.py [--out-dir DIR] [--report DIR] [--cases A3,B1]
"""
from __future__ import annotations

import argparse
import json
import math
import os
import random
import sys
import time

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.dirname(os.path.dirname(HERE))
sys.path.insert(0, HERE)
sys.path.insert(0, os.path.join(ROOT, "tools", "oracle"))

from cntc_module3 import parse_log, run_isolated  # noqa: E402
from gen_tang_golden import diff_stats, fmt, library_identity  # noqa: E402

ULP = 2.0 ** -52  # relative change; the nearest double or the one after it
RUNS = (("r1", 1e-8), ("r2", 1e-12))
MAXGS, MAXIN = 999, 100
GD = [1, 1.0, 0.1, 1.0, 1.0, 1.0, 1.0, 0.9]
R920 = 1.0 / 920.0


def grid(mx, my, dx, dy, x0, y0, bumps, nu=0.28):
    """Explicit grid; h = min over the bumps (a, b, xc, yc, d) of d + a*(x-xc)^2 + b*(y-yc)^2."""
    return dict(kind="grid", mx=mx, my=my, dx=dx, dy=dy, x0=x0, y0=y0, bumps=bumps, nu=nu)


def hertz(mx, my, aa, bb, scale, nu=0.28):
    return dict(kind="hertz", mx=mx, my=my, aa=aa, bb=bb, scale=scale, nu=nu)


def centred(mx, my, d, cut=0, tail_left=True):
    """Circle R = 460 mm on a square grid of size d; cut removes columns on the trailing side."""
    x0 = -(mx / 2 - 0.5) * d + (cut * d if tail_left else 0.0)
    return grid(mx - cut, my, d, d, x0, -(my / 2 - 0.5) * d, [(R920, R920, 0.0, 0.0, 0.0)])


STRIP = [(0.001, 0.0, 0.0, 0.0, 0.0)]
TWO = [(R920, 1.0 / 300.0, -0.6, -4.2, 0.0), (1.0 / 500.0, R920, 2.1, 1.9, 0.004)]

# name, geometry, control, mu, (cksi, ceta, cphi), chi, G=2 omegas or None (G=0), maxgs, runs, note
CASES = [
    ("A1_strip", grid(55, 1, 0.04, 200.0, -1.05, 0.0, STRIP), ("fn", 35780.0), 0.3, (-0.00024, 0.0, 0.0), 0.0,
     (0.5, 0.5), MAXGS, ("r1", "r2"), "Carter problem; 55 elements"),
    ("A2_strip_pi", grid(55, 1, 0.04, 200.0, -1.05, 0.0, STRIP), ("fn", 35780.0), 0.3, (-0.00024, 0.0, 0.0),
     math.pi, (0.5, 0.5), MAXGS, ("r2",), "as A1; rolling in -x"),
    ("A3_circle", centred(24, 24, 0.2857529255958418), ("fn", 1e4), 0.3, (0.001, 0.0005, 0.0002), 0.0, (0.5, 0.5),
     MAXGS, ("r1", "r2"), "circle; creepages and spin"),
    ("A4_circle_pi", centred(24, 24, 0.2857529255958418), ("fn", 1e4), 0.3, (0.001, 0.0005, 0.0002), math.pi,
     (0.5, 0.5), MAXGS, ("r2",), "as A3; rolling in -x"),
    ("A5_ellipse", grid(30, 20, 0.26, 0.21, -3.72, -2.025, [(R920, 1.0 / 300.0, 0.0, 0.0, 0.0)]), ("fn", 1e4), 0.25,
     (0.0008, -0.0004, 0.0001), 0.0, (0.7, 0.9), MAXGS, ("r2",), "ellipse; omegah = 0.7 and omegas = 0.9"),
    ("A6_dxdy6", grid(9, 36, 0.6, 0.1, -2.4, -1.75, [(R920, R920, 0.0, 0.0, 0.0)]), ("fn", 1e3), 0.3,
     (0.0003, 0.0001, 0.0), 0.0, (0.5, 0.5), MAXGS, ("r2",), "dx/dy = 6"),
    ("A7_angle", centred(24, 24, 0.2857529255958418), ("fn", 1e4), 0.3, (0.001, 0.0005, 0.0002), 0.009, (0.5, 0.5),
     MAXGS, ("r2",), "as A3; rolling at chi = 0.009 rad"),
    ("B1_touch", centred(26, 26, 0.3, cut=3), ("pen", 0.0186), 0.3, (0.001, 0.0005, 0.0002), 0.0, None, MAXGS,
     ("r1", "r2"), "contact touches the trailing column"),
    ("B2_cut", centred(26, 26, 0.3, cut=6), ("pen", 0.0186), 0.3, (0.001, 0.0005, 0.0002), 0.0, None, MAXGS,
     ("r1", "r2"), "contact cut at the trailing edge"),
    ("B3_cut_pi", centred(26, 26, 0.3, cut=6, tail_left=False), ("pen", 0.0186), 0.3, (0.001, 0.0005, 0.0002),
     math.pi, None, MAXGS, ("r2",), "as B2; rolling in -x"),
    ("B4_strip", grid(40, 1, 0.04, 200.0, -0.70, 0.0, STRIP), ("fn", 35780.0), 0.3, (-0.00024, 0.0, 0.0), 0.0, None,
     MAXGS, ("r2",), "strip cut at both ends"),
    ("B5_strip_pi", grid(40, 1, 0.04, 200.0, -0.70, 0.0, STRIP), ("fn", 35780.0), 0.3, (0.00024, 0.0, 0.0), math.pi,
     None, MAXGS, ("r2",), "strip; rolling in -x"),
    ("B6_small", grid(4, 7, 1.0, 1.0, -1.0, -3.0, [(R920, R920, 0.0, 0.0, 0.0)]), ("pen", 0.0186), 0.3,
     (0.001, 0.0005, 0.0002), 0.0, None, MAXGS, ("r2",), "k <= 25 contact elements: omega = 1"),
    ("B7_full", grid(12, 10, 0.5, 0.5, -2.75, -2.25, [(1.0 / 5000.0, 1.0 / 5000.0, 0.0, 0.0, 0.0)]), ("pen", 0.05), 0.3,
     (0.002, -0.001, 0.0003), math.pi, None, MAXGS, ("r2",), "contact on the whole grid"),
    ("B8_two", grid(30, 34, 0.3, 0.3, -2.7, -6.4, TWO), ("pen", 0.02), 0.35, (-0.0012, 0.0006, -0.0003), 0.0, None,
     MAXGS, ("r2",), "two separate contact areas; one at the trailing edge"),
    ("B9_maxgs10", centred(26, 26, 0.3, cut=3), ("pen", 0.0186), 0.3, (0.001, 0.0005, 0.0002), 0.0, None, 10, ("r1",),
     "as B1 with maxgs = 10: not converged"),
    ("C1_hertz", hertz(30, 24, 6.0, 4.0, 1.0), ("fn", 8e4), 0.3, (4.5e-4, 2.4e-3, 1.1e-4), 0.0, None, MAXGS,
     ("r1", "r2"), "Hertzian grid with scale 1"),
    ("C2_hertz_pi", hertz(30, 24, 6.0, 4.0, 1.0), ("fn", 8e4), 0.3, (4.5e-4, 2.4e-3, 1.1e-4), math.pi, None, MAXGS,
     ("r2",), "as C1; rolling in -x"),
    ("D1_slow", grid(9, 9, 0.6, 0.6, -2.4, -2.4, [(R920, R920, 0.0, 0.0, 0.0)]), ("fn", 1e3), 0.3,
     (0.0006, 0.0002, 0.0001), 0.0, (0.015, 0.015), 5000, ("r2",), "omega = 0.015: more than 1000 sweeps"),
    ("D2_diverge", centred(24, 24, 0.2857529255958418), ("fn", 1e4), 0.3, (0.001, 0.0005, 0.0002), 0.0, (1.5, 1.5), 12,
     ("r1",), "omega = 1.5 with maxgs = 12: the updates grow"),
]


def build_h(g):
    out = []
    for iy in range(g["my"]):
        y = g["y0"] + iy * g["dy"]
        for ix in range(g["mx"]):
            x = g["x0"] + ix * g["dx"]
            out.append(min(d + a * (x - xc) * (x - xc) + b * (y - yc) * (y - yc) for a, b, xc, yc, d in g["bumps"]))
    return out


def library_case(c, eps, flow=6, **over):
    name, g, ctl, mu, creep, chi, omega, maxgs, runs, note = c
    d = dict(g=82000.0, nu=g["nu"], fstat=mu, fkin=mu, tang=3, force=0, cksi=creep[0], ceta=creep[1], cphi=creep[2],
             chi=chi, veloc=30000.0, g_digit=0, maxgs=maxgs, maxin=MAXIN, maxnr=30, maxout=1, eps=eps, flow=flow)
    if ctl[0] == "fn":
        d.update(norm=1, fn=ctl[1])
    else:
        d.update(norm=0, pen=ctl[1])
    if g["kind"] == "grid":
        d.update(mx=g["mx"], my=g["my"], xc1=g["x0"], yc1=g["y0"], dx=g["dx"], dy=g["dy"], dq=g["dx"], h=build_h(g))
    else:
        d.update(hertz=[-3, [g["mx"], g["my"], g["aa"], g["bb"], g["scale"]]], mx=g["mx"], my=g["my"],
                 dq=2.0 * g["scale"] * g["aa"] / g["mx"])
    if omega:
        d.update(g_digit=2, omegah=omega[0], omegas=omega[1])
    d.update(over)
    return d


FIELDS = ("fx", "fy", "mz", "fn", "pen", "pn", "px", "py", "sx", "sy", "eldiv", "ierror")


def at_boundary(el, mx, my):
    """eldiv_count_atbnd with rowcol = 0 (m_gridfunc.f90:437-490): the count cntc_calculate returns."""
    n = 0
    for iy in range(0, my, 1 if mx >= 3 else max(1, my - 1)):
        full = my >= 3 and iy in (0, my - 1)
        for ix in range(0, mx, 1 if full else max(1, mx - 1)):
            n += el[ix + mx * iy] >= 1
    return n


def main() -> None:
    ap = argparse.ArgumentParser()
    ap.add_argument("--out-dir", default=os.path.join(ROOT, "tests", "data", "convexgs"))
    ap.add_argument("--report", default=os.path.join(os.environ.get("CONTACT_WORK", "."), "runs", "convexgs_golden"))
    ap.add_argument("--cases", default="", help="comma-separated names: print only, write nothing")
    args = ap.parse_args()
    only = {v for v in args.cases.split(",") if v}
    cases = [c for c in CASES if not only or c[0] in only or c[0].split("_")[0] in only]
    head = [
        "# generator: tools/fortran_ref/gen_convexgs_golden.py",
        f"# fortran: CONTACT {library_identity()}; library API via python_intfc "
        "(tools/fortran_ref/cntc_module3.py), one process per run",
        "# flags: I=0 P=2 T=3 F=0 L=0 (fstat=fkin) M=0 maxout=1; G=82000; dq = dx; "
        f"maxin={MAXIN}; r1: eps=1e-8, r2: eps=1e-12",
    ]
    report, results, fields, history = {}, [], [], []
    t0 = time.time()
    for c in cases:
        name, g, ctl, mu, creep, chi, omega, maxgs, runs, note = c
        mx, my = g["mx"], g["my"]
        for run, eps in RUNS:
            if run not in runs:
                continue
            res = run_isolated(library_case(c, eps))
            log = parse_log(res["log"])
            replaced = "Using solver ConvexGS instead of" in res["log"]
            relax = [ln for ln in res["log"].splitlines() if "CnvxGS: Using omegah" in ln]
            assert relax and "StdyGS" not in res["log"], f"{name}: ConvexGS was not used"
            assert replaced == (omega is None), name
            k = sum(e >= 1 for e in res["eldiv"])
            used = omega or ((1.0, 1.0) if k <= 25 else (0.5, 0.5))
            assert relax[0].split("Using ")[1] == f"omegah={used[0]:7.3f}, omegas={used[1]:7.3f}", relax[0]
            # negative when the last call diverged (CNTC_err_tang), else the count of eldiv_count_atbnd
            assert res["ierror"] < 0 or res["ierror"] == at_boundary(res["eldiv"], mx, my), name
            same = all(run_isolated(library_case(c, eps, flow=0))[key] == res[key] for key in FIELDS)
            variants = {}
            if omega is None:
                for tag, over in (("G2", dict(g_digit=2, omegah=used[0], omegas=used[1])), ("G5", dict(g_digit=5, gd=GD))):
                    r = run_isolated(library_case(c, eps, flow=0, **over))
                    variants[tag] = all(r[key] == res[key] for key in FIELDS)
            pert = {}
            if g["kind"] == "grid":
                for seed in (1, 2):
                    rng = random.Random(seed)
                    hp = [v * (1.0 + ULP * rng.choice((-1.0, 1.0))) for v in build_h(g)]
                    pert[f"h_seed{seed}"] = diff_stats(res, run_isolated(library_case(c, eps, flow=0, h=hp)))
            sh = dict(cksi=creep[0] * (1 + ULP), ceta=creep[1] * (1 - ULP), cphi=creep[2] * (1 + ULP))
            pert["creep"] = diff_stats(res, run_isolated(library_case(c, eps, flow=0, **sh)))
            nadh, nslip = res["eldiv"].count(1), res["eldiv"].count(2)
            results.append([name, run, fmt(eps), fmt(res["fn"]), fmt(res["fx"]), fmt(res["fy"]), fmt(res["mz"]),
                            fmt(res["pen"]), str(res["ierror"]), str(sum(log["normcg"])), str(len(log["tang_history"])),
                            str(len(log["tang_outer"])), str(nadh), str(nslip)])
            for i, e in enumerate(res["eldiv"]):
                if e >= 1:
                    fields.append([name, run, str(i % mx), str(i // mx), str(e), fmt(res["pn"][i]), fmt(res["px"][i]),
                                   fmt(res["py"][i]), fmt(res["sx"][i]), fmt(res["sy"][i])])
            history += [[name, run, str(r[0]), str(r[1]), str(r[2]), repr(r[3]), repr(r[4])] for r in log["tang_history"]]
            grid_out = res["grid"]
            report[f"{name}/{run}"] = {
                "grid": grid_out, "ga": res["ga"], "nu": res["nu"], "ak": res["ak"], "same_without_log": same,
                "same_bits": variants, "k": k, "cnvxgs": log["cnvxgs"], "sweeps": len(log["tang_history"]),
                "tang_outer": log["tang_outer"], "perturbation": pert, "forces": [res[v] for v in ("fn", "fx", "fy", "mz")],
                "qmax": max(max(map(abs, res["px"])), max(map(abs, res["py"]))), "errors": res["log"].count("ERROR. MaxGS"),
            }
            print(name, run, {"k": k, "A/S": (nadh, nslip), "ierr": res["ierror"], "sweeps": log["cnvxgs"],
                              "hist": len(log["tang_history"]), "outer": len(log["tang_outer"]), "nolog": same,
                              "same": variants, "pert_dq": max(v["dq_rel_qmax"] for v in pert.values()),
                              "pert_states": all(v["same_states"] for v in pert.values()),
                              "max_errors": report[f"{name}/{run}"]["errors"]}, flush=True)
    if only:
        return
    os.makedirs(args.out_dir, exist_ok=True)
    os.makedirs(args.report, exist_ok=True)

    def write(fname, notes, cols, rows):
        with open(os.path.join(args.out_dir, fname), "w") as fh:
            fh.write("".join(f"# {ln}\n" for ln in notes) + "\n".join(head) + "\n" + cols + "\n")
            fh.writelines(",".join(r) + "\n" for r in rows)

    rows = []
    for c in cases:
        name, g, ctl, mu, creep, chi, omega, maxgs, runs, note = c
        rep = report[f"{name}/{runs[0]}"]
        bumps = list(g.get("bumps", [])) + [("",) * 5] * (2 - len(g.get("bumps", [])))
        gx, gy, xc1, yc1, dx, dy = rep["grid"]
        rows.append([name, g["kind"], str(gx), str(gy), fmt(dx), fmt(dy), fmt(xc1), fmt(yc1)]
                    + [v if v == "" else fmt(v) for b in bumps for v in b]
                    + [fmt(g[v]) if v in g else "" for v in ("aa", "bb", "scale")]
                    + [fmt(rep["ga"]), fmt(rep["nu"]), ctl[0], fmt(ctl[1]), fmt(mu), *map(fmt, creep), fmt(chi)]
                    + ([str(2), *map(fmt, omega)] if omega else ["0", "", ""]) + [str(maxgs), str(MAXIN), note])
    write("cases.csv", [
        "steady rolling cases (T=3) solved with ConvexGS. geometry grid: h = min over the bumps of",
        "d + a*(x-xc)*(x-xc) + b*(y-yc)*(y-yc) on x = x0 + ix*dx, y = y0 + iy*dy (x fastest); hertz: semi-axes aa, bb and",
        "scale for cntc_setHertzContact, with the grid the library made. ga, nu: material constants as the library combined",
        "them; control: normal force fn [N] or penetration pen [mm]; g_digit 0: ConvexGS replaces SteadyGS because the",
        "contact reaches the trailing edge; 2: ConvexGS requested with omegah, omegas"],
        "case,geometry,mx,my,dx,dy,x0,y0,a1,b1,xc1,yc1,d1,a2,b2,xc2,yc2,d2,aa,bb,scale,ga,nu,control,value,mu,cksi,ceta,"
        "cphi,chi,g_digit,omegah,omegas,maxgs,maxin,note", rows)
    write("results.csv", [
        "per case and run: library forces and penetration; ierror: return value of cntc_calculate, the number of contact",
        "elements on the boundary of the potential contact area, or CNTC_err_tang (< 0) on divergence; itnorm: NormCG iterations; nhist: ConvexGS sweeps of all",
        "calls together; ittang: TANG iterations"],
        "case,run,eps,fn,fx,fy,mz,pen,ierror,itnorm,nhist,ittang,nadh,nslip", results)
    write("fields.csv", [
        "library solution for the elements in contact; el: 1 adhesion, 2 slip; sx, sy: the library output ss/dq",
        "(relative slip), zero outside the slip area"], "case,run,ix,iy,el,pn,px,py,sx,sy", fields)
    write("history.csv", [
        "ConvexGS per-sweep log (flow=6): element counts after the sweep and |dPt(k)|, Eps|Pt| with 3 significant digits"],
        "case,run,itgs,nadh,nslip,dif,difid", history)
    with open(os.path.join(args.report, "report.json"), "w") as fh:
        json.dump(report, fh, indent=1)
    print(f"done in {time.time() - t0:.0f} s", flush=True)


if __name__ == "__main__":
    main()
