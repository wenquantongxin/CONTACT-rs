#!/usr/bin/env python3
"""Golden data for steady rolling with GDsteady, T=3, G=5 (tests/data/gdsteady/).

GDsteady (gdsteady.f90) is CONTACT's gradient descent solver for steady rolling. The cases run it through
the library API with explicit parameters [KDOWFB, FDECAY, BETATH, D_IFC, D_LIN, D_CNS, D_SLP, POW_S]:

  A*  E_trl with the parameters of CONTACT's performance tests (perfc_test/tang_problm_*.inp), from the
      linear regime to full slip, 2D and 3D, with gaps inside the rows; A14 and A15 bracket the scaling at
      which an element with reversed slip may return to adhesion. The strips have a lateral creepage of
      1e-8, so that their lateral tractions are not made of rounding errors
  B*  other projections and scalings: E_down(3), E_keep(0.9), E_down(2) as fall-back at beta < 0.2, and the
      scaling of perfc_test/tang_parall_*.inp
  C*  few iterations allowed: GDsteady reports stagnation and the library continues with SteadyGS (C1, C2), or
      returns the solution at the limit without a message (C3)
  E*  contact at the leading edge, where GDsteady keeps the first column free of traction (LEDGER L-053)
  P*  strips with purely longitudinal creepage: rounding errors in the lateral tractions steer the iteration
  S*  problems in which GDsteady returns a wrong solution without any message (LEDGER L-055). S1 to S5:
      an element that returned to adhesion is still scaled by almost zero; S6: the last step is zero
  W*  wheel-rail contact (module 1, D=2): the right wheel S1002 on the rail UIC60 of the Manchester benchmark,
      with the wheelset height found for 10 kN; one case per contact patch

For the E and S cases the solution of the default solver SteadyGS (G=0) is the reference, and the generator
checks that GDsteady differs from it; for the others it checks that they agree.

Set-up as gen_convexgs_golden.py: I=0, P=2, F=0, L=0, M=0, maxout=1, chi=0, dq=dx, flow=6 logs, one process
per run; runs r0: eps=1e-5, r1: eps=1e-8, r2: eps=1e-12. Five runs with the input moved by one ulp (h per
element; for W the height and the pitch velocity of the wheelset) measure how far the library's own solution
and iteration count depend on rounding.

Usage (repository root):
  python3 -B tools/fortran_ref/gen_gdsteady_golden.py [--out-dir DIR] [--report DIR] [--cases A5,C]
"""
from __future__ import annotations

import argparse
import json
import os
import random
import re
import sys
import time

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.dirname(os.path.dirname(HERE))
sys.path.insert(0, HERE)
sys.path.insert(0, os.path.join(ROOT, "tools", "oracle"))

import cntc_module1  # noqa: E402
from cntc_module3 import _num, run_isolated  # noqa: E402
from gen_convexgs_golden import R920, STRIP, build_h, centred, grid  # noqa: E402
from gen_tang_golden import diff_stats, fmt, library_identity  # noqa: E402
from gen_wr_patch_golden import PROFILES, VPITCH  # noqa: E402

ULP = 2.0 ** -52
EPS = {"r0": 1e-5, "r1": 1e-8, "r2": 1e-12}
MAXIN = 100
PERF = [1, 1.0, 0.05, 2.0, -1.0, 1.0, 2.6, 1.0]
DOWN3 = [1, -3.0, 0.05, 2.0, -1.0, 1.0, 2.6, 1.0]
KEEP = [1, 0.9, 0.05, 2.0, -1.0, 1.0, 2.6, 1.0]
FALLBACK = [2, 1.0, 0.2, 2.0, -1.0, 1.0, 2.6, 1.0]
PARALL = [1, 1.0, 0.05, 1.0, 0.0, 1.0, 1.0, 0.9]

CARTER = grid(55, 1, 0.04, 200.0, -1.05, 0.0, STRIP)
CIRCLE = centred(24, 24, 0.2857529255958418)
FINE = centred(48, 48, 0.1428764627979209)
ELLIPSE = grid(30, 20, 0.26, 0.21, -3.72, -2.025, [(R920, 1.0 / 300.0, 0.0, 0.0, 0.0)])
DXDY6 = grid(9, 36, 0.6, 0.1, -2.4, -1.75, [(R920, R920, 0.0, 0.0, 0.0)])
SMALL = grid(9, 9, 0.6, 0.6, -2.4, -2.4, [(R920, R920, 0.0, 0.0, 0.0)])
GAPS = grid(40, 30, 0.25, 0.3, -4.9, -4.4,
            [(1.0 / 500.0, R920, -2.2, 0.3, 0.0), (1.0 / 400.0, 1.0 / 500.0, 2.3, 0.6, 0.002)])
LEAD = grid(23, 26, 0.3, 0.3, -3.75, -3.75, [(R920, R920, 0.0, 0.0, 0.0)])
LEAD_CUT = grid(20, 26, 0.3, 0.3, -3.75, -3.75, [(R920, R920, 0.0, 0.0, 0.0)])
RELEASED = grid(18, 20, 0.261, 0.326, -2.2185, -3.097, [(0.000591, 0.000699, 0.0, 0.0, 0.0)])
KEPT = grid(20, 18, 0.333, 0.236, -3.1635, -2.006, [(0.000932, 0.00101, 0.0, 0.0, 0.0)])
MIXED = (0.001, 0.0005, 0.0002)

# name, geometry, control, mu, (cksi, ceta, cphi), parameters, maxgs, runs, note
CASES = [
    ("A1_carter064", CARTER, ("fn", 35780.0), 0.3, (-0.00024, 1e-8, 0.0), PERF, 999, ("r0", "r2"),
     "Carter; partial slip"),
    ("A2_carter091", CARTER, ("fn", 35780.0), 0.3, (-0.00042, 1e-8, 0.0), PERF, 999, ("r0", "r2"),
     "Carter; near full slip"),
    ("A3_carter_full", CARTER, ("fn", 35780.0), 0.3, (-0.00072, 1e-8, 0.0), PERF, 999, ("r0", "r2"),
     "Carter; full slip"),
    ("A4_xi", CIRCLE, ("fn", 1e4), 0.3, (0.0005, 0.0, 0.0), PERF, 999, ("r0", "r2"), "circle; longitudinal creepage"),
    ("A5_mixed", CIRCLE, ("fn", 1e4), 0.3, MIXED, PERF, 999, ("r0", "r1", "r2"), "circle; creepages and spin"),
    ("A6_full", CIRCLE, ("fn", 1e4), 0.3, (0.004, 0.0, 0.0), PERF, 999, ("r0", "r2"), "circle; full slip"),
    ("A7_spin", CIRCLE, ("fn", 1e4), 0.3, (0.0, 0.0, 0.0004), PERF, 999, ("r0", "r2"), "circle; spin"),
    ("A8_ellipse", ELLIPSE, ("fn", 1e4), 0.25, (0.0008, -0.0004, 0.0001), PERF, 999, ("r0", "r2"), "ellipse"),
    ("A9_dxdy6", DXDY6, ("fn", 1e3), 0.3, (0.0003, 0.0001, 0.0), PERF, 999, ("r0", "r2"), "dx/dy = 6"),
    ("A10_small", SMALL, ("fn", 1e3), 0.3, (0.0003, 0.0, 0.0), PERF, 999, ("r0", "r2"), "21 contact elements"),
    ("A11_linear", CIRCLE, ("fn", 1e4), 0.3, (1e-6, 0.0, 0.0), PERF, 999, ("r0", "r2"), "linear regime"),
    ("A12_fine", FINE, ("fn", 1e4), 0.3, MIXED, PERF, 999, ("r0",), "circle on 48 x 48"),
    ("A13_gaps", GAPS, ("pen", 0.02), 0.35, (-0.0012, 0.0006, -0.0003), PERF, 999, ("r0", "r2"),
     "two contact areas side by side in the same rows"),
    ("A14_released", RELEASED, ("pen", 0.00244), 0.357, (-0.000406, 0.000392, 0.000048), PERF, 999, ("r1",),
     "an element with reversed slip and a scaling between 0.001 and 0.01 returns to adhesion"),
    ("A15_kept", KEPT, ("pen", 0.00736), 0.413, (-0.000247, -0.00107, 0.000166), PERF, 999, ("r1",),
     "an element with reversed slip and a scaling below 0.001 stays in the slip area"),
    ("B1_down3", CIRCLE, ("fn", 1e4), 0.3, MIXED, DOWN3, 999, ("r1",), "E_down(3)"),
    ("B2_keep", CIRCLE, ("fn", 1e4), 0.3, MIXED, KEEP, 999, ("r1",), "E_keep(0.9)"),
    ("B3_parall", CIRCLE, ("fn", 1e4), 0.3, MIXED, PARALL, 999, ("r1",), "scaling of tang_parall"),
    ("B4_fallback", CARTER, ("fn", 35780.0), 0.3, (-0.00024, 1e-8, 0.0), FALLBACK, 999, ("r1",),
     "E_down(2) at beta < 0.2"),
    ("B5_fallback", ELLIPSE, ("fn", 1e4), 0.25, (0.0008, -0.0004, 0.0001), FALLBACK, 999, ("r1",),
     "E_down(2) at beta < 0.2"),
    ("B6_down3_gaps", GAPS, ("pen", 0.02), 0.35, (-0.0012, 0.0006, -0.0003), DOWN3, 999, ("r1",),
     "E_down(3) with gaps"),
    ("C1_changing", CIRCLE, ("fn", 1e4), 0.3, MIXED, PERF, 30, ("r1",),
     "maxgs = 30: the element division still changes"),
    ("C2_stagnation", CIRCLE, ("fn", 1e4), 0.3, MIXED, PERF, 50, ("r1",), "maxgs = 50: residual slip too large"),
    ("C3_limit", CIRCLE, ("fn", 1e4), 0.3, MIXED, PERF, 80, ("r1",), "maxgs = 80: stops at the limit; no message"),
    ("E1_lead", LEAD, ("pen", 0.0186), 0.3, MIXED, PERF, 999, ("r1",), "contact touches the leading column"),
    ("E2_lead_cut", LEAD_CUT, ("pen", 0.0186), 0.3, MIXED, PERF, 999, ("r1",), "contact cut at the leading edge"),
    ("P1_pure", CARTER, ("fn", 35780.0), 0.3, (-0.00024, 0.0, 0.0), PERF, 999, ("r0", "r2"),
     "as A1 without lateral creepage"),
    ("P2_pure_full", CARTER, ("fn", 35780.0), 0.3, (-0.00072, 0.0, 0.0), PERF, 999, ("r0", "r2"),
     "as A3 without lateral creepage"),
]

# name, y [mm], yaw [rad], pitch velocity relative to VPITCH[0], (d_sep, d_comb), patch, runs, note
WHEEL_RAIL = [
    ("W1_tread", 0.0, 0.0005, 1.0, (8.0, 4.0), 1, ("r0", "r1"), "y = 0"),
    ("W2_partial", 1.0, 0.0, 1.0, (8.0, 4.0), 1, ("r0", "r1"), "y = 1 mm"),
    ("W3_braked", 1.0, -0.0003, 0.9995, (8.0, 4.0), 1, ("r0", "r1"), "y = 1 mm; smaller creepage"),
    ("W4_inner", 3.0, -0.0003, 0.9995, (8.0, 4.0), 1, ("r0", "r1"), "y = 3 mm"),
    ("W5_first", 5.0, -0.0003, 0.9995, (2.0, 1.0), 1, ("r1",), "y = 5 mm; first of two patches"),
    ("W6_second", 5.0, -0.0003, 0.9995, (2.0, 1.0), 2, ("r1",), "y = 5 mm; second of two patches"),
    ("W7_flange", 7.0, 0.0, 1.0, (8.0, 4.0), 1, ("r1",), "y = 7 mm; flange contact"),
]
for name, y, yaw, pitch, (d_sep, d_comb), patch, runs, note in WHEEL_RAIL:
    state = dict(side=1, y_ws=y, roll_ws=0.0, yaw_ws=yaw, vpitch=VPITCH[0] * pitch, d_sep=d_sep, d_comb=d_comb,
                 dx=0.3, ds=0.3, **PROFILES)
    CASES.append((name, dict(state=state, patch=patch), ("wheel", None), 0.3, None, PERF, 999, runs,
                  "wheel-rail; " + note))


def symmetric(seed: int):
    """Random symmetric problem: purely longitudinal or lateral creepage on a grid centred on the contact."""
    r = random.Random(seed)
    kind = seed % 3
    if kind == 0:
        mx, my, dx, dy, a1, b1 = r.randint(20, 70), 1, r.uniform(.03, .1), 200., .001, 0.
    else:
        mx, my, dx = r.randint(16, 50), r.randint(9, 31), r.uniform(.1, .4)
        dy, a1, b1 = dx * r.uniform(.5, 1.5), 10 ** r.uniform(-3.3, -2.3), 10 ** r.uniform(-3.3, -2.3)
    half = (mx / 2 - 1.2) * dx * r.uniform(.4, .95)
    ctl = ("pen", a1 * half * half * 1.6) if my > 1 else ("fn", 35780.)
    c = 10 ** r.uniform(-4.3, -2) * r.choice((-1, 1))
    eps = 10 ** r.uniform(-8, -4)
    creep = (c, 0., 0.) if kind != 2 else (0., c, 0.)
    g = grid(mx, my, dx, dy, -.5 * dx * (mx - 1), -.5 * dy * (my - 1), [(a1, b1, 0., 0., 0.)])
    return g, ctl, creep, eps


for name, seed, note in (("S1_strip", 669, "strip; longitudinal creepage"),
                         ("S2_strip_full", 2220, "strip; full slip"),
                         ("S3_lateral", 1226, "ellipse; lateral creepage"),
                         ("S4_long", 2605, "ellipse; longitudinal creepage"),
                         ("S5_lateral", 161, "ellipse; lateral creepage")):
    g_, ctl_, creep_, eps_ = symmetric(seed)
    EPS[name.split("_")[0].lower()] = eps_
    CASES.append((name, g_, ctl_, 0.3, creep_, PERF, 999, (name.split("_")[0].lower(),), note))
CASES.append(("S6_zero_step", CARTER, ("fn", 35780.0), 0.3, (-0.00024, 1e-10, 0.0), FALLBACK, 999, ("r2",),
              "as B4 with a lateral creepage of 1e-10 and eps = 1e-12"))


def library_case(c, eps, flow=6, **over):
    name, g, ctl, mu, creep, gd, maxgs, runs, note = c
    d = dict(g=82000.0, nu=g["nu"], fstat=mu, fkin=mu, tang=3, force=0, cksi=creep[0], ceta=creep[1], cphi=creep[2],
             chi=0.0, veloc=30000.0, g_digit=5, gd=gd, maxgs=maxgs, maxin=MAXIN, maxnr=30, maxout=1, eps=eps, flow=flow,
             mx=g["mx"], my=g["my"], xc1=g["x0"], yc1=g["y0"], dx=g["dx"], dy=g["dy"], dq=g["dx"], h=build_h(g))
    d.update(dict(norm=1, fn=ctl[1]) if ctl[0] == "fn" else dict(norm=0, pen=ctl[1]))
    d.update(over)
    return d


def height(state):
    """Height of the wheelset [mm] at which the default solver finds the prescribed vertical force."""
    return cntc_module1.run_isolated(dict(state, eps=1e-5))["ws_position"][2]


def solve(c, eps, flow=6, seed=0, **over):
    """One library run. Returns the result, the solver's log, and the grid and creepages as in cases.csv."""
    name, g, ctl, mu, creep, gd, maxgs, runs, note = c
    r = random.Random(seed)

    def move(v):
        return v * (1.0 + ULP * r.choice((-1.0, 1.0))) if seed else v

    if ctl[0] != "wheel":
        res = run_isolated(library_case(c, eps, flow, h=[move(v) for v in build_h(g)], **over))
        return res, res.get("log", ""), g, creep
    st = g["state"]
    if "z_ws" not in st:
        st["z_ws"] = height(st)
    out = cntc_module1.run_isolated(dict(st, norm=0, z_ws=move(st["z_ws"]), vpitch=move(st["vpitch"]), g_digit=5,
                                         gd=gd, maxgs=maxgs, maxin=MAXIN, eps=eps, flow=flow) | over)
    p = out["patches"][g["patch"] - 1]
    p["ierror"] = out["ierror"]
    # the patches are solved in their order; the spin centre is the origin of the coordinates
    log = out.get("log", "").split("Norm: final element division")
    assert flow == 0 or len(log) == len(out["patches"]) + 1, name
    where = dict(mx=p["mx"], my=p["my"], dx=p["dx"], dy=p["dy"], x0=p["xc1"] - p["xcp_pot"],
                 y0=p["yc1"] - p["ycp_pot"], bumps=[])
    assert p["dq"] == p["dx"] and p["chi"] == 0 and p["ak"] == 0 and set(p["mu"]) <= {0.0, mu}, name
    return p, log[g["patch"]] if flow else "", where, (p["cksi"], p["ceta"], p["cphi"])


_ITER = re.compile(r"^\s*(\d+), size A, S =\s*(\d+)\s+(\d+), \|dPt\(k\)\|, Eps\|Pt\|:\s*(\S+)\s+([^\s,]+), "
                   r"beta=\s*(\S+?)\s*(\d+)$")
_OUTER = re.compile(r"^\s*(\d+), Tang: size of Adhes, Slip area :\s*(\d+)\s+(\d+)")


def parse(text: str) -> dict:
    """GDsteady log: per call the iterations (number, nadh, nslip, dif, difid, beta, line search trials), the
    trials in total, the E_down fall-back steps, how it ended, and the sweeps of a SteadyGS that took over."""
    calls, gs, rows, tang = [], [], [], 0
    down = trials = 0
    for line in text.splitlines():
        m = _ITER.match(line)
        if m:
            rows.append((int(m[1]), int(m[2]), int(m[3]), _num(m[4]), _num(m[5]), float(m[6]), int(m[7])))
        elif _OUTER.match(line):
            tang += 1
        elif "switching to E_down" in line:
            down += 1
        elif m := re.search(r"GDstdy:\s*(\d+) iterations", line):
            calls.append([int(m[1]), "ok"])
        elif m := re.search(r"(\d+) linesearch iterations", line):
            trials += int(m[1])
        elif "El.division keeps changing" in line:
            calls[-1][1] = "changing"
        elif "Estim. Avg Rate of Conv" in line and "MaxGD" in line:
            calls[-1][1] = "diverging"
        elif "Stagnation in GDstdy" in line:
            calls[-1][1] = "stagnation"
        elif m := re.search(r"StdyGS:\s*(\d+) iterations", line):
            gs.append(int(m[1]))
    return dict(calls=calls, steadygs=gs, rows=rows, down=down, trials=trials, tang=tang)


FIELDS = ("fx", "fy", "mz", "fn", "pen", "pn", "px", "py", "sx", "sy", "eldiv", "ierror")


def main() -> None:
    ap = argparse.ArgumentParser()
    ap.add_argument("--out-dir", default=os.path.join(ROOT, "tests", "data", "gdsteady"))
    ap.add_argument("--report", default=os.path.join(os.environ.get("CONTACT_WORK", "."), "runs", "gdsteady_golden"))
    ap.add_argument("--cases", default="", help="comma-separated names or prefixes: print only, write nothing")
    args = ap.parse_args()
    only = [v for v in args.cases.split(",") if v]
    cases = [c for c in CASES if not only or any(c[0].startswith(v) for v in only)]
    head = [
        "# generator: tools/fortran_ref/gen_gdsteady_golden.py",
        f"# fortran: CONTACT {library_identity()}; library API via python_intfc "
        "(tools/fortran_ref/cntc_module3.py and cntc_module1.py), one process per run",
        f"# flags: I=0 P=2 T=3 F=0 L=0 (fstat=fkin) M=0 G=5 maxout=1 maxin={MAXIN}; G=82000; chi=0; dq=dx",
    ]
    results, fields, history, report = [], [], [], {}
    t0 = time.time()
    for c in cases:
        name, runs = c[0], c[7]
        for run in runs:
            eps = EPS[run]
            res, text, g, creep = solve(c, eps)
            log = parse(text)
            quiet = solve(c, eps, flow=0)[0]
            assert all(quiet[k] == res[k] for k in FIELDS), f"{name}: the log level changes the result"
            assert res["ierror"] >= 0 and log["calls"] and log["rows"], name
            ref = solve(c, eps, flow=0, g_digit=0)[0]
            other = diff_stats(ref, res)
            if name[0] in "ES":
                assert other["dq_rel_qmax"] > 0.02, f"{name}: GDsteady agrees with SteadyGS"
            else:
                assert other["same_states"] and other["dq_rel_qmax"] < 1e3 * eps, f"{name}: {other}"
            pert, steps, trials = [], [], []
            for seed in range(1, 6):
                r, text = solve(c, eps, seed=seed)[:2]
                pert.append(diff_stats(res, r))
                pl = parse(text)
                steps.append(sum(v[0] for v in pl["calls"]))
                trials.append(pl["trials"])
            sol = ref if name[0] in "ES" else res
            own = sum(v[0] for v in log["calls"])
            spread = f"{max(p['dq_rel_qmax'] for p in pert):.1e}"
            results.append([name, run] + [fmt(v) for v in (eps, *(sol[k] for k in ("fn", "fx", "fy", "mz", "pen")),
                                                           res["fx"], res["fy"])]
                           + [str(v) for v in (own, min(steps + [own]), max(steps + [own]), log["trials"],
                                               min(trials + [log["trials"]]), max(trials + [log["trials"]]), log["down"],
                                               "+".join(v[1] for v in log["calls"]), sum(log["steadygs"]), log["tang"],
                                               sol["eldiv"].count(1), sol["eldiv"].count(2), spread)])
            for i, e in enumerate(sol["eldiv"]):
                if e >= 1:
                    fields.append([name, run, str(i % g["mx"]), str(i // g["mx"]), str(e)]
                                  + [fmt(sol[k][i]) for k in ("pn", "px", "py", "sx", "sy")])
            history += [[name, run] + [str(v) for v in r] for r in log.pop("rows")]
            report[f"{name}/{run}"] = {"ga": res["ga"], "nu": res["nu"], "grid": g, "creep": creep, "log": log,
                                       "perturbation": pert, "steps": steps, "trials": trials, "against_steadygs": other}
            print(name, run, {"k": sum(e > 0 for e in sol["eldiv"]), **log, "steps±": (min(steps), max(steps)),
                              "pert": spread, "same": all(p["same_states"] for p in pert),
                              "vs GS": f"{other['dq_rel_qmax']:.1e}"}, flush=True)
    if only:
        return
    os.makedirs(args.out_dir, exist_ok=True)
    os.makedirs(args.report, exist_ok=True)

    def write(fname, notes, cols, rows):
        with open(os.path.join(args.out_dir, fname), "w") as fh:
            fh.write("".join(f"# {ln}\n" for ln in notes) + "\n".join(head) + "\n" + cols + "\n")
            fh.writelines(",".join(r) + "\n" for r in rows)

    rows = []
    for name, _, ctl, mu, _, gd, maxgs, runs, note in cases:
        rep = report[f"{name}/{runs[0]}"]
        g = rep["grid"]
        bumps = list(g["bumps"]) + [("",) * 5] * (2 - len(g["bumps"]))
        rows.append([name, str(g["mx"]), str(g["my"]), *(fmt(g[k]) for k in ("dx", "dy", "x0", "y0"))]
                    + [v if v == "" else fmt(v) for b in bumps for v in b]
                    + [fmt(rep["ga"]), fmt(rep["nu"]), ctl[0], "" if ctl[1] is None else fmt(ctl[1]), fmt(mu)]
                    + [*map(fmt, rep["creep"]), str(gd[0]), *map(fmt, gd[1:]), str(maxgs), str(MAXIN), note])
    write("cases.csv", [
        "steady rolling cases (T=3, chi=0) solved with GDsteady (G=5). Undeformed distance: h = min over the bumps of",
        "d + a*(x-xc)*(x-xc) + b*(y-yc)*(y-yc) on x = x0 + ix*dx, y = y0 + iy*dy (x fastest). ga, nu: material constants as",
        "the library combined them; control: normal force fn [N], penetration pen [mm] or wheel: a wheel-rail contact patch,",
        "for which only the solution is given; the coordinates start at the spin centre; kdowfb .. pow_s: GDsteady parameters"],
        "case,mx,my,dx,dy,x0,y0,a1,b1,xc1,yc1,d1,a2,b2,xc2,yc2,d2,ga,nu,control,value,mu,cksi,ceta,cphi,kdowfb,fdecay,betath,"
        "d_ifc,d_lin,d_cns,d_slp,pow_s,maxgs,maxin,note", rows)
    write("results.csv", [
        "per case and run: forces and penetration of the reference solution, which is SteadyGS's (G=0) for the cases E and S and",
        "GDsteady's for the others; gd_fx, gd_fy: forces of GDsteady; steps, trials: GDsteady iterations and line search trials",
        "with their range over five runs with the input moved by one ulp; down: E_down fall-back steps; ending: per call ok,",
        "changing, diverging or stagnation (the last three: SteadyGS takes over with gs sweeps); ittang: TANG iterations;",
        "pert: largest change of the tractions over the five runs, relative to their maximum"],
        "case,run,eps,fn,fx,fy,mz,pen,gd_fx,gd_fy,steps,steps_min,steps_max,trials,trials_min,trials_max,down,ending,gs,ittang,"
        "nadh,nslip,pert", results)
    write("fields.csv", [
        "reference solution (see results.csv) for the elements in contact; el: 1 adhesion, 2 slip; sx, sy: ss/dq in the slip area"],
        "case,run,ix,iy,el,pn,px,py,sx,sy", fields)
    write("history.csv", [
        "GDsteady log (flow=6): element counts after the iteration, |dPt(k)| and Eps|Pt| with 3 significant digits, beta with 6",
        "decimals, line search trials"], "case,run,itgd,nadh,nslip,dif,difid,beta,trials", history)
    with open(os.path.join(args.report, "report.json"), "w") as fh:
        json.dump(report, fh, indent=1)
    print(f"done in {time.time() - t0:.0f} s", flush=True)


if __name__ == "__main__":
    main()
