#!/usr/bin/env python3
"""Golden data for steady rolling with SteadyGS, T=3 (tests/data/rolling/).

Same set-up as gen_tang_golden.py (library API, I=0, P=2, N=1, F=0, L=0, M=0, G=0, maxout=1, flow=6
logs, runs r1: eps=1e-8 and r2: eps=1e-12, 1-ulp perturbation runs), with T=3 (steady rolling):
creepages cksi, ceta [-] and spin cphi [rad/mm], rolling direction chi = 0 or pi, dq = dx (SteadyGS
forces it). The tangential solver is SteadyGS (m_solvpt.f90:2326-2755) unless the contact reaches
the trailing edge, in which case CONTACT switches to ConvexGS (m_stang.f90:179-184); the case G1
records that switch.

Problems: 2D strips (my = 1, dy = 200) for Carter's problem at three grid sizes; 3D Hertzian
contacts covering the relaxation-parameter branches of m_stang.f90:191-217 (k <= 25; dx/dy <= 5,
<= 15, > 15); circles with nu = 0.25 in the linear regime for Kalker's creep coefficients.

Usage (repository root):
  python3 -I -B tools/fortran_ref/gen_roll_golden.py [--out-dir DIR] [--report DIR]
"""
from __future__ import annotations

import argparse
import datetime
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
import roll_oracle as orc  # noqa: E402

RUNS = (("r1", 1e-8), ("r2", 1e-12))
ULP = 2.0 ** -52
MAXGS, MAXIN = 999, 100
STEEL = (82000.0, 0.28)


def strip(name, dx, note):
    # Carter example of the CONTACT distribution (examples/carter2d.inp): R = 500, a = 1, x in [-1.05, 1.11]
    mx = int(round(2.16 / dx)) + 1
    return dict(name=name, a1=0.001, b1=0.0, mx=mx, my=1, dx=dx, dy=200.0, x0=-1.05, y0=0.0,
                g=STEEL[0], nu=STEEL[1], fn=35780.0, note=note)


def ellipse(name, a1, b1, mx, my, dx, dy, nu, fn, note, xoff=0.0, yoff=0.0):
    return dict(name=name, a1=a1, b1=b1, mx=mx, my=my, dx=dx, dy=dy, x0=-(mx / 2 - 0.5) * dx + xoff,
                y0=-(my / 2 - 0.5) * dy + yoff, g=STEEL[0], nu=nu, fn=fn, note=note)


def make_problems():
    p = [
        strip("Q1_strip_dx04", 0.04, "Carter; 55 elements, as examples/carter2d.inp"),
        strip("Q2_strip_dx02", 0.02, "Carter; 109 elements"),
        strip("Q3_strip_dx01", 0.01, "Carter; 217 elements"),
        ellipse("Q4_circle", 1.0 / 920.0, 1.0 / 920.0, 24, 24, 0.2857529255958418, 0.2857529255958418,
                0.28, 1e4, "circle 24 x 24 (as P1 of the shift data); dx/dy = 1"),
        ellipse("Q5_circle_nu25", 1.0 / 920.0, 1.0 / 920.0, 24, 24, 0.29, 0.29, 0.25, 1e4,
                "circle, nu = 0.25 (Kalker table entry)"),
        ellipse("Q6_circle_nu25_n48", 1.0 / 920.0, 1.0 / 920.0, 48, 48, 0.145, 0.145, 0.25, 1e4,
                "circle, nu = 0.25, 48 x 48"),
        ellipse("Q7_ellipse", 1.0 / 920.0, 1.0 / 300.0, 30, 20, 0.26, 0.21, 0.28, 1e4,
                "ellipse; dx != dy; grid offset", xoff=0.05, yoff=-0.03),
        ellipse("Q8_dxdy6", 1.0 / 920.0, 1.0 / 920.0, 9, 36, 0.6, 0.1, 0.28, 1e3,
                "circle on elements with dx/dy = 6: omegah = omegas = 0.8"),
        ellipse("Q9_dxdy20", 1.0 / 920.0, 1.0 / 920.0, 9, 110, 0.6, 0.03, 0.28, 1e3,
                "circle on elements with dx/dy = 20: omegah = 0.8, omegas = 0.6"),
        ellipse("Q10_small", 1.0 / 920.0, 1.0 / 920.0, 9, 9, 0.6, 0.6, 0.28, 1e3,
                "k <= 25 contact elements: omegah = omegas = 1"),
        ellipse("Q11_guard", 1.0 / 920.0, 1.0 / 920.0, 20, 24, 0.2857529255958418, 0.2857529255958418,
                0.28, 1e4, "contact reaches the trailing edge: ConvexGS instead of SteadyGS", xoff=0.2857529255958418 * 2),
    ]
    return {q["name"]: q for q in p}


# name, problem, mu, cksi, ceta, cphi, chi, store fields for (runs), note[, maxgs]
CASES = [
    ("C1_carter036", "Q1_strip_dx04", 0.3, -0.00012, 0.0, 0.0, 0.0, ("r1",), "Carter F/muFn = 0.36"),
    ("C2_carter064", "Q1_strip_dx04", 0.3, -0.00024, 0.0, 0.0, 0.0, ("r1", "r2"), "Carter 0.64 (example)"),
    ("C3_carter091", "Q1_strip_dx04", 0.3, -0.00042, 0.0, 0.0, 0.0, ("r1",), "Carter 0.91"),
    ("C4_carter_full", "Q1_strip_dx04", 0.3, -0.00072, 0.0, 0.0, 0.0, ("r1",), "full slip"),
    ("C5_carter_pos", "Q1_strip_dx04", 0.3, 0.00024, 0.0, 0.0, 0.0, ("r1",), "opposite creepage"),
    ("C6_carter_chipi", "Q1_strip_dx04", 0.3, -0.00024, 0.0, 0.0, math.pi, ("r1", "r2"), "rolling in -x"),
    ("C7_carter_dx02", "Q2_strip_dx02", 0.3, -0.00024, 0.0, 0.0, 0.0, ("r1",), "refined"),
    ("C8_carter_dx01", "Q3_strip_dx01", 0.3, -0.00024, 0.0, 0.0, 0.0, ("r1",), "refined twice"),
    ("D1_xi", "Q4_circle", 0.3, 0.0005, 0.0, 0.0, 0.0, ("r1", "r2"), "longitudinal creepage"),
    ("D2_mixed", "Q4_circle", 0.3, 0.001, 0.0005, 0.0002, 0.0, ("r1", "r2"), "creepages and spin"),
    ("D3_full", "Q4_circle", 0.3, 0.004, 0.0, 0.0, 0.0, ("r1",), "full slip"),
    ("D4_spin", "Q4_circle", 0.3, 0.0, 0.0, 0.0004, 0.0, ("r1",), "spin only"),
    ("D5_chipi", "Q4_circle", 0.3, 0.001, 0.0005, 0.0002, math.pi, ("r1",), "as D2, rolling in -x"),
    ("D6_ellipse", "Q7_ellipse", 0.25, 0.0008, -0.0004, 0.0001, 0.0, ("r1", "r2"), "ellipse"),
    ("D7_dxdy6", "Q8_dxdy6", 0.3, 0.0003, 0.0001, 0.0, 0.0, ("r1",), "omega 0.8 / 0.8"),
    ("D8_dxdy20", "Q9_dxdy20", 0.3, 0.0003, 0.0001, 0.0, 0.0, ("r1",), "omega 0.8 / 0.6"),
    ("D9_small", "Q10_small", 0.3, 0.0003, 0.0, 0.0, 0.0, ("r1",), "omega 1 / 1"),
    ("D10_maxgs10", "Q4_circle", 0.3, 0.001, 0.0005, 0.0002, 0.0, ("r1",),
     "maxgs = 10: NormCG and SteadyGS stop unconverged", 10),
    ("K1_c11", "Q5_circle_nu25", 0.3, 1e-6, 0.0, 0.0, 0.0, ("r1",), "Kalker linear regime: C11"),
    ("K2_c22", "Q5_circle_nu25", 0.3, 0.0, 1e-6, 0.0, 0.0, ("r1",), "Kalker linear regime: C22"),
    ("K3_c23", "Q5_circle_nu25", 0.3, 0.0, 0.0, 1e-6, 0.0, ("r1",), "Kalker linear regime: C23 (spin)"),
    ("K4_c11_n48", "Q6_circle_nu25_n48", 0.3, 1e-6, 0.0, 0.0, 0.0, (), "C11 on 48 x 48; results only"),
    ("G1_guard", "Q11_guard", 0.3, 0.0005, 0.0, 0.0, 0.0, (), "ConvexGS fallback; results only"),
]


def case_maxgs(c):
    return c[9] if len(c) > 9 else MAXGS


def normal_key(c):
    return c[1] if case_maxgs(c) == MAXGS else f"{c[1]}_maxgs{case_maxgs(c)}"


def coords(p):
    return ([p["x0"] + ix * p["dx"] for ix in range(p["mx"])], [p["y0"] + iy * p["dy"] for iy in range(p["my"])])


def build_h(p):
    """h = (a1*x)*x + (b1*y)*y, x fastest."""
    xs, ys = coords(p)
    return [p["a1"] * x * x + p["b1"] * y * y for y in ys for x in xs]


def library_case(p, c, eps, h, shift=None, flow=6):
    name, _, mu, cksi, ceta, cphi, chi = c[:7]
    if shift is not None:
        cksi, ceta, cphi = shift
    return dict(mx=p["mx"], my=p["my"], xc1=p["x0"], yc1=p["y0"], dx=p["dx"], dy=p["dy"], h=h, g=p["g"],
                nu=p["nu"], fstat=mu, fkin=mu, norm=1, fn=p["fn"], tang=3, force=0, cksi=cksi, ceta=ceta,
                cphi=cphi, chi=chi, dq=p["dx"], veloc=30000.0, g_digit=0, maxgs=case_maxgs(c), maxin=MAXIN,
                maxnr=30, maxout=1, eps=eps, flow=flow)


def expected_w(p, c):
    """Library field wx, wy = (1/dq)*hs with hs = -(dq*u) (m_sdis.f90:534-579, contact_addon.f90 getfielddata)."""
    _, _, _, cksi, ceta, cphi, chi = c[:7]
    dq = p["dx"]
    xofs = math.cos(chi) * dq * (1.0 / 6.0)
    yofs = math.sin(chi) * dq * (1.0 / 6.0)
    xs, ys = coords(p)
    out = []
    for y in ys:
        for x in xs:
            ux = (-((y + yofs) - 0.0)) * cphi + 0.0 + cksi
            uy = ((x + xofs) - 0.0) * cphi + 0.0 + ceta
            out.append(((1.0 / dq) * (-(dq * ux)), (1.0 / dq) * (-(dq * uy))))
    return out


def main() -> None:
    ap = argparse.ArgumentParser()
    ap.add_argument("--out-dir", default=os.path.join(ROOT, "tests", "data", "rolling"))
    ap.add_argument("--report", default=os.path.join(os.environ.get("CONTACT_WORK", "."), "runs", "roll_golden"))
    args = ap.parse_args()
    os.makedirs(args.out_dir, exist_ok=True)
    os.makedirs(args.report, exist_ok=True)
    problems = make_problems()
    head = [
        "# generator: tools/fortran_ref/gen_roll_golden.py",
        f"# fortran: CONTACT {library_identity()}; library API via python_intfc "
        "(tools/fortran_ref/cntc_module3.py), one process per run",
        "# flags: I=0 P=2 N=1 T=3 F=0 L=0 (fstat=fkin) M=0 G=0 maxout=1; dq = dx; "
        f"maxgs={MAXGS} unless stated, maxin={MAXIN}; r1: eps=1e-8, r2: eps=1e-12",
        f"# date: {datetime.date.today().isoformat()}",
    ]
    report = {"cases": {}, "problems": {}}
    results_rows, field_rows, normal_rows, hist_rows = [], [], [], []
    normal_ref = {}
    need_normal = {(normal_key(c), run) for c in CASES for run in c[7]}
    t0 = time.time()
    for c in CASES:
        name, pname, mu, cksi, ceta, cphi, chi, store, note = c[:9]
        p = problems[pname]
        nkey = normal_key(c)
        h = build_h(p)
        mx, my = p["mx"], p["my"]
        for run, eps in RUNS:
            res = run_isolated(library_case(p, c, eps, h))
            quiet = run_isolated(library_case(p, c, eps, h, flow=0))
            keys = ("fx", "fy", "mz", "fn", "pen", "pn", "px", "py", "sx", "sy", "wx", "wy", "eldiv", "ga", "nu", "ak")
            flow_ok = all(res[k] == quiet[k] for k in keys)
            log = parse_log(res["log"])
            convexgs = "Using solver ConvexGS instead of" in res["log"]
            w_bad = sum((wx != res["wx"][i]) + (wy != res["wy"][i])
                        for i, (wx, wy) in enumerate(expected_w(p, c)) if res["eldiv"][i] >= 1)
            key = (nkey, run)
            if key not in normal_ref:
                normal_ref[key] = (res["pn"], [e >= 1 for e in res["eldiv"]], res["pen"])
                if key in need_normal:
                    for iy in range(my):
                        for ix in range(mx):
                            ii = ix + mx * iy
                            if res["eldiv"][ii] >= 1:
                                normal_rows.append([nkey, run, str(ix), str(iy), fmt(res["pn"][ii])])
            npn, ncon, npen = normal_ref[key]
            normal_same = res["pn"] == npn and [e >= 1 for e in res["eldiv"]] == ncon and res["pen"] == npen
            ring = [ix + mx * iy for iy in range(my) for ix in range(mx)
                    if ix in (0, mx - 1) or (my > 1 and iy in (0, my - 1))]
            boundary_contact = sum(res["eldiv"][ii] >= 1 for ii in ring)
            pert = {}
            for seed in (1, 2):
                rng = random.Random(seed)
                hp = [v * (1.0 + ULP * rng.choice((-1.0, 1.0))) for v in h]
                pert[f"h_seed{seed}"] = diff_stats(res, run_isolated(library_case(p, c, eps, hp, flow=0)))
            if (cksi, ceta, cphi) != (0.0, 0.0, 0.0):
                sh = (cksi * (1 + ULP), ceta * (1 - ULP), cphi * (1 + ULP))
                pert["shift"] = diff_stats(res, run_isolated(library_case(p, c, eps, h, shift=sh, flow=0)))
            nadh = sum(e == 1 for e in res["eldiv"])
            nslip = sum(e == 2 for e in res["eldiv"])
            ref = orc.reference(p, mu, cksi, ceta, cphi)
            results_rows.append([name, run, fmt(eps), fmt(res["fn"]), fmt(res["fx"]), fmt(res["fy"]), fmt(res["mz"]),
                                 fmt(res["pen"]), str(sum(log["normcg"])), str(sum(log["stdygs"])),
                                 str(len(log["tang_history"])), str(len(log["tang_outer"])), str(nadh), str(nslip),
                                 str(int(convexgs)), ref["kind"], fmt(ref["value"]) if ref["kind"] else "",
                                 str(int(run in store))])
            if run in store:
                for iy in range(my):
                    for ix in range(mx):
                        ii = ix + mx * iy
                        if res["eldiv"][ii] >= 1:
                            field_rows.append([name, run, str(ix), str(iy), str(res["eldiv"][ii]), fmt(res["px"][ii]),
                                               fmt(res["py"][ii]), fmt(res["sx"][ii]), fmt(res["sy"][ii])])
            for rec in log["tang_history"]:
                hist_rows.append([name, run, str(rec[0]), str(rec[1]), str(rec[2]), repr(rec[3]), repr(rec[4])])
            got = orc.measured(ref, p, mu, res, cksi, ceta, cphi)
            report["cases"][f"{name}/{run}"] = {
                "flow_independent": flow_ok, "rigid_slip_mismatches": w_bad, "normal_same": normal_same,
                "boundary_contact": boundary_contact, "ierror": res["ierror"], "convexgs": convexgs,
                "stdygs": log["stdygs"], "history_rows": len(log["tang_history"]), "tang_outer": log["tang_outer"],
                "omega": [l.strip() for l in res["log"].splitlines() if "Omegah" in l][:1],
                "nadh": nadh, "nslip": nslip, "forces": [res["fn"], res["fx"], res["fy"], res["mz"]],
                "reference": ref, "measured": got, "perturbation": pert,
            }
            print(name, run, {"it": log["stdygs"], "hist": len(log["tang_history"]), "A/S": (nadh, nslip),
                              "flow_ok": flow_ok, "w_bad": w_bad, "norm_same": normal_same, "ring": boundary_contact,
                              "cgs": convexgs, "pert_dq": max(v["dq_rel_qmax"] for v in pert.values()),
                              "pert_states": all(v["same_states"] for v in pert.values()),
                              "ref": (ref["kind"], ref["value"], got)}, flush=True)
            report["problems"][pname] = {**p, "ga": res["ga"], "nu_lib": res["nu"], "ak": res["ak"]}
    report["seconds"] = time.time() - t0

    with open(os.path.join(args.out_dir, "problems.csv"), "w") as fh:
        fh.write("# normal problems: h = (a1*x)*x + (b1*y)*y on x = x0 + ix*dx, y = y0 + iy*dy (x fastest);\n"
                 "# identical bodies; ga, nu, ak as the library computed them\n" + "\n".join(head) + "\n")
        fh.write("problem,a1,b1,mx,my,dx,dy,x0,y0,ga,nu,ak,fn,note\n")
        for pname, p in problems.items():
            q = report["problems"][pname]
            fh.write(",".join([pname, fmt(p["a1"]), fmt(p["b1"]), str(p["mx"]), str(p["my"]), fmt(p["dx"]),
                               fmt(p["dy"]), fmt(p["x0"]), fmt(p["y0"]), fmt(q["ga"]), fmt(q["nu_lib"]),
                               fmt(q["ak"]), fmt(p["fn"]), p["note"].replace(",", ";")]) + "\n")
    with open(os.path.join(args.out_dir, "cases.csv"), "w") as fh:
        fh.write("# steady rolling cases (T=3): creepages cksi, ceta [-], spin cphi [rad/mm], rolling direction\n"
                 "# chi [rad]; normal: key of the normal solution in normal_fields.csv\n" + "\n".join(head) + "\n")
        fh.write("case,problem,normal,mu,cksi,ceta,cphi,chi,maxgs,maxin,note\n")
        for c in CASES:
            name, pname, mu, cksi, ceta, cphi, chi, store, note = c[:9]
            fh.write(",".join([name, pname, normal_key(c), fmt(mu), fmt(cksi), fmt(ceta), fmt(cphi), fmt(chi),
                               str(case_maxgs(c)), str(MAXIN), note.replace(",", ";")]) + "\n")
    with open(os.path.join(args.out_dir, "results.csv"), "w") as fh:
        fh.write("# per case and run: library forces; itnorm: NormCG iterations; itgs: SteadyGS iterations when\n"
                 "# it reported convergence (0 if it did not print a count); nhist: logged tangential iterations;\n"
                 "# ittang: TANG iterations; convexgs: CONTACT switched to ConvexGS; ref: analytic reference kind\n"
                 "# (carter: |Fx|/(mu Fn); c11, c22: -F/(G a b creepage); c23: -Fy/(G c^3 cphi)) and its value\n"
                 + "\n".join(head) + "\n")
        fh.write("case,run,eps,fn,fx,fy,mz,pen,itnorm,itgs,nhist,ittang,nadh,nslip,convexgs,ref,refval,fields\n")
        for r in results_rows:
            fh.write(",".join(r) + "\n")
    with open(os.path.join(args.out_dir, "normal_fields.csv"), "w") as fh:
        fh.write("# library normal pressure for the elements in contact; stored for the (normal, run) pairs whose\n"
                 "# tangential fields are stored\n" + "\n".join(head) + "\n")
        fh.write("problem,run,ix,iy,pn\n")
        for r in normal_rows:
            fh.write(",".join(r) + "\n")
    with open(os.path.join(args.out_dir, "fields.csv"), "w") as fh:
        fh.write("# library tangential solution for the elements in contact; el: 1 adhesion, 2 slip; sx, sy: the\n"
                 "# library output ss/dq (relative slip), zero outside the slip area\n" + "\n".join(head) + "\n")
        fh.write("case,run,ix,iy,el,px,py,sx,sy\n")
        for r in field_rows:
            fh.write(",".join(r) + "\n")
    with open(os.path.join(args.out_dir, "history.csv"), "w") as fh:
        fh.write("# SteadyGS per-iteration log (flow=6): element counts after the sweep and |dPt(k)|, Eps|Pt|\n"
                 "# with 3 significant digits\n" + "\n".join(head) + "\n")
        fh.write("case,run,itgs,nadh,nslip,dif,difid\n")
        for r in hist_rows:
            fh.write(",".join(r) + "\n")
    with open(os.path.join(args.report, "report.json"), "w") as fh:
        json.dump(report, fh, indent=1)
    print(f"done in {report['seconds']:.0f} s", flush=True)


if __name__ == "__main__":
    main()
