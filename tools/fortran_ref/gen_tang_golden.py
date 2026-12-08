#!/usr/bin/env python3
"""Golden data for the tangential shift problem, T=1 (tests/data/tangential/).

Every case runs through CONTACT's library API (python_intfc, read-only) with I=0, P=2 (virgin
contact), N=1 (normal force prescribed), T=1, F=0 (shift prescribed), L=0 (Coulomb, fstat = fkin),
M=0, G=0 (default solvers: NormCG, then TangCG inside the TANG loop), maxout=1. Each case is solved
twice: r1 with eps = 1e-8 and r2 with eps = 1e-12 (eps is shared by NormCG and TangCG). The runs use
flow=6 so that the log holds the per-iteration history; the generator checks that this does not
change the result.

Several shift cases share one normal problem. The normal solution does not depend on the shift
(K = 0, or K != 0 with maxout = 1 and zero initial tangential tractions), so its pressures are stored
once per problem and run (normal_fields.csv); the generator checks that they are bitwise identical
across the cases of a problem.

Fortran's own sensitivity is measured by repeating each run with 1-ulp perturbations: of h (random
signs, two seeds) and of the shift parameters. The maxima go to the report, together with the
Coulomb conditions on the Fortran fields and the Mindlin comparison (tools/oracle/tang_oracle.py).

Usage (repository root):
  python3 -I -B tools/fortran_ref/gen_tang_golden.py [--out-dir DIR] [--report DIR]
"""
from __future__ import annotations

import argparse
import datetime
import json
import math
import os
import random
import re
import sys
import time

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.dirname(os.path.dirname(HERE))
sys.path.insert(0, HERE)
sys.path.insert(0, os.path.join(ROOT, "tools", "oracle"))

from cntc_module3 import parse_log, run_isolated  # noqa: E402
import tang_oracle as orc  # noqa: E402

LIB = os.path.join(os.environ.get("CONTACT_DIR", "."), "bin", "contact_addon_linux64.so")
RUNS = (("r1", 1e-8), ("r2", 1e-12))
ULP = 2.0 ** -52
MAXGS, MAXIN = 999, 100


def library_identity() -> str:
    blob = open(LIB, "rb").read()
    m = re.search(rb"Version: [^\x00$]*\$Revision: \d+ \$, \$Date:: [0-9-]+", blob)
    return f"{os.path.basename(LIB)}: " + (m.group().decode() if m else "version banner not found")


def circle_problem(name, n, fn, g1, nu1, g2, nu2, a1, margin, note):
    a = orc.hertz_radius(a1, fn, g1, nu1, g2, nu2)
    half = margin * a
    dx = 2.0 * half / n
    return dict(name=name, a1=a1, b1=a1, mx=n, my=n, dx=dx, dy=dx, x0=-half + dx / 2, y0=-half + dx / 2,
                g1=g1, nu1=nu1, g2=g2, nu2=nu2, fn=fn, note=note)


def make_problems():
    st = (82000.0, 0.28)
    p = [
        circle_problem("P1_circle", 24, 1e4, *st, *st, 1.0 / 920.0, 1.1, "circle; identical steel bodies"),
        circle_problem("P2_circle_nu0", 24, 1e4, 82000.0, 0.0, 82000.0, 0.0, 1.0 / 920.0, 1.1,
                       "circle; nu = 0, Mindlin exact up to discretisation"),
        circle_problem("P5_dissimilar", 24, 1e4, 82000.0, 0.28, 50000.0, 0.35, 1.0 / 920.0, 1.1,
                       "circle; dissimilar bodies, K != 0"),
        circle_problem("P6_circle_n48", 48, 1e4, *st, *st, 1.0 / 920.0, 1.1, "circle on a 48 x 48 grid"),
    ]
    # ellipse: weaker curvature in x, rectangular elements, grid not centred on the contact
    a1, b1, mx, my = 1.0 / 920.0, 1.0 / 300.0, 30, 20
    dx, dy = 0.26, 0.21
    p.append(dict(name="P3_ellipse", a1=a1, b1=b1, mx=mx, my=my, dx=dx, dy=dy, x0=-(mx / 2 - 0.5) * dx + 0.05,
                  y0=-(my / 2 - 0.5) * dy - 0.03, g1=82000.0, nu1=0.28, g2=82000.0, nu2=0.28, fn=1e4,
                  note="ellipse; dx != dy; grid offset from the contact centre"))
    # strip: one row of elements (my = 1), h depends on x only
    mx, dx = 40, 0.2
    p.append(dict(name="P4_strip", a1=1.0 / 920.0, b1=0.0, mx=mx, my=1, dx=dx, dy=2.0, x0=-(mx / 2 - 0.5) * dx,
                  y0=0.0, g1=82000.0, nu1=0.28, g2=82000.0, nu2=0.28, fn=2e3,
                  note="single row of elements, my = 1"))
    return {q["name"]: q for q in p}


# name, problem, mu, cksi [mm], ceta [mm], cphi [rad], store fields for (runs), note[, maxgs]
CASES = [
    ("S1_cat14", "P1_circle", 0.3, 0.0014, 0.0, 0.0, (), "Cattaneo, light; results only"),
    ("S2_cat28", "P1_circle", 0.3, 0.0028, 0.0, 0.0, ("r1", "r2"), "Cattaneo"),
    ("S3_cat42", "P1_circle", 0.3, 0.0042, 0.0, 0.0, (), "Cattaneo; results only"),
    ("S4_cat60", "P1_circle", 0.3, 0.0060, 0.0, 0.0, ("r1",), "Cattaneo, large slip area"),
    ("S5_full", "P1_circle", 0.3, 0.0090, 0.0, 0.0, ("r1", "r2"), "beyond delta*: full sliding"),
    ("S6_mixed", "P1_circle", 0.3, 0.0028, 0.0005, 0.0002, ("r1", "r2"), "x, y shift and rotation"),
    ("S7_spin", "P1_circle", 0.3, 0.0, 0.0, 0.0004, ("r1",), "rotation only (torsion)"),
    ("S8_zero", "P1_circle", 0.3, 0.0, 0.0, 0.0, ("r1",), "no shift: zero tractions"),
    ("S9_nu0", "P2_circle_nu0", 0.3, 0.0028, 0.0, 0.0, ("r1",), "Cattaneo with nu = 0"),
    ("S10_ellipse", "P3_ellipse", 0.25, 0.0020, 0.0010, 0.0, ("r1", "r2"), "ellipse, oblique shift"),
    ("S11_strip", "P4_strip", 0.3, 0.0020, 0.0, 0.0, ("r1",), "my = 1"),
    ("S12_dissimilar", "P5_dissimilar", 0.3, 0.0020, 0.0005, 0.0, ("r1", "r2"),
     "K != 0: shift from normal pressure enters the right-hand side"),
    ("S13_n48", "P6_circle_n48", 0.3, 0.0028, 0.0, 0.0, (), "grid refinement; results only"),
    ("S14_maxgs4", "P1_circle", 0.3, 0.0042, 0.0, 0.0, ("r1",),
     "maxgs = 4: NormCG and TangCG stop unconverged; preconditioner off from itcg = maxgs/2", 4),
]
MINDLIN = {"S1_cat14", "S2_cat28", "S3_cat42", "S4_cat60", "S5_full", "S9_nu0", "S13_n48"}


def coords(p):
    xs = [p["x0"] + ix * p["dx"] for ix in range(p["mx"])]
    ys = [p["y0"] + iy * p["dy"] for iy in range(p["my"])]
    return xs, ys


def build_h(p):
    """h = (a1*x)*x + (b1*y)*y, x fastest; the Rust test repeats these IEEE operations."""
    xs, ys = coords(p)
    return [p["a1"] * x * x + p["b1"] * y * y for y in ys for x in xs]


def case_maxgs(c):
    return c[8] if len(c) > 8 else MAXGS


def normal_key(c):
    """Key of the normal solution a case uses: the problem, qualified when maxgs is overridden."""
    return c[1] if case_maxgs(c) == MAXGS else f"{c[1]}_maxgs{case_maxgs(c)}"


def library_case(p, c, eps, h, shift=None, flow=6):
    name, _, mu, cksi, ceta, cphi = c[:6]
    if shift is not None:
        cksi, ceta, cphi = shift
    return dict(mx=p["mx"], my=p["my"], xc1=p["x0"], yc1=p["y0"], dx=p["dx"], dy=p["dy"], h=h,
                g1=p["g1"], g2=p["g2"], nu1=p["nu1"], nu2=p["nu2"], fstat=mu, fkin=mu, norm=1, fn=p["fn"],
                tang=1, force=0, cksi=cksi, ceta=ceta, cphi=cphi, g_digit=0, maxgs=case_maxgs(c), maxin=MAXIN,
                maxnr=30, maxout=1, eps=eps, flow=flow)


def fmt(v: float) -> str:
    return repr(float(v))


def diff_stats(base, other):
    qmax = max(math.hypot(x, y) for x, y in zip(base["px"], base["py"])) or 1.0
    dq = max((max(abs(a - b), abs(c - d)) for a, b, c, d in zip(base["px"], other["px"], base["py"], other["py"])),
             default=0.0)
    smax = max(math.hypot(x, y) for x, y in zip(base["sx"], base["sy"])) or 1.0
    ds = max((max(abs(a - b), abs(c - d)) for a, b, c, d in zip(base["sx"], other["sx"], base["sy"], other["sy"])),
             default=0.0)
    return {"dq_rel_qmax": dq / qmax, "ds_rel_smax": ds / smax, "same_states": base["eldiv"] == other["eldiv"],
            "nstate_diff": sum(a != b for a, b in zip(base["eldiv"], other["eldiv"]))}


def main() -> None:
    ap = argparse.ArgumentParser()
    ap.add_argument("--out-dir", default=os.path.join(ROOT, "tests", "data", "tangential"))
    ap.add_argument("--report", default=os.path.join(os.environ.get("CONTACT_WORK", "."), "runs", "tang_golden"))
    args = ap.parse_args()
    os.makedirs(args.out_dir, exist_ok=True)
    os.makedirs(args.report, exist_ok=True)
    problems = make_problems()
    head = [
        "# generator: tools/fortran_ref/gen_tang_golden.py",
        f"# fortran: CONTACT {library_identity()}; library API via python_intfc "
        "(tools/fortran_ref/cntc_module3.py), one process per run",
        "# flags: I=0 P=2 N=1 T=1 F=0 L=0 (fstat=fkin) M=0 G=0 maxout=1; "
        f"maxgs={MAXGS} maxin={MAXIN}; r1: eps=1e-8, r2: eps=1e-12",
        f"# date: {datetime.date.today().isoformat()}",
    ]
    report = {"cases": {}, "problems": {}}
    results_rows, field_rows, normal_rows, hist_rows = [], [], [], []
    normal_ref = {}
    t0 = time.time()
    need_normal = {(normal_key(c), run) for c in CASES for run in c[6]}
    for c in CASES:
        name, pname, mu, cksi, ceta, cphi, store, note = c[:8]
        nkey = normal_key(c)
        p = problems[pname]
        h = build_h(p)
        xs, ys = coords(p)
        for run, eps in RUNS:
            res = run_isolated(library_case(p, c, eps, h))
            quiet = run_isolated(library_case(p, c, eps, h, flow=0))
            keys = ("fx", "fy", "mz", "fn", "pen", "pn", "px", "py", "sx", "sy", "wx", "wy", "eldiv", "ga", "nu", "ak")
            flow_ok = all(res[k] == quiet[k] for k in keys)
            log = parse_log(res["log"])
            mx, my = p["mx"], p["my"]
            # library's rigid shift equals the formula on x = x0 + ix*dx, y = y0 + iy*dy, bitwise
            w_bad = 0
            for iy in range(my):
                for ix in range(mx):
                    ii = ix + mx * iy
                    wx = (-ys[iy]) * cphi + cksi
                    wy = xs[ix] * cphi + ceta
                    w_bad += (-res["wx"][ii] != wx) + (-res["wy"][ii] != wy)
            mu_ok = all(m == mu for m in res["mu"])
            # normal solution identical across the cases of one problem
            key = (nkey, run)
            if key not in normal_ref:
                normal_ref[key] = (res["pn"], [e >= 1 for e in res["eldiv"]], res["pen"], log["normcg"])
                if key in need_normal:
                    for iy in range(my):
                        for ix in range(mx):
                            ii = ix + mx * iy
                            if res["eldiv"][ii] >= 1:
                                normal_rows.append([nkey, run, str(ix), str(iy), fmt(res["pn"][ii])])
            npn, ncon, npen, nit = normal_ref[key]
            normal_same = (res["pn"] == npn and [e >= 1 for e in res["eldiv"]] == ncon and res["pen"] == npen)
            pn_contact_min = min(v for v, e in zip(res["pn"], res["eldiv"]) if e >= 1)
            # boundary ring of the grid must stay out of contact
            ring = [ix + mx * iy for iy in range(my) for ix in range(mx)
                    if ix in (0, mx - 1) or (my > 1 and iy in (0, my - 1))]
            boundary_contact = sum(res["eldiv"][ii] >= 1 for ii in ring)
            # 1-ulp perturbations: h (two seeds) and the shift
            pert = {}
            for seed in (1, 2):
                rng = random.Random(seed)
                hp = [v * (1.0 + ULP * rng.choice((-1.0, 1.0))) for v in h]
                rp = run_isolated(library_case(p, c, eps, hp, flow=0))
                pert[f"h_seed{seed}"] = diff_stats(res, rp)
            if (cksi, ceta, cphi) != (0.0, 0.0, 0.0):
                sh = (cksi * (1 + ULP), ceta * (1 - ULP), cphi * (1 + ULP))
                rp = run_isolated(library_case(p, c, eps, h, shift=sh, flow=0))
                pert["shift"] = diff_stats(res, rp)
            nadh = sum(e == 1 for e in res["eldiv"])
            nslip = sum(e == 2 for e in res["eldiv"])
            coul = orc.coulomb_slip_report(res["pn"], res["px"], res["py"], res["sx"], res["sy"], res["eldiv"], mu)
            mind = ""
            minfo = None
            if name in MINDLIN:
                a = orc.hertz_radius(p["a1"], p["fn"], p["g1"], p["nu1"], p["g2"], p["nu2"])
                ds = orc.mindlin_delta_star(mu, p["fn"], a, p["g1"], p["nu1"], p["g2"], p["nu2"])
                mr = orc.mindlin_force_ratio(cksi, ds)
                mind = fmt(mr)
                fr = -res["fx"] / (mu * res["fn"])
                minfo = {"a": a, "delta_star": ds, "mindlin": mr, "fortran": fr, "rel_dev": (fr - mr) / mr if mr else fr}
            itcg = sum(log["tangcg"])
            results_rows.append([name, run, fmt(eps), fmt(res["fn"]), fmt(res["fx"]), fmt(res["fy"]), fmt(res["mz"]),
                                 fmt(res["pen"]), str(sum(log["normcg"])), str(itcg), str(len(log["tang_outer"])),
                                 str(len(log["tangcg"])), str(nadh), str(nslip), str(int(log["fft_prec"])), mind,
                                 str(int(run in store))])
            if run in store:
                for iy in range(my):
                    for ix in range(mx):
                        ii = ix + mx * iy
                        if res["eldiv"][ii] >= 1:
                            field_rows.append([name, run, str(ix), str(iy), str(res["eldiv"][ii]), fmt(res["px"][ii]),
                                               fmt(res["py"][ii]), fmt(res["sx"][ii]), fmt(res["sy"][ii])])
            k = 0
            for call_no, cnt in enumerate(log["tangcg"], start=1):
                for rec in log["tang_history"][k:k + cnt]:
                    hist_rows.append([name, run, str(call_no), str(rec[0]), str(rec[1]), str(rec[2]),
                                      repr(rec[3]), repr(rec[4])])
                k += cnt
            report["cases"][f"{name}/{run}"] = {
                "flow_independent": flow_ok, "rigid_shift_mismatches": w_bad, "mu_field_ok": mu_ok,
                "normal_same_as_first_case": normal_same, "boundary_contact": boundary_contact,
                "ierror": res["ierror"], "fft_prec": log["fft_prec"], "normcg": log["normcg"],
                "tangcg": log["tangcg"], "tang_outer": log["tang_outer"], "nadh": nadh, "nslip": nslip,
                "history_rows": len(log["tang_history"]), "ga_nu_ak": [res["ga"], res["nu"], res["ak"]],
                "pn_contact_min": pn_contact_min, "normal_key": nkey,
                "forces": [res["fn"], res["fx"], res["fy"], res["mz"]], "coulomb": coul, "mindlin": minfo,
                "perturbation": pert,
            }
            print(name, run, {"it": log["tangcg"], "A/S": (nadh, nslip), "flow_ok": flow_ok, "w_bad": w_bad,
                              "norm_same": normal_same, "ring": boundary_contact,
                              "pert_dq": max(v["dq_rel_qmax"] for v in pert.values()),
                              "pert_states": all(v["same_states"] for v in pert.values()),
                              "mindlin": None if minfo is None else round(minfo["rel_dev"], 6)}, flush=True)
            report["problems"][pname] = {**{k: v for k, v in p.items()}, "ga": res["ga"], "nu": res["nu"], "ak": res["ak"]}
    report["seconds"] = time.time() - t0

    with open(os.path.join(args.out_dir, "problems.csv"), "w") as fh:
        fh.write("# normal problems: h = (a1*x)*x + (b1*y)*y on x = x0 + ix*dx, y = y0 + iy*dy (x fastest);\n"
                 "# ga, nu, ak are the combined constants as the library computed them\n" + "\n".join(head) + "\n")
        fh.write("problem,a1,b1,mx,my,dx,dy,x0,y0,g1,nu1,g2,nu2,ga,nu,ak,fn,note\n")
        for pname, p in problems.items():
            q = report["problems"][pname]
            fh.write(",".join([pname, fmt(p["a1"]), fmt(p["b1"]), str(p["mx"]), str(p["my"]), fmt(p["dx"]),
                               fmt(p["dy"]), fmt(p["x0"]), fmt(p["y0"]), fmt(p["g1"]), fmt(p["nu1"]), fmt(p["g2"]),
                               fmt(p["nu2"]), fmt(q["ga"]), fmt(q["nu"]), fmt(q["ak"]), fmt(p["fn"]),
                               p["note"].replace(",", ";")]) + "\n")
    with open(os.path.join(args.out_dir, "cases.csv"), "w") as fh:
        fh.write("# shift cases (T=1); cksi, ceta in mm, cphi in rad; rotation about the origin x = y = 0\n"
                 + "\n".join(head) + "\n")
        fh.write("# normal: key of the normal solution in normal_fields.csv (the problem, or the problem solved with\n"
                 "# the case's maxgs when that differs from the default)\n")
        fh.write("case,problem,normal,mu,cksi,ceta,cphi,maxgs,maxin,note\n")
        for c in CASES:
            name, pname, mu, cksi, ceta, cphi, store, note = c[:8]
            fh.write(",".join([name, pname, normal_key(c), fmt(mu), fmt(cksi), fmt(ceta), fmt(cphi),
                               str(case_maxgs(c)), str(MAXIN), note.replace(",", ";")]) + "\n")
    with open(os.path.join(args.out_dir, "results.csv"), "w") as fh:
        fh.write("# per case and run: library forces, iteration counts parsed from the flow=6 log\n"
                 "# itnorm: NormCG iterations; itcg: TangCG iterations summed over the TANG loop; ittang: TANG\n"
                 "# iterations; ncalls: TangCG calls; fft_prec: TangCG reported the FFT-based preconditioner;\n"
                 "# mindlin: Cattaneo-Mindlin |Fx|/(mu Fn) (tools/oracle/tang_oracle.py), empty if not applicable;\n"
                 "# fields: 1 if fields.csv holds this run\n" + "\n".join(head) + "\n")
        fh.write("case,run,eps,fn,fx,fy,mz,pen,itnorm,itcg,ittang,ncalls,nadh,nslip,fft_prec,mindlin,fields\n")
        for r in results_rows:
            fh.write(",".join(r) + "\n")
    with open(os.path.join(args.out_dir, "normal_fields.csv"), "w") as fh:
        fh.write("# library normal pressure for the elements in contact (all others are exterior, pn = 0);\n"
                 "# stored for the (normal, run) pairs whose tangential fields are stored\n"
                 + "\n".join(head) + "\n")
        fh.write("problem,run,ix,iy,pn\n")
        for r in normal_rows:
            fh.write(",".join(r) + "\n")
    with open(os.path.join(args.out_dir, "fields.csv"), "w") as fh:
        fh.write("# library tangential solution for the elements in contact; el: 1 adhesion, 2 slip;\n"
                 "# sx, sy: slip (shift) in mm, zero outside the slip area as in the library output\n"
                 + "\n".join(head) + "\n")
        fh.write("case,run,ix,iy,el,px,py,sx,sy\n")
        for r in field_rows:
            fh.write(",".join(r) + "\n")
    with open(os.path.join(args.out_dir, "history.csv"), "w") as fh:
        fh.write("# TangCG per-iteration log (flow=6): element counts after the iteration and |dPt(k)|, Eps|Pt|\n"
                 "# printed with 3 significant digits (g11.3)\n" + "\n".join(head) + "\n")
        fh.write("case,run,call,itcg,nadh,nslip,dif,difid\n")
        for r in hist_rows:
            fh.write(",".join(r) + "\n")
    with open(os.path.join(args.report, "report.json"), "w") as fh:
        json.dump(report, fh, indent=1)
    print(f"done in {report['seconds']:.0f} s", flush=True)


if __name__ == "__main__":
    main()
