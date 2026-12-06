#!/usr/bin/env python3
"""Golden data for the library's initial contact estimate eldiv0 (tests/data/eldiv0/).

With I=0 the library calls eldiv0 (m_sdis.f90:818-1007) before NormCG: it estimates the true
penetration (bisection on a Hertz-like force estimate in 3D, a fitted formula for my = 1) and takes
the elements with h - min(h) < facpen * pentru as the starting contact set. The library does not
expose that set, but the flow >= 4 log prints its size before NormCG starts. This generator runs
the normal problem alone (T = 0) for every normal problem of tests/data/tangential and
tests/data/rolling, plus two penetration-controlled cases (N = 0), and records the initial contact
count, the NormCG iteration count and the resulting load, at eps = 1e-8 (r1) and 1e-12 (r2).
The undeformed distance is passed element-wise (ibase = 9), so the 2D formula uses rm = 1.

Usage (repository root):
  python3 -I -B tools/fortran_ref/gen_eldiv0_golden.py [--out-dir DIR]
"""
from __future__ import annotations

import argparse
import csv
import datetime
import os
import sys

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.dirname(os.path.dirname(HERE))
sys.path.insert(0, HERE)
sys.path.insert(0, os.path.join(ROOT, "tools", "oracle"))

from cntc_module3 import parse_log, run_isolated  # noqa: E402
from gen_tang_golden import fmt, library_identity  # noqa: E402

RUNS = (("r1", 1e-8), ("r2", 1e-12))


def read_problems(path):
    with open(path) as fh:
        rows = [r for r in csv.reader(l for l in fh if not l.startswith("#"))]
    head, body = rows[0], rows[1:]
    return [dict(zip(head, r)) for r in body]


def build_h(p):
    mx, my = int(p["mx"]), int(p["my"])
    a1, b1, x0, y0, dx, dy = (float(p[k]) for k in ("a1", "b1", "x0", "y0", "dx", "dy"))
    xs = [x0 + ix * dx for ix in range(mx)]
    ys = [y0 + iy * dy for iy in range(my)]
    return [a1 * x * x + b1 * y * y for y in ys for x in xs]


def library_case(p, h, eps, norm, load):
    mx, my = int(p["mx"]), int(p["my"])
    case = dict(mx=mx, my=my, xc1=float(p["x0"]), yc1=float(p["y0"]), dx=float(p["dx"]), dy=float(p["dy"]), h=h,
                fstat=0.3, fkin=0.3, norm=norm, tang=0, force=0, g_digit=0, maxgs=999, maxin=100, maxnr=30,
                maxout=1, eps=eps, flow=6)
    if "g1" in p:
        case.update(g1=float(p["g1"]), g2=float(p["g2"]), nu1=float(p["nu1"]), nu2=float(p["nu2"]))
    else:
        case.update(g=float(p["ga"]), nu=float(p["nu"]))
    if norm == 1:
        case["fn"] = load
    else:
        case["pen"] = load
    return case


def main() -> None:
    ap = argparse.ArgumentParser()
    ap.add_argument("--out-dir", default=os.path.join(ROOT, "tests", "data", "eldiv0"))
    args = ap.parse_args()
    os.makedirs(args.out_dir, exist_ok=True)
    jobs = []
    for source in ("tangential", "rolling"):
        for p in read_problems(os.path.join(ROOT, "tests", "data", source, "problems.csv")):
            jobs.append((source, p, 1, float(p["fn"]), "force"))
    # penetration control (N = 0): the circle of the shift data and the Carter strip, pen from their r2 runs
    extra = {("tangential", "P1_circle"): 0.0211, ("rolling", "Q1_strip_dx04"): 0.0035}
    for source in ("tangential", "rolling"):
        for p in read_problems(os.path.join(ROOT, "tests", "data", source, "problems.csv")):
            if (source, p["problem"]) in extra:
                jobs.append((source, p, 0, extra[(source, p["problem"])], "penetration"))
    rows = []
    for source, p, norm, load, kind in jobs:
        h = build_h(p)
        for run, eps in RUNS:
            res = run_isolated(library_case(p, h, eps, norm, load))
            log = parse_log(res["log"])
            ncon, next_ = log["norm_initial"]
            rows.append([source, p["problem"], str(norm), fmt(load), run, fmt(eps), str(ncon), str(next_),
                         str(sum(log["normcg"])), str(sum(e >= 1 for e in res["eldiv"])), fmt(res["fn"]),
                         fmt(res["pen"]), str(res["ierror"])])
            print(source, p["problem"], kind, run, "initial", ncon, "itnorm", log["normcg"], flush=True)
    with open(os.path.join(args.out_dir, "initial.csv"), "w") as fh:
        fh.write("# library initial contact set (eldiv0, I=0) before NormCG: counts from the flow=6 log;\n"
                 "# h element-wise (ibase = 9, so rm = 1 in the 2D formula); problems from tests/data/<source>;\n"
                 "# norm: 1 force (load = Fn), 0 penetration (load = pen); itnorm: NormCG iterations; ncon_final,\n"
                 "# fn, pen: the converged normal solution\n"
                 f"# generator: tools/fortran_ref/gen_eldiv0_golden.py\n# fortran: CONTACT {library_identity()}\n"
                 f"# date: {datetime.date.today().isoformat()}\n")
        fh.write("source,problem,norm,load,run,eps,ncon_initial,nexter_initial,itnorm,ncon_final,fn,pen,ierror\n")
        for r in rows:
            fh.write(",".join(r) + "\n")


if __name__ == "__main__":
    main()
