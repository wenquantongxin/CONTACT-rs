#!/usr/bin/env python3
"""Golden data for prescribing the normal force per contact patch on module-1 geometry (spec paper_case2_contact, item 2).

Module 1 prescribes either the wheelset position (N=0) or the vertical force of one wheel (N=1).
SIMPACK's Result Element 83, like the IAVSD 2011 paper, instead hands every contact patch to CONTACT's
module 3 with its normal force prescribed. CONTACT-rs combines the two: the module-1 geometry of each
patch at a given wheelset position (grid, h, creepages) is solved as a module-3 problem with N=1.

Reference: the library's module 3 (cntc_module3.run_isolated) on the library's own module-1 patch data.
For every patch of the N=0 runs written by gen_wr_solve_golden.py (directory n0/), the grid (ipotcn=3:
mx, my, xc1, yc1, dx, dy), h (ibase=9), the creepages, veloc, chi and dq are passed to module 3 with
N=1 and Fn = factor x (the patch's N=0 normal force), factor in {0.8, 1.25}; T=3, P=2, I=0, L=0, M=0,
G=0 with maxgs 999, maxin 100, maxnr 30, maxout 1, eps 1e-5; GG = 82000 and nu = 0.28 for both bodies,
fstat = fkin = 0.3 (the setup of src/test_mbench.f90). The data are in the library's output conventions
(left wheel mirrored back), exactly as the module-1 runs return them; module 1 places the spin centre at
the grid origin for D=2, which is module 3's default. Merged patches (IPLAN=4, h = 1e30 outside the
planform) are skipped: the module-3 library interface cannot set sub-patches (LEDGER L-037).

Output (--out-dir, one directory per state set):
  cases.csv   state, icp, factor, fn_target, ierror, pen, fn, fx, fy, mz, pmax, ptmax, carea, harea,
              sarea and the NormCG / SteadyGS counts of the log (flow 4): c0, e0, c, e, itcg, a0, s0, a, s,
              itgs;
  fields.csv  per element: pn, px, py, sx, sy, wx, wy, eldiv (x fastest; --contact-only keeps only the
              elements in contact);
  h.csv       the module-3 input h of every element of each patch (x fastest), copied from n0/fields.csv.

Usage (repository root):
  python3 -I -B tools/fortran_ref/gen_patch_force_golden.py --n0 DIR/n0 --out-dir DIR [--subset L01,R11]
          [--contact-only]
"""
from __future__ import annotations

import argparse
import csv
import datetime
import os
import sys

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)

from cntc_module3 import run_isolated  # noqa: E402
from gen_tang_golden import fmt, library_identity  # noqa: E402
from gen_wr_solve_golden import parse_history  # noqa: E402

FACTORS = (0.8, 1.25)


def rows(path: str) -> list:
    with open(path) as fh:
        return list(csv.DictReader(line for line in fh if not line.startswith("#")))


def main() -> None:
    ap = argparse.ArgumentParser()
    ap.add_argument("--n0", required=True, help="n0/ directory of gen_wr_solve_golden.py output (full fields)")
    ap.add_argument("--out-dir", required=True)
    ap.add_argument("--subset", default="")
    ap.add_argument("--contact-only", action="store_true")
    args = ap.parse_args()
    subset = {s.strip() for s in args.subset.split(",") if s.strip()}
    patches = rows(os.path.join(args.n0, "patches.csv"))
    fields: dict = {}
    for r in rows(os.path.join(args.n0, "fields.csv")):
        if subset and r["state"] not in subset:
            continue
        fields.setdefault((r["state"], r["icp"]), []).append(r)
    crow, frow, hrow = [], [], []
    for p in patches:
        key = (p["state"], p["icp"])
        if subset and p["state"] not in subset:
            continue
        f = sorted(fields[key], key=lambda r: (int(r["iy"]), int(r["ix"])))
        h = [float(r["h"]) for r in f]
        if any(v >= 1e29 for v in h):
            print(p["state"], "patch", p["icp"], "merged (IPLAN=4), skipped", flush=True)
            continue
        mx, my = int(p["mx"]), int(p["my"])
        hrow += [[p["state"], p["icp"], r["ix"], r["iy"], r["h"]] for r in f]
        for factor in FACTORS:
            target = factor * float(p["fn"])
            case = dict(mx=mx, my=my, xc1=float(p["xc1"]), yc1=float(p["yc1"]), dx=float(p["dx"]),
                        dy=float(p["dy"]), h=h, g=82000.0, nu=0.28, fstat=0.3, fkin=0.3, norm=1, fn=target,
                        tang=3, force=0, cksi=float(p["cksi"]), ceta=float(p["ceta"]), cphi=float(p["cphi"]),
                        veloc=float(p["veloc"]), chi=float(p["chi"]), dq=float(p["dq"]), maxgs=999, maxin=100,
                        maxnr=30, maxout=1, eps=1e-5, flow=4)
            r = run_isolated(case)
            hist = parse_history(r.get("log", ""))
            counts = hist[-1][4][0] if hist and hist[-1][4] else [""] * 10
            crow.append([p["state"], p["icp"], fmt(factor), fmt(target), str(r["ierror"]), fmt(r["pen"]),
                         fmt(r["fn"]), fmt(r["fx"]), fmt(r["fy"]), fmt(r["mz"]), fmt(r["pmax"]), fmt(r["ptmax"]),
                         fmt(r["carea"]), fmt(r["harea"]), fmt(r["sarea"])] + [str(v) for v in counts])
            for k in range(mx * my):
                if args.contact_only and r["eldiv"][k] == 0:
                    continue
                frow.append([p["state"], p["icp"], fmt(factor), str(k % mx), str(k // mx)]
                            + [fmt(r[c][k]) for c in ("pn", "px", "py", "sx", "sy", "wx", "wy")]
                            + [str(r["eldiv"][k])])
            print(p["state"], "patch", p["icp"], "factor", factor, "pen", r["pen"], "ierror", r["ierror"],
                  flush=True)
    os.makedirs(args.out_dir, exist_ok=True)
    stamp = (f"# generator: tools/fortran_ref/gen_patch_force_golden.py --n0 {args.n0}\n"
             f"# fortran: CONTACT {library_identity()}\n"
             "# module 3 (N=1, T=3, eps 1e-5) on the library's module-1 patch data at the N=0 state; Fn = factor x\n"
             "# the patch's N=0 normal force; library output conventions (left wheel mirrored back)\n"
             f"# date: {datetime.date.today().isoformat()}\n")
    heads = {
        "cases.csv": "# c0..itgs: NormCG / SteadyGS counts from the log (flow 4), as in gen_wr_solve_golden.py\n"
                     "state,icp,factor,fn_target,ierror,pen,fn,fx,fy,mz,pmax,ptmax,carea,harea,sarea,"
                     "c0,e0,c,e,itcg,a0,s0,a,s,itgs",
        "fields.csv": ("# elements in contact only (eldiv != 0); all others exterior with zero tractions\n"
                       if args.contact_only else "")
                      + "state,icp,factor,ix,iy,pn,px,py,sx,sy,wx,wy,eldiv",
    }
    heads["h.csv"] = "state,icp,ix,iy,h"
    for name, data in (("cases.csv", crow), ("fields.csv", frow), ("h.csv", hrow)):
        with open(os.path.join(args.out_dir, name), "w") as fh:
            fh.write(stamp + heads[name] + "\n")
            for r in data:
                fh.write(",".join(r) + "\n")
    print("written to", args.out_dir)


if __name__ == "__main__":
    main()
