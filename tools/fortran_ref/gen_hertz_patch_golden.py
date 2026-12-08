#!/usr/bin/env python3
"""Golden data for the Hertzian mode of module 3 (spec paper_case2_contact, item 1): cntc_setHertzContact with ipotcn
-1 (curvatures a1, b1), -2 (curvature a1 and ellipticity aa/bb) or -3 (semi-axes aa, bb, the mode used
by SIMPACK in the IAVSD 2011 paper), mx x my elements and the scale factor of the potential contact
area; normal force (N=1) or penetration (N=0) prescribed; steady rolling (T=3) with given creepages.

Cases: 42 derived from the Manchester A-2.2 patches (the creepages cksi, ceta, cphi and the velocity of
the 42 N=0 patches written by gen_wr_solve_golden.py, --set mbench) with the Hertz geometry, the normal
condition, the grid and the scale cycling through fixed tables; 6 hand-picked cases (large spin, full
slip, rolling direction chi = pi, small and elongated ellipses); and 2 upstream samples, the first case
of examples/fastsim.inp and RE 1 of the library test src/test_caddon.f90. Material as in
src/test_mbench.f90: GG = 82000, nu = 0.28 for both bodies, fstat = fkin = 0.3, P=2, I=0, L=0, M=0,
G=0, maxnr 30, maxout 1; maxgs 999, maxin 100, eps 1e-5 unless the case sets its own (columns maxgs,
maxin, eps). One process per case (cntc_module3).

Output (--out-dir):
  cases.csv   the inputs, ierror, the grid the library built (cntc_getPotContact), the Hertz values
              (cntc_getHertzContact: a1, b1, aa, bb, rho, cp, scale, bneg, bpos, aob), pen, fn, fx, fy,
              mz, pmax, ptmax, carea, harea, sarea and the NormCG / SteadyGS counts of the log (flow 4);
  fields.csv  per element: h, pn, px, py, sx, sy, wx, wy, eldiv (x fastest; --contact-only keeps the
              elements in contact and drops h).

Usage (repository root):
  python3 -I -B tools/fortran_ref/gen_hertz_patch_golden.py --mbench-n0 DIR/mbench/n0 --out-dir DIR
          [--cases 0,5,42] [--contact-only]
"""
from __future__ import annotations

import argparse
import csv
import datetime
import math
import os
import sys

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)

from cntc_module3 import run_isolated  # noqa: E402
from gen_tang_golden import fmt, library_identity  # noqa: E402
from gen_wr_solve_golden import parse_history  # noqa: E402

SEMI_AXES = [(6.0, 4.0), (4.0, 6.0), (8.0, 3.0), (3.0, 7.0), (5.0, 5.0), (2.5, 4.0), (7.0, 2.0)]
CURVATURES = [(0.0011, 0.0050), (0.0015, 0.0030), (0.0020, 0.0100), (0.0012, 0.0024)]
ELLIPTICITY = [(0.0012, 0.8), (0.0015, 1.5), (0.0020, 0.5)]
FORCES = [10000.0, 40000.0, 80000.0, 120000.0, 150000.0]
PENS = [0.03, 0.08, 0.12]
GRIDS = [(40, 30), (30, 40), (25, 25), (50, 30)]
SCALES = [1.2, 1.5, 2.0]
IPOTCN = [-3, -3, -1, -2]
NORMS = [1, 1, 0]


def rows(path: str) -> list:
    with open(path) as fh:
        return list(csv.DictReader(line for line in fh if not line.startswith("#")))


def cases(mbench_n0: str) -> list:
    out = []
    for k, p in enumerate(rows(os.path.join(mbench_n0, "patches.csv"))):
        ipotcn = IPOTCN[k % len(IPOTCN)]
        if ipotcn == -3:
            x, y = SEMI_AXES[k % len(SEMI_AXES)]
        elif ipotcn == -1:
            x, y = CURVATURES[k % len(CURVATURES)]
        else:
            x, y = ELLIPTICITY[k % len(ELLIPTICITY)]
        mx, my = GRIDS[k % len(GRIDS)]
        norm = NORMS[k % len(NORMS)]
        out.append(dict(tag=f"{p['state']}", ipotcn=ipotcn, hparams=[mx, my, x, y, SCALES[k % len(SCALES)]],
                        norm=norm, value=FORCES[k % len(FORCES)] if norm == 1 else PENS[k % len(PENS)],
                        cksi=float(p["cksi"]), ceta=float(p["ceta"]), cphi=float(p["cphi"]),
                        veloc=float(p["veloc"]), chi=0.0))
    extra = [
        # large spin (flange-like), full slip, backward rolling, small and elongated ellipses
        dict(tag="spin", ipotcn=-3, hparams=[40, 40, 3.0, 5.0, 1.5], norm=1, value=60000.0, cksi=-2e-3,
             ceta=4e-3, cphi=2e-3, veloc=2000.0, chi=0.0),
        dict(tag="fullslip", ipotcn=-3, hparams=[30, 30, 6.0, 4.0, 1.5], norm=1, value=80000.0, cksi=1e-2,
             ceta=-1e-2, cphi=0.0, veloc=2000.0, chi=0.0),
        dict(tag="backward", ipotcn=-3, hparams=[40, 30, 6.0, 4.0, 1.5], norm=1, value=80000.0, cksi=-5e-4,
             ceta=1e-3, cphi=2e-4, veloc=2000.0, chi=math.pi),
        dict(tag="small", ipotcn=-3, hparams=[20, 20, 1.0, 1.5, 1.5], norm=1, value=2000.0, cksi=1e-3,
             ceta=0.0, cphi=0.0, veloc=1000.0, chi=0.0),
        dict(tag="long", ipotcn=-3, hparams=[60, 15, 10.0, 1.5, 1.3], norm=0, value=0.05, cksi=-1e-3,
             ceta=2e-3, cphi=5e-4, veloc=3000.0, chi=0.0),
        dict(tag="wide", ipotcn=-1, hparams=[20, 50, 0.0050, 0.0008, 1.4], norm=1, value=50000.0, cksi=5e-4,
             ceta=-1e-3, cphi=-3e-4, veloc=2000.0, chi=0.0),
        # upstream samples: examples/fastsim.inp case 1 (closest to the paper's Hertzian mode) and the library
        # test src/test_caddon.f90 RE 1 (penetration prescribed; SIMPACK units converted to mm, rad/mm, mm/s,
        # its eps 0.0001 is a single-precision literal)
        dict(tag="fastsim1", ipotcn=-3, hparams=[44, 44, 8.0, 4.0, 1.1], norm=1, value=82000.0, cksi=0.0,
             ceta=-6.25e-4, cphi=6.25e-4, veloc=30000.0, chi=0.0, maxgs=80, maxin=200, eps=1e-6),
        dict(tag="caddon1", ipotcn=-3, hparams=[21, 33, 4.25, 7.0, 21.0 / 17.0], norm=0, value=0.05,
             cksi=0.001, ceta=0.0, cphi=4e-4, veloc=24000.0, chi=0.0, maxgs=999, maxin=30,
             eps=1.0000000474974513e-4),
    ]
    return out + extra


def main() -> None:
    ap = argparse.ArgumentParser()
    ap.add_argument("--mbench-n0", required=True)
    ap.add_argument("--out-dir", required=True)
    ap.add_argument("--cases", default="")
    ap.add_argument("--contact-only", action="store_true")
    args = ap.parse_args()
    keep = {int(c) for c in args.cases.split(",") if c.strip()}
    crow, frow = [], []
    for i, c in enumerate(cases(args.mbench_n0)):
        if keep and i not in keep:
            continue
        solver = dict(maxgs=c.get("maxgs", 999), maxin=c.get("maxin", 100), eps=c.get("eps", 1e-5))
        case = dict(hertz=(c["ipotcn"], c["hparams"]), g=82000.0, nu=0.28, fstat=0.3, fkin=0.3, norm=c["norm"],
                    tang=3, force=0, cksi=c["cksi"], ceta=c["ceta"], cphi=c["cphi"], veloc=c["veloc"],
                    chi=c["chi"], maxnr=30, maxout=1, flow=4, **solver)
        case["fn" if c["norm"] == 1 else "pen"] = c["value"]
        r = run_isolated(case)
        hist = parse_history(r.get("log", ""))
        counts = hist[-1][4][0] if hist and hist[-1][4] else [""] * 10
        mx, my = r["grid"][0], r["grid"][1]
        crow.append([str(i), c["tag"], str(c["ipotcn"])] + [fmt(v) for v in c["hparams"]]
                    + [str(c["norm"]), fmt(c["value"]), fmt(c["cksi"]), fmt(c["ceta"]), fmt(c["cphi"]),
                       fmt(c["veloc"]), fmt(c["chi"]), str(solver["maxgs"]), str(solver["maxin"]),
                       fmt(solver["eps"]), str(r["ierror"])]
                    + [str(mx), str(my)] + [fmt(v) for v in r["grid"][2:]] + [fmt(v) for v in r["hertz_out"]]
                    + [fmt(r[k]) for k in ("pen", "fn", "fx", "fy", "mz", "pmax", "ptmax", "carea", "harea", "sarea")]
                    + [str(v) for v in counts])
        for k in range(mx * my):
            if args.contact_only and r["eldiv"][k] == 0:
                continue
            vals = ([] if args.contact_only else [fmt(r["h"][k])]) \
                + [fmt(r[f][k]) for f in ("pn", "px", "py", "sx", "sy", "wx", "wy")]
            frow.append([str(i), str(k % mx), str(k // mx)] + vals + [str(r["eldiv"][k])])
        print(i, c["tag"], "ipotcn", c["ipotcn"], "N", c["norm"], "ierror", r["ierror"], "pen", r["pen"], "fn", r["fn"],
              flush=True)
    os.makedirs(args.out_dir, exist_ok=True)
    stamp = ("# generator: tools/fortran_ref/gen_hertz_patch_golden.py\n"
             f"# fortran: CONTACT {library_identity()}\n"
             "# module 3, Hertzian geometry (cntc_setHertzContact), T=3, eps 1e-5; one process per case\n"
             f"# date: {datetime.date.today().isoformat()}\n")
    heads = {
        "cases.csv": "# p1..p5: cntc_setHertzContact params [mx, my, x, y, scale] with (x, y) = (a1, b1) for ipotcn -1,\n"
                     "# (a1, aa/bb) for -2, (aa, bb) for -3; value: fn (norm 1) or pen (norm 0); grid: cntc_getPotContact;\n"
                     "# hz_*: cntc_getHertzContact; c0..itgs: NormCG / SteadyGS counts (flow 4)\n"
                     "case,tag,ipotcn,p1,p2,p3,p4,p5,norm,value,cksi,ceta,cphi,veloc,chi,maxgs,maxin,eps,ierror,"
                     "mx,my,xc1,yc1,dx,dy,"
                     "hz_a1,hz_b1,hz_aa,hz_bb,hz_rho,hz_cp,hz_scale,hz_bneg,hz_bpos,hz_aob,"
                     "pen,fn,fx,fy,mz,pmax,ptmax,carea,harea,sarea,c0,e0,c,e,itcg,a0,s0,a,s,itgs",
        "fields.csv": ("# elements in contact only (eldiv != 0)\ncase,ix,iy,pn,px,py,sx,sy,wx,wy,eldiv"
                       if args.contact_only else "case,ix,iy,h,pn,px,py,sx,sy,wx,wy,eldiv"),
    }
    for name, data in (("cases.csv", crow), ("fields.csv", frow)):
        with open(os.path.join(args.out_dir, name), "w") as fh:
            fh.write(stamp + heads[name] + "\n")
            for r in data:
                fh.write(",".join(r) + "\n")
    print("written to", args.out_dir)


if __name__ == "__main__":
    main()
