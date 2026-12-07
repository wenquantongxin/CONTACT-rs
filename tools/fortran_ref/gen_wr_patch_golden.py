#!/usr/bin/env python3
"""Golden data for replaying module-1 (wheel-rail) contact patches through the module-3 solvers.

Module 1 of the Fortran library solves the Manchester benchmark A-2.2 (upstream library test
CONTACT/src/test_mbench.f90, user guide section 5.7) for 21 wheelset states on the left and the
right wheel. For planar contact (D=2) every patch is then an ordinary module-3 problem: the
undeformed distance h on the patch grid, the approach pen (module 1 iterates the wheelset height for
the vertical force, so the patch itself is penetration-controlled), the creepages at the contact
reference point (m_wr_rigslip.f90:41-45, ic_use_creep_cref for D <= 2) with the spin centre at that
point (m_wr_solvecp.f90:610-611), steady rolling T=3 with dq = dqrel*dx.

For every patch this generator records the extracted inputs and module 1's solution, and replays the
patch through the library's module 3 (cntc_module3.run_isolated: I=0, so NormCG starts from eldiv0).
The spin centre is absorbed by shifting the grid origin (x0 = xc1 - xcp_pot, y0 = yc1 - ycp_pot);
the influence coefficients do not depend on the origin.

Runs: r1 with the benchmark's eps = 1e-5, r2 with eps = 1e-12 (module 1 and module 3 alike).

Output (CSV, comment header with provenance):
  patches.csv     one row per (side, step, run, patch): state, inputs and scalar results of both solves
  h.csv           h for all elements of each patch (x fastest)
  m1_fields.csv   module-1 solution on the elements in contact: el, pn, px, py
  m3_fields.csv   module-3 replay, same layout
With --subset KEYS only the listed patches (side_step, e.g. L11,R14) are written.

Usage (repository root):
  python3 -I -B tools/fortran_ref/gen_wr_patch_golden.py --out-dir DIR [--subset L11,R14]
"""
from __future__ import annotations

import argparse
import datetime
import os
import sys

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)

from cntc_module1 import CONTACT_DIR, run_isolated as run_module1  # noqa: E402
from cntc_module3 import parse_log, run_isolated as run_module3  # noqa: E402
from gen_tang_golden import fmt, library_identity  # noqa: E402

# test_mbench.f90:210-223
Y_WS = [0.5 * i for i in range(21)]
ROLL_WS = [0.00000000, -0.00002304, -0.00005049, -0.00008103, -0.00011280, -0.00014570, -0.00018030,
           -0.00021680, -0.00025570, -0.00029770, -0.00035540, -0.00047770, -0.00062720, -0.00437600,
           -0.00639300, -0.00764200, -0.00860600, -0.00940800, -0.01010113, -0.01071386, -0.01126431]
VPITCH = [-4.34811810, -4.34741340, -4.34657520, -4.34624400, -4.34591970, -4.34556270, -4.34515030,
          -4.34466880, -4.34409300, -4.34337150, -4.33536370, -4.33188640, -4.32937180, -4.27488340,
          -4.26356290, -4.25757470, -4.25348570, -4.25032450, -4.24775610, -4.24556650, -4.24363750]
RUNS = (("r1", 1e-5), ("r2", 1e-12))
SIDES = (("L", 0), ("R", 1))
PROFILES = dict(rail=os.path.join(CONTACT_DIR, "examples", "MBench_UIC60_v3.prr"),
                wheel=os.path.join(CONTACT_DIR, "examples", "MBench_S1002_v3.prw"))
MU = 0.3


def replay_case(p: dict, eps: float) -> dict:
    return dict(mx=p["mx"], my=p["my"], xc1=p["xc1"] - p["xcp_pot"], yc1=p["yc1"] - p["ycp_pot"], dx=p["dx"],
                dy=p["dy"], h=p["h"], g=p["ga"], nu=p["nu"], fstat=MU, fkin=MU, norm=0, pen=p["pen"], tang=3,
                force=0, cksi=p["cksi"], ceta=p["ceta"], cphi=p["cphi"], veloc=p["veloc"], chi=p["chi"],
                dq=p["dq"], g_digit=0, maxgs=999, maxin=100, maxnr=30, maxout=1, eps=eps, flow=6)


def contact_rows(key: str, run: str, mx: int, res: dict) -> list[list[str]]:
    rows = []
    for k, el in enumerate(res["eldiv"]):
        if el >= 1:
            rows.append([key, run, str(k % mx), str(k // mx), str(el), fmt(res["pn"][k]), fmt(res["px"][k]),
                         fmt(res["py"][k])])
    return rows


def main() -> None:
    ap = argparse.ArgumentParser()
    ap.add_argument("--out-dir", required=True)
    ap.add_argument("--subset", default="")
    args = ap.parse_args()
    subset = {s.strip() for s in args.subset.split(",") if s.strip()}
    os.makedirs(args.out_dir, exist_ok=True)
    prow, hrow, m1row, m3row = [], [], [], []
    for sname, side in SIDES:
        for istep in range(21):
            key = f"{sname}{istep + 1:02d}"
            if subset and key not in subset:
                continue
            state = dict(side=side, y_ws=Y_WS[istep], roll_ws=ROLL_WS[istep], yaw_ws=0.0024 * Y_WS[istep],
                         vpitch=VPITCH[istep], **PROFILES)
            for run, eps in RUNS:
                m1 = run_module1(dict(state, eps=eps))
                for p in m1["patches"]:
                    pkey = f"{key}_p{p['icp']}"
                    m3 = run_module3(replay_case(p, eps))
                    log = parse_log(m3.get("log", ""))
                    ncon1 = sum(e >= 1 for e in p["eldiv"])
                    ncon3 = sum(e >= 1 for e in m3["eldiv"])
                    prow.append([pkey, sname, str(istep + 1), run, fmt(eps), fmt(Y_WS[istep]), fmt(state["yaw_ws"]),
                                 fmt(ROLL_WS[istep]), fmt(VPITCH[istep]), str(m1["ierror"]), str(m1["npatch"]),
                                 fmt(m1["ws_position"][2]), str(p["mx"]), str(p["my"]), fmt(p["xc1"]), fmt(p["yc1"]),
                                 fmt(p["dx"]), fmt(p["dy"]), fmt(p["ga"]), fmt(p["nu"]), fmt(p["ak"]), fmt(MU),
                                 fmt(p["cksi"]), fmt(p["ceta"]), fmt(p["cphi"]), fmt(p["veloc"]), fmt(p["chi"]),
                                 fmt(p["dq"]), fmt(p["xcp_pot"]), fmt(p["ycp_pot"]), fmt(p["pen"]),
                                 fmt(p["fn"]), fmt(p["fx"]), fmt(p["fy"]), fmt(p["mz"]), str(ncon1),
                                 str(m3["ierror"]), fmt(m3["fn"]), fmt(m3["fx"]), fmt(m3["fy"]), fmt(m3["mz"]),
                                 fmt(m3["pen"]), str(sum(log["normcg"])), str(sum(log["stdygs"])),
                                 str(len(log["tang_outer"])), str(ncon3)])
                    for k, h in enumerate(p["h"]):
                        hrow.append([pkey, run, str(k % p["mx"]), str(k // p["mx"]), fmt(h)])
                    m1row += contact_rows(pkey, run, p["mx"], p)
                    m3row += contact_rows(pkey, run, p["mx"], m3)
                    print(pkey, run, "m1", m1["ierror"], p["mx"], "x", p["my"], "ncon", ncon1, ncon3,
                          "fn", f"{p['fn']:.10g}", f"{m3['fn']:.10g}", "itnorm", log["normcg"], "itgs", log["stdygs"],
                          "spin centre", p["xcp_pot"], p["ycp_pot"], flush=True)
    stamp = (f"# generator: tools/fortran_ref/gen_wr_patch_golden.py\n# fortran: CONTACT {library_identity()}\n"
             f"# module 1: setup of src/test_mbench.f90 (A-2.2, D=2, T=3, N=1 Fz=10 kN, F=0, L=0 mu=0.3, M=0, "
             f"G=0 maxgs/maxin/maxnr/maxout = 999/100/30/1); module-3 replay via cntc_module3.run_isolated "
             f"(I=0, N=0 with module 1's pen, T=3, grid origin shifted by the spin centre)\n"
             f"# runs: r1 eps=1e-5 (benchmark), r2 eps=1e-12; one process per solve\n"
             f"# date: {datetime.date.today().isoformat()}\n")
    files = {
        "patches.csv": ("patch,side,step,run,eps,y_ws,yaw_ws,roll_ws,vpitch,m1_ierror,npatch,z_ws,mx,my,xc1,yc1,"
                        "dx,dy,ga,nu,ak,mu,cksi,ceta,cphi,veloc,chi,dq,xcp_pot,ycp_pot,pen,m1_fn,m1_fx,m1_fy,"
                        "m1_mz,m1_ncon,m3_ierror,m3_fn,m3_fx,m3_fy,m3_mz,m3_pen,m3_itnorm,m3_itgs,m3_ntang,"
                        "m3_ncon", prow),
        "h.csv": ("patch,run,ix,iy,h", hrow),
        "m1_fields.csv": ("patch,run,ix,iy,el,pn,px,py", m1row),
        "m3_fields.csv": ("patch,run,ix,iy,el,pn,px,py", m3row),
    }
    for name, (head, rows) in files.items():
        with open(os.path.join(args.out_dir, name), "w") as fh:
            fh.write(stamp)
            fh.write(head + "\n")
            for r in rows:
                fh.write(",".join(r) + "\n")
    print("written to", args.out_dir)


if __name__ == "__main__":
    main()
