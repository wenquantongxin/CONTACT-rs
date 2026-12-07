#!/usr/bin/env python3
"""Golden data for the module-1 geometry at a given wheelset state (module 1 step 2, tasks C10 and C11).

For each of the 21 Manchester A-2.2 states on the left and the right wheel (upstream library test
CONTACT/src/test_mbench.f90): module 1 first solves with N=1 (vertical force 10 kN, eps 1e-5, the
benchmark's values) to fix the wheelset height z; the same state is then evaluated once more with
N=0 at that z. At a fixed z the N=0 evaluation reproduces the geometry of the last N=1 iteration bit
for bit (only the pressure centre, contact-location items 15 and 17, differs: it comes from the
solution). Per contact patch the N=0 run gives, in the library's output conventions (left wheel
mirrored back):
  - cntc_getContactLocation, all 43 values (contact reference in track, rail, wheel, wheelset and
    potential-contact coordinates; wheel and rail markers);
  - cntc_getPotContact (mx, my, xc1, yc1, dx, dy; yc1 is -ycm for the left wheel);
  - cntc_getFieldData(h) for all elements (left wheel rows reversed; 1e30 outside an IPLAN=4 planform);
  - cntc_getPenetration, cntc_getCreepages, cntc_getParameters itask 1 (veloc, chi, dq, xcp_pot,
    ycp_pot, zcp_pot, deltcp_pot).

Output (CSV with a provenance header): states.csv, patches.csv, h.csv. --subset keeps only the listed
states (e.g. L11,R11,R14,R21).

Usage (repository root):
  python3 -I -B tools/fortran_ref/gen_wr_geometry_golden.py --out-dir DIR [--subset L11,R11,R14,R21]
"""
from __future__ import annotations

import argparse
import datetime
import os
import sys

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)

from cntc_module1 import run_isolated  # noqa: E402
from gen_tang_golden import fmt, library_identity  # noqa: E402
from gen_wr_patch_golden import PROFILES, ROLL_WS, SIDES, VPITCH, Y_WS  # noqa: E402


def main() -> None:
    ap = argparse.ArgumentParser()
    ap.add_argument("--out-dir", required=True)
    ap.add_argument("--subset", default="")
    args = ap.parse_args()
    subset = {s.strip() for s in args.subset.split(",") if s.strip()}
    os.makedirs(args.out_dir, exist_ok=True)
    srow, prow, hrow = [], [], []
    for sname, side in SIDES:
        for istep in range(21):
            key = f"{sname}{istep + 1:02d}"
            if subset and key not in subset:
                continue
            state = dict(side=side, y_ws=Y_WS[istep], roll_ws=ROLL_WS[istep], yaw_ws=0.0024 * Y_WS[istep],
                         vpitch=VPITCH[istep], eps=1e-5, **PROFILES)
            z = run_isolated(state)["ws_position"][2]
            g = run_isolated(dict(state, norm=0, z_ws=z))
            srow.append([key, sname, str(istep + 1), fmt(Y_WS[istep]), fmt(state["yaw_ws"]), fmt(ROLL_WS[istep]),
                         fmt(VPITCH[istep]), fmt(2000.0), fmt(z), str(g["ierror"]), str(g["npatch"])])
            for p in g["patches"]:
                prow.append([key, str(p["icp"]), str(p["mx"]), str(p["my"]), fmt(p["xc1"]), fmt(p["yc1"]), fmt(p["dx"]),
                             fmt(p["dy"]), fmt(p["pen"]), fmt(p["cksi"]), fmt(p["ceta"]), fmt(p["cphi"]), fmt(p["veloc"]),
                             fmt(p["chi"]), fmt(p["dq"]), fmt(p["xcp_pot"]), fmt(p["ycp_pot"]), fmt(p["zcp_pot"]),
                             fmt(p["deltcp_pot"])] + [fmt(v) for v in p["location"]])
                for k, h in enumerate(p["h"]):
                    hrow.append([key, str(p["icp"]), str(k % p["mx"]), str(k // p["mx"]), fmt(h)])
                print(key, "patch", p["icp"], f"{p['mx']}x{p['my']}", "pen", p["pen"], "cksi", p["cksi"], flush=True)
    stamp = (f"# generator: tools/fortran_ref/gen_wr_geometry_golden.py\n# fortran: CONTACT {library_identity()}\n"
             "# module 1 with the setup of src/test_mbench.f90; z from an N=1 solve (Fz = 10 kN, eps 1e-5), then\n"
             "# one N=0 evaluation at that z; library output conventions (left wheel mirrored back); one process\n"
             f"# per solve\n# date: {datetime.date.today().isoformat()}\n")
    loc = ",".join(f"loc{i}" for i in range(1, 44))
    files = {
        "states.csv": ("state,side,step,y_ws,yaw_ws,roll_ws,vpitch,vs,z_ws,ierror,npatch", srow),
        "patches.csv": ("# loc1..loc43: cntc_getContactLocation (contact_addon.f90:4828-5013)\n"
                        "state,icp,mx,my,xc1,yc1,dx,dy,pen,cksi,ceta,cphi,veloc,chi,dq,xcp_pot,ycp_pot,zcp_pot,"
                        f"deltcp_pot,{loc}", prow),
        "h.csv": ("state,icp,ix,iy,h", hrow),
    }
    for name, (head, rows) in files.items():
        with open(os.path.join(args.out_dir, name), "w") as fh:
            fh.write(stamp + head + "\n")
            for r in rows:
                fh.write(",".join(r) + "\n")
    print("written to", args.out_dir)


if __name__ == "__main__":
    main()
