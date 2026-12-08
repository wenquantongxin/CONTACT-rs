#!/usr/bin/env python3
"""Golden data for the module-1 solution (module 1 step 3: solve at a given position, total forces and
the iteration on the wheelset height).

The states are those of gen_wr_geometry_golden.py (--set mbench | sweep | sep, same keys). For each
state the library runs twice, each time in a fresh process (cntc_module1.run_isolated, I=0, eps 1e-5,
the setup of src/test_mbench.f90):

  n1/  N=1, prescribed vertical force 10 kN: the library iterates the wheelset height z (Brent and
       power-law method, m_wr_totforce.f90:883-1235). Within one case, every solve after the first
       starts from the solution of the previous iteration (m_wr_solvecp.f90:405-440).
  n0/  N=0 at the z that the N=1 run converged to: one solve per patch from scratch (I=0).

Each directory holds, in the library's output conventions (left wheel mirrored back):
  states.csv   per state: the inputs, the final z (cntc_getWheelsetPosition), ierror, the number of
               patches, the number of solves recorded in the log, and the 24 total forces and moments
               of cntc_getGlobalForces(icp=-1);
  patches.csv  per patch: grid (cntc_getPotContact), penetration, creepages, cntc_getParameters
               itask 1, cntc_getContactForces (fn, fx, fy, mz), areas (cntc_getContactPatchAreas),
               maximum pressure and traction (cntc_getMaximumPressure, cntc_getMaximumTraction), the
               24 values of cntc_getGlobalForces(icp) and the 43 values of cntc_getContactLocation;
  fields.csv   per element: h, mu, pn, px, py, sx, sy, wx, wy (cntc_getFieldData) and eldiv
               (cntc_getElementDivision), x fastest;
  history.csv  per solve, parsed from the log (flow 4): the iteration number k, then z_ws, Fz and dFz/dz of
               iterate k, and per patch the NormCG initial and final contact/exterior counts and CG
               iterations and the SteadyGS initial and final adhesion/slip counts and GS iterations. The
               k=0 point of N=1 (geometry only, R=3) has a row with icp=0. In n1 the values come from the
               Brent table that x_force=3 prints after each iterate (fmt_gs(16,8,8), 8 significant
               digits, m_wr_brentmeth.f90:420-479); in n0 there is no iterate (k=-1).
  brent.csv    n1 only, per iterate k: how its z was chosen ("start" for k=0, "powerlaw" or "brent", from
               the x_force>=2 line "iteration k=..: using z_shift=.. from ..", m_wr_totforce.f90:1047,
               1173, 1180), for Brent steps the branch of brent_set_xnew, is_complete as printed, and
               from the final Brent table z, Fz, res, dFz/dz and the number of patches np (8 significant
               digits); jump=1 when the log reports a jump.
  powerlaw.csv n1 only, per call of solve_zshift_powerlaw (iterate k it prepares) and per patch ("icp")
               or near miss ("mis"): alph_i, C_i, F_s,i and z_shift + gap_min_i as printed with x_force>=2
               (m_wr_totforce.f90:654-658; 5, 5, 6 and 6 decimals).

Usage (repository root):
  python3 -I -B tools/fortran_ref/gen_wr_solve_golden.py --out-dir DIR [--set mbench|sweep|sep]
          [--subset L11,R11]
"""
from __future__ import annotations

import argparse
import datetime
import os
import re
import sys

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)

from cntc_module1 import run_isolated  # noqa: E402
from gen_tang_golden import fmt, library_identity  # noqa: E402
from gen_wr_patch_golden import PROFILES, ROLL_WS, SIDES, VPITCH, Y_WS  # noqa: E402

RE_NR = re.compile(r"^\s*(\d+), NR,\s+z_ws, Fz:\s+(\S+)\s+(\S+), dFz/dz:\s+(\S+)")
RE_N0 = re.compile(r"Norm: size of Contact, Exterior :\s+(\d+)\s+(\d+)")
RE_N1 = re.compile(r"Norm: final element division: C, E=\s+(\d+)\s+(\d+)\s+ItCG=\s+(\d+)")
RE_T0 = re.compile(r"Tang: size of Adhes, Slip area :\s+(\d+)\s+(\d+)")
RE_T1 = re.compile(r"Tang: final element division: A, S=\s+(\d+)\s+(\d+)\s+ItGS=\s+(\d+)")
RE_TAB0 = re.compile(r"--- brent table for\s+(\d+) iterations")
RE_TABROW = re.compile(r"^\s*(\d+), NR,\s+z_ws, Fz:\s*(\S+)\s+(\S+), res:\s*(\S+), dFz/dz:\s*(\S+),\s*(\d+) patches")
RE_TAB1 = re.compile(r"--- end of brent iteration table")
RE_USING = re.compile(r"iteration k=\s*(\d+): using z_shift=\s*(\S+) from (powerlaw|Brents) method"
                      r"(?:, is_complete=\s*([TF]))?")
RE_PLK = re.compile(r"^\s*k=\s*(\d+): z_shift=")
RE_START = re.compile(r"wr_contact_fz_brent: starting iteration k=\s*(\d+)")
BRANCH_MARKS = (("negative slope Fz", "1a"), ("inverse interpolation", "iqi"), ("dfx_dx=", "secant_slope"),
                ("secant method", "secant_bc"), ("linear interpolation", "linear"),
                ("reject estimate, using bisection", "bisect"))
RE_PL = re.compile(r"^\s*(icp|mis)\s*(\d+): alph_i=\s*(\S+), C_i=\s*(\S+), F_s,i=\s*(\S+), zshft[01]=\s*(\S+)")


def states(which: str) -> list:
    """(key, side name, step, state overrides) as in gen_wr_geometry_golden.py."""
    out = []
    if which == "mbench":
        for sname, side in SIDES:
            for istep in range(21):
                out.append((f"{sname}{istep + 1:02d}", sname, istep + 1,
                            dict(side=side, y_ws=Y_WS[istep], roll_ws=ROLL_WS[istep], yaw_ws=0.0024 * Y_WS[istep],
                                 vpitch=VPITCH[istep])))
    elif which == "sweep":
        for sname, side in SIDES:
            for k in range(-16, 25):
                out.append((f"{sname}{0.5 * k:.1f}", sname, k,
                            dict(side=side, y_ws=0.5 * k, roll_ws=0.0, yaw_ws=0.0, vpitch=VPITCH[0])))
    else:
        for k in range(12, 33):
            for tag, yaw in (("a", 0.0), ("b", 0.0024 * 0.25 * k)):
                out.append((f"S{0.25 * k:.2f}{tag}", "R", k,
                            dict(side=1, y_ws=0.25 * k, roll_ws=0.0, yaw_ws=yaw, vpitch=VPITCH[0],
                                 d_sep=2.0, d_comb=1.0)))
    return out


def parse_history(log: str) -> list:
    """Solves between the iterates of one case: list of (k, z, fz, dfz, [per patch counts]).

    An iterate is announced either by a W-level "k, NR" line (x_force <= 1) or by a Brent table
    (x_force >= 3), whose last printed row set is taken as final; N=0 has no iterate (k=-1)."""
    rows, pending, cur = [], [], None
    table, in_table = [], False
    for line in log.splitlines():
        m = RE_TAB0.search(line)
        if m:
            in_table, table = True, []
            continue
        if in_table:
            m = RE_TABROW.match(line)
            if m:
                table.append(m.groups())
                continue
            if RE_TAB1.search(line):
                in_table = False
                k = len(table) - 1
                row = next(r for r in table if int(r[0]) == k)
                rows.append((k, row[1], row[2], row[4], pending))
                pending = []
            continue
        m = RE_NR.match(line)
        if m:
            rows.append((int(m.group(1)), m.group(2), m.group(3), m.group(4), pending))
            pending = []
            continue
        m = RE_N0.search(line)
        if m:
            cur = [int(m.group(1)), int(m.group(2))]
            continue
        m = RE_N1.search(line)
        if m and cur is not None:
            cur += [int(m.group(1)), int(m.group(2)), int(m.group(3))]
            continue
        m = RE_T0.search(line)
        if m and cur is not None:
            cur += [int(m.group(1)), int(m.group(2))]
            continue
        m = RE_T1.search(line)
        if m and cur is not None:
            cur += [int(m.group(1)), int(m.group(2)), int(m.group(3))]
            if len(cur) != 10:
                raise RuntimeError(f"incomplete solver record: {cur}")
            pending.append(cur)
            cur = None
    if pending:
        rows.append((-1, "", "", "", pending))  # N=0: solves without a closing iterate
    return rows


def parse_brent(log: str) -> tuple:
    """Iterate provenance, the final Brent table and the power-law lines of one N=1 case (x_force=3)."""
    using, table, last, in_table, jump = {}, [], [], False, False
    plaw, kpl, kcur, branch = [], None, None, {}
    for line in log.splitlines():
        m = RE_START.search(line)
        if m:
            kcur = int(m.group(1))
            continue
        for mark, name in BRANCH_MARKS:
            # "dfx_dx= .., secant method" is the given-slope secant (k <= 2); a later bisection overrides
            if mark in line and kcur is not None and not (name == "secant_bc" and branch.get(kcur) == "secant_slope"):
                branch[kcur] = name
                break
        m = RE_TAB0.search(line)
        if m:
            in_table, table = True, []
            continue
        if in_table:
            m = RE_TABROW.match(line)
            if m:
                table.append(m.groups())
            elif RE_TAB1.search(line):
                in_table, last = False, table
            continue
        m = RE_USING.search(line)
        if m:
            using[int(m.group(1))] = ("powerlaw" if m.group(3) == "powerlaw" else "brent", m.group(4) or "",
                                      m.group(2))
            continue
        m = RE_PLK.match(line)
        if m:
            kpl = int(m.group(1))
            continue
        m = RE_PL.match(line)
        if m and kpl is not None:
            plaw.append([str(kpl)] + list(m.groups()))
            continue
        if "detected jump" in line:
            jump = True
    brent = []
    for r in sorted(last, key=lambda r: int(r[0])):
        k = int(r[0])
        how, comp, zu = using.get(k, ("start" if k == 0 else "?", "", ""))
        br = branch.get(k, "extrap") if how == "brent" else ""
        brent.append([str(k), how, br, comp, zu, r[1], r[2], r[3], r[4], r[5], "1" if jump else "0"])
    return brent, plaw


def main() -> None:
    ap = argparse.ArgumentParser()
    ap.add_argument("--out-dir", required=True)
    ap.add_argument("--subset", default="")
    ap.add_argument("--set", default="mbench", choices=["mbench", "sweep", "sep"])
    args = ap.parse_args()
    subset = {s.strip() for s in args.subset.split(",") if s.strip()}
    tables = {mode: {"states": [], "patches": [], "fields": [], "history": []} for mode in ("n1", "n0")}
    tables["n1"].update(brent=[], powerlaw=[])
    for key, sname, step, st in states(args.set):
        if subset and key not in subset:
            continue
        state = dict(st, eps=1e-5, flow=4, **PROFILES)
        r1 = run_isolated(dict(state, xflow=1030000))  # x_force = 3, x_profil = 1 (the default)
        r0 = run_isolated(dict(state, norm=0, z_ws=r1["ws_position"][2]))
        brent, plaw = parse_brent(r1.get("log", ""))
        tables["n1"]["brent"] += [[key] + b for b in brent]
        tables["n1"]["powerlaw"] += [[key] + p for p in plaw]
        prm = [fmt(state.get(k, d)) for k, d in (("dx", 0.2), ("ds", 0.2), ("a_sep", 1.5707963267948966),
                                                  ("d_sep", 8.0), ("d_comb", 4.0))]
        for mode, r in (("n1", r1), ("n0", r0)):
            t = tables[mode]
            hist = parse_history(r.get("log", ""))
            nsolve = sum(1 for h in hist if h[4])
            t["states"].append([key, sname, str(step), fmt(state["y_ws"]), fmt(state["yaw_ws"]), fmt(state["roll_ws"]),
                                fmt(state["vpitch"]), fmt(2000.0)] + prm
                               + [fmt(r["ws_position"][2]), str(r["ierror"]), str(r["npatch"]), str(nsolve)]
                               + [fmt(v) for v in r["global_forces"]])
            for p in r["patches"]:
                t["patches"].append([key, str(p["icp"]), str(p["mx"]), str(p["my"]), fmt(p["xc1"]), fmt(p["yc1"]),
                                     fmt(p["dx"]), fmt(p["dy"]), fmt(p["pen"]), fmt(p["cksi"]), fmt(p["ceta"]),
                                     fmt(p["cphi"]), fmt(p["veloc"]), fmt(p["chi"]), fmt(p["dq"]), fmt(p["xcp_pot"]),
                                     fmt(p["ycp_pot"]), fmt(p["zcp_pot"]), fmt(p["deltcp_pot"]), fmt(p["fn"]),
                                     fmt(p["fx"]), fmt(p["fy"]), fmt(p["mz"]), fmt(p["carea"]), fmt(p["harea"]),
                                     fmt(p["sarea"]), fmt(p["pmax"]), fmt(p["ptmax"])]
                                    + [fmt(v) for v in p["global_forces"]] + [fmt(v) for v in p["location"]])
                for k in range(p["mx"] * p["my"]):
                    t["fields"].append([key, str(p["icp"]), str(k % p["mx"]), str(k // p["mx"])]
                                       + [fmt(p[f][k]) for f in ("h", "mu", "pn", "px", "py", "sx", "sy", "wx", "wy")]
                                       + [str(p["eldiv"][k])])
            for k, z, fz, dfz, solves in hist:
                if not solves:
                    t["history"].append([key, str(k), z, fz, dfz, "0"] + [""] * 10)
                for icp, rec in enumerate(solves, start=1):
                    t["history"].append([key, str(k), z, fz, dfz, str(icp)] + [str(v) for v in rec])
            print(key, mode, "z", r["ws_position"][2], "npatch", r["npatch"], "solves", nsolve, flush=True)
    stamp = (f"# generator: tools/fortran_ref/gen_wr_solve_golden.py --set {args.set}\n"
             f"# fortran: CONTACT {library_identity()}\n"
             "# module 1 with the setup of src/test_mbench.f90 (eps 1e-5, I=0, one process per run); n1: N=1,\n"
             "# Fz = 10 kN; n0: N=0 at the z of the n1 run; library output conventions (left wheel mirrored back)\n"
             f"# date: {datetime.date.today().isoformat()}\n")
    gf = ",".join(f"gf{i}" for i in range(1, 25))
    loc = ",".join(f"loc{i}" for i in range(1, 44))
    heads = {
        "states": "# gf1..gf24: cntc_getGlobalForces(icp=-1) (contact_addon.f90)\n"
                  f"state,side,step,y_ws,yaw_ws,roll_ws,vpitch,vs,dx,ds,a_sep,d_sep,d_comb,z_ws,ierror,npatch,nsolve,{gf}",
        "patches": "# gf1..gf24: cntc_getGlobalForces(icp); loc1..loc43: cntc_getContactLocation\n"
                   "state,icp,mx,my,xc1,yc1,dx,dy,pen,cksi,ceta,cphi,veloc,chi,dq,xcp_pot,ycp_pot,zcp_pot,deltcp_pot,"
                   f"fn,fx,fy,mz,carea,harea,sarea,pmax,ptmax,{gf},{loc}",
        "fields": "# wx, wy: rigid slip divided by dq (cntc_getFieldData, library conventions)\n"
                  "state,icp,ix,iy,h,mu,pn,px,py,sx,sy,wx,wy,eldiv",
        "history": "# k: iterate that follows the solve (-1: N=0, no iterate); z_ws, fz, dfz_dz as printed in the\n"
                   "# Brent table (8 significant digits); c0,e0 / a0,s0: initial NormCG / SteadyGS element counts;\n"
                   "# c,e,itcg / a,s,itgs: final counts and iterations\n"
                   "state,k,z_ws,fz,dfz_dz,icp,c0,e0,c,e,itcg,a0,s0,a,s,itgs",
        "brent": "# how: start (k=0), powerlaw or brent; branch (brent_set_xnew, m_wr_brentmeth.f90:659-864, from\n"
                 "# its x_force>=2/3 lines): 1a (negative slope, double step), extrap (1.b or 1.c, no line printed),\n"
                 "# iqi, secant_slope (k<=2, given slope), secant_bc, linear, bisect (estimate rejected);\n"
                 "# z_using: the z of the 'using z_shift=' line (f12.6 for k=1, f12.7 after); z_ws, fz, res, dfz_dz,\n"
                 "# np: final Brent table (fmt_gs(16,8,8)); jump: 1 if the log reports a jump\n"
                 "state,k,how,branch,is_complete,z_using,z_ws,fz,res,dfz_dz,np,jump",
        "powerlaw": "# k: iterate prepared by this call of solve_zshift_powerlaw; kind icp = solved patch, mis = near\n"
                    "# miss; alph (sgn applied), c, fs, zshft = z_shift + gap_min as printed (m_wr_totforce.f90:654-658)\n"
                    "state,k,kind,idx,alph,c,fs,zshft",
    }
    for mode, t in tables.items():
        d = os.path.join(args.out_dir, mode)
        os.makedirs(d, exist_ok=True)
        for name, rows in t.items():
            with open(os.path.join(d, name + ".csv"), "w") as fh:
                fh.write(stamp + heads[name] + "\n")
                for r in rows:
                    fh.write(",".join(r) + "\n")
    print("written to", args.out_dir)


if __name__ == "__main__":
    main()
