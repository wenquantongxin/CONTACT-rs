#!/usr/bin/env python3
"""Convert the official module-1 reference outputs (CONTACT examples/mbench_a22_{left,right}.ref_out,
tracked upstream, written by m_wr_output.f90) into CSV tables for the end-to-end acceptance test.

Values are kept exactly as printed (strings), so that a test can derive the print resolution from the
number of digits: a value v agrees with a printed string s when |v - float(s)| <= 0.5 unit in the last
printed digit of s.

Output (in --out-dir):
  official_cases.csv    side, case, the "k, NR" lines folded into nr_k, nr_z, nr_fz (last line), the
                        number of NR lines, the wheelset position and velocity block (12 values) and the
                        total forces on the rail (fx_tr, fy_tr, fz_tr, fx_ws, fy_ws, fz_ws);
  official_history.csv  side, case, k, z_ws, fz, dfz_dz for every "k, NR" line;
  official_patches.csv  side, case, icp and per patch the contact reference location (9 values), the
                        kinematic constants (6), the forces block (11) and the contact statistics (6).

Usage (repository root):
  python3 -I -B tools/fortran_ref/parse_ref_out.py --out-dir DIR
"""
from __future__ import annotations

import argparse
import os
import re
import sys

CONTACT_DIR = os.environ.get("CONTACT_DIR") or sys.exit("请设置环境变量 CONTACT_DIR：Fortran CONTACT 仓库的本地检出")
RE_NR = re.compile(r"^\s*(\d+), NR,\s+z_ws, Fz:\s+(\S+)\s+(\S+), dFz/dz:\s+(\S+)")

PATCH_BLOCKS = [
    ("CONTACT REFERENCE LOCATION", ["xcp_tr", "ycp_tr", "zcp_tr", "deltcp_tr", "ycp_r", "zcp_r"]),
    ("XCP(W)", ["xcp_w", "ycp_w", "zcp_w"]),
    ("KINEMATIC CONSTANTS", ["chi", "dq", "veloc", "cksi", "ceta", "cphi"]),
    ("TOTAL FORCES, TORSIONAL MOMENT", ["fn", "fx", "fs", "mn", "elen", "frpow"]),
    ("FN/G", ["fn_g", "fx_mu_fn", "fs_mu_fn", "approach", "pmax"]),
    ("NPOT", ["npot", "ncon", "nadh", "nslip", "inorm", "itang"]),
]
WS_KEYS = ["s_ws", "y_ws", "z_ws", "roll_ws", "yaw_ws", "pitch_ws", "vx_ws", "vy_ws", "vz_ws", "vroll_ws",
           "vyaw_ws", "vpitch_ws"]
TOT_KEYS = ["fx_tr", "fy_tr", "fz_tr", "fx_ws", "fy_ws", "fz_ws"]


def values_after(lines: list, i: int) -> list:
    """The numbers on the first non-header line after line i (a header line holds names only)."""
    for j in range(i + 1, min(i + 4, len(lines))):
        toks = lines[j].split()
        if toks and all(re.match(r"^[-+]?(\d+\.?\d*|\.\d+)([EeDd][-+]?\d+)?$", t) for t in toks):
            return toks
    raise ValueError(f"no values after line {i + 1}: {lines[i]!r}")


def parse(path: str, side: str):
    lines = open(path, errors="replace").read().splitlines()
    cases, hist, patches = [], [], []
    starts = [i for i, ln in enumerate(lines) if re.match(r"^\s*Case\s+\d+\s*$", ln)]
    for n, i0 in enumerate(starts):
        i1 = starts[n + 1] if n + 1 < len(starts) else len(lines)
        block = lines[i0:i1]
        case = int(block[0].split()[1])
        nr = [RE_NR.match(ln).groups() for ln in block if RE_NR.match(ln)]
        for k, z, fz, dfz in nr:
            hist.append([side, str(case), k, z, fz, dfz])
        row = {"side": side, "case": str(case), "n_nr": str(len(nr)), "nr_k": nr[-1][0], "nr_z": nr[-1][1],
               "nr_fz": nr[-1][2]}
        iws = next(j for j, ln in enumerate(block) if "S_WS" in ln)
        ws = values_after(block, iws)
        ivel = next(j for j, ln in enumerate(block) if "VX_WS" in ln)
        ws += values_after(block, ivel)
        row.update(zip(WS_KEYS, ws))
        itot = next(j for j, ln in enumerate(block) if "TOTAL FORCES ON RAIL" in ln)
        row.update(zip(TOT_KEYS, values_after(block, itot + 1)))
        cases.append(row)
        pstarts = [j for j, ln in enumerate(block) if "DATA FOR CONTACT PATCH" in ln]
        for m, j0 in enumerate(pstarts):
            j1 = pstarts[m + 1] if m + 1 < len(pstarts) else len(block)
            pb = block[j0:j1]
            prow = {"side": side, "case": str(case), "icp": pb[0].split()[-2]}
            for marker, keys in PATCH_BLOCKS:
                jm = next(j for j, ln in enumerate(pb) if marker in ln)
                # the location, kinematics and forces markers are titles followed by a header line
                vals = values_after(pb, jm if marker in ("XCP(W)", "FN/G", "NPOT") else jm + 1)
                prow.update(zip(keys, vals))
            patches.append(prow)
    return cases, hist, patches


def main() -> None:
    ap = argparse.ArgumentParser()
    ap.add_argument("--out-dir", required=True)
    args = ap.parse_args()
    os.makedirs(args.out_dir, exist_ok=True)
    allc, allh, allp = [], [], []
    for side in ("left", "right"):
        c, h, p = parse(os.path.join(CONTACT_DIR, "examples", f"mbench_a22_{side}.ref_out"), side)
        allc += c
        allh += h
        allp += p
    stamp = ("# source: CONTACT examples/mbench_a22_{left,right}.ref_out (official reference outputs, tracked\n"
             "# upstream; banner 'open(win64), Revision 2781, Date 2026-06-02'), values as printed by\n"
             "# m_wr_output.f90; converted by tools/fortran_ref/parse_ref_out.py\n")
    ckeys = ["side", "case", "n_nr", "nr_k", "nr_z", "nr_fz"] + WS_KEYS + TOT_KEYS
    pkeys = ["side", "case", "icp"] + [k for _, ks in PATCH_BLOCKS for k in ks]
    with open(os.path.join(args.out_dir, "official_cases.csv"), "w") as fh:
        fh.write(stamp + ",".join(ckeys) + "\n")
        for r in allc:
            fh.write(",".join(r[k] for k in ckeys) + "\n")
    with open(os.path.join(args.out_dir, "official_history.csv"), "w") as fh:
        fh.write(stamp + "side,case,k,z_ws,fz,dfz_dz\n")
        for r in allh:
            fh.write(",".join(r) + "\n")
    with open(os.path.join(args.out_dir, "official_patches.csv"), "w") as fh:
        fh.write(stamp + ",".join(pkeys) + "\n")
        for r in allp:
            fh.write(",".join(r[k] for k in pkeys) + "\n")
    print(len(allc), "cases,", len(allh), "NR lines,", len(allp), "patches")


if __name__ == "__main__":
    main()
