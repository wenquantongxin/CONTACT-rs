#!/usr/bin/env python3
"""Cut the repository subset out of a full gen_wr_solve_golden.py output.

Keeps the listed states in states.csv, patches.csv, history.csv (for n1 also brent.csv and
powerlaw.csv), and in fields.csv only the elements in contact (eldiv != 0) with the columns pn, px, py,
sx, sy, (wx, wy,) eldiv: every other element of the potential contact area is exterior, with zero
tractions and slip. The provenance header of each file is
kept and extended by one line naming this script and the subset.

Usage (repository root):
  python3 -I -B tools/fortran_ref/subset_wr_solve_golden.py --full DIR --out-dir DIR --states L01,R11
"""
from __future__ import annotations

import argparse
import os


def main() -> None:
    ap = argparse.ArgumentParser()
    ap.add_argument("--full", required=True)
    ap.add_argument("--out-dir", required=True)
    ap.add_argument("--states", required=True)
    args = ap.parse_args()
    keep = {s.strip() for s in args.states.split(",") if s.strip()}
    note = f"# subset: tools/fortran_ref/subset_wr_solve_golden.py --states {args.states}\n"
    for mode in ("n1", "n0"):
        os.makedirs(os.path.join(args.out_dir, mode), exist_ok=True)
        names = ("states", "patches", "history", "fields") + (("brent", "powerlaw") if mode == "n1" else ())
        for name in names:
            src = os.path.join(args.full, mode, name + ".csv")
            with open(src) as fh:
                lines = fh.read().splitlines()
            head = [ln for ln in lines if ln.startswith("#")]
            body = [ln for ln in lines if not ln.startswith("#")]
            cols = body[0].split(",")
            rows = [r.split(",") for r in body[1:]]
            rows = [r for r in rows if r[0] in keep]
            if name == "fields":
                pick = ["state", "icp", "ix", "iy", "pn", "px", "py", "sx", "sy", "eldiv"]
                pick[-1:-1] = [c for c in ("wx", "wy") if c in cols]
                idx = [cols.index(c) for c in pick]
                rows = [[r[i] for i in idx] for r in rows if r[cols.index("eldiv")] != "0"]
                cols = pick
                head = head + ["# fields: elements in contact only (eldiv != 0); all others are exterior with zero"
                               " pn, px, py, sx, sy"]
            with open(os.path.join(args.out_dir, mode, name + ".csv"), "w") as fh:
                fh.write("\n".join(head) + "\n" + note + ",".join(cols) + "\n")
                for r in rows:
                    fh.write(",".join(r) + "\n")
    print("subset written to", args.out_dir)


if __name__ == "__main__":
    main()
