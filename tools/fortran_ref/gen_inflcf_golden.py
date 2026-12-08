#!/usr/bin/env python3
"""Golden data for the elastic influence coefficients (tests/data/inflcf/).

For each parameter case, the Fortran values come from CONTACT's elascf_pcwcns
through the driver in tools/fortran_ref/drivers (build it with build.sh); the
truth comes from tools/oracle/inflcf_oracle.py (quadrature of the point-load
kernels). A per-entry error scale s (sum of the magnitudes that enter the
closed-form accumulation, including the y+r / x+r cancellation amplification)
is written alongside, so that tolerances can be stated as c*eps*s.

Usage (repository root):
  LD_LIBRARY_PATH=$ONEAPI_ENV/lib \
    python3 -I -B tools/fortran_ref/gen_inflcf_golden.py [--out-dir DIR] [--report DIR]
"""
from __future__ import annotations

import argparse
import datetime
import json
import math
import os
import struct
import subprocess
import sys
import tempfile

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.dirname(os.path.dirname(HERE))
sys.path.insert(0, os.path.join(ROOT, "tools", "oracle"))

import mpmath as mp  # noqa: E402

import inflcf_oracle as orc  # noqa: E402

DRIVER = os.environ.get("ELASCF_DRIVER") or os.path.join(os.environ.get("DRIVER_OUT") or os.path.join(os.environ.get("CONTACT_WORK", "."), "fortran_drivers"), "drv_elascf")
RUNTIME = os.path.join(os.environ.get("ONEAPI_ENV", "."), "lib")
COMPS = [(ik, jk) for jk in (1, 2, 3) for ik in (1, 2, 3)]

# case: (name, ak, nu, mx, my, dx, dy, xshift, yshift, note)
CASES = [
    ("G1_base", 0.0, 0.28, 3, 2, 1.0, 1.0, 0.0, 0.0, "identical materials, square elements"),
    ("G2_dissimilar", 0.05, 0.3, 3, 2, 0.5, 0.8, 0.0, 0.0, "K != 0, rectangular elements"),
    ("G3_shift_quarter", 0.05, 0.3, 3, 2, 1.0, 1.0, 0.25, 0.0, "rolling shift dx/4"),
    ("G4_shift_half", 0.05, 0.28, 3, 2, 1.0, 1.0, 0.5, 0.0, "observation points on element edges"),
    ("G5_shift_near_half", 0.05, 0.28, 3, 2, 1.0, 1.0, 0.5 * (1.0 + 1e-6), 0.0, "near-degenerate edge, tolx rule"),
    ("G6_corner", 0.05, 0.28, 3, 2, 1.0, 1.0, 0.5, 0.5, "observation points on element corners, r=0"),
    ("G7_strip_2d", 0.02, 0.25, 4, 1, 1.0, 10.0, 0.0, 0.0, "my=1: row iy=-1 stays zero"),
    ("G8_tiny_k", 5e-7, 0.28, 3, 2, 1.0, 1.0, 0.0, 0.0, "|K|<1e-6: coupling dropped by the Fortran rule"),
    ("G9_nu_half", 0.0, 0.5, 3, 2, 1.0, 1.0, 0.0, 0.0, "incompressible"),
    ("G9_nu_zero", 0.0, 0.0, 3, 2, 1.0, 1.0, 0.0, 0.0, "nu = 0"),
    ("G10_far", 0.03, 0.28, 24, 24, 1.0, 1.0, 0.0, 0.0, "far field, cell subset only"),
]
FAR_CELLS = [-24, -12, -1, 0, 1, 12, 23]


def run_driver(ak, nu, mx, my, dx, dy, xs, ys):
    with tempfile.TemporaryDirectory() as td:
        out = os.path.join(td, "cf.bin")
        inp = f"{ak!r} {nu!r} {mx} {my} {dx!r} {dy!r} {xs!r} {ys!r}\n{out}\n"
        env = dict(os.environ)
        env["LD_LIBRARY_PATH"] = RUNTIME + (":" + env["LD_LIBRARY_PATH"] if env.get("LD_LIBRARY_PATH") else "")
        p = subprocess.run([DRIVER], input=inp, capture_output=True, text=True, env=env, timeout=600)
        if p.returncode != 0 or not p.stdout.startswith("ok"):
            raise RuntimeError(f"driver failed: {p.returncode} {p.stdout} {p.stderr}")
        blob = open(out, "rb").read()
    n = (2 * mx) * (2 * my) * 9
    return struct.unpack("<%dd" % n, blob)


def idx(mx, my, ix, iy, ik, jk):
    return (ix + mx) + 2 * mx * ((iy + my) + 2 * my * ((ik - 1) + 3 * (jk - 1)))


def scales(ak, nu, mx, my, dx, dy, xs, ys, ix, iy):
    """Error scale per component for cell (ix, iy), mirroring elascf_pcwcns in double."""
    e1, e2, e3 = (1 - nu) / math.pi, 1 / math.pi, nu / math.pi
    tolx = dx * 1e-10

    def corner(jx, jy):
        x = float(jx) * dx + xs - 0.5 * dx
        y = float(jy) * dy + ys - 0.5 * dy
        return x, y, math.sqrt(x * x + y * y)

    c00, c01, c10, c11 = corner(ix, iy), corner(ix, iy + 1), corner(ix + 1, iy), corner(ix + 1, iy + 1)

    def xly(ca, cb):  # x*ln((yb+rb)/(ya+ra)) along y at fixed x
        (x, ya, ra), (_, yb, rb) = ca, cb
        if min(abs(ya + ra), abs(yb + rb)) < tolx:
            return 0.0
        return abs(x) * (ra / abs(ya + ra) + rb / abs(yb + rb) + 2.0)

    def ylx(ca, cb):  # y*ln((xb+rb)/(xa+ra)) along x at fixed y
        (xa, y, ra), (xb, _, rb) = ca, cb
        if min(abs(xa + ra), abs(xb + rb)) < tolx:
            return 0.0
        return abs(y) * (ra / abs(xa + ra) + rb / abs(xb + rb) + 2.0)

    sxa, sxb = xly(c00, c01), xly(c10, c11)   # xly2y1(ix,iy), xly2y1(ix+1,iy)
    sya, syb = ylx(c00, c10), ylx(c01, c11)   # ylx2x1(ix,iy), ylx2x1(ix,iy+1)
    s = {}
    s[(3, 3)] = e1 * (sxa + sxb + sya + syb)
    s[(1, 1)] = e1 * (sxa + sxb) + e2 * (sya + syb)
    s[(2, 2)] = e1 * (sya + syb) + e2 * (sxa + sxb)
    s[(2, 1)] = s[(1, 2)] = e3 * (c00[2] + c01[2] + c10[2] + c11[2])
    if abs(ak) >= 1e-6:
        def lg(r):
            return abs(math.log(r)) if r > 0 else float("inf")
        s13 = s23 = 0.0
        for (x, y, r) in (c00, c01, c10, c11):
            s13 += abs(y) * lg(r) + abs(x) * math.pi / 2 + abs(x) + abs(y)
            s23 += abs(x) * lg(r) + abs(y) * math.pi / 2 + abs(x) + abs(y)
        s[(1, 3)] = s[(3, 1)] = abs(e2 * ak) * s13
        s[(2, 3)] = s[(3, 2)] = abs(e2 * ak) * s23
    else:
        s[(1, 3)] = s[(3, 1)] = s[(2, 3)] = s[(3, 2)] = 0.0
    return s


def fmt(v: float) -> str:
    if math.isnan(v):
        return "NaN"
    return repr(float(v))


def library_identity() -> str:
    import re
    lib = os.path.join(os.environ.get("CONTACT_DIR", "."), "bin", "contact_addon_linux64.so")
    blob = open(lib, "rb").read()
    m = re.search(rb"Version: [^\x00$]*\$Revision: \d+ \$, \$Date:: [0-9-]+", blob)
    return f"{os.path.basename(lib)}: " + (m.group().decode() if m else "version banner not found")


def main() -> None:
    ap = argparse.ArgumentParser()
    ap.add_argument("--out-dir", default=os.path.join(ROOT, "tests", "data", "inflcf"))
    ap.add_argument("--report", default=os.path.join(os.environ.get("CONTACT_WORK", "."), "runs", "inflcf_golden"))
    args = ap.parse_args()
    os.makedirs(args.out_dir, exist_ok=True)
    os.makedirs(args.report, exist_ok=True)
    head = [
        "# generator: tools/fortran_ref/gen_inflcf_golden.py",
        f"# fortran: CONTACT {library_identity()}; elascf_pcwcns via tools/fortran_ref/drivers/drv_elascf.f90",
        f"# oracle: tools/oracle/inflcf_oracle.py, mpmath {mp.__version__}, dps={mp.mp.dps}, tanh-sinh quadrature",
        f"# date: {datetime.date.today().isoformat()}",
    ]
    rows, stats = [], {}
    with open(os.path.join(args.out_dir, "cases.csv"), "w") as fh:
        fh.write("# elastic influence-coefficient parameter cases\n" + "\n".join(head) + "\n")
        fh.write("case,ak,nu,mx,my,dx,dy,xshift,yshift,note\n")
        for (name, ak, nu, mx, my, dx, dy, xs, ys, note) in CASES:
            fh.write(",".join([name, fmt(ak), fmt(nu), str(mx), str(my), fmt(dx), fmt(dy), fmt(xs), fmt(ys),
                               note.replace(",", ";")]) + "\n")
    for (name, ak, nu, mx, my, dx, dy, xs, ys, note) in CASES:
        vals = run_driver(ak, nu, mx, my, dx, dy, xs, ys)
        cells = ([(ix, iy) for iy in FAR_CELLS for ix in FAR_CELLS] if name.startswith("G10")
                 else [(ix, iy) for iy in range(-my, my) for ix in range(-mx, mx)])
        worst = 0.0
        for (ix, iy) in cells:
            sc = scales(ak, nu, mx, my, dx, dy, xs, ys, ix, iy)
            truth = {}
            for (ik, jk) in ((3, 3), (1, 1), (2, 2), (2, 1), (1, 3), (2, 3)):   # independent ones
                if my == 1 and iy == -1:
                    truth[(ik, jk)] = mp.mpf(0)   # the Fortran 2D convention, not physics
                else:
                    truth[(ik, jk)] = orc.coefficient(ik, jk, ix, iy, ak, nu, dx, dy, xs, ys)
            truth[(1, 2)] = truth[(2, 1)]
            truth[(3, 1)] = -truth[(1, 3)]
            truth[(3, 2)] = -truth[(2, 3)]
            for (ik, jk) in COMPS:
                fv = vals[idx(mx, my, ix, iy, ik, jk)]
                tv = float(truth[(ik, jk)])
                s = sc[(ik, jk)]
                rows.append([name, str(ix), str(iy), str(ik), str(jk), fmt(fv), fmt(tv), fmt(s)])
                if math.isfinite(fv) and s > 0 and math.isfinite(s):
                    worst = max(worst, abs(fv - tv) / (2.0 ** -52 * s))
        stats[name] = {"max |f-t|/(eps*s)": worst, "entries": len(cells) * 9,
                       "nan_entries": sum(1 for (ix, iy) in cells for c in COMPS
                                          if math.isnan(vals[idx(mx, my, ix, iy, *c)]))}
        print(name, stats[name], flush=True)
    with open(os.path.join(args.out_dir, "coefficients.csv"), "w") as fh:
        fh.write("# cf(ix,iy,ik,jk): f = Fortran elascf_pcwcns, t = quadrature truth, "
                 "s = closed-form error scale (tolerances c*eps*s)\n" + "\n".join(head) + "\n")
        fh.write("case,ix,iy,ik,jk,f,t,s\n")
        for r in rows:
            fh.write(",".join(r) + "\n")
    with open(os.path.join(args.report, "report.json"), "w") as fh:
        json.dump(stats, fh, indent=2)


if __name__ == "__main__":
    main()
