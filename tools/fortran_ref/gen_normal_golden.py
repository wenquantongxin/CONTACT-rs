#!/usr/bin/env python3
"""Golden data for the NormCG normal-contact kernel (tests/data/normal/).

For each case the undeformed distance h is built from a closed formula on the
element centres (the Rust test rebuilds it with the same IEEE operations), and
CONTACT's normcg is run through tools/fortran_ref/drivers/drv_normcg.f90 twice:
iprec=0 (no preconditioner, same algorithm as the Rust kernel without preconditioner; matvec via
MKL FFT) and iprec=1 (CONTACT's production FFT preconditioner).

Usage (repository root):
  LD_LIBRARY_PATH=$ONEAPI_ENV/lib \
    python3 -I -B tools/fortran_ref/gen_normal_golden.py [--out-dir DIR]
"""
from __future__ import annotations

import argparse
import datetime
import os
import re
import struct
import subprocess
import tempfile

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.dirname(os.path.dirname(HERE))
DRV = os.environ.get("NORMCG_DRIVER") or os.path.join(os.environ.get("DRIVER_OUT") or os.path.join(os.environ.get("CONTACT_WORK", "."), "fortran_drivers"), "drv_normcg")
RUNTIME = os.path.join(os.environ.get("ONEAPI_ENV", "."), "lib")
G, NU = 82000.0, 0.28
E_STAR = G / (1.0 - NU)


def hertz_a(a1, fn):
    return (3.0 * fn / (8.0 * a1 * E_STAR)) ** (1.0 / 3.0)


# shape: "quad" -> h = a1*x*x + b1*y*y ; "twin" -> h = a1*x*x + b1*(|y|-yc)*(|y|-yc)
def make_cases():
    c = []
    a = hertz_a(1.0 / 920.0, 1e4)
    for n in (12, 18, 24):                      # numinn = 3, 2, 1
        L = 1.1 * a
        dx = 2 * L / n
        c.append(dict(name=f"N1_circle_force_n{n}", shape="quad", a1=1.0 / 920.0, b1=1.0 / 920.0, yc=0.0,
                      mx=n, my=n, dx=dx, dy=dx, x0=-L + dx / 2, y0=-L + dx / 2,
                      norm=1, pen=0.0, fn=1e4, maxcg=999, eps=1e-8))
    # ellipse aa/bb = 0.5 (tractcurv curvatures), penetration from the Hertz solution for 106.7 kN
    a1, b1 = 0.0008, 0.00028141731461784025
    mx, my = 16, 24
    Lx, Ly = 1.15 * 6.3036, 1.15 * 12.6072
    dx, dy = 2 * Lx / mx, 2 * Ly / my
    c.append(dict(name="N2_ellipse_pen", shape="quad", a1=a1, b1=b1, yc=0.0, mx=mx, my=my, dx=dx, dy=dy,
                  x0=-Lx + dx / 2, y0=-Ly + dy / 2, norm=0, pen=0.0794, fn=0.0, maxcg=999, eps=1e-8))
    # two patches: h has minima at y = +-yc
    mx, my = 14, 22
    dx, dy = 0.4, 0.4
    c.append(dict(name="N3_twin_pen", shape="twin", a1=0.004, b1=0.004, yc=2.2, mx=mx, my=my, dx=dx, dy=dy,
                  x0=-(mx / 2 - 0.5) * dx, y0=-(my / 2 - 0.5) * dy, norm=0, pen=0.004, fn=0.0, maxcg=999,
                  eps=1e-8))
    c.append(dict(name="N4_twin_force", shape="twin", a1=0.004, b1=0.004, yc=2.2, mx=mx, my=my, dx=dx, dy=dy,
                  x0=-(mx / 2 - 0.5) * dx, y0=-(my / 2 - 0.5) * dy, norm=1, pen=0.0, fn=800.0, maxcg=999,
                  eps=1e-8))
    # no contact: penetration below the smallest separation
    c.append(dict(name="N5_no_contact", shape="quad", a1=0.004, b1=0.004, yc=0.0, mx=10, my=10, dx=0.4,
                  dy=0.4, x0=-1.8, y0=-1.8, norm=0, pen=-0.001, fn=0.0, maxcg=999, eps=1e-8))
    # iteration cap: not converged
    n = 18
    L = 1.1 * a
    dx = 2 * L / n
    c.append(dict(name="N6_maxcg_cap", shape="quad", a1=1.0 / 920.0, b1=1.0 / 920.0, yc=0.0, mx=n, my=n,
                  dx=dx, dy=dx, x0=-L + dx / 2, y0=-L + dx / 2, norm=1, pen=0.0, fn=1e4, maxcg=4, eps=1e-8))
    return c


def build_h(cs):
    h = []
    for j in range(cs["my"]):
        y = cs["y0"] + float(j) * cs["dy"]
        for i in range(cs["mx"]):
            x = cs["x0"] + float(i) * cs["dx"]
            if cs["shape"] == "quad":
                h.append(cs["a1"] * x * x + cs["b1"] * y * y)
            else:
                t = abs(y) - cs["yc"]
                h.append(cs["a1"] * x * x + cs["b1"] * t * t)
    return h


def run(cs, h, iprec):
    with tempfile.TemporaryDirectory() as td:
        fin, fout = os.path.join(td, "h.bin"), os.path.join(td, "out.bin")
        open(fin, "wb").write(struct.pack("<%dd" % len(h), *h))
        inp = (f"{cs['mx']} {cs['my']} {cs['dx']!r} {cs['dy']!r} {cs['x0']!r} {cs['y0']!r}\n"
               f"{G!r} {NU!r} 0.0\n{cs['norm']} {cs['pen']!r} {cs['fn']!r} {cs['maxcg']} {cs['eps']!r} {iprec}\n"
               f"{fin}\n{fout}\n")
        env = dict(os.environ)
        env["LD_LIBRARY_PATH"] = RUNTIME
        p = subprocess.run([DRV], input=inp, capture_output=True, text=True, env=env, timeout=600)
        if p.returncode != 0:
            raise RuntimeError(f"{cs['name']}: driver rc={p.returncode} {p.stdout[-300:]} {p.stderr[-300:]}")
        b = open(fout, "rb").read()
    v = struct.unpack("<%dd" % (len(b) // 8), b)
    npot = cs["mx"] * cs["my"]
    return dict(pen=v[0], itcg=int(v[1]), err=v[2], fsum=v[3], p=v[4:4 + npot],
                contact=[int(e) >= 1 for e in v[4 + npot:4 + 2 * npot]])


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--out-dir", default=os.path.join(ROOT, "tests", "data", "normal"))
    args = ap.parse_args()
    os.makedirs(args.out_dir, exist_ok=True)
    blob = open(os.path.join(os.environ.get("CONTACT_DIR", "."), "bin", "contact_addon_linux64.so"), "rb").read()
    m = re.search(rb"Version: [^\x00$]*\$Revision: \d+ \$, \$Date:: [0-9-]+", blob)
    head = ["# generator: tools/fortran_ref/gen_normal_golden.py",
            "# fortran: CONTACT contact_addon_linux64.so: " + (m.group().decode() if m else "banner not found")
            + "; normcg via tools/fortran_ref/drivers/drv_normcg.f90 (matvec by MKL FFT)",
            f"# material: G={G!r}, nu={NU!r}, K=0",
            f"# date: {datetime.date.today().isoformat()}"]
    cases = make_cases()
    with open(os.path.join(args.out_dir, "cases.csv"), "w") as fc, \
         open(os.path.join(args.out_dir, "fields.csv"), "w") as ff, \
         open(os.path.join(args.out_dir, "fields_tight.csv"), "w") as ft:
        fc.write("# NormCG cases; f0_* = Fortran without preconditioner (iprec=0), f1_* = with FFT preconditioner\n")
        fc.write("\n".join(head) + "\n")
        fc.write("case,shape,a1,b1,yc,mx,my,dx,dy,x0,y0,norm,pen,fn,maxcg,eps,"
                 "f0_pen,f0_fsum,f0_itcg,f0_err,f0_ncon,f1_pen,f1_fsum,f1_itcg,f1_err,f1_ncon,"
                 "f2_pen,f2_fsum,f2_itcg,f2_err,f2_ncon\n")
        ff.write("# per-element Fortran solution without preconditioner (iprec=0): pressure and contact flag\n")
        ff.write("\n".join(head) + "\n")
        ff.write("case,i,p,contact\n")
        ft.write("# per-element Fortran solution with FFT preconditioner (iprec=1) at eps=1e-12 (f2_* columns)\n")
        ft.write("\n".join(head) + "\n")
        ft.write("case,i,p,contact\n")
        for cs in cases:
            h = build_h(cs)
            r0, r1 = run(cs, h, 0), run(cs, h, 1)
            r2 = run(dict(cs, eps=1e-12), h, 1) if cs["maxcg"] > 10 else r1
            row = [cs["name"], cs["shape"]] + [repr(float(cs[k])) for k in ("a1", "b1", "yc")]
            row += [str(cs["mx"]), str(cs["my"])] + [repr(float(cs[k])) for k in ("dx", "dy", "x0", "y0")]
            row += [str(cs["norm"]), repr(float(cs["pen"])), repr(float(cs["fn"])), str(cs["maxcg"]),
                    repr(float(cs["eps"]))]
            for r in (r0, r1, r2):
                row += [repr(r["pen"]), repr(r["fsum"]), str(r["itcg"]), repr(r["err"]), str(sum(r["contact"]))]
            fc.write(",".join(row) + "\n")
            for i, (pv, cv) in enumerate(zip(r0["p"], r0["contact"])):
                ff.write(f"{cs['name']},{i},{pv!r},{int(cv)}\n")
            if cs["maxcg"] > 10:
                for i, (pv, cv) in enumerate(zip(r2["p"], r2["contact"])):
                    ft.write(f"{cs['name']},{i},{pv!r},{int(cv)}\n")
            dp = max(abs(x - y) for x, y in zip(r0["p"], r1["p"])) / max(1e-300, max(r1["p"]))
            print(f"{cs['name']}: it0={r0['itcg']} it1={r1['itcg']} ncon0={sum(r0['contact'])} "
                  f"ncon1={sum(r1['contact'])} it2={r2['itcg']} pen0={r0['pen']:.12g} pen1={r1['pen']:.12g} "
                  f"max|p0-p1|/pmax={dp:.2e}", flush=True)


if __name__ == "__main__":
    main()
