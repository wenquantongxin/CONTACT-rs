#!/usr/bin/env python3
"""Golden data for reading and processing SIMPACK wheel and rail profiles (module 1, task C9).

The library processes a profile completely inside cntc_setProfileInputFname (read the SIMPACK file,
clean up the points, detect kinks, compute the arc length, build the interpolating spline). The
result is read back with cntc_getProfileValues without any calculate call (cntc_module1.py, mode
"profile"): itask -1 (error code), 1 (y, z), 4 (s) and 5 (inclination atan2(dz/ds, dy/ds)) at the
nodes (isampl = -1), at two samples per spline segment (isampl = 2; MBench and four synthetic
cases) and, for the MBench profiles, at a uniform spacing of 0.5 mm (isampl = 1); for rails also
itask 3 (gauge point).

Cases: the two MBench profiles of CONTACT/examples as they are, plus synthetic SIMPACK files written
by this script (subdirectory profiles/). The synthetic files start from coarsened MBench point sets
(every 4th point) and change one thing at a time, to reach the branches the MBench files do not
(duplicate and close points, zig-zag, kinks, the large-angle arc-length correction, bounds, shift,
automatic inversion, scaling) and the error codes.

Usage (repository root):
  python3 -I -B tools/fortran_ref/gen_profile_golden.py [--out-dir tests/data/wr_profile]
"""
from __future__ import annotations

import argparse
import datetime
import math
import os
import shutil
import sys

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.dirname(os.path.dirname(HERE))
sys.path.insert(0, HERE)

from cntc_module1 import CONTACT_DIR, run_isolated  # noqa: E402
from gen_tang_golden import fmt, library_identity  # noqa: E402

EXAMPLES = os.path.join(CONTACT_DIR, "examples")
MB_RAIL = os.path.join(EXAMPLES, "MBench_UIC60_v3.prr")
MB_WHEEL = os.path.join(EXAMPLES, "MBench_S1002_v3.prw")


def read_points(path: str) -> list[tuple[float, float]]:
    """Data points of a SIMPACK file in file order (commented lines skipped)."""
    pts, inside = [], False
    with open(path) as fh:
        for line in fh:
            t = line.strip()
            if t.startswith("point.begin"):
                inside = True
                continue
            if t.startswith("point.end"):
                break
            if not inside or not t or t[0] in "!%":
                continue
            a = t.split()
            pts.append((float(a[0]), float(a[1])))
    return pts


def coarse(pts, step=4):
    out = pts[::step]
    if out[-1] != pts[-1]:
        out.append(pts[-1])
    return out


HEADER_KEYS = ["point.dist.min", "shift.y", "shift.z", "rotate", "bound.y.min", "bound.y.max", "bound.z.min",
               "bound.z.max", "mirror.y", "mirror.z", "inversion", "units.len.f", "units.ang.f"]


def write_simpack(path: str, ptype: int, pts, spline: dict, drop=(), end=True, before=None, trailing=None) -> None:
    """A SIMPACK profile file. spline: values for HEADER_KEYS (missing keys use the MBench values);
    keys listed in drop are left out of the file. before: {k: raw line} inserted before data point k;
    trailing: {k: text} appended to data line k."""
    vals = {"point.dist.min": 0.0, "shift.y": 0.0, "shift.z": 0.0, "rotate": 0.0, "bound.y.min": 1.0,
            "bound.y.max": 0.0, "bound.z.min": 1.0, "bound.z.max": 0.0, "mirror.y": 0, "mirror.z": 0,
            "inversion": 0, "units.len.f": 1000.0, "units.ang.f": 1.0}
    vals.update(spline)
    lines = ["! synthetic SIMPACK profile written by tools/fortran_ref/gen_profile_golden.py",
             "  header.begin", "    version       =  1", f"    type          =  {ptype}", "  header.end",
             "  spline.begin", "    approx.smooth  = +0.000000000000000e+00"]
    for k in HEADER_KEYS:
        if k in drop:
            continue
        v = vals[k]
        lines.append(f"    {k:<14} = {v:d}" if isinstance(v, int) else f"    {k:<14} = {v:+.15e}")
    lines.append("    point.begin")
    for k, (y, z) in enumerate(pts):
        if before and k in before:
            lines.append(before[k])
        lines.append(f"{y:.10E}\t{z:.10E}" + ((trailing or {}).get(k, "")))
    lines.append("    point.end")
    if end:
        lines.append("  spline.end")
    with open(path, "w") as fh:
        fh.write("\n".join(lines) + "\n")


def synthetic_cases(pdir: str) -> list[dict]:
    rail = coarse(read_points(MB_RAIL))
    wheel = coarse(read_points(MB_WHEEL))  # file order, i.e. before mirror.y = 1 and inversion = 1
    wspl = {"mirror.y": 1, "inversion": 1}
    cases = []

    def add(name, kind, pts, spline=None, drop=(), end=True, opts=None, note="", before=None, trailing=None):
        ext = "prr" if kind == "rail" else "prw"
        path = os.path.join(pdir, f"{name}.{ext}")
        write_simpack(path, 0 if kind == "rail" else 1, pts, spline or {}, drop, end, before, trailing)
        cases.append(dict(name=name, kind=kind, file=os.path.relpath(path, os.path.dirname(pdir)),
                          path=path, opts=opts or {}, note=note))

    add("rail_coarse", "rail", rail, note="UIC60, every 4th point")
    add("wheel_coarse", "wheel", wheel, wspl, note="S1002, every 4th point")
    k = 40
    dup = rail[:k] + [(rail[k - 1][0] + 5e-7, rail[k - 1][1])] + rail[k:]
    add("rail_dup", "rail", dup, note="point 5e-7 mm after point 40: removed (point.dist.min = max(1e-6, 0))")
    close = rail[:k] + [(rail[k - 1][0] + 5e-5, rail[k - 1][1])] + rail[k:]
    add("rail_close_key0", "rail", close, note="point 5e-5 mm after point 40, point.dist.min = 0: kept")
    add("rail_close_nokey", "rail", close, drop=("point.dist.min",),
        note="same points, no point.dist.min key: default 1e-4 removes it")
    (y0, z0), (y1, z1) = rail[k], rail[k + 1]
    a = (y0 + 0.6 * (y1 - y0), z0 + 0.6 * (z1 - z0) + 1e-3)
    b = (y0 + 0.3 * (y1 - y0), z0 + 0.3 * (z1 - z0) - 1e-3)
    add("rail_zigzag", "rail", rail[:k + 1] + [a, b] + rail[k + 1:], note="zig-zag of two ~180 deg turns after point 41")
    # a 45 degree corner on the field side: straight legs of 4 mm sampled at 0.5 mm
    yc, zc = 20.0, 12.0
    leg1 = [(yc - 4.0 + 0.5 * i, zc) for i in range(8)]
    leg2 = [(yc + 0.5 * i * math.cos(math.radians(45)), zc + 0.5 * i * math.sin(math.radians(45))) for i in range(9)]
    keep_lo = [p for p in rail if p[0] < yc - 4.5]
    keep_hi = [p for p in rail if p[0] > leg2[-1][0] + 0.5 and p[1] > leg2[-1][1]]
    add("rail_kink", "rail", keep_lo + leg1 + leg2 + keep_hi, note="45 deg corner at y=20 (node 86) is a kink; the joins with the coarse rail add kinks too")
    # a 70 degree turn followed by a 20 degree turn 0.5 mm further: large angle (cos < 0.5) but no kink
    t1, t2 = math.radians(70), math.radians(90)
    legs = [(yc - 4.0 + 0.5 * i, zc) for i in range(9)]
    p1 = (legs[-1][0] + 0.5 * math.cos(t1), legs[-1][1] + 0.5 * math.sin(t1))
    legs2 = [(p1[0] + 0.5 * i * math.cos(t2), p1[1] + 0.5 * i * math.sin(t2)) for i in range(1, 9)]
    hi = [p for p in rail if p[0] > legs2[-1][0] + 0.5 and p[1] > legs2[-1][1]]
    add("rail_bigangle", "rail", keep_lo + legs + [p1] + legs2 + hi,
        note="70 and 20 deg turns at nodes 86-87: no kink there but large-angle arc length; the joins add kinks")
    add("rail_bound_y", "rail", rail, {"bound.y.min": -35.0, "bound.y.max": 25.0}, note="points outside y in [-35, 25] removed")
    add("rail_bound_z", "rail", rail, {"bound.z.min": 0.0, "bound.z.max": 30.0}, note="z clamped to [0, 30]")
    add("rail_shift", "rail", rail, {"shift.y": 1.5, "shift.z": -0.25}, note="shift.y = 1.5, shift.z = -0.25")
    add("rail_units_m", "rail", [(y / 1000.0, z / 1000.0) for y, z in rail], {"units.len.f": 1.0},
        note="coordinates in m, units.len.f = 1")
    add("wheel_autoinv", "wheel", wheel, {"mirror.y": 1}, drop=("inversion",), note="no inversion key: automatic inversion")
    add("wheel_inv0", "wheel", wheel, {"mirror.y": 1, "inversion": 0}, note="inversion = 0 although reversed: order error")
    add("rail_mirror_opt", "rail", rail, opts={"iparam": [-1, 2, 1]}, note="mirrory = 1 in the call: y negated, order error")
    add("rail_scale2", "rail", rail, opts={"rparam": [2.0, 0.0]}, note="sclfac = 2")
    add("rail_scale_small", "rail", rail, opts={"rparam": [1e-4, 0.0]}, note="sclfac <= 5e-4: unit convention used")
    add("err_noend", "rail", rail, end=False, note="no spline.end")
    add("err_type", "rail", rail, note="header type 1 in a .prr file")
    with open(os.path.join(pdir, "err_type.prr")) as fh:
        txt = fh.read().replace("type          =  0", "type          =  1")
    with open(os.path.join(pdir, "err_type.prr"), "w") as fh:
        fh.write(txt)
    add("err_rotate", "rail", rail, {"rotate": 0.01}, note="rotate != 0 is not supported")
    add("err_short", "rail", [p for p in rail if -1.5 <= p[0] <= 1.5], note="arc length below 5 mm")
    add("rail_comment_end", "rail", rail, before={10: "! spline.end inside a comment-only line"},
        note="comment-only line with spline.end among the points: skipped, reading continues")
    add("rail_trailing_end", "rail", rail, trailing={30: "   ! spline.end"},
        note="data line 31 carries a trailing comment with spline.end: reading stops after it")
    bow = list(rail)
    bow[60], bow[64] = bow[64], bow[60]
    add("err_bowtie", "rail", bow, note="points 61 and 65 swapped: self-intersection")
    return cases


def run_case(rail: str, wheel: str, kind: str, opts: dict, samplings) -> dict:
    case = dict(mode="profile", rail=rail, wheel=wheel, samplings=samplings)
    if "iparam" in opts:
        case[f"{kind}_iparam"] = opts["iparam"]
    if "rparam" in opts:
        case[f"{kind}_rparam"] = opts["rparam"]
    return run_isolated(case)[kind]


def main() -> None:
    ap = argparse.ArgumentParser()
    ap.add_argument("--out-dir", default=os.path.join(ROOT, "tests", "data", "wr_profile"))
    args = ap.parse_args()
    pdir = os.path.join(args.out_dir, "profiles")
    os.makedirs(pdir, exist_ok=True)
    # byte-for-byte copies of the upstream MBench files (Apache-2.0), so that the tests need no CONTACT checkout
    for src, dst in ((MB_RAIL, "MBench_UIC60_v3.prr"), (MB_WHEEL, "MBench_S1002_v3.prw")):
        shutil.copyfile(src, os.path.join(pdir, dst))
    jobs = [dict(name="mbench_uic60", kind="rail", file="profiles/MBench_UIC60_v3.prr",
                 path=os.path.join(pdir, "MBench_UIC60_v3.prr"), opts={},
                 note="CONTACT/examples/MBench_UIC60_v3.prr as distributed", samplings=[[-1, 1.0], [2, 1.0], [1, 0.5]]),
            dict(name="mbench_s1002", kind="wheel", file="profiles/MBench_S1002_v3.prw",
                 path=os.path.join(pdir, "MBench_S1002_v3.prw"), opts={},
                 note="CONTACT/examples/MBench_S1002_v3.prw as distributed", samplings=[[-1, 1.0], [2, 1.0], [1, 0.5]])]
    inner = {"rail_coarse", "wheel_coarse", "rail_kink", "rail_bigangle"}
    for c in synthetic_cases(pdir):
        # nodes for every case; two samples per segment only where the spline between nodes matters
        c["samplings"] = [[-1, 1.0], [2, 1.0]] if c["name"] in inner else [[-1, 1.0]]
        jobs.append(c)
    crow, srow, grow = [], [], []
    for c in jobs:
        rail = c["path"] if c["kind"] == "rail" else MB_RAIL
        wheel = c["path"] if c["kind"] == "wheel" else MB_WHEEL
        r = run_case(rail, wheel, c["kind"], c["opts"], c["samplings"])
        code, ierr = int(r["ierror"][0]), int(r["ierror"][1])
        nn = r["samplings"][0]["n"] if code == 0 else 0
        ip = c["opts"].get("iparam", [-1, 2, 0])
        rp = c["opts"].get("rparam", [1.0, 0.0])
        crow.append([c["name"], c["kind"], c["file"], " ".join(str(v) for v in ip), " ".join(fmt(v) for v in rp),
                     str(code), str(ierr), str(nn), c["note"]])
        if code == 0:
            for smp in r["samplings"]:
                for i in range(smp["n"]):
                    srow.append([c["name"], str(smp["isampl"]), fmt(smp["ds_out"]), str(i), fmt(smp["s"][i]),
                                 fmt(smp["y"][i]), fmt(smp["z"][i]), fmt(smp["angle"][i])])
            if c["kind"] == "rail":
                grow.append([c["name"]] + [fmt(v) for v in r["gauge"]])
        print(f"{c['name']:18} {c['kind']:5} code {code:3d} ierror {ierr:4d} nodes {nn:4d}  {c['note']}", flush=True)
    stamp = (f"# generator: tools/fortran_ref/gen_profile_golden.py\n# fortran: CONTACT {library_identity()}\n"
             "# library API via python_intfc (tools/fortran_ref/cntc_module1.py, mode profile), one process per case;\n"
             "# cntc_setProfileInputFname then cntc_getProfileValues without calculate; units mm (CNTC_un_cntc)\n"
             f"# date: {datetime.date.today().isoformat()}\n")
    files = {
        "cases.csv": ("# code, ierror: itask -1 values (code 0 = loaded, else -32 with the profile error in ierror);\n"
                      "# nodes: points after processing; file paths relative to this directory\n"
                      "case,kind,file,iparam,rparam,code,ierror,nodes,note", crow),
        "samples.csv": ("# isampl -1: nodes; 2: two samples per segment; 1: spacing ds_out; angle = atan2(dz/ds, dy/ds)\n"
                        "case,isampl,ds_out,i,s,y,z,angle", srow),
        "gauge.csv": ("# itask 3 for rails, right side: v1 ygauge0, v2 ygauge1, v3 sgn*(G/2-ygauge0)+dy, v4 dz-zmin,\n"
                      "# v5 zgauge1, v6 gauge_height+zmin (order as in contact_addon.f90:4654); G = 1435, gauge_height = 14\n"
                      "case,v1,v2,v3,v4,v5,v6", grow),
    }
    for name, (head, rows) in files.items():
        with open(os.path.join(args.out_dir, name), "w") as fh:
            fh.write(stamp + head + "\n")
            for row in rows:
                fh.write(",".join(x.replace(",", ";") for x in row) + "\n")
    print("written to", args.out_dir)


if __name__ == "__main__":
    main()
