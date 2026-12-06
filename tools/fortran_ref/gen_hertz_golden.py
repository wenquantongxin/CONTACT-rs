#!/usr/bin/env python3
"""Generate golden data for the Hertz-3D kernel (tests/data/hertz3d/).

Each case is run through the local CONTACT build (ctypes, see contact_ref.py)
and through the mpmath oracle (tools/oracle/hertz_oracle.py). Floats are
written with repr(), which round-trips exactly in Rust's f64::from_str.

Usage (from the repository root):
  LD_LIBRARY_PATH=$HOME/anaconda3/envs/contact-oneapi/lib \
    python3 -I tools/fortran_ref/gen_hertz_golden.py [--report DIR] [--out-dir DIR]

Regenerating into --out-dir and diffing against tests/data/hertz3d (ignoring
the "# date:" line) checks that the committed data are reproducible.
"""
from __future__ import annotations

import argparse
import ctypes
import datetime
import json
import math
import os
import sys

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.dirname(os.path.dirname(HERE))
sys.path.insert(0, HERE)
sys.path.insert(0, os.path.join(ROOT, "tools", "oracle"))

import mpmath as mp  # noqa: E402

import hertz_oracle as orc  # noqa: E402
from contact_ref import ContactHertz, run_isolated  # noqa: E402

OUT_DIR = os.path.join(ROOT, "tests", "data", "hertz3d")
EPS_HZSOL = float(ctypes.c_float(1e-9).value)  # m_hertz.f90:43, default-real literal
E_STAR = 82000.0 / (1.0 - 0.28)                # G = 82000 N/mm^2, nu = 0.28 (fastsim.inp)
KEYS = orc.OUT_KEYS
LIB_ID = "unknown"  # set in main() from the loaded library itself


def library_identity(path: str) -> str:
    """Describe the Fortran library by what it contains (version banner, compiler
    string), not by a hash (NO SHA convention)."""
    import re

    with open(path, "rb") as fh:
        blob = fh.read()
    banner = re.search(rb"Version: [^\x00$]*\$Revision: \d+ \$, \$Date:: [0-9-]+", blob)
    compiler = re.search(rb"Intel\(R\) Fortran [0-9][0-9.\-]*", blob)
    parts = [banner.group().decode(errors="replace") if banner else "version banner not found"]
    parts.append(compiler.group().decode(errors="replace") if compiler else "compiler string not embedded")
    return f"{os.path.basename(path)}: " + "; ".join(parts)


def f(x) -> str:
    return repr(float(x))


def finite_json(obj):
    """Replace non-finite floats so the diagnostic report is strict JSON."""
    if isinstance(obj, float) and not math.isfinite(obj):
        return repr(obj)
    if isinstance(obj, dict):
        return {k: finite_json(v) for k, v in obj.items()}
    if isinstance(obj, (list, tuple)):
        return [finite_json(v) for v in obj]
    return obj


def header(fh, title: str, columns: list[str]) -> None:
    fh.write(f"# {title}\n")
    fh.write("# generator: tools/fortran_ref/gen_hertz_golden.py\n")
    fh.write(f"# fortran: CONTACT {LIB_ID}; loaded via ctypes\n")
    fh.write(f"# oracle: tools/oracle/hertz_oracle.py, mpmath {mp.__version__}, dps={mp.mp.dps}\n")
    fh.write(f"# date: {datetime.date.today().isoformat()}\n")
    fh.write(",".join(columns) + "\n")


# --------------------------------------------------------------------------- H0
def elliptic_points() -> list[tuple[str, float]]:
    pts: list[tuple[str, float]] = [("mc_one", 1.0), ("mc_zero", 0.0)]
    for m in (0.01, 0.1, 0.2, 0.3, 0.4, 0.5, 0.6, 0.7, 0.8, 0.85, 0.9):
        mc = 1.0 - m
        pts += [(f"m_edge_{m}_lo", math.nextafter(mc, 0.0)), (f"m_edge_{m}", mc),
                (f"m_edge_{m}_hi", math.nextafter(mc, 1.0))]
    for mc in (0.1, 0.01, 1.11e-16, 1.11e-32):
        pts += [(f"mc_edge_{mc}_lo", math.nextafter(mc, 0.0)), (f"mc_edge_{mc}", mc),
                (f"mc_edge_{mc}_hi", math.nextafter(mc, 1.0))]
    pts += [("mc_1m2^-53", 1.0 - 2.0 ** -53), ("mc_1m2^-52", 1.0 - 2.0 ** -52)]
    for i in range(61):
        pts.append((f"log_{i}", 10.0 ** (-35.0 + 35.0 * i / 60.0)))
    for i in range(40):
        pts.append((f"lin_{i}", 1.0 - (i + 0.5) / 40.0))
    return pts


def oracle_bd(mc: float) -> tuple[float, float]:
    """Oracle with the specified Fortran-compatible guards (spec 4)."""
    if 1.0 - mc < 1.11e-16:
        return float(mp.pi / 4), float(mp.pi / 4)
    b, d = orc.bd(max(mc, 1.11e-32))
    return float(b), float(d)


def gen_elliptic(h: ContactHertz, rep: dict) -> None:
    rows = []
    worst = {"B": 0.0, "D": 0.0}
    for cid, mc in elliptic_points():
        bf, df = h.ellip_bd(mc)
        bo, do = oracle_bd(mc)
        for key, a, b in (("B", bf, bo), ("D", df, do)):
            worst[key] = max(worst[key], abs(a - b) / (math.ulp(b) if b else 1.0))
        rows.append([cid, f(mc), f(bf), f(df), f(bo), f(do)])
    with open(os.path.join(OUT_DIR, "elliptic_bd.csv"), "w") as fh:
        header(fh, "associate complete elliptic integrals B(m), D(m) at complementary parameter mc",
               ["case", "mc", "fortran_b", "fortran_d", "oracle_b", "oracle_d"])
        for r in rows:
            fh.write(",".join(r) + "\n")
    rep["elliptic_fortran_vs_oracle_max_ulp"] = worst
    rep["elliptic_points"] = len(rows)

    rows = []
    for k in (0.0, 2.0 ** -30, 2.0 ** -27, 1.125 * 2.0 ** -27, 1e-8, 1e-6, 1e-4, 0.01, 0.1, 0.3, 0.5,
              0.7, math.sqrt(3.0) / 2.0, 0.9, 0.99, 0.999, 1 - 1e-6, 1 - 1e-9, 1 - 2.0 ** -17,
              1 - 2.0 ** -20, 1 - 2.0 ** -30, 1.0):
        ef, kf, eef = h.eli(k)
        mc = 1.0 - k * k
        bo, do = oracle_bd(mc)
        bm, dm = mp.mpf(bo), mp.mpf(do)
        # oracle from exact (B, D) at the same double mc
        if 1.0 - mc < 1.11e-16:
            bx, dx = mp.pi / 4, mp.pi / 4
        else:
            bx, dx = orc.bd(max(mc, 1.11e-32))
        eli_o = (mp.mpf(mc) * dx) / bx
        rows.append([f(k), f(ef), f(kf), f(eef), f(eli_o), f(bx + dx), f(bx + mp.mpf(mc) * dx)])
        del bm, dm
    with open(os.path.join(OUT_DIR, "eli.csv"), "w") as fh:
        header(fh, "eli(k) = mc*D/B as computed by the compiled Fortran (source writes (E-B)/B, "
                   "see spec addendum v1.1), K = B+D, E = B+mc*D, mc = 1-k*k (double)",
               ["k", "fortran_eli", "fortran_k", "fortran_e", "oracle_eli", "oracle_k", "oracle_e"])
        for r in rows:
            fh.write(",".join(r) + "\n")


# --------------------------------------------------------------------- H1..H6
def case_list(h: ContactHertz) -> list[dict]:
    c: list[dict] = []

    def add(cid, group, ipotcn, norm, eps=EPS_HZSOL, e_star=E_STAR, **kw):
        c.append(dict(id=cid, group=group, ipotcn=ipotcn, norm=norm, eps=eps, e_star=e_star,
                      a1=kw.get("a1", 0.0), b1=kw.get("b1", 0.0), aa=kw.get("aa", 0.0),
                      bb=kw.get("bb", 0.0), pen=kw.get("pen", 0.0), fn=kw.get("fn", 0.0)))

    a = 1.0 / 920.0
    add("H1a", "circle", -1, 1, a1=a, b1=a, fn=1e4)
    pen_h1a = h.hzcalc3d(E_STAR, EPS_HZSOL, -1, 1, a1=a, b1=a, fntrue=1e4)["pen"]
    add("H1b", "circle", -1, 0, a1=a, b1=a, pen=pen_h1a)
    add("H1c", "circle", -3, 1, aa=3.0, bb=3.0, fn=1e4)
    add("H1d", "circle", -3, 0, aa=3.0, bb=3.0, pen=0.02)

    add("H2a", "anchor", -3, 1, aa=8.0, bb=4.0, fn=82000.0)
    r = h.hzcalc3d(E_STAR, EPS_HZSOL, -3, 1, aa=8.0, bb=4.0, fntrue=82000.0)
    add("H2b", "anchor", -3, 0, aa=8.0, bb=4.0, pen=r["pen"])
    add("H2c", "anchor", -1, 1, a1=r["a1"], b1=r["b1"], fn=82000.0)
    wa, wb = 1.0 / (2 * 460.0), 1.0 / (2 * 300.0)
    add("H2e", "anchor", -1, 1, a1=wa, b1=wb, fn=1e5)
    add("H2f", "anchor", -1, 1, eps=1e-5, a1=wa, b1=wb, fn=1e5)

    re = h.hzcalc3d(E_STAR, EPS_HZSOL, -1, 1, a1=wa, b1=wb, fntrue=1e5)
    add("H3a_swap", "relation", -1, 1, a1=wb, b1=wa, fn=1e5)
    add("H3b_load8", "relation", -1, 1, a1=wa, b1=wb, fn=8e5)
    add("H3c_n0", "relation", -1, 0, a1=wa, b1=wb, pen=re["pen"])
    add("H3d_units", "relation", -1, 1, e_star=E_STAR * 1e6, a1=wa * 1e3, b1=wb * 1e3, fn=1e5)
    add("H3e_swap3", "relation", -3, 1, aa=4.0, bb=8.0, fn=82000.0)
    add("H3f_scale3", "relation", -3, 1, aa=16.0, bb=8.0, fn=656000.0)
    add("H3g_branch", "relation", -3, 1, aa=re["aa"], bb=re["bb"], fn=1e5)

    for d in (1e-2, 1e-4, 1e-6, 1e-8, 1e-10, 1e-12, 1e-14, -1e-2, -1e-8, -1e-14):
        add(f"H5_curv_{d:g}", "near_circle", -1, 1, a1=a, b1=a * (1.0 + d), fn=1e4)
    for d in (1e-4, 1e-8, 1e-12):
        add(f"H5_semi_{d:g}", "near_circle", -3, 1, aa=3.0 * (1.0 + d), bb=3.0, fn=1e4)

    for eps, tag in ((EPS_HZSOL, "hzsol"), (1e-6, "snorm"), (1e-5, "wr")):
        for y in (1e-1, 1e-2, 1e-3, 1e-4, 1e-6, 1e-8):
            add(f"H6_{tag}_{y:g}", "flat", -1, 1, eps=eps, a1=y * 0.01, b1=0.01, fn=1e4)
    for y in (1e-2, 1e-6):
        add(f"H6_swap_{y:g}", "flat", -1, 1, a1=0.01, b1=y * 0.01, fn=1e4)
    add("H6_n0_1e-3", "flat", -1, 0, a1=1e-5, b1=0.01, pen=0.01)
    for ratio in (10.0, 100.0, 1e3, 1e4):
        add(f"H6_semi_{ratio:g}", "flat", -3, 1, aa=ratio, bb=1.0, fn=1e4)
    add("H6_semi_swap_1e3", "flat", -3, 1, aa=1.0, bb=1e3, fn=1e4)
    return c


def load_of(case: dict) -> tuple[str, float]:
    return ("force", case["fn"]) if case["norm"] == 1 else ("pen", case["pen"])


def gen_cases(h: ContactHertz, rep: dict) -> None:
    cols = ["case", "group", "ipotcn", "norm", "e_star", "epshz", "a1_in", "b1_in", "aa_in", "bb_in",
            "pen_in", "fn_in"]
    cols += [f"f_{k}" for k in KEYS] + ["f_x", "f_decisions"]
    cols += [f"t_{k}" for k in KEYS] + [f"band_{k}" for k in KEYS] + [f"a_{k}" for k in KEYS]
    worst_arith: dict[str, float] = {}
    worst_truth: dict[str, float] = {}
    rows = []
    for c in case_list(h):
        fo = h.hzcalc3d(c["e_star"], c["eps"], c["ipotcn"], c["norm"], a1=c["a1"], b1=c["b1"],
                        aa=c["aa"], bb=c["bb"], pen=c["pen"], fntrue=c["fn"])
        x, dec = "", ""
        if c["ipotcn"] == -1:
            a1, b1 = c["a1"], c["b1"]
            y = b1 / a1 if b1 <= a1 else a1 / b1
            rp = h.bisec_replay(y, c["eps"])
            x, dec = f(rp["x"]), "".join("1" if d else "0" for d in rp["decisions"])
            arith = orc.at_double_intermediates(c["e_star"], -1, load_of(c), a1=a1, b1=b1, x=rp["x"])
        else:
            arith = orc.at_double_intermediates(c["e_star"], -3, load_of(c), aa=c["aa"], bb=c["bb"])
        tr = orc.truth(c["e_star"], c["ipotcn"], load_of(c), a1=c["a1"], b1=c["b1"], aa=c["aa"], bb=c["bb"])
        bd = orc.band(c["e_star"], c["ipotcn"], load_of(c), c["eps"], a1=c["a1"], b1=c["b1"],
                      aa=c["aa"], bb=c["bb"])
        for k in KEYS:
            ref = float(arith[k])
            if ref != 0.0 and math.isfinite(ref):
                u = abs(fo[k] - ref) / math.ulp(ref)
                worst_arith[k] = max(worst_arith.get(k, 0.0), u)
            tv = float(tr[k])
            if tv != 0.0:
                rel = abs(fo[k] - tv) / abs(tv)
                allowed = float(bd[k]) + 16 * 2.0 ** -52
                worst_truth[k] = max(worst_truth.get(k, 0.0), rel / allowed)
        row = [c["id"], c["group"], str(c["ipotcn"]), str(c["norm"]), f(c["e_star"]), f(c["eps"]),
               f(c["a1"]), f(c["b1"]), f(c["aa"]), f(c["bb"]), f(c["pen"]), f(c["fn"])]
        row += [f(fo[k]) for k in KEYS] + [x, dec]
        row += [f(tr[k]) for k in KEYS] + [f(bd[k]) for k in KEYS] + [f(arith[k]) for k in KEYS]
        rows.append(row)
    with open(os.path.join(OUT_DIR, "cases.csv"), "w") as fh:
        header(fh, "hzcalc3d cases H1-H6 (f_* Fortran outputs, t_* exact truth for the exact inputs, "
                   "band_* relative spread of t_* under bisection step and mc rounding, a_* exact "
                   "formulas at the Fortran double intermediates: bisection x or fl(1-fl(k*k)))", cols)
        for r in rows:
            fh.write(",".join(r) + "\n")
    rep["cases"] = len(rows)
    rep["fortran_vs_arith_oracle_max_ulp"] = worst_arith
    rep["fortran_vs_truth_max_ratio_to_band_plus_16eps"] = worst_truth


# ------------------------------------------------------------------- -2 path
def elliptic_to_curv(h: ContactHertz, e_star, epshz, a1, aob, norm, pen, fn) -> dict:
    """Python replica of elliptic_to_curv (m_hertz.f90:96-214) on top of Fortran hzcalc3d."""
    epsaob = 10.0 * epshz

    def hz(b1):
        return h.hzcalc3d(e_star, epshz, -1, norm, a1=a1, b1=b1, pen=pen, fntrue=fn)

    it = 0
    b1 = a1
    r = hz(b1)
    if r["aa"] < 1e-20 and r["bb"] < 1e-20:
        return dict(r, b1=b1, iterations=it)
    if r["aa"] / r["bb"] > aob:
        b1high, aobhigh = b1, r["aa"] / r["bb"]
        while it <= 100 and r["aa"] / r["bb"] > aob:
            it += 1
            b1high, aobhigh = b1, r["aa"] / r["bb"]
            b1 = b1 * 0.5
            r = hz(b1)
        b1low, aoblow = b1, r["aa"] / r["bb"]
    else:
        b1low, aoblow = b1, r["aa"] / r["bb"]
        while it <= 100 and r["aa"] / r["bb"] < aob:
            it += 1
            b1low, aoblow = b1, r["aa"] / r["bb"]
            b1 = b1 * 2.0
            r = hz(b1)
        b1high, aobhigh = b1, r["aa"] / r["bb"]
    while it <= 100 and abs(r["aa"] / r["bb"] - aob) > epsaob * aob:
        it += 1
        daob = aob - aoblow
        rico = (aobhigh - aoblow) / (b1high - b1low)
        b1 = b1low + daob / rico
        r = hz(b1)
        if r["aa"] / r["bb"] > aob:
            b1high, aobhigh = b1, r["aa"] / r["bb"]
        else:
            b1low, aoblow = b1, r["aa"] / r["bb"]
    return dict(r, b1=b1, iterations=it)


def gen_aspect(h: ContactHertz, rep: dict) -> None:
    cases = [("A1_tractcurv", 0.0008, 0.5, 1, 0.0, 106700.0), ("A2", 0.0008, 2.0, 1, 0.0, 106700.0),
             ("A3_circle", 0.002963, 1.0, 1, 0.0, 1e4), ("A4", 0.001, 0.1, 1, 0.0, 1e4),
             ("A5_n0", 0.001, 10.0, 0, 0.05, 0.0)]
    cols = ["case", "e_star", "epshz", "a1", "aob", "norm", "pen_in", "fn_in", "f_b1", "f_aa", "f_bb",
            "f_pen", "f_fn", "f_cp", "f_rho", "f_iterations"]
    rows = []
    for cid, a1, aob, norm, pen, fn in cases:
        r = elliptic_to_curv(h, E_STAR, EPS_HZSOL, a1, aob, norm, pen, fn)
        rows.append([cid, f(E_STAR), f(EPS_HZSOL), f(a1), f(aob), str(norm), f(pen), f(fn), f(r["b1"]),
                     f(r["aa"]), f(r["bb"]), f(r["pen"]), f(r["fn"]), f(r["cp"]), f(r["rho"]),
                     str(r["iterations"])])
        if cid == "A1_tractcurv":
            rep["tractcurv_vs_ref_out"] = {"b1": r["b1"], "aa": r["aa"], "bb": r["bb"], "rho": r["rho"],
                                           "cp": r["cp"],
                                           "ref_out": "B1 0.2814E-03, AA 6.304, BB 12.61, RHO 1849., CP 8.915"}
    with open(os.path.join(OUT_DIR, "aspect_cases.csv"), "w") as fh:
        header(fh, "IPOTCN=-2 (elliptic_to_curv) via a Python replica of m_hertz.f90:96-214 calling "
                   "Fortran hzcalc3d", cols)
        for r in rows:
            fh.write(",".join(r) + "\n")


# ------------------------------------------------------------------------ H7
def gen_invalid(rep: dict, workdir: str) -> None:
    cases = [
        ("I1_a1_zero", dict(ipotcn=-1, ic_norm=1, a1=0.0, b1=1e-3, fntrue=1e4), "CurvatureTooSmall"),
        ("I2_a1_neg", dict(ipotcn=-1, ic_norm=1, a1=-1e-3, b1=1e-3, fntrue=1e4), "CurvatureTooSmall"),
        ("I3_both_neg", dict(ipotcn=-1, ic_norm=1, a1=-1e-3, b1=-2e-3, fntrue=1e4), "CurvatureTooSmall"),
        ("I4_force_neg", dict(ipotcn=-1, ic_norm=1, a1=1e-3, b1=1e-3, fntrue=-1.0), "NegativeForce"),
        ("I5_pen_neg_curv", dict(ipotcn=-1, ic_norm=0, a1=1e-3, b1=1e-3, pen=-0.01), "Ok_zero"),
        ("I6_force_zero", dict(ipotcn=-1, ic_norm=1, a1=1e-3, b1=1e-3, fntrue=0.0), "Ok_zero"),
        ("I7_pen_tiny_semi", dict(ipotcn=-3, ic_norm=0, aa=8.0, bb=4.0, pen=1e-12), "Ok_clamped"),
        ("I8_pen_zero_semi", dict(ipotcn=-3, ic_norm=0, aa=8.0, bb=4.0, pen=0.0), "NonPositivePenetration"),
        ("I9_force_zero_semi", dict(ipotcn=-3, ic_norm=1, aa=8.0, bb=4.0, fntrue=0.0), "NonPositiveForce"),
        ("I10_aa_zero", dict(ipotcn=-3, ic_norm=1, aa=0.0, bb=4.0, fntrue=1e4), "NonPositiveSemiAxis"),
        ("I11_eps_ge1", dict(ipotcn=-1, ic_norm=1, a1=1e-3, b1=2e-3, fntrue=1e4, epshz=1.5), "InvalidTolerance"),
        ("I12_estar_zero", dict(ipotcn=-1, ic_norm=1, a1=1e-3, b1=2e-3, fntrue=1e4, e_star=0.0),
         "NonPositiveModulus"),
    ]
    cols = ["case", "ipotcn", "norm", "e_star", "epshz", "a1", "b1", "aa", "bb", "pen", "fn",
            "fortran_behavior", "expected_rust"]
    rows, detail = [], {}
    for cid, call, expect in cases:
        full = dict(e_star=E_STAR, epshz=EPS_HZSOL, a1=0.0, b1=0.0, aa=0.0, bb=0.0, pen=0.0, fntrue=0.0)
        full.update(call)
        res = run_isolated(full, cwd=workdir)
        out = {k: float(v) for k, v in (res["result"] or {}).items()}
        if res["result"] is None:
            behavior = "stop" if "Internal error" in res["stdout"] else f"exit{res['exit']}"
        elif any(math.isnan(v) for v in out.values()):
            behavior = "nan"
        elif any(math.isinf(v) for v in out.values()):
            behavior = "inf"
        elif "ERROR" in res["stdout"]:
            behavior = "message_continue"
        else:
            behavior = "ok"
        detail[cid] = {"behavior": behavior, "outputs": out, "stdout": res["stdout"][-400:]}
        rows.append([cid, str(full["ipotcn"]), str(full["ic_norm"]), f(full["e_star"]), f(full["epshz"]),
                     f(full["a1"]), f(full["b1"]), f(full["aa"]), f(full["bb"]), f(full["pen"]),
                     f(full["fntrue"]), behavior, expect])
    with open(os.path.join(OUT_DIR, "invalid_cases.csv"), "w") as fh:
        header(fh, "H7 invalid/degenerate inputs: Fortran behaviour class and the Rust contract (spec 5)", cols)
        for r in rows:
            fh.write(",".join(r) + "\n")
    rep["invalid"] = detail


def main() -> None:
    global OUT_DIR
    ap = argparse.ArgumentParser()
    ap.add_argument("--report", default="/media/yaoyao/新加卷/TeamProjects/mk/contact_Assist/runs/hertz3d_golden")
    ap.add_argument("--out-dir", default=OUT_DIR,
                    help="where to write the CSV files (default: tests/data/hertz3d in the repository)")
    args = ap.parse_args()
    OUT_DIR = args.out_dir
    os.makedirs(OUT_DIR, exist_ok=True)
    os.makedirs(args.report, exist_ok=True)
    global LIB_ID
    h = ContactHertz()
    LIB_ID = library_identity(h.path)
    rep: dict = {"library": h.path, "library_identity": LIB_ID, "eps_hzsol": EPS_HZSOL, "e_star": E_STAR}
    gen_elliptic(h, rep)
    gen_cases(h, rep)
    gen_aspect(h, rep)
    gen_invalid(rep, args.report)
    with open(os.path.join(args.report, "report.json"), "w") as fh:
        json.dump(finite_json(rep), fh, indent=2, default=str, allow_nan=False)
    print(json.dumps({k: v for k, v in rep.items() if k != "invalid"}, indent=2, default=str))
    print({k: v["behavior"] for k, v in rep["invalid"].items()})


if __name__ == "__main__":
    main()
