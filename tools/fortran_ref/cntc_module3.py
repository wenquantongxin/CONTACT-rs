#!/usr/bin/env python3
"""Run module-3 (basic contact) problems through CONTACT's library API at full precision.

The upstream Python interface CONTACT/python_intfc (Apache-2.0) is used read-only. Run Python
with -B so that no __pycache__ is written into the Fortran repository, and with LD_LIBRARY_PATH
pointing at the Intel Fortran runtime. The library keeps module-level state and writes its log
files into the working directory, so each case runs in a separate child process in a scratch
directory (run_isolated).

A case is a dict:
  mx, my, xc1, yc1, dx, dy   explicit grid (ipotcn=3: centre of element (1,1) + spacings)
  h                          undeformed distance per element, list of mx*my values, x fastest
  hertz                      instead of the explicit grid and h: (ipotcn, params) for cntc_setHertzContact,
                             ipotcn -1 [mx, my, a1, b1, scale], -2 [mx, my, a1, aob, scale],
                             -3 [mx, my, aa, bb, scale]
  g, nu                      shear modulus and Poisson ratio of both bodies (K = 0), or
  g1, g2, nu1, nu2           per-body values (dissimilar materials, K != 0)
  fstat, fkin                Coulomb friction (L=0)
  norm, fn / pen             N-digit (1: force, 0: penetration)
  tang                       T-digit (1 shift, 2 transient rolling, 3 steady rolling)
  force                      F-digit (0: creepages / shifts prescribed)
  cksi, ceta, cphi           shifts [mm, mm, rad] (T=1) or creepages (T=2,3)
  veloc                      rolling velocity [mm/s] (T=2,3)
  g_digit, maxgs, maxin, maxnr, maxout, eps   solver flags; with g_digit 2 or 3 also omegah, omegas,
                             with g_digit 5 also gd = [kdowfb, fdecay, betath, d_ifc, d_lin, d_cns, d_slp, pow_s]
  flow                       O-digit for the log (0: quiet; 6: per-iteration history of NormCG/TangCG).
                             The flow level only selects log output; the result must not depend on it.

The result dict holds the forces, the penetration, the fields h, mu, pn, px, py, sx, sy, wx, wy
(x fastest), the element division eldiv (0 exterior, 1 adhesion, 2 slip, 3 plastic), the maximum
pressure pmax and traction ptmax, the contact, adhesion and slip areas, the grid as the library
returns it (cntc_getPotContact: mx, my, xc1, yc1, dx, dy), with "hertz" also the 10 values of
cntc_getHertzContact (a1, b1, aa, bb, rho, cp, scale, bneg, bpos, aob), the combined
material constants ga, nu, ak as the library computed them, t_calc (wall-clock seconds of the
calculate call alone, single-threaded MKL), and with flow > 0 the log text.
parse_log() extracts iteration counts and the per-iteration history from that text.
"""
from __future__ import annotations

import json
import os
import re
import subprocess
import sys
import tempfile


def _need(name: str, what: str) -> str:
    """取必需的环境变量，缺失时给出说明后退出。"""
    value = os.environ.get(name)
    if not value:
        raise SystemExit(f"请设置环境变量 {name}：{what}（见 docs/migration/README.md）")
    return value


CONTACT_DIR = _need("CONTACT_DIR", "Fortran CONTACT 仓库的本地检出")
RUNTIME = os.path.join(_need("ONEAPI_ENV", "提供 Intel 运行时库的 conda 环境"), "lib")


def _run_in_process(case: dict) -> dict:
    import numpy as np
    from ctypes import c_int

    sys.path.insert(0, CONTACT_DIR)
    import python_intfc as cntc  # noqa: E402

    wrk = os.getcwd()
    CNTC, _ifcver, ierror = cntc.initlibrary(wrk, wrk, "case", 0)
    if ierror:
        raise RuntimeError(f"initlibrary ierror={ierror}")
    cntc.setglobalflags(np.array([CNTC["if_idebug"]], dtype=c_int), np.array([0], dtype=c_int))
    iwhe, icp = 1, 1
    cntc.initialize(iwhe, 3, wrk, 0)
    names = ["if_units", "if_wrtinp", "ic_matfil", "ic_output", "ic_flow", "ic_norm", "ic_tang",
             "ic_pvtime", "ic_force"]
    vals = [CNTC["un_cntc"], 0, 0, 0, case.get("flow", 0), case["norm"], case["tang"], 2, case.get("force", 0)]
    cntc.setflags(iwhe, icp, np.array([CNTC[n] for n in names], dtype=c_int), np.array(vals, dtype=c_int))
    if "hertz" in case:
        # Hertzian geometry (cntc_setHertzContact): ipotcn -1 curvatures [mx, my, a1, b1, scale],
        # -2 ellipticity [mx, my, a1, aob, scale], -3 semi-axes [mx, my, aa, bb, scale]
        ipotcn, hparams = case["hertz"]
        cntc.sethertzcontact(iwhe, icp, ipotcn, [float(v) for v in hparams])
        mx, my = int(hparams[0]), int(hparams[1])
    else:
        mx, my = case["mx"], case["my"]
        cntc.setpotcontact(iwhe, icp, 3, [mx, my, case["xc1"], case["yc1"], case["dx"], case["dy"]])
        # Pass a flat array: python_intfc.cntc_setundeformeddistc takes nparam = len(prmudf), which is
        # only the row count for a (my, mx) array, so the library rejects the call and keeps its
        # default undeformed distance (upstream defect, LEDGER L-030).
        cntc.setundeformeddistc(iwhe, icp, 9, np.array(case["h"], dtype=float))
    if "g1" in case:
        mat = [case["nu1"], case["nu2"], case["g1"], case["g2"]]
    else:
        mat = [case["nu"], case["nu"], case["g"], case["g"]]
    cntc.setmaterialparameters(iwhe, icp, 0, mat)
    cntc.setfrictionmethod(iwhe, icp, 0, [case["fstat"], case["fkin"]])
    if case["tang"] in (2, 3):
        from python_intfc import setreferencevelocity  # type: ignore
        setreferencevelocity(iwhe, icp, case.get("veloc", 1.0))
        if "chi" in case:
            # rolling direction chi [rad] and step dq [mm]; SteadyGS forces dq = dx (check_roll_stepsize)
            from ctypes import c_double
            cntc.cntc_dll.cntc_setrollingstepsize(c_int(iwhe), c_int(icp), c_double(case["chi"]),
                                                  c_double(case.get("dq", case.get("dx", 1.0))))
    if case["norm"] == 1:
        cntc.setnormalforce(iwhe, icp, case["fn"])
    else:
        from python_intfc import setpenetration  # type: ignore
        setpenetration(iwhe, icp, case["pen"])
    cntc.setcreepages(iwhe, icp, case.get("cksi", 0.0), case.get("ceta", 0.0), case.get("cphi", 0.0))
    iparam = [case.get("maxgs", 999), case.get("maxin", 100), case.get("maxnr", 30), case.get("maxout", 1)]
    rparam = [case.get("eps", 1e-8)]
    if case.get("g_digit", 0) in (2, 3):
        # always ConvexGS (2) or SteadyGS (3) with given relaxation; inislp and omgslp only act for L = 2-4
        iparam.append(0)
        rparam += [case["omegah"], case["omegas"], 1.0]
    elif case.get("g_digit", 0) == 5:
        # GDsteady: gd = [kdowfb, fdecay, betath, d_ifc, d_lin, d_cns, d_slp, pow_s]
        iparam.append(int(case["gd"][0]))
        rparam += [float(v) for v in case["gd"][1:]]
    cntc.setsolverflags(iwhe, icp, case.get("g_digit", 0), iparam, rparam)
    import time
    t0 = time.perf_counter()
    ierr = cntc.calculate(iwhe, icp)
    out = {"ierror": int(ierr), "t_calc": time.perf_counter() - t0}
    gmx, gmy, xc1, yc1, gdx, gdy = cntc.getpotcontact(iwhe, icp)
    out["grid"] = [int(gmx), int(gmy), float(xc1), float(yc1), float(gdx), float(gdy)]
    if mx * my != int(gmx) * int(gmy):
        raise RuntimeError(f"grid size changed: {mx}x{my} -> {gmx}x{gmy}")
    if "hertz" in case:
        out["hertz_out"] = [float(v) for v in cntc.gethertzcontact(iwhe, icp)]
    fn, fx, fy, mz = cntc.getcontactforces(iwhe, icp)
    out.update(fn=float(fn), fx=float(fx), fy=float(fy), mz=float(mz))
    out["pen"] = float(cntc.getpenetration(iwhe, icp))
    # python_intfc.cntc_getfielddata uses attribute access on the magic-number dict and fails
    # (upstream defect, see LEDGER L-030); call the library function directly instead.
    from ctypes import POINTER, c_double
    for key in ("h", "mu", "pn", "px", "py", "sx", "sy", "wx", "wy"):
        val = np.zeros(mx * my, dtype=c_double)
        cntc.cntc_dll.cntc_getfielddata(c_int(iwhe), c_int(icp), c_int(CNTC["fld_" + key]), c_int(mx * my),
                                        val.ctypes.data_as(POINTER(c_double)))
        out[key] = [float(v) for v in val]
    out["eldiv"] = [int(v) for v in np.asarray(cntc.getelementdivision(iwhe, icp)).reshape(-1)]
    # maximum pressure and traction (cntc_getMaximumPressure, cntc_getMaximumTraction: max over all
    # elements of |pt|) and the contact, adhesion and slip areas
    from ctypes import byref
    pmax, ptmax = c_double(0.0), c_double(0.0)
    cntc.cntc_dll.cntc_getmaximumpressure(c_int(iwhe), c_int(icp), byref(pmax))
    cntc.cntc_dll.cntc_getmaximumtraction(c_int(iwhe), c_int(icp), byref(ptmax))
    carea, harea, sarea, _parea = cntc.getcontactpatchareas(iwhe, icp)
    out.update(pmax=float(pmax.value), ptmax=float(ptmax.value), carea=float(carea), harea=float(harea),
               sarea=float(sarea))
    # combined material constants as computed by the library (combin_mater); itask=2 layout:
    # gg1, gg2, ga, poiss1, poiss2, nu, ak (contact_addon.f90, cntc_getParameters)
    prm = np.zeros(30, dtype=c_double)
    cntc.cntc_dll.cntc_getparameters(c_int(iwhe), c_int(icp), c_int(2), c_int(30),
                                     prm.ctypes.data_as(POINTER(c_double)))
    out.update(ga=float(prm[2]), nu=float(prm[5]), ak=float(prm[6]))
    cntc.finalize(iwhe)
    cntc.closelibrary()
    logf = os.path.join(wrk, "case.out")
    if case.get("flow", 0) > 0 and os.path.exists(logf):
        with open(logf, errors="replace") as fh:
            out["log"] = fh.read()
    return out


_TANG_ITER = re.compile(r"^\s*(\d+), size A, S =\s*(\d+)\s+(\d+), \|dPt\(k\)\|, Eps\|Pt\|:\s*(\S+)\s+([^\s,]+)")
_NORM_ITER = re.compile(r"^\s*(\d+), size C, E =\s*(\d+)\s+(\d+), \|dPn\(k\)\|, Eps\|Pn\|:\s*(\S+)\s+(\S+)")
_TANG_OUTER = re.compile(r"^\s*(\d+), Tang: size of Adhes, Slip area :\s*(\d+)\s+(\d+)")
_NORM_SIZE = re.compile(r"^\s*(\d+), Norm: size of Contact, Exterior :\s*(\d+)\s+(\d+)")


def _num(s: str) -> float:
    # Fortran g11.3 output may drop the exponent letter ("0.123-100"); restore it.
    m = re.fullmatch(r"([-+]?\d*\.\d+)([-+]\d+)", s)
    return float(f"{m.group(1)}E{m.group(2)}") if m else float(s)


def parse_log(text: str) -> dict:
    """Iteration counts and per-iteration history from a flow>=6 log of one case.

    Returns normcg (list of NormCG iteration counts), tangcg, stdygs and cnvxgs (lists of TangCG, SteadyGS
    and ConvexGS iteration counts, one per call; the Gauss-Seidel solvers print no count when they diverge at
    maxgs), tang_outer (list of (nadh, nslip) at the start of each TANG iteration), tang_history (list
    of (itcg, nadh, nslip, dif, difid) over all TangCG calls in order; dif, difid with 3 significant
    digits), norm_history likewise for NormCG, norm_initial (contact and exterior counts of the set
    NormCG starts from, i.e. eldiv0's estimate for I=0), and fft_prec (whether TangCG reported the FFT-based
    preconditioner)."""
    res = {"normcg": [], "tangcg": [], "stdygs": [], "cnvxgs": [], "tang_outer": [], "tang_history": [], "norm_history": [],
           "norm_initial": None, "fft_prec": "TangCG(4): using FFT-based preconditioner" in text}
    for line in text.splitlines():
        m = _TANG_ITER.match(line)
        if m:
            res["tang_history"].append((int(m.group(1)), int(m.group(2)), int(m.group(3)),
                                        _num(m.group(4)), _num(m.group(5))))
            continue
        m = _NORM_ITER.match(line)
        if m:
            res["norm_history"].append((int(m.group(1)), int(m.group(2)), int(m.group(3)),
                                        _num(m.group(4)), _num(m.group(5))))
            continue
        m = _TANG_OUTER.match(line)
        if m:
            res["tang_outer"].append((int(m.group(2)), int(m.group(3))))
            continue
        m = _NORM_SIZE.match(line)
        if m:
            # the first such line is printed before NormCG: the contact set it starts from (eldiv0 for I=0)
            if res["norm_initial"] is None:
                res["norm_initial"] = (int(m.group(2)), int(m.group(3)))
            continue
        m = re.search(r"NormCG:\s*(\d+) iterations", line)
        if m:
            res["normcg"].append(int(m.group(1)))
        m = re.search(r"TangCG:\s*(\d+) iterations", line)
        if m:
            res["tangcg"].append(int(m.group(1)))
        m = re.search(r"StdyGS:\s*(\d+) iterations", line)
        if m:
            res["stdygs"].append(int(m.group(1)))
        m = re.search(r"CnvxGS:\s*(\d+) iterations", line)
        if m:
            res["cnvxgs"].append(int(m.group(1)))
    return res


def run_isolated(case: dict, timeout: float = 600.0) -> dict:
    """Run one case in a child process inside a fresh scratch directory."""
    env = dict(os.environ)
    env["LD_LIBRARY_PATH"] = RUNTIME
    env["OMP_NUM_THREADS"] = "1"
    env["MKL_NUM_THREADS"] = "1"
    with tempfile.TemporaryDirectory() as td:
        fin, fout = os.path.join(td, "case.json"), os.path.join(td, "result.json")
        with open(fin, "w") as fh:
            json.dump(case, fh)
        p = subprocess.run([sys.executable, "-I", "-B", os.path.abspath(__file__), "--child", fin, fout],
                           capture_output=True, text=True, timeout=timeout, env=env, cwd=td)
        if p.returncode != 0 or not os.path.exists(fout):
            raise RuntimeError(f"child failed rc={p.returncode}: {p.stdout[-500:]} {p.stderr[-500:]}")
        with open(fout) as fh:
            return json.load(fh)


if __name__ == "__main__":
    if len(sys.argv) == 4 and sys.argv[1] == "--child":
        with open(sys.argv[2]) as fh:
            res = _run_in_process(json.load(fh))
        with open(sys.argv[3], "w") as fh:
            json.dump(res, fh)
    else:
        print(__doc__)
