#!/usr/bin/env python3
"""Run module-1 (wheel-rail) cases through CONTACT's library API and extract every contact patch.

The setup follows the upstream library test CONTACT/src/test_mbench.f90 (Manchester benchmark
A-2.2, user guide section 5.7): CONTACT unit convention, T=3 steady rolling, P=2, D=2 planar
contact, C3=2 (the default), M=0, L=0 Coulomb friction, N=1 prescribed vertical force, F=0 creepages
from the wheelset kinematics. Each case runs in a separate child process in a scratch directory
(run_isolated), as in cntc_module3.py, so that no state carries over from one case to the next.

A case is a dict:
  side                       0 left wheel, 1 right wheel (C1 digit)
  s_ws, y_ws, z_ws, roll_ws, yaw_ws, pitch_ws   wheelset position [mm, rad] (E=2)
  vs, vy, vz, vroll, vyaw, vpitch                wheelset velocity [mm/s, rad/s]
  fz                         prescribed vertical force [N] (N=1)
  rail, wheel                profile file names (absolute paths)
  gg, nu, fstat, fkin        material (both bodies) and Coulomb friction
  dx, ds, a_sep, d_sep, d_comb, dqrel   discretisation and patch separation (ipotcn=-1)
  gauge_height, gauge_width, flback_dist, flback_pos, nom_radius   track and wheelset dimensions
  maxgs, maxin, maxnr, maxout, eps   solver flags (G=0)
  flow                       W-digit for the log (0 quiet)

The result dict holds ierror, the number of patches, the solved wheelset position (z), the
global forces, and per patch (list "patches"): the grid (mx, my, xc1, yc1, dx, dy), the
kinematics (cksi, ceta, cphi, veloc, chi, dq), the contact reference in potential-contact
coordinates (xcp_pot, ycp_pot; module 1 places the spin centre there for D=2,
m_wr_solvecp.f90:610-611), the penetration, the contact forces (fn, fx, fy, mz), the combined
material constants (ga, nu, ak), the fields h, mu, pn, px, py, sx, sy (x fastest) and eldiv.
"""
from __future__ import annotations

import json
import os
import subprocess
import sys
import tempfile

CONTACT_DIR = os.environ.get("CONTACT_DIR", "/home/yaoyao/Documents/myProjects/CONTACT")
RUNTIME = "/home/yaoyao/anaconda3/envs/contact-oneapi/lib"

DEFAULTS = dict(s_ws=0.0, z_ws=0.0, pitch_ws=0.0, vs=2000.0, vy=0.0, vz=0.0, vroll=0.0, vyaw=0.0,
                fz=10000.0, gg=82000.0, nu=0.28, fstat=0.3, fkin=0.3, dx=0.2, ds=0.2,
                a_sep=1.5707963267948966, d_sep=8.0, d_comb=4.0, dqrel=1.0, gauge_height=14.0,
                gauge_width=1435.0, flback_dist=1360.0, flback_pos=-70.0, nom_radius=460.0,
                maxgs=999, maxin=100, maxnr=30, maxout=1, eps=1e-5, flow=0)


def _run_in_process(case: dict) -> dict:
    import numpy as np
    from ctypes import POINTER, c_double, c_int

    sys.path.insert(0, CONTACT_DIR)
    import python_intfc as cntc  # noqa: E402

    c = dict(DEFAULTS, **case)
    wrk = os.getcwd()
    CNTC, _ifcver, ierror = cntc.initlibrary(wrk, wrk, "case", 0)
    if ierror:
        raise RuntimeError(f"initlibrary ierror={ierror}")
    cntc.setglobalflags(np.array([CNTC["if_idebug"]], dtype=c_int), np.array([0], dtype=c_int))
    iwhe, icp = 1, -1
    cntc.initialize(iwhe, 1, wrk, 0)
    names = ["if_units", "ic_config", "ic_tang", "ic_pvtime", "ic_discns", "if_wrtinp", "ic_matfil",
             "ic_output", "ic_flow", "ic_npomax"]
    vals = [CNTC["un_cntc"], c["side"], 3, 2, 2, 0, 0, 0, c["flow"], 20000]
    cntc.setflags(iwhe, icp, np.array([CNTC[n] for n in names], dtype=c_int), np.array(vals, dtype=c_int))
    cntc.setsolverflags(iwhe, icp, 0, [c["maxgs"], c["maxin"], c["maxnr"], c["maxout"]], [c["eps"]])
    cntc.setmaterialparameters(iwhe, icp, 0, [c["nu"], c["nu"], c["gg"], c["gg"]])
    cntc.setfrictionmethod(iwhe, icp, 0, [c["fstat"], c["fkin"]])
    cntc.setpotcontact(iwhe, icp, -1, [c["dx"], c["ds"], c["a_sep"], c["d_sep"], c["d_comb"]])
    cntc.cntc_dll.cntc_setrollingstepsize(c_int(iwhe), c_int(icp), c_double(0.0), c_double(c["dqrel"]))
    cntc.settrackdimensions(iwhe, 3, [c["gauge_height"], 0.0, c["gauge_width"], 0.0, 0.0, 0.0, 0.0, 0.0, 0.0,
                                      0.0, 0.0])
    # iparam = (itype, iside, mirrory) as in test_mbench.f90: type from the extension, both sides,
    # no mirroring; rparam = (scale, smoothing)
    cntc.setprofileinputfname(iwhe, c["rail"], [-1, 2, 0], [1.0, 0.0])
    cntc.setwheelsetdimensions(iwhe, 3, [c["flback_dist"], c["flback_pos"], c["nom_radius"]])
    cntc.setprofileinputfname(iwhe, c["wheel"], [-1, 2, 0], [1.0, 0.0])
    cntc.setwheelsetposition(iwhe, 2, [c["s_ws"], c["y_ws"], c["z_ws"], c["roll_ws"], c["yaw_ws"], c["pitch_ws"]])
    cntc.setwheelsetvelocity(iwhe, 2, [c["vs"], c["vy"], c["vz"], c["vroll"], c["vyaw"], c["vpitch"]])
    cntc.setverticalforce(iwhe, c["fz"])
    ierr = cntc.calculate(iwhe, icp)
    out = {"ierror": int(ierr)}
    npatch = int(cntc.getnumcontactpatches(iwhe))
    out["npatch"] = npatch
    out["ws_position"] = [float(v) for v in cntc.getwheelsetposition(iwhe)]
    out["global_forces"] = [float(v) for v in cntc.getglobalforces(iwhe, -1)]
    patches = []
    for jcp in range(1, npatch + 1):
        p: dict = {"icp": jcp}
        mx, my, xc1, yc1, dx, dy = cntc.getpotcontact(iwhe, jcp)
        mx, my = int(mx), int(my)
        p.update(mx=mx, my=my, xc1=float(xc1), yc1=float(yc1), dx=float(dx), dy=float(dy))
        cksi, ceta, cphi = cntc.getcreepages(iwhe, jcp)
        p.update(cksi=float(cksi), ceta=float(ceta), cphi=float(cphi))
        prm = np.zeros(8, dtype=c_double)
        cntc.cntc_dll.cntc_getparameters(c_int(iwhe), c_int(jcp), c_int(1), c_int(8),
                                         prm.ctypes.data_as(POINTER(c_double)))
        p.update(veloc=float(prm[0]), chi=float(prm[1]), dq=float(prm[2]), xcp_pot=float(prm[3]),
                 ycp_pot=float(prm[4]), zcp_pot=float(prm[5]), deltcp_pot=float(prm[6]))
        mat = np.zeros(7, dtype=c_double)
        cntc.cntc_dll.cntc_getparameters(c_int(iwhe), c_int(jcp), c_int(2), c_int(7),
                                         mat.ctypes.data_as(POINTER(c_double)))
        p.update(ga=float(mat[2]), nu=float(mat[5]), ak=float(mat[6]))
        p["pen"] = float(cntc.getpenetration(iwhe, jcp))
        fn, fx, fy, mz = cntc.getcontactforces(iwhe, jcp)
        p.update(fn=float(fn), fx=float(fx), fy=float(fy), mz=float(mz))
        for key in ("h", "mu", "pn", "px", "py", "sx", "sy"):
            val = np.zeros(mx * my, dtype=c_double)
            cntc.cntc_dll.cntc_getfielddata(c_int(iwhe), c_int(jcp), c_int(CNTC["fld_" + key]), c_int(mx * my),
                                            val.ctypes.data_as(POINTER(c_double)))
            p[key] = [float(v) for v in val]
        p["eldiv"] = [int(v) for v in np.asarray(cntc.getelementdivision(iwhe, jcp)).reshape(-1)]
        patches.append(p)
    out["patches"] = patches
    cntc.finalize(iwhe)
    cntc.closelibrary()
    logf = os.path.join(wrk, "case.out")
    if c["flow"] > 0 and os.path.exists(logf):
        with open(logf, errors="replace") as fh:
            out["log"] = fh.read()
    return out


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
            raise RuntimeError(f"child failed rc={p.returncode}: {p.stdout[-800:]} {p.stderr[-800:]}")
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
