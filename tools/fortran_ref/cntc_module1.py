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
  fz                         prescribed vertical force [N] (N=1, the default)
  norm                       0: wheelset height z_ws prescribed instead (N=0)
  rail, wheel                profile file names (absolute paths)
  gg, nu, fstat, fkin        material (both bodies) and Coulomb friction
  dx, ds, a_sep, d_sep, d_comb, dqrel   discretisation and patch separation (ipotcn=-1)
  gauge_height, gauge_width, flback_dist, flback_pos, nom_radius   track and wheelset dimensions
  maxgs, maxin, maxnr, maxout, eps   solver flags (G=0); g_digit 5 with gd as in cntc_module3.py: GDsteady
  flow                       W-digit for the log (0 quiet)
  xflow                      optional debug digits PSFLCIN (cntc_setFlags CNTC_ic_xflow), e.g. 1030000 for
                             x_force = 3 (full Brent table with 8 significant digits); not set by default

The result dict holds ierror, the number of patches, the solved wheelset position (z), the
global forces, and per patch (list "patches"): the grid (mx, my, xc1, yc1, dx, dy), the
kinematics (cksi, ceta, cphi, veloc, chi, dq), the contact reference in potential-contact
coordinates (xcp_pot, ycp_pot; module 1 places the spin centre there for D=2,
m_wr_solvecp.f90:610-611), the penetration, the contact forces (fn, fx, fy, mz), the combined
material constants (ga, nu, ak), the fields h, mu, pn, px, py, sx, sy, wx, wy (x fastest; wx, wy
are the rigid slip divided by dq), eldiv, the areas, the maximum pressure and the maximum
traction ptmax (cntc_getMaximumTraction).
"""
from __future__ import annotations

import json
import os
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

DEFAULTS = dict(s_ws=0.0, z_ws=0.0, pitch_ws=0.0, vs=2000.0, vy=0.0, vz=0.0, vroll=0.0, vyaw=0.0,
                fz=10000.0, gg=82000.0, nu=0.28, fstat=0.3, fkin=0.3, dx=0.2, ds=0.2,
                a_sep=1.5707963267948966, d_sep=8.0, d_comb=4.0, dqrel=1.0, gauge_height=14.0,
                gauge_width=1435.0, flback_dist=1360.0, flback_pos=-70.0, nom_radius=460.0,
                maxgs=999, maxin=100, maxnr=30, maxout=1, eps=1e-5, flow=0)


def _run_in_process(case: dict) -> dict:
    """One case in a fresh library session (see the module docstring)."""
    seq = _run_sequence_in_process({"base": case, "cases": [{}]})
    out = seq["cases"][0]
    if "log" in seq:
        out["log"] = seq["log"]
    return out


def _run_sequence_in_process(seq: dict) -> dict:
    """Several cases in one library session, so that state carries over from one case to the next.

    seq["base"] is a case dict (module docstring) used for the setup and the first case; seq["cases"]
    lists per-case overrides of the wheelset position and velocity (s_ws .. pitch_ws, vs .. vpitch),
    fz, z_ws (N=0) and iestim (I digit, default 0: no initial estimate). Profiles, material,
    discretisation and solver flags are set once. The log (flow > 0) covers the whole sequence.
    """
    import numpy as np
    from ctypes import POINTER, c_double, c_int

    sys.path.insert(0, CONTACT_DIR)
    import python_intfc as cntc  # noqa: E402

    c = dict(DEFAULTS, **seq["base"])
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
    if c.get("xflow") is not None:
        # debug digits PSFLCIN (m_hierarch_data.f90:1298-1336), e.g. 1030000: x_profil=1 (the default), x_force=3
        cntc.setflags(iwhe, icp, np.array([CNTC["ic_xflow"]], dtype=c_int), np.array([c["xflow"]], dtype=c_int))
    iparam, rparam = [c["maxgs"], c["maxin"], c["maxnr"], c["maxout"]], [c["eps"]]
    if c.get("g_digit", 0) == 5:
        iparam.append(int(c["gd"][0]))
        rparam += [float(v) for v in c["gd"][1:]]
    cntc.setsolverflags(iwhe, icp, c.get("g_digit", 0), iparam, rparam)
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
    results = []
    for over in seq["cases"]:
        c = dict(c, **over)
        cntc.setflags(iwhe, icp, np.array([CNTC["ic_iestim"]], dtype=c_int), np.array([c.get("iestim", 0)],
                                                                                       dtype=c_int))
        cntc.setwheelsetposition(iwhe, 2, [c["s_ws"], c["y_ws"], c["z_ws"], c["roll_ws"], c["yaw_ws"],
                                           c["pitch_ws"]])
        cntc.setwheelsetvelocity(iwhe, 2, [c["vs"], c["vy"], c["vz"], c["vroll"], c["vyaw"], c["vpitch"]])
        if c.get("norm", 1) == 1:
            cntc.setverticalforce(iwhe, c["fz"])  # N = 1: the library iterates z_ws
        else:
            # N = 0: wheelset height z_ws as given in the position
            cntc.setflags(iwhe, icp, np.array([CNTC["ic_norm"]], dtype=c_int), np.array([0], dtype=c_int))
        results.append(_calculate_and_extract(cntc, CNTC, iwhe, icp))
    cntc.finalize(iwhe)
    cntc.closelibrary()
    out = {"cases": results}
    logf = os.path.join(wrk, "case.out")
    if c["flow"] > 0 and os.path.exists(logf):
        with open(logf, errors="replace") as fh:
            out["log"] = fh.read()
    return out


def _calculate_and_extract(cntc, CNTC, iwhe: int, icp: int) -> dict:
    """cntc_calculate for the current case, then read back the wheelset results and every patch."""
    import numpy as np
    from ctypes import POINTER, c_double, c_int
    from ctypes import byref as ctypes_byref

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
        p["location"] = [float(v) for v in cntc.getcontactlocation(iwhe, jcp)]
        p["pen"] = float(cntc.getpenetration(iwhe, jcp))
        fn, fx, fy, mz = cntc.getcontactforces(iwhe, jcp)
        p.update(fn=float(fn), fx=float(fx), fy=float(fy), mz=float(mz))
        for key in ("h", "mu", "pn", "px", "py", "sx", "sy", "wx", "wy"):
            val = np.zeros(mx * my, dtype=c_double)
            cntc.cntc_dll.cntc_getfielddata(c_int(iwhe), c_int(jcp), c_int(CNTC["fld_" + key]), c_int(mx * my),
                                            val.ctypes.data_as(POINTER(c_double)))
            p[key] = [float(v) for v in val]
        p["eldiv"] = [int(v) for v in np.asarray(cntc.getelementdivision(iwhe, jcp)).reshape(-1)]
        p["global_forces"] = [float(v) for v in cntc.getglobalforces(iwhe, jcp)]
        carea, harea, sarea, _parea = cntc.getcontactpatchareas(iwhe, jcp)
        p.update(carea=float(carea), harea=float(harea), sarea=float(sarea),
                 pmax=float(cntc.getmaximumpressure(iwhe, jcp)))
        ptmax = c_double(0.0)
        cntc.cntc_dll.cntc_getmaximumtraction(c_int(iwhe), c_int(jcp), ctypes_byref(ptmax))
        p["ptmax"] = float(ptmax.value)
        patches.append(p)
    out["patches"] = patches
    return out


def _profile_in_process(case: dict) -> dict:
    """Load the rail and wheel profiles and read them back with cntc_getProfileValues, without calculate.

    case: rail, wheel (paths); optional rail_iparam / wheel_iparam (default [-1, 2, 0], as test_mbench),
    rail_rparam / wheel_rparam (default [1.0, 0.0]); side (C1, default 1); samplings: list of
    [isampl, ds_out] (default [[-1, 1.0], [2, 1.0], [1, 0.5]]).
    Returns per profile ("rail", "wheel"): ierror pair (itask -1) and per sampling the arrays
    y, z (itask 1), s (itask 4), angle (itask 5); for the rail also the gauge-point values (itask 3).
    """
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
    names = ["if_units", "ic_config", "ic_discns"]
    vals = [CNTC["un_cntc"], c.get("side", 1), 2]
    cntc.setflags(iwhe, icp, np.array([CNTC[n] for n in names], dtype=c_int), np.array(vals, dtype=c_int))
    cntc.settrackdimensions(iwhe, 3, [c["gauge_height"], 0.0, c["gauge_width"], 0.0, 0.0, 0.0, 0.0, 0.0, 0.0,
                                      0.0, 0.0])
    cntc.setwheelsetdimensions(iwhe, 3, [c["flback_dist"], c["flback_pos"], c["nom_radius"]])
    cntc.setprofileinputfname(iwhe, c["rail"], c.get("rail_iparam", [-1, 2, 0]), c.get("rail_rparam", [1.0, 0.0]))
    cntc.setprofileinputfname(iwhe, c["wheel"], c.get("wheel_iparam", [-1, 2, 0]), c.get("wheel_rparam", [1.0, 0.0]))

    def getvals(itask, itype, isampl, ds_out, n):
        ip = np.array([itype, isampl], dtype=c_int)
        rp = np.array([ds_out], dtype=c_double)
        val = np.zeros(max(n, 1), dtype=c_double)
        cntc.cntc_dll.cntc_getprofilevalues(c_int(iwhe), c_int(itask), c_int(2), ip.ctypes.data_as(POINTER(c_int)),
                                            c_int(1), rp.ctypes.data_as(POINTER(c_double)), c_int(max(n, 1)),
                                            val.ctypes.data_as(POINTER(c_double)))
        return val

    out = {}
    for name, itype in (("rail", 0), ("wheel", 1)):
        p: dict = {"ierror": [float(v) for v in getvals(-1, itype, 0, 1.0, 2)]}
        p["samplings"] = []
        for isampl, ds_out in c.get("samplings", [[-1, 1.0], [2, 1.0], [1, 0.5]]):
            n = int(getvals(0, itype, isampl, ds_out, 1)[0])
            entry = {"isampl": isampl, "ds_out": ds_out, "n": n}
            if n > 0:
                yz = getvals(1, itype, isampl, ds_out, 2 * n)
                entry.update(y=[float(v) for v in yz[:n]], z=[float(v) for v in yz[n:]],
                             s=[float(v) for v in getvals(4, itype, isampl, ds_out, n)],
                             angle=[float(v) for v in getvals(5, itype, isampl, ds_out, n)])
            p["samplings"].append(entry)
        if itype == 0:
            p["gauge"] = [float(v) for v in getvals(3, 0, 0, 1.0, 6)]
        out[name] = p
    cntc.finalize(iwhe)
    cntc.closelibrary()
    return out


def run_sequence_isolated(base: dict, cases: list, timeout: float = 1800.0) -> dict:
    """Run a sequence of cases (overrides of base) in one child process; returns {"cases": [...], "log"?}."""
    return run_isolated({"mode": "sequence", "base": base, "cases": cases}, timeout)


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
            case_in = json.load(fh)
        if case_in.get("mode") == "profile":
            res = _profile_in_process(case_in)
        elif case_in.get("mode") == "sequence":
            res = _run_sequence_in_process(case_in)
        else:
            res = _run_in_process(case_in)
        with open(sys.argv[3], "w") as fh:
            json.dump(res, fh)
    else:
        print(__doc__)
