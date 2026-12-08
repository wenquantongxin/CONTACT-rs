#!/usr/bin/env python3
"""ctypes bindings to the Hertz routines of a local CONTACT (Fortran) build.

The shared library ``contact_addon_linux64.so`` built by the CONTACT makefile
exports the module procedures of ``m_hertz`` (including private ones) as
``m_hertz_mp_<name>_``. All arguments are passed by reference; INTEGER is
4 bytes; ``eli`` returns REAL(8).

Requirements
  * CONTACT_ADDON_SO: path of the library (default below).
  * The Intel Fortran runtime (libifport, libifcoremt, libimf, libsvml,
    libintlc) on LD_LIBRARY_PATH *before* Python starts, e.g.
    ``LD_LIBRARY_PATH=$ONEAPI_ENV/lib``.

Fortran routines that hit ``abort_run`` call ``stop`` and terminate the whole
process; run such inputs through :func:`run_isolated`.

Source references are to CONTACT/src/m_hertz.f90.
"""
from __future__ import annotations

import ctypes as C
import json
import os
import subprocess
import sys

# Fortran 库与 Intel 运行时的位置由环境变量 CONTACT_DIR、ONEAPI_ENV 给出（见 docs/migration/README.md）。
DEFAULT_SO = os.path.join(os.environ.get("CONTACT_DIR", "."), "bin", "contact_addon_linux64.so")
DEFAULT_RT = os.path.join(os.environ["ONEAPI_ENV"], "lib") if os.environ.get("ONEAPI_ENV") else ""

_d = C.c_double
_i = C.c_int
_R = C.byref


class ContactHertz:
    """Thin wrapper around the exported m_hertz routines."""

    def __init__(self, so_path: str | None = None):
        path = so_path or os.environ.get("CONTACT_ADDON_SO", DEFAULT_SO)
        self.path = path
        self.lib = C.CDLL(path)
        self._eli = self.lib.m_hertz_mp_eli_
        self._eli.restype = _d
        self._bd = self.lib.m_hertz_mp_ellip_bd_
        self._bd.restype = None
        self._bisec = self.lib.m_hertz_mp_bisec_
        self._bisec.restype = None
        self._hz3 = self.lib.m_hertz_mp_hzcalc3d_
        self._hz3.restype = None

    # -- elliptic integrals ------------------------------------------------
    def ellip_bd(self, mc: float) -> tuple[float, float]:
        """B(m), D(m) for complementary parameter mc (m_hertz.f90:504)."""
        b, d = _d(), _d()
        self._bd(_R(_d(mc)), _R(b), _R(d))
        return b.value, d.value

    def eli(self, k: float) -> tuple[float, float, float]:
        """(eli, K, E) at elliptic modulus k (m_hertz.f90:447)."""
        kk, ee = _d(), _d()
        r = self._eli(_R(_d(k)), _R(kk), _R(ee))
        return r, kk.value, ee.value

    # -- bisection -----------------------------------------------------------
    def bisec(self, y: float, epshz: float) -> tuple[float, float, float]:
        """Fortran bisec on [0, 1]; returns (x, K, E) (m_hertz.f90:387)."""
        kk, ee, x = _d(), _d(), _d()
        self._bisec(_R(kk), _R(ee), _R(_d(epshz)), _R(x), _R(_d(0.0)), _R(_d(1.0)), _R(_d(y)))
        return x.value, kk.value, ee.value

    def bisec_replay(self, y: float, epshz: float) -> dict:
        """Replay bisec's loop in Python using the Fortran ``eli``.

        Python floats are IEEE doubles, so the comparisons below reproduce the
        Fortran decisions exactly; the result is checked against :meth:`bisec`.
        decisions[i] is True when the lower bound moved (xl = x).
        """
        xl, xr = 0.0, 1.0
        elr = self.eli(xr)[0]
        ell = self.eli(xl)[0]
        decisions: list[bool] = []
        x = float("nan")
        while abs(xr - xl) > epshz:
            if (y - elr) * (y - ell) > 0.0:
                raise RuntimeError("bracket lost (Fortran would call abort_run)")
            x = (xl + xr) / 2.0
            elx = self.eli(x)[0]
            if (y - elr) * (y - elx) <= 0.0:
                xl, ell = x, elx
                decisions.append(True)
            else:
                xr, elr = x, elx
                decisions.append(False)
        xf, kf, ef = self.bisec(y, epshz)
        if xf != x:
            raise RuntimeError(f"replay mismatch: replay x={x!r}, Fortran x={xf!r}")
        return {"x": x, "K": kf, "E": ef, "iterations": len(decisions), "decisions": decisions}

    # -- hzcalc3d ------------------------------------------------------------
    def hzcalc3d(self, e_star: float, epshz: float, ipotcn: int, ic_norm: int,
                 a1: float = 0.0, b1: float = 0.0, aa: float = 0.0, bb: float = 0.0,
                 pen: float = 0.0, fntrue: float = 0.0) -> dict:
        """Call hzcalc3d (m_hertz.f90:268); returns all in/out arguments."""
        v = [_d(e_star), _d(epshz), _i(ipotcn), _d(a1), _d(b1), _d(aa), _d(bb),
             _i(ic_norm), _d(pen), _d(fntrue), _d(), _d()]
        self._hz3(*[_R(x) for x in v])
        return {"a1": v[3].value, "b1": v[4].value, "aa": v[5].value, "bb": v[6].value,
                "pen": v[8].value, "fn": v[9].value, "cp": v[10].value, "rho": v[11].value}


def run_isolated(call: dict, timeout: float = 60.0, cwd: str | None = None) -> dict:
    """Run one hzcalc3d call in a child process (Fortran ``stop`` kills the process).

    Returns {"exit": code, "result": dict|None, "stdout": str, "stderr": str}.
    """
    env = dict(os.environ)
    env.setdefault("LD_LIBRARY_PATH", DEFAULT_RT)
    proc = subprocess.run([sys.executable, "-I", os.path.abspath(__file__), "--child", json.dumps(call)],
                          capture_output=True, text=True, timeout=timeout, env=env, cwd=cwd)
    result = None
    for line in proc.stdout.splitlines():
        if line.startswith("RESULT "):
            result = json.loads(line[len("RESULT "):])
    return {"exit": proc.returncode, "result": result, "stdout": proc.stdout, "stderr": proc.stderr}


def _child(arg: str) -> None:
    call = json.loads(arg)
    out = ContactHertz().hzcalc3d(**call)
    sys.stdout.flush()
    print("RESULT " + json.dumps({k: repr(v) for k, v in out.items()}), flush=True)


if __name__ == "__main__":
    if len(sys.argv) == 3 and sys.argv[1] == "--child":
        _child(sys.argv[2])
    else:
        h = ContactHertz()
        print("eli(0.5) =", h.eli(0.5))
        print(h.hzcalc3d(82000.0 / 0.72, float(C.c_float(1e-9).value), -3, 1, aa=8.0, bb=4.0, fntrue=82000.0))
