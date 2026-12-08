#!/usr/bin/env python3
"""Golden data for CONTACT's combined material constants (combin_mater, m_hierarch_data.f90:1595-1605)
as the compiled library computes them, for two bodies of the same material.

For each shear modulus G and Poisson ratio nu the library receives [nu, nu, G, G] through
cntc_setMaterialParameters (module 3, M=0, CONTACT units), which combines them at once
(contact_addon.f90:1465). cntc_getParameters itask 2 returns gg(1), gg(2), ga, poiss(1), poiss(2), nu, ak
(contact_addon.f90:4211-4224). All setter calls run in one child process; the combination depends only
on the inputs of each call.

A subset is also read back after cntc_calculate on a small Hertzian problem, where contac combines the
raw constants again (m_scontc.f90:73); the generator stops if those values differ from the setter's.

Samples: nu = k/1000 for k = 0..500 with G = 82000 (the reference data of module 1) and G = 82031.25
(E = 2.1e5, nu = 0.28, the IAVSD 2011 example); 500 pairs drawn with a fixed seed, G uniform in
[7e4, 9e4] and nu uniform in [0.2, 0.35]; and the combined value 0.28200000000000003 of nu = 0.282 at
G = 82000, which the acceptance test uses as a fixed point.

Output (--out-dir): combin_mater.csv with g, nu (inputs) and ga, nu_comb (library), written with
Python's repr so that every value parses back to the same double.

Usage (repository root):
  python3 -I -B tools/fortran_ref/gen_combin_mater_golden.py --out-dir tests/data/material
"""
from __future__ import annotations

import argparse
import json
import os
import random
import subprocess
import sys
import tempfile

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)

from cntc_module3 import CONTACT_DIR, RUNTIME, run_isolated  # noqa: E402
from gen_tang_golden import library_identity  # noqa: E402

SEED = 20111
CALC_SUBSET = 16


def samples() -> list:
    out = [(g, k / 1000.0) for g in (82000.0, 82031.25) for k in range(0, 501)]
    rng = random.Random(SEED)
    out += [(rng.uniform(7e4, 9e4), rng.uniform(0.2, 0.35)) for _ in range(500)]
    out.append((82000.0, 0.28200000000000003))
    return out


def _setter_loop(pairs: list) -> list:
    import numpy as np
    from ctypes import POINTER, c_double, c_int

    sys.path.insert(0, CONTACT_DIR)
    import python_intfc as cntc  # noqa: E402

    wrk = os.getcwd()
    CNTC, _ifcver, ierror = cntc.initlibrary(wrk, wrk, "case", 0)
    if ierror:
        raise RuntimeError(f"initlibrary ierror={ierror}")
    cntc.setglobalflags(np.array([CNTC["if_idebug"]], dtype=c_int), np.array([0], dtype=c_int))
    iwhe, icp = 1, 1
    cntc.initialize(iwhe, 3, wrk, 0)
    cntc.setflags(iwhe, icp, np.array([CNTC["if_units"]], dtype=c_int), np.array([CNTC["un_cntc"]], dtype=c_int))
    prm = np.zeros(30, dtype=c_double)
    out = []
    for g, nu in pairs:
        cntc.setmaterialparameters(iwhe, icp, 0, [nu, nu, g, g])
        cntc.cntc_dll.cntc_getparameters(c_int(iwhe), c_int(icp), c_int(2), c_int(30),
                                         prm.ctypes.data_as(POINTER(c_double)))
        if (float(prm[0]), float(prm[1]), float(prm[3]), float(prm[4])) != (g, g, nu, nu):
            raise RuntimeError(f"raw constants not stored as given: {g!r}, {nu!r} -> {list(prm[:5])}")
        if float(prm[6]) != 0.0:
            raise RuntimeError(f"ak = {prm[6]!r} for identical bodies")
        out.append([g, nu, float(prm[2]), float(prm[5])])
    cntc.finalize(iwhe)
    cntc.closelibrary()
    return out


def setter_values(pairs: list) -> list:
    env = dict(os.environ)
    env["LD_LIBRARY_PATH"] = RUNTIME
    with tempfile.TemporaryDirectory() as td:
        fin, fout = os.path.join(td, "pairs.json"), os.path.join(td, "values.json")
        with open(fin, "w") as fh:
            json.dump(pairs, fh)
        p = subprocess.run([sys.executable, "-I", "-B", os.path.abspath(__file__), "--child", fin, fout],
                           capture_output=True, text=True, timeout=600, env=env, cwd=td)
        if p.returncode != 0 or not os.path.exists(fout):
            raise RuntimeError(f"child failed rc={p.returncode}: {p.stdout[-500:]} {p.stderr[-500:]}")
        with open(fout) as fh:
            return json.load(fh)


def calculate_values(g: float, nu: float) -> tuple:
    case = dict(hertz=(-3, [12, 12, 6.0, 4.0, 1.5]), g=g, nu=nu, fstat=0.3, fkin=0.3, norm=1, fn=1e4,
                tang=3, cksi=1e-4, ceta=0.0, cphi=0.0, veloc=2000.0, maxgs=999, maxin=100, eps=1e-5)
    res = run_isolated(case)
    if res["ierror"] < 0:
        raise RuntimeError(f"calculate ierror={res['ierror']} for g={g!r}, nu={nu!r}")
    return res["ga"], res["nu"]


def main() -> None:
    ap = argparse.ArgumentParser()
    ap.add_argument("--out-dir", required=True)
    args = ap.parse_args()
    pairs = samples()
    values = setter_values(pairs)
    changed = [v for v in values if v[3] != v[1]]
    # the calculate path is checked on changed samples first, then on unchanged ones
    subset = (changed + [v for v in values if v[3] == v[1]])[:CALC_SUBSET]
    for g, nu, ga, nu_comb in subset:
        if calculate_values(g, nu) != (ga, nu_comb):
            raise RuntimeError(f"contac combines differently from the setter for g={g!r}, nu={nu!r}")
    os.makedirs(args.out_dir, exist_ok=True)
    path = os.path.join(args.out_dir, "combin_mater.csv")
    with open(path, "w") as fh:
        fh.write("# generator: tools/fortran_ref/gen_combin_mater_golden.py\n"
                 f"# fortran: CONTACT {library_identity()}\n"
                 "# combined constants of two identical bodies: cntc_setMaterialParameters [nu, nu, g, g],\n"
                 "# read back with cntc_getParameters itask 2; ak = 0 for every sample;\n"
                 f"# {len(subset)} samples also read back after cntc_calculate (contac): identical\n"
                 "g,nu,ga,nu_comb\n")
        for g, nu, ga, nu_comb in values:
            fh.write(f"{g!r},{nu!r},{ga!r},{nu_comb!r}\n")
    print(f"{len(values)} samples, {len(changed)} with nu_comb != nu, "
          f"{sum(v[2] != v[0] for v in values)} with ga != g -> {path}")


if __name__ == "__main__":
    if len(sys.argv) == 4 and sys.argv[1] == "--child":
        with open(sys.argv[2]) as fh:
            res = _setter_loop(json.load(fh))
        with open(sys.argv[3], "w") as fh:
            json.dump(res, fh)
    else:
        main()
