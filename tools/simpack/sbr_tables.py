#!/usr/bin/env python3
"""Turn the channel dump of the SIMPACK RE_083 run (export_sbr.qs) into tables.

Input: channels.tsv, one line per scalar channel of the .sbr file: tree path, description, number of
values, values (SI units; the independent channel is the measurement time, here 22 points from 9 s to
219 s). Output (directory given on the command line), all CSV with one header line:

  wheelset.csv        time; the wheelset joint $J_Wheelset (General Track Joint) positions s, y, z [m],
                      roll, yaw, pitch [rad] and velocities [m/s, rad/s]; the track-level sensor
                      $S_WheelsetTracklevel y, z [m] (the paper prescribes y at this level); Result Element
                      82: SumQ, SumY [N].
  pairs.csv           time, side (L/R) and the Result Element 78 channels of the rail-wheel pair: Q, Y [N],
                      Y/Q, Y_N [N], wear number [N], s, y, Dz [m], phi, psi [rad], np (number of contact
                      patches), side flag, gauge widening [m].
  patches.csv         time, side, patch (1..5), active, and the Result Element 79 and 80 channels of that
                      patch (SIMPACK's equivalent-elastic contact with FASTSIM): contact position on the
                      wheel and the rail, contact angle, area, creepages nu_x, nu_y [-], phi_z [1/m], normal
                      force, effective friction, creep forces and torque, wear number, reference velocity,
                      maximum pressure, equivalent penetration, patch start and end on the wheel, length lp
                      = 2a and width wp = 2b, a/b, Qp, Yp, Kalker coefficients, relative velocities.
  contact_inputs.csv  time and the module-1 inputs derived from wheelset.csv in CONTACT units: y_ws, z_ws
                      [mm] of the wheelset centre (CONTACT user guide sec. 5: z_ws = 0 at z_tr = -r_nom,
                      here r_nom = 460 mm, so z_ws = 1000 z + 460), roll, yaw, pitch [rad], the velocities
                      vs, vy, vz [mm/s], vroll, vyaw, vpitch [rad/s], and the vertical wheel forces Q_left,
                      Q_right [N] of Result Element 78.

Usage: python3 -I -B tools/simpack/sbr_tables.py channels.tsv OUTDIR
"""
from __future__ import annotations

import os
import sys

R_NOM_MM = 460.0

RE79 = ["xw", "yw", "rw", "rr", "delta", "A", "nu_x", "nu_y", "phi_z", "N", "mu", "Tx", "Ty", "Mz",
        "saturation", "wear_number", "vref", "pmax", None, "pen_eq", "active", None]
RE80 = ["zw", "xr", "yr", "zr", "yws", "ywe", "lp", "wp", "Epot", "vn", "Nel", "Ndmp", "Tx_N", "Ty_N", "T_N",
        "Qp", "Yp", "Y_Np", None, "cvlr", None, "cvlw", "aob", "prrel", "pengeomax", "C11", "C22", "C23", "C33",
        "vrelx", "vrely", "wrelz"]
RE78 = ["Q", None, None, "Y", "Y_Q", "Y_N", "wear_number", "s", "y", "Dz", "phi", "psi", None, None, None,
        None, "y_irreg", "z_irreg", "phi_irreg", None, None, "np", "QY_filter", "side_flag", "gauge_widening"]
JOINT = ["s", "y", "z", "roll", "yaw", "pitch"]


def load(path: str) -> dict:
    ch = {}
    with open(path, encoding="utf-8") as fh:
        for line in fh:
            if line.startswith("#") or not line.strip():
                continue
            key, _desc, _n, vals = line.rstrip("\n").split("\t")
            ch[key] = [float(v) for v in vals.split()]
    return ch


def series(ch: dict, path: str) -> list:
    key = "resf1/" + path
    if key not in ch:
        raise KeyError(f"channel {path} not in the dump")
    return ch[key]


def write(path: str, head: list, rows: list) -> None:
    with open(path, "w") as fh:
        fh.write(",".join(head) + "\n")
        for r in rows:
            fh.write(",".join(r) + "\n")


def main() -> None:
    src, out = sys.argv[1], sys.argv[2]
    os.makedirs(out, exist_ok=True)
    ch = load(src)
    t = series(ch, "time")
    n = len(t)

    pos = [series(ch, f"jointPos/J_Wheelset/st_{i:03d}") for i in range(1, 7)]
    vel = [series(ch, f"jointVel/J_Wheelset/st_{i:03d}") for i in range(1, 7)]
    trk_y = series(ch, "sensorPosTrans/S_WheelsetTracklevel/y")
    trk_z = series(ch, "sensorPosTrans/S_WheelsetTracklevel/z")
    sumq = series(ch, "RS_result/RS_RWT_Wheelset/ch_001")
    sumy = series(ch, "RS_result/RS_RWT_Wheelset/ch_002")
    head = (["time"] + [f"{j}" for j in JOINT] + [f"v{j}" for j in JOINT]
            + ["y_track_level", "z_track_level", "SumQ", "SumY"])
    rows = [[repr(t[k])] + [repr(p[k]) for p in pos] + [repr(v[k]) for v in vel]
            + [repr(trk_y[k]), repr(trk_z[k]), repr(sumq[k]), repr(sumy[k])] for k in range(n)]
    write(os.path.join(out, "wheelset.csv"), head, rows)

    prow, crow = [], []
    q = {}
    for side, name in (("L", "Left"), ("R", "Right")):
        base = f"RS_result/RS_RWP_{name}"
        pair = {c: series(ch, f"{base}/RS_RWP_{name}_Pair/ch_{i + 1:03d}") for i, c in enumerate(RE78) if c}
        q[side] = pair["Q"]
        for k in range(n):
            prow.append([repr(t[k]), side] + [repr(pair[c][k]) for c in RE78 if c])
        for ip in range(1, 6):
            r79 = {c: series(ch, f"{base}/RS_RWP_{name}_{ip}/ch_{i + 1:03d}") for i, c in enumerate(RE79) if c}
            r80 = {c: series(ch, f"{base}/RS_RWP_{name}_{ip}_Adv/ch_{i + 1:03d}") for i, c in enumerate(RE80) if c}
            for k in range(n):
                crow.append([repr(t[k]), side, str(ip)] + [repr(r79[c][k]) for c in RE79 if c]
                            + [repr(r80[c][k]) for c in RE80 if c])
    write(os.path.join(out, "pairs.csv"), ["time", "side"] + [c for c in RE78 if c], prow)
    write(os.path.join(out, "patches.csv"), ["time", "side", "patch"] + [c for c in RE79 if c] + [c for c in RE80 if c],
          crow)

    head = ["time", "y_ws", "z_ws", "roll", "yaw", "pitch", "vs", "vy", "vz", "vroll", "vyaw", "vpitch",
            "Q_left", "Q_right"]
    rows = []
    for k in range(n):
        rows.append([repr(t[k]), repr(1000.0 * pos[1][k]), repr(1000.0 * pos[2][k] + R_NOM_MM),
                     repr(pos[3][k]), repr(pos[4][k]), repr(pos[5][k]),
                     repr(1000.0 * vel[0][k]), repr(1000.0 * vel[1][k]), repr(1000.0 * vel[2][k]),
                     repr(vel[3][k]), repr(vel[4][k]), repr(vel[5][k]), repr(q["L"][k]), repr(q["R"][k])])
    write(os.path.join(out, "contact_inputs.csv"), head, rows)
    print(f"{n} measurement times; tables written to {out}")


if __name__ == "__main__":
    main()
