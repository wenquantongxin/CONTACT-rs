"""Explicit grids and result tables shared by the ConvexGS and GDsteady generators."""
import os

CELL_FIELDS = ("pn", "px", "py", "sx", "sy")
FIELDS = ("fx", "fy", "mz", "fn", "pen", *CELL_FIELDS, "eldiv", "ierror")
FIELD_HEADER = "case,run,ix,iy,el," + ",".join(CELL_FIELDS)
STRIP = [(0.001, 0.0, 0.0, 0.0, 0.0)]
R920 = 1.0 / 920.0


def grid(mx, my, dx, dy, x0, y0, bumps, nu=0.28):
    """Explicit grid; h = min over the bumps (a, b, xc, yc, d) of d + a*(x-xc)^2 + b*(y-yc)^2."""
    return dict(kind="grid", mx=mx, my=my, dx=dx, dy=dy, x0=x0, y0=y0, bumps=bumps, nu=nu)


def centred(mx, my, d, cut=0, tail_left=True):
    """Circle R = 460 mm on a square grid of size d; cut removes columns on the trailing side."""
    x0 = -(mx / 2 - 0.5) * d + (cut * d if tail_left else 0.0)
    return grid(mx - cut, my, d, d, x0, -(my / 2 - 0.5) * d, [(R920, R920, 0.0, 0.0, 0.0)])


def build_h(g):
    out = []
    for iy in range(g["my"]):
        y = g["y0"] + iy * g["dy"]
        for ix in range(g["mx"]):
            x = g["x0"] + ix * g["dx"]
            out.append(min(d + a * (x - xc) * (x - xc) + b * (y - yc) * (y - yc) for a, b, xc, yc, d in g["bumps"]))
    return out


def grid_input(g, h=None):
    """Module 3 input. Reuse the distances of this case across runs or take a perturbed field."""
    return dict(mx=g["mx"], my=g["my"], xc1=g["x0"], yc1=g["y0"], dx=g["dx"], dy=g["dy"],
                dq=g["dx"], h=build_h(g) if h is None else h)


def write_table(out_dir, head, fname, notes, cols, rows):
    with open(os.path.join(out_dir, fname), "w") as fh:
        fh.write("".join(f"# {ln}\n" for ln in notes) + "\n".join(head) + "\n" + cols + "\n")
        fh.writelines(",".join(r) + "\n" for r in rows)
