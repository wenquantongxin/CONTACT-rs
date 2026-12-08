"""论文算例 2（Vollebregt, Weidemann, Kienberger, IAVSD 2011）的结果图，右轮，22 个 SIMPACK 状态。

用法（在仓库根目录，先运行示例程序）：

    cargo run --release --example paper_case2 -- <输出目录>
    python3 examples/paper_case2/plot.py <输出目录> [--data <SIMPACK 数据目录>] [--wheel <车轮型面>]

输入：示例程序写出的 results.csv、field_*.csv、wear_*.csv，SIMPACK 数据表，车轮型面。
输出：<输出目录>/figs/ 下的 fig3.png 至 fig6.png，依次对应论文图 3–6；figure_data.csv 为图 3、图 5 的数值。
加 --lang en 时图中文字为英文。
"""
import argparse
import csv
import math
import os
import re
from collections import defaultdict

import matplotlib

matplotlib.use("Agg")
import matplotlib.font_manager as font_manager
import matplotlib.pyplot as plt
import numpy as np
from matplotlib.colors import ListedColormap
from matplotlib.lines import Line2D
from matplotlib.patches import Patch

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.dirname(os.path.dirname(HERE))
parser = argparse.ArgumentParser(description=__doc__.splitlines()[0])
parser.add_argument("out", help="示例程序的输出目录")
parser.add_argument("--data", default=os.path.join(HERE, "data"), help="SIMPACK 数据目录")
parser.add_argument("--wheel", default=os.path.join(ROOT, "tests", "data", "wr_profile", "profiles", "MBench_S1002_v3.prw"), help="车轮型面")
parser.add_argument("--lang", choices=("zh", "en"), default="zh", help="图中文字的语言")
args = parser.parse_args()

# 图中文字：(中文, English)
TEXT = {
    "simpack": ("SIMPACK 2021x（等效弹性 + FASTSIM）", "SIMPACK 2021x (equivalent elastic + FASTSIM)"),
    "patch2": ("y = 5 mm 的第 2 接触斑（空心）", "second patch at y = 5 mm (open)"),
    "profile": ("S1002 车轮型面", "S1002 wheel profile"),
    "spck_cp": ("SIMPACK 接触点", "SIMPACK contact points"),
    "m1_cp": ("CONTACT-rs module 1 接触参考点", "CONTACT-rs module 1 contact points"),
    "zw": ("Profile zw [mm]（向上为正）", "Profile zw [mm] (upwards)"),
    "fig3": ("对应论文图 3：法向力、压入量、接触位置与最大压力（右轮，22 个 SIMPACK 状态）", "Cf. paper Fig. 3: normal forces, penetrations, contact positions and maximum pressures (right wheel, 22 SIMPACK states)"),
    "yw_tan": ("Profile yw [mm]（yw0 + 切向坐标）", "Profile yw [mm] (yw0 + tangential coordinate)"),
    "pn_1mm": ("y = 1 mm 的法向压力（pmax = {:.2f} GPa）", "Normal pressure at y = 1 mm (pmax = {:.2f} GPa)"),
    "div_1mm": ("y = 1 mm 的接触斑划分", "Contact patch at y = 1 mm"),
    "div_65": ("y = 6.5 mm、ψ = 15.6 mrad 的接触斑", "Contact patch at y = 6.5 mm, ψ = 15.6 mrad"),
    "exterior": ("exterior 外部", "exterior"),
    "stick": ("stick 粘着", "stick"),
    "slip": ("slip 滑动", "slip"),
    "fig4": ("对应论文图 4：CONTACT-rs non-Hertzian（SIMPACK 参考面上的 h，给定 SIMPACK 的法向力与蠕滑率）", "Cf. paper Fig. 4: CONTACT-rs non-Hertzian (h in SIMPACK's contact frame, SIMPACK's normal forces and creepages)"),
    "fig5": ("对应论文图 5：蠕滑力（右轮；SIMPACK 曲线为 FASTSIM）", "Cf. paper Fig. 5: creep forces (right wheel; SIMPACK curve from FASTSIM)"),
    "nh_1mm": ("CONTACT-rs non-Hertzian，y = 1 mm", "CONTACT-rs non-Hertzian, y = 1 mm"),
    "hz_1mm": ("CONTACT-rs Hertzian，y = 1 mm（论文此处为 FASTSIM）", "CONTACT-rs Hertzian, y = 1 mm (FASTSIM in the paper)"),
    "slipwork": ("滑移功密度 −Σ(p·s)dx", "frictional work density −Σ(p·s)dx"),
    "creepwork": ("蠕滑功密度 Σ(p·w)dx（RE 83 磨耗数的分布）", "creep work density Σ(p·w)dx (RE 83 wear number)"),
    "wear": ("沿型面的磨耗密度（峰值 {:.1f} N/mm）", "Wear density along the profile (peak {:.1f} N/mm)"),
    "outline": ("接触区边界", "contact area"),
    "stickline": ("粘着区边界（接触区内其余部分为滑动区）", "stick area (the rest of the contact area slips)"),
    "arrows": ("作用在车轮上的切应力", "tangential tractions on the wheel"),
    "fig6": ("对应论文图 6：y = 1 mm 的切应力分布与沿型面的磨耗密度", "Cf. paper Fig. 6: tangential tractions at y = 1 mm and wear density along the profile"),
}


def tr(key, *a):
    text = TEXT[key][0 if args.lang == "zh" else 1]
    return text.format(*a) if a else text
OUT = args.out
FIGS = os.path.join(OUT, "figs")
EXPORT = args.data
WHEEL = args.wheel

# 中文字体：取本机已有的第一个，都没有时照样出图（中文显示为方框）。
CJK = ["Noto Sans CJK SC", "Source Han Sans SC", "Microsoft YaHei", "PingFang SC", "WenQuanYi Zen Hei", "Droid Sans Fallback", "Noto Sans CJK JP", "AR PL UMing CN"]
have = {f.name for f in font_manager.fontManager.ttflist}
plt.rcParams.update(
    {
        "font.family": ["DejaVu Sans"] + [f for f in CJK if f in have][:1],
        "font.size": 9.5,
        "axes.titlesize": 10.5,
        "axes.labelsize": 9.5,
        "axes.edgecolor": "#8a8a8a",
        "axes.linewidth": 0.8,
        "axes.grid": True,
        "grid.color": "#e3e3e3",
        "grid.linewidth": 0.8,
        "grid.linestyle": "-",
        "xtick.color": "#555555",
        "ytick.color": "#555555",
        "legend.frameon": False,
        "figure.dpi": 150,
        "savefig.dpi": 170,
        "savefig.bbox": "tight",
    }
)

# 与论文相同的色相：SIMPACK 黑、CONTACT Hertzian 红、CONTACT non-Hertzian 绿；线型与标记作第二编码
SER = {
    "SIMPACK": dict(color="#1f1f1f", ls="-", marker="s", label=tr("simpack")),
    "HZ": dict(color="#ec4647", ls="--", marker="o", label="CONTACT-rs Hertzian"),
    "NH": dict(color="#008a17", ls=":", marker="^", label="CONTACT-rs non-Hertzian"),
}
EXTERIOR, STICK, SLIP = "#dff4f7", "#1f3fbf", "#ef6fd8"
INK, INK2 = "#191919", "#666666"


def read_csv(path):
    with open(path) as f:
        return list(csv.DictReader(line for line in f if not line.startswith("#")))


def fnum(v):
    try:
        return float(v)
    except (TypeError, ValueError):
        return float("nan")


# ---------- 数据 ----------
res = read_csv(os.path.join(OUT, "results.csv"))
spk = [r for r in read_csv(os.path.join(EXPORT, "patches.csv")) if r["side"] == "R" and fnum(r["active"]) > 0.5]
ws = {fnum(r["time"]): r for r in read_csv(os.path.join(EXPORT, "wheelset.csv"))}
times = sorted({fnum(r["time"]) for r in spk})
times = [t for t in times if t != 219.0]  # 219 s 与 209 s 为同一级（y = 10 mm），只画一次
ytl = {t: fnum(ws[t]["y_track_level"]) * 1e3 for t in times}

ours = defaultdict(dict)  # (time, spatch) -> method -> row
for r in res:
    ours[(fnum(r["time"]), int(r["spatch"]))][r["method"]] = r
simp = {(fnum(r["time"]), int(r["patch"])): r for r in spk}


def series(fn, patch=1):
    xs, ys = [], []
    for t in times:
        v = fn(t, patch)
        if v is not None and not math.isnan(v):
            xs.append(ytl[t])
            ys.append(v)
    return np.array(xs), np.array(ys)


def s_val(col, scale):
    return lambda t, p: fnum(simp[(t, p)][col]) * scale if (t, p) in simp else None


def o_val(method, col, scale):
    return lambda t, p: fnum(ours[(t, p)][method][col]) * scale if method in ours.get((t, p), {}) else None


def plot_lines(ax, items):
    """items: [(key, fn)]；主斑连线，y = 5 mm 的第 2 接触斑用空心标记。"""
    for key, fn in items:
        st = SER[key]
        x, y = series(fn, 1)
        big = key == "SIMPACK"  # 与 Hertz 曲线重合处，大方块从红圈外露出
        ax.plot(x, y, color=st["color"], ls=st["ls"], lw=1.9 if big else 1.6, marker=st["marker"], ms=6.6 if big else 4.0, label=st["label"])
        x2, y2 = series(fn, 2)
        if len(x2):
            ax.plot(x2, y2, ls="none", marker=st["marker"], ms=6.5, mfc="white", mec=st["color"], mew=1.4)


def second_patch_note(ax, xy, text=None):
    text = text or tr("patch2")
    ax.annotate(text, xy=xy, xytext=(xy[0] - 4.2, xy[1]), fontsize=8, color=INK2,
                arrowprops=dict(arrowstyle="-", color="#9a9a9a", lw=0.8), va="center")


def yaw_axis(ax):
    top = ax.secondary_xaxis("top", functions=(lambda y: 2.4 * y, lambda p: p / 2.4))
    top.set_xlabel("Yaw angle ψ [mrad]", color=INK2)
    top.set_xticks([0, 4, 8, 12, 16, 20, 24])


os.makedirs(FIGS, exist_ok=True)

# ---------- 图 3 ----------
fig, axs = plt.subplots(2, 2, figsize=(11.5, 8.6))
ax = axs[0, 0]
plot_lines(ax, [("SIMPACK", s_val("N", 1e-3)), ("HZ", o_val("CP", "N", 1e-3)), ("NH", o_val("D", "N", 1e-3))])
ax.set(title="Normal forces (penetration prescribed)", xlabel="Wheelset y [mm]", ylabel="Normal force [kN]", xlim=(0, 10), ylim=(0, 160))
yaw_axis(ax)
second_patch_note(ax, (5.0, 20.0))
ax.legend(loc="upper left", fontsize=8.3)

ax = axs[0, 1]
plot_lines(ax, [("SIMPACK", s_val("pen_eq", 1e6)), ("HZ", o_val("C", "pen", 1e3)), ("NH", o_val("B", "pen", 1e3))])
ax.set(title="Penetrations (normal force prescribed)", xlabel="Wheelset y [mm]", ylabel="Penetration [µm]", xlim=(0, 10), ylim=(0, 160))
second_patch_note(ax, (5.0, 48.0))
ax.legend(loc="upper left", fontsize=8.3)

ax = axs[1, 0]
prof = []
with open(WHEEL) as f:
    inside = False
    for line in f:
        s = line.strip()
        if s.startswith("point.begin"):
            inside = True
            continue
        if s.startswith("point.end"):
            break
        if inside and s and not s.startswith("!"):
            a = s.split()
            prof.append((float(a[0]), float(a[1])))
prof = np.array(prof)
# 右轮输出坐标：yw = −y_file；论文纵轴向上为正，画 −zw
ax.plot(-prof[:, 0], -prof[:, 1], color="#b0b0b0", lw=1.4, label=tr("profile"))
sx = [fnum(simp[(t, 1)]["yw"]) * 1e3 for t in times]
sz = [-fnum(simp[(t, 1)]["zw"]) * 1e3 for t in times]
ax.plot(sx, sz, ls="none", marker="s", ms=4.2, color=SER["SIMPACK"]["color"], label=tr("spck_cp"))
x2 = [fnum(simp[(t, 2)]["yw"]) * 1e3 for t in times if (t, 2) in simp]
z2 = [-fnum(simp[(t, 2)]["zw"]) * 1e3 for t in times if (t, 2) in simp]
ax.plot(x2, z2, ls="none", marker="s", ms=6.0, mfc="white", mec=SER["SIMPACK"]["color"], mew=1.3)
mx_ = [fnum(ours[(t, 1)]["A"]["ycp_w"]) for t in times if "A" in ours.get((t, 1), {})]
mz_ = [-fnum(ours[(t, 1)]["A"]["zcp_w"]) for t in times if "A" in ours.get((t, 1), {})]
ax.plot(mx_, mz_, ls="none", marker="o", ms=5.5, mfc="none", mec=SER["NH"]["color"], mew=1.1, label=tr("m1_cp"))
for t, txt, dx, dy in [(9.0, "y = ψ = 0", 18, -9), (119.0, "y = 5.5 mm,\nψ = 13.2 mrad", 4, -12), (209.0, "y = 10 mm,\nψ = 24 mrad", 7, -6)]:
    p = (fnum(simp[(t, 1)]["yw"]) * 1e3, -fnum(simp[(t, 1)]["zw"]) * 1e3)
    ax.annotate(txt, xy=p, xytext=(p[0] + dx, p[1] + dy), fontsize=8, color=INK,
                bbox=dict(boxstyle="square,pad=0.3", fc="white", ec="#9a9a9a", lw=0.7),
                arrowprops=dict(arrowstyle="-|>", color="#8a8a8a", lw=0.8))
ax.axhline(0, color="#9a9a9a", lw=0.7)
ax.axvline(0, color="#9a9a9a", lw=0.7)
ax.set(title="Contact positions", xlabel="Profile yw [mm]", ylabel=tr("zw"), xlim=(-80, 60), ylim=(-30, 5))
ax.legend(loc="lower right", fontsize=8.3)

ax = axs[1, 1]
plot_lines(ax, [("SIMPACK", s_val("pmax", 1e-9)), ("HZ", o_val("C", "pmax", 1e-3)), ("NH", o_val("B", "pmax", 1e-3))])
ax.set(title="Maximum pressures", xlabel="Wheelset y [mm]", ylabel="Maximum normal pressure [GPa]", xlim=(0, 10), ylim=(0, 6))
second_patch_note(ax, (5.0, 2.18))
ax.legend(loc="upper left", fontsize=8.3)
fig.suptitle(tr("fig3"), fontsize=12, x=0.02, ha="left")
fig.tight_layout()
fig.savefig(os.path.join(FIGS, "fig3.png"))
plt.close(fig)


# ---------- 场量 ----------
def load_field(tag):
    path = os.path.join(OUT, f"field_{tag}.csv")
    with open(path) as f:
        head = f.readline()
    meta = {k: float(v) for k, v in re.findall(r"(\w+)=([-+0-9.eE]+)", head)}
    rows = read_csv(path)
    mx, my = int(meta["mx"]), int(meta["my"])
    g = lambda c: np.array([fnum(r[c]) for r in rows]).reshape(my, mx)
    x = meta["xc1"] + meta["dx"] * np.arange(mx)
    yl = meta["yc1"] + meta["dy"] * np.arange(my)
    yw = meta["yw0"] + yl  # 横轴：SIMPACK 参考点的 yw0 加切向坐标
    return dict(meta=meta, x=x, yw=yw, pn=g("pn"), px=g("px"), py=g("py"), el=g("eldiv").astype(int))


def load_wear(tag):
    path = os.path.join(OUT, f"wear_{tag}.csv")
    with open(path) as f:
        head = f.readline()
    meta = {k: float(v) for k, v in re.findall(r"(\w+)=([-+0-9.eE]+)", head)}
    rows = read_csv(path)
    y = np.array([fnum(r["row_y"]) for r in rows])
    return dict(
        yw=meta["yw0"] + y,
        creep=np.array([fnum(r["creep_density"]) for r in rows]),
        slip=np.array([fnum(r["slip_density"]) for r in rows]),
        number=meta["number"],
    )


def crop(f, pad=1.0):
    on = f["el"] > 0
    jj, ii = np.where(on)
    return (f["yw"][jj].min() - pad, f["yw"][jj].max() + pad), (f["x"][ii].min() - pad, f["x"][ii].max() + pad)


cmap = ListedColormap([EXTERIOR, STICK, SLIP])


def eldiv_map(ax, f, title, pad=1.2):
    yw, x = f["yw"], f["x"]
    dyw = (yw[1] - yw[0]) if len(yw) > 1 else 1
    dxx = x[1] - x[0]
    ax.imshow(f["el"].T, cmap=cmap, vmin=0, vmax=2, origin="lower", aspect="auto", interpolation="nearest",
              extent=(yw[0] - dyw / 2, yw[-1] + dyw / 2, x[0] - dxx / 2, x[-1] + dxx / 2))
    (y0, y1), (x0, x1) = crop(f, pad)
    ax.set_xlim(y0, y1)
    ax.set_ylim(x1, x0)  # 纵轴 x 向下增大，同论文
    ax.set(title=title, xlabel=tr("yw_tan"), ylabel="← Rolling direction x [mm]")
    ax.grid(False)


# ---------- 图 4 ----------
fB1 = load_field("B_29_1")
fB65 = load_field("B_139_1")
fig = plt.figure(figsize=(13.2, 4.7))
ax3 = fig.add_subplot(1, 3, 1, projection="3d")
(y0, y1), (x0, x1) = crop(fB1, 0.6)
jm = np.where((fB1["yw"] >= y0) & (fB1["yw"] <= y1))[0]
im = np.where((fB1["x"] >= x0) & (fB1["x"] <= x1))[0]
Y, X = np.meshgrid(fB1["yw"][jm], fB1["x"][im], indexing="ij")
P = fB1["pn"][np.ix_(jm, im)] * 1e-3
E = fB1["el"][np.ix_(jm, im)]
face = np.empty(E.shape, dtype=object)
for v, c in ((0, "#c9eef3"), (1, STICK), (2, SLIP)):
    face[E == v] = c
ax3.plot_surface(Y, X, P, facecolors=face, rstride=1, cstride=1, linewidth=0.1, edgecolor=(0.2, 0.2, 0.2, 0.25), antialiased=True, shade=True)
# 侧壁上的压力包络（同论文）
ax3.plot(Y[:, 0], np.full(len(jm), X.min()), P.max(axis=1), color=STICK, lw=1.0)
ax3.plot(np.full(len(im), Y.min()), X[0, :], P.max(axis=0), color=STICK, lw=1.0)
ax3.set_ylim(X.max(), X.min())  # x 朝观察者增大，同论文
ax3.set_xlabel("Profile yw [mm]", labelpad=4)
ax3.set_ylabel("Rolling direction x [mm]", labelpad=4)
ax3.set_zlabel("Pressure pn [GPa]", labelpad=2)
ax3.view_init(elev=26, azim=-58)
ax3.set_title(tr("pn_1mm", fB1["pn"].max() * 1e-3))
eldiv_map(fig.add_subplot(1, 3, 2), fB1, tr("div_1mm"))
eldiv_map(fig.add_subplot(1, 3, 3), fB65, tr("div_65"))
fig.legend(handles=[Patch(fc=EXTERIOR, ec="#9a9a9a", label=tr("exterior")), Patch(fc=STICK, label=tr("stick")), Patch(fc=SLIP, label=tr("slip"))],
           loc="upper right", ncol=3, fontsize=8.5, bbox_to_anchor=(0.99, 1.0))
fig.suptitle(tr("fig4"), fontsize=12, x=0.02, ha="left")
fig.tight_layout(rect=(0, 0, 1, 0.95))
fig.savefig(os.path.join(FIGS, "fig4.png"))
plt.close(fig)

# ---------- 图 5 ----------
fig, axs = plt.subplots(1, 2, figsize=(11.5, 4.3))
plot_lines(axs[0], [("SIMPACK", s_val("Tx", 1e-3)), ("HZ", o_val("C", "Fx", 1e-3)), ("NH", o_val("B", "Fx", 1e-3))])
axs[0].set(title="Longitudinal creep forces", xlabel="Wheelset y [mm]", ylabel="Longitudinal creep force [kN]", xlim=(0, 10), ylim=(-16, 0))
plot_lines(axs[1], [("SIMPACK", s_val("Ty", 1e-3)), ("HZ", o_val("C", "Fy", 1e-3)), ("NH", o_val("B", "Fy", 1e-3))])
axs[1].set(title="Lateral creep forces", xlabel="Wheelset y [mm]", ylabel="Lateral creep force [kN]", xlim=(0, 10), ylim=(-45, 0))
for a in axs:
    a.legend(loc="lower left", fontsize=8.3)
axs[0].annotate(tr("patch2"), xy=(5.0, -2.7), xytext=(5.6, -1.2), fontsize=8, color=INK2,
                arrowprops=dict(arrowstyle="-", color="#9a9a9a", lw=0.8))
axs[1].annotate(tr("patch2"), xy=(5.0, -6.4), xytext=(5.6, -3.0), fontsize=8, color=INK2,
                arrowprops=dict(arrowstyle="-", color="#9a9a9a", lw=0.8))
fig.suptitle(tr("fig5"), fontsize=12, x=0.02, ha="left")
fig.tight_layout()
fig.savefig(os.path.join(FIGS, "fig5.png"))
plt.close(fig)

# ---------- 图 6 ----------
fC1 = load_field("C_29_1")
wB, wC = load_wear("B_29_1"), load_wear("C_29_1")
fig, axs = plt.subplots(2, 2, figsize=(12.0, 8.4), gridspec_kw=dict(height_ratios=[2.1, 1.0]), sharex="col")


def traction(ax, f, title, step):
    yw, x = f["yw"], f["x"]
    on = f["el"] > 0
    pt = np.hypot(f["px"], f["py"])
    ax.contourf(yw, x, on.T.astype(float), levels=[0.5, 1.5], colors=["#f4fbfc"])
    ax.contour(yw, x, on.T.astype(float), levels=[0.5], colors=["#2aa84a"], linewidths=1.2)
    ax.contour(yw, x, (f["el"] == 1).T.astype(float), levels=[0.5], colors=[INK], linewidths=1.5)
    jj = np.arange(0, len(yw), step[0])
    ii = np.arange(0, len(x), step[1])
    Yq, Xq = np.meshgrid(yw[jj], x[ii], indexing="ij")
    # CONTACT 输出的 px、py 作用在钢轨（物体 1）上；论文画的是车轮上的切应力，取反
    U = -f["py"][np.ix_(jj, ii)]
    V = -f["px"][np.ix_(jj, ii)]
    m = on[np.ix_(jj, ii)]
    scale = pt.max() / 1.6  # 最大切应力画成约 1.6 mm 长
    q = ax.quiver(Yq[m], Xq[m], U[m], V[m], angles="xy", scale_units="xy", scale=scale, width=0.0028, color=STICK, headwidth=3.2, headlength=3.6)
    ax.quiverkey(q, 0.86, 0.06, pt.max(), f"{pt.max():.0f} N/mm²", labelpos="N", coordinates="axes", fontproperties=dict(size=8.5))
    (y0, y1), (x0, x1) = crop(f, 1.2)
    ax.set_xlim(y0, y1)
    ax.set_ylim(x1, x0)
    ax.set(title=title, ylabel="← Rolling direction x [mm]")
    ax.grid(False)


traction(axs[0, 0], fB1, tr("nh_1mm"), (2, 2))
traction(axs[0, 1], fC1, tr("hz_1mm"), (3, 3))
ymax = max(wB["slip"].max(), wB["creep"].max(), wC["slip"].max(), wC["creep"].max()) * 1.08
for ax, w in ((axs[1, 0], wB), (axs[1, 1], wC)):
    ax.plot(w["yw"], w["slip"], color=STICK, lw=1.8, label=tr("slipwork"))
    ax.plot(w["yw"], w["creep"], color="#8a8a8a", lw=1.3, ls="--", label=tr("creepwork"))
    ax.set(xlabel=tr("yw_tan"), ylabel="Wear density [N/mm]", ylim=(0, ymax))
    ax.legend(loc="upper right", fontsize=7.8)
axs[1, 0].set_title(tr("wear", wB["slip"].max()), fontsize=9.5)
axs[1, 1].set_title(tr("wear", wC["slip"].max()), fontsize=9.5)
fig.legend(handles=[Line2D([], [], color="#2aa84a", lw=1.2, label=tr("outline")), Line2D([], [], color=INK, lw=1.5, label=tr("stickline")),
                    Line2D([], [], color=STICK, lw=0, marker=r"$\rightarrow$", ms=12, label=tr("arrows"))],
           loc="upper left", ncol=3, fontsize=8.5, bbox_to_anchor=(0.012, 0.968))
fig.suptitle(tr("fig6"), fontsize=12, x=0.02, ha="left")
fig.tight_layout(rect=(0, 0, 1, 0.945))
fig.savefig(os.path.join(FIGS, "fig6.png"))
plt.close(fig)

# ---------- 表格版：图 3、图 5 各曲线的数值 ----------
cols = [
    ("N_SIMPACK_kN", s_val("N", 1e-3)), ("N_Hertz_penPrescribed_kN", o_val("CP", "N", 1e-3)), ("N_nonHertz_penPrescribed_kN", o_val("D", "N", 1e-3)),
    ("pen_SIMPACK_um", s_val("pen_eq", 1e6)), ("pen_Hertz_um", o_val("C", "pen", 1e3)), ("pen_nonHertz_um", o_val("B", "pen", 1e3)),
    ("pmax_SIMPACK_GPa", s_val("pmax", 1e-9)), ("pmax_Hertz_GPa", o_val("C", "pmax", 1e-3)), ("pmax_nonHertz_GPa", o_val("B", "pmax", 1e-3)),
    ("Tx_SIMPACK_kN", s_val("Tx", 1e-3)), ("Tx_Hertz_kN", o_val("C", "Fx", 1e-3)), ("Tx_nonHertz_kN", o_val("B", "Fx", 1e-3)),
    ("Ty_SIMPACK_kN", s_val("Ty", 1e-3)), ("Ty_Hertz_kN", o_val("C", "Fy", 1e-3)), ("Ty_nonHertz_kN", o_val("B", "Fy", 1e-3)),
    ("yw_SIMPACK_mm", s_val("yw", 1e3)), ("zw_SIMPACK_mm", s_val("zw", 1e3)),
]
with open(os.path.join(FIGS, "figure_data.csv"), "w") as f:
    f.write("# 论文算例 2，右轮；CONTACT-rs 由 examples/paper_case2 计算；SIMPACK 值取自 examples/paper_case2/data\n")
    f.write("y_mm,yaw_mrad,patch," + ",".join(c for c, _ in cols) + ",ycp_w_module1_mm,zcp_w_module1_mm\n")
    for t in times:
        for p in (1, 2):
            if (t, p) not in simp:
                continue
            vals = [fn(t, p) for _, fn in cols]
            a = ours.get((t, 1), {}).get("A") if p == 1 else None
            extra = [fnum(a["ycp_w"]), fnum(a["zcp_w"])] if a else [float("nan")] * 2
            f.write(f"{ytl[t]:.2f},{2.4 * ytl[t]:.1f},{p}," + ",".join(f"{v:.4g}" if v is not None else "" for v in vals) + "," + ",".join(f"{v:.3f}" for v in extra) + "\n")
print("图与数值表已写到", FIGS)
