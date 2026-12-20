"""Figure: response of aligned stripes to a circularly polarised drive in the (w, h0) plane.

Reads circular_map.csv (argument 1, default data/circular_map.csv next to this repository's root)
and writes circular_map.png in the current directory.
"""
import csv
import os
import sys

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np

try:  # optional styling/check helpers; the figure is drawn without them if absent
    exec(open(os.environ["CS_PLUGINS"] + "/claude-science/skills/sci-core-figure-style/kernel.py", "rb").read())
except (KeyError, OSError):
    apply_figure_style = set_frame = panel_letter = check_figure = lambda *a, **k: {}
    plt.rcParams.update({"font.size": 9, "axes.titlesize": 9, "axes.labelsize": 9, "xtick.labelsize": 7,
                         "ytick.labelsize": 7, "legend.fontsize": 8, "savefig.dpi": 400, "savefig.bbox": "tight"})

ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__))) if "__file__" in globals() else os.environ.get("CSDS_ROOT", ".")
path = sys.argv[1] if len(sys.argv) > 1 and sys.argv[1].endswith(".csv") else os.path.join(ROOT, "data", "circular_map.csv")
rows = [{k: float(v) for k, v in r.items()} for r in csv.DictReader(open(path))]
ws = sorted({r["w_over_HD"] for r in rows})
hs = sorted({r["h_over_HD"] for r in rows})
CELLS = 16.0  # system area in units of lambda0^2

q = np.full((len(hs), len(ws)), np.nan)
kind = np.empty((len(hs), len(ws)), dtype=object)
uni = []
for i, h in enumerate(hs):
    for j, w in enumerate(ws):
        r = [x for x in rows if x["w_over_HD"] == w and x["h_over_HD"] == h]
        qm = np.mean([x["Q_mean"] for x in r])
        if max(x["max_angle_deg"] for x in r) < 5:
            kind[i, j] = "U"
            uni.append((-w / np.hypot(w, h), np.mean([x["mz_mean"] for x in r])))
        elif not any(x["Q_max"] - x["Q_min"] > 0.5 or abs(x["Q_mean"]) > 0.25 for x in r):
            kind[i, j] = "S"
        else:
            kind[i, j] = "Q"
            q[i, j] = qm / CELLS
uni = np.array(uni)
print("uniform cells:", len(uni), " max |m_z - prediction| =", f"{np.abs(uni[:, 1] - uni[:, 0]).max():.4f}")
print("cells with Q events:", int((kind == "Q").sum()), " stripe cells:", int((kind == "S").sum()))
print("Q per lambda0^2: min", f"{np.nanmin(q):.2f}", "max", f"{np.nanmax(q):.2f}")

# Shows: Circular-drive map: (a) heat map, drive frequency across, drive amplitude up, cells marked S (stripes, Q = 0), U (uniform rotating state) or coloured by mean skyrmion number per stripe-period area; (b) scatter of measured against predicted m_z for the uniform cells with the line of equality.
# Methods:
# 1. Lattice LLG with exchange and interfacial DMI, stripe period 16 sites, 64 x 64 sites, damping 0.1, started from aligned stripes with small noise.
# 2. Circularly polarised in-plane field of amplitude h0 and frequency w, both in units of H_D = D^2/J; 3 seeds per cell.
# 3. Skyrmion number averaged over the second half of each run (at least 20 periods and 3000 time units), then over seeds, divided by 16 stripe-period areas.
# 4. A cell is U if neighbouring spins never differ by more than 5 degrees, S if the skyrmion number never changes, otherwise coloured.
# 5. Panel b compares the mean m_z of U cells with -w / sqrt(w^2 + h0^2), the direction of the rotating-frame field.
apply_figure_style()
fig, (ax, bx) = plt.subplots(1, 2, figsize=(7.2, 3.3), gridspec_kw={"width_ratios": [1.55, 1], "wspace": 0.62})
im = ax.imshow(q, origin="lower", cmap="RdBu_r", vmin=-1, vmax=1, aspect="auto")
for i in range(len(hs)):
    for j in range(len(ws)):
        if kind[i, j] == "Q":
            ax.text(j, i, f"{q[i, j]:.2f}", ha="center", va="center", fontsize=7,
                    color="white" if abs(q[i, j]) > 0.55 else "black")
        else:
            if kind[i, j] == "U":
                ax.add_patch(plt.Rectangle((j - 0.5, i - 0.5), 1, 1, facecolor="#D9D9D9", edgecolor="none"))
            ax.text(j, i, kind[i, j], ha="center", va="center", fontsize=7, color="#3A3A3A")
ax.set_xticks(range(len(ws)), [f"{w:g}" for w in ws])
ax.set_yticks(range(len(hs)), [f"{h:g}" for h in hs])
ax.set_xlabel(r"drive frequency $\omega / H_D$")
ax.set_ylabel(r"drive amplitude $h_0 / H_D$")
ax.set_title(r"Net skyrmion number appears in an amplitude band for $\omega \leq H_D$")
cb = fig.colorbar(im, ax=ax, fraction=0.046, pad=0.03, ticks=[-1, -0.5, 0, 0.5, 1])
cb.set_label(r"$\langle Q \rangle$ per $\lambda_0^2$")
ax.text(0.0, -0.27, "S: stripes, Q = 0    U: uniform rotating state", transform=ax.transAxes, fontsize=8, color="#3A3A3A")
panel_letter(ax, "a", dx=-0.2)

lim = [-0.75, 0.0]
bx.plot(lim, lim, color="#6B6B6B", lw=0.8, zorder=1)
bx.scatter(uni[:, 0], uni[:, 1], s=18, facecolor="white", edgecolor="#1F4E79", linewidth=1.0, zorder=2)
bx.set_xlim(lim); bx.set_ylim(lim)
bx.margins(0.04)
bx.set_xlabel(r"predicted $-\omega/\sqrt{\omega^2+h_0^2}$")
bx.set_ylabel(r"measured $\langle m_z \rangle$")
bx.set_title("Uniform state follows the\nrotating-frame field")
bx.text(0.05, 0.9, f"n = {len(uni)} cells", transform=bx.transAxes, fontsize=8, color="#3A3A3A")
bx.set_aspect("equal")
panel_letter(bx, "b", dx=-0.38)
fig.savefig("circular_map.png")
check_figure(fig, "circular_map.png", final_width_in=7.2, min_pt=7)
plt.close(fig)
