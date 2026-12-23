"""End state of diagonal stripes under a circular drive in the 128 x 128 box (alpha = 0.1).
Reads data/phase_diagram_ramp.csv (drive amplitude raised over two periods). Usage: python figures/fig_phase_diagram.py   (writes figures/phase_diagram.png)
"""
from pathlib import Path
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd

root = Path(__file__).resolve().parent.parent
plt.rcParams.update({"font.size": 9, "axes.labelsize": 9, "axes.titlesize": 9, "xtick.labelsize": 7, "ytick.labelsize": 7,
                     "axes.spines.top": False, "axes.spines.right": False, "savefig.dpi": 400, "savefig.bbox": "tight", "axes.titlelocation": "left"})
d = pd.read_csv(root / "data" / "phase_diagram_ramp.csv")
d["state"] = np.where(d.n_Q == d.n_runs, "Q", np.where(d.n_uniform == d.n_runs, "uniform", np.where(d.n_stripes == d.n_runs, "stripes", "mixed")))
xs = {v: i for i, v in enumerate(sorted(d.w_over_alpha_HD.unique()))}; d["x"] = d.w_over_alpha_HD.map(xs)
s = d[d.state == "stripes"]; q = d[d.state == "Q"]; u = d[d.state == "uniform"]
fig, ax = plt.subplots(figsize=(3.5, 3.0))
ax.axhline(0.740, color="#b0452c", lw=1.0, ls="--", zorder=1); ax.axhline(0.990, color="#8a8a8a", lw=1.0, ls=":", zorder=1)
ax.plot(s.x, s.h_over_HD, "s", ms=5, mfc="white", mec="#444444", mew=1.0, ls="none", zorder=3)
ax.plot(u.x, u.h_over_HD, "x", ms=5, color="#6B6B6B", mew=1.2, ls="none", zorder=3)
ax.plot(q.x, q.h_over_HD, "o", ms=6, color="#1f4e9c", ls="none", zorder=3)
ax.set_xticks(list(xs.values())); ax.set_xticklabels([f"{v:g}" for v in xs]); ax.set_xlim(-0.5, 6.1); ax.set_ylim(0.66, 1.25)
ax.set_xlabel(r"drive frequency over damping, $\omega/\alpha H_D$"); ax.set_ylabel(r"drive amplitude, $h_0/H_D$")
ax.text(4.35, 0.742, "fold field", color="#b0452c", fontsize=8, va="bottom"); ax.text(4.35, 0.992, "conical\nsaturation", color="#6B6B6B", fontsize=8, va="bottom")
for yy, mk, lab, kw in ((1.20, "o", "net $Q>0$", dict(color="#1f4e9c", ms=6)), (1.15, "x", "uniform", dict(color="#6B6B6B", ms=5, mew=1.2)), (1.10, "s", "stripes", dict(mfc="white", mec="#444444", mew=1.0, ms=5))):
    ax.plot([4.55], [yy], mk, **kw); ax.text(4.75, yy, lab, fontsize=8, va="center")
ax.set_title("Net Q appears above the fold field")
fig.savefig(root / "figures" / "phase_diagram.png")
