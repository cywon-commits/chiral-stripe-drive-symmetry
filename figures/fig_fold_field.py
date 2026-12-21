"""Fold field of the stripe state against the field angle: lattice values and the two circle ansatz curves.
Reads data/fold_circle_ansatz.csv, fold_circle_ansatz_distorted.csv, stripe_fold_field_lam16.csv, stripe_fold_field_lam32.csv.
Usage: python figures/fig_fold_field.py   (writes figures/fold_field.png)
"""
from pathlib import Path
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import pandas as pd

root = Path(__file__).resolve().parent.parent; data = root / "data"
plt.rcParams.update({"font.size": 9, "axes.labelsize": 9, "axes.titlesize": 9, "xtick.labelsize": 7, "ytick.labelsize": 7,
                     "axes.spines.top": False, "axes.spines.right": False, "savefig.dpi": 400, "savefig.bbox": "tight", "axes.titlelocation": "left"})
a = pd.read_csv(data / "fold_circle_ansatz.csv"); d = pd.read_csv(data / "fold_circle_ansatz_distorted.csv")
l16 = pd.read_csv(data / "stripe_fold_field_lam16.csv"); l32 = pd.read_csv(data / "stripe_fold_field_lam32.csv")
fig, ax = plt.subplots(figsize=(3.5, 2.8))
ax.plot(a.psi_deg, a.b_fold_ansatz, color="#8a8a8a", lw=1.2, ls="--")
ax.plot(d.psi_deg, d.b_fold, color="#1f4e9c", lw=1.6)
ax.plot(l16.psi_deg, l16.h_fold_over_HD, "s", ms=3.5, mfc="white", mec="#444444", mew=0.9, ls="none")
ax.plot(l32.psi_deg, l32.h_fold_over_HD, "o", ms=3.8, color="#111111", ls="none")
ax.text(47, 0.652, "rigid circle", color="#6B6B6B", fontsize=8); ax.text(26, 0.86, "circle with\ndistortion", color="#1f4e9c", fontsize=8, ha="center")
ax.plot([71], [0.715], "o", ms=3.8, color="#111111"); ax.text(73, 0.715, r"lattice, $\lambda_0=32$", fontsize=8, va="center")
ax.plot([71], [0.675], "s", ms=3.5, mfc="white", mec="#444444", mew=0.9); ax.text(73, 0.675, r"lattice, $\lambda_0=16$", fontsize=8, va="center")
ax.set_xlabel(r"field angle from $\mathbf{q}$, $\psi$ (deg)"); ax.set_ylabel(r"field where stripes end, $h/H_D$")
ax.set_xlim(-2, 99); ax.set_ylim(0.6, 1.08); ax.set_xticks([0, 30, 60, 90])
ax.set_title("Stripes end earliest in an oblique field")
fig.savefig(root / "figures" / "fold_field.png")
