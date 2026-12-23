"""Fig. 4: (a) loops traced by the stripe state on the spin sphere in an oblique field; (b) equilibrium field,
metastability limit (fold field) and circle ansatz against the field angle.
Reads data/equilibrium_vs_fold.csv and data/fold_circle_ansatz_distorted.csv; panel (a) relaxes the lam0 = 32 chain
with scripts/fold_continuum.py at psi = 40 deg.
Usage: python figures/fig_fold_and_equilibrium.py   (writes figures/fold_and_equilibrium.png)
"""
import math, sys
from pathlib import Path
import numpy as np, pandas as pd
from style import plt, BLUE, ORANGE, GREY, DARK, letter
root = Path(__file__).resolve().parent.parent; sys.path.insert(0, str(root / "scripts"))
import fold_continuum as fc
def loops(psi=40.0, fields=(0.0, 0.4, 0.7), L=32):
    p, D, Mp, self_c, qhat, lam = fc.setup("axis", L); u = np.arange(L)
    m = -np.outer(np.sin(p * u), fc.EX) + np.outer(np.cos(p * u), fc.EZ)
    d = math.cos(math.radians(psi)) * fc.EX + math.sin(math.radians(psi)) * fc.EY; out = []
    for b in np.arange(0.0, max(fields) + 1e-9, 0.05):  # follow the state up in small field steps
        if b: m, _ = fc.relax(m + (1e-4 * np.random.default_rng(1).normal(size=m.shape) if b < 0.06 else 0), Mp, self_c, b * D * D * d, tol=1e-9)
        if min(abs(b - f) for f in fields) < 1e-9: out.append(m.copy())
    return d, out
def draw():
    t = pd.read_csv(root / "data" / "equilibrium_vs_fold.csv"); an = pd.read_csv(root / "data" / "fold_circle_ansatz_distorted.csv")
    fig, (a, b) = plt.subplots(1, 2, figsize=(7.2, 2.9), gridspec_kw={"width_ratios": [1, 1.45], "wspace": 0.3})
    # panel a: orthographic view of the spin sphere, axes (q, s, z)
    az, el = math.radians(-62), math.radians(24)
    v = np.array([math.cos(el) * math.cos(az), math.cos(el) * math.sin(az), math.sin(el)]); r = np.cross(fc.EZ, v); r /= np.linalg.norm(r); up = np.cross(v, r)
    th = np.linspace(0, 2 * np.pi, 400); a.plot(np.cos(th), np.sin(th), color="#B0B0B0", lw=0.8)
    d, ms = loops()
    for m, col, lab in zip(ms, (GREY, BLUE, ORANGE), ("0", "0.4", "0.7")):
        mm = np.vstack([m, m[:1]]); x, y, front = mm @ r, mm @ up, mm @ v > 0
        for i in range(len(mm) - 1):
            f = front[i] and front[i + 1]
            a.plot(x[i:i + 2], y[i:i + 2], color=col, lw=1.6 if f else 0.8, ls="-" if f else (0, (2, 1.5)), solid_capstyle="round")
        i = int(np.argmin(y)); xt = {"0": -1.0, "0.4": -0.05, "0.7": 0.95}[lab]
        a.annotate(rf"$h = {lab}\,H_D$" if lab != "0" else r"$h = 0$", xy=(x[i], y[i]), xytext=(xt, -1.32), color=col if col != GREY else "#555555", fontsize=8,
                   ha="center", va="top", arrowprops=dict(arrowstyle="-", color=col, lw=0.6, shrinkA=1, shrinkB=2))
    a.annotate("", xy=(d @ r, d @ up), xytext=(0, 0), arrowprops=dict(arrowstyle="-|>", color=DARK, lw=1.0, shrinkA=0, shrinkB=0))
    a.text(d @ r + 0.04, d @ up - 0.1, r"$\mathbf{h}$", fontsize=9)
    for e, lab in ((fc.EX, r"$\hat q$"), (fc.EY, r"$\hat s$"), (fc.EZ, r"$\hat z$")):
        o = np.array([1.1, 0.35]); a.annotate("", xy=o + 0.32 * np.array([e @ r, e @ up]), xytext=o, arrowprops=dict(arrowstyle="-", color="#6B6B6B", lw=0.8))
        a.text(*(o + 0.42 * np.array([e @ r, e @ up])), lab, fontsize=8, color="#555555", ha="center", va="center")
    a.set_xlim(-1.6, 1.6); a.set_ylim(-1.6, 1.15); a.set_aspect("equal"); a.axis("off")
    a.set_title(r"Loop on the spin sphere, $\psi = 40^\circ$"); letter(a, "a", dx=-0.12, dy=1.03)
    # panel b
    f = t.dropna(subset=["h_fold_over_HD"])
    b.fill_between(f.psi_deg, f.h_eq_over_HD, f.h_fold_over_HD, color="#DCE6F2", lw=0, zorder=1)
    b.plot(an.psi_deg, an.b_fold, color=GREY, lw=1.1, ls=(0, (4, 2)), zorder=2)
    b.plot(t.psi_deg, t.h_eq_over_HD, "-s", color=DARK, lw=1.0, ms=3.2, mfc="white", mew=0.9, zorder=3)
    b.plot(f.psi_deg, f.h_fold_over_HD, "-o", color=BLUE, lw=1.4, ms=3.6, zorder=4)
    b.text(8, 1.0, "metastability limit\n(fold field)", color=BLUE, fontsize=8, va="center")
    b.text(30, 0.612, "equilibrium transition", color=DARK, fontsize=8, va="top")
    b.text(21, 0.685, "stripes\nmetastable", color="#44628C", fontsize=8, ha="center", va="center")
    b.annotate("circle ansatz", xy=(57, 0.825), xytext=(47, 0.93), color="#555555", fontsize=8, ha="center", arrowprops=dict(arrowstyle="-", color="#6B6B6B", lw=0.6, shrinkA=1, shrinkB=1))
    b.set_xlabel(r"field angle from $\mathbf{q}$, $\psi$ (deg)"); b.set_ylabel(r"static in-plane field, $h/H_D$")
    b.set_xlim(-2, 92); b.set_ylim(0.57, 1.08); b.set_xticks([0, 30, 60, 90])
    b.set_title("Stripes outlive the equilibrium transition"); letter(b, "b", dx=-0.15)
    return fig
if __name__ == "__main__":
    draw().savefig(root / "figures" / "fold_and_equilibrium.png")
