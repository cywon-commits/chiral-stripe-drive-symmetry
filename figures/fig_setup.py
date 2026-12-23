"""Fig. 1 (schematic): (a) stripe state and the in-plane field; (b) action of a vertical mirror on the three kinds of drive.
No data are read. Usage: python figures/fig_setup.py   (writes figures/setup.png)
"""
import math
from pathlib import Path
import numpy as np
from matplotlib.patches import FancyArrowPatch, Circle, Arc
from style import plt, BLUE, ORANGE, GREY, DARK, letter
root = Path(__file__).resolve().parent.parent

def arrow(ax, p0, p1, color=DARK, lw=1.2, style="-|>", rad=0.0, ms=8):
    ax.add_patch(FancyArrowPatch(p0, p1, arrowstyle=style, mutation_scale=ms, lw=lw, color=color, connectionstyle=f"arc3,rad={rad}", shrinkA=0, shrinkB=0, zorder=5))
def out_of_plane(ax, c, up, color, r=0.2):
    ax.add_patch(Circle(c, r, fc="white", ec=color, lw=1.1, zorder=5))
    if up: ax.add_patch(Circle(c, r * 0.28, fc=color, ec=color, zorder=6))
    else:
        d = r * 0.62; ax.plot([c[0] - d, c[0] + d], [c[1] - d, c[1] + d], color=color, lw=1.1, zorder=6); ax.plot([c[0] - d, c[0] + d], [c[1] + d, c[1] - d], color=color, lw=1.1, zorder=6)
def rotation(ax, c, ccw, color, r=0.42):
    ax.add_patch(Arc(c, 2 * r, 2 * r, theta1=20, theta2=320, color=color, lw=1.3, zorder=5))
    a = math.radians(320 if ccw else 20); p = (c[0] + r * math.cos(a), c[1] + r * math.sin(a)); s = 1 if ccw else -1
    t = (-math.sin(a) * s, math.cos(a) * s); arrow(ax, (p[0] - 0.02 * t[0], p[1] - 0.02 * t[1]), (p[0] + 0.1 * t[0], p[1] + 0.1 * t[1]), color=color, lw=1.3)

def draw():
    fig, (a, b) = plt.subplots(1, 2, figsize=(7.2, 2.9), gridspec_kw={"width_ratios": [1, 1.75], "wspace": 0.08})
    # panel a: stripes with q horizontal, in-plane field at angle psi
    x = np.linspace(-2.2, 2.2, 400); X, Y = np.meshgrid(x, x)
    a.imshow(np.cos(2 * np.pi * X), extent=(-2.2, 2.2, -2.2, 2.2), cmap="PuOr", vmin=-1.6, vmax=1.6, origin="lower", interpolation="bilinear")
    arrow(a, (-1.9, -1.85), (-0.95, -1.85)); a.text(-0.85, -1.85, r"$\mathbf{q}$", va="center", fontsize=9)
    arrow(a, (-1.9, -1.85), (-1.9, -0.9)); a.text(-1.9, -0.78, r"$\hat s$", ha="center", va="bottom", fontsize=9)
    psi = math.radians(40); tip = (1.45 * math.cos(psi), 1.45 * math.sin(psi))
    a.plot([0, 1.6], [0, 0], color=DARK, lw=0.7, ls=(0, (3, 2)), zorder=4); arrow(a, (0, 0), tip, lw=1.8, ms=11)
    a.add_patch(Arc((0, 0), 1.1, 1.1, theta1=0, theta2=40, color=DARK, lw=0.9, zorder=5)); a.text(0.72, 0.2, r"$\psi$", fontsize=9, va="center")
    a.text(tip[0] + 0.08, tip[1] + 0.05, r"$\mathbf{h}(t)$", fontsize=9, va="bottom")
    a.add_patch(Arc((0, 0), 3.3, 3.3, theta1=52, theta2=118, color=DARK, lw=0.9, zorder=5)); arrow(a, (-0.76, 1.47), (-0.86, 1.41), lw=0.9, ms=7)
    a.text(-0.2, 1.78, r"$\omega t$", fontsize=9, ha="center", va="bottom")
    a.text(0.0, -2.38, r"$m_z$ of the stripe state; wavelength $2\pi/q_0$", fontsize=8, ha="center", va="top", color="#444444")
    a.set_xlim(-2.2, 2.2); a.set_ylim(-2.2, 2.2); a.set_xticks([]); a.set_yticks([])
    for s in a.spines.values(): s.set_visible(False)
    a.set_title("Stripes in a uniform in-plane field"); letter(a, "a", dx=-0.1)
    # panel b: mirror action
    b.set_xlim(-0.6, 10.8); b.set_ylim(0, 6.9); b.axis("off")
    cols = (2.7, 5.7, 9.0)
    for xx, h in zip(cols, ("drive", r"mirror image ($Q\to -Q$)", "rule")): b.text(xx, 5.75, h, ha="center", va="center", fontsize=9, color="#444444")
    b.plot([0.1, 10.7], [5.35, 5.35], color="#B0B0B0", lw=0.7)
    rows = (4.45, 2.85, 1.15)
    # linear, field in the mirror plane
    b.text(0.1, rows[0], "linear", va="center", fontsize=9)
    arrow(b, (cols[0] - 0.55, rows[0]), (cols[0] + 0.55, rows[0]), color=GREY, style="<|-|>", lw=1.4)
    arrow(b, (cols[1] - 0.55, rows[0]), (cols[1] + 0.55, rows[0]), color=GREY, style="<|-|>", lw=1.4)
    b.text(cols[1], rows[0] - 0.5, "same drive, half a period later", ha="center", va="center", fontsize=8, color="#555555")
    b.text(cols[2], rows[0], r"$\langle Q\rangle = 0$", ha="center", va="center", fontsize=9)
    # static bias along z plus oscillating z field
    b.text(0.1, rows[1], "biased", va="center", fontsize=9)
    out_of_plane(b, (cols[0] - 0.3, rows[1]), True, BLUE); out_of_plane(b, (cols[0] + 0.3, rows[1]), True, GREY)
    out_of_plane(b, (cols[1] - 0.3, rows[1]), False, ORANGE); out_of_plane(b, (cols[1] + 0.3, rows[1]), False, GREY)
    b.text(cols[0], rows[1] - 0.52, r"$H_z$,  $h_z\cos\omega t$", ha="center", va="center", fontsize=8, color="#555555")
    b.text(cols[1], rows[1] - 0.52, r"$-H_z$,  $-h_z\cos\omega t$", ha="center", va="center", fontsize=8, color="#555555")
    b.text(cols[2], rows[1], r"$\langle Q\rangle_{H_z} = -\langle Q\rangle_{-H_z}$", ha="center", va="center", fontsize=9)
    # circular
    b.text(0.1, rows[2], "circular", va="center", fontsize=9)
    rotation(b, (cols[0], rows[2]), True, BLUE); rotation(b, (cols[1], rows[2]), False, ORANGE)
    b.text(cols[0], rows[2], "+", ha="center", va="center", fontsize=9, color=BLUE); b.text(cols[1], rows[2], "\u2212", ha="center", va="center", fontsize=9, color=ORANGE)
    b.text(cols[2], rows[2], r"$\langle Q\rangle_{+} = -\langle Q\rangle_{-}$", ha="center", va="center", fontsize=9)
    for xx in (0.5 * (cols[0] + cols[1]),):
        for y in rows: arrow(b, (xx - 0.42, y), (xx + 0.42, y), color="#8A8A8A", lw=0.8, ms=7); b.text(xx, y + 0.2, r"$\sigma_v$", ha="center", va="bottom", fontsize=8, color="#555555")
    b.text(0.1, 6.55, "A vertical mirror reverses the skyrmion number", fontsize=9, va="bottom"); letter(b, "b", dx=-0.03)
    return fig
if __name__ == "__main__":
    draw().savefig(root / "figures" / "setup.png")
