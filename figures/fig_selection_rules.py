"""Fig. 2: mean skyrmion number per drive, from stripes and from random initial states.
Reads data/selection_rules_diag_runs.csv (64 x 64 sites, alpha = 0.1, omega = 0.5 H_D, six runs per drive).
Usage: python figures/fig_selection_rules.py   (writes figures/selection_rules.png)
"""
from pathlib import Path
import numpy as np, pandas as pd
from style import plt, BLUE, ORANGE, GREY, letter
root = Path(__file__).resolve().parent.parent
PANELS = [("stripes", "From stripes", [("none", "no drive"), ("linear z 0.8", r"linear along $z$, 0.8"), ("linear z 1.2", r"linear along $z$, 1.2"),
                                       ("linear along q 0.9", r"linear along $\mathbf{q}$, 0.9"), ("linear along stripes 0.9", "linear along stripes, 0.9"),
                                       ("circular + 0.9", "circular +, 0.9"), ("circular - 0.9", "circular \u2212, 0.9")]),
          ("random", "From random states", [("none", "no drive"), ("linear z 0.8", r"linear along $z$, 0.8"),
                                            ("static +Hz 0.35", r"static $+H_z$, 0.35"), ("static -Hz 0.35", r"static $-H_z$, 0.35"),
                                            ("bias +Hz +cos", r"$+H_z$ and $+h_z\cos\omega t$"), ("bias -Hz -cos (mirror partner)", r"$-H_z$ and $-h_z\cos\omega t$"),
                                            ("circular + 0.9", "circular +, 0.9"), ("circular - 0.9", "circular \u2212, 0.9")])]
def draw():
    r = pd.read_csv(root / "data" / "selection_rules_diag_runs.csv"); r = r[r.alpha == 0.1]
    fig, axes = plt.subplots(1, 2, figsize=(7.2, 2.7), sharex=True, gridspec_kw={"wspace": 0.75})
    rng = np.random.default_rng(0)
    for ax, (start, title, drives), lab in zip(axes, PANELS, "ab"):
        for i, (key, name) in enumerate(drives):
            q = r[(r.start == start) & (r.drive == key)].Q_mean.to_numpy(); m = q.mean(); s = q.std(ddof=1) / np.sqrt(len(q))
            col, mk = (ORANGE, "^") if m > 1.5 else (BLUE, "v") if m < -1.5 else (GREY, "o")
            ax.plot(q, i + rng.uniform(-0.16, 0.16, len(q)), "o", ms=2.6, color=col, alpha=0.35, mew=0, zorder=2)
            ax.errorbar(m, i, xerr=s, fmt=mk, ms=5, color=col, mec="black", mew=0.6, ecolor="black", elinewidth=0.9, capsize=2, zorder=3)
        ax.axvline(0, color="#B0B0B0", lw=0.7, zorder=1)
        ax.set_yticks(range(len(drives))); ax.set_yticklabels([n for _, n in drives], fontsize=8); ax.invert_yaxis()
        ax.set_ylim(len(drives) - 0.5, -0.5); ax.set_title(title); ax.set_xlabel(r"skyrmion number $Q$, mean over the run")
        ax.tick_params(axis="y", length=0); letter(ax, lab, dx=-0.62 if lab == "a" else -0.72)
    axes[0].set_xlim(-12, 12)
    return fig
if __name__ == "__main__":
    draw().savefig(root / "figures" / "selection_rules.png")
