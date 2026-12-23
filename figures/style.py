"""Shared matplotlib settings for the figures of Paper I (one journal column = 3.5 in, page width = 7.2 in)."""
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
plt.rcParams.update({"font.size": 9, "axes.labelsize": 9, "axes.titlesize": 9, "legend.fontsize": 8, "xtick.labelsize": 7, "ytick.labelsize": 7,
                     "axes.spines.top": False, "axes.spines.right": False, "xtick.direction": "out", "ytick.direction": "out",
                     "legend.frameon": False, "axes.titlelocation": "left", "axes.titleweight": "regular",
                     "savefig.dpi": 400, "savefig.bbox": "tight", "pdf.fonttype": 42, "ps.fonttype": 42})
BLUE, ORANGE, GREY, DARK = "#0072B2", "#D55E00", "#6B6B6B", "#111111"
def letter(ax, s, dx=-0.16, dy=1.03):
    ax.text(dx, dy, s, transform=ax.transAxes, fontsize=10, fontweight="bold", va="bottom", ha="left")
