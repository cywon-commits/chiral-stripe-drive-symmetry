"""Fig. 3: decay and transient growth of perturbations of the uniform rotating state, measured against Eq. (4).
Reads data/stage2_uniform.csv, data/stage2_traces.csv and data/uniform_nonlinear.csv (64 x 64 sites, D = tan(2 pi / 16), alpha = 0.1).
Usage: python figures/fig_uniform_state.py   (writes figures/uniform_state.png)
"""
from pathlib import Path
import numpy as np, pandas as pd
from style import plt, BLUE, ORANGE, GREY, DARK, letter
root = Path(__file__).resolve().parent.parent
def draw():
    u = pd.read_csv(root / "data" / "stage2_uniform.csv"); t = pd.read_csv(root / "data" / "stage2_traces.csv"); t = t[t.h_over_HD == 0.3]
    fig, (a, b) = plt.subplots(1, 2, figsize=(7.2, 2.7), gridspec_kw={"wspace": 0.42})
    lo = u[u.B_over_HD < 1]; hi = u[u.B_over_HD >= 1]
    a.plot([-48, -6], [-48, -6], color="#B0B0B0", lw=0.8, zorder=1)
    a.plot(hi.ln_V_ratio_predicted, hi.ln_V_ratio_measured, "o", ms=3.6, color=DARK, ls="none", label=r"$B > H_D$")
    a.plot(lo.ln_V_ratio_predicted, lo.ln_V_ratio_measured, "s", ms=3.8, mfc="white", mec=ORANGE, mew=1.0, ls="none", label=r"$B < H_D$")
    a.set_xlabel(r"predicted $\ln[V(t_{\rm end})/V(0)]$"); a.set_ylabel(r"measured $\ln[V(t_{\rm end})/V(0)]$")
    a.set_xlim(-48, -6); a.set_ylim(-48, -6); a.set_aspect("equal"); a.legend(loc="upper left", handletextpad=0.2)
    a.set_title("Uniform rotating state decays everywhere"); letter(a, "a", dx=-0.3)
    hs = []
    for w, col, mk in ((0.005, ORANGE, "^"), (0.01, BLUE, "s"), (0.02, GREY, "o")):
        d = t[t.w_over_HD == w].sort_values("t"); per = (d.t * w * (np.tan(2 * np.pi / 16) ** 2) / (2 * np.pi)).to_numpy()
        k = per <= 0.76; meas = np.log(d.V / d.V.iloc[0]).to_numpy()
        b.plot(per[k], d.ln_V_ratio_predicted.to_numpy()[k], color=col, lw=1.2)
        b.plot(per[k], meas[k], mk, ms=3.6, mfc="white", mec=col, mew=0.9, ls="none")
        hs.append(b.plot([], [], mk, ms=3.6, mfc="white", mec=col, mew=0.9, color=col, lw=1.2, ls="-", label=rf"$\omega = {w:g}\,H_D$")[0])
    nl = pd.read_csv(root / "data" / "uniform_nonlinear.csv"); nl = nl[(nl.case == "amplitude") & (nl.noise == 1e-7) & (nl.t_over_period <= 0.76)]
    b.plot(nl.t_over_period, nl.ln_V_ratio, "s", ms=2.6, color=BLUE, mew=0, ls="none", zorder=4)
    first = b.legend(handles=hs, loc="upper right", handletextpad=0.4, borderaxespad=0.1); b.add_artist(first)
    b.legend(handles=[plt.Line2D([], [], color=DARK, lw=1.2, label="Eq. (4)"), plt.Line2D([], [], marker="o", ms=3.6, mfc="white", mec=DARK, mew=0.9, ls="none", label=r"simulation, noise $10^{-4}$"), plt.Line2D([], [], marker="s", ms=2.6, color=BLUE, mew=0, ls="none", label=r"noise $10^{-7}$, $\omega = 0.01\,H_D$")], loc="lower left", handletextpad=0.4)
    b.set_xlabel(r"time (drive periods)"); b.set_ylabel(r"$\ln[V(t)/V(0)]$"); b.set_xlim(0, 0.8); b.set_ylim(-48, 48)
    b.set_title(r"Transient growth, $h_0 = 0.3\,H_D$"); letter(b, "b", dx=-0.2)
    return fig
if __name__ == "__main__":
    draw().savefig(root / "figures" / "uniform_state.png")
