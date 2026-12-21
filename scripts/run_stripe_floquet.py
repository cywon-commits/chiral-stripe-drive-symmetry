"""Growth rates of y-dependent perturbations of aligned stripes under a circular drive (Floquet exponents).

Stripes (q along x) plus noise 1e-6 are driven by h0 (cos wt, sin wt, 0). The power S_n of the Fourier components
along y (k_y = 2 pi n / N) is sampled once per period; the amplitude growth rate is
lambda_n = ln[S_n(t_b)/S_n(t_a)] / [2 (t_b - t_a)], with t_a after the first 600 time units (at least two periods)
and t_b the last whole period at which the total power is still below 1e-6 (linear regime).
lambda0 = 16, N = 64, alpha = 0.1, dt = 0.05; w and h0 in units of H_D. Writes stripe_floquet.csv.
"""
import csv, math, os, subprocess, tempfile
from concurrent.futures import ThreadPoolExecutor
import numpy as np

ROOT = os.environ.get("CSDS_ROOT") or os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
LAM, ALPHA, DT = 16, 0.1, 0.05
D = math.tan(2 * math.pi / LAM); HD = D * D; N = 4 * LAM
tmp = tempfile.mkdtemp(); exe = os.path.join(tmp, "llg_drive")
subprocess.run(["gcc", "-O3", "-march=native", "-o", exe, os.path.join(ROOT, "src", "c", "llg_drive.c"), "-lm"], check=True)
WS = [0.1, 0.2, 0.35, 0.5, 0.7, 1.0]
HS = [0.3, 0.4, 0.5, 0.55, 0.6, 0.65, 0.7, 0.75, 0.8, 0.9]

def run(job):
    wr, hr = job; w, h = wr * HD, hr * HD; T = 2 * math.pi / w
    nper = max(8, math.ceil(3000 / T)); f = os.path.join(tmp, f"ys_{wr}_{hr}.csv")
    env = dict(os.environ, CSDS_YSPEC=f, CSDS_NOISE="1e-6")
    out = subprocess.run([str(a) for a in [exe, N, D, ALPHA, DT, w, nper, 1, 900, 1, 0, 0, 0, h, 0, 0, 0, h, 0]],
                         check=True, capture_output=True, text=True, env=env).stdout.strip().split(",")
    a = np.loadtxt(f, delimiter=","); t, S = a[:, 0], a[:, 1:]
    ia = max(2, math.ceil(600 / T)); ok = np.where(S.sum(axis=1) < 1e-6)[0]; ib = ok[ok >= ia].max() if (ok >= ia).any() else ia
    if ib - ia < 2: ia = max(1, ib - 2)
    lam = np.log(S[ib] / S[ia]) / (2 * (t[ib] - t[ia])) if ib > ia else np.full(S.shape[1], np.nan)
    return [wr, hr, nper, ia, ib, float(out[5]), float(S.sum(axis=1).max())] + list(lam)

jobs = [(wr, hr) for wr in WS for hr in HS]
with ThreadPoolExecutor(max_workers=os.cpu_count() or 2) as ex: rows = list(ex.map(run, jobs))
with open("stripe_floquet.csv", "w", newline="") as f:
    w_ = csv.writer(f); w_.writerow(["w_over_HD", "h_over_HD", "n_periods", "first_period", "last_period", "Q_final", "S_total_max"] + [f"lambda_n{n}" for n in range(1, 17)]); w_.writerows(rows)
print("largest growth rate, in units of 1e-3 H_D (n of the fastest mode); rows w/H_D, columns h0/H_D =", HS)
for wr in WS:
    line = []
    for hr in HS:
        r = [x for x in rows if x[0] == wr and x[1] == hr][0]; lam = np.array(r[7:]); n = int(np.nanargmax(lam)) + 1
        line.append(f"{lam[n-1]/HD*1e3:+7.1f}({n:2d})")
    print(f"  {wr:4.2f} " + " ".join(line))
print("\nlambda_n / H_D * 1e3 for n = 1, 2, 3, 4, 6, 8 (k_y = 2 pi n / 64):")
for wr in (0.1, 0.2, 0.5):
    for hr in (0.5, 0.6, 0.7, 0.8):
        r = [x for x in rows if x[0] == wr and x[1] == hr][0]; lam = np.array(r[7:]) / HD * 1e3
        print(f"  w = {wr:4.2f} h0 = {hr:4.2f}: " + " ".join(f"{lam[n-1]:+7.2f}" for n in (1, 2, 3, 4, 6, 8)) + f"   window periods {r[3]}-{r[4]}, Q_final {r[5]:+.0f}")
