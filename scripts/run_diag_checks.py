"""Checks with stripes along the lattice diagonal, the orientation of lowest helix energy on the square lattice.

q = (p, p) with p = 2 pi / 32, D = sqrt(2) tan p, wavelength 32 / sqrt(2) = 22.6 sites, N = 64, alpha = 0.1, dt = 0.05.
H_D = D^2 / J; conical saturation h_sat = 4 (sqrt(1 + D^2/2) - 1).
(a) no field: growth rates of modulations along the stripes (wavenumber k_s = 2 pi n / (N sqrt 2) = (n/4) q0);
(b) circular drive, noise 1e-8: growth rates, window from max(2 periods, 1300 time units) to the last period with
    total power below 1e-9; modes that have decayed to round-off are left blank;
(c) circular drive, noise 1e-3: Q averaged over the second half of the run and final spin variance V.
Writes diag_floquet.csv and diag_map.csv.
"""
import csv, math, os, subprocess, tempfile
from concurrent.futures import ThreadPoolExecutor
import numpy as np

ROOT = os.environ.get("CSDS_ROOT") or os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
P = 2 * math.pi / 32; D = math.sqrt(2) * math.tan(P); HD = D * D; N = 64; ALPHA, DT = 0.1, 0.05
HSAT = 4 * (math.sqrt(1 + D * D / 2) - 1)
tmp = tempfile.mkdtemp(); exe = os.path.join(tmp, "llg_drive")
subprocess.run(["gcc", "-O3", "-march=native", "-o", exe, os.path.join(ROOT, "src", "c", "llg_drive.c"), "-lm"], check=True)
print(f"D = {D:.5f}, H_D = {HD:.5f}, h_sat = {HSAT/HD:.4f} H_D; helix energy per site: diagonal {-2*math.sqrt(1+D*D/2):.6f}, axis {-1-math.sqrt(1+D*D):.6f}")

def floquet(job):
    wr, hr = job; w = wr * HD; h = hr * HD; T = 2 * math.pi / w
    nper = max(8, math.ceil(6500 / T)); f = os.path.join(tmp, f"ys_{wr}_{hr}.csv")
    env = dict(os.environ, CSDS_YSPEC=f, CSDS_NOISE="1e-8", CSDS_DIAG="1")
    out = subprocess.run([str(a) for a in [exe, N, D, ALPHA, DT, w, nper, 1, 900, 4, 0, 0, 0, h, 0, 0, 0, h, 0]], check=True, capture_output=True, text=True, env=env).stdout.split(",")
    a = np.loadtxt(f, delimiter=","); t, S = a[:, 0], a[:, 1:]
    ia = max(2, math.ceil(1300 / T)); ok = np.where(S.sum(1) < 1e-9)[0]; ok = ok[ok >= ia]
    if len(ok) < 2: ia = 1; ok = np.where(S.sum(1) < 1e-9)[0]; ok = ok[ok >= ia]
    ib = ok.max() if len(ok) else ia
    lam = np.log(S[ib] / S[ia]) / (2 * (t[ib] - t[ia])) if ib > ia else np.full(16, np.nan)
    lam = np.where(S[ib] < 1e-29, np.nan, lam)
    return [wr, hr, nper, ia, ib, float(out[5]), float(S.sum(1).max())] + list(lam)
def qmap(job):
    wr, hr = job; w = wr * HD; h = hr * HD; T = 2 * math.pi / w
    nper = max(20, math.ceil(6500 / T)); nper += nper % 2
    out = subprocess.run([str(a) for a in [exe, N, D, ALPHA, DT, w, nper, nper // 2, 901, 4, 0, 0, 0, h, 0, 0, 0, h, 0]], check=True, capture_output=True, text=True).stdout.split(",")
    o = [float(x) for x in out]
    return [wr, hr, nper, o[1], o[2], o[5], o[6], o[9]]

WF = [0.0, 0.2, 0.5, 1.0]; HF = [0.6, 0.65, 0.7, 0.75, 0.8, 0.85]
jobs = [(0.2, 0.0)] + [(wr, hr) for wr in WF[1:] for hr in HF]
WM = [0.2, 0.5, 1.0]; HM = [0.6, 0.7, 0.8, 0.9, 1.0, 1.2]
with ThreadPoolExecutor(max_workers=os.cpu_count() or 2) as ex:
    rf = list(ex.map(floquet, jobs)); rm = list(ex.map(qmap, [(wr, hr) for wr in WM for hr in HM]))
with open("diag_floquet.csv", "w", newline="") as f:
    w_ = csv.writer(f); w_.writerow(["w_over_HD", "h_over_HD", "n_periods", "first_period", "last_period", "Q_final", "S_total_max"] + [f"lambda_n{n}" for n in range(1, 17)]); w_.writerows(rf)
with open("diag_map.csv", "w", newline="") as f:
    w_ = csv.writer(f); w_.writerow(["w_over_HD", "h_over_HD", "n_periods", "Q_mean", "Q_std", "Q_final", "mz_mean", "V_final"]); w_.writerows(rm)
print("\n(a),(b) growth rate * 1e3 / H_D for n = 1, 2, 3, 4, 6, 8, 12; then the largest and its n; window; Q_final")
for r in rf:
    lam = np.array(r[7:]) / HD * 1e3; n = int(np.nanargmax(lam)) + 1 if np.isfinite(lam).any() else 0
    lab = "no field        " if r[1] == 0 else f"w = {r[0]:4.2f} h0 = {r[1]:4.2f}"
    print(f"  {lab}: " + " ".join(f"{lam[k-1]:+7.2f}" for k in (1, 2, 3, 4, 6, 8, 12)) + f"   max {lam[n-1] if n else float('nan'):+8.2f} (n = {n})  periods {r[3]}-{r[4]}  Q {r[5]:+.0f}")
print("\n(c) Q_mean / (wavelength^2 = 512 sites) [V_final]; rows w/H_D, columns h0/H_D =", HM)
for wr in WM:
    print(f"  {wr:4.2f} " + " ".join(f"{r[3]/ (N*N/512):+6.2f}[{r[7]:.2f}]" for r in rm if r[0] == wr))
