"""Box-size dependence: diagonal stripes in a 128 x 128 box against the 64 x 64 results (alpha = 0.1).

Same geometry as run_q_statistics.py (wavelength 22.6), noise 1e-3, 6500 time units, 2 seeds at 12 points:
end state and Q per wavelength^2 (Q / 32 for N = 128, Q / 8 for N = 64), compared with data/q_statistics.csv and
data/diag_map.csv. Then growth rates of modulations along the stripes at four points (noise 1e-8); in the larger
box the mode index n corresponds to k_s = (n / 8) q0. Writes box_size_runs.csv and box_size_floquet.csv.
"""
import csv, math, os, subprocess, tempfile
from concurrent.futures import ThreadPoolExecutor
import numpy as np

ROOT = os.environ.get("CSDS_ROOT") or os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
P = 2 * math.pi / 32; D = math.sqrt(2) * math.tan(P); HD = D * D; N = 128
tmp = tempfile.mkdtemp(); exe = os.path.join(tmp, "llg_drive")
subprocess.run(["gcc", "-O3", "-march=native", "-o", exe, os.path.join(ROOT, "src", "c", "llg_drive.c"), "-lm"], check=True)
ref = {}
with open(os.path.join(ROOT, "data", "q_statistics.csv")) as f:
    for r in csv.DictReader(f): ref[(float(r["w_over_HD"]), float(r["h_over_HD"]))] = f'{r["n_stripes"]}/{r["n_Q"]}/{r["n_uniform"]}' + (f' Q/lam2 {float(r["Q_final_mean_of_Q_runs"])/8:.2f}' if r["Q_final_mean_of_Q_runs"] not in ("", "nan") else "")
def run(job):
    wr, hr, seed = job; w = wr * HD; h = hr * HD; T = 2 * math.pi / w; nper = max(2, math.ceil(6500 / T))
    o = [float(x) for x in subprocess.run([str(a) for a in [exe, N, D, 0.1, 0.05, w, nper, max(1, nper // 4), seed, 4, 0, 0, 0, h, 0, 0, 0, h, 0]], check=True, capture_output=True, text=True).stdout.split(",")]
    state = "uniform" if o[9] < 0.02 else ("Q" if abs(o[5]) > 0.5 else "stripes")
    return [wr, hr, seed, nper, o[1], o[5], o[5] / (N * N / 512), o[6], o[9], state]
def floquet(job):
    wr, hr = job; w = wr * HD; h = hr * HD; T = 2 * math.pi / w; nper = max(8, math.ceil(6500 / T)); f = os.path.join(tmp, f"ys_{wr}_{hr}.csv")
    env = dict(os.environ, CSDS_YSPEC=f, CSDS_NOISE="1e-8", CSDS_DIAG="1")
    subprocess.run([str(a) for a in [exe, N, D, 0.1, 0.05, w, nper, 1, 900, 4, 0, 0, 0, h, 0, 0, 0, h, 0]], check=True, capture_output=True, text=True, env=env)
    a = np.loadtxt(f, delimiter=","); t, S = a[:, 0], a[:, 1:]; ia = max(2, math.ceil(1300 / T)); ok = np.where(S.sum(1) < 1e-9)[0]; ok = ok[ok >= ia]
    ib = ok.max() if len(ok) else ia
    lam = np.log(S[ib] / S[ia]) / (2 * (t[ib] - t[ia])) if ib > ia else np.full(16, np.nan); lam = np.where(S[ib] < 1e-29, np.nan, lam)
    return [wr, hr, ia, ib] + list(lam / HD * 1e3)
PTS = [(0.05, 0.75), (0.05, 0.80), (0.1, 0.75), (0.1, 0.80), (0.1, 0.90), (0.2, 0.80), (0.2, 0.85), (0.2, 0.90), (0.5, 0.75), (0.5, 0.80), (0.5, 1.00), (0.5, 0.70)]
FL = [(0.5, 0.65), (0.5, 0.70), (0.2, 0.80), (0.2, 0.85)]
with ThreadPoolExecutor(max_workers=os.cpu_count() or 2) as ex:
    rows = list(ex.map(run, [(wr, hr, 3000 + s) for wr, hr in PTS for s in range(2)])); fl = list(ex.map(floquet, FL))
with open("box_size_runs.csv", "w", newline="") as f:
    w_ = csv.writer(f); w_.writerow(["w_over_HD", "h_over_HD", "seed", "n_periods", "Q_mean", "Q_final", "Q_final_per_wavelength2", "mz_mean", "V_final", "end_state"]); w_.writerows(rows)
with open("box_size_floquet.csv", "w", newline="") as f:
    w_ = csv.writer(f); w_.writerow(["w_over_HD", "h_over_HD", "first_period", "last_period"] + [f"lambda_n{n}_1e-3_HD" for n in range(1, 17)]); w_.writerows(fl)
print("N = 128, 2 seeds: w, h0: end states and Q per wavelength^2  |  N = 64 (8 seeds): stripes/Q/uniform")
for wr, hr in sorted(PTS):
    r = [x for x in rows if x[0] == wr and x[1] == hr]
    print(f"  {wr:4.2f} {hr:4.2f}: " + ", ".join(f"{x[9]} ({x[6]:+.2f})" for x in r) + f"   |  {ref.get((wr, hr), 'not in the 8-seed table')}")
print("growth rate * 1e3 / H_D at N = 128 for n = 1..8 (k_s = n q0 / 8); N = 64 values are in data/diag_floquet.csv (k_s = n q0 / 4)")
for x in fl: print(f"  w = {x[0]:4.2f} h0 = {x[1]:4.2f}: " + " ".join(f"{v:+7.2f}" for v in x[4:12]) + f"   periods {x[2]}-{x[3]}")
