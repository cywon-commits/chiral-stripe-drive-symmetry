"""Slow circular drive of diagonal stripes: does crossing the fold field end in the uniform state with Q = 0?

Geometry of run_diag_checks.py (q = (p, p), p = 2 pi / 32, N = 64, alpha = 0.1, dt = 0.05), noise 1e-3, one seed.
Each run lasts max(2 periods, 6500 time units). From the trace (16 samples per period): smallest and final spin
variance V, range of Q, and the first time V falls below half its value at the first sample, given as the field
angle psi = w t - 45 deg from q (mod 180). Writes slow_drive.csv and slow_drive_traces.csv.
"""
import csv, math, os, subprocess, tempfile
from concurrent.futures import ThreadPoolExecutor
import numpy as np

ROOT = os.environ.get("CSDS_ROOT") or os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
P = 2 * math.pi / 32; D = math.sqrt(2) * math.tan(P); HD = D * D; N = 64
tmp = tempfile.mkdtemp(); exe = os.path.join(tmp, "llg_drive")
subprocess.run(["gcc", "-O3", "-march=native", "-o", exe, os.path.join(ROOT, "src", "c", "llg_drive.c"), "-lm"], check=True)
WS = [0.02, 0.05, 0.1]; HS = [0.65, 0.70, 0.75, 0.80, 0.90]

def run(job):
    wr, hr = job; w = wr * HD; h = hr * HD; T = 2 * math.pi / w; nper = max(2, math.ceil(6500 / T))
    f = os.path.join(tmp, f"tr_{wr}_{hr}.csv"); env = dict(os.environ, CSDS_TRACE=f)
    subprocess.run([str(a) for a in [exe, N, D, 0.1, 0.05, w, nper, 1, 902, 4, 0, 0, 0, h, 0, 0, 0, h, 0]], check=True, capture_output=True, text=True, env=env)
    tr = np.loadtxt(f, delimiter=","); t, V, Q = tr.T
    i = np.where(V < 0.5 * V[1])[0]; psi = (math.degrees(w * t[i[0]]) - 45) % 180 if len(i) else float("nan")
    return [wr, hr, nper, V[1], V.min(), V[-1], Q.min(), Q.max(), Q[-1], (t[i[0]] / T if len(i) else float("nan")), psi], tr

jobs = [(wr, hr) for wr in WS for hr in HS]
with ThreadPoolExecutor(max_workers=os.cpu_count() or 2) as ex: res = list(ex.map(run, jobs))
with open("slow_drive.csv", "w", newline="") as f:
    w_ = csv.writer(f); w_.writerow(["w_over_HD", "h_over_HD", "n_periods", "V_first", "V_min", "V_final", "Q_min", "Q_max", "Q_final", "collapse_time_in_periods", "collapse_psi_deg"]); w_.writerows(r for r, _ in res)
with open("slow_drive_traces.csv", "w", newline="") as f:
    w_ = csv.writer(f); w_.writerow(["w_over_HD", "h_over_HD", "t", "V", "Q"])
    for r, tr in res:
        for row in tr: w_.writerow([r[0], r[1], f"{row[0]:.2f}", f"{row[1]:.5e}", row[2]])
print("w/H_D  h0/H_D  periods  V_first  V_min   V_final  Q range        Q_final  collapse at (periods, psi)")
for r, _ in res:
    print(f" {r[0]:4.2f}   {r[1]:4.2f}   {r[2]:3d}     {r[3]:.3f}   {r[4]:.4f}  {r[5]:.4f}   [{r[6]:+5.1f}, {r[7]:+5.1f}]   {r[8]:+5.1f}    {r[9]:.3f}, {r[10]:.0f} deg")
