"""Statistics of the end state of diagonal stripes under a circular drive: stripes, uniform, or a texture with Q.

Geometry of run_diag_checks.py (q = (p, p), p = 2 pi / 32, N = 64, alpha = 0.1, dt = 0.05), noise 1e-3.
Each run lasts max(2 periods, 6500 time units); Q_mean is over the last quarter of the periods (at least one).
End state: "uniform" if the final spin variance V < 0.02; "Q" if |Q_final| > 0.5; otherwise "stripes".
Writes q_statistics_runs.csv (one row per run) and q_statistics.csv (one row per point).
Usage: python scripts/run_q_statistics.py [n_seeds]
"""
import csv, math, os, subprocess, sys, tempfile
from concurrent.futures import ThreadPoolExecutor
import numpy as np

ROOT = os.environ.get("CSDS_ROOT") or os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
NSEED = int(sys.argv[1]) if len(sys.argv) > 1 else 8
P = 2 * math.pi / 32; D = math.sqrt(2) * math.tan(P); HD = D * D; N = 64
tmp = tempfile.mkdtemp(); exe = os.path.join(tmp, "llg_drive")
subprocess.run(["gcc", "-O3", "-march=native", "-o", exe, os.path.join(ROOT, "src", "c", "llg_drive.c"), "-lm"], check=True)
WS = [0.05, 0.1, 0.2, 0.5]; HS = [0.75, 0.80, 0.85, 0.90, 1.00]

def run(job):
    wr, hr, seed = job; w = wr * HD; h = hr * HD; T = 2 * math.pi / w; nper = max(2, math.ceil(6500 / T))
    o = subprocess.run([str(a) for a in [exe, N, D, 0.1, 0.05, w, nper, max(1, nper // 4), seed, 4, 0, 0, 0, h, 0, 0, 0, h, 0]], check=True, capture_output=True, text=True).stdout.split(",")
    o = [float(x) for x in o]; state = "uniform" if o[9] < 0.02 else ("Q" if abs(o[5]) > 0.5 else "stripes")
    return [wr, hr, seed, nper, o[1], o[5], o[6], o[9], state]

jobs = [(wr, hr, 1000 + s) for wr in WS for hr in HS for s in range(NSEED)]
with ThreadPoolExecutor(max_workers=os.cpu_count() or 2) as ex: rows = list(ex.map(run, jobs))
with open("q_statistics_runs.csv", "w", newline="") as f:
    w_ = csv.writer(f); w_.writerow(["w_over_HD", "h_over_HD", "seed", "n_periods", "Q_mean", "Q_final", "mz_mean", "V_final", "end_state"]); w_.writerows(rows)
summ = []
print(f"{NSEED} seeds per point. Each cell: runs ending as stripes / Q / uniform, then mean Q_final of the Q runs (range)")
for wr in WS:
    line = []
    for hr in HS:
        r = [x for x in rows if x[0] == wr and x[1] == hr]; ns = sum(x[8] == "stripes" for x in r); nq = sum(x[8] == "Q" for x in r); nu = sum(x[8] == "uniform" for x in r)
        q = [x[5] for x in r if x[8] == "Q"]
        summ.append([wr, hr, len(r), ns, nq, nu, np.mean(q) if q else float("nan"), min(q) if q else float("nan"), max(q) if q else float("nan")])
        line.append(f"{ns}/{nq}/{nu}" + (f" {np.mean(q):+.1f}({min(q):+.0f}..{max(q):+.0f})" if q else "          "))
    print(f"  w = {wr:4.2f}: " + " | ".join(line))
print("columns h0/H_D =", HS)
allq = [x[5] for x in rows if x[8] == "Q"]
print(f"Q runs: {len(allq)} of {len(rows)}; with Q_final > 0: {sum(q > 0 for q in allq)}; with Q_final < 0: {sum(q < 0 for q in allq)}")
with open("q_statistics.csv", "w", newline="") as f:
    w_ = csv.writer(f); w_.writerow(["w_over_HD", "h_over_HD", "n_runs", "n_stripes", "n_Q", "n_uniform", "Q_final_mean_of_Q_runs", "Q_final_min", "Q_final_max"]); w_.writerows(summ)
