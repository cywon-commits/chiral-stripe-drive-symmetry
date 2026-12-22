"""Two follow-ups to run_q_statistics.py (same geometry, noise 1e-3).

(A) Slow drive w = 0.02 H_D at h0 = 0.80, 0.90, 1.00 H_D, 8 seeds, 2 periods (7940 time units): is the single run
    with Q = +3 at 0.90 H_D typical?
(B) Run-length dependence: runs four times longer (26000 time units) at four points of the Q band (3 seeds) and two
    stripe points next to it (2 seeds); Q and V at 6500, 13000, 19500 and 26000 time units from the trace.
Writes followup_slow.csv and followup_long.csv.
"""
import csv, math, os, subprocess, tempfile
from concurrent.futures import ThreadPoolExecutor
import numpy as np

ROOT = os.environ.get("CSDS_ROOT") or os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
P = 2 * math.pi / 32; D = math.sqrt(2) * math.tan(P); HD = D * D; N = 64
tmp = tempfile.mkdtemp(); exe = os.path.join(tmp, "llg_drive")
subprocess.run(["gcc", "-O3", "-march=native", "-o", exe, os.path.join(ROOT, "src", "c", "llg_drive.c"), "-lm"], check=True)
def state(V, Q): return "uniform" if V < 0.02 else ("Q" if abs(Q) > 0.5 else "stripes")
def run(job):
    wr, hr, seed, total = job; w = wr * HD; h = hr * HD; T = 2 * math.pi / w; nper = max(2, math.ceil(total / T))
    f = os.path.join(tmp, f"tr_{wr}_{hr}_{seed}_{total}.csv"); env = dict(os.environ, CSDS_TRACE=f)
    subprocess.run([str(a) for a in [exe, N, D, 0.1, 0.05, w, nper, 1, seed, 4, 0, 0, 0, h, 0, 0, 0, h, 0]], check=True, capture_output=True, text=True, env=env)
    t, V, Q = np.loadtxt(f, delimiter=",").T
    marks = [int(np.argmin(np.abs(t - x))) for x in (6500, 13000, 19500, 26000)] if total > 10000 else []
    return [wr, hr, seed, nper, t[-1]] + [Q[i] for i in marks] + [V[i] for i in marks] + [Q[-1], V[-1], Q.min(), Q.max(), state(V[-1], Q[-1])]

A = [(0.02, hr, 1000 + s, 6500) for hr in (0.80, 0.90, 1.00) for s in range(8)]
B = [(wr, hr, 1000 + s, 26000) for wr, hr in ((0.05, 0.75), (0.1, 0.80), (0.2, 0.90), (0.5, 0.90)) for s in range(3)] + \
    [(wr, hr, 1000 + s, 26000) for wr, hr in ((0.1, 0.75), (0.2, 0.85)) for s in range(2)]
with ThreadPoolExecutor(max_workers=os.cpu_count() or 2) as ex: ra = list(ex.map(run, A)); rb = list(ex.map(run, B))
with open("followup_slow.csv", "w", newline="") as f:
    w_ = csv.writer(f); w_.writerow(["w_over_HD", "h_over_HD", "seed", "n_periods", "t_end", "Q_final", "V_final", "Q_min", "Q_max", "end_state"]); w_.writerows(ra)
with open("followup_long.csv", "w", newline="") as f:
    w_ = csv.writer(f); w_.writerow(["w_over_HD", "h_over_HD", "seed", "n_periods", "t_end", "Q_6500", "Q_13000", "Q_19500", "Q_26000", "V_6500", "V_13000", "V_19500", "V_26000", "Q_final", "V_final", "Q_min", "Q_max", "end_state"]); w_.writerows(rb)
print("(A) w = 0.02 H_D, 8 seeds: h0/H_D, end states stripes/Q/uniform, Q_final values, largest Q reached during the run")
for hr in (0.80, 0.90, 1.00):
    r = [x for x in ra if x[1] == hr]; c = [sum(x[-1] == s for x in r) for s in ("stripes", "Q", "uniform")]
    print(f"   {hr:4.2f}   {c[0]}/{c[1]}/{c[2]}   Q_final {[int(round(x[5])) for x in r]}   max Q {[int(round(x[8])) for x in r]}")
print("(B) long runs: w, h0, seed: Q at 6500, 13000, 19500, 26000 | V at the same times | end state")
for x in rb:
    print(f"   {x[0]:4.2f} {x[1]:4.2f} {x[2]}: " + " ".join(f"{q:+5.1f}" for q in x[5:9]) + " | " + " ".join(f"{v:.3f}" for v in x[9:13]) + f" | {x[-1]}")
