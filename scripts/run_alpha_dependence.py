"""Damping dependence of the end state of diagonal stripes under a circular drive.

Geometry of run_diag_checks.py, noise 1e-3. Reference (alpha = 0.1): data/slow_drive.csv, data/q_statistics.csv.
Two predictions are tested. (1) The fold field is a static property, so with w/alpha fixed at the slow value 0.2
the stripes are destroyed between 0.70 and 0.75 H_D for every alpha. (2) If the collapse is overdamped the end state
depends on w/alpha: alpha = 0.05 at w = 0.05, 0.1 H_D and alpha = 0.2 at w = 0.1, 0.2 H_D are compared with
alpha = 0.1 at twice or half the frequency. Run length max(2 periods, 650/alpha time units), so alpha t is fixed.
Writes alpha_dependence_runs.csv and alpha_dependence.csv.
"""
import csv, math, os, subprocess, tempfile
from concurrent.futures import ThreadPoolExecutor

ROOT = os.environ.get("CSDS_ROOT") or os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
P = 2 * math.pi / 32; D = math.sqrt(2) * math.tan(P); HD = D * D; N = 64
tmp = tempfile.mkdtemp(); exe = os.path.join(tmp, "llg_drive")
subprocess.run(["gcc", "-O3", "-march=native", "-o", exe, os.path.join(ROOT, "src", "c", "llg_drive.c"), "-lm"], check=True)
def run(job):
    al, wr, hr, seed = job; w = wr * HD; h = hr * HD; T = 2 * math.pi / w; nper = max(2, math.ceil(650 / al / T))
    o = subprocess.run([str(a) for a in [exe, N, D, al, 0.05, w, nper, max(1, nper // 4), seed, 4, 0, 0, 0, h, 0, 0, 0, h, 0]], check=True, capture_output=True, text=True).stdout.split(",")
    o = [float(x) for x in o]; state = "uniform" if o[9] < 0.02 else ("Q" if abs(o[5]) > 0.5 else "stripes")
    return [al, wr, wr / al, hr, seed, nper, o[1], o[5], o[9], state]
slow = [(al, 0.2 * al, hr, 1000 + s) for al in (0.05, 0.2) for hr in (0.70, 0.75, 0.80) for s in range(3)]
band = [(al, wr, hr, 1000 + s) for al, ws in ((0.05, (0.05, 0.1)), (0.2, (0.1, 0.2))) for wr in ws for hr in (0.75, 0.80, 0.85, 0.90, 1.00) for s in range(3)]
with ThreadPoolExecutor(max_workers=os.cpu_count() or 2) as ex: rows = list(ex.map(run, slow + band))
with open("alpha_dependence_runs.csv", "w", newline="") as f:
    w_ = csv.writer(f); w_.writerow(["alpha", "w_over_HD", "w_over_alpha_HD", "h_over_HD", "seed", "n_periods", "Q_mean", "Q_final", "V_final", "end_state"]); w_.writerows(rows)
summ = []
keys = sorted({(r[0], r[1]) for r in rows})
print("3 seeds per point; each cell: stripes / Q / uniform (Q_final values of the Q runs)")
for al, wr in keys:
    hs = sorted({r[3] for r in rows if r[0] == al and r[1] == wr}); line = []
    for hr in hs:
        r = [x for x in rows if x[0] == al and x[1] == wr and x[3] == hr]; c = [sum(x[9] == s for x in r) for s in ("stripes", "Q", "uniform")]
        q = [int(round(x[7])) for x in r if x[9] == "Q"]; summ.append([al, wr, wr / al, hr, len(r)] + c + [min(q) if q else "", max(q) if q else ""])
        line.append(f"h0 = {hr:4.2f}: {c[0]}/{c[1]}/{c[2]}" + (f" {q}" if q else ""))
    print(f"  alpha = {al:4.2f}, w = {wr:5.3f} H_D (w/alpha = {wr/al:3.1f} H_D):  " + "  |  ".join(line))
allq = [x[7] for x in rows if x[9] == "Q"]; print(f"Q runs: {len(allq)} of {len(rows)}; Q_final > 0 in {sum(q > 0 for q in allq)}")
with open("alpha_dependence.csv", "w", newline="") as f:
    w_ = csv.writer(f); w_.writerow(["alpha", "w_over_HD", "w_over_alpha_HD", "h_over_HD", "n_runs", "n_stripes", "n_Q", "n_uniform", "Q_final_min", "Q_final_max"]); w_.writerows(summ)
