"""Selection rules for the net skyrmion number with the artefact-free geometry (diagonal stripes).

q = (p, p), p = 2 pi / 32, D = sqrt(2) tan p, N = 64, dt = 0.05; fields and frequencies in units of H_D = D^2 / J.
Drive frequency 0.5 H_D unless stated. Each run lasts 650/alpha time units; Q_mean is over the last quarter.
Starts: diagonal stripes plus noise 1e-3, or random spins. 6 seeds per condition at alpha = 0.1; the pair of
circular drives at alpha = 0.05, w = 0.05 H_D, h0 = 0.80 H_D (where single runs had either sign) has 8 seeds.
Writes selection_rules_diag_runs.csv and selection_rules_diag.csv.
"""
import csv, math, os, subprocess, tempfile
from concurrent.futures import ThreadPoolExecutor
import numpy as np

ROOT = os.environ.get("CSDS_ROOT") or os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
P = 2 * math.pi / 32; D = math.sqrt(2) * math.tan(P); HD = D * D; N = 64; R2 = 1 / math.sqrt(2)
tmp = tempfile.mkdtemp(); exe = os.path.join(tmp, "llg_drive")
subprocess.run(["gcc", "-O3", "-march=native", "-o", exe, os.path.join(ROOT, "src", "c", "llg_drive.c"), "-lm"], check=True)
# name: (Hs, A, B) in units of H_D;  h(t) = Hs + A cos wt + B sin wt
DR = {
    "none": ((0, 0, 0), (0, 0, 0), (0, 0, 0)),
    "linear z 0.8": ((0, 0, 0), (0, 0, 0.8), (0, 0, 0)),
    "linear z 1.2": ((0, 0, 0), (0, 0, 1.2), (0, 0, 0)),
    "linear along q 0.9": ((0, 0, 0), (0.9 * R2, 0.9 * R2, 0), (0, 0, 0)),
    "linear along stripes 0.9": ((0, 0, 0), (0.9 * R2, -0.9 * R2, 0), (0, 0, 0)),
    "circular + 0.9": ((0, 0, 0), (0.9, 0, 0), (0, 0.9, 0)),
    "circular - 0.9": ((0, 0, 0), (0.9, 0, 0), (0, -0.9, 0)),
    "static +Hz 0.35": ((0, 0, 0.35), (0, 0, 0), (0, 0, 0)),
    "static -Hz 0.35": ((0, 0, -0.35), (0, 0, 0), (0, 0, 0)),
    "bias +Hz +cos": ((0, 0, 0.35), (0, 0, 0.35), (0, 0, 0)),
    "bias -Hz -cos (mirror partner)": ((0, 0, -0.35), (0, 0, -0.35), (0, 0, 0)),
    "bias -Hz +cos (bias reversed only)": ((0, 0, -0.35), (0, 0, 0.35), (0, 0, 0)),
    "circular + 0.8": ((0, 0, 0), (0.8, 0, 0), (0, 0.8, 0)),
    "circular - 0.8": ((0, 0, 0), (0.8, 0, 0), (0, -0.8, 0)),
}
SETS = [("stripes", 0.1, 0.5, n, 6) for n in ("none", "linear z 0.8", "linear z 1.2", "linear along q 0.9", "linear along stripes 0.9", "circular + 0.9", "circular - 0.9")] + \
       [("random", 0.1, 0.5, n, 6) for n in ("none", "static +Hz 0.35", "static -Hz 0.35", "bias +Hz +cos", "bias -Hz -cos (mirror partner)", "bias -Hz +cos (bias reversed only)", "linear z 0.8", "circular + 0.9", "circular - 0.9")] + \
       [("stripes", 0.05, 0.05, n, 8) for n in ("circular + 0.8", "circular - 0.8")]
def run(job):
    start, al, wr, name, seed = job; Hs, A, B = DR[name]; w = wr * HD; T = 2 * math.pi / w; nper = max(2, math.ceil(650 / al / T))
    args = [exe, N, D, al, 0.05, w, nper, max(1, nper // 4), seed, 4 if start == "stripes" else 0] + [x * HD for x in Hs + A + B]
    o = [float(x) for x in subprocess.run([str(a) for a in args], check=True, capture_output=True, text=True).stdout.split(",")]
    return [start, al, wr, name, seed, nper, o[1], o[5], o[6], o[9], o[7]]
jobs = [(s, al, wr, n, 2000 + k) for s, al, wr, n, ns in SETS for k in range(ns)]
with ThreadPoolExecutor(max_workers=os.cpu_count() or 2) as ex: rows = list(ex.map(run, jobs))
with open("selection_rules_diag_runs.csv", "w", newline="") as f:
    w_ = csv.writer(f); w_.writerow(["start", "alpha", "w_over_HD", "drive", "seed", "n_periods", "Q_mean", "Q_final", "mz_mean", "V_final", "max_neighbour_angle_deg"]); w_.writerows(rows)
summ = []
print("start    alpha  w     drive                                 <Q_mean> +- sem   runs with Q<0 / Q=0 / Q>0   <m_z>    largest neighbour angle")
for s, al, wr, n, ns in SETS:
    r = [x for x in rows if x[0] == s and x[1] == al and x[2] == wr and x[3] == n]; q = np.array([x[6] for x in r]); qf = np.array([x[7] for x in r])
    sem = q.std(ddof=1) / math.sqrt(len(q)); c = [int((qf < -0.5).sum()), int((np.abs(qf) <= 0.5).sum()), int((qf > 0.5).sum())]
    summ.append([s, al, wr, n, len(r), q.mean(), sem] + c + [np.mean([x[8] for x in r]), max(x[10] for x in r)])
    print(f"{s:8s} {al:4.2f}  {wr:4.2f}  {n:36s}  {q.mean():+7.2f} +- {sem:4.2f}     {c[0]} / {c[1]} / {c[2]}              {summ[-1][10]:+.3f}   {summ[-1][11]:.0f}")
with open("selection_rules_diag.csv", "w", newline="") as f:
    w_ = csv.writer(f); w_.writerow(["start", "alpha", "w_over_HD", "drive", "n_runs", "Q_mean", "Q_sem", "n_Q_negative", "n_Q_zero", "n_Q_positive", "mz_mean", "max_neighbour_angle_deg"]); w_.writerows(summ)
