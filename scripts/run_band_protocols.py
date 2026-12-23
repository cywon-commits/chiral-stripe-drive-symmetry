"""Does the Q band depend on how the drive is switched on? Same protocols as run_island.py at five points of the band.

Diagonal stripes, N = 64, alpha = 0.1, noise 1e-3, 3 seeds; protocols "ramp" (two periods), "sudden along q",
"sudden along stripes"; the reference "sudden x" results are in data/q_statistics.csv and data/diag_map.csv.
Writes band_protocols_runs.csv.
"""
import csv, math, os, subprocess, tempfile
from concurrent.futures import ThreadPoolExecutor
import numpy as np

ROOT = os.environ.get("CSDS_ROOT") or os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
P = 2 * math.pi / 32; D = math.sqrt(2) * math.tan(P); HD = D * D; N = 64; R2 = 1 / math.sqrt(2)
tmp = tempfile.mkdtemp(); exe = os.path.join(tmp, "llg_drive")
subprocess.run(["gcc", "-O3", "-march=native", "-o", exe, os.path.join(ROOT, "src", "c", "llg_drive.c"), "-lm"], check=True)
PROT = {"sudden along q": ((R2, R2, 0), (-R2, R2, 0), 0), "sudden along stripes": ((R2, -R2, 0), (R2, R2, 0), 0), "ramp": ((1, 0, 0), (0, 1, 0), 2)}
def run(job):
    wr, hr, prot, seed = job; a, b, rp = PROT[prot]; w = wr * HD; h = hr * HD; T = 2 * math.pi / w; ramp = rp * T
    nper = max(2, math.ceil((ramp + 6500) / T)); env = dict(os.environ)
    if rp: env["CSDS_RAMP"] = str(ramp)
    o = [float(x) for x in subprocess.run([str(x) for x in [exe, N, D, 0.1, 0.05, w, nper, max(1, nper // 8), seed, 4, 0, 0, 0] + [h * c for c in a + b]], check=True, capture_output=True, text=True, env=env).stdout.split(",")]
    return [wr, hr, prot, seed, nper, o[1], o[5], o[9], "uniform" if o[9] < 0.02 else ("Q" if abs(o[5]) > 0.5 else "stripes")]
PTS = [(0.05, 0.75), (0.1, 0.80), (0.2, 0.90), (0.5, 0.90), (1.0, 1.00)]
jobs = [(wr, hr, p, 5000 + s) for wr, hr in PTS for p in PROT for s in range(3)]
with ThreadPoolExecutor(max_workers=os.cpu_count() or 2) as ex: rows = list(ex.map(run, jobs))
with open("band_protocols_runs.csv", "w", newline="") as f:
    w_ = csv.writer(f); w_.writerow(["w_over_HD", "h_over_HD", "protocol", "seed", "n_periods", "Q_mean", "Q_final", "V_final", "end_state"]); w_.writerows(rows)
print("w, h0, protocol: end states stripes/Q/uniform | Q_final per seed")
for wr, hr in PTS:
    for p in PROT:
        r = [x for x in rows if (x[0], x[1], x[2]) == (wr, hr, p)]; c = [sum(x[8] == s for x in r) for s in ("stripes", "Q", "uniform")]
        print(f"  {wr:4.2f} {hr:4.2f} {p:20s}: {c[0]}/{c[1]}/{c[2]} | {[int(round(x[6])) for x in r]}")
