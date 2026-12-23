"""Antisymmetry of Q under reversal of the handedness of the circular drive, where single runs have either sign.

Diagonal stripes (geometry of run_diag_checks.py), alpha = 0.05, w = 0.05 H_D, h0 = 0.80 H_D, noise 1e-3, 100 seeds (2000 to 2099).
"plus": h0 (cos wt, sin wt, 0). "mirror": h0 (sin wt, cos wt, 0), the image of "plus" under the mirror x <-> y, which
maps the diagonal stripes onto themselves. Writes selection_rules_diag_mirror.csv.
"""
import csv, math, os, subprocess, tempfile
from concurrent.futures import ThreadPoolExecutor
import numpy as np

ROOT = os.environ.get("CSDS_ROOT") or os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
tmp = tempfile.mkdtemp(); exe = os.path.join(tmp, "llg_drive")
subprocess.run(["gcc", "-O3", "-march=native", "-o", exe, os.path.join(ROOT, "src", "c", "llg_drive.c"), "-lm"], check=True)
P = 2 * math.pi / 32; D = math.sqrt(2) * math.tan(P); HD = D * D; N = 64; al = 0.05; w = 0.05 * HD; h = 0.8 * HD
nper = max(2, math.ceil(650 / al / (2 * math.pi / w)))
def run(job):
    kind, seed = job; AB = [h, 0, 0, 0, h, 0] if kind == "plus" else [0, h, 0, h, 0, 0]
    o = subprocess.run([str(a) for a in [exe, N, D, al, 0.05, w, nper, max(1, nper // 4), seed, 4, 0, 0, 0] + AB], check=True, capture_output=True, text=True).stdout.split(",")
    return [kind, seed, nper, float(o[1]), float(o[5]), float(o[6]), float(o[9])]
# Resumable: seeds 2000 .. 2000 + NSEED - 1 (default 100, or the first argument); runs already in the output file are kept.
import sys
NSEED = int(sys.argv[1]) if len(sys.argv) > 1 else 100; OUT = "selection_rules_diag_mirror.csv"
done = set()
if os.path.exists(OUT):
    with open(OUT) as f: done = {(r["drive"], int(r["seed"])) for r in csv.DictReader(f)}
else:
    with open(OUT, "w", newline="") as f: csv.writer(f).writerow(["drive", "seed", "n_periods", "Q_mean", "Q_final", "mz_mean", "V_final"])
jobs = [(k, s) for s in range(2000, 2000 + NSEED) for k in ("plus", "mirror") if (k, s) not in done]
def run_save(job):
    r = run(job)
    with open(OUT, "a", newline="") as f: csv.writer(f).writerow(r)
with ThreadPoolExecutor(max_workers=os.cpu_count() or 2) as ex: list(ex.map(run_save, jobs))
with open(OUT) as f: rows = [(r["drive"], float(r["Q_mean"])) for r in csv.DictReader(f)]
qp = np.array([q for k, q in rows if k == "plus"]); qm = np.array([q for k, q in rows if k == "mirror"])
for k, q in (("plus", qp), ("mirror", qm)): print(f"{k}: n = {len(q)}, <Q_mean> = {q.mean():+.3f} +- {q.std(ddof=1)/math.sqrt(len(q)):.3f}, runs with Q>0, =0, <0: {(q > 0.5).sum()}, {(abs(q) <= 0.5).sum()}, {(q < -0.5).sum()}")
s = qp.mean() + qm.mean(); e = math.sqrt(qp.var(ddof=1) / len(qp) + qm.var(ddof=1) / len(qm)); print(f"sum = {s:+.3f} +- {e:.3f}  ({s / e:+.2f} standard errors)")
