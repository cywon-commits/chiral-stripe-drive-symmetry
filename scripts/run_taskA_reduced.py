"""Reduced Task A: period-averaged skyrmion number for several drives.

Writes taskA_reduced.csv (one row per run) in the current directory and prints a summary.
Usage: python scripts/run_taskA_reduced.py [n_seeds] [n_periods] [n_avg]
"""
import csv
import os
import subprocess
import sys
import tempfile
from concurrent.futures import ThreadPoolExecutor

ROOT = os.environ.get("CSDS_ROOT") or os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
N, D, ALPHA, DT, W = 64, 0.41421, 0.1, 0.05, 0.12
argv = [a for a in sys.argv[1:] if a.isdigit()]
NSEED = int(argv[0]) if len(argv) > 0 else 12
NPER = int(argv[1]) if len(argv) > 1 else 30
NAVG = int(argv[2]) if len(argv) > 2 else 15

# name: (Hs, A, B) with h(t) = Hs + A cos(w t) + B sin(w t)
DRIVES = {
    "none":          ((0, 0, 0), (0, 0, 0), (0, 0, 0)),
    "static +Hz":    ((0, 0, 0.06), (0, 0, 0), (0, 0, 0)),
    "linear z 0.10": ((0, 0, 0), (0, 0, 0.10), (0, 0, 0)),
    "linear z 0.20": ((0, 0, 0), (0, 0, 0.20), (0, 0, 0)),
    "linear x 0.10": ((0, 0, 0), (0.10, 0, 0), (0, 0, 0)),
    "linear y 0.10": ((0, 0, 0), (0, 0.10, 0), (0, 0, 0)),
    "bias +Hz":      ((0, 0, 0.06), (0, 0, 0.06), (0, 0, 0)),
    "bias -Hz":      ((0, 0, -0.06), (0, 0, 0.06), (0, 0, 0)),
    # exact mirror partner of "bias +Hz": bias and AC part both reversed (half-period shift)
    "bias -Hz -cos": ((0, 0, -0.06), (0, 0, -0.06), (0, 0, 0)),
    "circular +":    ((0, 0, 0), (0.10, 0, 0), (0, 0.10, 0)),
    "circular -":    ((0, 0, 0), (0.10, 0, 0), (0, -0.10, 0)),
}
INITS = {0: "random", 1: "stripes"}

exe = os.path.join(tempfile.mkdtemp(), "llg_drive")
subprocess.run(["gcc", "-O3", "-march=native", "-o", exe, os.path.join(ROOT, "src", "c", "llg_drive.c"), "-lm"],
               check=True, stderr=subprocess.DEVNULL)


def run(job):
    name, init, seed = job
    Hs, A, B = DRIVES[name]
    args = [exe, N, D, ALPHA, DT, W, NPER, NAVG, seed, init, *Hs, *A, *B]
    out = subprocess.run([str(a) for a in args], check=True, capture_output=True, text=True).stdout.strip().split(",")
    return [name, INITS[init], seed] + [float(x) for x in out[1:]]


jobs = [(name, init, 100 + s) for name in DRIVES for init in INITS for s in range(NSEED)]
with ThreadPoolExecutor(max_workers=2) as pool:
    rows = list(pool.map(run, jobs))

cols = ["drive", "init", "seed", "Q_mean", "Q_std", "Q_min", "Q_max", "Q_final", "mz_mean", "max_angle_deg"]
with open("taskA_reduced.csv", "w", newline="") as f:
    wr = csv.writer(f)
    wr.writerow(cols)
    wr.writerows(rows)

print(f"N={N} D={D} alpha={ALPHA} w={W} periods={NPER} averaged={NAVG} seeds={NSEED}")
print(f"{'drive':15s} {'init':8s} {'<Q> mean':>9s} {'sem':>6s} {'min':>7s} {'max':>7s} {'#neg':>4s} {'#pos':>4s} {'mz':>6s} {'Qstd/t':>6s} {'angle':>5s}")
for name in DRIVES:
    for init in INITS.values():
        q = [r[3] for r in rows if r[0] == name and r[1] == init]
        n = len(q)
        mean = sum(q) / n
        sem = (sum((x - mean) ** 2 for x in q) / max(n - 1, 1) / n) ** 0.5
        mz = sum(r[8] for r in rows if r[0] == name and r[1] == init) / n
        qstd = sum(r[4] for r in rows if r[0] == name and r[1] == init) / n
        ang = max(r[9] for r in rows if r[0] == name and r[1] == init)
        print(f"{name:15s} {init:8s} {mean:9.2f} {sem:6.2f} {min(q):7.1f} {max(q):7.1f} "
              f"{sum(x < -0.5 for x in q):4d} {sum(x > 0.5 for x in q):4d} {mz:6.3f} {qstd:6.2f} {ang:5.0f}")
