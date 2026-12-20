"""Threshold for skyrmion-number change starting from aligned stripes, versus lattice discreteness.

Same physical point for every stripe period lambda0: lattice D = tan(2 pi / lambda0), fields in
units of H_D = D^2 / J, drive frequency w = 0.7 D^2, system size N = 4 lambda0.
Writes threshold.csv (one row per run) in the current directory and prints a summary.
Usage: python scripts/run_threshold.py [n_seeds] [n_periods] [n_avg]
"""
import csv
import math
import os
import subprocess
import sys
import tempfile
from concurrent.futures import ThreadPoolExecutor

ROOT = os.environ.get("CSDS_ROOT") or os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
argv = [a for a in sys.argv[1:] if a.isdigit()]
NSEED = int(argv[0]) if len(argv) > 0 else 4
NPER = int(argv[1]) if len(argv) > 1 else 20
NAVG = int(argv[2]) if len(argv) > 2 else 10
ALPHA = 0.1
LAMBDAS = {8: 0.05, 16: 0.05, 32: 0.10}          # lambda0: time step
AMPS = [0.3, 0.45, 0.6, 0.8, 1.0, 1.3, 1.7]      # h0 / H_D
DRIVES = ["circular +", "linear z"]

exe = os.path.join(tempfile.mkdtemp(), "llg_drive")
subprocess.run(["gcc", "-O3", "-march=native", "-o", exe, os.path.join(ROOT, "src", "c", "llg_drive.c"), "-lm"],
               check=True, stderr=subprocess.DEVNULL)


def run(job):
    lam, drive, amp, seed = job
    D = math.tan(2 * math.pi / lam)
    HD, w, N = D * D, 0.7 * D * D, 4 * lam
    h = amp * HD
    A, B = ((h, 0, 0), (0, h, 0)) if drive == "circular +" else ((0, 0, h), (0, 0, 0))
    args = [exe, N, D, ALPHA, LAMBDAS[lam], w, NPER, NAVG, seed, 1, 0, 0, 0, *A, *B]
    out = subprocess.run([str(a) for a in args], check=True, capture_output=True, text=True).stdout.strip().split(",")
    return [lam, drive, amp, seed] + [float(x) for x in out[1:]]


jobs = [(lam, d, a, 200 + s) for lam in sorted(LAMBDAS, reverse=True) for d in DRIVES for a in AMPS for s in range(NSEED)]
with ThreadPoolExecutor(max_workers=2) as pool:
    rows = list(pool.map(run, jobs))

cols = ["lambda0", "drive", "h_over_HD", "seed", "Q_mean", "Q_std", "Q_min", "Q_max", "Q_final", "mz_mean", "max_angle_deg"]
with open("threshold.csv", "w", newline="") as f:
    wr = csv.writer(f)
    wr.writerow(cols)
    wr.writerows(rows)

print(f"alpha={ALPHA} w=0.7 D^2 N=4 lambda0 periods={NPER} averaged={NAVG} seeds={NSEED}")
print(f"{'drive':11s} {'lam0':>4s} {'h/HD':>5s} {'events':>6s} {'<Q>':>7s} {'sem':>5s} {'<Q>/cell':>8s} {'Qstd_t':>6s} {'mz':>7s} {'angle':>5s}")
for d in DRIVES:
    for lam in sorted(LAMBDAS):
        for a in AMPS:
            r = [x for x in rows if x[0] == lam and x[1] == d and x[2] == a]
            q = [x[4] for x in r]
            n = len(q)
            mean = sum(q) / n
            sem = (sum((v - mean) ** 2 for v in q) / max(n - 1, 1) / n) ** 0.5
            ev = sum(1 for x in r if x[7] - x[6] > 0.5 or abs(x[4]) > 0.25)   # Q changed during the window or is nonzero
            print(f"{d:11s} {lam:4d} {a:5.2f} {ev:3d}/{n:<2d} {mean:7.2f} {sem:5.2f} {mean / 16:8.3f} "
                  f"{sum(x[5] for x in r) / n:6.2f} {sum(x[9] for x in r) / n:7.3f} {max(x[10] for x in r):5.0f}")
