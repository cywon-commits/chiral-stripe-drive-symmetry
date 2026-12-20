"""Map of the response of aligned stripes to a circularly polarised in-plane drive
h(t) = h0 (cos w t, sin w t, 0) in the (w, h0) plane, both in units of H_D = D^2 / J.

lambda0 = 16, N = 64, alpha = 0.1, dt = 0.05. Each run lasts max(20 periods, 3000 time units);
averages are taken over the second half. Writes circular_map.csv and prints a summary.
Usage: python scripts/run_circular_map.py [n_seeds]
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
NSEED = int(argv[0]) if argv else 3
LAM, ALPHA, DT = 16, 0.1, 0.05
D = math.tan(2 * math.pi / LAM)
HD, N = D * D, 4 * LAM
WS = [0.1, 0.2, 0.35, 0.5, 0.7, 1.0, 1.4]        # w / H_D
AMPS = [0.3, 0.45, 0.6, 0.8, 1.0, 1.2, 1.5]      # h0 / H_D

exe = os.path.join(tempfile.mkdtemp(), "llg_drive")
subprocess.run(["gcc", "-O3", "-march=native", "-o", exe, os.path.join(ROOT, "src", "c", "llg_drive.c"), "-lm"],
               check=True, stderr=subprocess.DEVNULL)


def run(job):
    wr, amp, seed = job
    w, h = wr * HD, amp * HD
    nper = max(20, math.ceil(3000 / (2 * math.pi / w)))
    nper += nper % 2
    args = [exe, N, D, ALPHA, DT, w, nper, nper // 2, seed, 1, 0, 0, 0, h, 0, 0, 0, h, 0]
    out = subprocess.run([str(a) for a in args], check=True, capture_output=True, text=True).stdout.strip().split(",")
    return [wr, amp, seed, nper] + [float(x) for x in out[1:]]


jobs = [(wr, a, 300 + s) for wr in WS for a in AMPS for s in range(NSEED)]
with ThreadPoolExecutor(max_workers=2) as pool:
    rows = list(pool.map(run, jobs))

cols = ["w_over_HD", "h_over_HD", "seed", "n_periods", "Q_mean", "Q_std", "Q_min", "Q_max", "Q_final", "mz_mean", "max_angle_deg"]
with open("circular_map.csv", "w", newline="") as f:
    wr_ = csv.writer(f)
    wr_.writerow(cols)
    wr_.writerows(rows)

print(f"lambda0={LAM} N={N} alpha={ALPHA} seeds={NSEED}; cells: <Q> per lambda0^2 (U = uniform rotating state, . = stripes with Q = 0)")
print("h0/HD \\ w/HD " + " ".join(f"{w:7.2f}" for w in WS))
for a in reversed(AMPS):
    line = []
    for w in WS:
        r = [x for x in rows if x[0] == w and x[1] == a]
        q = sum(x[4] for x in r) / len(r)
        ang = max(x[10] for x in r)
        ev = any(x[7] - x[6] > 0.5 or abs(x[4]) > 0.25 for x in r)
        line.append("      U" if ang < 5 else ("      ." if not ev else f"{q / 16:7.2f}"))
    print(f"{a:12.2f} " + " ".join(line))
print("\nmean m_z over the window")
print("h0/HD \\ w/HD " + " ".join(f"{w:7.2f}" for w in WS))
for a in reversed(AMPS):
    print(f"{a:12.2f} " + " ".join(f"{sum(x[9] for x in rows if x[0] == w and x[1] == a) / NSEED:7.3f}" for w in WS))
