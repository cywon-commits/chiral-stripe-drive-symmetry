"""Why does the simulation started from the uniform rotating state decay more slowly than linear theory after
the transient maximum?  Test at w = 0.01 H_D, h0 = 0.3 H_D (N = 64, D = tan(2 pi / 16), alpha = 0.1, dt = 0.05).

Cases (one period each, V sampled 16 times per period):
  seeds      start along B/|B|, noise 1e-4, seeds 700, 701, 702      (spread between noise realisations)
  amplitude  start along B/|B|, seed 700, noise 1e-5, 1e-6, 1e-7     (a nonlinear effect depends on the amplitude)
  exact      start along the exact stationary state n0, noise 1e-4 and 1e-6, seed 700
             (B/|B| differs from n0 by a uniform offset of order alpha)
Linear theory: Floquet calculation of scripts/uniform_floquet.py at the same times.
Writes uniform_nonlinear.csv. Usage: python scripts/run_uniform_nonlinear.py
"""
import csv, math, os, subprocess, sys, tempfile
from concurrent.futures import ThreadPoolExecutor
import numpy as np
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import uniform_floquet as uf

ROOT = uf.ROOT; N, DT, WR, HR = 64, 0.05, 0.01, 0.3
tmp = tempfile.mkdtemp(); exe = os.path.join(tmp, "llg_drive")
subprocess.run(["gcc", "-O3", "-march=native", "-o", exe, os.path.join(ROOT, "src", "c", "llg_drive.c"), "-lm"], check=True)
w, h = WR * uf.HD, HR * uf.HD; n0 = uf.stationary(w, h)

def run(job):
    name, seed, noise, exact = job; env = dict(os.environ); tf = os.path.join(tmp, f"{name}_{seed}_{noise}.csv")
    env["CSDS_TRACE"] = tf; env["CSDS_NOISE"] = repr(noise)
    if exact: env["CSDS_N0"] = ",".join(repr(float(x)) for x in n0)
    subprocess.run([str(a) for a in [exe, N, uf.D, uf.ALPHA, DT, w, 1, 1, seed, 3, 0, 0, 0, h, 0, 0, 0, h, 0]], check=True, capture_output=True, env=env)
    return job, np.loadtxt(tf, delimiter=",")

if __name__ == "__main__":
    jobs = [("seeds", s, 1e-4, False) for s in (700, 701, 702)] + [("amplitude", 700, e, False) for e in (1e-5, 1e-6, 1e-7)] + [("exact", 700, e, True) for e in (1e-4, 1e-6)]
    with ThreadPoolExecutor(max_workers=os.cpu_count() or 2) as ex: res = list(ex.map(run, jobs))
    ts = res[0][1][:, 0]; lin, *_ = uf.propagate(w, h, N, list(ts))
    with open("uniform_nonlinear.csv", "w", newline="") as f:
        c = csv.writer(f); c.writerow(["case", "seed", "noise", "exact_start", "t", "t_over_period", "V", "ln_V_ratio", "ln_V_ratio_linear"])
        for (name, seed, noise, exact), tr in res:
            for (t, V, *_), l in zip(tr, lin): c.writerow([name, seed, noise, int(exact), t, t * w / (2 * math.pi), V, math.log(V / tr[0, 1]), l])
    print("n0 =", n0, " B/|B| =", np.array([h, 0, -w]) / math.hypot(h, w))
    idx = [4, 5, 8, 10, 12, 14, 16]
    print("t/T      " + "  ".join(f"{ts[i] * w / (2 * math.pi):6.2f}" for i in idx)); print("linear   " + "  ".join(f"{lin[i]:6.2f}" for i in idx))
    for (name, seed, noise, exact), tr in res:
        print(f"{name:9s} seed {seed} noise {noise:.0e} exact {int(exact)}: " + "  ".join(f"{math.log(tr[i, 1] / tr[0, 1]):6.2f}" for i in idx))
