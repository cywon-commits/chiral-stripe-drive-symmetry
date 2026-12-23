"""The Q island at slow drive and high amplitude: does it depend on how the drive is switched on?

Diagonal stripes, N = 64, alpha = 0.1, noise 1e-3, 4 seeds. In all earlier runs the field is switched on at full
amplitude along x, i.e. at 45 deg from q, the angle at which the stripe state folds earliest. Protocols:
  sudden x        as before;
  sudden along q  full amplitude at t = 0, field along q;
  sudden along stripes   full amplitude at t = 0, field along the stripes;
  ramp            amplitude raised linearly over two periods, field starting along x.
The field always rotates in the + sense. Run length: ramp time plus 6500 time units.
From the trace: Q at the end, largest |Q| reached, the time (in periods) at which |Q| first exceeds 0.5, final V.
Writes island_runs.csv and island.csv.
"""
import csv, math, os, subprocess, tempfile
from concurrent.futures import ThreadPoolExecutor
import numpy as np

ROOT = os.environ.get("CSDS_ROOT") or os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
P = 2 * math.pi / 32; D = math.sqrt(2) * math.tan(P); HD = D * D; N = 64; R2 = 1 / math.sqrt(2)
tmp = tempfile.mkdtemp(); exe = os.path.join(tmp, "llg_drive")
subprocess.run(["gcc", "-O3", "-march=native", "-o", exe, os.path.join(ROOT, "src", "c", "llg_drive.c"), "-lm"], check=True)
PROT = {"sudden x": ((1, 0, 0), (0, 1, 0), 0), "sudden along q": ((R2, R2, 0), (-R2, R2, 0), 0),
        "sudden along stripes": ((R2, -R2, 0), (R2, R2, 0), 0), "ramp": ((1, 0, 0), (0, 1, 0), 2)}
def run(job):
    wr, hr, prot, seed = job; a, b, rp = PROT[prot]; w = wr * HD; h = hr * HD; T = 2 * math.pi / w; ramp = rp * T
    nper = max(2, math.ceil((ramp + 6500) / T)); f = os.path.join(tmp, f"tr_{wr}_{hr}_{prot.replace(' ', '_')}_{seed}.csv")
    env = dict(os.environ, CSDS_TRACE=f); 
    if rp: env["CSDS_RAMP"] = str(ramp)
    subprocess.run([str(x) for x in [exe, N, D, 0.1, 0.05, w, nper, 1, seed, 4, 0, 0, 0] + [h * c for c in a + b]], check=True, capture_output=True, text=True, env=env)
    t, V, Q = np.loadtxt(f, delimiter=",").T; i = np.where(np.abs(Q) > 0.5)[0]
    state = "uniform" if V[-1] < 0.02 else ("Q" if abs(Q[-1]) > 0.5 else "stripes")
    return [wr, hr, prot, seed, nper, Q[-1], np.abs(Q).max(), (t[i[0]] / T if len(i) else float("nan")), V[-1], state]
jobs = [(0.05, hr, p, 4000 + s) for hr in (1.00, 1.05, 1.10, 1.15, 1.20) for p in PROT for s in range(4)] + \
       [(0.02, hr, p, 4000 + s) for hr in (0.85, 0.90, 0.95) for p in ("sudden x", "ramp") for s in range(4)]
with ThreadPoolExecutor(max_workers=os.cpu_count() or 2) as ex: rows = list(ex.map(run, jobs))
with open("island_runs.csv", "w", newline="") as f:
    w_ = csv.writer(f); w_.writerow(["w_over_HD", "h_over_HD", "protocol", "seed", "n_periods", "Q_final", "Q_abs_max", "first_Q_time_periods", "V_final", "end_state"]); w_.writerows(rows)
summ = []
print("w, h0, protocol: end states stripes/Q/uniform | Q_final per seed | largest |Q| per seed | first time with Q (periods)")
for wr, hr, p in sorted({(r[0], r[1], r[2]) for r in rows}):
    r = [x for x in rows if (x[0], x[1], x[2]) == (wr, hr, p)]; c = [sum(x[9] == s for x in r) for s in ("stripes", "Q", "uniform")]
    ft = [x[7] for x in r if not math.isnan(x[7])]
    summ.append([wr, hr, p, len(r)] + c + [np.mean([x[5] for x in r]), max(x[6] for x in r), (min(ft) if ft else "")])
    print(f"  {wr:4.2f} {hr:4.2f} {p:20s}: {c[0]}/{c[1]}/{c[2]} | {[int(round(x[5])) for x in r]} | {[int(round(x[6])) for x in r]} | " + (", ".join(f"{v:.2f}" for v in ft) if ft else "-"))
with open("island.csv", "w", newline="") as f:
    w_ = csv.writer(f); w_.writerow(["w_over_HD", "h_over_HD", "protocol", "n_runs", "n_stripes", "n_Q", "n_uniform", "Q_final_mean", "Q_abs_max", "earliest_Q_time_periods"]); w_.writerows(summ)
