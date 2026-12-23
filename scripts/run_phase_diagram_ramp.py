"""Dynamical phase diagram of diagonal stripes under a circular drive in the 128 x 128 box (alpha = 0.1),
with the drive amplitude raised linearly over two periods (CSDS_RAMP) instead of switched on at once.

w = 0.05, 0.1, 0.2, 0.5, 1.0 H_D; h0 = 0.70 ... 1.20 H_D; 2 seeds (3000, 3001); noise 1e-3; ramp plus 6500 time units.
The script can be restarted: finished runs in phase_diagram_ramp_runs.csv are not repeated.
End state: "uniform" if the final spin variance V < 0.02; "Q" if |Q_final| > 0.5; otherwise "stripes".
Rows are added to phase_diagram_ramp_runs.csv as runs finish; phase_diagram_ramp.csv has one row per point.
"""
import csv, math, os, subprocess, tempfile, threading
from concurrent.futures import ThreadPoolExecutor

ROOT = os.environ.get("CSDS_ROOT") or os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
P = 2 * math.pi / 32; D = math.sqrt(2) * math.tan(P); HD = D * D; N = 128
tmp = tempfile.mkdtemp(); exe = os.path.join(tmp, "llg_drive")
subprocess.run(["gcc", "-O3", "-march=native", "-o", exe, os.path.join(ROOT, "src", "c", "llg_drive.c"), "-lm"], check=True)
WS = [0.05, 0.1, 0.2, 0.5, 1.0]; HS = [0.70, 0.75, 0.80, 0.85, 0.90, 0.95, 1.00, 1.10, 1.20]
HEAD = ["w_over_HD", "h_over_HD", "seed", "n_periods", "Q_mean", "Q_final", "Q_final_per_wavelength2", "mz_mean", "V_final", "end_state"]
rows = []
if os.path.exists("phase_diagram_ramp_runs.csv"):
    with open("phase_diagram_ramp_runs.csv") as f:
        for r in csv.DictReader(f):
            row = [float(r[k]) if k != "end_state" else r[k] for k in HEAD]
            if not any(x[:3] == row[:3] for x in rows): rows.append(row)
done = {(r[0], r[1], int(r[2])) for r in rows}; lock = threading.Lock()
def save():
    with open("phase_diagram_ramp_runs.csv", "w", newline="") as f:
        w_ = csv.writer(f); w_.writerow(HEAD); w_.writerows(sorted(rows, key=lambda r: (r[0], r[1], r[2])))
def run(job):
    wr, hr, seed = job; w = wr * HD; h = hr * HD; T = 2 * math.pi / w; ramp = 2 * T; nper = max(2, math.ceil((ramp + 6500) / T))
    o = [float(x) for x in subprocess.run([str(a) for a in [exe, N, D, 0.1, 0.05, w, nper, max(1, nper // 4), seed, 4, 0, 0, 0, h, 0, 0, 0, h, 0]], check=True, capture_output=True, text=True, env=dict(os.environ, CSDS_RAMP=str(ramp))).stdout.split(",")]
    state = "uniform" if o[9] < 0.02 else ("Q" if abs(o[5]) > 0.5 else "stripes")
    with lock: rows.append([wr, hr, seed, nper, o[1], o[5], o[5] / (N * N / 512), o[6], o[9], state]); save()
jobs = [(wr, hr, s) for wr in WS for hr in HS for s in (3000, 3001) if (wr, hr, s) not in done]
print(f"{len(done)} runs reused, {len(jobs)} to run", flush=True); save()
with ThreadPoolExecutor(max_workers=os.cpu_count() or 2) as ex: list(ex.map(run, jobs))
summ = []
print("rows w/H_D, columns h0/H_D =", HS, "; cell: end states of the two seeds (s stripes, Q, u uniform) and mean Q per wavelength^2")
for wr in WS:
    line = []
    for hr in HS:
        r = [x for x in rows if x[0] == wr and x[1] == hr]; st = "".join({"stripes": "s", "Q": "Q", "uniform": "u"}[x[9]] for x in r); q = sum(x[6] for x in r) / max(1, len(r))
        summ.append([wr, wr / 0.1, hr, len(r), st.count("s"), st.count("Q"), st.count("u"), q]); line.append(f"{st}{q:+5.2f}" if "Q" in st else f"{st}     ")
    print(f"  {wr:4.2f}  " + "  ".join(line))
with open("phase_diagram_ramp.csv", "w", newline="") as f:
    w_ = csv.writer(f); w_.writerow(["w_over_HD", "w_over_alpha_HD", "h_over_HD", "n_runs", "n_stripes", "n_Q", "n_uniform", "Q_per_wavelength2_mean"]); w_.writerows(summ)
allq = [x[5] for x in rows if x[9] == "Q"]; print(f"Q runs: {len(allq)} of {len(rows)}; Q > 0 in {sum(q > 0 for q in allq)}; lowest h0 with Q: {min(x[1] for x in rows if x[9] == 'Q')}")
