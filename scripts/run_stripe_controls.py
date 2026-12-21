"""Controls for run_stripe_floquet.py: growth rates of y-dependent perturbations of aligned stripes with no field
and with a static in-plane field along q or along the stripes. Same setup, noise 1e-6, sampling clock of period
2 pi / (0.2 H_D), window from sample 4 to the last sample with total power below 1e-6. Writes stripe_controls.csv
and prints the lattice anisotropy of the helix energy (q along an axis against q along a diagonal).
"""
import csv, math, os, subprocess, tempfile
import numpy as np

ROOT = os.environ.get("CSDS_ROOT") or os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
tmp = tempfile.mkdtemp(); exe = os.path.join(tmp, "llg_drive")
subprocess.run(["gcc", "-O3", "-march=native", "-o", exe, os.path.join(ROOT, "src", "c", "llg_drive.c"), "-lm"], check=True)
D = math.tan(2 * math.pi / 16); HD = D * D; N = 64; w = 0.2 * HD
rows = []
def go(label, hr, Hs):
    f = os.path.join(tmp, "y.csv"); env = dict(os.environ, CSDS_YSPEC=f, CSDS_NOISE="1e-6")
    o = subprocess.run([str(a) for a in [exe, N, D, 0.1, 0.05, w, 17, 1, 900, 1] + Hs + [0] * 6], check=True, capture_output=True, text=True, env=env).stdout.split(",")
    a = np.loadtxt(f, delimiter=","); t, S = a[:, 0], a[:, 1:]; ia = 4; ib = np.where(S.sum(1) < 1e-6)[0].max()
    lam = np.log(S[ib] / S[ia]) / (2 * (t[ib] - t[ia]))
    rows.append([label, hr, ia, ib, float(o[5])] + list(lam))
    print(f"{label:22s} {hr:4.2f}  samples {ia}-{ib}  Q_final {float(o[5]):+.0f}  lambda*1e3/H_D, n = 1,2,3,4,6,8: " + " ".join(f"{lam[n-1]/HD*1e3:+7.2f}" for n in (1, 2, 3, 4, 6, 8)))
go("no field", 0.0, [0, 0, 0])
for h in (0.6, 0.8, 1.0): go("static along q", h, [h * HD, 0, 0])
for h in (0.6, 0.8): go("static along stripes", h, [0, h * HD, 0])
with open("stripe_controls.csv", "w", newline="") as f:
    w_ = csv.writer(f); w_.writerow(["field", "h_over_HD", "first_sample", "last_sample", "Q_final"] + [f"lambda_n{n}" for n in range(1, 17)]); w_.writerows(rows)
print("helix energy per site: axis", -1 - math.sqrt(1 + D * D), " diagonal", -2 * math.sqrt(1 + D * D / 2))
