"""Stage-2 checks: analytic thresholds for the circular-drive map against small calculations.

lambda0 = 16, N = 64, J = 1, alpha = 0.1, dt = 0.05; fields and frequencies in units of H_D = D^2 / J.
T1  1D lattice: field h_c (along q) at which a 2 pi wall costs zero energy; conical saturation field h_sat.
T2  2D, static in-plane field along q or along the stripes, from stripes: Q, spin variance V, against
    V of the strained 1D cycloid and of the conical state.
T3  2D, circular drive from the uniform rotating state plus noise 1e-4: ln V(t)/V(0) against the linear
    mode sum  mean_k exp(2 a' [-(e_k + h^2/B) t + int c_k dt]),  a' = alpha/(1+alpha^2), B = sqrt(h^2+w^2),
    e_k = 2J(2 - cos kx - cos ky),  c_k = 2 D (h/B) (sin kx sin wt - sin ky cos wt).
Writes stage2_static.csv, stage2_uniform.csv, stage2_traces.csv. Usage: python scripts/run_stage2_checks.py
"""
import csv, math, os, subprocess, tempfile
from concurrent.futures import ThreadPoolExecutor
import numpy as np
from scipy.optimize import minimize, brentq

ROOT = os.environ.get("CSDS_ROOT") or os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
LAM, ALPHA, DT = 16, 0.1, 0.05
D = math.tan(2 * math.pi / LAM); HD = D * D; N = 4 * LAM; AP = ALPHA / (1 + ALPHA ** 2)
tmp = tempfile.mkdtemp(); exe = os.path.join(tmp, "llg_drive")
subprocess.run(["gcc", "-O3", "-march=native", "-o", exe, os.path.join(ROOT, "src", "c", "llg_drive.c"), "-lm"], check=True)

# ---------- T1: 1D chain, planar angles, m = (cos th, 0, sin th), field along x ----------
def chain(P, h, wind=1):
    def f(x):
        th = np.concatenate([x, [x[0] + 2 * np.pi * wind]]); d = np.diff(th)
        e = -np.cos(d).sum() - D * np.sin(d).sum() - h * np.cos(x).sum()
        gd = np.sin(d) - D * np.cos(d); g = h * np.sin(x)
        g[1:] += gd[:-1]; g[0] += gd[-1]; g -= gd
        return e, g
    x0 = np.pi + 2 * np.pi * wind * (np.arange(P) - P / 2 + 0.5) / P if wind else np.zeros(P)
    if wind and P > 64:  # one wall in a long chain: start from a kink at theta = pi in the middle
        w = max(2.0, 1 / math.sqrt(max(h, 1e-6))); x0 = 4 * np.arctan(np.exp((np.arange(P) - P / 2 + 0.5) / w))
    r = minimize(f, x0, jac=True, method="L-BFGS-B", options={"maxiter": 20000, "ftol": 1e-15, "gtol": 1e-10})
    return r.fun, r.x
def wall_energy(h, P=400): return chain(P, h)[0] - (-P - h * P)
hc = brentq(wall_energy, 0.3 * HD, 0.9 * HD, xtol=1e-6)
hsat = 2 * (math.sqrt(1 + D * D) - 1)
print(f"T1  H_D = {HD:.5f};  wall-energy zero h_c = {hc/HD:.4f} H_D (continuum pi^2/16 = {math.pi**2/16:.4f});  conical saturation h_sat = {hsat/HD:.4f} H_D")
def v_cycloid(h):  # strained cycloid, one turn per 16 sites
    th = chain(LAM, h)[1]; return 1 - np.cos(th).mean() ** 2 - np.sin(th).mean() ** 2
def v_conical(h): return max(0.0, 1 - (h / hsat) ** 2)

def run(args, trace=None):
    env = dict(os.environ)
    if trace: env["CSDS_TRACE"] = trace
    out = subprocess.run([str(a) for a in args], check=True, capture_output=True, text=True, env=env).stdout.strip().split(",")
    return [float(x) for x in out]

# ---------- T2: static in-plane field from stripes (q along x) ----------
W0 = 2 * math.pi / 100.0  # only sets the sampling clock: 30 "periods" of 100 time units
def t2(job):
    hr, axis, seed = job; h = hr * HD
    Hs = [h, 0, 0] if axis == "along q" else [0, h, 0]
    o = run([exe, N, D, ALPHA, DT, W0, 30, 3, seed, 1] + Hs + [0] * 6)
    return [axis, hr, seed, o[1], o[5], o[9], v_cycloid(h) if axis == "along q" else v_conical(h), v_conical(h)]
HS = [0.2, 0.4, 0.5, 0.6, 0.7, 0.8, 0.9, 1.0, 1.1]
jobs2 = [(hr, ax, 500 + s) for ax in ("along q", "along stripes") for hr in HS for s in range(2)]

# ---------- T3: uniform rotating start ----------
k1 = 2 * np.pi * np.fft.fftfreq(N); KX, KY = np.meshgrid(k1, k1, indexing="ij")
EK = 2 * (2 - np.cos(KX) - np.cos(KY)); mask = np.ones((N, N), bool); mask[0, 0] = False
def predict(t, w, h):
    B = math.hypot(h, w); s = h / B
    integ = 2 * D * s * (np.sin(KX)[..., None] * (1 - np.cos(w * t)) / w - np.sin(KY)[..., None] * np.sin(w * t) / w)
    ex = 2 * AP * (-(EK[..., None] + h * h / B) * t + integ)
    return np.log(np.exp(ex)[mask].mean(axis=0))
def t3(job):
    wr, hr, seed, nper = job; w, h = wr * HD, hr * HD
    tf = os.path.join(tmp, f"tr_{wr}_{hr}_{seed}.csv")
    o = run([exe, N, D, ALPHA, DT, w, nper, nper, seed, 3, 0, 0, 0, h, 0, 0, 0, h, 0], trace=tf)
    tr = np.loadtxt(tf, delimiter=",")
    return wr, hr, seed, o, tr
WS = [0.1, 0.2, 0.35, 0.5, 0.7, 1.0, 1.4]; AMPS = [0.3, 0.45, 0.6, 0.8, 1.0, 1.2, 1.5]
jobs3 = [(wr, a, 700, max(2, math.ceil(600 / (2 * math.pi / (wr * HD))))) for wr in WS for a in AMPS]
slow = [(wr, 0.3, 700, 2) for wr in (0.04, 0.02, 0.01, 0.005)] + [(0.02, 0.8, 700, 2)]

with ThreadPoolExecutor(max_workers=os.cpu_count() or 2) as ex:
    r2 = list(ex.map(t2, jobs2)); r3 = list(ex.map(t3, jobs3)); rs = list(ex.map(t3, slow))

with open("stage2_static.csv", "w", newline="") as f:
    w_ = csv.writer(f); w_.writerow(["field", "h_over_HD", "seed", "Q_mean", "Q_final", "V_final", "V_pred_same_q", "V_pred_conical"]); w_.writerows(r2)
print("\nT2  static field from stripes: field, h/H_D, Q_final (2 seeds), V_final (2 seeds), V strained cycloid or conical (same q), V conical")
for ax in ("along q", "along stripes"):
    for hr in HS:
        rr = [r for r in r2 if r[0] == ax and r[1] == hr]
        print(f"  {ax:13s} {hr:4.2f}  Q = {rr[0][4]:+.0f}, {rr[1][4]:+.0f}   V = {rr[0][5]:.4f}, {rr[1][5]:.4f}   pred {rr[0][6]:.4f}   conical {rr[0][7]:.4f}")

rows = []
for wr, hr, seed, o, tr in r3:
    t, V = tr[:, 0], tr[:, 1]; T = 2 * math.pi / (wr * HD)
    iT = np.arange(0, len(t), 16)  # whole periods
    meas = np.log(V[iT[-1]] / V[0]); pred = predict(t[iT[-1]:iT[-1] + 1], wr * HD, hr * HD)[0]
    rows.append([wr, hr, seed, t[iT[-1]], meas, pred, np.log(V.max() / V[0]), predict(t, wr * HD, hr * HD).max(), o[1], math.hypot(wr, hr)])
with open("stage2_uniform.csv", "w", newline="") as f:
    w_ = csv.writer(f); w_.writerow(["w_over_HD", "h_over_HD", "seed", "t_end", "ln_V_ratio_measured", "ln_V_ratio_predicted", "ln_Vmax_ratio_measured", "ln_Vmax_ratio_predicted", "Q_mean", "B_over_HD"]); w_.writerows(rows)
a = np.array([[r[4], r[5]] for r in rows])
print(f"\nT3  uniform start, {len(rows)} points of the map: V decays in all = {bool((a[:,0] < 0).all())};  max |Q| = {max(abs(r[8]) for r in rows):.3f}")
print(f"    ln[V(t_end)/V(0)] measured vs predicted: range measured {a[:,0].min():.1f} to {a[:,0].max():.1f}; ratio measured/predicted {np.min(a[:,0]/a[:,1]):.3f} to {np.max(a[:,0]/a[:,1]):.3f}")
ins = [r for r in rows if r[9] < 1]
print(f"    points with B < H_D: {len(ins)}, of which V decays: {sum(r[4] < 0 for r in ins)}")
print("\n    slow drive: w/H_D, h/H_D, max ln[V/V0] measured, predicted (linear), V_max, Q range")
with open("stage2_traces.csv", "w", newline="") as f:
    w_ = csv.writer(f); w_.writerow(["w_over_HD", "h_over_HD", "t", "V", "Q", "ln_V_ratio_predicted"])
    for wr, hr, seed, o, tr in rs:
        t, V, Q = tr.T; p = predict(t, wr * HD, hr * HD)
        for i in range(len(t)): w_.writerow([wr, hr, f"{t[i]:.3f}", f"{V[i]:.6e}", Q[i], f"{p[i]:.4f}"])
        print(f"    {wr:6.3f} {hr:4.2f}   {np.log(V.max()/V[0]):7.2f}  {p.max():7.2f}   V_max = {V.max():.2e}   Q in [{Q.min():+.1f}, {Q.max():+.1f}]   ln(1/V0) = {-np.log(V[0]):.1f}")
