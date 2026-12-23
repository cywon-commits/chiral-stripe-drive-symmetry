"""Equilibrium transition field of the y-uniform stripe state in an oblique in-plane field, for comparison
with the fold field (metastability limit at fixed period) and with Laliena et al., PRB 93, 134424 (2016), Fig. 2b.

1D chain along q (square lattice, q along x, tan(2 pi / lam0) = D, lam0 = 32 sites, J = 1, H_D = D^2).
At field h (angle psi from q, in the plane) the energy per site of the one-winding state of period L sites is
minimised over the spins (L-BFGS on unnormalised vectors) and over L (grid scan, 16 <= L <= 16 lam0).
h_eq(psi) is the field at which this minimum equals the energy of the uniform state (bisection, 11 steps
between 0.30 and 1.05 H_D). V_eq is the spin variance of the modulated state at the last field below h_eq:
V_eq > 0 with finite L marks a discontinuous transition.
Writes equilibrium_line.csv. Usage: python scripts/equilibrium_line.py
"""
import csv, math, sys
from concurrent.futures import ProcessPoolExecutor
import numpy as np
from scipy.optimize import minimize

LAM0 = 32
D = math.tan(2 * math.pi / LAM0); HD = D * D
EX, EY, EZ = np.eye(3)
MP = np.eye(3) + D * (np.outer(EX, EZ) - np.outer(EZ, EX)); SELF = 2.0

def fun(x, h):
    v = x.reshape(-1, 3); r = np.linalg.norm(v, axis=1, keepdims=True); m = v / r
    nb = np.roll(m, -1, 0) @ MP.T + np.roll(m, 1, 0) @ MP
    H = nb + SELF * m + h
    E = -0.5 * (m * nb).sum() - 0.5 * SELF * len(m) - (m @ h).sum()
    g = (-H + (m * H).sum(1, keepdims=True) * m) / r
    return E, g.ravel()

def state_energy(L, h):
    """Energy per site, relative to the uniform state, of the relaxed one-winding state of period L; and its variance."""
    u = np.arange(L); p = 2 * math.pi / L
    m0 = -np.outer(np.sin(p * u), EX) + np.outer(np.cos(p * u), EZ)
    r = minimize(fun, m0.ravel(), args=(h,), jac=True, method="L-BFGS-B", options=dict(maxiter=20000, ftol=1e-15, gtol=1e-10, maxcor=30))
    m = r.x.reshape(-1, 3); m /= np.linalg.norm(m, axis=1, keepdims=True); mm = m.mean(0)
    d = h / np.linalg.norm(h); e_uni = fun(np.tile(d, (L, 1)).ravel(), h)[0] / L
    return r.fun / L - e_uni, 1 - mm @ mm

def best(h):
    """Minimum over the period of the energy difference. The period is scanned on a grid (every second value
    up to 2 lam0, then 14 values spaced geometrically up to 16 lam0) and refined by +-1; states that lost
    their modulation (V < 1e-6) are left out."""
    grid = sorted(set(range(16, 2 * LAM0 + 1, 2)) | {int(round(2 * LAM0 * 8 ** (i / 14))) for i in range(1, 15)})
    res = {L: state_energy(L, h) for L in grid}
    ok = [L for L in res if res[L][1] > 1e-6]
    if not ok: return 0.0, 0, 0.0
    L = min(ok, key=lambda k: res[k][0])
    for k in (L - 1, L + 1):
        res[k] = state_energy(k, h)
    L = min((k for k in (L - 1, L, L + 1) if res[k][1] > 1e-6), key=lambda k: res[k][0])
    return res[L][0], L, res[L][1]

def line(psi):
    d = math.cos(math.radians(psi)) * EX + math.sin(math.radians(psi)) * EY
    lo, hi = 0.30, 1.05; last = (float("nan"),) * 3
    for _ in range(11):
        b = 0.5 * (lo + hi); e, L, V = best(b * HD * d)
        if e < -1e-9 * HD and V > 1e-6: lo = b; last = (e / HD, L, V)
        else: hi = b
    return [psi, 0.5 * (lo + hi), 0.5 * (hi - lo), last[1], last[2], last[0]]

if __name__ == "__main__":
    psis = [float(a) for a in sys.argv[1:]] or list(range(0, 91, 5))
    with ProcessPoolExecutor() as ex: rows = list(ex.map(line, psis))
    with open("equilibrium_line.csv", "w", newline="") as f:
        w = csv.writer(f); w.writerow(["psi_deg", "h_eq_over_HD", "half_width", "period_sites_below", "V_below", "energy_diff_below_over_HD"]); w.writerows(rows)
    for r in rows: print(f"psi {r[0]:4.0f}  h_eq {r[1]:.4f} +- {r[2]:.4f}  period {r[3]}  V {r[4]:.3f}")
