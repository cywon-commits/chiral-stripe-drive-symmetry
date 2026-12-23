"""Continuum limit of the fold field of the stripe state in an oblique in-plane field.

1D reduction (state uniform along the stripes) on the square lattice for two orientations:
  axis:     q along x, period lam sites, tan(2 pi / lam) = D;
  diagonal: q along (1,1), state a function of u = x + y with period L, D = sqrt(2) tan(2 pi / L), wavelength L / sqrt(2).
At fixed angle psi between the field and q the field is ramped from 0.62 H_D in steps of 0.005 H_D (H_D = D^2 / J)
and the state relaxed at each step; h_fold is the first field at which the spin variance V < 0.02 or V drops by
more than 0.15 in one step. The minimum over psi is extrapolated as h + c / wavelength^2.
Writes fold_continuum.csv. Usage: python scripts/fold_continuum.py
"""
import csv, math
from concurrent.futures import ProcessPoolExecutor
import numpy as np

EX, EY, EZ = np.eye(3)
def setup(kind, L):
    p = 2 * math.pi / L
    Mx = np.eye(3) + 0 * EX; 
    if kind == "axis":
        D = math.tan(p); Mp = np.eye(3) + D * (np.outer(EX, EZ) - np.outer(EZ, EX)); self_c = 2.0; qhat = EX; lam = L
    else:
        D = math.sqrt(2) * math.tan(p)
        Mp = 2 * np.eye(3) + D * (np.outer(EX, EZ) - np.outer(EZ, EX)) + D * (np.outer(EY, EZ) - np.outer(EZ, EY)); self_c = 0.0
        qhat = (EX + EY) / math.sqrt(2); lam = L / math.sqrt(2)
    return p, D, Mp, self_c, qhat, lam
def relax(m, Mp, self_c, h, tol=1e-10, itmax=600000, tau=0.2):
    for it in range(itmax):
        H = np.roll(m, -1, 0) @ Mp.T + np.roll(m, 1, 0) @ Mp + self_c * m + h
        g = H - (m * H).sum(1, keepdims=True) * m
        if it % 200 == 0 and np.abs(g).max() < tol: break
        m = m + tau * g; m /= np.linalg.norm(m, axis=1, keepdims=True)
    return m, np.abs(g).max()
def fold(job):
    kind, L, psi = job; p, D, Mp, self_c, qhat, lam = setup(kind, L); HD = D * D
    shat = np.cross(EZ, qhat); u = np.arange(L); rng = np.random.default_rng(1)
    m = -np.outer(np.sin(p * u), qhat) + np.outer(np.cos(p * u), EZ) + 1e-3 * rng.normal(size=(L, 3)); m /= np.linalg.norm(m, axis=1, keepdims=True)
    d = math.cos(math.radians(psi)) * qhat + math.sin(math.radians(psi)) * shat; Vp = None; worst = 0.0
    for hr in np.arange(0.62, 1.2, 0.005):
        m, res = relax(m, Mp, self_c, hr * HD * d); worst = max(worst, res); mm = m.mean(0); V = 1 - mm @ mm
        if V < 0.02 or (Vp is not None and Vp - V > 0.15): return [kind, L, lam, psi, hr, Vp, worst]
        Vp = V
    return [kind, L, lam, psi, float("nan"), Vp, worst]

if __name__ == "__main__":
    jobs = [(k, L, psi) for k, Ls in (("axis", (16, 32, 64)), ("diagonal", (32, 64))) for L in Ls for psi in (30, 35, 40, 45, 50)]
    with ProcessPoolExecutor() as ex: rows = list(ex.map(fold, sorted(jobs, key=lambda j: -j[1])))
    rows.sort(key=lambda r: (r[0], r[1], r[3]))
    with open("fold_continuum.csv", "w", newline="") as f:
        w = csv.writer(f); w.writerow(["orientation", "period_sites", "wavelength", "psi_deg", "h_fold_over_HD", "V_before", "max_residual"]); w.writerows(rows)
    mins = {}
    for k in ("axis", "diagonal"):
        for L in sorted({r[1] for r in rows if r[0] == k}):
            r = [x for x in rows if x[0] == k and x[1] == L]; i = int(np.argmin([x[4] for x in r])); mins[(k, L)] = (r[i][2], r[i][4])
            print(f"{k:8s} wavelength {r[i][2]:5.1f}: h_fold at psi = 30..50: " + " ".join(f"{x[4]:.3f}" for x in r) + f"   minimum {r[i][4]:.3f} at {r[i][3]} deg;  max residual {max(x[6] for x in r):.1e}")
    x = np.array([1 / mins[k][0] ** 2 for k in mins]); y = np.array([mins[k][1] for k in mins])
    for name, sel in (("axis", [k[0] == "axis" for k in mins]), ("diagonal", [k[0] == "diagonal" for k in mins])):
        sel = np.array(sel); c = np.polyfit(x[sel], y[sel], 1); print(f"{name}: minimum h_fold = {c[1]:.4f} + {c[0]:.2f} / wavelength^2  (from {sel.sum()} sizes)")
