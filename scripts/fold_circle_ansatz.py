"""Fold field of the stripe state in an in-plane field at angle psi from q: rigid-circle ansatz (continuum).

One period of the stripe is a circle on the spin sphere, traversed at the uniform rate q = D / 2A:
    m(x) = a cos(rho) + sin(rho) [e1 cos(qx) + z sin(qx)],   a = (sin tau, cos tau, 0),  e1 = (cos tau, -sin tau, 0),
with opening angle rho and axis tilted by tau from the stripe direction y towards q. In units of A q^2 per length
(b = h / H_D, H_D = D^2 / 2A) the energy is
    eps(rho, tau) = sin^2(rho) (1 - 2 cos tau) - 2 b cos(rho) sin(psi + tau).
Eliminating rho (cos rho = b s / g, s = sin(psi + tau), g = 2 cos tau - 1) the stationary points obey
    b^2 = sin(tau) g^2 / { s [cos psi + cos(psi + tau) (cos tau - 1)] }.
The stripe branch starts at tau = 0, b = 0; it ends at the first maximum of b(tau) (a fold, discontinuous) or where
cos rho reaches 1 (continuous). Writes fold_circle_ansatz.csv and compares with stripe_fold_field_lam*.csv.
"""
import csv, math, os
import numpy as np

ROOT = os.environ.get("CSDS_ROOT") or os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
def fold(psi_deg, n=200001):
    psi = math.radians(psi_deg); tau = np.linspace(1e-7, math.pi / 3 - 1e-7, n)
    s = np.sin(psi + tau); g = 2 * np.cos(tau) - 1; den = s * (math.cos(psi) + np.cos(psi + tau) * (np.cos(tau) - 1))
    b2 = np.sin(tau) * g * g / den; ok = (den > 0) & (b2 > 0); b = np.sqrt(np.where(ok, b2, np.nan)); c = b * s / g
    up = np.where((np.diff(b) < 0) | ~np.isfinite(np.diff(b)))[0]; i_fold = up[0] if len(up) else n - 1
    over = np.where(c >= 1)[0]; i_c = over[0] if len(over) else n
    if psi_deg >= 90: return 1.0, 0.0, 1.0, "continuous"
    if i_c <= i_fold: return b[i_c], math.degrees(tau[i_c]), 1.0, "continuous"
    return b[i_fold], math.degrees(tau[i_fold]), c[i_fold], "fold"

num = {}
for lam in (16, 32):
    with open(os.path.join(ROOT, "data", f"stripe_fold_field_lam{lam}.csv")) as f:
        for r in csv.DictReader(f): num[(lam, float(r["psi_deg"]))] = float(r["h_fold_over_HD"])
rows = []
print("psi   ansatz b_fold  tilt tau  cos(rho)  end         lattice lam0=16  lam0=32   small-field tilt slope sin(2 psi)/2")
for psi in np.arange(0, 90.1, 2.5):
    b, tau, c, kind = fold(psi) if psi > 0 else (float("nan"), float("nan"), float("nan"), "none")
    rows.append([psi, b, tau, c, kind, num.get((16, psi), float("nan")), num.get((32, psi), float("nan"))])
    if psi % 5 == 0: print(f"{psi:4.1f}  {b:8.4f}      {tau:6.2f}    {c:6.3f}   {kind:10s}  {rows[-1][5]:8.2f}      {rows[-1][6]:6.2f}      {math.sin(2*math.radians(psi))/2:.3f}")
a = np.array([[r[0], r[1]] for r in rows if r[4] == "fold"]); i = np.argmin(a[:, 1])
fine = np.arange(20, 70.01, 0.1); bf = np.array([fold(p)[0] for p in fine]); j = np.argmin(bf)
print(f"ansatz minimum: b_fold = {bf[j]:.4f} at psi = {fine[j]:.1f} deg;  lattice minimum 0.72 (lam0 = 16), 0.74 (lam0 = 32) at 35-45 deg")
d = np.array([[r[1] - r[6]] for r in rows if np.isfinite(r[6]) and np.isfinite(r[1])])
print(f"ansatz minus lattice (lam0 = 32): from {d.min():+.3f} to {d.max():+.3f} H_D over {len(d)} angles")
with open("fold_circle_ansatz.csv", "w", newline="") as f:
    w = csv.writer(f); w.writerow(["psi_deg", "b_fold_ansatz", "tau_deg_at_end", "cos_rho_at_end", "end", "h_fold_lam16", "h_fold_lam32"]); w.writerows(rows)

# ---------- circle plus first-harmonic distortion ----------
# The field component in the plane of the circle, b cos(psi + tau), distorts the uniform traversal. To second order
# (linear response of the untilted cone, used here also for the tilted circle) this lowers the energy by
#     b^2 cos^2(psi + tau) / (2 - c^2),   c = cos(rho).
from scipy.optimize import minimize
def eps2(v, b, psi):
    c, tau = v
    return (1 - c * c) * (1 - 2 * math.cos(tau)) - 2 * b * c * math.sin(psi + tau) - b * b * math.cos(psi + tau) ** 2 / (2 - c * c)
def fold2(psi_deg, db=0.002):
    psi = math.radians(psi_deg); v = np.array([0.0, 0.0]); prev = v
    for b in np.arange(db, 1.5, db):
        r = minimize(eps2, v, args=(b, psi), method="L-BFGS-B", bounds=[(0, 1), (-0.2, math.pi / 2)], options={"ftol": 1e-14, "gtol": 1e-10})
        v = r.x
        if v[0] > 0.999: return b, ("fold" if v[0] - prev[0] > 0.05 else "continuous"), math.degrees(prev[1]), prev[0]
        prev = v
    return float("nan"), "none", float("nan"), float("nan")
rows2 = []
print("\ncircle with first-harmonic distortion:\npsi   b_fold   end         tilt before  cos(rho) before   lattice lam0=32")
for psi in np.arange(5, 90.1, 5):
    b, kind, tau, c = fold2(psi); rows2.append([psi, b, kind, tau, c, num.get((32, psi), float("nan"))])
    print(f"{psi:4.1f}  {b:6.3f}   {kind:10s}   {tau:6.2f}       {c:5.3f}            {rows2[-1][5]:.2f}")
a2 = np.array([[r[0], r[1], r[5]] for r in rows2]); k = np.nanargmin(a2[:, 1])
print(f"minimum {a2[k,1]:.3f} at psi = {a2[k,0]:.0f} deg; difference from lattice lam0 = 32: {np.nanmin(a2[:,1]-a2[:,2]):+.3f} to {np.nanmax(a2[:,1]-a2[:,2]):+.3f} H_D")
with open("fold_circle_ansatz_distorted.csv", "w", newline="") as f:
    w = csv.writer(f); w.writerow(["psi_deg", "b_fold", "end", "tau_deg_before", "cos_rho_before", "h_fold_lam32"]); w.writerows(rows2)
