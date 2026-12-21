"""Field at which the stripe state (q along x) stops existing in a static in-plane field at angle psi from q.

1D cell of lam0 sites, uniform along y (same model as static_oblique_hessian.py). At fixed psi the field is ramped
up in steps of dh and the state relaxed at each step. h_fold: first field at which the relaxed state is uniform
(spin variance V < 0.02, a continuous end) or V drops by more than 0.15 in one step (a jump). h_inst: first field at which the tangent-space
Hessian has an eigenvalue below -0.03 H_D for some k_y in [0.3, 3] q0 (the cut keeps out the lattice-anisotropy
mode); k_inst is that k_y. Writes stripe_fold_field.csv. Usage: python scripts/stripe_fold_field.py lam0 dpsi dh
"""
import csv, math, os, sys
import numpy as np
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from static_oblique_hessian import mats, relax, hessian_min  # noqa: E402

lam0, dpsi, dh = int(sys.argv[1]), float(sys.argv[2]), float(sys.argv[3])
D = math.tan(2 * math.pi / lam0); HD = D * D; q0 = 2 * math.pi / lam0; Mx, My = mats(D)
kys = q0 * np.linspace(0.3, 3.0, 28); rows = []
print(f"lam0 = {lam0}, h_sat = {2*(math.sqrt(1+D*D)-1)/HD:.4f} H_D")
for psi in np.arange(0, 90.1, dpsi):
    x = np.arange(lam0); rng = np.random.default_rng(1)
    m = np.stack([-np.sin(q0 * x), 0 * x, np.cos(q0 * x)], 1) + 1e-3 * rng.normal(size=(lam0, 3)); m /= np.linalg.norm(m, axis=1, keepdims=True)
    u = np.array([math.cos(math.radians(psi)), math.sin(math.radians(psi)), 0.0]); Vp = None; hfold = hinst = kinst = float("nan"); Vbefore = float("nan")
    for hr in np.arange(0.40, 1.301, dh):
        m, res = relax(m, Mx, hr * HD * u, itmax=40000 * (lam0 // 16) ** 2)
        mm = m.mean(0); V = 1 - mm @ mm
        if V < 0.02 or (Vp is not None and Vp - V > 0.15): hfold = hr; Vbefore = Vp; break
        if math.isnan(hinst):
            ev = hessian_min(m, Mx, My, hr * HD * u, kys)
            if ev.min() < -0.03 * HD: hinst = hr; kinst = kys[np.argmin(ev)] / q0
        Vp = V
    rows.append([lam0, psi, hfold, Vbefore, hinst, kinst])
    print(f"  psi = {psi:5.1f}: h_fold = {hfold:.3f} (V just before {Vbefore:.3f}), h_inst = {hinst:.3f} at k_y/q0 = {kinst:.2f}")
a = np.array(rows); i = np.nanargmin(a[:, 2]); j = np.nanargmin(a[:, 4])
print(f"  minimum h_fold = {a[i,2]:.3f} H_D at psi = {a[i,1]:.1f};  minimum h_inst = {a[j,4]:.3f} H_D at psi = {a[j,1]:.1f}, k_y/q0 = {a[j,5]:.2f}")
with open(f"stripe_fold_field_lam{lam0}.csv", "w", newline="") as f:
    w = csv.writer(f); w.writerow(["lam0", "psi_deg", "h_fold_over_HD", "V_before_fold", "h_inst_over_HD", "ky_over_q0_inst"]); w.writerows(rows)
