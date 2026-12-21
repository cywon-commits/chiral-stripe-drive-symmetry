"""Static stability of stripes (q along x) in an in-plane field at angle psi from q.

1D cell of lam0 sites (uniform along y), J = 1, tan(2 pi / lam0) = D. The stripe state is followed by continuation in
psi (relaxation at each step), starting from psi = 90 deg (field along the stripes). For each state the energy
Hessian in the tangent space is diagonalised for perturbations exp(i k_y y) with the periodicity of the cell
(and for Bloch phase kappa_x = pi / (2 lam0) as a check). A negative eigenvalue means that the state is unstable under
damped LLG for any alpha > 0. Reported: smallest eigenvalue over k_y / q0 in [0.75, 3] ("finite k") in units of H_D.
Writes static_oblique_hessian.csv. Usage: python scripts/static_oblique_hessian.py
"""
import csv, math, sys
import numpy as np

EX, EY, EZ = np.eye(3)
def mats(D):
    Mx = np.eye(3) + D * (np.outer(EX, EZ) - np.outer(EZ, EX))
    My = np.eye(3) + D * (np.outer(EY, EZ) - np.outer(EZ, EY))
    return Mx, My
def field(m, Mx, h):
    return np.roll(m, -1, 0) @ Mx.T + np.roll(m, 1, 0) @ Mx + 2 * m + h
def relax(m, Mx, h, tol=1e-10, itmax=60000, tau=0.2):
    for it in range(itmax):
        H = field(m, Mx, h); g = H - (m * H).sum(1, keepdims=True) * m
        if it % 50 == 0 and np.abs(g).max() < tol: break
        m = m + tau * g; m /= np.linalg.norm(m, axis=1, keepdims=True)
    return m, np.abs(g).max()
def hessian_min(m, Mx, My, h, kys, kappa=0.0):
    P = len(m); H = field(m, Mx, h); lam = (m * H).sum(1)
    a = np.where(np.abs(m[:, [2]]) < 0.9, EZ, EX); e1 = np.cross(m, a); e1 /= np.linalg.norm(e1, axis=1, keepdims=True); e2 = np.cross(m, e1)
    E = np.zeros((3 * P, 2 * P)); 
    for i in range(P): E[3 * i:3 * i + 3, 2 * i] = e1[i]; E[3 * i:3 * i + 3, 2 * i + 1] = e2[i]
    out = []
    for ky in kys:
        K = np.zeros((3 * P, 3 * P), complex)
        for i in range(P):
            j = (i + 1) % P; ph = np.exp(1j * kappa * P) if j == 0 else 1.0
            K[3 * i:3 * i + 3, 3 * j:3 * j + 3] += Mx * ph; K[3 * j:3 * j + 3, 3 * i:3 * i + 3] += Mx.T * np.conj(ph)
            K[3 * i:3 * i + 3, 3 * i:3 * i + 3] += My * np.exp(1j * ky) + My.T * np.exp(-1j * ky)
        A = np.diag(np.repeat(lam, 2)) - E.T @ K @ E
        out.append(np.linalg.eigvalsh(A)[0])
    return np.array(out)

def main():
    rows = []
    LAMS = [int(a) for a in sys.argv[1:]] or [16, 32]
    for lam0 in LAMS:
        D = math.tan(2 * math.pi / lam0); HD = D * D; q0 = 2 * math.pi / lam0; Mx, My = mats(D)
        kys = q0 * np.linspace(0.05, 3.0, 60); fin = kys / q0 >= 0.75
        hs = [0.5, 0.6, 0.65, 0.7, 0.75, 0.8, 0.85, 0.9]
        print(f"lam0 = {lam0}: smallest finite-k eigenvalue / H_D (k_y/q0 at the minimum); columns psi = 90, 75, 60, 45, 30, 15, 0 deg")
        for hr in hs:
            x = np.arange(lam0); rng = np.random.default_rng(1)
            m = np.stack([-np.sin(q0 * x), 0 * x, np.cos(q0 * x)], 1) + 1e-3 * rng.normal(size=(lam0, 3)); m /= np.linalg.norm(m, axis=1, keepdims=True)
            line = []
            for psi in np.arange(90, -0.1, -7.5):
                h = hr * HD * np.array([math.cos(math.radians(psi)), math.sin(math.radians(psi)), 0.0])
                m, res = relax(m, Mx, h)
                ev = hessian_min(m, Mx, My, h, kys); ev2 = hessian_min(m, Mx, My, h, kys[::4], kappa=math.pi / (2 * lam0))
                i = np.argmin(np.where(fin, ev, np.inf)); mm = m.mean(0)
                rows.append([lam0, hr, psi, res, ev[fin].min() / HD, kys[i] / q0, ev[~fin].min() / HD, ev2.min() / HD, 1 - mm @ mm])
                if psi % 15 == 0: line.append(f"{ev[fin].min()/HD:+.4f}({kys[i]/q0:.2f})")
            print(f"  h = {hr:4.2f}: " + " ".join(line))
        for hr in hs:
            r = [x for x in rows if x[0] == lam0 and x[1] == hr]; bad = [x[2] for x in r if x[4] < -1e-6]
            print(f"  h = {hr:4.2f}: unstable at finite k for psi in {bad if bad else 'none'};  smallest long-wavelength eigenvalue {min(x[6] for x in r):+.5f};  max residual {max(x[3] for x in r):.1e}")
    with open("static_oblique_hessian.csv", "w", newline="") as f:
        w = csv.writer(f); w.writerow(["lam0", "h_over_HD", "psi_deg", "residual", "min_eig_finite_k_over_HD", "ky_over_q0_at_min", "min_eig_long_wavelength_over_HD", "min_eig_kappa_over_HD", "V"]); w.writerows(rows)

if __name__ == "__main__":
    main()
