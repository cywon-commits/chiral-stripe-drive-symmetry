"""Linear stability of the uniform rotating state under a circular in-plane drive, with precession kept.

Lattice model of src/c/llg_drive.c (J = 1): dm/dt = -[m x H + alpha m x (m x H)] / (1 + alpha^2),
h(t) = h0 (cos wt, sin wt, 0).  The uniform solution is m0(t) = R_z(wt) n0, with n0 the stationary point of the
co-rotating equation (found numerically; it differs from B/|B|, B = (h0, 0, -w), at order alpha).
A perturbation d_k(t) exp(i k.r) obeys a linear equation with a period-T matrix, built from
  H_k[d] = J g_k d + i dvec_k x d,   g_k = 2 (cos kx + cos ky),   dvec_k = 2 D (sin kx yhat - sin ky xhat).
The fundamental matrix Phi_k(t) is integrated with RK4 for all k of an N x N lattice at once.

  map     Floquet exponent max_k ln|multiplier| / T on a grid of (w, h0)            -> uniform_floquet_map.csv
  traces  ln V(t)/V(0) = ln mean_k |Phi_k(t) E|^2 / 2 at the sample times of
          data/stage2_traces.csv (h0 = 0.3 H_D, first 0.8 period), against the simulation             -> uniform_floquet_traces.csv
  end     the same at t_end of every sixth run of data/stage2_uniform.csv               -> uniform_floquet_end.csv
D = tan(2 pi / 16), alpha = 0.1, as in those runs.  Usage: python scripts/uniform_floquet.py
"""
import csv, math, os
from concurrent.futures import ProcessPoolExecutor
import numpy as np
from scipy.optimize import fsolve

ROOT = os.environ.get("CSDS_ROOT") or os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
ALPHA = 0.1; C = 1 / (1 + ALPHA ** 2); D = math.tan(2 * math.pi / 16); HD = D * D
EZ = np.array([0.0, 0.0, 1.0])

def cross_mat(a):
    return np.array([[0, -a[2], a[1]], [a[2], 0, -a[0]], [-a[1], a[0], 0]], dtype=float)

def stationary(w, h0):
    """n0 with  w z x n0 = -C [n0 x h + alpha n0 x (n0 x h)],  h = (h0, 0, 0)."""
    h = np.array([h0, 0.0, 0.0])
    def res(x):
        n = np.array([math.sin(x[0]) * math.cos(x[1]), math.sin(x[0]) * math.sin(x[1]), math.cos(x[0])])
        g = w * np.cross(EZ, n) + C * (np.cross(n, h) + ALPHA * np.cross(n, np.cross(n, h)))
        e1 = np.array([math.cos(x[0]) * math.cos(x[1]), math.cos(x[0]) * math.sin(x[1]), -math.sin(x[0])]); e2 = np.cross(n, e1)
        return [g @ e1, g @ e2]
    B = np.array([h0, 0.0, -w]); b = B / np.linalg.norm(B)
    x = fsolve(res, [math.acos(b[2]), math.atan2(b[1], b[0])], xtol=1e-13)
    return np.array([math.sin(x[0]) * math.cos(x[1]), math.sin(x[0]) * math.sin(x[1]), math.cos(x[0])])

def kmats(N):
    k = 2 * math.pi * np.fft.fftfreq(N); kx, ky = np.meshgrid(k, k, indexing="ij"); kx, ky = kx.ravel(), ky.ravel()
    K = np.zeros((len(kx), 3, 3), dtype=complex)
    g = 2 * (np.cos(kx) + np.cos(ky)); dv = np.stack([-2 * D * np.sin(ky), 2 * D * np.sin(kx), np.zeros_like(kx)], 1)
    K[:, 0, 0] = K[:, 1, 1] = K[:, 2, 2] = g
    K[:, 0, 1] = -1j * dv[:, 2]; K[:, 0, 2] = 1j * dv[:, 1]; K[:, 1, 0] = 1j * dv[:, 2]
    K[:, 1, 2] = -1j * dv[:, 0]; K[:, 2, 0] = -1j * dv[:, 1]; K[:, 2, 1] = 1j * dv[:, 0]
    return K, kx, ky

def PQ(t, w, h0, n0):
    c, s = math.cos(w * t), math.sin(w * t)
    m0 = np.array([c * n0[0] - s * n0[1], s * n0[0] + c * n0[1], n0[2]]); h = np.array([h0 * c, h0 * s, 0.0])
    H0 = 4 * m0 + h; M, Hx = cross_mat(m0), cross_mat(H0)
    P = -C * (-Hx + ALPHA * (-cross_mat(np.cross(m0, H0)) - M @ Hx)); Q = -C * (M + ALPHA * M @ M)
    return P, Q

def propagate(w, h0, N, t_out, dt_max=0.1):
    """Phi_k restricted to the tangent plane at t = 0, at the times t_out (increasing); returns ln V ratio and Phi."""
    n0 = stationary(w, h0); K, kx, ky = kmats(N)
    e1 = np.cross(n0, EZ); e1 /= np.linalg.norm(e1); e2 = np.cross(n0, e1); E = np.stack([e1, e2], 1)
    Phi = np.broadcast_to(E, (len(K), 3, 2)).astype(complex).copy(); t = 0.0; out = []
    def f(t, X):
        P, Q = PQ(t, w, h0, n0); return P @ X + Q @ (K @ X)
    for T in t_out:
        n = max(1, int(math.ceil((T - t) / dt_max))); dt = (T - t) / n if T > t else 0.0
        for _ in range(n if dt else 0):
            k1 = f(t, Phi); k2 = f(t + dt / 2, Phi + dt / 2 * k1); k3 = f(t + dt / 2, Phi + dt / 2 * k2); k4 = f(t + dt, Phi + dt * k3)
            Phi = Phi + dt / 6 * (k1 + 2 * k2 + 2 * k3 + k4); t += dt
        nz = (kx != 0) | (ky != 0)
        out.append(math.log((np.abs(Phi[nz]) ** 2).sum((1, 2)).mean() / 2))
    return np.array(out), Phi, E, n0, (kx, ky)

def job_map(a):
    w, h, N = a; T = 2 * math.pi / (w * HD)
    _, Phi, E, n0, (kx, ky) = propagate(w * HD, h * HD, N, [T])
    M = np.einsum("ia,kib->kab", E, Phi); ev = np.abs(np.linalg.eigvals(M)).max(1); i = int(np.argmax(np.where((kx == 0) & (ky == 0), 0, ev)))
    B = math.hypot(w, h)
    return [w, h, B, n0[2], -w / B, math.log(ev[i]) / T / HD, math.hypot(kx[i], ky[i]) / (2 * math.pi / 16), math.log(max(ev[(kx == 0) & (ky == 0)][0], 1e-300)) / T / HD]

def job_trace(a):
    w, h, ts = a; lv, *_ = propagate(w * HD, h * HD, 64, list(ts)); return [(w, h, t, v) for t, v in zip(ts, lv)]

if __name__ == "__main__":
    import pandas as pd
    tr = pd.read_csv(os.path.join(ROOT, "data", "stage2_traces.csv")); tr = tr[tr.h_over_HD == 0.3]
    un = pd.read_csv(os.path.join(ROOT, "data", "stage2_uniform.csv"))
    jt = []
    for w, d in tr.groupby("w_over_HD"):
        d = d.sort_values("t"); T = 2 * math.pi / (w * HD); ts = d.t[d.t <= 0.8 * T].to_numpy(); jt.append((w, 0.3, ts))
    un = un.iloc[::6]  # every sixth of the 49 runs
    je = [(r.w_over_HD, r.h_over_HD, np.array([r.t_end])) for r in un.itertuples()]
    jm = [(w, h, 32) for w in (0.01, 0.02, 0.05, 0.1, 0.2, 0.5, 1.0, 1.4) for h in (0.1, 0.3, 0.5, 0.7, 0.9, 1.1, 1.3, 1.5)]
    with ProcessPoolExecutor() as ex:
        rm = list(ex.map(job_map, sorted(jm, key=lambda j: j[0])))
        with open("uniform_floquet_map.csv", "w", newline="") as f:
            c = csv.writer(f); c.writerow(["w_over_HD", "h_over_HD", "B_over_HD", "mz_stationary", "mz_minus_w_over_B", "max_exponent_over_HD", "k_over_q0_at_max", "exponent_k0_over_HD"]); c.writerows(sorted(rm))
        re = list(ex.map(job_trace, je))
        with open("uniform_floquet_end.csv", "w", newline="") as f:
            c = csv.writer(f); c.writerow(["w_over_HD", "h_over_HD", "t_end", "ln_V_ratio_floquet", "ln_V_ratio_measured", "ln_V_ratio_damping_only"])
            for r, u in zip(re, un.itertuples()): c.writerow([*r[0], u.ln_V_ratio_measured, u.ln_V_ratio_predicted])
        rt = list(ex.map(job_trace, sorted(jt, key=lambda j: j[0])))
        with open("uniform_floquet_traces.csv", "w", newline="") as f:
            c = csv.writer(f); c.writerow(["w_over_HD", "h_over_HD", "t", "ln_V_ratio_floquet", "ln_V_ratio_measured", "ln_V_ratio_damping_only"])
            for rows in rt:
                d = tr[tr.w_over_HD == rows[0][0]].sort_values("t")
                for (w, h, t, v), (_, s) in zip(rows, d.iterrows()): c.writerow([w, h, t, v, math.log(s.V / d.V.iloc[0]), s.ln_V_ratio_predicted])
    m = pd.DataFrame(sorted(rm)); print("map: largest exponent over H_D", m[5].max(), "at", m.loc[m[5].idxmax(), [0, 1]].tolist(), " points", len(m), " with B<H_D", int((m[2] < 1).sum()))
