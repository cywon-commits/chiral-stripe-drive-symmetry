"""Lattice model and integrator.

Conventions (fixed for the whole project)
-----------------------------------------
* Spins m[i, j, :] are unit vectors; i is the x index, j the y index; periodic.
* Energy:  E = -J sum_<ab> m_a . m_b
               + D sum_a [ m_a^z m_{a+x}^x - m_a^x m_{a+x}^z
                         + m_a^z m_{a+y}^y - m_a^y m_{a+y}^z ]
               - sum_a h(t) . m_a
  The DMI term is the lattice form of D [ m_z div(m) - (m . grad) m_z ]
  (interfacial, C_infv).  Ground state at h = 0: Neel cycloid.
* Dynamics (dimensionless Landau-Lifshitz form of the Gilbert equation):
      dm/dt = -[ m x H + alpha m x (m x H) ] / (1 + alpha^2),  H = -dE/dm.
"""
import numpy as np


def heff(m, h, J=1.0, D=0.5):
    """Effective field H = -dE/dm for spin array m (N, N, 3) and uniform field h (3,)."""
    H = J * (np.roll(m, 1, 0) + np.roll(m, -1, 0) + np.roll(m, 1, 1) + np.roll(m, -1, 1))
    xp, xm = np.roll(m, -1, 0), np.roll(m, 1, 0)  # neighbours at i+1, i-1
    yp, ym = np.roll(m, -1, 1), np.roll(m, 1, 1)  # neighbours at j+1, j-1
    H[..., 0] += D * (xp[..., 2] - xm[..., 2])
    H[..., 1] += D * (yp[..., 2] - ym[..., 2])
    H[..., 2] += -D * ((xp[..., 0] - xm[..., 0]) + (yp[..., 1] - ym[..., 1]))
    return H + np.asarray(h, dtype=float)


def rhs(m, h, alpha, J=1.0, D=0.5):
    H = heff(m, h, J, D)
    mxH = np.cross(m, H)
    return -(mxH + alpha * np.cross(m, mxH)) / (1.0 + alpha * alpha)


def evolve(m, hfun, nsteps, dt=0.02, alpha=0.1, J=1.0, D=0.5, t0=0.0):
    """RK4 with renormalisation after every step.  hfun(t) returns the field (3,)."""
    m = m.copy()
    t = t0
    for _ in range(nsteps):
        k1 = rhs(m, hfun(t), alpha, J, D)
        k2 = rhs(m + 0.5 * dt * k1, hfun(t + 0.5 * dt), alpha, J, D)
        k3 = rhs(m + 0.5 * dt * k2, hfun(t + 0.5 * dt), alpha, J, D)
        k4 = rhs(m + dt * k3, hfun(t + dt), alpha, J, D)
        m = m + dt * (k1 + 2 * k2 + 2 * k3 + k4) / 6.0
        m /= np.linalg.norm(m, axis=-1, keepdims=True)
        t += dt
    return m
