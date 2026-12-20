"""Group elements of the damped LLG problem and their action.

Each element g acts as  (g m)(r) = R m(g^{-1} r)  with a spin matrix R that is
the axial-vector representation of the spatial operation; a uniform field
transforms with the same R.

    element   spatial map          R                   skyrmion number Q
    sigma_x   x -> -x              diag(+1, -1, -1)    Q -> -Q
    sigma_y   y -> -y              diag(-1, +1, -1)    Q -> -Q
    C2        r -> -r              diag(-1, -1, +1)    Q ->  Q
    C4        (x, y) -> (-y, x)    Rz(90 deg)          Q ->  Q

C4 is the lattice remnant of the continuous combined rotation C_phi.
"""
import numpy as np

ELEMENTS = {
    "sigma_x": np.diag([1.0, -1.0, -1.0]),
    "sigma_y": np.diag([-1.0, 1.0, -1.0]),
    "C2": np.diag([-1.0, -1.0, 1.0]),
    "C4": np.array([[0.0, -1.0, 0.0], [1.0, 0.0, 0.0], [0.0, 0.0, 1.0]]),
}


def _source_indices(name, N):
    ii, jj = np.meshgrid(np.arange(N), np.arange(N), indexing="ij")
    if name == "sigma_x":
        return (-ii) % N, jj
    if name == "sigma_y":
        return ii, (-jj) % N
    if name == "C2":
        return (-ii) % N, (-jj) % N
    if name == "C4":
        return jj, (-ii) % N
    raise KeyError(name)


def act(name, m):
    """Apply the group element to a spin configuration m (N, N, 3)."""
    si, sj = _source_indices(name, m.shape[0])
    return m[si, sj] @ ELEMENTS[name].T


def transform_field(name, h):
    """Apply the group element to a uniform (axial) field h (3,)."""
    return ELEMENTS[name] @ np.asarray(h, dtype=float)
