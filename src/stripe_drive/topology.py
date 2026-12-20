"""Lattice skyrmion number (Berg-Luscher)."""
import numpy as np


def _solid_angle(a, b, c):
    num = np.einsum("...i,...i", a, np.cross(b, c))
    den = (1.0 + np.einsum("...i,...i", a, b) + np.einsum("...i,...i", b, c)
           + np.einsum("...i,...i", c, a))
    return 2.0 * np.arctan2(num, den)


def skyrmion_number(m):
    """Q = (1/4pi) * sum of signed solid angles over the two triangles of each plaquette.

    Q is an integer for any configuration, but for rough configurations (large
    nearest-neighbour angles) its value depends on the choice of diagonal, so it
    is a well-defined physical charge only for smooth textures.
    """
    a = m
    b = np.roll(m, -1, 0)
    c = np.roll(np.roll(m, -1, 0), -1, 1)
    d = np.roll(m, -1, 1)
    return float((_solid_angle(a, b, c) + _solid_angle(a, c, d)).sum() / (4.0 * np.pi))
