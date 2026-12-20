"""Stage-3 check 1: every claimed symmetry element maps solutions of the damped,
driven lattice LLG equation to solutions; three non-symmetries do not."""
import numpy as np
import pytest

from stripe_drive import ELEMENTS, act, evolve, skyrmion_number, transform_field

N, NSTEPS, W = 24, 1000, 0.7
HS, HA = np.array([0.03, -0.02, 0.05]), np.array([0.04, 0.06, 0.08])


def generic_drive(t):
    return HS + HA * np.cos(W * t + 0.3)


def hz_drive(t):
    return np.array([0.0, 0.0, 0.1]) * np.cos(W * t)


@pytest.fixture(scope="module")
def m0():
    rng = np.random.default_rng(1)
    m = rng.normal(size=(N, N, 3))
    return m / np.linalg.norm(m, axis=-1, keepdims=True)


@pytest.fixture(scope="module")
def m_generic(m0):
    return evolve(m0, generic_drive, NSTEPS)


@pytest.mark.parametrize("name", list(ELEMENTS))
def test_element_is_symmetry(name, m0, m_generic):
    mB = evolve(act(name, m0), lambda t: transform_field(name, generic_drive(t)), NSTEPS)
    assert np.abs(act(name, m_generic) - mB).max() < 1e-8


def test_mirror_with_half_period_shift(m0):
    """G = sigma_x * T_half is a symmetry of the linearly polarised h_z drive."""
    mA = evolve(m0, hz_drive, NSTEPS)
    mB = evolve(act("sigma_x", m0), hz_drive, NSTEPS, t0=np.pi / W)
    assert np.abs(act("sigma_x", mA) - mB).max() < 1e-8


def test_mirror_without_shift_is_not_symmetry(m0):
    mA = evolve(m0, hz_drive, NSTEPS)
    mB = evolve(act("sigma_x", m0), hz_drive, NSTEPS)
    assert np.abs(act("sigma_x", mA) - mB).max() > 0.1


def test_spin_inversion_is_not_symmetry_with_damping(m0, m_generic):
    mB = evolve(-m0, lambda t: -generic_drive(t), NSTEPS)
    assert np.abs(-m_generic - mB).max() > 0.1


def test_spin_only_rotation_is_not_symmetry(m0, m_generic):
    R = np.diag([-1.0, -1.0, 1.0])
    mB = evolve(m0 @ R.T, lambda t: R @ generic_drive(t), NSTEPS)
    assert np.abs(m_generic @ R.T - mB).max() > 0.1


def test_skyrmion_number_transformation():
    ii, jj = np.meshgrid(np.arange(N), np.arange(N), indexing="ij")
    x, y = ii - N / 2 + 0.37, jj - N / 2 - 0.21
    r = np.hypot(x, y) + 1e-12
    th = 2 * np.arctan2(4.0, r)
    m = np.stack([np.sin(th) * x / r, np.sin(th) * y / r, np.cos(th)], -1)
    m = evolve(m, lambda t: np.array([0.0, 0.0, 0.25]), 500, alpha=0.5)
    q = skyrmion_number(m)
    assert abs(q + 1.0) < 1e-6
    for name, sign in [("sigma_x", -1), ("sigma_y", -1), ("C2", 1), ("C4", 1)]:
        assert abs(skyrmion_number(act(name, m)) - sign * q) < 1e-6
    assert abs(skyrmion_number(-m) + q) < 1e-6
