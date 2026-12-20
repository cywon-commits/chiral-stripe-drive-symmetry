"""The C integrator must reproduce the Python reference on a small system."""
import math
import os
import shutil
import subprocess

import numpy as np
import pytest

from stripe_drive import evolve, skyrmion_number

ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))


@pytest.mark.skipif(shutil.which("gcc") is None, reason="needs gcc")
def test_c_matches_python(tmp_path):
    exe = tmp_path / "llg_drive"
    subprocess.run(["gcc", "-O2", "-o", str(exe), os.path.join(ROOT, "src", "c", "llg_drive.c"), "-lm"], check=True)
    N, D, alpha, w = 16, 0.41421, 0.1, 0.5
    Hs, A, B = [0.01, -0.02, 0.03], [0.05, 0.0, 0.04], [0.0, 0.06, 0.02]
    rng = np.random.default_rng(3)
    m0 = rng.normal(size=(N, N, 3))
    m0 /= np.linalg.norm(m0, axis=-1, keepdims=True)
    m0.astype("<f8").tofile(tmp_path / "init.bin")
    T = 2 * math.pi / w
    spp = math.ceil(T / 0.05)
    spp += (16 - spp % 16) % 16
    dt = T / spp
    args = [str(exe), N, D, alpha, 0.05, w, 2, 1, 0, 2, *Hs, *A, *B]
    out = subprocess.run([str(a) for a in args], cwd=tmp_path, check=True, capture_output=True, text=True).stdout
    mC = np.fromfile(tmp_path / "final.bin", dtype="<f8").reshape(N, N, 3)
    h = lambda t: np.array(Hs) + np.array(A) * np.cos(w * t) + np.array(B) * np.sin(w * t)
    mP = evolve(m0, h, 2 * spp, dt=dt, alpha=alpha, D=D)
    assert np.abs(mC - mP).max() < 1e-9
    assert abs(float(out.split(",")[5]) - skyrmion_number(mP)) < 0.06
