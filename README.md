# chiral-stripe-drive-symmetry

Code for Paper I of the chiral-stripe series: **drive symmetry and topological-charge
selection rules for the stripe phase of a two-dimensional chiral magnet**
(target journal: Physical Review B).

## Question

For a 2D magnet with exchange and interfacial DMI, how does the space-time symmetry left
by a uniform drive (its polarisation, bias and in-plane direction) decide
(a) whether a net skyrmion number can be generated and
(b) in which direction dislocations of the stripe pattern move?

With Gilbert damping, time reversal is not a symmetry of the dynamics; only mirrors,
combined rotations and time translations remain. The selection rules follow from these.

## Model and conventions

See the docstring of `src/stripe_drive/llg.py`. Square lattice, periodic boundaries,
exchange `J`, interfacial DMI `D`, uniform field `h(t)`, damping `alpha`.
The helix wave number on the lattice satisfies `tan(q a) = D / J`.

## Layout

| Path | Content |
| --- | --- |
| `src/stripe_drive/` | model, integrator, group elements, skyrmion number |
| `tests/` | unit tests; exact small-system checks that every later run must reproduce |
| `scripts/` | run scripts (one per data set) |
| `data/` | outputs (CSV/NPZ) with seeds, parameters and commit hash |
| `figures/` | one script per figure, reading only `data/` |
| `manuscript/` | LaTeX (REVTeX) |
| `docs/work_spec.md` | work specification for the next calculations |

## Run

```
pip install -e . pytest
pytest -q
```

## Status

| Check | Prediction | Result |
| --- | --- | --- |
| Group elements map solutions to solutions (`tests/test_symmetry.py`) | sigma_x, sigma_y, C2, C4 and sigma_x*T_half (h_z cos wt) are symmetries; spin inversion, spin-only rotation and an unshifted mirror are not | passes: difference < 1e-10 for symmetries, of order 1 for the controls |
| Q under the elements | mirrors flip Q, rotations keep it | passes on a smooth skyrmion state |
| Period-averaged Q, reduced Task A (`scripts/run_taskA_reduced.py`, `data/taskA_reduced.csv`, `data/taskA_bias_partner.csv`; N = 64, lambda0 = 16, 12 seeds) | linear drives: <Q> = 0; bias and circular drives: sign set by bias / handedness | random start: linear z, x, y give <Q> consistent with 0; +Hz bias -11.3(4) and its mirror partner +11.4(6); circular +5.7(3) / -6.0(4). Stripe start: Q stays 0 except for strong linear z (fluctuating, mean 0) and circular (+0.5(1) / -0.4(1)) |
| Threshold scan from aligned stripes (`scripts/run_threshold.py`, `data/threshold.csv`; lambda0 = 8, 16, 32, w = 0.7 D^2, 4 seeds) | Q changes only above a threshold amplitude; linear drive keeps <Q> = 0 | circular: Q > 0 appears between 0.45 and 0.80 H_D and the texture gives way to the uniform rotating state above 1.0-1.3 H_D, where m_z = -w / sqrt(w^2 + h0^2) to three digits; linear z: Q fluctuates above 0.6-1.3 H_D with mean consistent with 0 |
| Circular-drive map from aligned stripes (`scripts/run_circular_map.py`, `data/circular_map.csv`, `figures/fig_circular_map.py`; lambda0 = 16, 7 x 7 points, 3 seeds) | uniform rotating state has m_z = -w / sqrt(w^2 + h0^2) | 14 uniform cells agree within 0.0006; net Q appears in an amplitude band for w <= H_D: lower edge 0.6-0.8 H_D independent of w for w <= 0.5 H_D, upper edge rising with w; no band at w = 1.4 H_D |
| Dislocation velocity sign structure | see `docs/work_spec.md`, Task B | not yet run |

## License

MIT.
