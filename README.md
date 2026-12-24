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

### Stage-2 checks of the circular map (`scripts/run_stage2_checks.py`)

- Conical saturation field on the lattice, h_sat = 2(sqrt(J^2 + D^2) - J) = 0.960 H_D: a static field along the stripes gives the conical state with V = 1 - (h/h_sat)^2 and Q = 0 (`data/stage2_static.csv`).
- A static field along q keeps the strained cycloid (V equal to the 1D chain value) up to 1.0 H_D; the 2 pi wall energy changes sign at h_c = 0.592 H_D (continuum pi^2/16), so the stripes are metastable above h_c.
- The uniform rotating state is linearly stable at all 49 map points; ln V(t)/V(0) follows the linear mode sum within 1-6 % (`data/stage2_uniform.csv`). Transient growth scales as alpha/omega and breaks the uniform state only for omega <= 0.005 H_D at h0 = 0.3 H_D (`data/stage2_traces.csv`).
- `llg_drive` now also prints V_first, V_last, V_max (three extra columns) and takes init = 3 (uniform rotating start) and the CSDS_TRACE environment variable.

### Linear stability of the driven stripes (`scripts/run_stripe_floquet.py`, `scripts/run_stripe_controls.py`)

- Growth rates of y-dependent perturbations (k_y = 2 pi n / 64) of stripes under the circular drive, from noise 1e-6 (`data/stripe_floquet.csv`). For w = 0.2-0.5 H_D all modes decay for h0 = 0.5-0.7 H_D and grow at 0.8 H_D, fastest at n = 6-8; at w = 0.7 H_D growth starts at 0.5 H_D.
- Lattice artefact: with no field, stripes along a lattice axis are unstable at n = 1, 2 (`data/stripe_controls.csv`), because the helix along a diagonal is lower in energy by 1.6e-3 J per site (order D^4/16). A static field along q keeps this long-wavelength growth; a field along the stripes removes it.

### Diagonal stripes and the fold of the stripe state (`scripts/run_diag_checks.py`, `scripts/stripe_fold_field.py`, `scripts/static_oblique_hessian.py`)

- Stripes along the lattice diagonal (wavelength 22.6, D = 0.2813) are the stable orientation: with no field every modulation along the stripes decays to round-off (`data/diag_floquet.csv`). Production runs should use this geometry (`init = 4`, `CSDS_DIAG`).
- Static in-plane field at angle psi from q: the stripe state stops existing at h_fold(psi), with a minimum of 0.72 H_D (lam0 = 16) and 0.74 H_D (lam0 = 32) near psi = 40 deg; h_fold reaches h_sat at psi = 90 deg and exceeds 1 H_D near psi = 0 (`data/stripe_fold_field_lam*.csv`).
- Circular drive, diagonal stripes: Q appears between 0.8 and 0.9 H_D (w = 0.2 and 1.0 H_D) and between 0.7 and 0.8 H_D (w = 0.5 H_D), above the fold field in all three (`data/diag_map.csv`). The fastest linear mode is the longest one in the box (n = 1); it grows from 0.70 H_D at w = 0.5 H_D and from 0.60 H_D or below at w = 1.0 H_D and saturates without Q. This replaces the earlier reading of the axis-aligned lam0 = 16 runs (fastest mode n = 6-8, threshold independent of w).

### Slow circular drive across the fold (`scripts/run_slow_drive.py`)

- Diagonal stripes, w = 0.02, 0.05, 0.1 H_D, h0 = 0.65-0.90 H_D, one seed (`data/slow_drive.csv`, traces in `data/slow_drive_traces.csv`).
- Below the fold field (0.65 and 0.70 H_D) the stripes survive with Q = 0 at all three frequencies. At w = 0.02 H_D they are destroyed at 0.75 H_D, i.e. between 0.70 and 0.75 H_D, as the static fold field 0.74 H_D predicts. The field at which the stripes are destroyed rises with w: 0.70-0.75 (w = 0.05), 0.75-0.80 (w = 0.1) H_D.
- Above it the end state is the uniform rotating state with Q = 0 in five of eight runs and a texture with Q = +3 to +4 in three (w = 0.02 at 0.90, w = 0.05 at 0.75, w = 0.1 at 0.80 H_D).

### Analytic fold field: circle ansatz (`scripts/fold_circle_ansatz.py`, `figures/fig_fold_field.py`)

- One stripe period as a circle on the spin sphere with opening angle rho and axis tilt tau gives eps = sin^2(rho)(1 - 2 cos tau) - 2 b cos(rho) sin(psi + tau), b = h / H_D. The tilt grows as tau = (b^2/2) sin(2 psi) at small field, so the stripes end earliest near psi = 45 deg.
- Rigid circle: fold for psi below about 67 deg, continuous end above; minimum 0.648 H_D at psi = 34 deg (`data/fold_circle_ansatz.csv`).
- With the second-order energy gain of the non-uniform traversal, - b^2 cos^2(psi + tau) / (2 - cos^2 rho): minimum 0.740 H_D at 30-35 deg, against the lattice 0.74 H_D at 40-45 deg (lam0 = 32); the difference over all angles is -0.14 to +0.06 H_D (`data/fold_circle_ansatz_distorted.csv`, `figures/fold_field.png`).

### End-state statistics under the circular drive (`scripts/run_q_statistics.py`)

- Diagonal stripes, w = 0.05, 0.1, 0.2, 0.5 H_D, h0 = 0.75-1.0 H_D, 8 seeds per point, 160 runs (`data/q_statistics.csv`, per run in `data/q_statistics_runs.csv`).
- The end state is the same for all 8 seeds at 19 of 20 points (7 of 8 at the other). With increasing h0 the order is stripes, texture with Q, uniform rotating state.
- Q band: 0.75 H_D only (w = 0.05), 0.80-0.85 (w = 0.1), 0.90-1.00 (w = 0.2), 0.80-1.00 (w = 0.5); the band narrows towards the fold field as w decreases.
- All 71 runs with Q have Q > 0, the sign fixed by the handedness of the drive.

### Follow-ups to the statistics (`scripts/run_followups.py`)

- Slow drive w = 0.02 H_D, 8 seeds: uniform in 8 of 8 at 0.80 and 1.00 H_D; at 0.90 H_D uniform in 7 and Q = +1 in 1, with Q of 1 or 2 appearing during the collapse in 5 of 8 (`data/followup_slow.csv`). The earlier single run with Q = +3 is a minority outcome.
- Runs four times longer (26000 time units): Q stays in all 12 runs at four points of the Q band, changing by at most 1. The stripe point (w = 0.2, h0 = 0.85 H_D) has Q = 0 at 6500 and Q = +4 to +8 from 13000 on in both seeds, so the lower edges from the 6500-unit runs are upper bounds; (w = 0.1, 0.75 H_D) keeps its stripes (`data/followup_long.csv`).

### Damping dependence (`scripts/run_alpha_dependence.py`)

- alpha = 0.05 and 0.2, 3 seeds per point, run length 650/alpha time units, 78 runs (`data/alpha_dependence.csv`, per run in `data/alpha_dependence_runs.csv`).
- Slow drive with w/alpha = 0.2 H_D: stripes at 0.70 H_D and the uniform state at 0.75 and 0.80 H_D for both values of alpha, as for alpha = 0.1. The field at which the stripes are destroyed does not depend on alpha.
- At equal w/alpha the end states agree with alpha = 0.1 exactly for w/alpha = 0.5 H_D (Q at 0.75 H_D only) and within one amplitude step (0.05 H_D) for w/alpha = 1 and 2 H_D.
- Sign of Q: 22 of 24 Q runs have Q > 0; the two with Q = -1 are at alpha = 0.05, w = 0.05 H_D. The symmetry fixes how Q changes when the handedness is reversed, not the sign of each run.

### Selection rules with diagonal stripes (`scripts/run_selection_rules_diag.py`, `scripts/run_antisymmetry.py`)

- 18 drive conditions, 112 runs (`data/selection_rules_diag.csv`, per run in `data/selection_rules_diag_runs.csv`); alpha = 0.1, w = 0.5 H_D unless stated.
- From stripes: Q = 0 in 6 of 6 runs with no drive and with linear drives along z (0.8, 1.2 H_D), along q and along the stripes (0.9 H_D). Circular drive 0.9 H_D: +8.49 +- 0.33 and -8.78 +- 0.33 for the two handednesses.
- From random spins: no drive -0.33 +- 0.92; linear z -0.72 +- 0.48; static field +-0.35 H_D: -5.33 +- 0.92 and +6.17 +- 0.95; bias plus AC and its mirror partner: -5.17 +- 0.48 and +6.67 +- 0.88; circular: +8.71 +- 0.36 and -8.92 +- 0.41.
- Antisymmetry where single runs have either sign (alpha = 0.05, w = 0.05 H_D, h0 = 0.80 H_D, 32 seeds, exact mirror pair): +2.30 +- 0.22 and -1.73 +- 0.25, sum +0.57 +- 0.34 (1.7 standard errors); Q_final has the majority sign in 29 and 26 of 32 runs (`data/selection_rules_diag_mirror.csv`).

### Continuum limit of the fold field (`scripts/fold_continuum.py`)

- Minimum of h_fold over the field angle, field step 0.005 H_D: 0.715 (wavelength 16), 0.740 (32), 0.745 (64) H_D for axis stripes, at psi = 35-45 deg; extrapolation 0.7475 - 8.3 / wavelength^2, i.e. 0.747 H_D in the continuum with a resolution of 0.005 H_D (`data/fold_continuum.csv`).
- Diagonal stripes with period L in u = x + y give the same values as axis stripes of wavelength L (0.740 for L = 32, 0.745 for L = 64): the 1D reduction is the same chain, so this is a consistency check and not an independent one. For the 2D runs (diagonal, L = 32) the fold field is 0.740 H_D.

### Box-size dependence (`scripts/run_box_size.py`)

- 128 x 128 box, alpha = 0.1, 2 seeds at 12 points, plus growth rates at 4 points (`data/box_size_runs.csv`, `data/box_size_floquet.csv`).
- End states agree with the 64 x 64 box at 10 of 12 points. At (w = 0.2, h0 = 0.85 H_D) and (w = 0.5, 0.75 H_D) the larger box ends with Q where the smaller one still had stripes at 6500 time units; the first of these also turned to Q in the long 64 x 64 runs.
- Growth rates at the same wavenumber agree between the boxes (k_s = q0/4: +18.6 against +19.3 at w = 0.5, h0 = 0.70 H_D; +13.5 against +13.5 at w = 0.2, 0.85 H_D; -1.68 against -1.67 at w = 0.2, 0.80 H_D). The longer mode k_s = q0/8 decays, so the fastest mode sits near q0/4 and the 64 x 64 box contains it.
- Q per wavelength^2 is lower in the larger box at slow drive (0.19-0.34 against 0.42 at w = 0.05; 0.31-0.38 against 0.56 at w = 0.1) and the same at w = 0.5 H_D (0.84-1.03 against 0.95-1.00).
- No run in the diagonal geometry has Q below 0.75 H_D; at w = 0.5 H_D the stripes are linearly unstable at 0.70 H_D but end without Q.

### Dynamical phase diagram in the 128 x 128 box (`scripts/run_phase_diagram.py`, `figures/fig_phase_diagram.py`)

- alpha = 0.1, w = 0.05, 0.1, 0.2, 0.5, 1.0 H_D, h0 = 0.70-1.20 H_D, 2 seeds, 90 runs of which 24 are reused from the box-size check (`data/phase_diagram.csv`, per run in `data/phase_diagram_runs.csv`, `figures/phase_diagram.png`).
- Both seeds agree at all 45 points. Q band (h0 / H_D): 0.75 at w = 0.05; 0.80-0.85 at 0.1; 0.85-1.00 at 0.2; 0.75-1.20 at 0.5; 0.85-1.20 at 1.0. Stripes below, the uniform rotating state above where the band ends inside the range.
- No Q below 0.75 H_D (fold field 0.740 H_D); all 44 runs with Q have Q > 0.
- Not explained: Q at w = 0.05 H_D, h0 = 1.10 H_D between uniform points at 1.00 and 1.20 H_D; the lower edge at w = 0.5 H_D lies below those at 0.2 and 1.0 H_D.

### The high-amplitude Q island and the switch-on protocol (`scripts/run_island.py`, `scripts/run_band_protocols.py`)

- `llg_drive` takes CSDS_RAMP (a time): the oscillating part is multiplied by min(1, t / CSDS_RAMP).
- Island at w = 0.05 H_D (N = 64, 4 seeds, `data/island.csv`): with the field switched on at full amplitude along x (45 deg from q) Q remains in 3 of 4 runs at h0 = 1.10 H_D and in none at 1.00, 1.05, 1.15, 1.20 H_D; |Q| reaches 6 within the first quarter period. With a ramp over two periods, or switched on along q or along the stripes, all runs at all five amplitudes end uniform and Q never appears. At w = 0.02 H_D, 0.90 H_D: Q = 1 appears briefly in 2 of 4 sudden runs, none with the ramp. The island is produced by the sudden switch-on at the oblique angle.
- Q band against the protocol (5 points, 3 protocols, 3 seeds, `data/band_protocols_runs.csv`): Q in 44 of 45 runs (one uniform run at w = 0.1, h0 = 0.80 H_D with the ramp). One ramp run at w = 0.05, 0.75 H_D ends with Q = -1, the first negative value at alpha = 0.1.

### Phase diagram with the ramped drive (`scripts/run_phase_diagram_ramp.py`): the version for Fig. 5

- Same grid and box as above, drive amplitude raised linearly over two periods, then 6500 time units; 90 new runs (`data/phase_diagram_ramp.csv`, per run in `data/phase_diagram_ramp_runs.csv`); `figures/phase_diagram.png` now shows these data.
- Both seeds agree at all 45 points. Q band (h0 / H_D): 0.75 at w = 0.05; 0.80-0.85 at 0.1; 0.85-0.95 at 0.2; 0.75-1.10 at 0.5; 0.85-1.20 at 1.0. The top of the band rises with w at every step: 0.75-0.80, 0.85-0.90, 0.95-1.00, 1.10-1.20, above 1.20 H_D.
- Against the sudden switch-on: the island at w = 0.05, h0 = 1.10 H_D is gone; (w = 0.2, 1.00) and (w = 0.5, 1.20) are now uniform; the other 42 points are unchanged.
- No Q below 0.75 H_D; Q > 0 in all 38 runs with Q. The lower edge at w = 0.5 H_D (0.70-0.75) still lies below those at 0.2 and 1.0 H_D (0.80-0.85).

## Equilibrium line versus fold field
`python scripts/equilibrium_line.py` writes `equilibrium_line.csv` (about 6 min on 2 cores): the field at which the modulated state, minimised over its period, has the energy of the uniform state, on the lam0 = 32 chain. `data/equilibrium_vs_fold.csv` joins it with `data/stripe_fold_field_lam32.csv`. The fold field lies above the equilibrium field wherever the transition is discontinuous (psi <= 70 deg).

## Manuscript
`manuscript/paper1.tex` (REVTeX 4.2), first draft.

## Floquet stability of the uniform rotating state
`python scripts/uniform_floquet.py` (about 15 min on 2 cores) writes `uniform_floquet_map.csv`, `uniform_floquet_traces.csv`, `uniform_floquet_end.csv`: full linearised dynamics with precession. All Floquet exponents are negative at 64 drives.

## Nonlinear origin of the slow decay after the transient maximum
`python scripts/run_uniform_nonlinear.py` writes `uniform_nonlinear.csv`: runs from the uniform rotating state at w = 0.01 H_D, h0 = 0.3 H_D with noise 1e-4 to 1e-7, three seeds, and the exact stationary start. The excess over linear theory scales as the square of the noise amplitude; llg_drive now reads CSDS_NOISE and CSDS_N0 for init = 3.

The manuscript builds with pdflatex and REVTeX 4.2 (`texlive-publishers`): run pdflatex twice in `manuscript/`. `manuscript/paper1.pdf` is the build of 2026-12-24.
