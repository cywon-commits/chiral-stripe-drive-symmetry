# Paper I outline (working)

Working title: Drive symmetry and the folding of the stripe state: selection rules for skyrmion creation by uniform oscillating fields in chiral magnets. Target: Phys. Rev. B.

One claim: when a uniform oscillating field creates a net skyrmion number Q from stripes, the sign of Q is fixed by the symmetry of the drive, and the region where Q appears is a wedge that starts at the static fold field of the stripe state.

## Sections
1. Introduction
2. Model and symmetry: group of the damped LLG equation, residual symmetry of the stripes, selection rules per drive
3. Uniform rotating state: rotating frame, damping-like torque, linear stability, transient growth proportional to alpha/omega
4. Folding of the stripe state: loop on the spin sphere, 1D problem in the rotating frame, circle ansatz, lattice comparison
5. Dynamical phase diagram: stripes / Q / uniform, wedge shape, omega -> 0 limit, sign statistics
6. Discussion

## Figures
| Fig. | Content | Status |
| --- | --- | --- |
| 1 | Setup and symmetry (schematic) | to draw |
| 2 | Selection rules: <Q> per drive | recompute with diagonal stripes |
| 3 | Uniform rotating state: m_z and decay rate, prediction vs measurement | data in data/stage2_uniform.csv; recompute with diagonal stripes |
| 4 | Fold of the stripe state: loop schematic and h_fold(psi) | draft figures/fold_field.png |
| 5 | Dynamical phase diagram in (omega/alpha, h0) with the sign of Q | draft figures/phase_diagram.png from data/phase_diagram_ramp.csv (ramped drive) |
| SM | Long-wavelength instability without Q, lattice anisotropy, run-length dependence | data available |

## Calculations still needed
1. Task A (selection rules) with diagonal stripes: done, see data/selection_rules_diag*.csv
2. Fold field on the diagonal lattice and at lam0 = 64 (continuum limit): done, 0.747 H_D, see data/fold_continuum.csv
3. Phase diagram in the 128 x 128 box: done at 45 points, 2 seeds (data/phase_diagram.csv, figures/phase_diagram.png); still open: lower edge from the zero of the growth rate, more seeds, the island at w = 0.05, h0 = 1.10 H_D
4. Damping dependence (alpha = 0.05, 0.2): done at 3 seeds, see data/alpha_dependence.csv; state the sign rule as an antisymmetry under reversal of handedness, with the sign statistics per alpha
5. Box-size dependence (N = 128): done at 12 points, see data/box_size_runs.csv; use N = 128 for the final phase diagram
6. Read the 14 references not yet read in full

## Decisions
- Dislocation velocity sign structure (Task B) is not part of Paper I; it moves to Paper II or III.
- Final runs for Fig. 5 should switch the drive on with a ramp (two periods): the Q island at w = 0.05, h0 = 1.10 H_D is produced by the sudden switch-on; the Q band does not depend on the protocol (data/island.csv, data/band_protocols_runs.csv).
