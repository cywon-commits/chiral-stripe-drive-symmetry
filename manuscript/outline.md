# Paper I outline (working)

Working title: Drive symmetry and the folding of the stripe state: selection rules for skyrmion creation by uniform oscillating fields in chiral magnets. Target: Phys. Rev. B.

One claim: when a uniform oscillating field creates a net skyrmion number Q from stripes, the mean Q reverses sign when the handedness of the drive is reversed, and Q appears only above the static metastability limit (fold field) of the stripe state. The shape of the Q band is reported as an observation.

## Sections
1. Introduction
2. Model and symmetry: group of the damped LLG equation, residual symmetry of the stripes, selection rules per drive
3. Uniform rotating state: rotating frame, damping-like torque, linear stability, transient growth proportional to alpha/omega
4. Folding of the stripe state: loop on the spin sphere, 1D problem in the rotating frame, circle ansatz, lattice comparison
5. Dynamical phase diagram: stripes / Q / uniform, shape of the Q band, omega -> 0 limit, sign statistics
6. Discussion

## Figures
| Fig. | Content | Status |
| --- | --- | --- |
| 1 | Setup and symmetry (schematic) | figures/setup.png |
| 2 | Selection rules: <Q> per drive | figures/selection_rules.png |
| 3 | Uniform rotating state: decay and transient growth, prediction vs measurement | figures/uniform_state.png (lam0 = 16 lattice). Floquet calculation with precession (scripts/uniform_floquet.py): all exponents negative at 64 drives; it coincides with Eq. 4, and the slow decay in the simulation at omega = 0.01 H_D after the maximum is a second-order effect of the noise amplitude (scripts/run_uniform_nonlinear.py): closed |
| 4 | Loops on the spin sphere; h_eq, h_fold and ansatz vs psi | figures/fold_and_equilibrium.png |
| 5 | Dynamical phase diagram in (omega/alpha, h0) with the sign of Q | draft figures/phase_diagram.png from data/phase_diagram_ramp.csv (ramped drive) |
| SM | Long-wavelength instability without Q, lattice anisotropy, run-length dependence | data available |

## Calculations still needed
1. Task A (selection rules) with diagonal stripes: done, see data/selection_rules_diag*.csv
2. Fold field on the diagonal lattice and at lam0 = 64 (continuum limit): done, 0.747 H_D, see data/fold_continuum.csv
3. Phase diagram in the 128 x 128 box: done at 45 points, 2 seeds (data/phase_diagram.csv, figures/phase_diagram.png); still open: lower edge from the zero of the growth rate, more seeds, the island at w = 0.05, h0 = 1.10 H_D
4. Damping dependence (alpha = 0.05, 0.2): done at 3 seeds, see data/alpha_dependence.csv; state the sign rule as an antisymmetry under reversal of handedness, with the sign statistics per alpha
5. Box-size dependence (N = 128): done at 12 points, see data/box_size_runs.csv; use N = 128 for the final phase diagram
6. References: 9 of 14 read in the original (arXiv versions) on 2026-12-23; not read in full: Toner 1981, Stein 1978, Milde 2013, Fajans 2001, Shimizu 2026 (Paper I does not rest on them)
7. Compare h_fold(psi) with the equilibrium transition line of Laliena et al. 2016 (zero anisotropy, their Fig. 2b); done on the lam0 = 32 chain (scripts/equilibrium_line.py, data/equilibrium_vs_fold.csv): h_fold - h_eq = 0.43, 0.065, 0.005 H_D at psi = 5, 40, 60-70 deg; equal within the 0.01 step from 75 deg on (continuous end). Reading the numbers off Laliena Fig. 2b: open

## Decisions
- Dislocation velocity sign structure (Task B) is not part of Paper I; it moves to Paper II or III.
- Final runs for Fig. 5 should switch the drive on with a ramp (two periods): the Q island at w = 0.05, h0 = 1.10 H_D is produced by the sudden switch-on; the Q band does not depend on the protocol (data/island.csv, data/band_protocols_runs.csv).

## Prior work that narrows the claims (2026-12-23)
- Miyake and Mochizuki, PRB 101, 094419 (2020), doi:10.1103/PhysRevB.101.094419: rotating-frame field (h0, 0, -omega) and the m_z of the uniform state are derived there (their Eqs. 9 and 17). They start from the field-polarized state with a static perpendicular field, find no skyrmions in a uniform system and need two rectangular holes. Cite for the rotating frame; new here: no bias field, no holes, start from stripes; damping-like torque; linear stability of the uniform rotating state; selection rules.
- Laliena et al., PRB 93, 134424 (2016), doi:10.1103/PhysRevB.93.134424, and Masaki, PRB 101, 214424 (2020), doi:10.1103/PhysRevB.101.214424: the y-uniform stripe problem is the monoaxial chiral helimagnet with zero anisotropy in a tilted field (DM axis = stripe direction; their dimensionless field = h/H_D). The equilibrium transition to the uniform state is continuous near the two axes and discontinuous at intermediate angles. Section 4 must present h_fold(psi) as the metastability limit of the fixed-period stripe state that belongs to this known discontinuous transition, not as a new transition. New here: the curve h_fold(psi), the circle ansatz, and that it bounds dynamic Q creation from below.
- Mueller, Rosch and Garst, New J. Phys. 18, 065006 (2016), doi:10.1088/1367-2630/18/6/065006: kink energy vanishes at h = pi^2/16 (their Eq. 16), same as our h_c; with open edges the field-polarized state is unstable at the edge below 0.4067 H_D. Our boxes are periodic; mention in the discussion.

## Draft
manuscript/paper1.tex (REVTeX 4.2), first draft 2026-12-23. Figs. 1-4 drawn by figures/fig_*.py; Fig. 5 = figures/phase_diagram.png.

Antisymmetry test with 100 seeds per sense (2026-12-23): +2.02 +- 0.13 and -2.06 +- 0.14, sum -0.05 +- 0.19. Closed.
