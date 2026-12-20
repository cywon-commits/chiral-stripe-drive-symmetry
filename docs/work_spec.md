# Work specification: stage-3 calculations for Paper I

Evidence grades used below: [proved], [checked numerically], [conjecture].

## Common setup

* Model, sign conventions and integrator: `src/stripe_drive/llg.py`. Do not change them.
* Units: J = 1, lattice constant a = 1, time in units of 1/J.
* Stripe period lambda0 = 16: D = tan(2 pi / 16) = 0.41421 (lattice helix condition tan q = D/J).
  Repeat key runs at lambda0 = 8 and 32 to expose lattice discreteness.
* Initial stripe state (q along x) for D > 0 with the sign convention of the code:
  m = (-sin(q x + phi0), 0, cos(q x + phi0)), DMI energy -D sin q per x bond (unit test U2).
* Damping alpha = 0.1 unless stated. RK4, dt = 0.02; halve dt once per task to confirm.
* Record for every run: parameters, seed, git commit hash.

## Unit tests that must pass before any production run

* U1: `tests/test_symmetry.py` (already in the repository).
* U2: the helix with tan q = D/J is stationary under `evolve` at h = 0 and has energy per site
  e = -J (1 + cos q) - D sin q; the helix with opposite chirality has higher energy.
* U3: a state and its sigma_x image, driven by h_z cos(w t) and by the half-period-shifted
  drive, have skyrmion numbers Q_B(t) = -Q_A(t + T/2) at every stroboscopic time.

## Task A: period-averaged skyrmion number for four drives

Predictions (plan document, stage 1, rules 1-3):

* A1 [proved]: linear drive h_z cos(w t) or h_x cos(w t): the period-averaged Q vanishes for a
  G-symmetric steady state; for an ensemble of initial perturbations the distribution of <Q>
  is symmetric about zero.
* A2 [proved]: bias H_z plus h_z cos(w t): <Q>(-H_z) = -<Q>(H_z) for mirror-related initial states.
* A3 [proved]: circular in-plane drive h0 (cos w t, +/- sin w t, 0): <Q> changes sign with handedness.
* A4 [conjecture]: the amplitude at which |<Q>| first becomes nonzero depends on a / lambda0.

Runs:

* N = 64 and 128; initial state = aligned stripes plus Gaussian noise of amplitude 1e-3
  (the exact stripe state is G-symmetric and stays so; noise is required to test selection).
* Seeds: 16 per parameter point. The sigma_x image of a seed tracks its partner exactly only for
  short times: in a chaotic regime round-off differences between the two runs are amplified, so the
  mirror relation is tested exactly at short times (U3) and statistically at long times.
* Scan: w in {0.25, 0.5, 1, 2} x w_Q with w_Q = sqrt(2) D^2 / (2 J) the uniform-mode
  frequency in these units (to be confirmed by a ring-down in U4); amplitude 6 values
  from 0.02 to 0.6; bias H_z in {0, +/-0.05, +/-0.1}.
* Length: 300 drive periods; average Q over the last 100, sampled 16 times per period.
* Also store the maximum nearest-neighbour angle; Q is trusted only where it stays below 90 degrees.

Output: `data/taskA.csv` with columns
drive, w, h0, Hz, handedness, N, lambda0, seed, mirrored, Q_mean, Q_std, max_angle.

Pass criteria: mirror pairs give opposite Q at short times (U3); ensemble mean of <Q> consistent with zero for linear drives; nonzero with the predicted
sign reversals for bias and circular drives.

## Task B: sign structure of the dislocation velocity under an in-plane field

Predictions [proved as symmetry-allowed forms; non-vanishing coefficients are conjecture],
for q along x, unstrained background, to second order in h; s_b = +/-1 is the side on which the
extra half-stripe lies, s_Q = +/-1 the polarity (Q = s_Q / 2):

| field | climb v_y | glide v_x |
| --- | --- | --- |
| h along q (x) | a1 h + c2 h^2 s_b | s_Q (d1 h + e2 h^2 s_b) |
| h along stripes (y) | beta1 h s_Q + alpha2 h^2 s_b | delta1 h + eps2 h^2 s_b s_Q |

Runs:

* Geometry: N_x = 128, N_y = 256, periodic. One dislocation pair with opposite s_b separated by
  N_y / 2 along y, built from the phase field
  Phi = q x + phi0 + atan2(y - y1, x - x1) - atan2(y - y2, x - x2), then relaxed at h = 0.
  phi0 selects the polarity; build all four (s_b, s_Q) combinations by applying sigma_x, sigma_y, C2
  to one relaxed configuration (exact images).
* Static field h in {+/-0.01, +/-0.02, +/-0.04} along x and along y.
* Track the core as the maximum of |topological charge density| smoothed over lambda0 / 2;
  velocity from a linear fit over the interval in which the pair separation changes by less than 10%.
* Remove the zero-field drift (pair attraction) by subtracting the h = 0 run.

Output: `data/taskB.csv` with columns field_dir, h, s_b, s_Q, vx, vy, vx_err, vy_err.

Pass criteria: (i) exact images give exactly mapped trajectories (reuse of U1 logic);
(ii) odd/even parts in h and their dependence on s_b, s_Q match the table;
(iii) for h along x the climb velocity does not depend on s_Q; for h along y the part linear in h
changes sign with s_Q.

## Not in this repository

Smectic elastic constants, resonant depinning and labyrinth statistics belong to the
follow-up papers and get their own repositories.
