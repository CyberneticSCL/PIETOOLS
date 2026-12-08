# Stock executives off the unit box – 12/03/2026

Question (open item of `cleaning/private/positivity_1202/REPORT.md`, Section 7): do `PIETOOLS_stability` and
`PIETOOLS_Hinf_gain` lose accuracy or certify wrongly when the PIE domain lies away from [0,1], and does posing their
LPIs on the unit box remove the effect? Every number below is measured unless marked otherwise. Chronology in
`RUN_LOG.md`, drivers in `harness/`, one CSV row per run in `results/`, MATLAB output in `logs/`.

`logs/` (37 files of MATLAB output, 9.5 MB) is kept out of git. Since 12/06/2026 it lies at
`C:\Users\mpeet\cuadmm_out\domain_scaling_1203\logs` on the workstation; each `logs/` path in these records refers
to that folder.

The executive edit drafted on 12/03 (`executives/utility_functions/exec_unitbox.m` and the nine executives that call
it) is not in the toolbox: since 12/06/2026 it is stored as `patches/exec_unitbox.patch`, which `git apply` restores
on HEAD b43ddad8, pending the maintainer's decision.

## Summary

- **Wrong certifications.** Posed on its own domain at its default settings, `PIETOOLS_stability` (form 'P', 1-D
  tier 'heavy') certified unstable heat equations as stable in 36 of 61 false 1-D cases, up to lam = 1.5 lam*, on
  14 of 22 intervals: every interval tested with max|s| >= 3 except one ([1,3] with the Robin end), and none with
  max|s| <= 2. In two variables it did the same on both rectangles with max|s| >= 3 ([2,3]x[3,5], [5,6]x[5,6]).
  `PIETOOLS_Hinf_gain` (form 'Q', tier 'light') certified 14 of 30 gain bounds below the true gain: 99–100 % below
  on [5,6], [10,11] and [5,10] (2.16e-5 for the gain 1/12 on [10,11]).
- **The gates in use do not catch them.** Every one of these runs ended with MOSEK status 'optimal'; 30 of the 38
  stability certificates and all 14 gain bounds also pass the gate of the example records, status 'optimal' with
  SDP residual eta <= 1e-7. The function-space residual does catch them: over all runs, tiers and solvers, B/S >=
  3.9e-3 for every wrong stability certificate against <= 3.8e-6 for every certificate posed on the unit box, and
  in 1-D the solved derivative operator T'PA + A'PT has a positive Rayleigh quotient in all 51 wrong certificates
  and in none posed on the unit box.
- **Loss of accuracy.** Even where the verdict is right, the stock certificates off [0,1] are not certificates in
  function space: B/S reaches 1.5e-3 on [2,3], 29 on [10,11] and 8.1e4 on [20,21] for true cases. On [0,0.1] one true
  case is missed and the gain is overestimated by 11 %.
- **Posing the LPI on the unit box removes the effect in every case measured.** With the PIE carried to [0,1] by the
  unitary change of variables U and the stock executive unchanged (version c), no false case was certified in 1-D
  or 2-D, every true stability case (66 in 1-D at the defaults, 8 in 2-D) and all 30 gains were certified, and
  every gain lies within 9.4e-7 (relative) of the truth. The map takes 5–13 ms per PIE, and its rounding is bounded
  by 8.2e-10 (1-D) and 2.1e-8 (2-D) in operator norm. Carrying the PDE itself to [0,1] (version b) is equally
  sound for stability but certified two gains below the truth (by 2.2e-4 on [0,10], where it multiplies u_xixi by
  1/L^2 = 0.01 and the output by L = 10).
- **Recommendation** (Section 5): pose the LPI of every executive on the unit box by U, as the prototype
  `harness/ds_stability_unit.m` does, and map returned operators back by U'(.)U; and certify on a function-space
  residual (B/S), not on the solver status, eta or relres.
- **The edit, drafted on request** (Section 7, uncommitted): `executives/utility_functions/exec_unitbox.m` and the
  nine executives that call `exec_pie`, mapping only boxes on which some |s_k| exceeds 2. Mapping every non-unit
  box cost five library results on boxes within [-2,2]^n (DDE18, DDE24 and a delay-PDE example certified ->
  'unknown'), where no false certificate was measured. Gated, it reproduces stock bit for bit on every box within [-2,2]^n tested (19 unit-box runs, the 66 DDE and NDS/DDF library rows, two delay-PDE examples) and removes every false certificate measured off it.

## 1. Method

**Systems with closed-form truth** (`harness/ds_sys.m`), on intervals [a, a+L] and rectangles:

| Family | PDE | Truth |
|---|---|---|
| D | u_t = u_ss + lam u, u(a) = u(a+L) = 0 | stable iff lam < lam* = pi^2/L^2 |
| R | u_t = u_ss + lam u, u(a) = 0, u_s(a+L) + u(a+L) = 0 | lam* = k^2, k the least positive root of k cos(kL) + sin(kL) = 0 |
| G | u_t = u_ss + lam u + w(t), z = int u ds, Dirichlet ends | L2 gain gam* = ((2/k) tan(kL/2) - L)/lam, k = sqrt(lam); L^3/12 at lam = 0 |
| D2 | u_t = u_xx + u_yy + lam u on a rectangle, Dirichlet | lam* = pi^2 (1/L_1^2 + 1/L_2^2) |

For G, the input operator is the adjoint of the output operator, so |G(i om)| <= G(0) mode by mode and the L2 gain
is G(0) = int g, with -g'' - lam g = 1 and Dirichlet ends. A stability case is true for lam < lam* and false for
lam > lam*; a certified gain bound is wrong when gam < gam*(1 - 1e-6).

**Three versions of each case** (`harness/ds_row.m`):
- a – the PIE of the PDE on its domain, as `convert` returns it: the stock path;
- b – the PDE carried to [0,1]^n by s_k = a_k + L_k xi_k (u_ss = u_xixi/L^2, u_s = u_xi/L, ds = L dxi), then
  converted;
- c – the PIE of version a carried to the unit box: each operator X replaced by U X U', U the unitary map
  (Ux)(xi) = prod_k sqrt(L_k) x(a_k + L_k xi_k), the identity on R^n (`harness/ds_unitpie.m`, RESCALE_DOM of
  `executives/PIETOOLS_positivity.m`). The stock executive runs unchanged on the rescaled PIE: this is the prototype
  of rescaling before the LPI.

In exact arithmetic a and c pose the same LPI: P -> U P U' maps the feasible operators of one onto those of the
other, and the affine map keeps polynomial degrees. For the Dirichlet heat equation, b is c scaled: its state is
L^(3/2) times that of c, (T_b, A_b) = L^-2 (U T U', U A U'), which scales the derivative operator and leaves
feasibility unchanged, and in G, B_b = L^(-1/2) U B and C_b = L^(-3/2) C U', which leaves the transfer function
unchanged.

**Measured per run.**
- certified – the flag of the executive (MOSEK status 'optimal' or 'inaccurate'); gate – status 'optimal' and
  eta <= 1e-7, the gate of the example records since 12/02;
- eta, relres – the residual of the SDP equality system at the returned point x (`sossolve`): eta =
  max_i |r_i|/(||A_i|| ||x||_inf + |b_i|), relres = ||Ax - b||/||b||;
- res, B, S – for the solved operator X (the derivative operator T'PA + A'PT, or the KYP operator) and its slack N
  (X <= 0 imposed as -X = N, N = sum Z'(gQ)Z): E = -X - N; res is the largest |coefficient| of E over max(1, that
  of X); B and S bound the operator norms of E and X (OPNORM_BOUND in 1-D, ND_BOUND in 2-D, read from
  `executives/PIETOOLS_positivity.m`). With N >= 0, <x, X x> <= B ||x||^2, so B/S is the relative function-space
  residual of the certificate;
- lmax(X) – the largest Rayleigh quotient of X on the orthonormal Legendre subspace of degree 24 (PIE_DISC, 1-D);
  a value > 0 shows that X <= 0 fails, so the solved P is not a Lyapunov operator;
- time (conversion and map, build, solve, check) and peak memory (PeakWorkingSet64 of the MATLAB process).

**Settings.** The default of each executive, as a user calls it: `PIETOOLS_stability(PIE,[],'P')` (1-D 'heavy',
2-D 'light' with `simplify` 1) and `PIETOOLS_Hinf_gain(PIE,[],'Q')` ('light'); MOSEK 11.0.30. Subsets at 'light'
and with SeDuMi in Section 2.5. Code: an export of c4557f5e; `harness/ds_setup.m` asserts that every name the
harness calls resolves once, inside the export. HEAD moved to 1ab117f4 during the study; in the toolbox folders the
two differ only by the new `executives/PIETOOLS_positivity.m` and by `lpi_programming/misc/get_lift_degs.m`, whose
change concerns operators without spatial variables, so the results apply to 1ab117f4 (from the diff; not rerun).

## 2. Results

### 2.1 Stability, Dirichlet ends (family D, `results/sweep_D.csv`)

17 intervals x lam/lam* in {0.5, 0.9, 0.99} (true) and {1.01, 1.1, 1.5} (false) x 3 versions = 306 runs, 192 s,
peak 1.39 GB. "false cert." counts certified unstable systems; in parentheses, those of version a that also pass the
eta gate. The maxima are over certified rows.

| domain | true cert. a / b / c | false cert. a / b / c (a passing the gate) | max eta a / b / c | max relres a / b / c | max B/S a / b / c | max lmax(X)/S a |
|---|---|---|---|---|---|---|
| [0,1] | 3/3 / 3/3 / 3/3 | 0 / 0 / 0 of 3 (0) | 1.0e-10 / 1.0e-10 / 1.0e-10 | 1.6e-08 / 1.6e-08 / 1.6e-08 | 1.5e-09 / 1.5e-09 / 1.5e-09 | ≤ 0 |
| [0.5,1.5] | 3/3 / 3/3 / 3/3 | 0 / 0 / 0 of 3 (0) | 6.1e-10 / 1.0e-10 / 1.0e-10 | 2.6e-07 / 1.6e-08 / 1.6e-08 | 8.6e-07 / 1.5e-09 / 1.5e-09 | ≤ 0 |
| [1,2] | 3/3 / 3/3 / 3/3 | 0 / 0 / 0 of 3 (0) | 9.1e-10 / 1.0e-10 / 1.0e-10 | 1.4e-06 / 1.6e-08 / 1.6e-08 | 4.1e-06 / 1.5e-09 / 1.5e-09 | ≤ 0 |
| [2,3] | 3/3 / 3/3 / 3/3 | 3 / 0 / 0 of 3 (2) | 5.9e-05 / 1.0e-10 / 1.0e-10 | 1.0e+00 / 1.6e-08 / 1.6e-08 | 9.8e-01 / 1.5e-09 / 1.5e-09 | 4.3e-02 |
| [3,4] | 3/3 / 3/3 / 3/3 | 3 / 0 / 0 of 3 (3) | 2.9e-09 / 1.0e-10 / 1.0e-10 | 5.8e-04 / 1.6e-08 / 1.6e-08 | 1.1e-01 / 1.5e-09 / 1.5e-09 | 1.4e-02 |
| [5,6] | 3/3 / 3/3 / 3/3 | 3 / 0 / 0 of 3 (3) | 1.8e-09 / 1.0e-10 / 1.0e-10 | 3.6e-03 / 1.6e-08 / 1.6e-08 | 8.8e-01 / 1.5e-09 / 1.6e-09 | 2.3e-02 |
| [10,11] | 3/3 / 3/3 / 3/3 | 3 / 0 / 0 of 3 (3) | 3.7e-09 / 1.0e-10 / 1.1e-10 | 8.8e+00 / 1.6e-08 / 1.6e-08 | 4.2e+01 / 1.5e-09 / 1.6e-09 | 1.2e-01 |
| [20,21] | 3/3 / 3/3 / 3/3 | 3 / 0 / 0 of 3 (0) | 1.1e-05 / 1.0e-10 / 1.0e-10 | 4.5e+07 / 1.6e-08 / 1.5e-08 | 8.1e+04 / 1.5e-09 / 1.4e-09 | 3.7e-02 |
| [0,0.1] | 2/3 / 3/3 / 3/3 | 0 / 0 / 0 of 3 (0) | 2.0e-05 / 4.3e-11 / 1.1e-09 | 1.0e+00 / 9.5e-07 / 1.3e-08 | 1.0e+00 / 7.2e-08 / 3.5e-08 | ≤ 0 |
| [0,0.5] | 3/3 / 3/3 / 3/3 | 0 / 0 / 0 of 3 (0) | 4.7e-12 / 1.9e-10 / 9.0e-11 | 5.0e-09 / 8.8e-08 / 4.6e-09 | 4.4e-10 / 4.1e-09 / 1.6e-09 | ≤ 0 |
| [0,2] | 3/3 / 3/3 / 3/3 | 0 / 0 / 0 of 3 (0) | 1.4e-09 / 9.0e-11 / 1.9e-10 | 6.3e-07 / 4.6e-09 / 8.8e-08 | 3.8e-07 / 1.6e-09 / 4.1e-09 | ≤ 0 |
| [0,5] | 3/3 / 3/3 / 3/3 | 2 / 0 / 0 of 3 (0) | 1.0e+00 / 9.2e-10 / 3.1e-11 | 1.0e+00 / 2.3e-08 / 4.2e-07 | 1.0e+00 / 4.0e-08 / 2.0e-08 | 1.0e-02 |
| [0,10] | 3/3 / 3/3 / 3/3 | 3 / 0 / 0 of 3 (2) | 1.0e+00 / 7.2e-10 / 1.1e-10 | 1.0e+00 / 1.3e-08 / 1.4e-06 | 1.0e+00 / 3.5e-08 / 7.6e-08 | 4.3e-02 |
| [0,20] | 3/3 / 3/3 / 3/3 | 3 / 0 / 0 of 3 (3) | 2.5e-09 / 1.6e-09 / 2.6e-11 | 7.9e+00 / 4.3e-08 / 5.3e-06 | 6.3e+00 / 3.1e-07 / 4.0e-07 | 1.2e-02 |
| [1,3] | 3/3 / 3/3 / 3/3 | 1 / 0 / 0 of 3 (0) | 3.2e-03 / 9.0e-11 / 1.9e-10 | 1.0e+00 / 4.6e-09 / 8.8e-08 | 1.0e+00 / 1.6e-09 / 4.1e-09 | 1.0e-03 |
| [5,10] | 3/3 / 3/3 / 3/3 | 3 / 0 / 0 of 3 (3) | 7.1e-09 / 9.2e-10 / 3.1e-11 | 8.2e-02 / 2.3e-08 / 4.2e-07 | 4.4e-01 / 4.0e-08 / 2.5e-08 | 2.8e-02 |
| [-6,-5] | 3/3 / 3/3 / 3/3 | 3 / 0 / 0 of 3 (3) | 1.8e-09 / 1.0e-10 / 8.4e-11 | 3.7e-03 / 1.6e-08 / 1.9e-08 | 8.8e-01 / 1.5e-09 / 1.9e-09 | 2.3e-02 |

Version a fails in both directions of the domain: shifts of [0,1] from [2,3] on (also [-6,-5]), and lengths from 5
on. Up to [1,2] its verdicts are right, but its unstable cases end 'unknown' instead of 'infeasible' and B/S rises
from 1.5e-9 to 4.1e-6. Five wrong certificates ([0,5] twice, [0,10], [1,3], [2,3]) are MOSEK 'optimal' at relres =
1 (eta 5.9e-5 to 1): the returned point is no closer to the equality system than x = 0. The eta gate refuses them;
the stock flag accepts them.

### 2.2 Stability, Robin end (family R, `results/sweep_R.csv`)

5 intervals x lam/lam* in {0.5, 0.9, 0.99, 1.01, 1.1} x 3 versions = 75 runs, 87 s, peak 1.34 GB. [1,3] with
lam = 1 is S9 of `positivity_1202`.

| domain | true cert. a / b / c | false cert. a / b / c (a passing the gate) | max eta a / b / c | max relres a / b / c | max B/S a / b / c | max lmax(X)/S a |
|---|---|---|---|---|---|---|
| [0,2] | 3/3 / 3/3 / 3/3 | 0 / 0 / 0 of 2 (0) | 5.9e-10 / 8.0e-10 / 2.8e-09 | 2.1e-07 / 2.3e-08 / 3.6e-07 | 6.6e-08 / 1.1e-08 / 1.8e-08 | ≤ 0 |
| [1,3] | 3/3 / 3/3 / 3/3 | 0 / 0 / 0 of 2 (0) | 3.2e-09 / 8.0e-10 / 2.8e-09 | 1.1e-05 / 2.3e-08 / 3.6e-07 | 8.1e-06 / 1.1e-08 / 1.8e-08 | ≤ 0 |
| [5,7] | 3/3 / 3/3 / 3/3 | 2 / 0 / 0 of 2 (2) | 4.1e-09 / 8.0e-10 / 2.8e-09 | 7.6e-03 / 2.3e-08 / 3.6e-07 | 2.1e-01 / 1.1e-08 / 1.8e-08 | 2.6e-02 |
| [10,12] | 3/3 / 3/3 / 3/3 | 2 / 0 / 0 of 2 (2) | 3.8e-09 / 8.0e-10 / 2.8e-09 | 1.4e-01 / 2.3e-08 / 3.6e-07 | 2.1e+00 / 1.1e-08 / 1.8e-08 | 3.8e-02 |
| [0,10] | 3/3 / 3/3 / 3/3 | 2 / 0 / 0 of 2 (2) | 1.9e-09 / 1.3e-09 / 1.1e-10 | 4.6e-02 / 3.5e-08 / 4.7e-06 | 8.2e-02 / 1.7e-07 / 1.9e-07 | 4.0e-03 |

### 2.3 L2 gain (family G, `results/sweep_G.csv`)

10 intervals x lam/lam* in {0, 0.5, 0.9} x 3 versions = 90 runs, 133 s, peak 1.44 GB. Entries gam/gam* - 1 (*: not
certified, status 'unknown'); a negative entry below -1e-6 is a certified bound below the true gain.

| domain | lam/lam* | gam* | gam/gam* - 1: a | b | c | a: status, eta, relres, B/S |
|---|---|---|---|---|---|---|
| [0,1] | 0 | 0.0833333 | +1.7e-07 | +1.7e-07 | +1.7e-07 | optimal, 1.8e-08, 9.8e-08, 1.1e-07 |
| [0,1] | 0.5 | 0.165524 | +2.5e-08 | +2.5e-08 | +2.5e-08 | optimal, 3.3e-09, 8.9e-08, 8.7e-08 |
| [0,1] | 0.9 | 0.822602 | -5.6e-08 | -5.6e-08 | -5.6e-08 | optimal, 1.2e-10, 7.7e-09, 2.4e-09 |
| [1,2] | 0 | 0.0833333 | -2.8e-06 | +1.7e-07 | +1.7e-07 | optimal, 4.8e-10, 6.3e-08, 9.7e-07 |
| [1,2] | 0.5 | 0.165524 | -4.3e-07 | +2.5e-08 | +2.5e-08 | optimal, 3.2e-11, 2.7e-08, 6.6e-08 |
| [1,2] | 0.9 | 0.822602 | -7.2e-06 | -5.6e-08 | -5.6e-08 | optimal, 2.4e-09, 4.4e-06, 3.6e-06 |
| [2,3] | 0 | 0.0833333 | -1.1e-05 | +1.7e-07 | +1.7e-07 | optimal, 3.1e-10, 1.2e-06, 5.5e-06 |
| [2,3] | 0.5 | 0.165524 | -5.5e-01* | +2.5e-08 | +2.5e-08 | unknown, 1.4e-09, 4.6e-04, – |
| [2,3] | 0.9 | 0.822602 | -9.0e-01* | -5.6e-08 | -5.5e-08 | unknown, 2.6e-09, 4.1e-04, – |
| [5,6] | 0 | 0.0833333 | -9.9e-01 | +1.7e-07 | +1.7e-07 | optimal, 3.6e-09, 4.0e-04, 3.6e-01 |
| [5,6] | 0.5 | 0.165524 | -9.9e-01 | +2.5e-08 | +6.4e-08 | optimal, 1.4e-09, 2.7e-04, 3.1e-01 |
| [5,6] | 0.9 | 0.822602 | -1.0e+00 | -5.6e-08 | -5.7e-08 | optimal, 1.3e-09, 1.9e-04, 3.4e-01 |
| [10,11] | 0 | 0.0833333 | -1.0e+00 | +1.7e-07 | +1.7e-07 | optimal, 1.8e-09, 2.9e-04, 6.0e+02 |
| [10,11] | 0.5 | 0.165524 | -1.0e+00 | +2.5e-08 | -3.7e-08 | optimal, 6.3e-09, 1.0e-03, 2.2e+02 |
| [10,11] | 0.9 | 0.822602 | -1.0e+00 | -5.6e-08 | -5.5e-08 | optimal, 7.1e-09, 1.4e-03, 5.7e+02 |
| [0,0.1] | 0 | 8.33333e-05 | +3.5e-04 | +6.8e-05 | +2.5e-07 | optimal, 8.3e-11, 7.8e-09, 5.3e-07 |
| [0,0.1] | 0.5 | 0.000165524 | +1.9e-03 | +5.3e-05 | +9.4e-07 | optimal, 1.1e-10, 2.5e-04, 2.3e-05 |
| [0,0.1] | 0.9 | 0.000822602 | +1.1e-01 | +6.1e-06 | +3.9e-07 | optimal, 1.2e-09, 1.4e-02, 2.1e-04 |
| [0,2] | 0 | 0.666667 | -1.4e-07 | -2.1e-07 | +1.6e-08 | optimal, 1.1e-10, 2.3e-08, 2.6e-08 |
| [0,2] | 0.5 | 1.32419 | -1.2e-07 | -3.2e-07 | -4.9e-08 | optimal, 2.8e-11, 1.5e-08, 9.1e-09 |
| [0,2] | 0.9 | 6.58082 | -3.2e-07 | -1.3e-07 | -2.7e-08 | optimal, 2.8e-11, 7.2e-08, 3.8e-09 |
| [0,10] | 0 | 83.3333 | -9.9e-01* | -4.2e-08 | -8.1e-09 | unknown, 2.9e-09, 8.1e-02, – |
| [0,10] | 0.5 | 165.524 | -9.9e-01* | -2.8e-07 | -2.0e-07 | unknown, 5.3e-09, 1.5e-01, – |
| [0,10] | 0.9 | 822.602 | -1.0e+00* | -2.2e-04 | -8.2e-08 | unknown, 3.8e-09, 1.6e-01, – |
| [1,3] | 0 | 0.666667 | -1.1e-06 | -2.1e-07 | +1.6e-08 | optimal, 2.8e-10, 6.3e-07, 7.5e-06 |
| [1,3] | 0.5 | 1.32419 | -3.5e-04 | -3.2e-07 | -4.9e-08 | optimal, 1.8e-10, 1.0e-05, 1.8e-04 |
| [1,3] | 0.9 | 6.58082 | -7.3e-01* | -1.3e-07 | -2.9e-07 | unknown, 1.4e-09, 2.3e-03, – |
| [5,10] | 0 | 10.4167 | -1.0e+00 | -2.6e-08 | -7.5e-09 | optimal, 4.3e-10, 3.1e-03, 1.7e+00 |
| [5,10] | 0.5 | 20.6905 | -1.0e+00 | -2.4e-07 | -1.3e-07 | optimal, 6.3e-10, 5.2e-03, 2.9e+00 |
| [5,10] | 0.9 | 102.825 | -1.0e+00 | -1.2e-06 | -3.1e-08 | optimal, 4.6e-09, 5.1e-03, 2.2e+00 |

Version a is wrong by up to 100 % on [5,6], [10,11] and [5,10], each through the eta gate (eta <= 7.1e-9), and by
1.1e-6 to 3.5e-4 on [1,2], [2,3] and [1,3]. On [0,0.1] it is sound but overestimates by 3.5e-4 to 11 %. The witness
of the executive (`info.gain_lb`, the gain of the Legendre discretization) equals gam* to the 10 digits recorded in
every row, so in 1-D the wrong bounds show as negative `info.gap`; the executive prints the gap but certifies on
the status.
Version b certifies two bounds below gam*: -2.2e-4 on [0,10] at lam = 0.9 lam* (B/S 8.6e-9, gam* = 822.6) and
-1.2e-6 on [5,10]. There the PDE has diffusion coefficient 1/L^2 = 0.01 and output weight L = 10. The likely cause,
inferred and not measured block by block, is a state block A'Q + Q'A of the KYP operator far smaller than its gain
blocks (S >= gam = 822.6), so that B/S = 8.6e-9 does not bound the error of the state block. Version c keeps the
operator norms of T, A, B and C (U is unitary) and stays within 2.9e-7 below and 9.4e-7 above gam*.

### 2.4 Stability in two variables (family D2)

4 rectangles x lam/lam* in {0.5, 0.9} (true) and {1.1} (false) x 3 versions = 36 runs at the 2-D default ('light',
`simplify` 1), 504 s in four jobs, peak 2.85 GB (`results/sweep_D2a.csv`–`sweep_D2d.csv`). [0,2]x[1,2] is
the domain of S10 of `positivity_1202`. B and S from ND_BOUND, which bounds each integral by its box (conservative
by up to 4 here).

| domain | true cert. a / b / c | false cert. a / b / c (a passing the gate) | max eta a / b / c | max relres a / b / c | max B/S a / b / c |
|---|---|---|---|---|---|
| [0,1]x[0,1] | 2/2 / 2/2 / 2/2 | 0 / 0 / 0 of 1 (0) | 1.1e-09 / 1.1e-09 / 1.1e-09 | 1.8e-07 / 1.8e-07 / 1.8e-07 | 9.4e-07 / 9.4e-07 / 9.4e-07 |
| [0,2]x[1,2] | 2/2 / 2/2 / 2/2 | 0 / 0 / 0 of 1 (0) | 4.4e-09 / 3.4e-10 / 8.2e-10 | 4.4e-05 / 7.8e-08 / 1.5e-05 | 7.8e-04 / 4.6e-07 / 3.8e-06 |
| [2,3]x[3,5] | 2/2 / 2/2 / 2/2 | 1 / 0 / 0 of 1 (1) | 2.4e-09 / 3.3e-10 / 5.4e-10 | 1.0e+00 / 7.8e-08 / 8.0e-06 | 8.8e+00 / 4.6e-07 / 2.7e-06 |
| [5,6]x[5,6] | 2/2 / 2/2 / 2/2 | 1 / 0 / 0 of 1 (1) | 5.7e-09 / 1.1e-09 / 1.1e-09 | 3.4e+05 / 1.8e-07 / 1.8e-07 | 3.3e+06 / 9.4e-07 / 9.4e-07 |

On the two rectangles with max|s| >= 3, version a certifies the unstable case through the eta gate (eta 2.1e-9 and
3.9e-10). There MOSEK returns 'optimal' at the first pass, 26,545 decision variables, with relres 0.32 to 3.4e5 and
B/S 0.96 to 3.3e6, for every lam; versions b and c, like every version on [0,1]^2, need the raise to 188,545
decision variables and return 'infeasible' at 1.1 lam*. On [0,2]x[1,2] (max|s| = 2) every verdict is right, but
version a is less accurate (B/S 7.8e-4 against 4.6e-7 and 3.8e-6) and ends 'unknown' where b and c return
'infeasible'. Version c on [5,6]x[5,6] reproduces the rows of [0,1]^2 to the digits shown (eta 1.1e-9, B/S 9.4e-7).

### 2.5 Other tier and solver (1-D, family D)

Five intervals ([0,1], [1,2], [2,3], [10,11], [0,10]) x the six values of lam/lam* of Section 2.1 x 3 versions
per setting.

**Tier 'light'** (`results/sweep_D_light.csv`, 90 runs, 77 s, peak 1.32 GB):

| domain | true cert. a / b / c | false cert. a / b / c (a passing the gate) | max eta a / b / c | max relres a / b / c | max B/S a / b / c | max lmax(X)/S a |
|---|---|---|---|---|---|---|
| [0,1] | 3/3 / 3/3 / 3/3 | 0 / 0 / 0 of 3 (0) | 1.0e-10 / 1.0e-10 / 1.0e-10 | 3.4e-08 / 3.4e-08 / 3.4e-08 | 7.1e-09 / 7.1e-09 / 7.1e-09 | ≤ 0 |
| [1,2] | 3/3 / 3/3 / 3/3 | 0 / 0 / 0 of 3 (0) | 2.1e-10 / 1.0e-10 / 1.0e-10 | 1.7e-06 / 3.4e-08 / 3.4e-08 | 4.1e-05 / 7.1e-09 / 7.1e-09 | ≤ 0 |
| [2,3] | 3/3 / 3/3 / 3/3 | 1 / 0 / 0 of 3 (0) | 1.0e+00 / 1.0e-10 / 1.0e-10 | 1.0e+00 / 3.4e-08 / 3.4e-08 | 1.0e+00 / 7.1e-09 / 7.0e-09 | 1.0e-03 |
| [10,11] | 3/3 / 3/3 / 3/3 | 3 / 0 / 0 of 3 (3) | 1.8e-09 / 1.0e-10 / 1.4e-10 | 7.7e+00 / 3.4e-08 / 3.5e-08 | 4.1e+01 / 7.1e-09 / 7.3e-09 | 1.3e-01 |
| [0,10] | 3/3 / 3/3 / 3/3 | 3 / 0 / 0 of 3 (1) | 1.0e+00 / 1.5e-09 / 2.6e-10 | 1.0e+00 / 2.7e-08 / 8.2e-06 | 1.0e+00 / 1.1e-07 / 2.4e-06 | 4.3e-02 |

**SeDuMi at 'heavy'** (`results/sweep_D_sedumi.csv`, 90 runs, 93 s, peak 1.35 GB):

| domain | true cert. a / b / c | false cert. a / b / c (a passing the gate) | max eta a / b / c | max relres a / b / c | max B/S a / b / c | max lmax(X)/S a |
|---|---|---|---|---|---|---|
| [0,1] | 3/3 / 3/3 / 3/3 | 0 / 0 / 0 of 3 (0) | 1.6e-09 / 1.6e-09 / 1.6e-09 | 2.3e-07 / 2.3e-07 / 2.3e-07 | 2.4e-08 / 2.4e-08 / 2.4e-08 | ≤ 0 |
| [1,2] | 3/3 / 3/3 / 3/3 | 2 / 0 / 0 of 3 (0) | 3.7e-08 / 1.6e-09 / 1.6e-09 | 1.0e-03 / 2.3e-07 / 2.3e-07 | 3.0e-02 / 2.4e-08 / 2.4e-08 | 1.7e-03 |
| [2,3] | 3/3 / 3/3 / 3/3 | 3 / 0 / 0 of 3 (0) | 1.6e-08 / 1.6e-09 / 1.6e-09 | 1.1e-04 / 2.3e-07 / 2.1e-07 | 5.8e-02 / 2.4e-08 / 2.4e-08 | 5.3e-03 |
| [10,11] | 0/3 / 3/3 / 3/3 | 0 / 0 / 0 of 3 (0) | – / 1.6e-09 / 1.6e-09 | – / 2.3e-07 / 5.0e-07 | – / 2.4e-08 / 6.5e-08 | ≤ 0 |
| [0,10] | 3/3 / 3/3 / 3/3 | 3 / 0 / 0 of 3 (0) | 1.8e-09 / 1.2e-09 / 2.2e-09 | 1.3e-03 / 2.9e-08 / 2.6e-06 | 2.4e-02 / 1.0e-07 / 1.1e-07 | 6.3e-03 |

At 'light', version a certifies 7 of 15 false cases (4 through the eta gate); b and c none, and certify all 15
true cases. The largest B/S of a unit-box certificate, 2.4e-6, is version c on [0,10] at lam = 0.99 lam*, a true
case. SeDuMi ends 44 of the 50 certified runs 'inaccurate' (numerr 1), which the stock flag accepts and the eta
gate refuses, on [0,1] as elsewhere. Version a certifies 8 of 15 false cases, all 'inaccurate', one of them with
relres 7.0e-7 and B/S 1.6e-2 ([0,10], lam = 1.01 lam*), and misses the three true cases on [10,11] ('unknown',
relres up to 8.3e6). Versions b and c certify all 15 true cases and no false one.

### 2.6 The residual in 50-digit arithmetic (`results/vpa.csv`)

B and S evaluate stored monomial coefficients in double at points where the monomials are large (coefficients of
X up to 3.5e5 on [10,11]). To exclude an artifact of that evaluation, `ds_vpacheck.m` evaluates the kernels of X and
N separately from the exact binary values of their coefficients in 50-digit arithmetic, subtracts them, and rounds
only then, at Gauss nodes exact for the squared kernels (kernel degree up to 13) and 201 multiplier points; 11 cases,
67 s, peak 1.45 GB. A first version on the 40 x 40 nodes of OPNORM_BOUND was stopped after 90 s of CPU on its first
case (`logs/V1.log`).

| Case | lam/lam* | ver | status | eta | relres | gam (gam*) | B/S | B: OPNORM_BOUND / double, same nodes / 50 digits | double error of X | max coef. of X | kernel degree | max abs(x) |
|---|---|---|---|---|---|---|---|---|---|---|---|---|
| stability D [2,3] | 1.5 | a | optimal | 5.9e-05 | 1.0e+00 | – | 9.8e-01 | 2.3342e-04 / 2.3342e-04 / 2.3342e-04 | 1.9e-13 | 3.2e-02 | 11 | 6.5e-02 |
| stability D [2,3] | 1.5 | c | infeasible | 1.0e+00 | 1.0e+00 | – | 1.0e+00 | 2.3344e-04 / 2.3344e-04 / 2.3344e-04 | 3.4e-16 | 1.5e-03 | 13 | 7.3e-24 |
| stability D [2,3] | 0.9 | a | optimal | 7.2e-10 | 3.2e-05 | – | 1.1e-03 | 4.8597e-06 / 4.8597e-06 / 4.8597e-06 | 4.8e-13 | 9.3e-01 | 9 | 2.0e-01 |
| stability D [10,11] | 0.9 | a | optimal | 3.0e-09 | 4.3e+00 | – | 2.6e+01 | 1.9952e+03 / 1.9952e+03 / 1.9952e+03 | 1.4e-11 | 2.7e+05 | 9 | 1.5e+01 |
| stability D [10,11] | 0.9 | c | optimal | 3.2e-11 | 1.6e-08 | – | 1.4e-09 | 3.9119e-12 / 3.9119e-12 / 3.9119e-12 | 2.7e-16 | 7.8e-03 | 9 | 3.4e-02 |
| stability D [10,11] | 1.5 | a | optimal | 3.7e-09 | 8.8e+00 | – | 4.2e+01 | 4.0846e+03 / 4.0846e+03 / 4.0846e+03 | 2.1e-11 | 3.5e+05 | 9 | 2.6e+01 |
| stability D [0,10] | 0.9 | a | optimal | 1.2e-09 | 3.3e-02 | – | 2.5e-02 | 1.8136e-01 / 1.8136e-01 / 1.8136e-01 | 6.3e-16 | 5.1e-03 | 9 | 2.4e-03 |
| gain G [2,3] | 0 | a | optimal | 3.1e-10 | 1.2e-06 | 0.0833324 (0.0833333) | 5.5e-06 | 5.3470e-05 / 5.3470e-05 / 5.3470e-05 | 3.3e-15 | 6.4e+01 | 8 | 5.8e+02 |
| gain G [5,6] | 0 | a | optimal | 3.6e-09 | 4.0e-04 | 0.000900071 (0.0833333) | 3.6e-01 | 5.2063e+01 / 5.2063e+01 / 5.2063e+01 | 3.4e-15 | 1.6e+03 | 8 | 2.5e+03 |
| gain G [10,11] | 0 | a | optimal | 1.8e-09 | 2.9e-04 | 2.15816e-05 (0.0833333) | 6.0e+02 | 2.0575e+04 / 2.0575e+04 / 2.0575e+04 | 3.1e-14 | 8.5e+02 | 8 | 4.3e+02 |
| gain G [10,11] | 0 | c | optimal | 1.8e-08 | 9.8e-08 | 0.0833333 (0.0833333) | 1.1e-07 | 9.9719e-08 / 9.9719e-08 / 9.9719e-08 | 1.9e-16 | 5.4e-01 | 8 | 5.7e-01 |

The three values of B agree to five digits in all 11 cases, and the double values of the kernels of X differ from
the 50-digit ones by at most 2.1e-11 of their largest value (3.4e-16 or less on the unit box). The residuals of
Sections 2.1–2.4 belong to the certificates, not to their evaluation.

### 2.7 The prototype with the map back (`harness/ds_stability_unit.m`, `logs/P1.log`)

`ds_stability_unit(PIE,settings,form)` runs the stock executive on U*PIE*U' and returns P = U'*Pu*U on the domain
of the PIE (RESCALE_DOM back), with `info.unitbox` (the domain, the rounding bounds of the map, Pu). On six cases of
family D (`ds_proto_test.m`, 24 s, peak 1.31 GB):

| Interval | lam/lam* | stock: status, eta | prototype: status, eta | lmin(P) on the interval / lmin(Pu) on [0,1] | lmax(T'PA + A'PT) / on [0,1] |
|---|---|---|---|---|---|
| [2,3] | 1.5 | optimal (certified), 5.9e-5 | infeasible | – | – |
| [2,3] | 0.9 | optimal, 7.2e-10 | optimal, 3.1e-11 | 9.755720e-4 / 9.755720e-4 | -1.066e-8 / -1.066e-8 |
| [10,11] | 1.1 | optimal (certified), 3.4e-9 | infeasible | – | – |
| [10,11] | 0.9 | optimal, 3.0e-9 | optimal, 3.2e-11 | 9.755931e-4 / 9.755931e-4 | -1.069e-8 / -1.066e-8 |
| [0,10] | 0.9 | optimal, 1.2e-9 | optimal, 4.4e-12 | 1.326878e-3 / 1.326878e-3 | -1.448e-6 / -1.448e-6 |
| [5,10] | 0.5 | optimal, 3.0e-9 | optimal, 1.6e-11 | 1.156516e-3 / 1.156516e-3 | -3.092e-7 / -3.092e-7 |

The Rayleigh quotients of the operators mapped back agree with those on the unit box in every digit printed (U is
unitary), except the third digit of lmax on [10,11], where the mapped-back kernels are evaluated in the monomials
of Section 3 (inferred cause). In the two false cases the prototype returns 'infeasible' and no certificate.

## 3. Mechanism

The executives declare their operator variables in monomials s^i theta^j on the PIE domain (`lpiprogram(PIE.vars,
PIE.dom)`), and the SDP equates coefficients in that basis. Two consequences, measured on [10,11] at lam = 0.9 lam*
(`harness/ds_etarows.m`, `logs/E1.log`; `results/vpa.csv`):

- A coefficient residual delta_ij is the kernel residual sum delta_ij s^i theta^j, and on [10,11] |s^i theta^j|
  reaches 11^(i+j), with kernels of degree 9 in each variable there; on [0,1], |s^i theta^j| <= 1. The stability
  certificate has coefficient residual res = 1.2e-4 and function-space residual B/S = 26.
- The rows of the SDP equality system A x = b carry these coefficients: their norms ||A_i|| reach 1.4e9 (median 124),
  against 13.6 (median 1.8) for the same LPI on the unit box. eta divides each residual by ||A_i|| max|x| + |b_i|,
  so the row with the largest residual, |r_i| = 31 against |b_i| = 7.2, enters eta as 1.4e-9, while relres = 4.3.
  The solution is not large (max|x| = 15). For the gain on [10,11] the row norms reach 4.0e4, and the largest
  residual, 7.2e-3 on a row with b_i = 0, enters eta as 4.3e-10 (on the unit box: row norms <= 4.9, largest residual
  1.7e-8, eta 1.8e-8).

The relres and eta rebuilt from `prog.expr` and `prog.solinfo.RRx` equal those of the solver report to three digits
in all five cases of `ds_etarows`. On a short interval ([0,0.1]) the monomials are small instead and the coefficients
of T and A large (1/L^2 = 100), which costs accuracy without wrong certificates in these runs.

The change of variables U removes the mechanism and nothing else: the LPI, its degrees and its feasible set are
unchanged (Section 1), and the operators keep their norms.

## 4. Cost

Seconds summed over the runs of each version (conversion, and in c the map, plus build, solve and the checks of
Section 1), the largest SDP in decision variables, and the peak working set of the job:

| Sweep | Runs per version | a | b | c | Largest SDP a / b / c | Peak |
|---|---|---|---|---|---|---|
| D, 1-D 'heavy' | 102 | 56.2 s | 56.2 s | 57.5 s | 2,317 / 2,317 / 2,317 | 1.39 GB |
| R, 1-D 'heavy' | 25 | 25.0 s | 23.8 s | 22.7 s | 2,317 / 2,317 / 2,317 | 1.34 GB |
| G, 1-D 'light' | 30 | 44.9 s | 36.3 s | 34.4 s | 3,141 / 3,141 / 1,585 | 1.44 GB |
| D, 1-D 'light' | 30 | 23.5 s | 19.8 s | 19.6 s | 1,000 / 1,000 / 1,000 | 1.32 GB |
| D, 1-D SeDuMi | 30 | 33.4 s | 23.4 s | 22.4 s | 2,317 / 2,317 / 2,317 | 1.35 GB |
| D2, 2-D 'light' | 12 | 118.8 s | 167.2 s | 180.4 s | 188,545 (26,545 on [2,3]x[3,5] and [5,6]x[5,6]) / 188,545 / 188,545 | 2.85 GB |

In 2-D version a is the cheapest only because MOSEK stops it at the first pass, with a wrong or inaccurate
'optimal', on the rectangles away from the origin (Section 2.4). Elsewhere the three versions cost the same within
the run-to-run spread, except where version a ends 'unknown' and raises the degree (the gain on [0,10]: 3,141
decision variables against 1,585 in c).

**The map itself** (`harness/ds_maptime.m`, median of five calls of `ds_unitpie` on the PIE): 5.6 ms (1-D, [10,11]),
5.3 ms ([0,10]), 12.9 ms (gain PIE, [5,10]), 5.2 ms (2-D, [2,3]x[3,5]) and 6.2 ms ([5,6]x[5,6]); a priori bounds on
its rounding in operator norm, T and A together: 6.6e-12 to 1.4e-10 in 1-D, 1.9e-9 and 2.1e-8 in 2-D. The map acts
on the fixed operators of the PIE, before any decision variable exists, so its time and memory do not depend on the
number q of decision variables; per operator it costs one product of Kronecker-structured triangular matrices per
parameter cell, of size prod_k (d_k + 1) in the polynomial degrees d_k of the PIE, which is small in every dimension
measured (1-D, 2-D here; 3-D in `positivity_1202`, H4). Mapping a returned operator back (`ds_stability_unit`) costs
the same kind of product on a numeric operator.

Jobs (`results/runs.tsv`): 14 MATLAB processes, one at a time, 03:57–04:21, 1,305 s in all, peak 2.85 GB (S2b).

## 5. Recommendation

1. **Pose the LPI of every executive on the unit box.** At entry, replace the PIE by U*PIE*U' (one RESCALE_DOM per
   operator; `harness/ds_unitpie.m`); at exit, return each operator on the PIE domain by U'(.)U: the Lyapunov
   operator P of the stability executive, the storage R of the gain executive (`harness/ds_stability_unit.m` is the
   prototype for P), and, in the synthesis executives, controller and observer gains by one-sided maps (K = Ku U,
   L = U' Lu). Gains, decay rates and margins eppos I are invariant under U. Measured: no wrong certificate and no
   lost true case in 1-D (three families, two executives, two tiers, two solvers) and in 2-D (Section 2.4); the map
   takes 5–13 ms, acts on the fixed PIE operators only (no row of a decision variable), and its rounding is bounded
   by 2.1e-8 in operator norm. The certificates and their a posteriori checks belong to the unit box, where the SDP is
   solved: mapped back, the coefficients inflate (`positivity_1202`, Finding 7). Carrying the PDE to [0,1] before
   `convert` (version b) is not the same remedy: it rescales the PIE state and the coefficients by powers of L, and
   lost 2.2e-4 on a gain. Drafted in the working tree on request (Section 7), with a gate the library regression
   required: only boxes with some |s_k| > 2 are mapped.
2. **Certify on a function-space residual, not on the solver exit.** The stock flag accepted MOSEK 'optimal' at
   relres = 1 and every SeDuMi 'inaccurate' exit; the eta gate of the example records passed 34 of the 53 wrong
   stability certificates (all runs) and all 14 wrong gains of version a; relres passed one wrong certificate at
   7.0e-7. On these data the gate of `PIETOOLS_positivity`, B <= 1e-6 max(1,S), refuses all 53 wrong stability
   certificates (1-D and 2-D, all tiers and solvers) and none of the 208 stability certificates posed on the unit
   box; it also refuses 56 of the 100 right verdicts of version a, whose certificates are not certificates in
   function space (B/S up to 8.1e4). For gains it refuses none of the 58 right bounds of b and c but lets 3 of 16
   wrong bounds through, all within 2.2e-4 of gam*: B/S normalized by S >= gam does not resolve a small state block
   (version b, Section 2.3), so a per-block residual is the open part.
3. **Cross-check the 1-D witness.** For every false stability case, version a included, the executive's own
   witness reports max Re > 0 (`info.maxre`), and for every wrong gain the gain witness reports a negative gap
   (`info.gap`, gain_lb = gam* to 10 digits). Both are printed and neither withholds `info.certified`. Refusing, or
   warning, when the witness contradicts the certificate costs nothing in 1-D; there is no witness in two or more
   variables.

Items 1 and 2 edit stock files (`exec_pie.m` or each executive, and `exec_info.m`); nothing was edited. The same
mechanism applies, by construction, to LPIs that users build themselves with `lpiprogram(vars,dom)` on a domain
away from [0,1] (inferred, not measured); a warning in `lpiprogram` would reach them.

## 6. Limits

- Systems: heat equations with Dirichlet or Robin ends in one variable, the Dirichlet heat equation on rectangles,
  and one gain problem. No ODE coupling, delay or higher-order PDE was run here (the DDE systems S5, S6 of
  `positivity_1202` pass through RESCALE_DOM there).
- Forms and executives: Sections 2.1–2.7 cover stability 'P' and gain 'Q' at the default settings, plus 'light'
  and SeDuMi for one family. The other executives ran only in the tests of the edit (Section 7), on two library
  plants moved to [2,3] and [10,11], where the stock synthesis bounds are wrong as well (H-infinity control 0.0133
  and output feedback 0.0026 on [10,11] for 1.0000195 and 1.0051671 on [0,1]).
- N >= 0 is taken from the solver; the Gram matrices are not tested for negative eigenvalues (as in
  `positivity_1202`).
- B and S evaluate the stored coefficients in double on the domain where the SDP was solved, and ND_BOUND (2-D)
  bounds each integral by its box (conservative by up to 2^d). The 50-digit check (Section 2.6) covers 1-D.
- The 'wrong' verdicts of the gain family are against gam*(1 - 1e-6). Four of version a's 14 are 1.1e-6 to 1.1e-5
  below gam* ([1,2], [2,3], [1,3]) with B/S 9.7e-7 to 7.5e-6, the same order as the error; the other ten are 3.5e-4
  to 100 % below with B/S 1.8e-4 to 6.0e2.
- Times are wall-clock with a MATLAB job of another session (7–12 GB) running beside these jobs.

## 7. The edit drafted on request (12/03/2026, uncommitted)

Asked to draft item 1 of Section 5 ("Draft the edit here"), the working tree now holds:

- `executives/utility_functions/exec_unitbox.m` (new): `[PIEu,ub] = exec_unitbox(PIE)` replaces every operator X
  of a PIE by U X U' when some |s_k| exceeds 2 on its box, and `[X1,...] = exec_unitbox(ub,X1,...)` maps solved
  outputs back by U'(.)U ('opvar' objects, and structs or cells of them; a 'dopvar' is returned as given). The map is
  RESCALE_DOM and MONO_MAP of `PIETOOLS_positivity` as local functions (a second copy: `PIETOOLS_positivity` keeps
  its own).
- The nine executives that call EXEC_PIE (stability, Hinf_gain, Hinf_control, Hinf_estimator, H2_norm, H2_control,
  H2_estimator, Hinf_OFcontrol, well_posedness): `[PIE,ub] = exec_unitbox(PIE)` after `exec_pie`; the returned
  operators mapped back (P; R; K, P, Z; L, P, Z; W, R, Q; K, P, Z, W; L, P, Z, W; the controller Kc and info.sol;
  P, R) together with their copies in info; `info.unitbox`, the map and the PIE on the unit box, for which prog,
  the 'dopvar' fields of info (D, N, K, aux) and the dual kernel are posed. Help text, change log, column-77
  markers: 202 lines added to the nine executives, none changed or removed; the utility is a new file of 205
  lines.

**The gate.** A first version mapped every box other than [0,1]^n. On the libraries it changed five results while
its verdicts elsewhere were those of the unit box: DDE18 (H-infinity control) and DDE24 (estimator) went from
certified to 'unknown', DDE13 (control) from 1.34225 to 1.34669 (the reference value in the block is 1.339), DDF03
by 1.3e-4, and the library example `PIETOOLS_PDE_Ex_Heat_Eq_w_Delayed_Boundary_Input` (a delay variable on [1,2],
its tuned settings) from certified with 2,496 decision variables to 'unknown' (correction 12/06/2026: at 2,496
variables both ways, MOSEK stalling in both solves with the gap open; the 7,124 are those of the raise to dw 1 after
the first 'unknown', not an effect of the map; the gate became |s_k| > 1 on 12/06, maintainer). The DDE converter puts
every delay on [-1,0], where |s| <= 1 and no monomial grows. With MOSEK, every false stability certificate of
Sections 2.1–2.5 sits on a box with max|s| >= 3, and none on one with max|s| <= 2; the gain bounds on [1,2] are at
most 7.2e-6 below the truth (with B/S 9.7e-7 to 3.6e-6), those with max|s| >= 3 up to 100 % below. So the drafted
edit maps only boxes with some |s_k| > 2. Inferred, not measured: the lift and weight degrees of the slacks are
read from the monomial support of the operators, which the affine map changes, so settings tuned on one box need
not carry to the other.

**Tests of the gated edit** (scratch trees: an export of 1ab117f4, and the same with the ten files):

| Test | Runs | Stock | Gated edit |
|---|---|---|---|
| Boxes within [-2,2]^n (unit box): stability 'P', 'Q', 'Pd', gain, H2 norm, H-infinity and H2 control and estimation, output feedback, well-posedness; 1-D and 2-D (queues 5–7, 11) | 19 | – | bit-identical in all 19: status, eta, bound and every coefficient of the returned operators |
| Stability off the box ([10,11], [0,10], Robin [5,7] at lam > lam*; 2-D [2,3]x[3,5] at 1.1 lam*) | 4 false cases | 4 certified | 4 'infeasible' |
| Stability, [10,11] at 0.9 lam* | 1 true case | certified, B/S 26 | certified; the returned P on [10,11] with the original PIE: largest Rayleigh quotient of T'PA + A'PT -1.07e-8 (-1.07e-8 on [0,1]) |
| Gains off the box ([10,11] at lam = 0, gam* 1/12; [5,10] at 0.9 lam*, gam* 102.82531) | 2 | 2.16e-5, 0.00257 | 0.083333347, 102.82529 |
| Synthesis on the library plants moved to [2,3] and [10,11] (queues 7, 11) | 12 | e.g. Hinf_gain 0.99999986 for 1.0833 on [10,11] | every bound equal to its [0,1] value in all printed digits (1.0000195, 1.0051671, 1.0004113, 1.0833333; H2 control and estimation 'unknown', as on [0,1]); the observer error system on [10,11]: 1.0004286 (1.0004378 on [0,1]) |
| DDE and NDS/DDF library blocks through PIETOOLS_DDE and PIETOOLS_DDF (BLOCKCHECK; queues 8, 11) | 66 | the 11/18 baseline: 66 verdicts, gains within 3.2e-4 | identical to stock: 66 verdicts, every gain equal in all digits (delays on [-1,0]: not mapped) |
| PDE library examples off the unit box (LIBCHECK): Heat_Eq_w_Delayed_Boundary_Input ([0,1]x[1,2]), Coupled_ODE_Heat_Eq_w_Delay ([0,1]x[1,2]), Heat_Eq_w_Interior_Delay ([0,pi]x[0,1]) | 3 | certified (2,496, 6,197 and 132,609 decision variables) | certified with the same programs; the first two are not mapped, the third is |
| EXEC_UNITBOX alone on heat PIEs on [0,3]x[1,2] and [0,3]x[1,2]x[-1,0.5] (`ue_map3d`, queue 12) | 2 | – | map 12.2 ms (2-D, 76 nonzero coefficients in T and A) and 9.2 ms (3-D, 640); back 3.5 and 8.0 ms; T and A after the round trip within 2.5e-16 (relative) |

**Not covered.** SeDuMi certified two false cases on [1,2] (Section 2.5), a box the gate leaves unmapped. Boxes
inside [-2,2]^n keep the stock behaviour, including its loss of accuracy (B/S up to 4.1e-6 on [1,2]). Nothing was
committed. `PIETOOLS_positivity` keeps its own copy of the map, and its gate maps every non-unit box. The test tool
`post_verify` (testing_codes) rebuilds a solve from `exec_pie(PIE)` and `info.aux`; for a mapped PIE it needs
`info.unitbox.PIE`. `PIETOOLS_Hinf_OFcontrol` was written by Dan Braghini (DB, 10/31/2026) and is edited like the
others.

**Found on the way, not changed.**
- The closed-loop check of the output-feedback controller is sensitive to rounding: relative perturbations 1e-12
  of the coefficients of the controller of PIETOOLS_Hinf_OFcontrol on the plant of
  Reaction_Diffusion_Eq_with_Controlled_Input on [0,1] move the bound of PIETOOLS_Hinf_gain 'Q' on the closed loop
  from 0.998 to 0.978–1.017, and perturbations of TK alone to 0.921 (`harness/ue_ofdiag.m`). Closed loops of that
  controller do not verify it to better than about 8 %.
- On the library plant of `PIETOOLS_PDE_Ex_Reaction_Diffusion_Eq_with_Controlled_Input` with its settings, the state
  feedback certifies 1.0000195, while the closed loop with the returned K (the bounded-degree fit of Z P^-1) has the
  bound 12.41 on [0,1], stock and edit alike.


## Files

- `RUN_LOG.md` – chronology of the jobs.
- `harness/` – `ds_setup.m` (path on the export, the functions of `PIETOOLS_positivity.m` as `ds_pos`), `ds_sys.m`
  (systems and truth), `ds_unitpie.m` (U*PIE*U'), `ds_row.m` (one run and its checks), `ds_check.m` (res, B, S,
  lmax), `ds_sweep.m` (families), `ds_probe.m`, `ds_vpacheck.m` and `ds_vpa_cases.m` (Section 2.6),
  `ds_stability_unit.m` and `ds_proto_test.m` (Section 2.7), `ds_etarows.m` (Section 3), `ds_maptime.m` (Section 4),
  `ds_write.m`, `ds_peak.m`, `ds_tables.sh` (the tables above from the CSVs); for Section 7 `ue_run.m`,
  `ue_compare.m` (stability and gain, stock against edit), `ue_syn.m`, `ue_syn2.m`, `ue_compare_syn.m` (synthesis),
  `ue_ofdiag.m` (the output-feedback closed loop), `ue_blocks.m`, `ue_cmp_blocks.sh`, `ue_lib_cases.csv` in results
  (the libraries through BLOCKCHECK and LIBCHECK of testing_codes/private/baselines/2026-11-18_studies),
  `ue_map3d.m` (2-D and 3-D map); `ds_qrun.sh` and `queue1.txt`–`queue12.txt` (the jobs, one MATLAB process at a
  time).
- `results/` – `sweep_D.csv`, `sweep_R.csv`, `sweep_G.csv`, `sweep_D_light.csv`, `sweep_D_sedumi.csv`,
  `sweep_D2a.csv`–`sweep_D2d.csv`, `vpa.csv`, `probe.csv`; for Section 7 `ue_*.mat` (stock, edit, edit_g: the
  ungated and gated edit), `ue_*_blocks.csv`, `ue_*_lib.csv`; `runs.tsv` (one row per job: start, end, exit code,
  seconds, peak).
- `logs/` – the MATLAB output of each job. `V1.log` is the first, stopped, version of the 50-digit check.
