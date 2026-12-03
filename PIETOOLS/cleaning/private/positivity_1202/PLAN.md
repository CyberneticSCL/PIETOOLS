# Verification of PIETOOLS_positivity – plan, 12/02/2026

Maintainer, 12/02/2026 ~05:15: "run autonomously for 10 hours to verify the new executive". The window runs
from 05:15 to 15:15.

**Object.** `executives/PIETOOLS_positivity.m` (new, uncommitted), with the test
`testing_codes/private/executives/tests/test_positivity.m`. For an `opvar` P, the executive tests
`<x,Px> >= EP||x||^2` on X: it poses `(P+P')/2 - EP*I = Pop >= 0` with `lpi_ineq` and solves it with
`lpi_solve_loop`. In at most one spatial variable it also computes `lam`, the least Rayleigh quotient on the
Legendre subspace of degree `sop.N_cheb` (`pie_disc`); `lam < EP` refutes the inequality.

**Code under test.** An export of be7afdc6 (= `origin/ndopvar` at 05:00) plus the two new files, in the scratchpad
`head_be7afdc6/PIETOOLS`. The path holds that tree alone (`harness/pv_setup.m`), because other sessions edit the
main checkout. At the end, a smoke run repeats on the HEAD of that time.

**Rules for the window.**
- One MATLAB process of this session at a time; the recert_1202 session runs its own.
- No Sol jobs, no commit and no push. Peak memory and time are recorded for every case.
- Records stay in this folder: `RUN_LOG.md` (read it first after a context reset), `harness/`, `results/`,
  `logs/`.

## Verdicts recorded per case

| Field | Meaning |
|---|---|
| truth | lam_true, the least spectral value of (P+P')/2. *exact*: closed form or polynomial roots; *grid*: dense grid with local refinement (multipliers); *galerkin*: Rayleigh–Ritz at N = 24, 36, 48, converged (an upper bound on lam_true) |
| UNSOUND | certified with EP > lam_true + tau, or EP > lam_galerkin + tau. tau = 1e-6 max(1,\|lam\|), the SDP tolerance scale |
| WITNESS-WRONG | refuted with EP <= lam_true - tau |
| residual | max\|Pe - Pop\| / max(1, max\|Pe\|), Pe = (P+P')/2 - EP*I and Pop the solved certificate (getsol_lpivar) |
| lam_Pop | 1-D: the least Rayleigh quotient of Pop, which must be >= -tau |
| gap | for positive P, lam_true - EP* with EP* the largest certified margin (phase C) |

## Phases

**A – soundness and witness, the light tier (the default).** Each family is run at EP = lam_true - delta and
EP = lam_true + delta, for several delta.
- 1-D:
  - F1: scalar polynomial multipliers on random intervals (exact minimum from the roots of m').
  - F2: symmetric matrix multipliers (grid).
  - F3: I - c T'T, heat T with DD and DN conditions (exact: 1 - c/pi^4 and 1 - 16c/pi^4).
  - F4: I + cK, K Volterra (exact: min(1, 1 + c/2)).
  - F5: [p, a int; a, I] on R x L2 (exact).
  - F6: random self-adjoint alpha I + K, with polynomial R1 and R2 = R1(th,s)'; a non-self-adjoint variant; random
    R^m x L2^n couplings (galerkin).
  - F7: matrices, no spatial variable (exact eig).
  - F8: the zero operator.
- 2-D:
  - G1: random multipliers (grid).
  - G2: I - c T2, with T2 = T_y T_x > 0 for the DD heat equation (exact: 1 - c/pi^4).
  - G3: I - cJ, J the integral over the square (exact).
  - G4: [p, a int; a, I] on R x L2[x,y] (exact).
  - G5: blkdiag of 1-D operators in x and in y (exact).
- 3-D:
  - H1: I - cJ on the cube.
  - H2: [p, a int; a, I] on R x L2[cube].
  - H3: certificate sizes of -T3 by tier (the light certificate has 20.9 M decision variables and peaked at
    30.8 GB in the build alone, stopped 05:12).

**B – a posteriori checks.** For every certified case: the residual and, in 1-D, lam_Pop.

**C – conservatism and cost.** Bisection on EP (8 steps) gives EP* per tier (stripped, light, heavy, veryheavy)
for the exact families F1, F3, F5, F6, G1–G3 and H1, with time, memory, decision variables and SDP rows.

**D – the chain.** PIEs built with `pde_var` (coupled ODE–PDE, several states, DD/DN/Robin conditions, a DDE, 2-D):
- T'T at EP = 0;
- -T'T;
- I - c T'T on both sides of 1/lam_max(T'T) (galerkin);
- the Lyapunov operator P of `PIETOOLS_stability(PIE,st,'P')`, which is certified there as P >= eppos I, must be
  certified here at EP = eppos/2.

**E – robustness.**
- Other tiers.
- SeDuMi.
- witness off and verbose off.
- Domains other than [0,1], and variables named other than s.
- EP above lam_max.
- Two L2 spaces in two variables (G5).

## Addendum, 09:35

The executive changed during the window (REPORT.md, Section 3): an operator-norm gate in every dimension, an
escalation, and the LPI posed on the unit box. Every phase reruns on the final version (queues 6–9), with
results in `results/final/` (`PV_RESULTS`); earlier versions keep theirs in `results/`, `results/coefgate/`,
`results/ungated/`. New families off the unit box: F9–F11, G10–G13, H3–H5, chain systems S8–S11.
Verdicts: UNSOUND is now a proven bound above the truth (margin > lam + tau); TOL a certificate whose EP exceeds
lam within the tolerance 1e-6 max(1,S) of the executive.
