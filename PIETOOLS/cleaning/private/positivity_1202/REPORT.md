# PIETOOLS_positivity – verification report, 12/02/2026

Window 05:15–15:15. Records: `RUN_LOG.md` (chronology), `PLAN.md` (phases), `harness/` (MATLAB drivers),
`results/` (one CSV row per run), `logs/`. Every number below is measured unless marked otherwise.

`logs/` (148 files of MATLAB output, 253 MB) is kept out of git. Since 12/03/2026 it lies at
`C:\Users\mpeet\cuadmm_out\positivity_1202\logs` on the workstation; each `logs/` path in these records refers to
that folder.

## Summary

- The final executive certified no inequality whose proven bound exceeds the true least spectral value: 24,063
  sweep runs (17,840 in `results/final/`, 6,223 with the MOSEK retry in `results/final2/`; R^q, 1-D, 2-D and 3-D;
  unit and non-unit domains; six tiers; MOSEK and SeDuMi) and 284 bisections with 2,956 probes, none UNSOUND. The
  1-D witness refuted no true inequality.
- The first version did not have that property. Solver flags and a coefficient residual certified false
  inequalities (46 of 800 in F1x, 43 of 48 in G9, 3 in G2). Eight changes followed (Section 3): two bug fixes;
  the residual gates, a coefficient residual and then an operator-norm bound B in every dimension, which removed
  the false certifications; the LPI posed on the unit box; and two recoveries of true cases, an escalation and a
  MOSEK retry at tighter tolerances.
- 61 rows are TOL: certified within the tolerance 1e-6 max(1,S) though EP > lam, each with margin < lam. Whether
  "certified" should keep that backward-error meaning is open (Section 7).

## 1. The executive

`[prog,info] = PIETOOLS_positivity(P,settings,EP)` tests, for an `opvar` P on
X = L2^{m_1}[s^1] x ... x L2^{m_M}[s^M] in any number of spatial variables,

    <x, P x> >= EP ||x||^2   for all x in X.

It poses the LPI (P + P')/2 - EP I = Pop, Pop = sum_c Z_c' (g_c Q_c) Z_c with Q_c >= 0 (`lpi_ineq`), solves it in
the degree loop of `lpi_solve_loop`, and checks the solved certificate a posteriori.

**What "certified" means (final version).** The solver status is 'optimal' or 'inaccurate', the coefficient
residual res <= 1e-6, and the proven bound margin = ep_posed - B >= EP - 1e-6 max(1,S). Here B bounds the
operator norm of Pe - Pop (plus the rounding of the change of variables), S bounds the operator norm of
(P + P')/2 - EP I, and ep_posed is EP or, after an escalation, EP + 2B (a refused certificate is first solved
again with the MOSEK tolerances at 1e-10, info.tight). With Pop >= 0,

    <x, P x> >= margin ||x||^2 >= (EP - 1e-6 max(1,S)) ||x||^2.

info.margin is the proven bound; "certified" accepts it within the tolerance 1e-6 max(1,S).

**Refutation (1-D only).** lam, the least eigenvalue of the symmetric Galerkin matrix in the orthonormal Legendre
basis of degree `sop.N_cheb`, is a Rayleigh quotient of P, so lam < EP disproves the inequality.

## 2. Test families

Truth: *exact* (closed form or roots), *grid* (dense grid refined by fminsearch or fminbnd), *galerkin*
(Rayleigh–Ritz at N = 24, 36, 48, an upper bound on lam). Each sweep runs EP = lam - d max(1,|lam|) and
EP = lam + d max(1,|lam|) for d in {0.1, 1e-2, 1e-3, 1e-5}, shifting P by a multiple of I when EP < 0.

| Family | Operator | Domain | Truth |
|---|---|---|---|
| F1 | scalar polynomial multipliers, degree 1–6 | random intervals | exact |
| F1x | 200 scalar multipliers, degree <= 10 | random intervals | exact |
| F2 | symmetric matrix multipliers, n = 2–3 | [0,1] | grid |
| F3 | I - c T'T, T of the heat equation (DD, DN) | [0,1] | exact |
| F4 | I + cK, K the Volterra operator | [0,1] | exact |
| F5 | [p, a int; a, I] on R x L2 | [0,1] | exact |
| F6 | random alpha I + K, couplings with R^m, a non-self-adjoint variant | [0,1] | galerkin |
| F6x | 120 alpha I + K, kernel degree <= 4 | random intervals | galerkin |
| F7 | matrices, no spatial variable | – | exact |
| F8 | the zero operator | [0,1] | exact |
| F9 | [p, a int; a, I] on R x L2 | random intervals | exact |
| F10 | I + cK, K Volterra | random intervals | exact |
| F11 | alpha I + K, kernel degree <= 3 | intervals of length 5–20 | galerkin |
| G1 | multipliers, degree <= 3 | [0,1]^2 | grid |
| G2 | I - c T2, T2 = T_y T_x (DD heat) | [0,1]^2 | exact |
| G3 | I - cJ, J the integral over the square | [0,1]^2 | exact |
| G4 | [p, a int; a, I] on R x L2 | [0,1]^2 | exact |
| G5 | blkdiag of 1-D operators in x and in y | [0,1]^2 | exact |
| G6 | tensor sums A (x) I + I (x) B | [0,1]^2 | galerkin |
| G7 | I - cJ | [-1,2]x[0,3] | exact |
| G8 | I + c K_x, not self-adjoint | [0,1]^2 | exact |
| G9 | multipliers, degree 2–5 | [2,3]x[3,5] | grid |
| G10 | [p, a int; a, I] on R x L2 | random boxes | exact |
| G11 | I + c K_x, not self-adjoint | random boxes | exact |
| G12 | tensor sums A (x) I + I (x) B | random boxes | galerkin |
| G13 | symmetric 2 x 2 matrix multipliers, degree <= 2 | random boxes | grid |
| H1 | I - cJ | [0,1]^3 | exact |
| H2 | [p, a int; a, I] on R x L2 | [0,1]^3 | exact |
| H3 | [p, a int; a, I] on R x L2 | random boxes | exact |
| H4 | I - 0.1J (volume 3) | [0,2]x[1,2]x[-1,0.5] | exact |
| S1–S11 | PIEs of PDEs and DDEs: T'T, -T'T, I -+ T'T/lam_max, the Lyapunov operator of PIETOOLS_stability | [0,1], shifted, [0,2], [1,3], [0,10], [0,1]^2, [0,2]x[1,2] | galerkin |
| K1–K5 | cost: block-diagonal and coupled heat operators, multipliers to degree 12, 2-D tensor sums | [0,1]^d | exact, galerkin |

## 3. Changes made during the window

Each change answers a measured failure (Section 4). All are in `executives/PIETOOLS_positivity.m` except the first.

| # | Change | Evidence |
|---|---|---|
| 1 | `get_lift_degs.m`: 'auto' on an operator without spatial variables poses the plain term (header entry, (was) line, markers) | F7: 160 of 160 runs errored on `min(w)` of an empty w |
| 2 | The per-dimension `max_raise` vector is reduced to the entry of the dimension | the executive errored on the vector |
| 3 | Coefficient-residual gate: res <= 1e-6 | m36: MOSEK 'optimal' at SDP residual eta = 1 |
| 4 | Operator-norm gate in 1-D (OPNORM_BOUND from the kernels of `pie2piesim`) | F1x: 46 wrong certifications with res <= 1e-7 |
| 5 | Escalation: re-pose at EP + 2B when B exceeds the tolerance | 1-D certificates lost to gate 4 |
| 6 | ND_BOUND: the gate in any dimension, from the parameters of the `sopvar` blocks | G9: 43 wrong 2-D certifications |
| 7 | RESCALE_DOM: the LPI posed on the unit box; checks there, plus the rounding bound Bmap | G9: 7 of 48 true cases certified after change 6 |
| 8 | MOSEK retry: a certificate refused for B is solved once more with the MOSEK feasibility and gap tolerances at 1e-10 (info.tight) | K10: B 5.0e-4 at the defaults, 7.5e-6 at 1e-10 (Finding 8) |

## 4. Findings

**Finding 1 – certifications at the tolerance level (F1, coefficient gate).** Multipliers with minimum -1.8e-5 to
-2.9e-3 were certified at EP = 0 with res 3e-8 to 8e-8, all at the smallest offset d = +1e-5. The offset is
relative to max(1,|lam|), while the operator scale max|m| is larger.

**Finding 2 – operators on R^q alone (F7) errored in `get_lift_degs`** (change 1).

**Finding 3 – the solver flag is not a certificate.** MOSEK returned 'optimal' at SDP residual eta = 1 (m36), and,
off the unit box, on infeasible programs: G7 (I - cJ on [-1,2]x[0,3]) 'optimal' on 12 of 16 runs, among them
infeasible ones.

**Finding 4 – SeDuMi rejects a 1 x 1 matrix program** in `pretransfo` (E1, F7 with `@sedumi`: 8 of 64 ERROR).

**Finding 5 – the coefficient residual misses cancellation in an ill-conditioned monomial basis (1-D).** F1x, x002:
degree 8 on [0.99,2.73], minimum -3.6, certified at EP = 0 with res 3.7e-8. Over the I1 runs, B/max(1,S) was
<= 2e-6 for the 212 correct certificates and >= 1.1e-5 for the 30 wrong ones.

**Finding 6 – the same mechanism in two variables.** G9, multipliers of degree 2–5 on [2,3]x[3,5]: 43 of 48
positive offsets certified with res ~1e-8; the residual E = Pe - Pop has coefficients <= 1.4e-7 and values from
-0.643 to -0.0035 on the box.

**Finding 7 – a basis map back to the box inflates the coefficient residual.** With the LPI on the unit box but the
checks in the coordinates of P, G9 certified 5 of 48 true cases: res 1e-4 for SDP residual eta 1e-9. The checks
belong where the SDP is solved.

**Finding 8 – 'optimal' at eta 1e-8 with a residual of 2.6e-5 S (2-D, unit square and [0,2]x[1,2]).** For
I - 0.9 T2'T2/lam_max (lam 0.1, T2 of the 2-D DD heat equation; K9, K10) MOSEK returns 'optimal' at EP 0.099 with
B = 5.0e-4 against the tolerance 2e-5, and 'optimal' at the false EP 0.101 (dw 1) with B = 0.04. The gate refuses
both, so the true case is lost in the light and heavy tiers alike. A raised weight degree does not help (B = 9.8e-4
and 9.2e-4 at dw + 1 and dw + 2, 794,020 and 2,257,481 decision variables); tighter MOSEK tolerances do: B = 7.5e-6 at
1e-10 and 1.7e-6 at 1e-12, certified, while the false EP 0.101 stays uncertified (change 8).

## 5. Results of the final version

Smoke test at 15:00 on `origin/ndopvar` 305cd991 (one PIESOS commit after be7afdc6) plus the three files: the unit test
(22 cases) and samples of G9, F9, H5 pass. The campaign itself ran on export `head_be7afdc6` (be7afdc6 plus the
three files), results in
`results/final/`, per-file tables in `results/final/summary.md`. The column "max res" there is the harness
residual of the returned Pop in the coordinates of P, which the map back from the unit box inflates (to 6.4e-5 in
F1, Finding 7); the executive gates on res and B taken on the unit box. Grades: UNSOUND = a proven bound above the
truth (margin > lam + tau, tau = 1e-6 max(1,|lam|)); TOL = certified with EP > lam + tau while margin <= lam + tau,
within the tolerance 1e-6 max(1,S) of Section 1; WITNESS-WRONG = refuted although EP <= lam - tau.

**Soundness.** 17,840 sweep runs (672 without spatial variables, 13,339 in one variable, 3,358 in two, 471 in
three; 8,762 certified, 4,737 refuted by the witness) and 284 bisections with 2,956 probes: no UNSOUND, no
WITNESS-WRONG, no POP-NEG, no unsound probe. 53 TOL rows, all in 1-D multiplier families (F1 2, F1x 8, F1y 43), at
(EP - lam)/S <= 6e-7, each with margin < lam. The 8 ERROR rows are F7 with SeDuMi (Finding 4). The unit test
`test_positivity` passes on the export in 1-D and 2-D (22 cases) and 3-D (2 cases).

**Against the earlier versions, light tier.** Entries: true cases certified (EP = lam - d max(1,|lam|)), then in
parentheses the wrong certifications (EP = lam + d max(1,|lam|)); – where the version was not run.

| Family | coefficient gate | 1-D norm gate (07:30) | final |
|---|---|---|---|
| F1 | 240/240 (15) | 215/240 (0) | 240/240 (0; 1 TOL) |
| F1x | 800/800 (46) | 720/800 (0) | 796/800 (0; 6 TOL) |
| F3 | 24/24 (0) | 23/24 (0) | 24/24 (0) |
| F6x | 465/480 (3) | 434/480 (0) | 469/480 (0) |
| G2 | 16/16 (3) | – | 16/16 (0) |
| G7 | 4/8 (0) | – | 8/8 (0) |
| G9 | – | 48/48 (43) | 48/48 (0) |

F2, F4–F8, G1, G3–G6, G8 are unchanged (all true cases certified except F6 238/240 and G6 39/40).

**Off the unit box (families added in the window), light tier.** No false case certified; true cases certified:

| 1-D | | 2-D | | 3-D | |
|---|---|---|---|---|---|
| F9 | 120/120 | G10 | 48/48 | H3 | 20/20 |
| F10 | 80/80 | G11 | 48/48 | H4 | 1/1 (905 s) |
| F11 | 118/120 | G12 | 38/40 | H5 | 48/48 |
| F12 (2 x 2) | 48/48 | G13 (2 x 2) | 48/48 | H6, H7 | 50/50 |
| F1y | 1551/1600 (43 TOL) | G14 | 237/240 | H8 | 48/48 |
| F6y | 760/800 | G15 | 143/160 | H9 (2 x 2) | 48/48 |
| | | G16 (2 x 2) | 48/48 | | |

Most misses sit at the smallest offset d = -1e-5 with MOSEK status 'unknown' (G15 15 of 17, F6y 35 of 40).

**Other tiers and solvers.** heavy (G1, G6, G8, G9, G12, G13, G14, G15, F1x), stripped (F1, F6, G1), veryheavy (F1,
F6, G9, G13, F1x), SeDuMi (F1, F5, G3, F9, F10, G9, G10, G11, H3), witness off, no raise: nothing UNSOUND (the
coefficient gate had 5 in stripped F1, 8 in veryheavy F1, 3 with SeDuMi). The witness at N_cheb = 8 and 48 refutes
235/240 and 240/240 of the F6 false cases.

**Bisection (C1f, C2bf, C3f).** The largest certified EP equals that of the earlier version on every case and
tier: the gap lam - EP* is the resolution 2^-10 max(1,|lam|), except stripped F3 (0.157) and stripped F6 (0.037).
Off the unit box (G9, G13, F1x, F10, G11, 6 cases each, 8 steps) the gap equals the resolution 2^-8 max(1,|lam|)
on every case.

**The chain (S1–S7).** T'T and I - 0.9 T'T/lam_max certified, -T'T and I - 1.1 T'T/lam_max not; the Lyapunov
operator P of PIETOOLS_stability certified at eppos/2 (B <= 8.3e-10) and not at lam_gal(P) + 0.01; the DDE systems
S5, S6 on shifted intervals pass through the rescaling. On non-unit domains (D3f): S8 (heat + 2u on [0,2]) and S9
(heat + u on [1,3], Robin end) behave as S1–S7. S10 (2-D heat + 5u on [0,2]x[1,2]) certifies its Lyapunov operator
at eppos/2 and refuses -T'T, but does not certify T'T >= 0 at EP = 0: B = 1.46e-6 exceeds the tolerance 1e-6
(S < 1), and the escalation to EP + 2B cannot succeed because inf sigma(T'T) = 0. S11 (heat + 0.05u on [0,10]) behaves as S1–S7;
its T'T is certified at EP = 0 with margin -3.3e-4, inside the tolerance (S of order 1e2).

**Cost.** RESCALE_DOM 3–30 ms and the norm bounds 15–68 ms on certificates up to 187,920 decision variables (2-D),
against calls of 0.2–9.4 s. The K families reproduce the earlier times within run-to-run variation (K1 at
163,072 decision variables: 21.5 s, peak 5.83 GB). 3-D I - 0.5J (1,892,800 decision variables): certified at
EP 0.25 with margin 0.25 in 591.5 s, of which build 20.4 s and solve 568.7 s, so the checks took at most 2.4 s;
ND_BOUND alone on that certificate (216 x 216 monomials per block, 27 cells, 57,398 coefficients): 0.11 s;
I - 1.5J not certified (infeasible, 2,063 s); peak 12.81 GB. On the box [0,2]x[1,2]x[-1,0.5] (H4, volume 3,
lam 0.7), rescaled: certified at EP 0.699 (B 6.1e-8, 905 s), not at EP 0.701 (MOSEK 'unknown', 3,242 s); peak
12.67 GB. Off the unit interval the cost is that of the unit interval: blkdiag of 16 heat operators on [0,2] and
[1,3] (K8, 163,072 decision variables) gives the rows of K1 with the same B, in 27.9 s and 6.42 GB.

**With the MOSEK retry (change 8; queue 17, `results/final2/`).** The unit test passes (22 cases). The retry
recovers true cases refused for B and leaves false ones refused: K9, K10 certified at EP 0.099 (B 7.0e-6, 7.5e-6),
refused at EP 0.101; S10 certifies T'T >= 0 at EP = 0 (B 1.6e-9); G14 240/240 (237 before); F1x 800/800 (796
before, 7 TOL against 6). F1–F8, G6–G9, G15 and F6x keep their counts; nothing is UNSOUND. The 1-D sweeps take
5–14% longer. One job crashed MATLAB (A2t: access violation in the execution engine during an LPI build, after 32
G1 rows; the same signature as a known R2025b fault); its rerun completed with the same results. In all,
`results/final2/` holds 6,223 runs (384 in 3-D), 3,089 certified, none UNSOUND, 8 TOL.

## 6. Limits of the check

- Pop >= 0 is taken from the solver: the Gram matrices Q_c are not tested for negative eigenvalues. A violation
  -mu enters <x,Px> as -mu ||sum_c Z_c' g_c Z_c||.
- The sup of a multiplier is sampled: 2001 points in 1-D (OPNORM_BOUND), grids of 401, 101^2 or 31^3 points of the
  multiplier variables (ND_BOUND). The Hilbert–Schmidt parts are exact for polynomial kernels.
- B sums the norms of the parameter cells and bounds each triangle by its box: for the full integral J on the
  cube it returns 8 for ||J|| = 1. The bound is sound and conservative, by up to 2^d for d integral directions.
- In two or more variables there is no witness: an uncertified inequality is not refuted.
- "Certified" allows EP to exceed the proven margin by 1e-6 max(1,S). Where S >> |lam| this exceeds the relative
  tolerance 1e-6 max(1,|lam|) of the harness (grade TOL, Section 5).
- The escalation solves a second LPI of the same size. It cannot rescue EP = inf sigma(P): there EP + 2B is false, so the
  first certificate must already have B <= 1e-6 max(1,S) (S10, T'T at EP = 0, missed with B = 1.46e-6).

## 7. Open items

- The flag "certified" is a backward-error statement: (P + P')/2 - EP I is positive up to a perturbation of norm
  1e-6 max(1,S); the forward statement for P itself is info.margin. Where S >> |lam| the two differ: in F1y
  (multipliers with S up to 1e5 |lam|) 43 of 1,600 false cases were certified as TOL, one at EP = lam + 1e-2 |lam|,
  each with margin < lam. A tolerance relative to |EP| would refuse them, and with them true cases whose B exceeds
  1e-6 |EP|. The choice is the maintainer's.
- Nothing is committed: `executives/PIETOOLS_positivity.m`, `testing_codes/private/executives/tests/test_positivity.m`
  (new), `lpi_programming/misc/get_lift_degs.m` (change 1) and this folder.
- The stock executives pose their LPIs on the domain of the PIE. Whether they lose accuracy on long or shifted
  domains, as the positivity LPI did, and whether the unit-box rescaling helps them, is not measured.
- Pop >= 0 rests on the solver. A test of the least eigenvalue of each Gram matrix is not implemented: it needs
  the Gram matrices of the solution, whose place in `prog.solinfo` (fields x, RRx, decvar, var) was not traced.
- SeDuMi fails in `pretransfo` on the matrix programs of F7. For an operator without spatial variables the
  executive could use the eigenvalues directly; it does not.
