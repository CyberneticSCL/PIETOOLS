# Table II, Example 1 rerun (CDC 2026 talk), 12/05/2026

Peet, "Hierarchical Stability and Lyapunov Conditions for Linear PDEs" (L-CSS + CDC 2026), Table II,
Example 1: the linearized Saint-Venant-Exner model of Diagne, Bastin, Coron (2012),
`x_t = Mm x - Lm x_s`, with `Mm`, `Lm` and the boundary gains built by the formulas of
`PIETOOLS_PDE_Ex_Diagne.m`. Script: `rerun_example1.m`; log: `run.log`; data: `results.mat`.

## Models

| Model | BCs prescribe | gains (k1, k2) | source |
|---|---|---|---|
| A | outgoing traces x1(0), x2(1), x3(1) | (1, 2) | the paper (K1, K2 printed there) = PIETOOLS 2025 library (cd3d7d39) |
| B | incoming traces x1(1), x2(0), x3(0) | (1, 2) | A with the orientation corrected |
| C | incoming traces | (-0.5, -4.5) | library since 598dfeb3 (05/31/2026) |

Model A reproduces the printed matrices: K1 row 1 = [1 -1.9494 34.4861], K2 rows [-0.5469 1 0],
[-1.7515 0 1]; Lm = diag(-3.76, 0.5062, 5.254); every row of -Mm = (1.029, 0.0497, 0.9217).
With Lm(1,1) < 0 < Lm(2,2) < Lm(3,3), the incoming traces are x1(1), x2(0), x3(0), so model A
prescribes the outgoing ones.

## Tests

`PIETOOLS_stability`, settings `lpisettings('heavy')` with `eppos = eppos2 = 1e-3` (paper eps):
'Q' epneg 0 (Lemma 7.1), 'P' epneg 0 (7.3), 'Q' epneg 5e-4 (8.1, alpha = 1e-3), 'P' epneg 5e-4
(8.3), 'FQ' epneg 1 (9.1), 'FP' epneg 1 (9.3; FE forms are homogeneous in (P, epneg)). PIE stability
(7.2, 8.2) not run: x = x_s, T compact, Q T >= eps I has no solution.

## Results (X = certified; each test under 4 s)

| Model | Lyap PIE2PDE | Lyap PDE | Exp PIE2PDE | Exp PDE | FE PIE2PDE | FE PDE | numerical spectrum max Re |
|---|---|---|---|---|---|---|---|
| A | . | . | . | . | . | . | +47.76 |
| B | . | . | . | . | . | . | +1860 |
| C | X | X | X | X | X | X | -0.69 |

A and B: infeasible at dw 0, 1, 2 (9,189-44,496 decision variables). C: optimal at dw 0
(9,189-12,564 decision variables), eta <= 8.3e-9.

## Conclusion

The published row (X at Lyapunov, exponential and FE PIE2PDE and PDE) cannot be reproduced from the
printed model with the current executives; model C reproduces it exactly. Whether the 2025 executives
certified model A (e.g. by reading solver flags only) was not tested: the 2025 classes are off the path.
The talk `Talks/CDC_2026/CDC_2026_v3.tex` reports model C, with a footnote and the data in backup.
