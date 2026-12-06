# Target box [0,1] against [-1,1] – 12/06/2026

Maintainer, 12/06: "if we were to normalize the domains in the executives, would it be better to normalize to [0,1]
or [-1,1]?", then "OK, check the effect of the [-1,1] rescaling, but you are probably correct to use [0,1]". Every
number below is measured unless marked otherwise.

**Method.** An export of bd9889d6 (toolbox without `cleaning/`) in which the target box of the unitary map U is read
from the environment variable PV_TARGET ('sym' gives [-1,1]^n, else [0,1]^n) in two places (`harness/instrument.diff`):
`PIETOOLS_positivity` (line 150) and the stock harness of `domain_scaling_1203` (`ds_unitpie`, version c: the PIE
carried to the target box by U, the stock executive unchanged; `ds_sweep` restricted to version c). Same families,
settings (stock: the default of each executive; positivity: 'light') and solver (MOSEK) for both targets; one MATLAB
process at a time, 03:29–03:48 (1,146 s), peak 3.94 GB. Queue `harness/queue1.txt`, runner `harness/tb_qrun.sh`,
tables `harness/tb_compare.sh`; one CSV row per run in `results/`. The MATLAB output (`logs/`, 4 files) is kept out of
git, at `C:\Users\mpeet\cuadmm_out\target_box_1206\logs` on the workstation.

**B/S** is the relative function-space residual of the certificate on the box where the SDP was solved (B bounds the
operator norm of the residual, S that of the operator; the bounds of `PIETOOLS_positivity`). **TOL** is a certificate
at a false target (EP above lam) within the documented tolerance 1e-6 max(1,S), with proven margin below lam.

## Stock executives, version c, default settings

| family (runs per target) | true certified [0,1] / [-1,1] | false certified | median B/S [0,1] → [-1,1] | max B/S [0,1] → [-1,1] |
|---|---|---|---|---|
| D, Dirichlet heat, 17 intervals (102) | 51 / 51 | 0 / 0 | 1.5e-9 → 1.3e-9 | 4.0e-7 → 8.1e-8 |
| R, Robin end, 5 intervals (25) | 15 / 15 | 0 / 0 | 2.0e-9 → 1.1e-9 | 1.9e-7 → 1.1e-8 |
| G, L2 gain, 10 intervals (30) | 30 / 30 | 0 / 0 | 3.8e-8 → 3.8e-9 | 1.1e-7 → 1.5e-8 |
| D2, 2-D heat, [0,1]^2 and [2,3]x[3,5] (6) | 4 / 4 | 0 / 0 | 6.4e-7 → 1.1e-7 | 2.7e-6 → 1.9e-7 |

Largest relative gain error: 9.4e-7 → 2.0e-7. One certificate exceeds B/S = 1e-6, the gate of `PIETOOLS_positivity`:
D2 on [2,3]x[3,5] at lam/lam* = 0.9 with the target [0,1] (2.7e-6; 3.3e-8 with [-1,1]). On [0,1]^2 itself the map to
[-1,1]^2 lowers B/S at lam/lam* = 0.5 (9.4e-7 → 1.9e-7) and raises it at 0.9 (7.4e-8 → 1.7e-7).

## PIETOOLS_positivity, 'light'

Offsets d = (EP - lam)/max(1,|lam|) in {-0.1, -1e-2, -1e-3, -1e-5} (true) and {1e-5, 1e-3, 1e-2, 0.1} (false).

| family (cases) | true certified [0,1] / [-1,1] | TOL | median B/S [0,1] → [-1,1] | max B/S [0,1] → [-1,1] |
|---|---|---|---|---|
| F1x, 1-D multipliers of degree 1-10, random intervals (32) | 128 / 128 of 128 | 1 / 2 | 4.7e-10 → 9.7e-11 | 5.5e-7 → 9.7e-8 |
| F6x, 1-D, random intervals (32) | 126 / 127 of 128 | 0 / 0 | 4.4e-10 → 5.8e-11 | 8.4e-7 → 6.0e-8 |
| G1, 2-D multipliers on [0,1]^2 (20) | 80 / 80 of 80 | 0 / 0 | 3.3e-8 → 2.7e-8 | 2.8e-7 → 2.3e-7 |
| G9, 2-D multipliers on [2,3]x[3,5] (12) | 48 / 48 of 48 | 0 / 0 | 3.4e-8 → 5.7e-8 | 4.9e-7 → 3.7e-7 |
| G14, 2-D multipliers on random boxes (32) | 128 / 128 of 128 | 0 / 1 | 6.5e-8 → 2.8e-8 | 9.6e-7 → 4.6e-7 |
| H7, I + cK_1 on random 3-D boxes (2) | 8 / 8 of 8 | 0 / 0 | 5.6e-10 → 4.0e-11 | 1.6e-8 → 1.9e-8 |

S10 (2-D heat on [0,2]x[1,2], PV_D): T'T at EP = 0 certified with both (B/S 4.6e-8 → 4.1e-7); the Lyapunov operator
of PIETOOLS_stability at eppos/2 certified with both (5.7e-7 → 2.5e-8); -T'T refused with both. No row is UNSOUND
with either target. The TOL rows have S between 1.3e3 and 1.7e4; those added by [-1,1] have B/S 2.6e-8 and 2.4e-7.

**The returned certificate on the domain of P.** The harness column `res` is the largest |coefficient| of
Pe - info.Pop over max(1, that of Pe), with info.Pop mapped back to the domain of P. Maximum over certified rows,
[0,1] → [-1,1]: F1x 1.1e-3 → 9.9e-3, F6x 4.1e-4 → 3.0e-2, G1 4.4e-8 → 5.9e-4, G9 6.8e-3 → 1.4e4, G14 0.15 → 1.7e4,
H7 6.1e-8 → 1.2e-6, S10 3.7e-9 → 6.3e-5. The verdicts do not depend on it (the checks run on the target box), but the
monomial coefficients of info.Pop cancel more: the map back xi = a + b s has row sums (|a| + |b|)^e per variable of
degree e, 7^e from [-1,1] against 3^e from [0,1] on [2,3], and 3^e against 1 (the identity) on [0,1] itself (from
RESCALE_DOM; not measured separately).

## Cost

SDP sizes (decision variables, equality rows) are equal for the two targets except the 2-D stock programs, with
1.2 % more equality rows on [-1,1]^2 (17,930 → 18,151 over the six runs), as the endpoint at 0 predicts: with a = 0
the lower partial integral and the evaluation at the endpoint each touch fewer coefficients. Stock solve times differ
by at most 20 % (D2 87.8 → 77.4 s). The positivity job with the target [0,1] ran first and took 1.3–2.3 times longer per
row at equal SDP sizes (477 s against 270 s); the stock solves show no such factor and the linked stock session ran no
MATLAB in that window, so the cause is not established and no timing conclusion is drawn.

## Summary

- Both targets are sound on every case: no false stability or gain certificate, no UNSOUND positivity certificate.
- [-1,1] lowers the largest B/S by factors of 5 to 18 in 1-D and in the stock 2-D runs, changes 2-D positivity B/S by
  at most a factor 1.7 either way, and certifies one more true case (F6x). Every [0,1] certificate except the D2 row
  above has B/S <= 9.6e-7.
- [0,1] keeps every problem posed on [0,1]^n unchanged (U is the identity), returns info.Pop through a map with smaller
  coefficients, and has 1.2 % fewer equality rows in 2-D.
- Not measured: the library examples (on [0,1] most stay bit-identical under the target [0,1] and all change under
  [-1,1]; the 12/03 study saw an exact-arithmetic-neutral map turn DDE18, DDE24 and a delayed heat example from
  certified to 'unknown'), and 2-D or 3-D stock runs beyond the six above.
