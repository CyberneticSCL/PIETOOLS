# Example 50: the dual H2 test removed – 12/03/2026

Request (maintainer, 12/03): "I suppose we can remove the dual for 50" (PIETOOLS_PDDE_Ex, 2D folder; heat equation
with two delays, written with transport states: two variables). The dual H2 test 'cco' contains the dual stability
condition, which fails for this system in two variables; it was infeasible at every setting tried (11/20-11/21, to
1.66M variables; 12/02: infeasible). Applied (edit50.pl): H2_norm_dual = 1 commented out as (was), header log entry.

The primal test alone through the library path (export of ndopvar b4924d60; example 50 unchanged to c738a07f):
H2 'oco', light, dD 0: optimal, eta 4.5e-7, relative residual 3.8e-3, bound 0.87797144, 503,633 variables, 7,477
rows, 79 s, peak 3.88 GB (diary_p50.log). Refused by the eta gate (1e-7), as on 12/02 (5.3e-7) and at every start
of 11/21: the example has no certified test. PIETOOLS_H2_norm takes no fixed bound, so a recertification with the
bound fixed (the method that certified the gain of example 80) needs a copy of the executive; not attempted.

## Recertification with the bound fixed (maintainer: "do this")

PIETOOLS_H2_norm_fix.m: a copy of PIETOOLS_H2_norm with a 4th input that fixes the bound (gam = gfix^2 in 'oco',
pinned by one lpi_eq), so each solve seeks a feasible point with Q free (rc50.m; diary_rc50.log; workstation, the
19-min cap; peak 8.6 GB).

| Back-off | Bound | dw 0 (503,633 variables) | dw 1 (1,660,065 variables) |
|---|---|---|---|
| +0.1 % | 0.87884941 | unknown, eta 2.5e-6 | unknown, eta 3.9e-7, residual 8.2: refused |
| +0.3 % | 0.88060535 | unknown, residual 48 | flagged optimal, eta 1.0, objective 0 (a degenerate exit): refused |
| +1 % | 0.88675115 | unknown, eta 6.0e-8, residual 0.67 | stopped by the cap |

Not recertified: with the bound fixed the H2 program of this example solves worse than the minimization (optimal,
eta 4.5e-7). The method that recertified the gain of example 80 does not carry over.
