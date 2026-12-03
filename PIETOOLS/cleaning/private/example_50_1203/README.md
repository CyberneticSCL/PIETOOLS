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
