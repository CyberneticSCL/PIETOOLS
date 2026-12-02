# Clamped plate of D. Jagt, translated to lpisettings – 12/01/2026

Request (maintainer, 12/01 17:05): "these are the settings file and script for the Jagt paper example.
Can you translate this to the new settings and see if it works?" Archive PlateEq_PIE2PDE.zip, copied
unchanged to original/:

- PlateEq_PIE2PDE.m – the script; option 1 is active: w1 = w_t and w2 = w, both of order [4;4], with w,
  w_t and their normal derivatives zero on every edge; alp = 0.3 (the paper, Sec. 7.2.3, has 0.2); the
  last assignment sets epneg = 0, one solve.
- PIETOOLS_PIE2PDE_stability_2D_Top.m – the executive (DJ, 2022 and 2024).
- settings_PIETOOLS_stripped_2D_PIE2PDE_PlateEq_Top.m – its settings, called with dval = 1.

## The LPI is PIETOOLS_stability 'Q'

The old executive declares Q free on the spaces of T, imposes T'Q = R >= 0, replaces Q by Q + eppos T,
and imposes A'Q + Q'A + 2 epneg T'Q <= 0. These are the constraints of PIETOOLS_stability(PIE,st,'Q'):
Q free on the spaces of T, T'Q = Q'T >= eppos2 T'T, A'Q + Q'A + 2 epneg T'Q <= 0.

## Settings map (plate_jagt.m, variant tr)

| Old (dval = 1) | New |
|---|---|
| LF_deg: degs_1d = [0,3,3,6], degree 3 in each variable, every parameter | sop.deg_Q{2} = 3 (the tier has 1) |
| LF_opts: exclude and sep all zero | Q full on the spaces of T (lpivar(prog,T,3)) |
| LF_use_ineq false: R = poslpivar_2d(LF_pos_deg), T'Q = R | lpi_ineq(T'Q - eppos2 T'T) |
| use_lpi_ineq false: -D = poslpivar_2d(diff_deg), equality | lpi_ineq(-D) |
| LF_use_psatz 0, diff_opts.psatz 0 | lpi.ineq.psatz{2} = 'none' (the tier has 'faces1') |
| LF_pos_deg, diff_deg: explicit degree tables of the 16 monomial families | no counterpart: the new Gram basis is read from the support of the operator, lift D = Dmin + dD |
| eppos 1e-4 on the four spaces; epneg 0 | st.eppos = 1e-4 (eppos2 1e-4); st.epneg = 0 |
| sos_opts: mosek, simplify | the same |
| one solve | sop.max_raise_Q = 0 |

## Program sizes (workstation, built and stopped before the solver; probe_*.log)

| Variant | Variables | Rows m | Gram blocks (T'Q, -D) | Build, peak memory |
|---|---|---|---|---|
| tr: deg_Q 3, dD 1 (the tier lift) | 22,633,481 | 166,236 | 3200, 3520 | 137 s, 19.8 GB |
| tr_dD0: deg_Q 3, dD 0 | 9,505,801 | 104,688 | 2048, 2304 | 71 s, 9.0 GB |
| q1_dD0: deg_Q 1, dD 0 | 4,940,949 | 62,826 | 2048, 864 | 48 s, 5.7 GB |

The old negativity tables (diff_deg, eq_degs_1d = [0,3,3,4]) are smaller than the new minimal lift; dD 0 is
the nearest translation. None of the three fits this 64 GB workstation for MOSEK.

## Sol (nd1130/jobs/plate_jagt; diaries <label>_diary.log, row PLATE)

| Job | Label | Resources | Expected |
|---|---|---|---|
| 2944043 | q1_dD0 | 32 cores, 128 GB, 24 h | about 2-3 h |
| 2944044 | tr_dD0 | 32 cores, 256 GB, 48 h | about 12 h (the light clamped-plate run, m 111,083, took 12.1 h) |

Earlier (October, record jp-2508-wave-plate-repro in memory): the paper's printed listing (Cor. 35, alp0
0.2) was certified infeasible at k = 0 and k = 3.6328; that is a different listing from this one.

**18:30, maintainer: "use alpha 0.2 and try the paper's rate 3.6328".** Cancelled 2944044 (tr_dD0 at alp
0.3, not started). Submitted, alp 0.2, epneg 3.6328, one solve each:

| Job | Label | Resources | Expected |
|---|---|---|---|
| 2946384 | q1_dD0_al2_ep3.6328 | 32 cores, 128 GB, 24 h | about 2-3 h |
| 2946383 | tr_dD0_al2_ep3.6328 | 32 cores, 256 GB, 48 h | about 12 h |

2944043 (q1_dD0, alp 0.3, epneg 0, the script as sent) keeps running.

**18:50, maintainer: "also try the paper's rate with psatz faces1".** 'faces1' adds to the plain term
(factor 1) the four face terms, factors s1, 1 - s1, s2, 1 - s2, each multiplier one weight degree below
the plain term, in both inequalities (lpi.ineq.psatz{2}). The face Gram blocks add variables, not rows
(workstation builds stopped before the solver, probe_*_faces1_*.log):

| Variant | Variables | Rows m | Gram blocks (T'Q; -D) | Build, peak memory |
|---|---|---|---|---|
| q1_dD0_faces1_al2_ep3.6328 | 10,581,141 | 62,826 | [2048 1152x4]; [864 288x4] | 70 s, 10.3 GB |
| tr_dD0_faces1_al2_ep3.6328 | 21,532,681 | 104,688 | [2048 1152x4]; [2304 1296x4] | 124 s, 21.1 GB |

Submitted, alp 0.2, epneg 3.6328, one solve each:

| Job | Label | Resources | Expected |
|---|---|---|---|
| 2955882 | q1_dD0_faces1_al2_ep3.6328 | 32 cores, 192 GB, 48 h | about 4-8 h |
| 2955883 | tr_dD0_faces1_al2_ep3.6328 | 32 cores, 384 GB, 72 h | about 12-30 h; pending (priority) at submission |

Basis of the estimates, measured on the running jobs at 18:55: q1_dD0_al2_ep3.6328 225 s per MOSEK
iteration, MaxRSS 44 GiB; tr_dD0_al2_ep3.6328 510 s per iteration, 76 GiB.

Sol tree (nd1130/PIETOOLS) against the workstation (9c98c460), folders lpi_programming, executives,
settings, sopvar, SOSTOOLS400: SOSTOOLS400/sossolve.m lacks the 11/28-11/29 entries of DJ (MSK_ parameters
passed to MOSEK; b scaled by min(norm(b),1), where the Sol copy scales by norm(b)). The plate settings pass
no MSK_ parameter, and a positive scaling of b in a program with c = 0 maps feasible points to feasible
points, so every plate run solves the same program up to that scaling. Sedumi2Mosek.m differs in comments
only, findsos.m in line endings only, PIETOOLS_Hinf_control.m and PIETOOLS_Hinf_estimator.m are not called.

**20:24, results (PLATE rows of the Sol diaries).** Sizes before simplify; peak memory is Slurm MaxRSS.

| Job | Label | Status | eta | Variables, rows | MOSEK | Solve | Peak memory |
|---|---|---|---|---|---|---|---|
| 2944043 | q1_dD0 (alp 0.3, epneg 0: the script as sent) | infeasible | 0.22 | 4,941,200; 66,215 | PRIMAL_INFEASIBLE_CER, 16 iterations | 5742 s | 44.0 GiB |
| 2946384 | q1_dD0_al2_ep3.6328 | infeasible | 0.30 | 4,941,200; 66,215 | PRIMAL_INFEASIBLE_CER, 31 iterations | 8892 s | 43.5 GiB |

Both infeasibility certificates have constraint violation 0, variable violation at most 3e-15 and
semidefinite violation at most 1e-13. With Q of degree 1, the Gram bases at the support minimum (dD 0)
and psatz 'none', no Q meets the constraints, at either setting. The statement is about the LPI at these
settings, not about the plate: 'faces1' (2955882) enlarges both slack cones, and deg_Q 3 (2946383) the
storage.

**Final (12/02 07:30), all at alp 0.2 and the paper's rate 3.6328 unless noted:**

| Job | Label | Result | Size | Solve | Peak memory |
|---|---|---|---|---|---|
| 2944043 | q1_dD0 (alp 0.3, epneg 0) | infeasible, MOSEK infeasibility certificate | 4,941,200; 66,215 | 5,742 s | 44.0 GiB |
| 2946384 | q1_dD0_al2_ep3.6328 | infeasible, MOSEK infeasibility certificate | 4,941,200; 66,215 | 8,892 s | 43.5 GiB |
| 2955882 | q1_dD0_faces1_al2_ep3.6328 | unknown (divergent): MOSEK UNKNOWN, primal violation 5e-2, primal norm 2e6, PRSTATUS -1; eta 1.6e-9 only through the diverging norm | 10,581,392; 66,215 | 11,945 s | 57.7 GiB |
| 2946383 | tr_dD0_al2_ep3.6328 | unknown (divergent), eta 8.0e-4, residual 26 | 9,507,904; 116,981 | 10,581 s | 76.2 GiB |
| 2955883 | tr_dD0_faces1_al2_ep3.6328 | unknown (divergent), eta 9.3e-4, residual 1.1, PRSTATUS -0.61 | 21,534,784; 116,981 | 22,667 s | 88.5 GiB |

No translation of the settings of D. Jagt certifies the plate, at the rate of the paper or (Q degree 1) at rate 0.
