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
| LF_pos_deg, diff_deg: explicit degree tables of the 16 monomial families | no counterpart in the settings of PIETOOLS_stability, whose Gram basis is read from the support of the operator, lift D = Dmin + dD; the toolbox carries the tables exactly (12/03 below) |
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

## 12/03: the settings of D. Jagt, exactly, on the 2025 line and with the toolbox

Request (maintainer, 12/03 00:55): "run the provided settings file on the 2025 release to verify the script is
working. Also, you can reconstruct the LPI from the script manually, using those exact settings if you don't use
the executive. PIETOOLS is a TOOLBOX, and the executives are just one way of using the toolbox." Then: "it might
be in a later update to master branch". Drivers and diaries in exact_1203/ (run from a scratch layout
platedj/{master,ndopvar,dj,tools,shadow,diag,logs}; master and ndopvar are `git archive origin/master PIETOOLS`
and `git archive HEAD PIETOOLS`, dj the three files of original/).

**The script as sent does not run.** Its executive calls `lpivar_2d_new` (line 139), which is in neither v5.0 nor
origin/master (998a68cc, after a fetch); `git log --all -S` finds the name only in be7afdc6, the copy in original/.
It is in none of Downloads, OneDrive, ASU Dropbox, Documents, Desktop. On an export of master the script stops
there (`MATLAB:UndefinedFunction`, 7 s; logs/asis_diary.log). After the solve the script would also stop: line
139 of the script reads `prog_sol`, which nothing assigns (the executive returns `prog`).

**Master carries the released form (inferred).** origin/master `executives/2D/PIETOOLS_PIE2PDEstability_2D.m`
(DJ, 04/05/2026) is this executive with `lpivar_2d_new` -> `lpivar_2d` and `lpi_ineq_2d_alt` -> `lpi_ineq_2d`, and
renamed settings fields (`eq_deg`, `use_sosineq`; R from `LF_deg`, not `LF_pos_deg`), so it cannot read this settings
file. Master `lpivar_2d` (DJ, 04/09/2026) added `options.exclude` as the 4x4 cell this settings file passes; v5.0
`lpivar_2d` has no such option. Below, `lpivar_2d` of master stands for `lpivar_2d_new`.

**Line 157 of the settings file is a no-op**, `d2{3,3} = d2{3,3}`, after lines 153-156 set {2,2}, {2,3}, {3,2} to the
table max([0,2,3,4],[0,2,3,4]'). As written, the upper-upper basis keeps degree 6 in each of the four variables.
Monomials per component (build_monoms and reduce_joint_degs of master poslpivar_2d, tools/pdj_count.m):

| Table | oo | ao, bo, oa, ob | aa, ab, ba | bb | Gram, 2 components |
|---|---|---|---|---|---|
| LF_pos_deg as written | 49 | 301 each | 44 each | 1849 | 6468 |
| LF_pos_deg, line 157 as d2{2,2} | 49 | 301 each | 44 each | 44 | 2858 |
| diff_deg | 33 | 13 each | 54 each | 54 | 602 |

The executive prunes both slack operators with `get_eq_opts_2D` on the operator they match. T is purely integral,
so R keeps only the four double-integral blocks (exclude 8-12); N loses only the multiplier block (exclude 8).

**The LPI built by hand** – the executive line by line (tools/pdj_run.m, master), and with the toolbox of ndopvar
HEAD b4924d60 (tools/pdn_run.m): `lpivar(prog,T,3)` (LF_deg caps each variable at 3 and its joint caps are the
sums, so the monomials are those of lpivar_2d); `poslpivar_settings_2d` role 'slack' with eq_deg = LF_pos_deg for
R and = diff_deg for N, which carries the cap tables exactly and prunes as get_eq_opts_2D does; `lpi_eq`
(T'Q - R; N + D symmetric); Q -> Q + 1e-4 T; MOSEK, simplify. Every program stopped before the solver
(shadow/Sedumi2Mosek.m), alp 0.3 and epneg 0 (the script) unless noted:

| Program | Path | Q, R, N variables | Total | Rows before / after simplify | PSD blocks | Build, peak | Result |
|---|---|---|---|---|---|---|---|
| line 157 as d2{2,2} | master | 5184, 123904, 287296 | 416,384 | 81,762 / 41,059 | [352 536] | 27-44 s, 3.8 GB | primal infeasible in sospsimplify |
| line 157 as d2{2,2} | toolbox | 5184, 123904, 287296 | 416,384 | 58,391 / 36,473 | [352 536] | 11 s, 1.4 GB | primal infeasible in sospsimplify |
| the same, alp 0.2, epneg 3.6328 | toolbox | as above | 416,384 | 60,783 / 37,965 | [352 536] | 11 s | primal infeasible in sospsimplify |
| as written | master | 5184, 15697444, 287296 | 15,989,924 | 261,746 / 256,954 | [3962 536] | 322 s, 11.4 GB | passes; K.f 4294, nnz 66.0M |
| as written | toolbox | 5184, 15697444, 287296 | 15,989,924 | 208,601 / 205,261 | [3962 536] | 59 s, 8.2 GB | passes; K.f 4438, nnz 54.8M |

Both paths give the same variables and cones; after simplify the corrected program keeps 412,010 variables on
both. The row counts differ by the redundant rows each lpi_eq writes; the toolbox keeps coefficients below 1e-12
that clean_opvar drops on master (nnz(b) 9348 against 2740).

**Why the corrected program is infeasible** (diag/sospsimplify.m, a copy of the SOSTOOLS routine that reports the
rows it rejects; logs/man_fix157_diag_diary.log). sospsimplify deletes the Gram rows and columns the equalities
force to zero, then finds 419 rows that read 0 = b_i, |b_i| from 3.9e-12 to 6.9e-7 against max|b| 1.5e-6: 211 in
cell {2,2} and 208 in cell {3,2} of N + D, none in T'Q - R. Their monomials have total degree 11 to 20 (largest
|b_i| at exponents [1 2 4 4], [2 1 4 4]); each Gram monomial of N has total degree at most 4. b comes only from the
shift Q -> Q + eppos T, so b is eppos times the coefficients of A'T + T'A + 2 epneg T'T, and in exact arithmetic
the same rows fail for every eppos > 0 at a given epneg (measured: epneg 0 and 3.6328). The deduction is exact (a
zero diagonal entry of a psd block zeroes its row and column), so no solver can certify this program.

**As written, the program passes that test and is too large for this workstation.** 181,786 of its 205,261 rows
touch the 3962 block, 7,734 the 536 block, none both (toolbox program). An interior-point Schur complement couples
every two rows of one block: a dense block of order 181,786, about 132 GB as a Cholesky factor and 2e15 flops per
factorization, before MOSEK presolve. Not solved.

**01:30, maintainer: "The provided script ran on a 128GB machine".** So MOSEK must reduce the rows of the 3962 block
well below the dense estimate above, or the factor is sparser than assumed. The as-written program is therefore
run, on Sol: master, alp 0.3, epneg 0, MOSEK, simplify (label man_fastconv; exact_1203/tools/pdj_run.m, Sol layout
/scratch/mpeet/pietools/platedj). The conversion to MOSEK uses the Sedumi2Mosek of ndopvar HEAD: the master
routine extracts each constraint row of the m x n matrix in a cellfun loop, O(m n) (m 257k, n 16M: days); the
two give isequal prob on 12 random SDPs (exact_1203/s2mtest/). Job 3070206: public, 64 cores, 384 GB, 72 h cap.

**01:40, maintainer: "I'll ask Declan for the code and we can wait on that."** Job 3070206 cancelled before it
started. Paused until lpivar_2d_new arrives; the Sol layout /scratch/mpeet/pietools/platedj stays (resubmit:
`sbatch --export=ALL,PDJ_LABEL=man_fastconv run_pdj.slurm` in its sol/ folder, after adding the file to dj/ and
pointing pdj_run at it).
