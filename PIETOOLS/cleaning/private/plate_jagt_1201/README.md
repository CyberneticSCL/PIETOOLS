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

## 12/03 16:00: the three files of D. Jagt

**16:00, maintainer: "here are the missing files from Declan".** `lpivar_2d_new.m`, `lpi_ineq_2d_alt.m` and
`degbalance_alt.m`, unchanged in original/jagt_1203/.

- `lpivar_2d_new` (DJ, 07/01/2024; its function line reads `lpivar_2d`) is master `lpivar_2d` (DJ, 04/09/2026)
  without the 16-element numeric `exclude` that master added, and with the warning of `reduce_joint_degs` active.
  With the 4x4-cell `exclude` of the settings file both declare the same Q, so the hand-built master programs above
  are the LPI of the script.
- `lpi_ineq_2d_alt` and `degbalance_alt` are earlier forms of master `lpi_ineq_2d` and `@dopvar2d/degbalance`: half
  the degrees of the operator (DJ, 12/16/2024), where master (04/09/2026) chooses larger degrees and lowers each psatz
  term one degree. The executive calls them only when `LF_use_ineq` or `use_lpi_ineq` is true;
  `settings_PIETOOLS_stripped_2D_PIE2PDE_PlateEq_Top(1)`, as the script calls it, sets both false. The script as sent
  calls `lpivar_2d_new` only.

**The script as sent reaches the solver** with the three files on the path (label asis_stop: shadow Sedumi2Mosek;
logs/asis_stop_diary.log, logs/asis_stop_v50_diary.log):

| Tree | Build | Peak memory | SDP after simplify |
|---|---|---|---|
| origin/master 998a68cc | 340 s | 11.5 GB | At 256,954 x 15,989,034, nnz 65,971,044, K.f 4294, K.s [3962 536], norm(b) 1.317e-05, nnz(b) 2740 |
| tag v5.0 79176b29 (the 2025 release) | 340 s | 11.7 GB | the same sizes, nnz, norm(b) and nnz(b) |

Both match the hand-built master program above (man_stop) in the same quantities. Rows touching the 3962 block:
228,424; the 536 block: 7,736; both: none; only free variables: 20,794. The converter of v5.0
(`convert_PIETOOLS_PDE`, `Compute_Tmap_PDE_2D_Separable` differ from master) gives the same quantities.

**Sol job 3100127**, label asis_fastconv: the script as sent on the master export, MOSEK 11, the Sedumi2Mosek of
ndopvar HEAD; highmem, 64 cores, 600 GB (3070206 had public, 384 GB), 72 h cap; started 16:19 on sh003. Estimate
15–30 h: per iteration a dense Cholesky factor of order 228,424 to 256,954 (4.0e15 to 5.7e15 flops) at an assumed
1.6 TFLOP/s, 20–30 iterations (the 12/01 plate runs took 16–31); memory 290–370 GiB, the lower triangle (194–246
GiB) times 1.5, the ratio of MaxRSS to the lower triangle on 12/01 (76 GiB at m 117k). pdj_run saves
`prog.solinfo.info` before the script stops at its line 139 (`prog_sol`). On Sol the program has 261,686 rows
before simplify (workstation 261,746) and the same 256,954 after.

**17:18, result: OUT OF MEMORY.** 3100127 was killed by the OOM handler after 59:52 at MaxRSS 600.0 GiB (629,143,188
K, the full request), with no MOSEK output. The build and simplify ended at 16:25 (diary); the next 53 min were
spent after the last line of sossolve before the solver, `Size: 15989034 256954`. On the workstation
(label asis_conv: shadow2/ runs the same `Sedumi2Mosek`, md5 b34733f9, then stops) the conversion takes 2.7 s and
raises the memory of MATLAB from 13.0 to 15.4 GB: `prob` 2.40 GB, `bara` 63,471,240 entries, `a` 256,954 x 4,294.
So MOSEK used the 600 GiB, before printing its first log line (or with the log lost to buffering at the kill). With
64 threads, MOSEK 11 needs more than 600 GiB on the as-written program. Whether fewer threads, another MOSEK version
or other parameters bring it under 128 GB is not measured; the dense lower triangle of a Schur complement of order
228,424 alone is 194 GiB.

**12/04 00:50, maintainer: "you must be implementing this wrong, because this compiles at under 128GB on another
machine using MOSEK".** Checks:

- MOSEK on the plate programs of 12/01 (Sol diaries, q1_dD0): presolve 62,826 -> 59,092 constraints (595 linear
  dependencies); factor 1.00e9 nonzeros (dense lower triangle 1.75e9); MaxRSS 44 GiB, about 47 bytes per factor
  nonzero.
- MOSEK on this program, its own log (label asis_task: the script as sent, master export, conversion as above, task
  file task/plate_asis.task 0.99 GB; then the MOSEK 11.0.30 command-line tool, 8 threads, one iteration;
  logs/mosek_cli_asis.log): 256,954 constraints, 4,294 scalar and 2 matrix variables (scalarized 7,994,619 = 3962 x
  3963/2 + 536 x 537/2); presolve removes 9,482 linear dependencies and frees 209 constraints, about 247,263 remain;
  after 210 s at 37.2 GB the optimizer stops with MSK_RES_ERR_SPACE, before the first iteration.
- `poslpivar_2d` at 65fce72c (12/28/2024, the time of the executive and `lpi_ineq_2d_alt`) and at v5.0 builds Z2bb
  from d2{3,3} with the same `build_monoms`; between the two it changed outputs, argument checks and monomial order
  only. `get_eq_opts_2D` changed only in its handling of empty fields (01/2025) and a default tolerance (09/2025).

So every repository version since 12/2024 builds this program from the script and settings as sent, and MOSEK keeps
about 247,000 rows on it. A run under 128 GB elsewhere solved a different program; the lines `Old A size`, `New A
size` of sossolve and `Constraints`, `Matrix variables (scalarized)` of MOSEK from that run identify which.

**16:22, maintainer: "try the lpi_ineq variant too".** variants/PlateEq_PIE2PDE_ineq.m is the script with line 106
`settings_PIETOOLS_stripped_2D_PIE2PDE_PlateEq_Top(1,'lpi_ineq')`, which sets `LF_use_ineq` and `use_lpi_ineq` true
and nothing else (psatz stays 0). The executive then enforces T'Q >= 0 and -D >= 0 with `lpi_ineq_2d_alt`, whose
slack degrees come from `degbalance_alt`.

- The build on the master export (label asis_stop_ineq) reached 39.2 GB after 53 s inside the first
  `lpi_ineq_2d_alt` call, while declaring the slack of T'Q, and the watchdog stopped it (cap 35 GB).
- Sizes without declaring the slacks (tools/pdj_ineq_count.m: the executive and `lpi_ineq_2d_alt` up to
  `poslpivar_2d`, monomials counted with the routines of master `poslpivar_2d`; logs/ineq_count_diary.log, 29 s):

| Slack | Blocks kept | Max degrees of the operator, R22{2,2} | `degbalance_alt` degrees, d2{2,2} | Monomials per component | Gram | Gram variables | Rows, lower bound |
|---|---|---|---|---|---|---|---|
| R (T'Q >= 0) | aa, ba, ab, bb | x 7, tt 10, x*tt 13 (y, nu alike) | x 4, tt 10, x*tt 10 | 7,680 | 15,360 | 2.36e8 | 19,872 |
| N (-D >= 0) | all but oo | x 10, tt 10, x*tt 13 | x 5, tt 10, x*tt 10 | 10,556 | 21,112 | 4.46e8 | 33,160 |

  The script as sent has Gram blocks 3962 and 536 and 1.6e7 Gram variables; this variant has 6.8e8, 42 times as
  many. `degbalance_alt` keeps the full degree of the operator in each dummy variable and halves only the degree in
  the primary variables. The row bound counts the monomials of the lower cells of T'Q and -D; the supports of the
  slacks contain them and are larger.
- **In this mode nothing constrains T'Q to be self-adjoint** (from the code, not measured). `lpi_ineq_2d_alt` ends
  with `lpi_eq_2d(prog,Deop-Pop,'symmetric')`, which writes only the cells {1,1}, {2,1}, {1,2}, {2,2}, {3,2}; with
  Pop = T'Q, the cells {2,3} and {3,3} of T'Q are not tied to the slack. For V(v) = <v,T'Q v>, the identity
  dV/dt = <v,(A'Q + Q'A)v> needs T'Q = Q'T, which the equality path imposes (`lpi_eq_2d(prog,TQop-Rop)`, every cell).
  Master `PIETOOLS_PIE2PDEstability_2D` (line 141) passes T'Q to `lpi_ineq_2d` the same way. A feasible solve in this
  mode certifies stability only after a check that T'Q is self-adjoint at the solution (tools/pdj_symcheck.m;
  pdj_run 'asis' saves Qsol and Tsol for it). Code of D. Jagt: reported, not patched.
- Not run further: the build needs more than this workstation (64 GB), and its time and memory on a highmem node of
  Sol (up to 2 TB) are not measured.

**16:45, maintainer: "lpi_eq_2d(prog, TQop-Rop) forces T'Q to be self-adjoint" and "The settings use
use_lpi_ineq = false"**, with the three files of the archive attached again (byte-identical to original/). Both hold
for the script as sent, which job 3100127 runs: the settings file sets `use_lpi_ineq = false` (line 52) and
`settings.LF_use_ineq = use_lpi_ineq` (line 159), and line 168 of the executive imposes T'Q = R on every cell. The
option 'lpi_ineq' sets both flags true, so the executive runs line 147 (`lpi_ineq_2d_alt`) in place of line 168.

Measured (tools/pdj_ineq_symdemo.m): the executive and the settings file unchanged except `LF_deg` built from
`degs_1d = [0,1,1,2]` in place of `dval*[0,3,3,6]` (Q of degree 1, so that the slacks fit here; with Q of degree 3
the build passed 30 GB after 128 s), on the 2-D heat equation x_t = x_s1s1 + x_s2s2 + lam x, Dirichlet on [0,1]^2,
which is unstable for lam > 2 pi^2 = 19.74; MOSEK; logs/heat_ineq_q1*_diary.log.

| lam | Mode | Variables; rows | Result | max abs of T'Q - (T'Q)* over max abs of T'Q, 200 points | The same for T'T (control) |
|---|---|---|---|---|---|
| 0 | 'lpi_ineq' | 395,828; 7,434 | solve_val 1, feasratio 1.0000, pinf 0, dinf 0, numerr 0; 59 s | 1.07 (0.53 to 1.07 in the four cells) | 0 |
| 30 | 'lpi_ineq' | 646,660 | solve_val 0, feasratio -1, numerr 2 | – | – |
| 100 | 'lpi_ineq' | 646,660 | solve_val 0, feasratio -1, numerr 2 | – | – |

At lam = 0 the executive reports success with a T'Q far from self-adjoint: in the 'lpi_ineq' mode the LPI does not
impose T'Q = Q'T, on which dV/dt = <v,(A'Q + Q'A)v> rests. At lam = 30 and 100 the mode refuses, so these two cases
give no false verdict. A variant with only `use_lpi_ineq` true (negativity by `lpi_ineq_2d_alt`, `LF_use_ineq` false)
keeps line 168; -D is then self-adjoint and the 'symmetric' option applies. Its slacks: R as sent (Gram 3962) and N
from `degbalance_alt` (Gram 21,112), 4.6e8 Gram variables, 29 times as many as the script as sent.
