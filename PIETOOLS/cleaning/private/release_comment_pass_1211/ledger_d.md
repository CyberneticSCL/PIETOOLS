# Ledger – group d (executives, lpi_programming, settings), release comment pass 12/11/2026

Base b21a58ee (= origin/ndopvar). 95 files of `lists/group_d.tsv`: 50 edited, 45 checked without change,
0 deferred (all 95 clean in `git status` at 19:00 before the first edit). Comments only; nothing staged.
Scratch tools (session scratchpad `rcp1211_d/`): `strip.pl` (markers and (was) lines of new files, line
endings byte for byte), `dellines.pl` (deletes comment-only line ranges), `stubs.pl` (the stub paragraph),
`cpass.pl` (copy of `../comment_pass_1121/cpass.pl` with `$S` on a census of the 28 files marked 2025).

## Status as applied

- Condensed (2025): `lpi_programming/lpidecvar.m`, `lpiprogram.m`, `lpisetobj.m`, `lpisolve.m`.
- Treated as new although the list says 2025:
  - `executives/PIETOOLS_Hinf_control.m`, `PIETOOLS_Hinf_estimator.m` (list: A, 2025): renamed from
    `executives_sopvar/PIETOOLS_Hinf_control_sop.m`, `..._estimator_sop.m` in fe6d3530 (`git log --follow`; the
    cumulative diff 2d9bc49f..HEAD did not pair them), so new by the rename rule of the brief; 16 % and 15 % of
    their 2025 code left (the < 25 % rule of the 11/21 pass). Initial coding MMP, 10/08/2026.
  - `executives/retired_2025/*.m` (21 stubs, Initial coding MMP, 11/28/2026): 0–1 % of the 2025 code left.
  - `executives/utility_functions/closedLoopPIE.m`: 18 % of the 2025 code left (as new since 11/21); no
    developer notes; changed since 11/21 by the opvar rename only: not edited.

## Edited files (50)

Markers and (was) lines removed in new files: 423 markers, 64 (was) lines (17 files); header logs removed in 21.

### executives (new)
- `PIETOOLS_stability.m`: 55 markers, 16 (was) lines; log (MMP 11/21 x3, 12/06; DB 12/08) removed. Description:
  the printed result and the PIETOOLS:uncertain warning conditions restated from the DB entry
  (info.maxre > -epneg + 1e-3, status 'inaccurate', eta > 1e-6); pointer "(EXEC_UNITBOX)" dropped. ASSEMBLE
  header: fields Npm, lip of aux added (the code returns them).
- `PIETOOLS_Hinf_control.m`: 71 markers, 4 (was); log (MMP 11/30, 12/01, 12/06; DB 12/08) removed. Header:
  pointers to PIETOOLS_STABILITY 'Qd' and PIETOOLS_Hinf_gain 'Q' removed (the check now "an L2-gain LPI for
  A + B2*K"), unit-box pointer dropped, printed bound and warning added. Step comments: residuals of a test
  (1.7, 2e-4) removed; "Q is no storage to size it like" reworded (Pm is Q, not the storage T*Q). ASSEMBLE
  header: the raise is dw_P + DW ('P') or DW ('Q').
- `PIETOOLS_Hinf_estimator.m`: 82 markers, 10 (was); log (DJ 11/21, MMP 11/24, 11/30, 12/01, 12/06, DB 12/08)
  removed. Factual corrections (comment against code): L is extracted in every dimension (header said "in one
  or two spatial variables"; OUTPUT L and info.G said [] in 3 or more variables); fallback 'inv' in two or more
  variables. Pointers to PIETOOLS_STABILITY and PIETOOLS_Hinf_gain removed; printed bound and warning; Q-slack
  comment reworded as above; ASSEMBLE raise as above; one paragraph reflowed.
- `PIETOOLS_Hinf_gain.m`: 66 markers, 19 (was); log (MMP 11/21, DJ 11/21, MMP 11/30, 12/01, 12/06, DB 12/08)
  removed. "(the direct form, as PIETOOLS_STABILITY since 11/17/2026)" -> "(the direct form)"; printed bound
  and warning (info.gap < -1e-3); history and test text in the 'Q' step comment removed ("Replaced: ... the
  2-D gain rows and the 3-D wave UNKNOWN; ... S3").
- `PIETOOLS_H2_norm.m`: 35 markers, 3 (was); log (MMP 11/21 x2, DJ 11/21, MMP 12/01, 12/06, DB 12/08) removed.
  Restated from the 12/01 entry: a form whose trace space (z for 'c', 'cco'; w for 'o', 'oco') has a spatial
  variable is an error. Test numerics removed from the trace-space step comment; printed bound and warning;
  ASSEMBLE header: aux fields Pm, Zm.
- `PIETOOLS_H2_estimator.m`: 24 markers, 1 (was); log (DJ 11/21, MMP 11/24, 11/30, 12/06, DB 12/08) removed;
  printed bound and warning; ASSEMBLE header: aux fields Rm, Qm.
- `PIETOOLS_H2_control.m`: 20 markers, 1 (was); log (MMP 11/30, 12/06, DB 12/08) removed; printed bound and
  warning; ASSEMBLE header: aux fields Rm, Qm.
- `PIETOOLS_well_posedness.m`: 21 markers, 2 (was); log (MMP 11/30, 12/06, DB 12/08) removed; printed result
  and warning (info.maxre > omega + 1e-3).
- `PIETOOLS_Hinf_OFcontrol.m` (DB; release rules only): 16 markers; log (MMP 12/06, DB 12/08) removed; printed
  bound and warning added and the unit-box pointer dropped in the MMP lines of 12/06. DB prose untouched;
  literature citation "Theorem 11(a) of Shivakumar et al." kept.
- `PIETOOLS_auto_execute.m`: 8 markers, 2 (was); log (MMP 12/01) removed (its facts are in INPUT).
- `PIETOOLS_positivity.m` (new 12/02, first pass): dates and test numerics removed from five step comments
  (954 runs, 12/02/2026, counts on [2,3]x[3,5], residual values); pointers LPI_INEQ, PIE_DISC, LPISETTINGS,
  PIE2PIESIM, EXEC_TOOLS, DECODE_PARAMS removed, "as returned by EXEC_INFO" replaced by the fields; INPUT and
  OUTPUT added to 10 local-function headers (coef_max, opnorm_bound, pev, gauss_nodes, nd_bound, side,
  var_factor, rows_kron, rescale_dom, mono_map); step comments break the runs of 20 and 21 lines (and two of
  15–16).

### executives/retired_2025 (21 stubs)
- Each: "See X for the forms and the outputs, and LPISETTINGS for SETTINGS." -> a `% See also X, LPISETTINGS.`
  line; the missing `% For support, contact M. Peet, ...` line added. The 8 H2 stubs: "OPTIONS.h2, a fixed
  bound, has no counterpart:" -> "is not taken:" (feedback 12/03: never "no counterpart"); their error strings
  (code) still say it (question 3).

### executives/utility_functions
- `exec_report.m` (DB; release rules only): PIETOOLS GPL block added (copied from PIETOOLS_stability.m); four
  step comments (run of 26 lines).
- `exec_sop_settings.m`: DB 12/08 entry removed (the verbose default is in the header).
- `exec_tools.m`: 14 markers, 1 (was); log (MMP 11/30, record path) removed; test results removed from the
  capfor step comment.
- `exec_unitbox.m` (new 12/06): history after the Initial coding line removed (records, maintainer, test cases,
  DDE18/DDE24); "(EXEC_PIE)" and "DECODE_PARAMS" replaced; step comments in RESCALE_BOX and MONO_MAP.
- `getController.m`: DB 12/09 entry and marker removed (the options are in the header).
- `getObserver.m`: DB 12/09 entry and marker removed. Factual correction: method 'qp' needs no self-adjoint P
  (it fits min ||P*L - Z|| directly; PIETOOLS_Hinf_estimator 'Q' passes the non-self-adjoint Q'); header said
  "P must be self-adjoint". "% Default options" moved to the line it describes.
- `lpi_solve_loop.m`: DB 12/08 entry removed; LABEL: printed only when st.sop.verbose is true.
- `pie_witness.m`: 5 markers, 2 (was); log (MMP 11/29) removed.
- `qp_opvar.m` (AT, DB; release rules only): DB 12/09 entry and "(DB, 12/09/2026)" removed; benchmark numerics
  under .tol removed; four step comments in the adaptive-degree block (run of 27).

### lpi_programming
- `lpisolve.m` (2025): DJ 11/30 entry folded into the single note, now `% MMP, DJ, 12/11/2026: Changes since
  PIETOOLS 2025: ...` (6 lines; adds "without a field rescale_b, rescale_b = true is passed, so that b is scaled
  to unit norm"); cpass apply: 21 markers retagged, 5 (was) lines of 2025 code kept and retagged.
- `lpiscript.m`: run of 20 broken; INPUT PIE: "a PIE in any number of spatial variables" (was "1-D or 2-D";
  every executive it calls takes any dimension).
- `lpi_ineq.m`: "(the plain and the psatz term)" -> "(the plain term and the box product)"; one possessive.
- `lpivar.m`, `misc/opquadvar.m` (mixed line endings: edited line by line), `misc/private/collect_eq_rows.m`:
  possessives removed (5 lines).
- `misc/get_lift_degs.m`: 2 markers, 1 (was); log (MMP 12/02) removed and restated: 'auto' on an operator
  without spatial variables is code 0, the plain term alone (the help said "in nv ~= 1 variables" faces);
  "faces" -> "face terms" (psatz vocabulary).

### settings
- `settings_PIETOOLS_custom.m`, `settings_PIETOOLS_light.m`: marker, (was) line and log (MMP 11/30:
  measurements, examples 53, 54, 75, record path) removed.

## Checked, no change (45)

`executives/utility_functions/`: closedLoopPIE, exec_info, exec_kmult, exec_pie, get_lpivar_degs, pie_disc,
poslpivar_legacy, poslpivar_settings, poslpivar_settings_2d, settings2possopvar, settings_2d, trace_rn.
`lpi_programming/`: getsol_lpivar, lpi_eq, lpidecvar (note 11/21, cpass PASS), lpigetsol, lpiprogram (note
12/10 by DJ, cpass PASS; question 1), lpisetobj (note 11/21, cpass PASS), lpisetsettings, poslpivar;
`misc/`: get_eq_opts, lift_opvar, lpi_classify, lpi_eq_dopvar, lpi_eq_sdopvar, lpi_shape, lpi_soseq, lpigetdual,
poslpivar_direct, poslpivar_lift, posmult_dopvar; `misc/private/`: build_exponent_grid, dvar_rows, expand_full,
impose_eq_rows, merge_monomial_product, process_degrees_one, unpack_sheets.
`settings/`: lpisettings, lpisettings_stock, settings_2d_stock, settings_PIETOOLS_extreme, _heavy, _stripped,
_veryheavy.
Their changes since 2d9bc49f are the opvar and _sop renames and new help lines; scans found no dated note,
record path, session, test numeric or run of 20; every function has a header.

## Candidates for the maintainer (seen, not fixed)

1. Dead code (DJ, 11/21): PIETOOLS_Hinf_estimator, _Hinf_gain, _H2_norm and _H2_estimator stop on any K, Kw or
   Ku with rows before their K paths (the Kw check "constraints involving inputs", EXEC_KMULT with hasK in
   ASSEMBLE, the K form errors of Hinf_gain and H2_norm), which are unreachable.
2. The 8 retired H2 stubs: the error strings say "has no counterpart" (code).
3. PIETOOLS_positivity.m and exec_unitbox.m carry two copies of the same local functions (rescale_dom /
   rescale_box, mono_map).
4. qp_opvar.m, lines 316–323: trailing blanks on code lines (left: whitespace-only change).

## Questions for the maintainer

1. `lpiprogram.m`: the single note is DJ's of 12/10/2026 (be62f902), compliant (cpass PASS); left at 12/10.
   Re-date it and its markers to 12/11/2026?
2. `lpidecvar.m`, `lpisetobj.m`: unchanged since 11/21; notes keep 11/21/2026. Re-date for uniformity?
3. The H2 stub error strings (candidate 2): reword the code to match the help?
4. The status overrides above (Hinf_control, Hinf_estimator new, not 2025): agreed?
5. File-title version tags left as found: PIETOOLS_auto_execute.m ("PIETOOLS 2026"), closedLoopPIE.m
   ("PIETOOLS ").
6. PIETOOLS_Hinf_OFcontrol NOTES ("its L2 gain is tested in the form 'Q' ... of the gain LPI") describes use;
   DB prose, left.

## Checks (final, 19:24)

- codeident.sh: OK 50 of 50 edited files.
- runs.awk (N = 20): no run in any of the 95 files.
- cpass.pl check (2025 files): PASS 4 of 4 – lpisolve `MMP, DJ, 12/11/2026`; lpiprogram `MMP, DJ, 12/10/2026`;
  lpidecvar, lpisetobj `MMP, 11/21/2026`.
- Line endings: `git ls-files --eol` unchanged for all 95 (23 w/crlf, 64 w/lf, 8 w/mixed); `git diff --numstat`
  equals `--numstat -w` for every edited file; final-newline state unchanged.
- MATLAB parse check (syntax_check.m, R2025b, `-batch`): 50 files, 0 parse problems.
