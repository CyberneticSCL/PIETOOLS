# Ledger f – release comment pass of 12/11/2026 (PIESIM, root scripts, PIETOOLS_demos)

List `lists/group_f.tsv`: 33 files (8 new, 25 of 2025). All 33 clean at the start (no other session
edits); nothing deferred.

Tool note: the shared `../comment_pass_1121/cpass.pl` reads `census.tsv` from the 11/21 scratch folder,
which no longer holds it. prep/apply/check ran from a private copy (scratch `rcp1211_f/cpass_f.pl`, only
the scratch path changed) with a census of the 25 files of 2025 (2025 path = current path for all).

## Checks (final, all 33 files)

- codeident: OK 33 of 33 (code with comments removed identical to HEAD).
- runs.awk (N = 20): 0 runs. Runs of 15–19 lines (PIESIM_input_check 2, DEMO7 1, Ch11 4) are commented
  at their start; left.
- cpass check: PASS 24 of 24 notes (Ch3 treated as new, no note).
- Line endings unchanged (30 edited files w/crlf, PIETOOLS_PDE.m w/lf; heatNd_apply.m untouched, w/lf);
  final-newline state unchanged; `git diff --numstat` = `--numstat -w` for every file.
- MATLAB parse check (`syntax_check.m`, R2025b): 31 edited files, 0 with parse problems.

## Files

Edited 31; reviewed, no change needed 2: `DEMO11_poincare_inequality_2D.m`,
`sopvar_demos/heatNd_apply.m`.

### PIESIM (code of YP: release rules only)

- `PIESIM_Poly2Mat_cheb_2D.m` – TAG `YP, MMP, 12/11/2026`; the note already held the truncation fix of
  11/22; re-dated; 4 markers retagged.
- `PIESIM.m` – TAG `YP, DJ, MMP`; the DJ addition of 12/10 ("work with the updated rescalePIE function")
  folded as content: the PIE must be a 'pie_struct', is rescaled to [-1,1]^d with PIE.dom kept, and the
  weight s^k is taken in the variable of the PDE (9 lines). BEGIN/END lines and 6 markers retagged.
  Rule 6: "(read by PIESIM_initial_setup)" removed; the weightPIE input var_map described as a 'struct'
  with fields offset, scale (was "struct returned by rescalePIE").
- `PIESIM_initial_setup.m` – entry MMP 11/29 (spline derivative by mkpp, not fnder) folded as
  "differentiated without toolboxes"; 2 (was) lines of the fnder call dropped (2026 code, not 2025);
  step comment "fnder needs the Curve Fitting Toolbox" → "each cubic piece differentiated term by
  term"; 10 markers retagged.
- `PIESIM_input_check.m` – entries MMP 11/24, 11/30 (2) folded: batch ODE count (no, else nx, else A,
  E, Bx, ...), error for 3 or more variables, PIE in 2D (9 lines). Narration "(3 or more stopped on the
  undefined psize.nx)" and two references to "the PDE converter" removed; BEGIN/END retagged; apply:
  3 (was) dropped (2026 code), 6 kept (2025 code), 68 retagged.
- `PIESIM_transform_to_solution.m` – only change since 11/21: the n0t → not fix of 11/22, which made
  the line equal its 2025 version; note re-dated; 2 (was) kept, 2 markers retagged.

### Root scripts

- `PIETOOLS_DDE.m` (YP, DB, MMP), `PIETOOLS_DDF.m` (MMP), `PIETOOLS_PDE.m` (YP, MMP, DB) – changes since
  11/21 rename-only: note text unchanged, re-dated; markers retagged and realigned (17, 22, 52); (was)
  kept 11, 14, 15. PIETOOLS_PDE.m: apply could not truncate the file (Windows: "user-mapped section
  open", another process maps it); apply ran on a scratch copy and the bytes were written back in place
  (new content longer than old); file byte-equal to the processed copy.
- `PIETOOLS_FI.m` (new, MMP) – Initial coding line reduced to `% Initial coding MMP - 11/22/2026` (it
  named PIETOOLS_PDE, PIETOOLS_DDE, PIETOOLS_DDF); two "(help examples_FI_library_PIETOOLS)" pointers
  removed. Counts, groups, options and info fields of the help checked against the library help.

### Demos, new files

- `DEMO10_PBC.m` (DB) – help: At = S*A(2,:) (was "S*A"; the code takes A = S*PIE.A(2,:)).
- `DEMO12_2DControl.m` (DB) – help: fundamental state v = (d^2/ds1^2)(d^2/ds2^2) x (was d^2/(ds1 ds2)
  x); the state enters with second derivatives in s1 and s2 and Dirichlet BCs on every edge, the
  structure for which the Ch7 snippet states the same v (read, not run).
- `DEMO13_Hinf_OFcontrol.m` (DB) – the raise loop was removed on 11/25 (a9acc256), four comments still
  described it (help "the slack degree is raised until ...", section title "raise the slack degree until
  a feasible solution is found", "in the raise loop", "weight raise dw_Q + dw"); corrected to the single
  solve with weight raise dw_Q + max_raise. Commented hinfsyn comparison kept (user-facing option the
  help describes).
- `DEMO14_trace_inequality.m` (AT) – log entries MMP 11/22, 11/29 and 4 column-77 markers removed; the
  pointer text (example 6 of the FI library, PIETOOLS_FI.m) kept as a See also line; "x = Top*[w; xf]"
  → H0op (no Top in the code).
- `DEMO15_trace_inequality_2D.m` (AT, DJ; not passed before) – log entries DJ 11/11, 11/25 and the
  marker `DJ (CC), 11/25/2026` removed; test numerics removed ("about 18600 decision variables, bound
  4.1654", "dD = 0 gives 4.449"); references to DEMO14 and to "DEMO13_trace_inequality" (a stale name)
  removed; support line and the script/workspace description added.

### Demos, files of 2025

Since 11/28 the functions carry the 2025 names (poslpivar, lpivar, eye_opvar, lpi_ineq, lpigetsol,
lpiscript, getObserver, getController, trace_rn). Each note restated in these names against the 2025
code; clauses that held only the old names dropped ("the predefined test is lpiscript_sop", "lpigetsol_sop
reads the solution").

- DEMO1 (YP, DJ, MMP), DEMO4 (DJ, MMP), DEMO5 (YP, DJ, MMP), DEMO6 (YP, DJ, MMP), DEMO8 (DJ, MMP),
  DEMO9 (YP, DJ, MMP) – note rewritten (program on PIE.vars, PIE.dom; P, Z on the spaces of T, C2', B2'
  in place of dimension arrays; lpi_ineq default options in place of opts.psatz; DEMO8 trace_rn; DEMO6
  getController default tolerance); markers retagged.
- DEMO2 (DJ, MMP; deferred on 11/21) – first single note, in place of 4 entries (DJ (CC) 10/30, MMP
  11/04, 11/05, DJ 11/23); help: manual reference removed, script/workspace description and support
  line added, "Top" → "T" in the help and 2 step comments (no Top in the code); paper citation kept.
- DEMO3 (DJ, MMP, AT) – entries MMP 11/22, 11/29 removed; the marked pointer lines → a See also line;
  note rewritten.
- DEMO7 (YP, DJ, MMP) – entry MMP 11/26 folded; note: Sel in place of C1(1,:); (was) line of
  op2copvar_sop dropped (2026 code), comment "Lval and Kval are containers ..." removed.
- GettingStarted (TAG `MMP`) – the code equals the 2025 code; note "help text, license and authors added".
- Ch11 (YP, MMP, DJ) – legend change of DJ, 12/10, folded; DJ added to the TAG.
- Ch2 (YP, DJ, DB, MMP) – changes of DB, 12/02, folded (c^2; H-infinity controller with 'heavy');
  model comments corrected to c^2 (help 2 lines, step comment 1 line).
- Ch3 – 10 of its 52 lines of 2025 code left (19%): treated as new, as on 11/21; the single note of DJ,
  11/28, removed.
- Ch4 (DJ, MMP), Ch7 (DB, MMP, DJ) – notes of DJ re-dated. Ch5 (DB, MMP, DJ) – note of DJ, 10 lines,
  condensed to 9, re-dated. Ch6 (YP, VJ, DJ, MMP) – "lpiscript_sop computes the controller" dropped.

## Candidates (not fixed; read, not run)

1. PIESIM.m help lists uinput.ic sub-fields ic.pde/ic.pie/ic.ode; the code reads one list uinput.ic
   (ODE states first). Open since 11/21 (text of YP).
2. Ch2 comment "the L2-gain bound has significantly lowered (from 5.2 to 0.78)": the controller now runs
   with 'heavy' settings (DB, 12/02); the quoted values may no longer hold.
3. DEMO5 popts.sep = 0 (2025: sep = 1) – open since 11/21.
4. `sopvar_demos/heatNd_apply.m` is a quadrature helper, not standard usage (maintainer rule 10/21:
   demos show standard usage).
5. DEMO11, DEMO15: c names both the constant and a domain bound (c = 0); prose of DB, AT, left.

## Questions for the maintainer

1. Rename artifacts: since 11/28 restored the 2025 names, 22 (was) lines hold the same code as the
   live line under them (DDE 4, DDF 3, PDE 7, DEMO7 3, GettingStarted 1, Ch2 3, Ch6 1), and 18 markers
   sit on lines equal to their 2025 text (DEMO1 1, DEMO2 1, DEMO3 1, DEMO4 1, DEMO5 4, DEMO6 4, DEMO8 4,
   DEMO9 2). Kept and retagged as the brief says; drop them, as the 11/21 pass dropped the marker of
   `DDE_minimal_rep=1;`? Groups b–e likely hold the same pattern.
2. Ch3 is listed as 2025 but falls under the 25% rule; treated as new – confirm.
