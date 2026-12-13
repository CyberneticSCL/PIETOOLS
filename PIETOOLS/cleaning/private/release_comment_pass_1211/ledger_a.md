# Ledger – group a (PIESOS, 220 files, all new), 12/11/2026

List: `lists/group_a.tsv`. All 220 files are new (no developer notes allowed). Every file was clean in git
(`git diff --quiet`) right before its first edit; no other session touched PIESOS during the pass.

## Method

- Scope of the review: the comment text added since 2d9bc49f (the files were passed on 11/19–20), read in
  full for the new files (DEMO4, DEMO5, check_opts, get_ineq_opts, size_dims, the four scale_op, the int
  methods, split_row_blocks, @polyopvar/transpose) and for monopmat, piesos_quadopvar, piesos_quadvar,
  piesos_lpivar, piesos_ineq, the three executives and PIESOS_settings; scanned (dated lines, markers,
  (was) lines, pointers, test numerics, history words, possessives) for the rest; every function header
  checked for INPUT/OUTPUT; `runs.awk` (N = 20, and N = 15 by judgment).
- Pointer policy in other authors' text (rule 6): removed "see X", "as in X", "as output by X", "as
  described in X", "(dmonomials with 'full')" and the like, restating the meaning where the pointer
  carried it; kept names of functions the code itself calls ("using piesos_ineq", "passed to monopmat as
  OPTS", "Defaults to PIESOS_settings()"), references within the same file (local functions, NOTES), and
  the "See also"-type line "The inverse conversion is opvar2tensopmat." (tensopmat2opvar.m).

## Edited files (40; DJ's files unless noted)

Developer notes (the only three left in group a):
- innerprod.m, monopmat.m, polyopvar/@tensopmat/otimes.m – dated log entry after the Initial coding line
  removed; its fact is already stated in the header (innerprod, monopmat) or a step comment (otimes).

Runs of 20 or more uncommented lines (12 in 9 files, all broken by step comments):
- executives/PIESOS_stability_local.m (CR, DJ) – multiplier options and declaration of p_k; also "as
  output by PIESOS_settings" and "as piesos_ineq does" pointers removed.
- internal/get_ineq_opts.m – 3 runs (group exponents, delta/no-delta branches, psatz order and primary
  degree); 3 more step comments (15–16 line runs); pointers to piesos_sosvar, piesos_ineq, clean_poly,
  monopmat, piesos_quadopvar, dmonomials, constant2polyopvar replaced by what they meant; trailing
  comment "as before: multiplier" (history wording) replaced by "boundary evaluation: multiplier term".
- monopmat.m – 2 runs (opts.out, opts.exclude) and a 16-line run in basis_factors; "(see `dmonomials`)",
  "(as in `apply_op`)" removed.
- piesos_lpivar.m – run (degs.out per entry, block rows); 16-line run; 3 monopmat pointers removed.
- piesos_quadvar.m – run (otype per entry), 3 step comments for 15–16 line runs; 6 header and 3 body
  pointers removed; intmat presets 'full', 'steps', 'all' now described in place.
- polyopvar/@intop/apply_op.m, @polyopvar/get_display.m, @tensopmat/initialize.m, @tensopvar/plus.m – step
  comments only.

Pointers (rule 6) and step comments for new 15–19 line runs:
- piesos_quadopvar.m – 5 monopmat pointers; "defaults of monopmat" trailing comment; step comments in the
  basis check and region_psatz.
- piesos_ineq.m – piesos_quadopvar, piesos_sosvar, monopmat pointers; step comment named "sos_ineq"
  corrected to sosineq (the function called).
- piesos_LF.m, piesos_sosvar.m, piesos_poslpivar.m, piesos_polyvar.m, dmonomials.m – "as in"/"see"
  pointers to piesos_quadopvar, piesos_quadvar, monopmat, piesos_intopvar removed (meanings restated).
- executives/PIESOS_settings.m – "passed to piesos_quadopvar as opts.*", "opts.* of piesos_ineq" replaced
  by the formats and the meaning of the intmat presets.
- executives/PIESOS_stability_global.m, executives/PIESOS_sublevel.m – "as output by PIESOS_settings",
  "as described in PIESOS_settings", "as piesos_ineq does" replaced by the fields used.
- internal/check_opts.m – the default field list stated instead of naming the PIESOS functions; step
  comment.
- polyopvar/@intop|@polyopvar|@tensopmat|@tensopvar/scale_op.m – "(get_var_map)", "INPUT (... as the
  inputs SEL, DOM_NEW, VAR_MAP_IN of get_var_map, and as for SCALE_OP of 'sopvar')" and "struct as
  returned by get_var_map" replaced by the fields of VAR_MAP.
- polyopvar/@polyopvar/int.m – "See @tensopmat/int" replaced by what is integrated; a stray sentence
  fragment in NOTES ("for x0 in R, and the integral of a functional is (b-a) times it.") rewritten as the
  rule the code applies (a row-block constant in a variable is multiplied by b-a).
- polyopvar/@intop/int.m, @tensopmat/int.m, @tensopvar/int.m, @tensopmat/split_row_blocks.m – step
  comments for 15–17 line runs of new code.
- polyopvar/@polyopvar/subs.m, @tensopmat/mtimes.m, @tensopmat/times.m – "(see constant2polyopvar)",
  "as in constant2polyopvar", "('polyopvar' also refuses it ...)" removed.
- polyopvar/pdevar2polyopvar.m – "passed with the PIE to e.g. Liediff or piesos_LF" generalized.
- demos_and_examples/PIESOS_DEMO2..5 – INPUTS (none) / OUTPUTS (workspace) blocks (see question 1);
  removed 12/12/2026 before the commit, files equal to HEAD.
- demos_and_examples/examples_PDE_library_PIESOS.m – stray fragment line "% ||z_{s}||^2 + ||y||^2." in
  example 13 removed (see question 2).

## Reviewed, not edited (180)

Compliant: license block, contact and Initial coding lines, no dated entry, marker or (was) line, every
function with INPUT/OUTPUT, no run of 20 or more lines, no pointer or test numerics in the new text.

## Deferred

None.

## Candidate bugs (not fixed)

- None found in the code read. The 11/19–20 candidates re-checked are resolved in the current code
  (DMB "Def. 4" message, kernel_degree GPL version, quadPoly horzcat/vertcat undefined X, quadPoly dead
  presorted branch, @intop/isvalid safe_vars, quadPoly/subs size check, filter_Pcell numeric entries,
  subsasgn_1.m removed).

## Questions for the maintainer

1. DEMO2 and DEMO3 lost their INPUT/OUTPUT blocks in DJ's commit 146cbb70 (11/24); DEMO1 kept them.
   Restored in DEMO2/3 and added to DEMO4/5 (release rule 1: scripts carry INPUT/OUTPUT). Keep?
   Resolved 12/12/2026: not kept – Declan: the PIESOS demos need no INPUT/OUTPUT blocks. DEMO1 keeps
   its pre-existing block.
2. examples_PDE_library_PIESOS.m, example 13 (DJ, 11/22): "solutions with energy below 0.66 remain in the
   ball. Simulation finds a diverging solution at 1.35." are test and simulation results in an example
   comment; kept as other-author text. Remove?
3. PIESOS_settings.m and the executives name the PIESOS executives and piesos_ineq/piesos_sosvar/piesos_eq
   (kept, as in the 11/20 version); confirm.

## Checks (40 edited files)

- codeident.sh: OK 40, DIFF 0, NEW 0.
- runs.awk N = 20: 0 runs over all 220 files (12 before the pass).
- cpass.pl: not applicable (no 2025 file in group a).
- Line endings: 220 files w/crlf, final bytes unchanged, no whitespace-only change (numstat = numstat -w).
- MATLAB parse check (syntax_check.m, R2025b): 40 files, 0 with parse problems.
