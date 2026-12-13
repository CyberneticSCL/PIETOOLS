# Ledger – group e (parser, converters, GUI), release comment pass 12/11/2026

List `lists/group_e.tsv`: 57 files (18 new, 39 2025); no GUI file changed since 2d9bc49f. All 57 were
clean before editing (`git status --porcelain` empty). Edited 43, checked without edit 14, deferred 0.

## Checks

- codeident.sh: OK 43 of 43 edited files (57 of 57 over the list).
- runs.awk (N = 20): 0 runs over the 57 files (10 runs of 20–38 lines in 4 files before the pass).
- cpass.pl check: PASS on the 34 files of status 2025 that keep a note (5 treated as new have none).
- Line endings w/crlf kept; final byte as at HEAD (21 files without a final newline unchanged).
  Whitespace-only line changes only where intended: one marker moved from column 76 to 77 in
  convert_PIETOOLS_DDF.m and the three legacy converters (shifted by the rename of 11/27), three
  markers set one space after code longer than 76 characters in convert_PIETOOLS_PDE.m.
- MATLAB parse check (syntax_check.m, R2025b, `-sd` scratch): 43 files, 0 parse problems (rerun after
  the last edit).

cpass.pl ran from a copy in the scratch folder `rcp1211_e/`, with a census of this group (2025 paths:
the parser classes were in converters/ in 2025). Initials from `git log --follow -M` per commit, `-w`
numstat (the move a222bbc7 of 11/16 is 0/0 and does not count; commits of YP 98d89c7c duplicate DJ
content). Status asnew: under 25% of the 2025 code lines kept (measure of the 11/21 census).

## Edited files – status new (developer notes removed; Initial coding kept)

- `converters/convert_PIETOOLS_BVP.m` – log entry DJ 11/23 and its marker removed (the fact is in the
  step comment above the error); step comments in two runs (29, 32 lines).
- `converters/internal/BVP/lift_BVP_sources.m` – NOTES: the pointer to compose_Tmaps replaced by "the
  composition of the 1D solutions".
- `converters/operator_converters/rescalePIE.m` – status 2025 (basename of the 2025 PIESIM
  rescalePIE.m, YP), but a new implementation by DJ of 12/10 with none of the 2025 code (21% by the
  census measure, only end/if lines): treated as new; no notes besides Initial coding; pointers to
  get_var_map removed (description, INPUT, OUTPUT, local map_op INPUT); step comments in two runs
  (20, 21).
- `parser/@npie_struct/display.m` – log entry DJ 11/20 (renamed pie2pde fields) and its marker removed.
- `parser/@npie_struct/initialize.m` – log entries DJ 11/20, 12/05 and five markers removed (NOTES state
  both facts); a step comment where the removed markers left a run of 19.
- `parser/@pde_struct/get_op.m` – step comments in four runs (24, 25, 21, 38).
- `parser/@pde_struct/isequal.m` – two step comments.
- `parser/@pde_struct/private/mtimes_opvar.m` – three step comments (runs 21, 24).
- `parser/@pde_struct/private/squash_eqs.m` – log entry DJ 11/24 removed (the nonlinear case is in
  NOTES).
- `parser/internal/terms2pde_struct.m` – status 2025, asnew (2 of 86 code lines left): log entries MMP
  11/19 and DJ 11/25 removed; "the retired 'opvar' class" in the description reads "the 'opvar' class
  of PIETOOLS 2025" (since 11/27, 'opvar' names the live class).
- `parser/@pie_struct/display.m` – status 2025, asnew (18%): every note removed (2025 entry DJ
  06/25/2025 and 8 entries since), 3 markers removed; the help states the behaviour.
- `parser/@pie_struct/initialize.m` – status 2025, asnew (23%): every note removed (2025 entries DJ
  11/01/2022, 12/07/2024 and 7 since), 6 markers removed.

## Edited files – status 2025 (single note; markers retagged at column 77 by cpass.pl apply)

Common to the parser files: the line `MMP, 11/19/2026: Release comment pass (comment-only).` and every
entry since 2025 folded into the note; rename-only content left out.

- `converters/initialize_PIETOOLS_DDE.m` – entry MMP 11/24 folded; its two-line step comment reworded in
  the present tense; INPUT tau states K >= 1; 6 markers retagged, 1 (was) kept; the 2025 comment
  "Dumping the data structure to the workspace, because we are bad (lazy) coders." reads "Copy each
  field of DDE to a variable of the same name".
- `converters/convert_PIETOOLS_DDF.m`, `converters/legacy/convert_PIETOOLS_DDE2PIE_legacy.m`,
  `converters/legacy/convert_PIETOOLS_PDE_batch.m`, `converters/legacy/convert_PIETOOLS_PDE_terms_legacy.m`
  – one marker each from column 76 to 77; notes of 11/21 unchanged (no entry since).
- `converters/convert_PIETOOLS_PDE.m` – note written by DJ on 12/10 kept; three marker spacings.
- `parser/@pde_struct/diff.m` – 23 markers retagged, 1 (was) kept; "(the former local POLYDIFF)" removed
  from the step comment of the inlined loop.
- `parser/@pde_struct/display.m` – 2 retagged; support line added (missing).
- `parser/@pde_struct/display_PDE_crude.m` – 8 retagged.
- `parser/@pde_struct/eq.m` – 4 retagged (one carried the 2024 tag on a line changed in 2026).
- `parser/@pde_struct/expand_delays.m` – 10 retagged.
- `parser/@pde_struct/initialize.m` – 11 retagged (two carried DJ 01/15/2025 notes on lines re-indented
  in 2026); the body note "DB 11/07/2026: equations 0=E(s) ..." without its date prefix; the marker note
  "summarized apart from the outputs" moved to a step comment; local function
  extract_static_constraints: entries DB 11/07 and 11/08 replaced by `% Initial coding DB - 11/07/2026`
  (the skip rule is stated in its body).
- `parser/@pde_struct/int.m` – 20 retagged.
- `parser/@pde_struct/minus.m` – 1 retagged; INPUT of PDE_2 states the case terms minus equations.
- `parser/@pde_struct/mtimes.m` – 8 retagged (entry "DJ, 02/17/2025" is a 2026 entry, not in the 2025
  release).
- `parser/@pde_struct/pde_struct.m` – 1 retagged; "(DB 11/07/2026)" removed from the comment of
  constraint_ID.
- `parser/@pde_struct/plus.m` – 2; `reorder_comps.m` – 3; `subs.m` – 6; `subsref.m` – 5; `uminus.m` – 1.
- `parser/@pie_struct/ctranspose.m` – 0 markers; `eq.m` – 2; `expand_tderivatives.m` – 2; `horzcat.m` –
  4; `vertcat.m` – 4.
- `parser/@pie_struct/pie_struct.m` – 4 retagged; "The operator F for 1D periodic BCs is no longer a
  field, but part of pde2pie.x.C" reads "... is part of pde2pie.x.C" (the field existed only between
  10/27 and 10/29). The removed entry DB 10/27 cited [Jagt, 2025] for the F field, which no longer
  exists; the citation left with it.
- `parser/internal/display_PDE.m` – 8 retagged; body note "DB 11/07/2026: static constraints ..." without
  its date prefix; the "Deleted:" comment for the 2025 line kept (retagged).
- `parser/pde_var.m` – 2 retagged.
- `parser/pielft.m` – 9 retagged, 2 (was) dropped (PIE_vars.dom/vars, development code; 2025 had
  PIE1.dom/vars); local function same_space: entry DJ 10/29 replaced by `% Initial coding DJ -
  10/29/2026`. The markers "(was Cyop1)" etc. became the tag; the note records the fix.
- `parser/piess.m` – 19 retagged, 13 (was) kept; the comment on the removed branch reads "The operators,
  and which of them are 'opvar' objects"; BEGIN/END lines in the form `% TAG: BEGIN <what>`, the
  deletion note without its date range.

Notes verbatim:

- initialize_PIETOOLS_DDE.m: MMP, 12/11/2026: the number of disturbances nw is also read off B1di; an
  empty tau is an error with a message; help and comments revised.
- @pde_struct/diff.m: DJ, MMP, 12/11/2026: support for nonlinear terms; terms evaluated at a position or
  integrated are differentiated (partial integrals with the Leibniz rule), and coefficients of inputs;
  the vars of the result fixed; the local function polydiff inlined; help and comments revised.
- @pde_struct/display.m: MMP, DJ, 12/11/2026: name defaults to the name of the input variable and names
  it in the hint on extracting coefficients C_ij, also in the crude display; help and comments revised.
- @pde_struct/display_PDE_crude.m: DJ, MMP, 12/11/2026: optional input name, used in the hint
  name.C{i,j} or name.C{i,j,k} on extracting coefficients, given for coefficients in any term or factor
  (C_ij, or C_ijk for factor k of a product); the time derivative is displayed as d_t unless
  'use_unicode'; help and comments revised.
- @pde_struct/eq.m: DJ, MMP, 12/11/2026: support for nonlinear terms; equations without terms (e.g.
  0*x(0)==0) are removed as 0==0; the error for mismatched variables names them, the error for
  mismatched rows states that equations for single components are not supported; the local function
  squash_eqs removed (now a private function, which also squashes nonlinear terms); help and comments
  revised.
- @pde_struct/expand_delays.m: DJ, MMP, 12/11/2026: delays supported in nonlinear PDEs, in linear terms
  and in factors of nonlinear terms; the evaluation positions in del_state_tab are -1 (lower boundary),
  0 (interior) and 1 (upper boundary), not 0, 1, 2; a term of a single factor is replaced as a whole
  (delayed inputs fixed); integrals of a delayed object are mapped to the variables of the new state,
  also at a boundary; the comments write v(t+s), not v(t-s); help and comments revised.
- @pde_struct/initialize.m: DJ, DB, MMP, 12/11/2026: support for nonlinear terms; states without an
  equation get tdiff=nan, so that boundary value problems can be represented; equations 0=E(s) on the
  whole domain are static constraints, stored as outputs z listed in PDE.constraint_ID (new local
  function extract_static_constraints); a dummy variable of an integral of an input is accepted; an
  error for a PDE without states; fixed: a state listing all spatial variables in another order; help
  and comments revised.
- @pde_struct/int.m: DJ, MMP, 12/11/2026: integration of nonlinear terms is an error; full integrals
  also use a dummy variable, so that C is the kernel; vars updated for the variables of integration and
  the limits; domains [a,s,b] (n x 3, or cell) keep s in vars; a partial integral can be integrated over
  its variable limit, and limits may be reversed, one variable at a time; help and comments revised.
- @pde_struct/minus.m: MMP, DJ, 12/11/2026: free terms T minus equations L==R give L==R+T; help and
  comments revised.
- @pde_struct/mtimes.m: DJ, MMP, 12/11/2026: multiplication of PDE terms (products of states); a PI
  operator C is an 'opvar' (container of 'sopvar' blocks) or 'sopvar' object; matrix coefficients of
  nonlinear terms, a non-square matrix such as [1;0] split over its columns; x*c for scalar c; help and
  comments revised.
- @pde_struct/pde_struct.m: DJ, DB, MMP, 12/11/2026: properties is_nonlinear and constraint_ID (the IDs
  of the outputs that are static constraints); a field tau of a struct input is copied to tau, not to
  dom; InferiorClasses include 'sopvar' (for C*PDE), not 'opvar2d'; help and comments revised.
- @pde_struct/plus.m: MMP, DJ, 12/11/2026: free terms plus an equation give the sum; rows of terms of
  different sizes but equal total size, also with a row of zeros, are added as single vector-valued
  rows; help and comments revised.
- @pde_struct/reorder_comps.m: DJ, MMP, 12/11/2026: nonlinear terms supported, their factors reordered
  too; PDE.constraint_ID updated to the new IDs of the outputs; help and comments revised.
- @pde_struct/subs.m: DJ, MMP, 12/11/2026: substitution in nonlinear terms; substituted variables
  replaced in vars; the check of the limits fixed; time advances rejected; a term whose integral gets
  equal limits removed; help and comments revised.
- @pde_struct/subsref.m: DJ, MMP, 12/11/2026: PDE variables and terms are evaluated as
  x(t-1,s1_dum,s2) (new local function eval_pde); numeric x(idx) on a PDE variable returns the
  components I(idx,:)*x, not the term idx; coefficients of factor k of a nonlinear term are extracted
  as PDE.C{i,j,k}; tdiff=nan (a state without an equation) is not copied to an extracted term; help and
  comments revised.
- @pde_struct/uminus.m: DJ, MMP, 12/11/2026: nonlinear terms supported; only free terms are negated, an
  equation is returned unchanged; help and comments revised.
- @pie_struct/ctranspose.m: DJ, MMP, 12/11/2026: for the 'pie_struct' with operators Bw, Cz, Dzw (were
  B1, C1, D11) as 'opvar' objects (containers of 'sopvar' blocks), and the function spaces of w and z
  exchanged; a PIE with an algebraic constraint is an error; help and comments revised.
- @pie_struct/eq.m: DJ, MMP, 12/11/2026: compares the operators T, Tw, Tu, A, Bw, Bu, Cz, Cy, Dzw, Dzu,
  Dyw, Dyu, K, Kw, Ku (were B1, ..., D22) and the spatial variables and domains, in any order;
  operators of different types or spaces are not equal (no error); help and comments revised.
- @pie_struct/expand_tderivatives.m: DJ, MMP, 12/11/2026: rewritten for the 'pie_struct' with 'opvar'
  operators, any number of spatial variables and a constraint K*x=0; pie2pde.X and pie2pde.T are
  adjusted so that they still give the PDE state; a map pde2pie.x.C with off-diagonal blocks is an
  error; help and comments revised.
- @pie_struct/horzcat.m, vertcat.m: DJ, MMP, 12/11/2026: for the 'pie_struct' with 'opvar' operators,
  function spaces and algebraic constraints K, Kw, Ku; the spatial variables and domain of the PIEs are
  kept; help and comments revised.
- @pie_struct/pie_struct.m: DB, DJ, MMP, 12/11/2026: new format with fields for the function spaces
  (space, space_pde), the maps between PDE and PIE (pie2pde with X, T, Tw, Tu, W, U, Y, Z, and
  pde2pie), the operators Bw, ..., Dyu (B1, ..., D22 kept as hidden aliases) and the algebraic
  constraint K, Kw, Ku; an 'npie_struct' input is converted; 'opvar2d' removed from InferiorClasses;
  help and comments revised.
- internal/display_PDE.m: DJ, DB, MMP, 12/11/2026: nonlinear terms displayed; static constraints 0=E(s)
  displayed as equations, not as outputs or boundary conditions; no d/dt x = 0 for states without an
  equation; the dummy variable of integration is gamma (was phi); the time derivative is displayed as
  d_t unless 'use_unicode'; coefficients C_ij (C_ijk for factor k of a product), with a hint
  name.C{i,j} or name.C{i,j,k} on extracting them; help and comments revised.
- pde_var.m: MMP, DJ, 12/11/2026: several outputs, [x1,...,xm] = pde_var(...), declare separate
  variables (OPTION 3); the time variable t is rejected as a spatial variable; help and comments
  revised.
- pielft.m: DJ, MMP, 12/11/2026: for the 'pie_struct' with 'opvar' operators and function spaces (new
  local function same_space compares the spaces, also of a PIE without spatial variables with one
  with); a PIE with an algebraic constraint is an error; fixed: the operators of PIE2 when its regulated
  output is the interconnection signal (those of PIE1 were used); help and comments revised.
- piess.m: DJ, MMP, 12/11/2026: builds the 'pie_struct' from 'opvar' operators (containers of 'sopvar'
  blocks), passing the variables of all operators to the PIE; 'opvar2d' operators are not accepted, and
  the error messages ask for 'opvar' operators; help and comments revised.

(Each note begins `% TAG: Changes since PIETOOLS 2025:`; the prefix is left out above.)

## Checked, not edited (14)

- `converters/convert_PIETOOLS_DDE.m`, `converters/convert_PIETOOLS_NDS.m` (2025) – since 11/21 only
  'copvar' -> 'opvar' in the help; notes of 11/21 stand; PASS.
- `parser/@pde_struct/convert.m` (2025) – note written by DJ on 12/10; PASS.
- `parser/@pde_struct/end.m` – status 2025 through the rename pairing with parser/legacy/@terms/isequal.m,
  but a new method by DJ of 11/24 sharing no code with it: treated as new; no developer notes.
- New files without notes since 11/21 (renames, DJ code and help only): `compose_Tmaps.m`,
  `compute_Tmap_1D.m`, `eliminate_BVP_sources.m`, `split_BVPs.m`, `convert_PDE_term.m`,
  `npie2pie_struct.m`, `pie2npie_struct.m`, `pie2piesim.m`, `@npie_struct/eq.m`, `@pde_struct/times.m`.

## Deferred

None.

## Candidate issues (not fixed)

1. `converters/initialize_PIETOOLS_DDE.m:61` – error text "Ooops, you forgot to define the delays in
   tau. Otherwise, what is the point? Go use an ODE solver." (2025 string).
2. `parser/@pde_struct/expand_delays.m` – NOTES (2025) state that no BCs are enforced on the new delay
   states, while the description adds the BC x_n(t,0,r2) = (d/dr)^D v(t,r1=a,r2); presumably BCs along
   the other variables are meant.
3. `parser/@pde_struct/convert.m` – the tag of the note by DJ (12/10) names DB; `git log --follow`
   shows no commit of DB to the file since 2025 (the DB entry of 12/22/24 is a 2025 note).

## Questions for the maintainer

1. `convert_PIETOOLS_PDE.m` keeps 11% of its 2025 code (asnew by the 11/21 rule; open question 1 of
   11/21). DJ wrote its single note on 12/10 (also convert.m): kept, with date 12/10/2026. Treat as
   new instead?
2. The notes of 11/21 in convert_PIETOOLS_DDF.m and the three legacy converters read "'copvar'
   containers of 'sopvar' blocks, not 'opvar' objects" (names current at their date, decision of
   11/29); after the rename the sentence reads as a contradiction. Reword?
3. Initial coding lines "DJ (CC), 11/02/2026" in compose_Tmaps.m, eliminate_BVP_sources.m, split_BVPs.m
   keep "(CC)"; DJ dropped it in lift_BVP_sources.m on 11/23. Keep or drop?
4. Local functions added since 2025 in 2025 files keep an Initial coding line (extract_static_constraints,
   same_space; as weightPIE in PIESIM.m). Remove them instead?
5. rescalePIE.m: the 2025 function of YP (PIESIM) is replaced by the implementation of DJ, whose header
   names DJ only (Initial coding 12/10/2026). Name the 2025 authors?
6. `@pie_struct/display.m` (18%) and `initialize.m` (23%) lost their 2025 log entries as asnew files;
   piess.m (32%), pie_struct.m (39%) and ctranspose.m (36%) keep a single note.
