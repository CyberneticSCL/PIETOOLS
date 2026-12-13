# Group c – sopvar, 106 files (all new) – ledger, 12/11/2026

Checkout at b21a58ee. All 106 files were clean (`git diff --quiet`) at the start and again right before
each edit: none deferred. 15 files edited, 91 left unchanged. Comments only; no code, line ending or
final-newline change; nothing staged or committed.

## Edited files

| File | What was done |
|---|---|
| `sopvar/@opvar/inv.m` (MMP; DB changes 12/09) | Developer notes out: the log entry `DB 12/09/2026` (4 lines) and the tag `(DB, 12/09/2026)` in 4 comments. Comments corrected to the code: INPUT P – in one variable a separable P may have any R^k and L2[s] spaces; header of `inv_sep` – any number of spatial variables (it also serves the one-variable separable case and the case without variables), and the info field `exact` listed. |
| `sopvar/@sopvar/eq.m` (AT) | Log entry `AT, 11/25/2026` out; its fact restated in OUTPUT: false also when the spatial variables or domains differ. Reference "as in 'canonical_var_order'" out of a step comment. |
| `sopvar/@sopvar/size.m` (AT) | Log entry `AT, 11/25/2026` out; its facts restated in INPUT (any DIM other than 1, 2 or both is an error) and OUTPUT (with DIM and one output, one vector). |
| `sopvar/@sdopvar/clean_op.m` (DJ) | Reference to an external document ("sopvar.pdf Sec. 8") out of a step comment. |
| `sopvar/@sopvar/scale_op.m` (DJ) | References to `get_var_map` out of the header (3) and a step comment (1); OUTPUT var_map described by its own fields, which the header already lists. |
| `sopvar/@opvar/scale_op.m` (DJ) | References to `get_var_map` and to the `'sopvar'` method out; INPUT vars, dom_new and OUTPUT var_map described as data objects; the rescaling of each block stated as the formula; 2 step comments added. |
| `sopvar/misc/get_var_map.m` (DJ) | "the inputs of the scale_op methods" replaced by what the inputs do; 8 step comments break the three runs of 20, 25 and 21 uncommented code lines and two runs of 16 and 19. |
| `sopvar/@opvar/opvar.m`, `sopvar/@dopvar/dopvar.m` | Two-argument constructor: "used by the class methods" replaced by what 'meta' is; method `metadata`: INPUT and OUTPUT lines. |
| `sopvar/@opvar`, `@dopvar`, `@sopvar`, `@sdopvar` `/numArgumentsFromSubscript.m` (4) | Class of ctx in the header set to `matlab.mixin.util.IndexingContext`, the enumeration the code compares with since 155333b9 (the header said `matlab.indexing.IndexingContext`). |
| `sopvar/constructors/mat2opvar.m` | See also: the self-reference MAT2OPVAR out (left by the rename of the function to that name). |
| `sopvar/misc/conventions/check_reserved_names.m` | OUTPUT entry added (no output; errors on the first reserved name). |

## Unchanged files (91)

Every file scanned for dated entries, column-77 markers, (was) lines, BEGIN/END markers, commented-out
code, references (cleaning/, documents, tests, sessions), function and local-function headers (INPUT,
OUTPUT), license, support and Initial coding lines, and runs of uncommented code; the changes since
2d9bc49f read in full (copvar -> opvar and cdopvar -> dopvar substitutions, the Phase 0 wording "2025
'opvar'" / "1-D field layout", the IndexingContext code change, the legacy-call check of mat2opvar, the
zero-parameter expansion of apply_sopvar, the new otimes methods). Nothing to change.

Kept by rule:
- Initial coding lines in other formats: `% DJ, mm/dd/2026: Initial coding;` (33 files),
  `% AT, 01/21/2026: Initial coding`, `% Initial AT 01/21/2026` (@sopvar/horzcat, vertcat),
  `% MP, 01/15/2026: Initial coding` (@opvar/opvar, verify), `% Initial coding SS; vectorization AT,
  09/08/2026` (local function lrmultiply of @sdopvar/mtimes).
- See also lines (decision of 11/20), also those naming functions absent from the toolbox: COPVAR2OPVAR
  (@opvar/inv), GETCONTROLLER_DIRECT_SOP (@sopvar/inv), POSSOPVAR (degbalance files).
- Literature citations: @opvar/inv.m – Peet, SIAM J. Control Optim. 2019, Theorem 9; Shivakumar, Das,
  Peet, arXiv 2208.13104, Lemma 18. @sopvar/inv.m – Shivakumar, Das, Peet, arXiv 2208.13104, Sec. VII,
  Lemma 16, Cor. 17.
- Notes on observed performance in headers (@dopvar/dopvar, @opvar/opvar, @dopvar/mtimes, subsasgn):
  release rule 6 allows them.
- Local headers in prose without INPUT/OUTPUT labels that state every input and output: `get.kernels`
  (@sdopvar/sdopvar.m, SS file), `getdef` (degbalance_core.m).
- Runs of 15 to 19 uncommented lines (runs.awk, N = 15; about 45, single loops or checks): left.

## Deferred

None.

## Candidate bugs (not fixed; by reading, not run)

1. `@opvar/inv.m` (DB, 12/09): with `opts.inv1d = 'auto'`, the default, a one-variable P whose L2 block
   has R1 = R2 – a pure multiplier included – goes to `inv_sep`, which needs a nonzero multiplier on
   every diagonal block. A P with a zero R^k -> R^k block (Pm = []), which the Gohberg-Krein path inverts
   with T = -Q1 Rh Q2 as the NOTES state, then stops with `opvar:inv:multiplier`. Possible fix: fall back
   to Gohberg-Krein when a diagonal multiplier is missing, or test for it in `is_sep1d`.
2. `@sopvar/eq.m` (AT): each false result for different dimensions, spatial variables or domains prints a
   line (disp), once per call in a comparison loop. Behaviour, not an error.

## Questions for the maintainer

1. The field-layout methods of @opvar and @dopvar (getfield_/setfield_/is_opvar1d/2d, subsref,
   subsasgn) describe the layout as that of "the 2025 'opvar' / 'dopvar' class" (Phase 0 wording, 11/27).
   Kept, since they name the legacy interface these methods serve. Reword to "the 1-D / 2-D field layout"
   throughout?
2. See also entries naming functions absent from the toolbox (COPVAR2OPVAR, GETCONTROLLER_DIRECT_SOP,
   POSSOPVAR): drop them?
3. The NOTES of `@opvar/inv.m` on a zero Pm describe the Gohberg-Krein path only; adjust with the fix of
   candidate 1.

## Checks

- `codeident.sh`: OK 15 of 15 edited files (106 of 106 on the list).
- `runs.awk` (N = 20): 0 runs over the 106 files (before: 3, all in get_var_map.m).
- `cpass.pl check`: not applicable (no 2025 file in the group).
- Line endings: 13 files w/crlf, 2 w/lf, as before (CR count equal to LF count in every CRLF file; final
  newline states kept, eq.m without one as before); `git diff --numstat` equals `git diff -w --numstat`
  for all 15 files.
- MATLAB parse check (`syntax_check.m`, R2025b): 15 files, 0 with parse problems.
