# Rename notes removed – 11/29/2026

Maintainer, 11/29/2026: "also, remove comments concerning the copvar name change and _sop suffix
change."

## Removed

104 files, comment lines only (245 removed, 14 added). Commit 362889aa (on de9464bf), pushed 11/29/2026 (origin/ndopvar de9464bf..362889aa). With comment lines stripped, every one of
the 104 files equals HEAD (de9464bf); no block-comment delimiter was removed.

- 100 header-log entries, 2 lines each, matched exactly by `rm_entries.pl` (`apply.log`, file list
  `files_all.txt`):
  - 71 × "MMP, 11/28/2026: _sop dropped from the names of the executives, LPI and settings
    functions (2025 names where they exist); names only."
  - 29 × "MMP, 11/27/2026: copvar, cdopvar renamed opvar, dopvar, with the functions of the rename
    table; names only."
- 4 entries "MMP, 09/25/2026: Renamed the container classes mopvar -> copvar ... Mechanical
  rename, no functional change" (Test_opvar, Test_dopvar, rand_opvar, rand_dopvar).
- 4 entries of 11/26/2026 written for the rename ("so that it does not describe the container
  once cdopvar is renamed dopvar (comment-only)" and similar): pielr_evaldp, set2d_deg
  (lowrank_2d_stability), piess, bl_sop (testing_codes, cuadmm).

## Reworded

The clause on the rename dropped, the technical content kept: transl_mod (PIESIM),
pielr_evalop, pielr_maxop, pielr_norm_pie (lowrank_2d_stability), test_heatNd_pie, p0_f2
(baseline 2026-11-02_opvar_phase0), test_high_dim_pde. Since the 11/27 rename, the sentences in
pielr_maxop, pielr_norm_pie and p0_f2 read "once opvar is renamed opvar".

## Kept

- Entries of other changes that use copvar or X_sop as the name current at their date (e.g.
  "DJ, 10/29/2026: ... copvar operators", the 11/21/2026 DEMO entries naming lpi_ineq_sop).
- 11/26/2026 comment-pass entries that do not mention the rename (e.g. "help (5) reads 'a 2025
  dopvar' (comment-only)").
- (was) lines, e.g. `isa(P,'copvar')` in test_high_dim_pde.
- The functional code of the renames (the call2025 errors, the executives/retired_2025 stubs)
  and their "Initial coding" lines; `cleaning/`, `orphaned_file/`.

No header-log line records the removal, since it would restore a rename note; the commit message
does.
