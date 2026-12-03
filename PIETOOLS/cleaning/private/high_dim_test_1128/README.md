# test_high_dim_pde at origin/ndopvar – 11/28/2026

Maintainer, 11/28/2026: "Yes, run it" – run the new test
`testing_codes/private/converters/tests/high_dim/test_high_dim_pde.m` (DJ, 11/25/2026; commit
163735b5 of 11/28/2026) on an export of origin, to confirm the class check of the helper `apply_cop`.

## Finding

`check_pie` applies every PIE operator through the local function `apply_cop`, which treats an
operator as absent unless `isa(P,'copvar')` (line 296). The class `copvar` has been `opvar` since
d6599fe8 (11/27/2026), so at origin/ndopvar `apply_cop` returns zero blocks for every operator – an
empty cell where it is called without `M` (lines 205, 278).

## Method

- Export of origin/ndopvar at a760b8c4 (`git archive` without `cleaning/`, `orphaned_file/`) at
  `C:/wt1128d`; a760b8c4 changes PIESOS only, so the test is that of 163735b5.
- `hd_run.m`: path reset, `pietools_path_update` of the export, no path entry in the checkout,
  `opvar`, `polynomial`, `pde_struct`, `apply_sopvar` resolved in the export. MATLAB starts in a
  scratch folder (`-sd`): started in the checkout, a first attempt stopped at this check, since the
  current folder put `pietools_path_update.m` of the checkout ahead of the export.
- The default call `test_high_dim_pde` (the 18 systems in 4 spatial variables, `nrep` = 1), twice:
  the file as committed, and a copy whose only change is `isa(P,'opvar')` on line 296
  (`corrected.diff`). The 5 systems in 5 variables were not run.

## Results

`run_committed.log`, `run_corrected.log`; the `results` structs in `res_committed.mat`,
`res_corrected.mat`.

| | As committed | Line 296 corrected |
|---|---|---|
| pass | 1 (D3_delay, conversion only) | 14 |
| rejected as required | 4 | 4 |
| FAIL | 13 | 0 |
| largest error of a check | 8.4 (BVP4, BC) | 2.9e-13 (D) |
| run time | 53.6 s | 127.0 s |

As committed:
- 11 systems are checked on random fundamental states (check B). Every operator applies as zero,
  so x = T xf + Tw wf + Tu uf is 0 and the check D (D^alpha x = xf) gives 1.0 on all 11. On 9 of
  them BC, A_rand and the output checks give 0: no input enters these systems, so the zero state
  meets the BCs and has a zero right-hand side – the checks pass vacuously. W4_inputs (BC 2.9,
  A_rand 1.0, Z_rand 1.0) and BVP4 (BC 8.4) have inputs in the BCs.
- P4_periodic and P4_periodic2, checked on states built to meet the BCs (check A), stop with
  "Index exceeds array bounds" at `check_pie` line 206: `apply_cop(Cm,v)`, called without `M`,
  returns an empty cell.

Corrected: every error at most 2.9e-13, against the tolerance 1e-9.

## Fix, 11/29/2026

Maintainer: "fix it", then "commit the fix when the test passes". Line 296 tests `isa(P,'opvar')`,
the old line kept commented out; the comment on line 293 and the header log updated. Commit
a0b8ced0 (on 671fa339), pushed 11/29/2026 on "Yes, push it" (origin/ndopvar 671fa339..a0b8ced0).

Test of the fixed file on the checkout, `test_high_dim_pde([4 5])` (`hd_run_checkout.m`: the
checkout alone on the path, its `.claude/`, `cleaning/` and `orphaned_file/` entries dropped):
23 systems, 18 pass, 5 rejected as required, 0 FAIL; largest error 2.9e-13; the three 5-D systems
with dynamics convert in 63–100 s; total 399.6 s (`run_checkout_45.log`, `res_checkout_45.mat`).
checkcode reports nothing for the committed or the fixed file.

## Report for Declan (draft of 11/28, before the fix; not sent)

> `test_high_dim_pde` (163735b5) fails at origin/ndopvar. The helper `apply_cop` treats an operator
> as absent unless `isa(P,'copvar')` (line 296); the class has been `opvar` since d6599fe8 (11/27).
> The default run (18 systems in 4-D) gives 1 pass, 4 rejected, 13 FAIL: D = 1.0 on the 11 systems
> checked on random states, and "Index exceeds array bounds" at `check_pie:206` on P4_periodic and
> P4_periodic2. With `isa(P,'opvar')` on line 296 – the only change – the same run gives 14 pass,
> 4 rejected, 0 FAIL, every error at most 2.9e-13. With every operator zero, BC, A_rand and the
> output checks still give 0 on 9 of the 11 systems, so D alone catches the fault there. The
> comment on line 293 also names 'copvar'.
