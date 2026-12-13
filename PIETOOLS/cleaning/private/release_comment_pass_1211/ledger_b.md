# Ledger, group b (PIETOOLS_examples) – release comment pass of 12/11/2026

List `lists/group_b.tsv`: 87 files, 32 new, 55 of the 2025 release. All 87 edited (comments only);
none deferred: `git diff --quiet` was clean for every file before its first edit. Nothing staged or
committed; no test or example run.

## Checks (all 87 files, final state)

- `codeident.sh`: OK 87 of 87 (code with comments removed identical to HEAD).
- `runs.awk -v N=20`: no run of 20 or more uncommented code lines (the 17-line run of
  `3D/PIETOOLS_PDE_Ex_3D_Damped_Wave_Eq.m` broken by a step comment; 15-19 runs left: DDE library 685-699,
  PDE library process_inputs, 18 lines).
- `cpass.pl check` (2025 files): PASS 55 of 55 – single note, every marker of a line changed since 2025
  carries its tag at column 77, every (was) line is 2025 code. Run from a private copy: the committed
  `comment_pass_1121/cpass.pl` reads its census from a scratch folder that no longer exists (copy pointed at
  `comment_pass_1121/census_2025_files.tsv`), and its `ekey` lost the date of every 2025 entry key (`s///r`
  on `$1` resets `$2`); with that fixed the check is stricter, not weaker.
- Line endings and final-newline state unchanged (79 w/crlf, 8 w/lf; CR/LF byte counts per file);
  `git diff --numstat` equals `git diff -w --numstat` (no whitespace-only change).
- MATLAB parse check (`syntax_check.m`, R2025b, batch): 87 files, 0 with parse problems.

## New files (32)

Release rule 1: every dated log entry after the `Initial coding` line, every column-77 marker, every
(was) line deleted (script, then read file by file); header, license, support and `Initial coding`
lines kept. Headers: model and reference only (maintainer rule of 12/02), checked; known-result lines
kept. Commented toggles `%evalin('base','stability_dual = 1;');` in the three DJ 3-D files kept
(template line of the library examples). Deleted log entries held only test history except the 12/03
mixed-form entries (fact restated, below).

| File (under PIETOOLS_examples/) | markers cut | (was) lines deleted | log lines deleted | hand edits |
|---|---|---|---|---|
| `Examples_Library/2D/Hinf_Gain_Examples/PIETOOLS_PDE_Ex_2D_Plate_Eq_Hinged.m` | 9 | 1 | 6 | settings comment corrected to the code: slack lift degree Dmin + 1 (dD = 1; it read "least degree") |
| `Examples_Library/2D/Hinf_Optimal_Controller_Examples/PIETOOLS_PDE_Ex_2D_Plate_Eq_with_Controlled_Input.m` | 5 | 0 | 3 | – |
| `Examples_Library/2D/Hinf_Optimal_Observer_Examples/PIETOOLS_PDE_Ex_2D_Plate_Eq_with_Observed_Output.m` | 5 | 0 | 3 | – |
| `Examples_Library/2D/PIETOOLS_PDE_Ex_2D_Plate_Eq.m` | 4 | 0 | 7 | – |
| `Examples_Library/2D/PIETOOLS_PDE_Ex_2D_Wave_Eq_Damped.m` | 3 | 0 | 2 | – |
| `Examples_Library/2D/PIETOOLS_PDE_Ex_2D_Wave_Eq_Disturbance.m` | 8 | 0 | 6 | – |
| `Examples_Library/3D/PIETOOLS_PDE_Ex_3D_Advection_Diffusion_Eq.m` | 2 | 0 | 3 | – |
| `Examples_Library/3D/PIETOOLS_PDE_Ex_3D_Coupled_Heat_Eq.m` | 2 | 0 | 3 | – |
| `Examples_Library/3D/PIETOOLS_PDE_Ex_3D_Damped_Wave_Eq.m` | 7 | 0 | 4 | BCs step comment added (breaks a 17-line uncommented run); settings comment: face terms named by their factors s_j, (1 - s_j), dD = [1 1 0] read per number of variables |
| `Examples_Library/3D/PIETOOLS_PDE_Ex_3D_Reaction_Diffusion_Disturbance.m` | 3 | 0 | 3 | – |
| `Examples_Library/3D/PIETOOLS_PDE_Ex_3D_Reaction_Diffusion_Eq.m` | 2 | 0 | 3 | – |
| `Examples_Library/3D/PIETOOLS_PDE_Ex_3D_Transport_Reaction_Eq.m` | 8 | 0 | 4 | two commented-out lines of the gain test (Hinf_gain, Hinf_gain_form; turned off in development) deleted |
| `Examples_Library/Mixed_Domain_Examples/PIETOOLS_PDE_Ex_2D_Delayed_Heat_Eq_Fridman.m` | 2 | 0 | 2 | – |
| `Examples_Library/Mixed_Domain_Examples/PIETOOLS_PDE_Ex_2D_Heat_Eq_Exact_Gain_Lidstrom.m` | 3 | 0 | 3 | – |
| `Examples_Library/Mixed_Domain_Examples/PIETOOLS_PDE_Ex_2D_Linear_Turing_Pair.m` | 7 | 0 | 7 | "(DOI of Turing 1952 and the chapter of Murray 2003 unverified.)" deleted: both verified (Crossref: Phil. Trans. R. Soc. B 237, 37-72; Murray Vol. II ch. 2, pp. 71-140) |
| `Examples_Library/Mixed_Domain_Examples/PIETOOLS_PDE_Ex_2D_Wave_Acoustic_Boundary_Beale.m` | 24 | 12 | 8 | fact of the deleted 12/03 entry restated in the body: every solution of the form in phi, psi, with e2 appended, solves the mixed form; "(DOI of Beale 1976 unverified.)" deleted, DOI verified (Crossref: Indiana Univ. Math. J. 25(9), p. 895, 1976) |
| `Examples_Library/Mixed_Domain_Examples/PIETOOLS_PDE_Ex_Age_Structured_Diffusion_Kang.m` | 4 | 0 | 3 | settings sentence completed ("the light tier, with" + "the changes below"); memory line moved above if nargout>1 |
| `Examples_Library/Mixed_Domain_Examples/PIETOOLS_PDE_Ex_Damped_Wave_Interior_Delay_Fridman.m` | 8 | 1 | 8 | memory line moved above if nargout>1 |
| `Examples_Library/Mixed_Domain_Examples/PIETOOLS_PDE_Ex_Damped_Wave_Interior_Delay_Riemann_Fridman.m` | 9 | 0 | 8 | settings sentence completed ("the light tier, with" + "the changes below"); memory line moved above if nargout>1 |
| `Examples_Library/Mixed_Domain_Examples/PIETOOLS_PDE_Ex_Elastic_Thermoelastic_Transmission_Marzocchi.m` | 3 | 0 | 2 | – |
| `Examples_Library/Mixed_Domain_Examples/PIETOOLS_PDE_Ex_Heat_Delayed_Robin_Boundary_Nicaise.m` | 3 | 0 | 3 | – |
| `Examples_Library/Mixed_Domain_Examples/PIETOOLS_PDE_Ex_Heat_Edge_Cascade_Variable_Coeff.m` | 3 | 0 | 3 | – |
| `Examples_Library/Mixed_Domain_Examples/PIETOOLS_PDE_Ex_Heat_Laplace_Beltrami_Edge.m` | 4 | 0 | 3 | settings sentence completed ("with the changes below"), memory line moved above the if; reference remark deleted: Goldstein 2006 pp. 457-480 and the Vazquez-Vitillaro DOI verified (Crossref) |
| `Examples_Library/Mixed_Domain_Examples/PIETOOLS_PDE_Ex_Road_Field_Berestycki.m` | 4 | 0 | 3 | bib note "journal DOI 10.1007/s00285-012-0508-1 unverified" replaced by doi={10.1007/s00285-012-0604-z} (Crossref; the listed DOI does not resolve) |
| `Examples_Library/Mixed_Domain_Examples/PIETOOLS_PDE_Ex_Transport_Edge_Diffusion.m` | 3 | 0 | 3 | settings sentence completed ("the light tier, with" + "the changes below"); memory line moved above if nargout>1 |
| `Examples_Library/Mixed_Domain_Examples/PIETOOLS_PDE_Ex_Two_Layer_Heat_Rectangles.m` | 4 | 0 | 3 | "(Volume and pages unverified.)" deleted: vol. 52, pp. 5776-5783 verified (Crossref) |
| `Examples_Library/Mixed_Domain_Examples/PIETOOLS_PDE_Ex_Wave_Delayed_Boundary_Damping_Xu.m` | 3 | 0 | 3 | – |
| `Examples_Library/Mixed_Domain_Examples/PIETOOLS_PDE_Ex_Wave_Heat_Transmission_1D_Batty.m` | 3 | 0 | 2 | bib note "DOI 10.1007/s00028-015-0316-y unverified" replaced by doi={10.1007/s00028-015-0316-0} (Crossref; the listed DOI does not resolve) |
| `Examples_Library/Mixed_Domain_Examples/PIETOOLS_PDE_Ex_Wave_Heat_Transmission_2D_Batty.m` | 25 | 10 | 8 | fact of the deleted 12/03 entry restated in the body: every solution of the form in u, v, w, with e1 appended, solves the mixed form |
| `Examples_Library/QP_Examples/PIETOOLS_QP_Ex_Clamped_Beam_Eigenfunctions.m` | 0 | 0 | 0 | AT file, rules only: pointer to example 15 of the FI library removed (rule 6); support line added |
| `Examples_Library/QP_Examples/PIETOOLS_QP_Ex_Dirichlet_Eigenvalue_Problem.m` | 0 | 0 | 0 | AT file, rules only: support line added |
| `examples_FI_library_PIETOOLS.m` | 0 | 0 | 0 | AT file (with DJ), rules only: folder pointer in the help replaced ("are not in this library either"); case 6 LPI line X'*X -> T'*T and case 7 "operators T, E0, B" -> "T, E, B" (undefined symbols in the description) |

## Files of the 2025 release (55)

Header: the 11/21 (11/22) note and every entry since (12/02 help/memory, 12/03, 12/06, DJ 11/21 and
11/23, MMP 11/22, 11/24, 11/30, 12/01) folded into one note `% TAG: Changes since PIETOOLS 2025: ...`
(at most 9 lines), dated 12/11/2026; TAG = authors of content changes since 2025 by `git log -w`, first
change first (`DJ` added to Diagne and Parabolic_Eq_Gahlawat for b1c1625c). Entries on test outcomes and
renames not carried over; st refinements of 11/22 and 12/03 not listed (st itself is new since 2025).
Then `cpass.pl apply`: markers retagged and put at column 77, (was) lines of development steps dropped,
(was) lines of 2025 code kept. The (was) signature lines (2025 function line) stay after the note.

| File (under PIETOOLS_examples/) | TAG | header lines removed / note lines | (was) dropped / kept | markers retagged | hand edits |
|---|---|---|---|---|---|
| `Examples_Library/2D/Hinf_Gain_Examples/PIETOOLS_PDE_Ex_2D_ReactionDiffusion_DDDD.m` | MMP, 12/11/2026 | 6 / 4 | 0 / 1 | 9 | – |
| `Examples_Library/2D/Hinf_Gain_Examples/PIETOOLS_PDE_Ex_2D_ReactionDiffusion_DDDN.m` | MMP, 12/11/2026 | 6 / 4 | 0 / 1 | 8 | – |
| `Examples_Library/2D/Hinf_Gain_Examples/PIETOOLS_PDE_Ex_2D_ReactionDiffusion_DNDN.m` | MMP, 12/11/2026 | 7 / 5 | 0 / 1 | 9 | – |
| `Examples_Library/2D/Hinf_Optimal_Observer_Examples/PIETOOLS_PDE_Ex_2D_ReactionDiffusion_DNDN_EdgeObserve.m` | MMP, 12/11/2026 | 7 / 4 | 0 / 1 | 5 | – |
| `Examples_Library/2D/PIETOOLS_PDDE_Ex.m` | MMP, 12/11/2026 | 12 / 7 | 1 / 4 | 11 | – |
| `Examples_Library/2D/PIETOOLS_PDE_Ex_2D_Heat_Eq_with_ODE.m` | MMP, 12/11/2026 | 7 / 5 | 0 / 1 | 10 | – |
| `Examples_Library/2D/PIETOOLS_PDE_Ex_2D_KISS_Model.m` | MMP, 12/11/2026 | 7 / 4 | 0 / 1 | 7 | – |
| `Examples_Library/2D/PIETOOLS_PDE_Ex_2D_NS_Antonelli.m` | MMP, 12/11/2026 | 7 / 4 | 0 / 1 | 6 | – |
| `Examples_Library/2D/PIETOOLS_PDE_Ex_2D_Parabolic_Eq.m` | MMP, 12/11/2026 | 7 / 5 | 0 / 1 | 11 | – |
| `Examples_Library/2D/PIETOOLS_PDE_Ex_2D_Reaction_Diffusion_Eq.m` | MMP, 12/11/2026 | 7 / 5 | 0 / 1 | 11 | – |
| `Examples_Library/2D/PIETOOLS_PDE_Ex_2D_Telegraph_Eq.m` | MMP, 12/11/2026 | 7 / 5 | 0 / 1 | 6 | – |
| `Examples_Library/2D/PIETOOLS_PDE_Ex_2D_Transport_Eq.m` | MMP, 12/11/2026 | 7 / 5 | 0 / 1 | 11 | – |
| `Examples_Library/2D/PIETOOLS_PDE_Ex_2D_Wave_Eq.m` | MMP, 12/11/2026 | 7 / 5 | 0 / 1 | 10 | – |
| `Examples_Library/2D/PIETOOLS_PDE_Ex_Coupled_ODE_Heat_Eq_w_Delay.m` | MMP, 12/11/2026 | 7 / 4 | 0 / 1 | 8 | – |
| `Examples_Library/2D/PIETOOLS_PDE_Ex_Heat_Eq_w_Delayed_Boundary_Input.m` | MMP, 12/11/2026 | 16 / 8 | 0 / 2 | 27 | – |
| `Examples_Library/2D/PIETOOLS_PDE_Ex_Heat_Eq_w_Interior_Delay.m` | DJ, MMP, 12/11/2026 | 8 / 6 | 0 / 1 | 11 | – |
| `Examples_Library/Hinf_Gain_Examples/PIETOOLS_PDE_Ex_Diffusive_Eq_with_Distributed_Disturbance.m` | MMP, 12/11/2026 | 5 / 3 | 0 / 1 | 6 | – |
| `Examples_Library/Hinf_Gain_Examples/PIETOOLS_PDE_Ex_Diffusive_Eq_with_Distributed_Disturbance_2.m` | MMP, 12/11/2026 | 5 / 3 | 0 / 1 | 6 | – |
| `Examples_Library/Hinf_Gain_Examples/PIETOOLS_PDE_Ex_Heat_Eq_with_Distributed_Disturbance.m` | MMP, 12/11/2026 | 13 / 6 | 1 / 1 | 13 | – |
| `Examples_Library/Hinf_Gain_Examples/PIETOOLS_PDE_Ex_Parabolic_Eq_with_Disturbance.m` | MMP, 12/11/2026 | 7 / 5 | 0 / 2 | 6 | – |
| `Examples_Library/Hinf_Gain_Examples/PIETOOLS_PDE_Ex_Reaction_Diffusion_Eq_with_Disturbance.m` | MMP, 12/11/2026 | 8 / 6 | 0 / 2 | 8 | – |
| `Examples_Library/Hinf_Gain_Examples/PIETOOLS_PDE_Ex_Transport_Eq_with_Disturbance.m` | MMP, 12/11/2026 | 5 / 3 | 0 / 1 | 7 | – |
| `Examples_Library/Hinf_Gain_Examples/PIETOOLS_PDE_Ex_Wave_Eq_Tip_Damped.m` | MMP, 12/11/2026 | 9 / 4 | 0 / 1 | 9 | – |
| `Examples_Library/Hinf_Optimal_Controller_Examples/PIETOOLS_PDE_Ex_Euler_Bernoulli_Beam_with_Control.m` | MMP, 12/11/2026 | 6 / 4 | 0 / 1 | 10 | – |
| `Examples_Library/Hinf_Optimal_Controller_Examples/PIETOOLS_PDE_Ex_Reaction_Diffusion_Boundary_ODE_Control.m` | MMP, 12/11/2026 | 5 / 3 | 0 / 1 | 8 | – |
| `Examples_Library/Hinf_Optimal_Controller_Examples/PIETOOLS_PDE_Ex_Reaction_Diffusion_Eq_with_Controlled_Input.m` | MMP, 12/11/2026 | 5 / 3 | 0 / 1 | 8 | – |
| `Examples_Library/Hinf_Optimal_Controller_Examples/PIETOOLS_PDE_Ex_Wave_Eq_Boundary_ODE_Control.m` | MMP, 12/11/2026 | 6 / 4 | 0 / 1 | 7 | – |
| `Examples_Library/Hinf_Optimal_Observer_Examples/PIETOOLS_PDE_Ex_Heat_Eq_with_Observed_Output.m` | MMP, 12/11/2026 | 5 / 3 | 0 / 1 | 8 | – |
| `Examples_Library/Hinf_Optimal_Observer_Examples/PIETOOLS_PDE_Ex_Transport_Eq_with_Observed_Output.m` | MMP, 12/11/2026 | 6 / 4 | 0 / 1 | 7 | – |
| `Examples_Library/PIETOOLS_PDE_Ex_Transport_Eq_with_Disturbance2.m` | MMP, 12/11/2026 | 10 / 4 | 1 / 2 | 12 | – |
| `Examples_Library/PIETOOLS_PDE_Ex_Unstable_ReactionDiffusion.m` | MMP, 12/11/2026 | 8 / 6 | 0 / 7 | 10 | – |
| `Examples_Library/PIETOOLS_PDE_Ex_Unstable_ReactionDiffusion_Control.m` | MMP, 12/11/2026 | 6 / 4 | 0 / 1 | 9 | – |
| `Examples_Library/Stability_Examples/PIETOOLS_PDE_Ex_Diagne.m` | DB, MMP, DJ, 12/11/2026 | 10 / 9 | 0 / 1 | 9 | – |
| `Examples_Library/Stability_Examples/PIETOOLS_PDE_Ex_Euler_Bernoulli_Beam_Eq.m` | DB, MMP, 12/11/2026 | 8 / 6 | 0 / 0 | 16 | – |
| `Examples_Library/Stability_Examples/PIETOOLS_PDE_Ex_Heat_Eq_with_ODE_Das.m` | MMP, 12/11/2026 | 8 / 6 | 0 / 4 | 12 | – |
| `Examples_Library/Stability_Examples/PIETOOLS_PDE_Ex_Heat_Eq_with_ODE_Tang.m` | DB, MMP, 12/11/2026 | 7 / 5 | 0 / 1 | 8 | – |
| `Examples_Library/Stability_Examples/PIETOOLS_PDE_Ex_Heat_Eq_with_ODE_in_BC.m` | MMP, 12/11/2026 | 8 / 3 | 0 / 1 | 9 | – |
| `Examples_Library/Stability_Examples/PIETOOLS_PDE_Ex_Lamare.m` | MMP, 12/11/2026 | 5 / 3 | 0 / 1 | 11 | – |
| `Examples_Library/Stability_Examples/PIETOOLS_PDE_Ex_Parabolic_Eq_Gahlawat.m` | DB, MMP, DJ, 12/11/2026 | 7 / 5 | 0 / 1 | 7 | – |
| `Examples_Library/Stability_Examples/PIETOOLS_PDE_Ex_Reaction_Diffusion_Ahmadi.m` | DB, MMP, 12/11/2026 | 8 / 6 | 0 / 2 | 8 | – |
| `Examples_Library/Stability_Examples/PIETOOLS_PDE_Ex_Reaction_Diffusion_Ahmadi_2.m` | DB, MMP, 12/11/2026 | 6 / 4 | 0 / 1 | 6 | – |
| `Examples_Library/Stability_Examples/PIETOOLS_PDE_Ex_Reaction_Diffusion_Eq.m` | MMP, 12/11/2026 | 5 / 3 | 0 / 1 | 7 | – |
| `Examples_Library/Stability_Examples/PIETOOLS_PDE_Ex_Reaction_Diffusion_Gahlawat.m` | MMP, 12/11/2026 | 5 / 3 | 0 / 1 | 8 | – |
| `Examples_Library/Stability_Examples/PIETOOLS_PDE_Ex_Reaction_Diffusion_Robin.m` | MMP, 12/11/2026 | 5 / 3 | 0 / 1 | 7 | – |
| `Examples_Library/Stability_Examples/PIETOOLS_PDE_Ex_Saba.m` | MMP, 12/11/2026 | 7 / 5 | 0 / 2 | 21 | – |
| `Examples_Library/Stability_Examples/PIETOOLS_PDE_Ex_Timoshenko_Beam_1.m` | DB, MMP, 12/11/2026 | 7 / 5 | 0 / 1 | 9 | – |
| `Examples_Library/Stability_Examples/PIETOOLS_PDE_Ex_Timoshenko_Beam_2.m` | DB, MMP, 12/11/2026 | 14 / 7 | 0 / 3 | 16 | – |
| `Examples_Library/Stability_Examples/PIETOOLS_PDE_Ex_Transport_Eq.m` | MMP, 12/11/2026 | 5 / 3 | 0 / 1 | 7 | – |
| `Examples_Library/Stability_Examples/PIETOOLS_PDE_Ex_Wave_Eq_Boundary_Damped.m` | MMP, 12/11/2026 | 5 / 3 | 0 / 1 | 9 | – |
| `Examples_Library/Stability_Examples/PIETOOLS_PDE_Ex_Wave_Eq_Datko_Boundary_Damped_1.m` | DB, MMP, 12/11/2026 | 7 / 5 | 0 / 1 | 8 | – |
| `Examples_Library/Stability_Examples/PIETOOLS_PDE_Ex_Wave_Eq_Datko_Boundary_Damped_2.m` | MMP, 12/11/2026 | 5 / 3 | 0 / 1 | 9 | – |
| `Examples_Library/command_line_input_Examples/stability_3.m` | DB, MMP, 12/11/2026 | 8 / 8 | 0 / 2 | 2 | – |
| `examples_DDE_library_PIETOOLS.m` | MMP, 12/11/2026 | 19 / 9 | 1 / 6 | 139 | – |
| `examples_NDSDDF_library_PIETOOLS.m` | MMP, 12/11/2026 | 6 / 6 | 0 / 4 | 75 | – |
| `examples_PDE_library_PIETOOLS.m` | DB, MMP, DJ, 12/11/2026 | 28 / 9 | 8 / 58 | 149 | see "examples_PDE_library_PIETOOLS.m" below |

`examples_PDE_library_PIETOOLS.m`, hand edits:
- BEGIN/END lines retagged; adjacent pairs of the one tag merged: examples 73-75, 76-80, 56-72 ->
  `BEGIN/END examples 56-80`; references [23]-[34], [35]-[39] -> `BEGIN/END references [23]-[39]`.
- The two `evalin('base','PIETOOLS_auto_execute');` calls equal their 2025 lines again (the suffix of
  11/21 was renamed away): their (was) lines deleted and their markers removed.
- Marker removed from the error line ending in `...` (protocol: never on a continuation line); the
  tag stays on the line that ends the statement.
- Case 44: the `Test:` line deleted (the case raises an error); "the file is in orphaned_file/private"
  removed from its removal comment.
- Cases 73, 74: "(the gain is open in 3-D)" removed from the `Test:` lines (a test status).
- Help lines of the example range: the two (was) versions (1-72, 1-80) dropped by apply.

## Deferred

None.

## Candidate bugs seen (not fixed)

1. `examples_PDE_library_PIETOOLS.m`, process_inputs: the prompts read "Select an example (1 through 50)"
   and "... integer value 1 through 48" (strings) while n_examples = 80.
2. `examples_PDE_library_PIETOOLS.m`: the computation-time message runs for `index>=33 && index<=48`
   only; the 2-D and 3-D examples 49-80 print none.
3. `2D/PIETOOLS_PDE_Ex_Heat_Eq_w_Delayed_Boundary_Input.m`: parameter `ne` is read only by the commented
   term-based blocks; an override of ne in params has no effect (the help lists only tau and lam).
4. Two references carried wrong DOIs (Road_Field_Berestycki, Wave_Heat_Transmission_1D_Batty; corrected
   in the comments after a Crossref lookup, see the table).

## Questions for the maintainer

1. Source tags `[derived]`, `[read]`, `[abstract]`, `[inferred]` in the table of contents of the PDE
   library (block 56-72 with its legend, and the new cases 73-80) were kept as a documented library
   convention; the 12/02 rule bars source tags from example headers. Remove them from the library too?
2. Case 76 of the PDE library cites a certified PIE-to-PDE decay rate (3.6328) from Jagt and Peet 2025;
   kept as a literature result. Keep?
3. `2D/PIETOOLS_PDE_Ex_Heat_Eq_w_Delayed_Boundary_Input.m` keeps the usage hint that the 'P' variant
   "may report its result as unknown ... verified a posteriori" (limitation note). Keep?
4. File-title version tags left as found: DDE library "PIETOOLS 2022a", NDSDDF library "PIETOOLS 2021b",
   PDE and FI libraries and the QP examples "PIETOOLS 2026".
5. The committed `comment_pass_1121/cpass.pl` (census path, ekey capture bug): fix in place?

Tools (scratch, not in the repository):
`C:\Users\mpeet\AppData\Local\Temp\claude\363c499c6332a503\874c85cb-c18d-4876-bea3-39cdd053e21f\scratchpad\rcp1211_b\`
`stripnew.pl` (new files), `fold.pl` + `notes.txt` (2025 notes), `cpass.pl` (copy), `pdelib_hand.pl`,
`eolcheck.sh`, `syntax_out.txt`.
