# Settings search on the new library examples 73-80 – 12/02/2026

Maintainer, 12/02 02:35: "run the settings search on the new examples". The rule (11/19): every example
ships the cheapest settings that reach its best measured result, never a plain tier
(memory examples-optimized-settings-no-default). The search is ex_search of the 11/21 rerun (opts.post:
the gate of 11/20 – harness 'certified', executive optimal, eta <= 1e-7 – with the fixed-storage check for
builds refused for numerical reasons only, and the 3x rule for the final choice).

## Setup

- Harness: testing_codes/private/baselines/2026-11-18_studies/private. lb_meta.m gained rows 73-80
  (MMP, 12/02/2026; the table ended at 72), the only edit in the tree.
- Run on Sol, not the workstation: the searches total hours (workstation rule: 20 min while the
  maintainer is online). Tree /scratch/mpeet/pietools/srch1202/PIETOOLS = git archive of HEAD 9c98c460
  without cleaning/, plus the edited lb_meta.m; identical to the workstation tree up to line endings
  (md5 of every .m file in lpi_programming, executives, settings, sopvar, SOSTOOLS400, PIETOOLS_examples
  and the harness, carriage returns stripped).
- srch_setup.m (job 2983741, 1 min): lb_catalog_add of 73-80, catalog.mat 166 -> 176 rows, keys PDE:73,
  74, 75, 76, 77, 77/Hinf_gain, 78, 79, 80, 80/Hinf_gain. heatNd_path names the Windows MOSEK path only,
  so srch_run.m adds the Sol MOSEK after lb_setup.
- starts_1202.csv: each row starts from the st its example file returns ('examplest'), in the form the
  file names; value rows carry the shipped bound as 'best' (75 0.088046586, 77 gain 0.24342693, 78
  0.0054049387, 79 0.0099719142, 80 gain 0.097239253).
- 76 is not searched: no setting certifies it, and its programs (5-26M variables) exceed the start cap
  of the search (2e6, here 3e6).
- 77 and 80 run one st for two tests: the file can take a row's result only if it also passes the other
  test, to be checked after the search.

## Jobs (srch.slurm; logs exs_<tag>.csv, finals exs_<tag>_final.csv in the harness folder on Sol)

| Job | Tag | Rows | Resources | Estimate (worst case 40 builds; refused builds cost the build only) |
|---|---|---|---|---|
| 2983861 | s74 | PDE:74 | 4 cores, 16 GB | done, 3 min, MaxRSS 1.2 GB |
| 2983971 | s73 | PDE:73 | 16 cores, 64 GB, m cap 120,000 | up to ~6 h (518 s per solve, Sol lib73c) |
| 2983972 | s75 | PDE:75 | 16 cores, 48 GB | up to ~7 h (443 s per solve, workstation 12/02) |
| 2983973 | s77 | PDE:77, 77/Hinf_gain | 8 cores, 32 GB | up to ~40 min (10-30 s per solve) |
| 2983974 | s78 | PDE:78 | 16 cores, 48 GB | up to ~1.5 h (no measured unit; ~765k variables) |
| 2983976 | s79 | PDE:79 | 16 cores, 48 GB | up to ~1.5 h (as 78) |
| 2983979 | s80 | PDE:80, 80/Hinf_gain | 16 cores, 64 GB | up to ~2 h (165 s for both tests, workstation) |

The fixed-storage check adds a second solve to a build the gate refuses for numerical reasons only.

## Results

| Row | Start (variables, m) | Final (variables, m) | Path | Change against the file st |
|---|---|---|---|---|
| PDE:74 stability 'Q' | 4,248, 7,608 | 3,977, 7,209 | direct | st.sop.deg_Q{3} = [0 1 1] |

74: 28 builds. A smaller certificate, 3,373 variables (a further reduction of deg_Q{3}, move degQ3.2),
passes only through the fixed-storage check; the 3x rule keeps the direct one. The final statement also
lists st.sos_opts.solver = '': the search diffs against lpisettings('light',0,'','mosek'), whose
solver is 'mosek', and the file st leaves the solver to the executive; it is not a change.

**03:08-03:20, first pass of the other rows** (harness gate: status 'certified' needs |feasratio - 1| <= 0.3, where
sossolve sets feasratio = MOSEK's MSK_DINF_INTPNT_OPT_STATUS, the PRSTATUS column; the fixed-storage check,
post_verify, covers PIETOOLS_stability and PIETOOLS_H2_norm only):

| Row | Start (variables, m) | Final (variables, m) | Path | Change against the file st / reason |
|---|---|---|---|---|
| PDE:77 stability 'Q' | 66,884, 5,885 (eta 3.6e-8, fr 0.98) | 66,660, 5,117 | direct | deg_Q{2} [0 1 1] -> [0 0 1] (move degQ2.2); 27 builds |
| PDE:80 stability 'Q' | 333,080, 13,581 (eta 1.8e-9, fr 1.48: start accepted by the fixed-storage check) | 65,712, 5,705 | post | dD 0, psatz{2} 'none', deg_Q{2} [1 1 1]; 40 builds (budget); no direct certificate on the path |
| PDE:75 gain 'P' | 953,209, 30,141: optimal, eta 2.2e-9, gam 0.0880902 (workstation 0.0880466), fr 0.188, 701 s | – | – | no start certified: the harness reads fr 0.188 as unknown, and the gain has no fixed-storage check |
| PDE:78 estimator 'P' | 3,024,225, 20,815 | – | – | the start exceeds the start cap 3e6 (not solved); rerun s78b with 4e6 |
| PDE:79 controller 'P' | 765,034, 12,315: certified, eta 7.0e-10, gam 0.0099851164, 225 s | – | – | start fails the value test: 0.0099851 > 0.0099719 (1 + 1e-3), the value of 12/01 (765,035 variables, before the fast-forward to dc39e17d); rerun s79b with best 0.0099851164 |
| PDE:77/Hinf_gain, PDE:80/Hinf_gain | – | – | – | not run: sbatch --export split SRCH_KEYS at its comma (srch_run.m now also splits at '+') |

For 80, the shipped file has one st for stability and gain; the file notes that the gain needs the light lift,
so the stability reduction applies only if the gain search finds the same.

Resubmitted 03:18 (starts_1202b.csv; SRCH_NDVCAP, SRCH_STARTS added to srch_run.m): s77g 2984313
(PDE:77/Hinf_gain), s80g 2984314 (PDE:80/Hinf_gain), each with a second start that tightens MOSEK's
INTPNT_CO_TOL_PFEAS, _DFEAS and _REL_GAP to 1e-10 (their file starts have eta 2.7e-7 and 1.4e-7, above the
gate, and no fixed-storage check); s78b 2984315 (start cap 4e6, 128 GB, 12 h); s79b 2984316.

**03:28, the gain rows (starts_1202b.csv):**
- s80g: the file start certifies by the harness (fr 0.999) with MOSEK OPTIMAL but eta 1.4e-7 (gam 0.097239925,
  338,554 variables, m 14,523, 99 s): refused by the eta gate. The start with MOSEK's PFEAS, DFEAS and REL_GAP at
  1e-10: eta 8.1e-8 but MOSEK UNKNOWN at both passes (dw 0, 74 s; dw 1, 627 s): refused. No start certified.
- s77g: the file start builds 3,965,209 variables, m 21,816, above the start cap 3e6, as does the tightened
  start: not solved.
- s73: start accepted by the fixed-storage check (fr 1.36, eta 5.3e-8; stage 2 fr 0.964, eta 8.8e-9); searching.
- s79b: start certified (eta 7.0e-10, 182 s); searching. s78b: solving its start (cap 4e6).
Submitted 03:30 (starts_1202c.csv): s80h 2984720 (PFEAS 1e-9 only), s77h 2984724 (cap 4.5e6: the file start,
then PFEAS 1e-9).

## 12/02, example comments for public release (maintainer, 03:35-04:35)

Requests: "simply give an estimate of the required memory needed to run the example at the stated settings";
"add a short required memory comment to every 2D/3D example for which such data is available"; "Just the
estimated memory requirement. Nothing else."; "Don't include the comment for cases which have not yet certified.
For cases where it has, include the lowest number for which we have a reasonable certificate" (77 and 80 gains,
eta 3.0e-7 and 1.4e-7, accepted as reasonable); "The only thing that goes in [the headers] is a description of the
model and reference ... no description of your tests or how the examples were developed."

Measurements (mem1202/): every 2-D/3-D case through the library path at its shipped st on the srch1202 tree, 16
cores, peak memory = Slurm MaxRSS (one job, or one job step per case); status and eta of each test from the run logs.
Line written: '% Estimated memory requirement: about N GB.' (N = the lowest peak among certified runs at the shipped
st, GiB rounded; 55 from job 2799680 of 12/01, 144 GiB; 75, 78, 79 from the workstation, 7.48, 14.65, 6.51 GB).

| Memory line | Cases (GB) |
|---|---|
| written (36) | 33 (1), 34 (2), 35 (1), 36 (14), 37 (1), 38 (5), 39 (9), 40 (1), 42 (1), 43 (2), 45 (1), 46 (3), 47 (2), 48 (4), 53 (9), 54 (17), 55 (140), 57-60 (1), 61-63 (2), 64 (5), 65 (4), 66 (1), 71 (1), 72 (2), 73 (14), 74 (1), 75 (7), 77 (5), 78 (15), 79 (7), 80 (7) |
| not written | 50 (H2 'oco' eta 5.3e-7, dual 'cco' infeasible), 56 (infeasible), 69 (infeasible at dw 0; run stopped in dw 1), 70 (not certified; not rerun), 76 (no certificate), X3 (infeasible) |

New against the 11/21 records: 36 (light 'Q') certifies on the library path at dw 1 (eta 7.6e-9), and 39 (light 'Q')
at dw 0 (eta 3.1e-9).

Headers of all 82 example files: the summary paragraph between the title and INPUT removed, the st entry one line,
and the model blocks of 28 files reduced to the model, its reference and one line of known result (2025 layout);
code-body comments of 73, 74 and 76-80 without test outcomes; header log entry in every file. Check: all 82 example
functions run (runchk1202.m, workstation).
