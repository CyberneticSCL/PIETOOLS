# 3-D settings closure – results (11/30/2026; last update 10:50)

Harness: `study3d.m` (labels `<plant>_<exec>_<tier>[_<variants>]`), workstation runs through
`run_study.sh` (results.csv, peaks.log), Sol runs through `run_nd.slurm` + `sol_submit_many.sh`
(sol/results_sol.csv, sol/*_diary.log). Merged table: `bash summ.sh` (references recomputed by
label in the distributed-input convention, R1 of DECISIONS.md). Sol: 16 cores per job unless
noted; the workstation: 24 threads, 64 GB, cap 40 GB.

Plants: ex53 reaction–diffusion (DD, DN, ND; Jmax(T) [2 1 1]), ex54 advection–diffusion (all
Dirichlet; [2 2 2]), ex55 coupled heat (two fields; [2 2 2]), ex73 damped wave (two states;
[2 2 2]; w, z), ex74 transport with reaction (first order; [0 0 0]; w, z), ex75 = ex53 with w, z,
y; tr1, tr2 the 1-D and 2-D transport twins; ctrl the 3-D control plant (w, u, y, z).

## 1. Guards (done)

DECISIONS.md G1–G3, G2b; converter findings in REPORT_ITEMS_DJ.md.

## 2. Transport with reaction (first-order plant): the multiplier and the cap

| case | result |
|---|---|
| 1-D light, lam 0.25 / 1 / 2 | certified / infeasible / infeasible (multiplier theta-length 2: reach lam < 1) |
| 2-D light, lam 0.25 and 1 | infeasible: constant multiplier (len_sos a-row 1 in every tier's 2-D entry) |
| 2-D light + a2 (length 2), lam 0.25 and 1 | certified, m 2,965; a3 certified at lam 1 (m 5,101) |
| 2-D stock storage (settings_2d_stock heavy) | certified; stock light infeasible |
| 3-D, lam 0, every tier | certified, m 911 (light), 214 (stripped) |
| 3-D light, lam > 0, cap_delta 0 | infeasible at every multiplier length 1–4 (slack 7 x 8: the cap Jmax(T)+0 = 0 forbids theta_k s_k) |
| 3-D light, no cap | 7 x 1,728 = 20.9M variables: out of memory at 16 GB |
| 3-D light, cap 1, constant multiplier | infeasible (330,817 variables, m 7,944) |
| 3-D light, a2 + cap 1 | infeasible at lam 1, 1/2 (m 5,564-6,205) |
| 3-D light, a2 + cap 2, lam 1/4, 1/2, 1 | CERTIFIED (5.15M variables, m 34,461; 110, 143, 126 min on 16 Sol cores); the one-direction variant tra1 too (m 36,195, 146 min) |
| 3-D light, a2 + cap 2, gain at lam 1/4 | certified 0.47028 (+39.5 %), 5.31M variables, m 48,799, 3.7 h Sol |
| 3-D direct form Q, lam 1/4 / 1/2 / 1 / 2 | certified (m 7,608, 12 s Sol, 2.9 s workstation) / unknown / infeasible / infeasible; Q degree 2 at lam 1/4 certified at m 51,810 |

Gains (L2 input): 1-D lam 0.25: light +36.5 %, heavy or a3 +8.6 % (storage-limited); 2-D lam
0.25 with a2: +10.5 % at light and at heavy; 2-D lam 1 with a2: +41 %.

## 3. Diffusion plants, stability

| case | SDP variables | m | solve | where | result |
|---|---|---|---|---|---|
| ex53 light | 911,425 | 41,951 | 451 s Sol; 270 s workstation | both | certified |
| ex53 light, dD 0 | 584,833 | 40,257 | 236 s | Sol | certified |
| ex53 stripped (= light with storage length 1) | 580,612 | 11,753 | 122 s Sol; 117 s workstation | both | certified |
| ex53 light, b theta-length 1 | 907,281 | 22,508 | 320 s | Sol | certified |
| ex53 light, dw_feas 0 | 68,737 | 38,508 | 99 s | Sol | infeasible |
| ex53 direct 'Q' light | 4,069,288 | 41,298 | 1,220 s, 19 GB | Sol | certified |
| ex54 light (b theta-length 2, before D3) | 7,004,225 | 105,850 | – | workstation stop at 41 GB (349 s) | not solvable here |
| ex54 light (b theta-length 1, D3) | 7,000,081 | 61,419 | > 1 h here (stopped at the hour cap, 41 GB); 5.8 h on 16 Sol cores | both | certified on Sol |
| ex54 stripped (= light with length 1) | 1,835,012 | 26,429 | 772–909 s | Sol | certified |
| ex54 light, dD 0 | 1,839,233 | 94,367 | 918 s | Sol | certified |
| ex54 light, b theta-length 1, dD 0 | 1,835,089 | 43,632 | 1,175 s | Sol | certified |
| ex54 light, dD 0 + length 1 | 28,676 | 2,411 | 14 s | Sol | infeasible |
| ex55 stripped | 7,340,048 | 105,717 | – | workstation stop 43 GB (142 s); Sol OOM 96 GB | not solvable |
| ex55 light | – | – | – | workstation stop 41 GB (491 s) | not solvable |
| ex55 stripped or light with dD 0 (+ length 1) | 114,704 | 8,596 | 30 s | Sol | infeasible |
| ex73 wave, stripped or light | 7,455,184 | 107,028 | – | workstation stop at 40 GB (158 s); Sol OOM at 96 GB | not solvable |
| ex73 wave, mixed conditions: stripped / light / light dD 0 | 2,387,408 / 3,726,788 / 2,404,292 | 48,084 / 81,468 / 71,397 | 45 / 158 / 67 min | Sol | infeasible (all three) |
| ex73 wave, mixed, direct form Q (Q degree 1 / 2) | 23.4M | 176,503 / 363,799 | – | Sol OOM at 128 GB | not solvable |

## 4. Gains, 3-D

| case | value | reference (L2 input) | gap | m | solve | where |
|---|---|---|---|---|---|---|
| ex75 light | 0.085821 | 0.0540507 | +58.8 % | 53,381 | 513 s | Sol |
| ex75 light, wmin 2 | 0.085821 | | +58.8 % (identical) | 53,381 | | Sol |
| ex75 light, dw_P 2 | 0.998 (unknown) | | | 48,892 | 305 s | Sol |
| ex75 light, a2 | 2.146 (unknown) | | | 80,544 | 360 s | Sol |
| ex75 light, faces1 | unknown | | | 159,100 | | Sol |
| ex75 light, cap 2 / no cap | 21.1M variables, m 151,265 | | | | OOM 128 GB | Sol |
| ex75 heavy; light cap 1; light cap 1 + a2; light cap 1 + dw_P 2 | 9.6-10.2M variables | | | 87,310-119,525 | not finished in 8 h (16 cores) | Sol |
| ex75 stripped, estimator | 0.21224 (L extracted) | | | 14,509 | 508 s | Sol |
| ex75 stripped, gain | 0.21300 | 0.0540507 | +294 % | 14,459 | 325 s, 10.8 GB | workstation |
| ex75 light, gain | 0.085822 | 0.0540507 | +58.8 % | 53,381 | 340 s, 9.0 GB | workstation |
| ex75 light, b theta-length 1 | 0.088090 | 0.0540507 | +63.0 % | 30,141 | 728 s | Sol |
| ex75 light, estimator | 0.085821 (L extracted) | | | 53,417 | 1,703 s | Sol |
| ex75 stripped, estimator | 0.212062 (L extracted) | | | 14,509 | 256 s, 9.5 GB | workstation |
| ex75 light (D3 entry), estimator | 0.086841 (L extracted) | | | 30,320 | 338 s | workstation |

## 5. Synthesis, 3-D

| case | result |
|---|---|
| estimator, ex75 plant, stripped / light | certified 0.21224 / 0.085821, L extracted (qp), m 14,509 / 53,417, 8.5 / 30 min Sol; the mixed control plant ctrl2: 0.21201 / 0.085773 |
| H-infinity control, L2 disturbance (ctrl2), stripped, light, cap 1, cap 2, no cap, dw_P 2, raise, faces | INFEASIBLE in 10-300 s at every setting (m 6,933-94,730) |
| the same LPI in 2-D with an L2 w (c2dL) / in 1-D (c1dL) | INFEASIBLE (light and heavy): the disturbance entry, not the dimension |
| uniform w(t): 1-D, 2-D, 3-D control | unknown at gamma 1e4 (all) |
| weighted w, prod s_k(1-s_k) w(t): 1-D, 2-D control | certified (1-D 0.0185, 0.0329; 2-D 0.00565, 0.00757 at light) |
| weighted w in 3-D (ctrl4), stripped | gain INFEASIBLE, control unknown: the weight degree exceeds the pair cap (cap_delta 0); cap 2 pending |
| all-Dirichlet control plant, light (7.05M variables, m 118k) | gain INFEASIBLE after 4.15 h (cap coverage); control, estimator still running at 128 GB; H2 norm OOM |

## 6. Entries (final, 11/30 10:50; the maintainer decides on the commit and on the recommended items)



| tier, 3-D entry | change | evidence |
|---|---|---|
| stripped | none | certifies ex53 (117 s, workstation), ex54 (677 s, 16.5 GB); gain of ex75 +294 % (325 s); the wave and the two-field plant do not fit (7.3-7.5M variables); the transport needs the direct form |
| light, custom | APPLIED (D3): b theta-length 2 -> 1 (len_sos{3} row b [1 1 1]), s-length 2 and dD 1 kept | ex53 m 41,951 -> 22,508 (270 -> 228 s here), ex75 gain +58.8 % -> +63.0 % at m 53,381 -> 30,141 (340 -> 423 s here); ex54 stays 7.0M variables (m 61,419) and ships stripped; the bare lift (dD 0) would fit ex54 (m 43,632, 891 s) but loses every gain (unknown at 0.21) |
| heavy | none (Sol only) | 29.2M variables on the all-Dirichlet heat; the gain of ex75 at heavy ran out of memory at 128 GB |
| every tier, 2-D and 3-D | multiplier theta-length 1 -> 2 (recommended, not applied) | a first-order plant with reaction needs it (transport: 2-D certified with it, infeasible without); costs no rows on the transport; the 2-D library pass with and without it runs on Sol (lib2d_a2) |
| exec_tools cap rule | APPLIED (C3): cap_k = Jmax(T)_k + cap_delta + 2 (len_a - 1) | the transport needs cap 2 with the length-2 multiplier (2-D and 3-D measured, T5, T7); unchanged for every shipped case |

Examples: 73 (wave) has no certifying setting on the workstation at any tier (all-Dirichlet 7.5M
variables; mixed conditions: stripped infeasible, light pending on Sol); 74 ships with the
direct form at lam 1/4 (2.9 s on the workstation); 75 ships with light (gain +59 %, 340 s, 9 GB).

## 7. The damped wave in the direct form (12/01; the 'P' form is structurally infeasible for it, DECISIONS R8)

The twins wav1, wav2 are the wave of example 73 (x1 in H2 with Dirichlet conditions, x2 in L2,
w, z, a = c = 1) in 1 and 2 variables; variant h2 puts x2 in H2 with the conditions of x1 (the
2-D library's formulation); wave2 is that formulation in 3-D with Dirichlet conditions, wave2m
with the 2-D library's conditions (Dirichlet at 0, Neumann at 1). References: H-infinity norm
0.151199 (1-D), 0.0937489 (2-D), 0.0684307 (3-D), modal series.

| case | SDP variables | m | solve | where | result |
|---|---|---|---|---|---|
| wav1 'P' stripped / light | 2,597 / 4,625 | 171 / 221 | 2 s | workstation | infeasible (both): the 'P' form |
| wav1 'Q' light | 8,061 | 588 | 4 s | workstation | certified |
| wav2 'P' stripped, and every take-away variant | 1,561-773,861 | 283-11,996 | 3-218 s | workstation | infeasible (all) |
| wav2 'Q' light (= stripped) | 333,080 | 13,581 | 60 s | workstation | certified |
| wav2 'Q' light, h2 | 245,200 then 1,775,200 (one raise) | 13,167 then 25,947 | 403 s | workstation | certified at the raise |
| wav2 'Q' light, cap -1 | 39,424 | 3,467 | 5 s | workstation | infeasible |
| wave2 'Q' light (3-D, Dirichlet) | 21,220,196 | 257,894 | - | Sol | 532 GB Schur matrix: not solvable |
| wave2 'Q' light, cap -1 / cap -1 no faces / cap -2 / cap -2 no faces | 4.25M / 610k / 11k / 5k | 112,278 / 87,614 / 75,227 / 74,321 | 16-106 s | Sol | infeasible (all) |
| wave2 'Q' light, no faces (cap 0) | 10,764,000 | 247,898 | - | Sol | not solvable at 96 GB |
| wave2 'Q' light, Q constant kernels / no cap | 28M margin slack / 83.6M | - | - | Sol | cancelled (sizes) |
| wave2m 'Q' light (3-D, mixed conditions) | 11,087,968 | 157,911 | - | Sol | queued at 400 GB, 32 cores (2804640) |
| wave2m 'Q' light, cap -1 / cap -1 no faces / Q constant kernels | 65k / 13k / 1.18M | 71,816 / 69,856 / 78,454 | 15-27 s | Sol | infeasible (all) |
| wave2m 'Q' light, faces1 | 1,797,408 | 102,688 | - | Sol | queued at 256 GB, 32 cores (2805139) |
| ex73 'Q' light (3-D, x2 in L2) | 129,626,976 | - | - | Sol | not solvable |
| ex73 'Q' light, cap -1 no faces | 1,425,120 | 73,513 | 994 s | Sol | infeasible |

Twins, the direct form, take-away variants (workstation, 12/01 00:10-00:50):

| case | SDP variables | m | solve | result |
|---|---|---|---|---|
| wav2 'Q' light, no faces / h2 no faces | 266,544 / 196,240 | 13,581 / 13,167 | 31 / 25 s | certified (h2 without the raise the faces needed) |
| wav2 'Q' light, dD 0 | 82,040 | 5,705 | 7 s | certified (a quarter of the size) |
| wav2 'Q' light, h2 + dD 0 + deg_Q [0 1 1] (the 2-D library's setting) | 380,804 | 10,791 | 35 s | certified |
| wav2 'Q' light, deg_Q [0 1 1] | 333,004 | 13,513 | 36 s | certified (no multiplier in T: no change) |
| wav2 'Q' heavy, h2 | 744,164 | 30,999 | 173 s | certified |
| wav2 'Q' light, cap -1 (with h2, with no faces, both) / h2 cap -2 | 14,800-39,424 | 3,467-4,001 | 3-5 s | infeasible (all) |
| wav1 'Q' stripped / light / heavy | 3,149 / 8,061 / 8,061 | 446 / 588 / 588 | 2 s | certified |
| wav1 'Q' light, cap -1, no faces, dD 0, h2 and their combinations, h2 cap -2 | 1,273-5,609 | 285-588 | 2 s | certified (all) |
| wav1 'P' light / heavy / light h2 | 4,625 / 10,793 / 4,000 | 221 / 323 / 227 | 2 s | infeasible / infeasible / unknown |
| wav1 gain 'Q' light (= stripped) / heavy / h2 | 0.152156 / 0.152156 / 0.171235 (ref 0.151199) | 547 / 642 / 604 | 2 s | certified: +0.6 % / +0.6 % / +13 % |
| wav1 gain 'P' light | unknown at 3,768 | 453 | 3 s | the 'P' form |
| wav2 gain 'Q' light | unknown at 6.34 (ref 0.0937489) | 17,135 | 337 s | UNKNOWN at both passes: the storage-R construction of the gain's 'Q' form (the 11/18 diagnosis, cleaning/private/settings_1116/gainform_directQ_1118.md) |

3-D, the direct form, certified and sized (Sol, 16 cores, 96 GB unless noted; 12/01 00:40-02:00):

| plant (both states in H2 unless noted) | setting (light +) | SDP variables | m | solve | result |
|---|---|---|---|---|---|
| example 73 shipped: DN in every direction (library path, the file's st) | faces1, dD 0 | 690,400 | 75,922 | 432 s | CERTIFIED (sol/libcheck_73.csv) |
| example 73, decay rate 0.9 / 0.99 | faces1, dD 0, epneg | 690,400 | 78,779 | 325 / 351 s | infeasible / infeasible (0.5, 0.001 pending) |
| wave2m: the conditions of example 53 (DD, DN, ND) | faces1, dD 0 | 1,189,344 | 93,331 | 1,254 s | CERTIFIED (the first 3-D wave certificate, 00:48) |
| wave2m | faces1, dD 0, stripped entry | 1,189,344 | 93,331 | 1,265 s | certified (the same program) |
| wave2m | none, dD 0 / lower faces, dD 0 / faces1, dD 0, deg_Q [0 1 1] | 1,041,376 / 1,115,360 / 1,188,260 | 93,331 / 93,331 / 92,222 | 1,594 / 1,636 / 2,044 s | certified (all) |
| wave2m | faces1 (dD 1) | 1,797,408 | 102,688 | - | superseded, cancelled |
| wave2m | the tier's 'auto' terms | 11,087,968 | 157,911 | - | not solved (400 GB job cancelled) |
| wave2m | heavy entry, faces1, dD 0 (no cap in heavy) | 3,319,200 | 158,475 | - | out of memory at 96 GB |
| wave2m, gain, current 'Q' form (R from the storage row) | faces1, dD 0 | 842,403 | 58,776 | 1,536 s | UNKNOWN at 3,381 (the 2-D defect) |
| wave2m, gain, direct-form candidate (PIETOOLS_Hinf_gain_dq) | faces1, dD 0 | 1,207,515 | 97,452 | 1,655 s (1-h probe) | unknown at 2.45; the 10-h copy at 128 GB running |
| wave2: Dirichlet on every face | faces1, dD 0 | 3,319,200 | 160,751 | - | running at 256 GB, 32 cores |
| wav3: the paper's formulation (x2 = u_t in L2, Dirichlet), undamped and damped | deg_Q [0 1 1], none, dD 0 | 5,883,876 | 171,877 | - | the construction's baseline: out of memory at 96 GB (every wav3 probe: 5.9M-41M variables, m 172k-289k); the damped one resubmitted at 400 GB, 32 cores |
| wav3 undamped | deg_Q [0 1 1], none (dD 1) | 18,520,484 | 269,230 | - | running (size only) |
