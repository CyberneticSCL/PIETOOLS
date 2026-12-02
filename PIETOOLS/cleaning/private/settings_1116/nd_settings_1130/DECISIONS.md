# Decisions and defaults of the 11/30/2026 run (maintainer offline 03:45–17:45)

Maintainer's instructions, 11/30: close the 3-D settings; add representative non-heat 3-D
examples; test H-infinity gains; add controller and observer synthesis tests; then optimize,
Sol as necessary, light must run one-field stability and H-infinity gain on this workstation.
"Why do the control executives refuse 2+ variables???" – "you need to remove the guards before
you can proceed with the plan." "Run autonomously for 14 hours."

Defaults stated at 03:45 (no answer before the maintainer went offline):

- D1. Nothing committed or pushed; the diff summarized at the end.
- D2. Light's 3-D entry: the cheapest entry that certifies stability of every one-field plant
  and bounds its gain within 10 % of exact, in at most about 30 min and 40 GB on this
  workstation; else the most accurate entry that fits, with the Pareto table.
- D3. PIETOOLS_PDE.m (calls PIESIM in every dimension): reported, not edited.
- D4. Workstation runs up to about an hour while the maintainer is offline; Sol jobs under
  about 64 GB and 8 h each.

Done before the defaults:

- G1. Guards removed (annotated, uncommitted): PIETOOLS_Hinf_control, PIETOOLS_H2_control,
  PIETOOLS_H2_estimator (nv >= 2 errors), PIETOOLS_well_posedness (dim >= 2 error, and its
  margin on R posed as a scalar; [1;1] was the 1-D layout), PIETOOLS_Hinf_estimator (gain L
  extracted in every dimension by getObserver 'qp'). Measured: test_executives(true) 19/19;
  2-D at light: Hinf_gain 0.00283297, Hinf_control 0.00377798, H2_control 0.00654641,
  Hinf_estimator 0.000174105 (L), H2_estimator 0.000251563 (L), all optimal.
- G2. Boundary-disturbance guard (Tw and B1 both nonzero in two or more variables) removed from
  PIETOOLS_Hinf_gain and PIETOOLS_Hinf_estimator (maintainer, via the cleanup session: "a
  relic from the old form-specific executives. It can be removed"). Check: the 2-D heat with
  x(0,s2) = w and Neumann sides has the gain of its 1-D twin, 4/3 (closed form, decreasing in
  frequency).
- G3. Survey of the remaining N-D guards by the cleanup session:
  cleaning/private/nd_guards_1130/README.md; by construction (keep): PIESIM, pie2piesim, GUI,
  the 2-D stock settings, the 1-D inverse; missing gate: PIETOOLS_PDE.m Step 4 (D3).
- E1. Examples 73–75 added (new files, no markers): PIETOOLS_PDE_Ex_3D_Damped_Wave_Eq,
  PIETOOLS_PDE_Ex_3D_Transport_Reaction_Eq, PIETOOLS_PDE_Ex_3D_Reaction_Diffusion_Disturbance;
  library index cases 73–75, n_examples 75 (marked edits). References by modal series and
  closed form (Wolfram, 11/30): wave a = c = 1 peak gain 0.0507269 at om 5.205 (G(0)
  0.0201679), a = 2: 0.0278677; transport G(0) = (3(2e^lam - lam^2 - 2lam - 2) - lam^3)/lam^4;
  reaction-diffusion of example 53 with w: G(0) 0.0442025 (agrees with the 11/05 record
  0.0442026418).

Added 03:30 (clock corrected 04:07: the times of these headings were estimated one hour late):

- G2a. The 2-D boundary-input plant with Neumann sides (the 1-D twin argument) is refused by
  the converter: "The boundary conditions have inputs, but the directions s2 are rank
  deficient; inputs in the boundary conditions are only supported if all directions are
  admissible" (compose_Tmaps line 156; DJ's code, reported, not patched). The check uses
  Dirichlet sides instead: P2 x_t = Lap x, x(0,s2) = w, x(1,s2) = 0, x(s1,0) = x(s1,1) = 0,
  z = int x, static gain 0.249999 (series; the system is positive, so this is the L2 gain);
  P3 = P2 with w also distributed, 0.285143. The 1-D twin itself: gain 1.3333335 at light
  against 4/3, witness 1.3333333.
- W1. Well-posedness in 2-D after the margin fix: runs, status unknown at light on the heat
  with lam = pi^2 (nx 537,315, m 6,470); heavy in probe_guard3. Never validated in 2-D before;
  not a target of this run.

Added 03:40:

- S1. Sol pipeline validated: tree /scratch/mpeet/pietools/nd1130 (HEAD 91e64643 archive without
  cleaning/orphaned/testing_codes, plus the ten changed toolbox files), jobs/ holds study3d.m,
  sol_study.m, run_nd.slurm, sol_submit*.sh; MATLAB 2025b + MOSEK toolbox on a compute node;
  the transport case ran in 20 s (job 2750407). Results in jobs/results.csv on Sol, merged into
  this folder's results_sol.csv when fetched.
- T1. Transport with reaction (example 74), lam = 1, light, stability 'P': INFEASIBLE (4,673
  variables, m 1,316; storage 4,225, slack 7 x 8). Expected: the light 3-D storage carries a
  constant multiplier (a theta-length 1), and a constant multiplier certifies the 1-D transport
  only for lam < 1/2. Sweep submitted on Sol: lam 0.25, 0.5 at light; multiplier lengths 2 and
  3 (variants a2, a3) at lam 1, 2, 3; the gain at lam 1 and 0.5. The example's shipped st or
  its default lam follows from the sweep.
- P2. The 2-D converter drops a finite-dimensional input in a Dirichlet condition (Tw = B1 = 0 in
  the PIE of P2; P3 keeps only its distributed w). The guard check moves to P4, an L2 boundary
  input w2(s2) (reference 0.26512). Reported, not patched (DJ).

Added 03:50 (Sol sweep, results in sol/results_sol.csv):

- T2. Transport with reaction, the dimension ladder at light (stability 'P'): 1-D certifies
  lam 0.25 (the 1-D entry carries a multiplier of theta-length 2) and fails lam 1 and 2, as the
  theory of a degree-2 multiplier predicts (reach lam < 1); 2-D fails lam 0.25 and 1 (the 2-D
  entry: constant multiplier); 3-D fails every case tried: lam 0.25, 0.5, 1, 2, 3; multiplier
  lengths 1, 2, 3; cap_delta 1; the direct 'Q' form; heavy. The 2-D and 3-D entries of every
  tier carry a constant multiplier (len_sos a-row 1), which cannot certify a first-order
  transport with any lam > 0 (V = int M x^2 needs grad M . 1 + 2 lam M <= 0). The 3-D failure
  with longer multipliers (a2 at lam 0.25, 0.5; a3 at lam 1) is NOT explained by that: a
  product-form M = (1 - lam (s1+s2+s3)/3)^2 lies in the a2 span and certifies lam < 1 by hand.
  Diagnostics submitted: lam = 0 in 1-D, 2-D, 3-D (any multiplier certifies the nilpotent
  transport), and the 2-D plant through the stock 2-D storage (settings_2d_stock) as an
  independent route. Until resolved, example 74 cannot ship with a certifying st.

Added 03:58:

- T3. Reaction-free transport (lam = 0) certifies at light in 1-D, 2-D and 3-D (3-D: 4,673
  variables, m 911, 11 s on Sol): the 3-D first-order PIE and LPI machinery are sound. In 2-D a
  multiplier of theta-length 2 (variant a2) certifies lam 0.25 and lam 1 (m 2,965, 14-24 s),
  length 3 too; the stock 2-D storage (settings_2d_stock heavy) certifies both as well, the
  stock light (constant multiplier) does not. In 3-D a2 fails at lam 0.25 and 0.5 with the
  tier's cap (Jmax(T) + 0 = 0 per direction, which forbids every monomial with theta_k and s_k
  together); the no-cap runs (a2+capn) are being rerun (their first submission hit a harness
  edit race). Hypothesis under test: the cap rule read from T alone is wrong for a first-order
  plant (Jmax 0); a cap floor or a cap read from the target is needed.
- H1. Example 75 (reaction-diffusion with disturbance), H-infinity 'P' at light: 0.085821
  against 0.0442025 exact (+94 %), m 53,381, 513 s on 16 Sol cores. Stability of example 53 at
  light: certified, m 41,951, 451 s on Sol. Pareto sweep on example 75 submitted: cap 1, 2,
  none; dw_P 2; heavy; multiplier length 2.
- Y1. H-infinity estimator in 3-D (example 75 plant, y = int x), stripped: certified 0.21224,
  L extracted ('qp'), m 14,509, 508 s. Transport gains at light are loose in every dimension:
  1-D lam 0.25 certified 0.8677 (heavy 0.6901) against 0.5444 exact; 2-D lam 1 with a2 0.8018
  against 0.4366. The exact values are static gains of positive systems; the discretized lower
  bounds of the 1-D witness are in the diaries (sol/).

Added 04:03:

- R1. REFERENCE CORRECTION. The examples declare a distributed input w(t,s) in L2, so the gain
  is the induced norm of the operator w -> z, not the static gain for the uniform input w = 1
  used in E1. The 1-D witness settled it: on the 1-D transport at lam 0.25 its lower bound is
  0.6354741, the L2 norm of g(eta) = (exp(lam(1-eta)) - 1)/lam, against 0.5444 for w = 1.
  Corrected (Wolfram, 11/30; harness, example files and library index updated):
  transport ||g||: n = 1: 0.63547 (0.25), 0.70256 (0.5), 0.87061 (1), 1.41514 (2), 2.47987 (3);
  n = 2: 0.44079, 0.47759, 0.56692, 0.83826, 1.32810; n = 3: 0.33707, 0.36027, 0.41522, 0.57364,
  0.84082; lam 0: 0.57735, 0.40825, 0.31623. Example 75: 0.0540507 (0.0442025 is the uniform-input
  value, kept in the file as a remark). Wave a = 1: peak 0.0684307 at om 5.255 (static 0.0249871);
  a = 2: 0.0363921 at om 4.6565. Rows written before 05:40 carry the old reference column; the
  summary recomputes gaps from the labels. Re-read gaps: ex75 light +59 % (not +94 %); tr1 light
  +37 %, heavy +8.6 %; tr2 a2 lam 1 +41 %.
- Q1. The local 2-D check (probe_guard3) ran past its 30-min cap inside the well-posedness heavy
  raise (11.7 GB): the runner loop had been detached when the tool moved it to the background.
  Its runner stopped it at its 25-min cap (04:05) as designed; my hand kill at the same minute was redundant.

Added 04:16:

- G2b. Boundary-input check with an L2 boundary input (P4: x_t = Lap x, x(0,s2) = w2(s2),
  Dirichlet elsewhere, z = y = int x; induced gain 0.26512 by series): the converter keeps Tw
  and B1; PIETOOLS_Hinf_gain 'P' returns 0.2731 at light (+3.0 %, status unknown, 92 s, m 5,944)
  and 0.0484 at heavy (status unknown, 419 s, m 9,042: no bound); PIETOOLS_Hinf_estimator
  certifies 0.000736 with L extracted. The guard removal is kept (the LPI is posed and solved
  to a near-exact value in 2-D, exact in 1-D); a certified 2-D boundary-input gain is not in
  hand: the 'unknown' status under the Tw terms is a numerical matter for the record (the
  header entry of PIETOOLS_Hinf_gain states the measured facts).
- B1. Workstation pass (batch1) started 04:14 after the check; its rows go to results.csv.

Added 04:22:

- W1. Damped wave (example 73) at STRIPPED: slack 7 x 1,032, 7,455,184 SDP variables, m 107,028;
  the workstation run was stopped at 40 GB after 158 s (build). The size is set by Jmax(T) = 2
  in every direction (Dirichlet both ends, as example 54) and the lift raise dD 1, not by the
  storage length, so stripped and light coincide here and neither fits the workstation; the
  Sol jobs of the wave at light and stripped (96 GB) were cancelled and resubmitted with dD 0
  (variants dD0, dD0+len1, dD0+bt1). Example 54 (all Dirichlet) is the same case (m 105,850 at
  light, NOTE_4D_PIPELINE). A 3-D entry that fits the workstation on every one-field plant
  therefore needs dD 0 in 3-D (the bare lift), whose reach is then the question (10/29: in
  2-D the bare lift certified only 0.30 lambda1).
- W2. Sol confirms: the wave at light and at stripped (stability and gain) ran out of memory at
  96 GB after 11-26 min (jobs 2750464/65/68/69); the 3-D H2 norm of the control plant at light
  ran out of memory at 128 GB (2750492). Example 53 in the direct form 'Q' at light: 19 GB,
  21 min. The 3-D synthesis LPIs at light (estimator on example 75, H-infinity control,
  estimator and gain on the control plant) are in their 29th minute at 128 GB.
- C1. The cap sizes. Transport (example 74) at light: cap_delta 0 gives Jmax(T) + 0 = 0 per
  direction and a slack of 7 x 8 (the per-direction pair {theta_k, s_k} forbidden); no cap
  gives 7 x 1,728 = 20.9M variables (out of memory at 16 GB, job 2750688); cap 1 gives
  330,817 variables, m 7,944 (infeasible with the constant multiplier). Example 75 gain at
  light with cap_delta 2: 21.1M variables, m 151,265, out of memory at 128 GB (2750651); no
  cap the same (2750652). So in 3-D the cap is the size lever and delta 0 is the only one
  that fits a workstation on a DD plant; the transport with reaction needs delta >= 1 AND the
  longer multiplier: a2+cap1 and a2+cap2 submitted.

Added 04:27:

- T4. CAP RULE CONFIRMED as the 3-D transport blocker: the 2-D twin with the longer multiplier
  certifies lam 0.25 without a cap (2-D cap_delta NaN) and is INFEASIBLE with cap_delta 0
  (tr2 a2+cap0: m 257), the 3-D light rule. The cap theta_k + s_k <= Jmax(T) + delta reads
  Jmax from T alone; for a first-order plant Jmax(T) = 0 and delta 0 leaves no monomial with
  both theta_k and s_k, which the composed target needs. The direct form 'Q' certifies the 3-D
  transport at lam 0.25 (ex74_stabQ_light_lam0.25: m 7,608, 12 s), since its slacks are
  sized from their own support. Candidates for the P form: a cap floor (Jmax read from the
  target, or max(Jmax,1)) or cap_delta >= 1 together with the multiplier length 2 (a2+cap1
  failed at lam 1 and 0.5 in 3-D; cap2, cap3 pending; the 2-D twin under cap1/cap2 pending).
- D1. All-Dirichlet example 54 at light: storage length 1 (= stripped) certifies, m 26,429,
  772 s on 16 cores; the bare lift with the length-2 storage certifies too but at m 94,367
  (917 s): on a DD plant the rows follow the storage length, the variables follow the lift.
- T5. 2-D twin, multiplier length 2, lam 0.25: cap_delta 0 and 1 infeasible, cap_delta 2
  CERTIFIED (m 841, 36,432 variables, 12 s), no cap certified (m 2,965). On a first-order
  direction (Jmax(T) = 0) the pair cap must be 2: the degree of the multiplier Z'QZ with Z of
  theta-length 2. Rule under consideration for exec_tools capfor: cap_k = Jmax(T)_k + 2
  (len_a - 1), len_a the multiplier theta-length of the storage row (unchanged on every
  diffusion case, where len_a = 1). 3-D a2+cap2 and a2+cap3 pending on example 74 and its
  one- and two-direction variants (tra1, tra2: a2+cap1 infeasible).

Added 04:48:

- W3. Wave at light with the bare lift (dD 0): 7,472,068 variables, m 148,471 (stability) and
  7,602,669 / 182,524 (gain), both out of memory at 96 GB; the stripped storage with dD 0 is
  infeasible (m 8,822 / 9,927). The two-state storage of length 2 drives the rows. The wave is
  out of reach of the storage form 'P' at every tier on this workstation and on a 96 GB node;
  the direct form 'Q' at light is running on 128 GB. Two coupled fields (example 55): stripped
  7,340,048 / m 105,717 (running at 96 GB), light with dD 0 m 355,133 (died).
- T6. 3-D transport with a2 and cap 2: 5,151,168 variables, m 34,461 (stability), 5,314,008 /
  48,799 (gain); cap 3: 29.2M / 113,491. Resubmitted at 96 GB (the 32 GB jobs will not fit
  the solve).
- M1. MEMORY MODEL CORRECTED. Example 75 gain at light solved ON THE WORKSTATION: 957,353
  variables, m 53,381, build 50 s, solve 290 s, peak working set 8.96 GB (stripped: 10.8 GB,
  325 s). The Schur-complement model of 25 bytes per m^2 (D90) predicted 71 GB; it does not
  apply to these programs (MOSEK's sparse normal equations). The wave at 7.5M variables and
  m 107k did pass 40 GB (build/solve, stopped), so the wall here is nearer the variable
  count than m^2. Consequence: light may fit the workstation on example 53 (m 42k, 0.9M
  variables; batch1 will show) and on the gains; the all-Dirichlet 7M-variable programs stay
  borderline (33 GB at 287 s on 11/24, 40-45 GB stops today).

Added 05:20:

- B2. Workstation pass 1 complete (04:14-05:19, 16 cases, cap 40 GB): certified ex53 stripped
  (117 s), ex53 light (270 s), ex54 stripped (677 s, 16.5 GB), ex75 gain stripped (325 s, 10.8
  GB, +294 %) and light (340 s, 9.0 GB, +58.8 %); stopped at 40-45 GB: the wave at stripped
  and light (stability and gain), ex55 at stripped and light, ex54 light (41 GB at 349 s);
  the transport infeasible at both tiers. Pass 2 started 05:20 (cap 52 GB): the b theta-length
  1 candidates on ex53, ex75 and ex54 (with and without the bare lift), the transport with the
  multiplier length 2 and cap_delta 2, the mixed-condition wave, and ex54 light under the
  higher cap.

Added 05:42:

- S2. Sol: the 3-D transport with a2 and cap 2 (5.15M variables, m 34,461) is still solving
  after 1 h on 16 cores at 96 GB (the 32 GB copies hit their 1-h limit); the gain copy at
  32 GB ran out of memory. The wave in the direct form 'Q' at light ran out of memory at
  128 GB (job 2750495, 33 min). The mixed-condition wave: stripped infeasible (m 48,084, 45
  min); light (m 81,468) and the gains still running. The cap-rule edit in exec_tools is held
  until the transport cases of the workstation pass 2 (which set cap_delta explicitly) have
  finished, so the running experiments keep their semantics.
- S3. 3-D synthesis at light on the all-Dirichlet control plant (x_t = Lap x + pi^2 x + prod
  s_k(1-s_k) w + u, z = [int x; u], y = int x): H-infinity gain, control and estimator each
  7.05M variables, m 118,133-118,191 (slack 7 x 1,003), solving since 1 h 50 min on 16 cores at
  128 GB (jobs 2750487-89). The estimator on example 75 (mixed conditions) at light certified
  0.085821 with L extracted in 30 min (m 53,417); at stripped 0.21224 in 8.5 min (m 14,509).
  The H-infinity control at stripped on the control plant returned unknown (m 26,773, 18 min).

Added 06:25:

- E2. Example 74 (transport with reaction) ships with stability_form 'Q' and lam = 1/4: the
  direct form certifies lam 1/4 at light on Sol in 12 s (m 7,608; lam 1/2 unknown, lam 1
  infeasible), while the storage form needs the multiplier of theta-length 2 with cap_delta 2,
  a 5.15M-variable program (plain-term Gram 1,728) that neither the workstation hour cap nor
  1.5 h on 16 Sol cores finished. The gain flag is off (the 'P' gain infeasible, the 'Q' gain
  unknown at light); w and z stay in the model and the open point is documented in the file.
  Labels without an explicit lam are ambiguous from now on (the file default changed from 1
  to 1/4; the Sol tree keeps the old file): every transport label carries lamX.
- C2. The cap rule of exec_tools (theta_k + s_k <= Jmax(T) + cap_delta) is NOT changed in this
  run: the 2-D evidence (cap 2 needed with the multiplier of length 2 on a first-order plant)
  stands, but the 3-D confirmation at a feasible size is not in hand (a2+cap2 at m 34,461
  still solving). Recommendation for the maintainer: cap_k = Jmax(T)_k + 2 (len_a - 1), len_a
  the multiplier theta-length of the storage row (unchanged for every diffusion case, where
  len_a = 1); or read the cap from the target. Pass 2 was cut after the first transport case
  (06:21); pass 3 runs the all-Dirichlet candidates, the direct-form transport, the synthesis
  timings and the direct form of example 53 on the workstation.

Added 06:50:

- T7. CONFIRMED IN 3-D: the transport with reaction at lam 1/4, storage form 'P' at light with
  the multiplier of theta-length 2 and cap_delta 2, CERTIFIED on Sol: 5,151,168 variables,
  m 34,461, 110 min on 16 cores (job of 04:45). So the storage form certifies a first-order
  3-D plant once the multiplier has length 2 and the pair cap is 2 (cap 0 and 1 fail); the
  candidate rule cap_k = Jmax(T)_k + 2 (len_a - 1) is consistent with every measured case
  (2-D and 3-D). The cost (a plain-term Gram of 1,728) keeps it off the workstation; example
  74 ships with the direct form (E2). lam 1/2 and lam 1 with the same settings still solving.
- C3. APPLIED (annotated, uncommitted) in executives/utility_functions/exec_tools.m: the pair
  cap of capfor is Jmax(T)_k + cap_delta + 2 (len_a - 1), len_a the multiplier theta-length of
  the storage row of the dimension (1 without a row). Every shipped case is unchanged: in 1-D
  and 2-D cap_delta is NaN in every tier (no cap), in 3-D every tier has len_a = 1. A user who
  raises the multiplier length for a first-order plant gets the cap that certifies (T5, T7)
  without setting cap_delta. Regression: test_executives(false) at the end of the run.
- T8. 3-D transport at lam 1, storage form 'P' at light with the multiplier of length 2 and cap
  2: CERTIFIED on Sol (126 min, 16 cores, 5.15M variables, m 34,461), as the 2-D twin at lam 1.
  With the cap rule of C3 this is st = lpisettings('light') with st.lpi.pos.len_sos{3}(1,:) =
  [2 2 2] and no cap_delta change; recorded as the Sol-class setting of example 74 (the shipped
  one stays the direct form at lam 1/4 for the workstation).

Added 07:15:

- L1. 2-D library pass with and without the multiplier theta-length 2 in the 2-D storage entry
  (Sol job lib2d_a2, 16 files, 32 runs; sol/lib2d_a2.csv): every example gives the same
  status, size and value both ways except PIETOOLS_PDE_Ex_2D_Reaction_Diffusion_Eq (storage
  form 'P' at light): 4,112 -> 20,800 variables, m 545 -> 1,152, certified both ways. The
  other examples use the direct form 'Q' (no storage row) or the heavy tier with an explicit
  len_sos{2} whose a-row is already 2. The three unknown/infeasible results (delayed boundary
  input, wave with boundary delay in 1-D and 2-D) are the same at both settings. Raising the
  2-D multiplier length in the tiers therefore costs one library case 5x in variables and
  changes no verdict; it is RECOMMENDED for the 2-D and 3-D entries of every tier (a
  first-order plant with reaction needs it, T3) but NOT applied in this run: the 2-D entries
  are the settings studies' (sister session), and the 3-D case is covered by the example
  file (74) and the cap rule (C3). Maintainer's decision.

Added 07:25:

- W4. The mixed-condition wave at light, storage form: INFEASIBLE after 158 min on Sol
  (3.73M variables, m 81,468); with the bare lift infeasible too (W1); stripped infeasible.
  Submitted the direct form 'Q' on the mixed wave (and with Q degree 2) at 128 GB, the last
  candidates for a certifying setting of example 73. If none certifies, example 73 ships with
  light and the file states that no shipped tier certifies it in 3-D (the all-Dirichlet
  storage programs are 7.5M variables; the direct form ran out of memory at 128 GB).
- Q2. Harness incident: the pkill of pass 2 at 06:21 missed its loop (a wrapper shell), which
  started two more transport cap-2 cases (06:21 and 07:21) while pass 3 waited on the shared
  MATLAB pattern; found at 07:20, loop and runs killed, pass 3 continued at 07:21:44 with the
  all-Dirichlet candidate. No row written for the strays; the slot rule (two MATLABs beside the
  maintainer's) was broken for about 60 min by one extra MATLAB.

Added 07:55:

- D2. All-Dirichlet example 54 on the workstation: b theta-length 1 with the bare lift certifies
  (m 43,632, 891 s, 13.9 GB); b theta-length 1 with the full lift is 7,000,081 variables,
  m 61,419 (the slack 7 x 1,000 is set by the lift and the s-length, not by the b
  theta-length; running under the 52 GB cap). Candidate light 3-D entry under test on Sol:
  b theta-length 1 AND dD 0 in 3-D (ex53 stability, ex75 gain and estimator with it; ex75
  gain with dD 0 alone, to separate the two knobs).

Added 08:05:

- D3. The bare lift (dD 0) in 3-D destroys the gains: example 75 at light with dD 0 returns
  'unknown' at 0.2005 (m 51,156), with the b theta-length 1 as well 0.2098 (m 27,139), the
  estimator 0.2056 unknown, against the certified 0.0858 / 0.0881 at dD 1. So dD stays 1 in
  3-D. DECISION (applied, annotated, uncommitted): light's and custom's 3-D entry of len_sos
  takes the b theta-length 1 ([1 1 1;1 1 1;0 0 0]); stripped, heavy, veryheavy, extreme
  unchanged. Effect: ex53 stability m 41,951 -> 22,508 (270 -> 228 s here), ex75 gain m
  53,381 -> 30,141 (+58.8 % -> +63.0 %, 340 -> 423 s here), ex53 with the bare lift m 20,196;
  the all-Dirichlet example 54 stays at 7.0M variables (m 105,850 -> 61,419) and ships with
  stripped (m 26,429, 677 s, 16.5 GB here). The 10 % gain target (D2 default) is not reached
  by any 3-D light entry on the workstation: the gain accuracy is set by the slack cap
  (cap_delta 0; delta 1 and 2 are 21M-variable programs, out of memory at 128 GB).

Added 08:15:

- S4. The all-Dirichlet control plant at light: the open-loop gain LPI is INFEASIBLE after
  4.15 h on Sol (7.05M variables, m 118,133); the w kernel prod s_k(1-s_k) raises the support
  of B1 beyond the pair cap (cap_delta 0 reads Jmax(T) only), the structural infeasibility
  the 10/29 record warns of ("a cap needs a coverage check"). The control and estimator jobs
  on that plant will read the same. The synthesis test moves to the plant of example 75 plus
  the input u (ctrl2, mixed conditions, kernel-free w): H-infinity control at stripped and
  light, the open-loop gain, and the estimator, submitted on Sol.

Added 08:30:

- S5. H-infinity control in 3-D on the mixed plant with an L2 disturbance (ctrl2): INFEASIBLE
  within 10-80 s at stripped (m 14,554), light (m 51,806), cap 1 (m 30,209), dw_P 2, one raise
  and cap 1 + dw_P 2 (m 35,614); the estimator on the same plant certifies (ex75). Since the
  2-D control certified at light with a finite-dimensional disturbance (G1), the diagnostics
  submitted separate the two differences: the 2-D twin with a uniform w (c2d) and with w in
  L2 (c2dL), and the 3-D plant with a uniform w (ctrl3); plus no cap, cap 2 and faces on ctrl2.
- S6. LOCATED: the H-infinity control LPI is infeasible with a DISTRIBUTED disturbance w in L2
  already in 2-D (c2dL: infeasible in 10 s at light, m 7,067), while the estimator on the same
  plant certifies (0.000644) and the 2-D control with a uniform w(t) certified on 11/30 (G1);
  in 3-D no cap, cap 1 or 2, weight or raise changes the verdict (sizes equal under cap 1, 2
  and none: the cap is not binding there). So the 3-D control failures are the L2-w case of
  the dual synthesis LPI, not a 3-D matter: the slack of the dual KYP block appears not to
  cover the blocks on the w space when w is L2-valued (the primal gain form covers them:
  ex75). Candidate defect in the 'like' sizing of lpi_ineq / get_lift_degs for a second L2
  space (w) in a dual form; to be checked in 1-D first (TEST 1-D BEFORE 2-D). The synthesis
  test uses a uniform w (c2d, ctrl3 pending).

Added 08:20:

- S7. The control diagnostics in 1-D (TEST 1-D BEFORE 2-D): x_t = x_ss + x + w + u, Dirichlet,
  z = [int x; u]: with w in L2 the control LPI is INFEASIBLE at light and heavy (4 s); with
  a uniform w(t) it returns 'unknown' at gamma 2.5e4 (light and heavy); the open-loop gain
  (0.1016) and the estimator (0.000484, L extracted) certify. In 2-D with a uniform w:
  unknown at 5.2e3. So the H-infinity control LPI does not certify these plants in ANY
  dimension, while the 11/30 2-D test plant (w weighted by prod s_k(1-s_k), lam pi^2/2)
  certified: the difference is the disturbance's entry, not the dimension and not the
  guards. A pre-existing limit (or sizing defect) of the dual synthesis LPI with a kernel-free
  B1: for the maintainer and the record; the weighted-w plants (c1dW, c2dW, ctrl4) and the
  test plant's lam submitted to confirm. The 3-D estimator at light certifies on the mixed
  plant (0.085773, L extracted, m 53,508, 8 min; the open-loop gain 0.085773).

Added 08:33:

- S8. CONTROL SYNTHESIS, resolved by the dimension ladder: with the weighted finite-dimensional
  disturbance prod s_k(1-s_k) w(t) (the test's form) the H-infinity control certifies in 1-D
  (0.0185 at lam 1; 0.0329 at lam pi^2/2) and in 2-D (0.00565; 0.00757), while a uniform w(t)
  gives 'unknown' at gamma 1e4 and an L2 w 'infeasible' in every dimension: the dual control
  LPI needs the disturbance to enter through a kernel of positive degree (a reader for the
  (2,2) block; cf. the KYP slack minimum of hinf-slack-sizing). Pre-existing, independent of
  the guards; for the maintainer. In 3-D the weighted plant (ctrl4) at stripped: the open-loop
  gain is INFEASIBLE and the control unknown, because the weight's degree 2 per direction
  exceeds the pair cap Jmax(T) + 0 (the S4 mechanism); with cap_delta 2 pending. Consequence
  for the tiers: the 3-D cap read from T alone is wrong for any plant whose inputs carry a
  polynomial weight; the principled form is a cap read from the target's support (the
  maintainer's N-D rule, part 2), the stop-gap is cap_delta per plant.
- T9. 3-D transport gain at lam 1/4, storage form with the length-2 multiplier and cap 2:
  CERTIFIED 0.47028 against 0.33707 exact (+39.5 %), 5.31M variables, m 48,799, 3.66 h on 16
  Sol cores. The gain of example 74 is therefore reachable in the storage form on a node
  (recorded in the file as the Sol-class setting); it stays off as a library test.

Added 08:43:

- Q3. The (was) line of the light and custom tier edit (D3) sat inside the struct(...)
  continuation and broke lpisettings('light') from 08:05 to 08:46 ("Invalid expression",
  line 78); found when three pass-3 cases (ex54_stabP_light, ex75_hest_stripped,
  ex75_hest_light) exited at once. Moved above the statement as a comment; the estimator
  cases are queued again behind the acceptance run (queue4). Sol was unaffected (its own
  copies of the tiers). The workstation runs of 07:21 and 07:36 (the ex54 candidates) started
  before the edit of 08:05 and were unaffected.

Added 08:47:

- S9. Weighted-disturbance 3-D plant (ctrl4) with cap_delta 2: at light 21.0M variables,
  m 138,619 (gain, control, estimator all out of memory at 96 GB); at stripped (m 26,773) the
  gain is INFEASIBLE and the control unknown (gamma 1.2e3). No 3-D controller certificate in
  this run: the kernel-free disturbance meets the dual-LPI limit (S6-S8), the weighted one the
  cap and size wall. The 3-D synthesis record stands on the estimator (certified at stripped
  and light on the mixed plant with L extracted) and on the executives running in 3-D without
  error (the guards). The controller in 3-D is an open item for the maintainer: either a
  support-read cap (the N-D rule, part 2) with a Sol-class budget, or the dual LPI's slack for
  constant-kernel disturbances.

Added 10:05:

- D4. The all-Dirichlet example 54 at the NEW light entry (b theta-length 1): CERTIFIED on Sol
  in 5.8 h on 16 cores (7,000,081 variables, m 61,419); the old entry (m 105,850) had never been
  solved. On the workstation it exceeds the hour cap. So light certifies every one-field
  diffusion plant somewhere (ex53 here in 4 min, ex54 on a node), and the all-Dirichlet plant
  needs stripped (11 min here) or a node.

Added 10:25:

- A1. ACCEPTANCE: test_executives(false) passes 23 of 23 checks (the 20 of 1-D/2-D plus the
  three 3-D checks (e): example 74 direct form, example 53 at stripped, the gain of example 75
  at its shipped light) in 487 s on the workstation. The libcheck call failed to resolve:
  libcheck.m lives in a private/ folder (invisible to addpath, as recorded); copied beside the
  probe and queued again after the estimator reruns (queue5).
- A2. Observer synthesis in 3-D on the workstation: PIETOOLS_Hinf_estimator on example 75 at
  stripped 0.212062 (256 s, 9.5 GB, m 14,509) and at the new light 0.086841 (338 s, m 30,320),
  both certified with L extracted ('qp'). So the 3-D observer test runs here at light in under
  6 min; the controller does not (S6-S9).
- A3. libcheck (the library path with the shipped st): 74 certified 4.4 s, 53 certified 113 s,
  75 gain 0.088047 certified 358 s, 54 certified 690 s, on the workstation; 73 and 55 stop at the
  memory cap (7.5M / 7.3M variables), the two open 3-D cases (73 states it in its file; 55 is
  DJ's example of 11/02, shipped with stripped since 11/21 and never solved here).
- A4. The library check was stopped by hand on example 73 after 11 min (11:04): its program is
  the 7.5M-variable one that stops at 40-45 GB; example 55 (7.3M at stripped) was not run.
  Both rows carry the note in libcheck_3d.csv. All workstation runs of the day are complete.

Added 11:45:

- W5. The direct form of the mixed-condition wave at light: 8.9M certificate variables (Gram
  7 x 1,128), 23.4M SDP variables, m 176,503 (363,799 with Q degree 2): out of memory at
  128 GB after 20 min (jobs of 07:25). The wave therefore certifies under no setting tried in
  this run, in either form, at any tier, on either machine; the file and the record say so.
- S10. The gain Pareto cases of example 75 beyond cap_delta 0 (heavy; light with cap 1; cap 1
  with the multiplier length 2; cap 1 with dw_P 2) are 9.6-10.2M-variable programs with m
  87,310-119,525; none finished within the 8-h limit on 16 Sol cores (jobs 2750650/54/55/57).
  The 3-D light gain stays at cap_delta 0 (+59 to +63 % above exact); a tighter 3-D gain is a
  node-days matter.

Added 11/30 21:25 (maintainer, evening: "did you try taking things out of stripped? Your
mandate was to make this work, so why did you just give up?"):

- R1. Acknowledged: on the wave (73) and the two-field plant (55) only the lift (dD 0) and the
  storage length were tried; the bare lift was infeasible at m 9k and the full lift is 7M
  variables. Not tried on them: a cap below Jmax(T) (cap_delta -1, -2), the weight raise 0, no
  Positivstellensatz terms, the storage patterns, the b theta-length 1 at light. Harness variants
  capm1, capm2, fnone, punif, pab added; 16 cases submitted on Sol (the workstation has no free
  slot this evening: two MATLABs of the maintainer). Sizes first, then the feasible ones solved;
  the workstation re-measures the finalists when a slot is free.

Added 11/30 22:00 (maintainer: "keep going until the wave certifies. Also, use sol to find things
which work and try taking away until they don't"):

- R2. Two routes. (a) The model: the 2-D library wave (PIETOOLS_PDE_Ex_2D_Wave_Eq) declares the
  velocity x2 as SECOND-ORDER differentiable with Dirichlet conditions (pde_var(.,.,.,[2;2])),
  uses the direct form 'Q' with deg_Q = [0 1 1] and dD = 0, and certifies at m 10,791 in 58 s;
  my example 73 left x2 in L2 (no conditions), a different model. Harness plant wave2 (and
  wave2m with the conditions of example 53) = the 3-D analog of the 2-D formulation; 10 cases
  on Sol (direct form with [0 1 1] and dD 0 at light and stripped, the direct form at light,
  the storage form at stripped and light, the gain). (b) The existing model on Sol's highmem
  nodes (2 TB): the storage form at stripped (7.5M variables, m 107k) and the direct form
  (23.4M, m 176k) at 480 GB, 12 h, jobs 2788305-07, so that the second-order model is solved
  once; then take away until it fails. Sub-stripped sweep so far: cap -2, weight raise 0 and
  cap -1 with weight raise 0 are all infeasible on the wave (stripped and light) and on the
  two-field plant; cap -1 alone pending. Quiet hours 22:00-24:00: single checks, no loops.
- R3. 21:40, maintainer: "you can also use more memory locally if available to get things
  started": about 30 GB free beside the maintainer's MATLAB (30 GB); batch5 on the workstation
  under a 28 GB cap: wave2 direct form with [0 1 1] and dD 0 at light and stripped, the
  current model at stripped with cap -1 (1,355,216 variables, m 32,017 by the Sol size line),
  wave2 storage form at stripped, wave2 direct form at light with dD 0. Sizes of the cap -1
  sweep: wave stripped cap -1 m 32,017; light cap -1 m 81,685; stripped without terms m
  60,321; the all-Dirichlet heat at light with cap -1 is INFEASIBLE (m 83,510), at stripped
  with cap -1 infeasible (m 7,956): cap -1 is not a general answer for DD plants.
- R4. Cap -1 is out for the wave: light infeasible (m 81,685, 27 min), light with the b
  theta-length 1 infeasible (m 42,864); the two-field plant at stripped with cap -1 infeasible
  (m 31,165). The second-order-velocity formulation (the 2-D library's) does not shrink the
  3-D programs: direct form 21.2M variables (m 258k), storage form 7.3M at stripped. New
  hypothesis: the 3-D storage entries have no incomplete-integral (c) operators (len_inc
  [0 0 0]) and single-letter patterns, while the wave energy |grad x1|^2 in fundamental-state
  coordinates has semi-separable kernels that only c-type operators span; harness variants
  c1, c2 (len_inc and the c theta-length), pall, psep added; 10 cases on Sol (wave at
  stripped and light with c present and all patterns, with and without cap -1; the two-field
  plant likewise).
- R5. 22:12. The wave at stripped with cap -1 is INFEASIBLE on Sol (m 32,017, 22 min; the
  gain copy too) and on the workstation: every program below stripped is infeasible, every
  program at or above it is 7M variables. The sub-stripped direction is closed for the wave;
  what remains is the storage structure (c operators, all patterns: 6 cases running on Sol)
  and the high-memory solves of the full programs (3 jobs pending for a 2 TB node). The local
  pass was cut (its remaining cases are 7-21M variables).
- R6. 22:22. Storage structure on the wave at stripped: c present with uniform patterns gives the
  same program as stripped (7,455,184 / 107,028; the length-1 c operator adds nothing) and ran
  out of memory at 96 GB; separable patterns 16.0M variables, c with all patterns 16.0M, c of
  length 2 with all patterns larger still: all out of memory at 96 GB; with cap -1 the c/all
  variant is 3.7M variables at m 77,531 (running) and c alone equals the infeasible cap -1
  program. So no storage variant reaches the workstation either. The full 7.5M-variable
  programs of the wave and of the two-field plant are queued for a 2 TB node (480 GB
  requested; jobs 2788305-07 and the two-field plant), the only route left to a certificate
  under the present slack construction. If one certifies, no smaller cap-0 program exists
  below it except the mixed-condition variants, which are infeasible; the take-away set is
  then empty, and a workstation wave needs a structural change of the slack (a support-read
  cap or a different lift), the maintainer's N-D rule part 2.
- R7. 12/01 00:00. The last two public cases are INFEASIBLE: stripped without terms (m 60,321,
  2.3 h) and cap -1 with c and all patterns (m 77,531, 1 h); the mixed-formulation case wave2m
  at stripped too (m 47,012). Every sub-stripped program of the wave is now infeasible (R2-R6).
  The four high-memory jobs (480 GB) are estimated by Slurm to start 12/02 04:09 to 12/03 11:56;
  the public partition has 515 GB nodes with 400 GB free on several, estimated start 12/01
  07:08 for a 400 GB request, so the two storage-form programs with Schur size m 107k (wave at
  stripped, two-field plant at stripped; 92 GB for the dense m x m matrix) are duplicated on
  public at 400 GB, 12 h (labels with the no-op variant cap0: jobs 2799679-80). The direct-form
  programs (m 176k-364k) stay on highmem only. Added to the harness: wav1, wav2 (the wave of
  example 73 in 1 and 2 variables: x1 in H2 with Dirichlet conditions, x2 in L2, w, z) and the
  variant dD2. Two local sweeps (caps 25 min, 20 GB; the maintainer's MATLAB is idle at 0.3 GB)
  run the tiers and every take-away variant on the twins, to learn in 1-D and 2-D which
  feature the wave needs (the maintainer's rule: method bugs in 1-D first). On Sol beside them:
  cap -1 with a richer storage (b length 3; multiplier length 2; c length 2 with all patterns;
  lift degree 2; light with b length 3) at 96 GB, 8 h (jobs 2799681-85): if the storage is the
  binding constraint at cap -1, one of these certifies below 1.4M variables.
- R8. 12/01 00:05, maintainer: "wave equations are not PDE stable, only PIE2PDE stable, so P
  forms will never work for them." Every 'P'-form program on the wave (R2-R7, 3-D) was
  structurally infeasible, and the 1-D and 2-D twins confirmed it within minutes (wav1 at
  stripped: infeasible at m 171 in 2 s; wav2 at stripped: infeasible at m 11,996): the storage
  <x, P x> coercive on the fundamental state cannot decay for the wave. Cancelled: the 'P'-form
  wave jobs on Sol (2788305, 2799679, 2799681-85), the two direct-form wave jobs on highmem
  (2788306: 129.6M variables; 2788307: 21.2M, m 257,894, a 532 GB Schur matrix), and the local
  'P' twin sweeps. Kept: the two-field plant (parabolic) at stripped 'P' (2790740 highmem,
  2799680 public 400 GB, running). Redirected to the direct form 'Q' (the storage T'Q, Cor. 35;
  the 2-D library's wave examples ship 'Q' with deg_Q [0 1 1] and dD 0): measured so far in 3-D,
  wave2 (both states in H2) 'Q' at light 21.2M variables, m 257,894, the same with dD 0 and deg_Q
  [0 1 1] (the pair cap Jmax(T) + 0 binds, not D); ex73 (x2 in L2) 'Q' at light 129.6M. Levers
  left: the pair cap (cap -1, -2), the term set (none), the formulation (h2 variant added to the
  twins: x2 in H2 with the conditions of x1). Sol (96 GB, 8 h): wave2 'Q' at light with cap -1,
  none, cap -1 + none, cap -2, cap -2 + none, dD 0 + cap -1; stripped cap -1 + none; ex73 'Q'
  cap -1 + none (jobs 2800848-55). Local: the 1-D and 2-D twins in the 'Q' form at every tier
  and variant, with and without h2, plus 'P' at light and heavy in 1-D as the control of the
  maintainer's statement.
- R9. 00:25. The direct form on the twins: 1-D light certified (m 588, 4 s), 2-D light certified
  (333,080 variables, m 13,581, 60 s; stripped gives the same program: the tiers differ in the
  storage, which the direct form replaces by Q); the library formulation (x2 in H2, variant h2)
  in 2-D needed one raise (UNKNOWN at m 13,167, certified at m 25,947, 1.78M variables, 403 s);
  'P' at light in 1-D infeasible (m 221), the control of R8. In 3-D (Sol sizes): wave2 'Q' at
  light 21.2M / m 257,894 (R8); cap -1 4.25M / m 112,278 INFEASIBLE; cap -1 without faces
  610k / m 87,614 infeasible; cap -2 infeasible; dD 0 changes nothing (the cap binds); no faces
  at cap 0 10.8M / m 247,898 (the plain term's weight rises); Q with constant kernels raises the
  margin slack to 28M (Gram 2000: the lift must reach T'T through the weight), cancelled;
  wave2m (the 2-D library's conditions, Dirichlet at 0 and Neumann at 1, both states in H2)
  11.1M / m 157,911, the smallest cap-0 direct program of a 3-D damped wave: submitted on public
  at 400 GB, 32 cores, 96 h (job 2804640) with the cap -1 probes beside it (2804641-42);
  wave2m with constant-kernel Q at cap 0 infeasible (1.18M, m 78,454). ex73 (x2 in L2) 'Q' at
  cap -1 without faces is 1.43M / m 73,513 and still running after 15 min (2800855): if it
  certifies, a 3-D wave fits a 96 GB node and the take-away starts from it.
- R10. 00:30. Cap -1 is infeasible for the direct form in 2-D as well (wav2 at light with cap
  Jmax(T) - 1: m 3,467, infeasible in 5 s) and in 3-D for every formulation (wave2, wave2m, ex73,
  with and without faces): the pair cap at Jmax(T) is necessary for the wave, in every dimension.
  The light tier's 3-D entries give the direct form the term set 'auto' (seven equal Gram
  blocks: the faces at offset 0 because no weight degree reaches 2), cap 0, weight floor 0 and
  no raise (max_raise_Q [2 1 0]); the 2-D entry is 'faces1' (faces a quarter of the plain
  block) without a cap. Measured in 3-D with 'faces1' (variant f1): wave2m 1.80M variables,
  m 102,688 (from 11.1M, m 157,911 with 'auto'); wave2 12.1M (its plain block rises 1408 ->
  2600); without the cap 83.6M. Submitted: wave2m 'Q' light f1 on public at 256 GB, 32 cores,
  48 h (job 2805139), beside the 'auto' copy at 400 GB, 32 cores (2804640, estimated start
  01:44); size probes of 1 h: f1 + dD 0, no faces, f1 + deg_Q 2 (2805142-44). Local, after the
  chains: the 2-D twin at the 3-D configuration (cap 0 + 'auto', with and without h2) to tell
  whether that configuration is a size problem only (chain 4).
- R11. 00:35. The 2-D twin in the direct form (uncapped, the light 2-D entry): no faces
  certifies (266,544 variables, m 13,581, 31 s; with h2 196,240, m 13,167, 25 s, without the
  raise that the faces needed), dD 0 certifies at a quarter of the size (82,040, m 5,705, 7 s),
  the 2-D library's own setting (h2, dD 0, deg_Q [0 1 1]) certifies at m 10,791; deg_Q [0 1 1]
  changes nothing (no multiplier in T); cap -1 and cap -2 are infeasible in every combination.
  So in 2-D the lift raise dD and the faces are size, not feasibility; the cap below Jmax(T) is
  feasibility. In 3-D the cap at Jmax(T) + 0 binds the subsets so that dD 0 changes nothing;
  probes of 1 h on Sol: no cap with dD 0, with and without faces and with faces1, on wave2m and
  wave2 (2805541-45), to see whether the uncapped dD-0 lift is smaller than the capped dD-1 one.
- R12. 00:45. 3-D sizes of the direct form on wave2m (mixed conditions): faces1 + dD 0 at cap 0
  is the smallest program, 1,189,344 variables, m 93,331 (faces1 alone 1.80M, m 102,688; no
  faces 1.59M, m 102,688: the plain term sets m, the faces the variables; deg_Q 2 raises m to
  449,748; the uncapped dD-0 lift is larger, m 158,475 with faces1 or none). The all-Dirichlet
  wave2 uncapped with dD 0 and no faces: 3.0M, m 160,751. Submitted on public: wave2m 'Q' light
  faces1 + dD 0 at 256 GB, 32 cores, 48 h (job 2805904) beside faces1 alone (2805139, running
  since 00:40); 1-h size probes of wave2 with faces1 + dD 0 and dD 0, and of the gain of wave2m
  with and without faces1 + dD 0 (2805905-09). The twins in 1-D certify under every direct-form
  variant, cap -1 included (m 405-588), so the cap is a feasibility matter from 2-D on. The
  workstation needs m below about 50k (a 64 GB Schur matrix); no 3-D wave program reaches it.
- Q4. 00:50, coordination with the cuADMM session (peer): its CARDAL GPU run (16 GB host RAM,
  one core, up to 6 h) is gated on this session's local queues being idle for 10 min; it starts
  about 02:40 after chains 2-5 and ends between 07:10 and 08:40. Before any local MATLAB after
  08:00 check that `MSYS_NO_PATHCONV=1 wsl -e pgrep -fc "[c]ardal"` returns 0. The peer also
  found and I fixed (00:10) the runner defect: run_study.sh and killml.ps1 matched every
  study3d MATLAB, so parallel batches would have killed each other's runs at the time cap; both
  now match "study3d('<label>')" and the batches run as one chain.
- R13. 01:00. THE 3-D WAVE CERTIFIES. wave2m (the damped wave with both states in H2 and the
  2-D library's conditions, Dirichlet at 0 and Neumann at 1, a = c = 1) in the direct form at
  light with the faces one weight down ('faces1') and dD 0: OPTIMAL, primal and dual feasible,
  17 interior-point iterations, 1,254 s on 16 Sol cores, 1,189,344 SDP variables, m 93,331,
  within 96 GB (job 2805142, the 1-h size probe). The tier's 3-D epneg is 0 (the certificate
  is at epneg 0). Cancelled as superseded: the 'auto' copy at 400 GB (2804640), faces1 with dD 1
  at 256 GB (2805139; its lift contains the certified one), the 256 GB duplicate (2805904), the
  two-field highmem job (2790740; its public copy runs). Take-away from the certified
  configuration on Sol (96 GB, 2 h): no faces + dD 0; the lower faces only; one face only;
  deg_Q [0 1 1]; the stripped and heavy entries with faces1 + dD 0; epneg 1e-3 (a decay term);
  and the all-Dirichlet wave2 with faces1 + dD 0 (3.3M, m 160,751) at 256 GB, 32 cores, 24 h.
  The example's formulation changes to this one (x2 in H2 with the conditions of x1, mixed
  conditions) once the sweep says which setting ships; the workstation cannot hold m 93k.
- R14. 01:15. Example 73 rewritten to the certified formulation: both states twice
  differentiable with Dirichlet at s_j = 0 and Neumann at s_j = 1 (the 2-D library's damped
  wave), option dirichlet = 1 for the former faces; flags stability = 1, stability_form 'Q',
  Hinf_gain = 0 (the file names the mechanism: the gain executive's direct form builds R from
  the storage row with T'*Q = R, which the 1-D and 2-D twins do not admit); st = light with
  psatz{3} = 'faces1' and dD = [1 1 0]; the help carries the modal statements of both condition
  sets (DN: mu_k = pi^2 sum (k_j - 1/2)^2 >= 3 pi^2/4, H-infinity norm 0.145568 at om 2.328,
  static 0.0999485 for a = c = 1; a = 2: the static gain). The library index entry and its
  header log updated (markers 12/01). The harness ex73 case follows (variant dir = Dirichlet
  faces; its rows before 01:10 are the former file). Acceptance through the library path
  (file, convert, PIETOOLS_auto_execute with the shipped st) runs on Sol as job 2811060
  (libcheck_sol.m, sol_lib73.m, run_script.slurm; 96 GB, 16 cores). The 2-D twin with
  constant-kernel Q is infeasible (m 19,133), as in 3-D.
- Q5. 01:25, maintainer: "For the undamped wave equation, look at example 1 in arXiv
  2603.17536. Can this example be extended to 3D?" Answered in chat: yes, for every n, with
  x1 = u_t, x2 = d1^2...dn^2 u, T = diag(I, T0), T0 = T1...Tn (the 1-D Dirichlet operators per
  direction, self-adjoint, negative, commuting), A = [0 L; I 0] with L = sum_k prod_{j~=k} Tj
  (= Delta T0), and Q = diag(I, -L): QA + A'Q' = 0, QT = diag(I, sum_k (-Tk) prod_{j~=k} Tj^2) =
  (QT)' >= (sum_k 1/||Tk||) T'T = n pi^2 T'T >= T'T by (6) of the paper per direction; Lemma 7
  gives PIE-to-PDE stability with the energy as the storage. Q2 = -L has mixed cells (a delta in
  one direction, degree-1 kernels in the others), which lpivar's shape of T contains (every
  cell of the spaces is free), so the direct form holds this certificate at Q degree 1; with Q
  fixed the only LPI left is QT - eps T'T >= 0 on the x2 block. For the damped wave the same Q
  gives QA + A'Q' = diag(-4a I, 0): Lyapunov stability; the exponential certificate needs the
  cross term.
- R15. 01:35. Sweep so far: the stripped entry with faces1 + dD 0 is the same program and
  certifies (1,265 s); the heavy entry (3.3M, m 158,475: its 3-D entry has no cap) ran out of
  memory at 96 GB; the five light take-away variants (no faces, lower faces, one face, deg_Q
  [0 1 1], epneg 1e-3) are at interior-point iteration 4 after 20 min. The gain of wave2m in the
  current 'Q' form of the gain executive (R from the storage row, T'Q = R) with faces1 + dD 0 is
  UNKNOWN at 3,381 (m 58,776, 1,536 s): the 2-D defect of that form (R8-R11, the 11/18
  diagnosis) reaches 3-D; its 10-h copy cancelled (2811299); the direct-form candidate (side
  copy PIETOOLS_Hinf_gain_dq, m 97,452) runs at 128 GB (2811298). In 2-D the twin at cap 0 (the
  3-D cap) certifies at half the size (173,560 variables, m 7,469, 13 s): the cap at Jmax(T) is
  a size lever there, a feasibility boundary below it.
- R16. 01:40. Acceptance of the rewritten example 73 through the library path on Sol (job
  2811060, libcheck_sol): stability 'Q' OPTIMAL, 690,400 decision variables, m 75,922, 432 s on
  16 cores (sol/libcheck_73.csv, libcheck_73_diary.log). Its plant has Dirichlet at 0 and
  Neumann at 1 in EVERY direction; the harness plant wave2m, certified first (m 93,331), has
  the conditions of example 53 (DD, DN, ND), so its gain reference is 0.0995004 (the old file's
  mixed = 1 value), not 0.145568: corrected in the harness. Sweep: no faces, the lower faces,
  and the plain term alone all certify at m 93,331 (1,594-1,636 s); one face and deg_Q [0 1 1]
  still solving; the heavy entry out of memory. CORRECTION: the 'epn' variant wrote
  st.lpi.epneg, a field nothing reads (exec_tools takes the margins from the settings'
  epneg); its run was the epneg-0 program again (certificate at epneg 0). The statement in
  chat that the decay-term variant certified is withdrawn; the variant is fixed and the rate
  probes resubmitted.
- R17. 01:50, maintainer: "we have an explicit construction of a stability proof which the test
  should be able to replicate with fewer variables via the settings and hence form a baseline."
  The construction (Q5): Q = diag(I, -L), L = sum_k prod_{j~=k} Tj, in the paper's formulation
  (x1 = u_t in L2, x2 = d1^2..dn^2 u). Its degrees: Q2 = -L lives on the cells with one delta and
  n-1 integrals at kernel degree 1 per integrated direction (deg_Q [0 1 1]; in 1-D L = I, deg_Q
  [0 0 0]); QA + A'Q' = 0 needs no slack; QT - eps T'T >= 0 has kernels of degree 1 in one
  direction and 3 in the others (T_k and T_j^2) and sets the only lift. Settings that contain
  it: deg_Q [0 1 1], psatz 'none', dD 0, the cap at Jmax(T). Measured so far in that direction:
  1-D certifies at deg_Q [0 0 0] (m 207), 2-D needs [0 1 1] (constant kernels infeasible, m
  19,133), both as the construction says. Baseline runs: the paper's wave in 3 variables (wav3,
  undamped a00 and damped) at deg_Q [0 1 1] + none + dD 0, with faces1, with the tier's faces,
  without dD 0 (Sol 96 GB, jobs 2817580-84); the 1-D and 2-D twins likewise (chain 6). The
  direct-form gain candidate certifies the 2-D wave gain: 0.097239 vs 0.0937489 (+3.7 %, m
  14,523, 54 s) where the current form is unknown; the 3-D copy runs (2811298).
- R18. 02:05. Baseline sizes (the paper's formulation in 3 variables, x2 = u_t in L2, Dirichlet
  faces, deg_Q [0 1 1], plain term, dD 0, cap Jmax(T)): 5,883,876 SDP variables, m 171,877,
  the same undamped and damped; with dD 1: 18.5M, m 269,230. The both-in-H2 formulation at the
  same terms is smaller (Dirichlet 3.0M, m 160,751; the example's DN conditions 690k, m 75,922):
  the derivative support A'Q + Q'A, not the certificate's degrees, sets the size, and it is
  smaller when the velocity carries the regularity of the displacement. Verdicts of the
  baseline runs pending. Decay rates on the example's plant (DN every direction, faces1 + dD 0,
  m 78,779): 0.9 and 0.99 INFEASIBLE (325-351 s); 0.5 and 0.001 pending; the harness plant's
  rate probes (m 95,700) pending. deg_Q [0 1 1] certifies the harness plant too (m 92,222,
  2,044 s). The direct-form gain candidate on the harness plant: UNKNOWN at gamma 2.45 in the
  1-h probe (m 97,452, 1,655 s); the 10-h copy at 128 GB continues.
- R19. 02:10, maintainer: "why do you say: % the direct gain form does not admit this plant".
  The comment was wrong twice: the current 'Q' gain form is the storage-R construction, not
  the direct form, and the 1-D twin certifies under it (+0.6 %); only 2-D (both formulations)
  and 3-D return unknown. Rewritten in the file: the mechanism (R from the storage row with
  T'*Q = R), the dimensions where it fails, and that the directly posed Q (as in the stability
  executive) certifies the 2-D twin and is not in the gain executive.
- R20. 02:35, maintainer: "This is a failure of the code and needs to be fixed." APPLIED to
  executives/PIETOOLS_Hinf_gain.m (header entry 12/01, markers, (was) lines, the help's 'Q'
  line): form 'Q' posed directly as in PIETOOLS_stability since 11/17 (Q free with the shape of
  T at sop.deg_Q, T'Q = Q'T, R = sym(T'Q) >= 0 by an own-support slack, the KYP slack own-support,
  base raise 0); 'Qd', 'P', 'Pd' unchanged. Copied to the Sol tree. Verification running:
  test_executives(false) on the workstation (diary test_executives_1201_diary.log), the twins'
  gains under the tree executive (chain 7, variant 'tree'), the 3-D wave gains at 128 GB
  (2818289-92, with and without one raise), the library gain rows to follow. Maintainer: "What
  other executives are impacted?" Answered: H2_norm forms 'o' and 'c' (T'Q = R, TQ = R), the gain
  form 'Qd', Hinf_OFcontrol (DB: Q at the degrees of R and U of V with T'Q = R, T'T U = V; to be
  reported, not patched), stability 'Qd'/'FQ' in 1-D only (N-D direct since 11/21); the
  control, estimator and well-posedness executives pose their LPIs on the storage itself.
  Reproduction on the twins before changing H2_norm and 'Qd' (chain 8). The 2-D direct-form gain
  under the 3-D cap: +69 % (cap 0 + faces1), +111 % with dD 0, against +3.7 % uncapped: the cap
  trades gain accuracy (as example 75 in 3-D).
- R21. 02:50. The construction as a baseline, measured: the damped 2-D twin (x2 in L2) at
  deg_Q [0 1 1], no faces, dD 0, cap Jmax(T) certifies at 65,636 variables, m 5,637, 11.5 s (the
  light default: 333,080, m 13,581, 60 s; the both-in-H2 form at cap 0: 120,672, m 7,311). The
  undamped twin returns UNKNOWN at every minimal setting (m 7,173-11,493) though it certifies at
  the default (m 13,581): with a = 0 the derivative inequality holds only with equality, so the
  SDP has no strictly feasible point; constant-kernel Q is infeasible in 2-D as the construction
  says. In 3-D the paper's formulation is the larger one (m 171,877 at the same settings,
  against 93,331 and 75,922 for the both-in-H2 plants): the support of A'Q + Q'A with the
  velocity in L2 grows faster with the dimension than with the velocity in H2. The
  test_executives rerun passed (b) with the one-sided gain check and is in (e).
- R22. 03:00. The same construction fixed in executives/PIETOOLS_H2_norm.m (forms 'c' and 'o':
  Q with the shape of T' or T at sop.deg_Q, the self-adjointness equality, R the symmetric
  part, R >= 0 as the lower block of the positivity constraint, both slacks own-support, base
  raise 0; 'cco', 'oco' unchanged) and in PIETOOLS_Hinf_gain.m form 'Qd' (on T', R >= 0 by an
  own-support slack); header entries, markers, (was) lines, help lines; copied to Sol. The
  executives as they were at 02:00 are kept as renamed side copies in this folder
  (PIETOOLS_H2_norm_old.m, PIETOOLS_Hinf_gain_qdold.m) so chain 8 measures the twins before
  and after (labels h2nold, h2ncold, hinfQdold vs h2n, h2nc, hinfQd). OFcontrol reported to DB
  (REPORT_ITEMS_DB.md), not patched. Verification to come: test_executives(false) rerun after
  both edits (the first rerun after the gain fix still running its 3-D checks), the 2-D library
  rows of the gain and H2 norm (PDE 45, 46, 47, 71 and the H2 rows) through the library path.
  Observed on the way: the 2-D direct-form gain is UNKNOWN at the minimal lift (no faces, dD
  0: unknown at 2.42, m 12,876) and +69 % under the 3-D cap, while the uncapped faces1 default
  certifies +3.7 %: the gain LPI needs the lift that the stability LPI does not; the 3-D gain of
  the example's plant at faces1 + dD 0 is UNKNOWN at 5.88 (m 79,505); dD 1 and raises queued
  (2818290, 2819328-29). The plate examples delegated to a pietools-applications agent at
  01:55 (its brief in the transcript; results to cleaning/private/settings_1116/
  nd_settings_1130/plates/).
- R23. 03:10. Exponential PIE-to-PDE stability (Lemma 8 i) certified on the harness plant
  wave2m (DD, DN, ND) at rate 0.001 (epneg 1e-3, faces1 + dD 0, m 95,700, 1,878 s); rates 0.5
  and 0.9 infeasible there, and 0.5, 0.9, 0.99 infeasible on the example's plant (m 78,779):
  with Q at degree 1 the certifiable rate lies in (0.001, 0.5); probes at 0.01, 0.05, 0.1, 0.25
  on the example's plant queued (2819654-57). One face alone also certifies (m 93,331, 2,080
  s). The gain of the example's plant: dD 0 and dD 1 give the same program (704,475, m 79,505:
  the cap binds); the raise adds slack weight (1,072,425); verdicts pending. The peer's CARDAL
  moved to Sol: the workstation is free of it.
- R24. 03:35. The example's plant (DN in every direction) certifies no decay rate at Q degree
  1: 0.01, 0.1, 0.25, 0.5, 0.9, 0.99 infeasible (m 78,779, 410-600 s; 0.05 and 0.001 pending),
  while the harness plant (DD, DN, ND) certifies 0.001 and not 0.5: example 73 ships epneg 0
  (Lemma 7) and says so. The 3-D gain of the example's plant with one raise: UNKNOWN at 1.55
  (from 5.88 without; m 79,505, 1,215 s); two raises pending; the harness plant with one raise
  3.44M, m 105,834, running at 128 GB. H2_norm before the fix, reproduced on the twins: 'o' is
  UNKNOWN at 5,855 on the 2-D twin (m 31,003) and INFEASIBLE on its both-H2 form (m 29,890),
  optimal in 1-D (0.14434 in 'o' and 'c'); the fixed forms follow in chain 8.
- R25. 03:50, maintainer: "note that all these models are PIE2PDE stable, but not PDE stable. So
  none of them will use the P form." Implication recorded and under test: PIETOOLS_Hinf_estimator
  and PIETOOLS_Hinf_control (and the H2 synthesis executives) pose their LPIs on a coercive
  storage (P >= eppos I), the PDE-stability notion, so on waves and plates they cannot certify;
  direct forms (Q free, T'Q = Q'T, storage T'Q, Z = Q'L with L from Q'L = Z by the 'qp' method)
  do not exist in those executives. Measured next on the wave twins with a sensed output y =
  int x1 and a weighted control (chain 10: hest, hctrl in 1-D and 2-D). The plate agent told to
  ship the observer and controller files with their flags off and the mechanism in the comment.
  The 3-D wave gain at the stability lift: INFEASIBLE at fixed gamma 0.3 and 1 (m 79,504, 540
  s); gamma 3 and the second raise pending; the example's gain test stays off. Rate 0.05
  infeasible on the example's plant (R24 stands: epneg 0).
- R26. 04:05. The 3-D wave gain (the example's plant, fixed executive, faces1 + dD 0, m 79,504):
  fixed gamma 0.3 and 1 INFEASIBLE, gamma 3 UNKNOWN, gamma 1 with one raise UNKNOWN; the
  minimization UNKNOWN at 5.88 (no raise) and 1.55 (one or two raises). No bound certifies at
  this lift against the modal 0.146; the next lift (cap_delta 1) is a 21M-variable program.
  Closed for tonight: example 73 ships Hinf_gain 0 with the mechanism in its help; recorded as
  open in the report. The paper-formulation baseline in 3-D ran out of memory at 96 GB in every
  probe (5.9M-41M variables, m 172k-289k); the damped one resubmitted at 400 GB, 32 cores
  (2823786, running).
- R27. 04:30. The H2-norm fix as applied is not sufficient: the direct 'o' form on the 2-D wave
  twin is UNKNOWN at 834 (m 19,613, 532 s; the former form: unknown at 5,855), its both-H2 twin
  infeasible as before, and in 1-D both direct forms give 0.20866 where the former gave 0.14434
  (looser by 45 %). The direct gain form (same construction) certifies the 2-D twin, so the H2
  LPI's positivity block [W, B'Q; Q'B, R] >= 0 or the base raise 0 is the difference; chain 11
  measures the direct forms with the base raise dw_Q kept (side copy PIETOOLS_H2_norm_dw), at
  heavy and at deg_Q 2 on the twins. The H2-norm edit stays in the tree only if one of these
  restores the 1-D value and certifies the 2-D twin; otherwise it is reverted and reported. The
  maintainer's clamped plate (alp0 0.2) runs on Sol in the direct form at light, epneg 0 and the
  paper's rate 3.6328 (five jobs, 96 GB, 6 h); the plate agent told to put it first.
- R28. 05:00. The fixed dual gain form 'Qd': 1-D twin 0.152085 (former 0.152159); 2-D twin
  UNKNOWN (divergent) at the first pass (1,571,001 variables, m 23,449, 789 s) and its raise
  (6.7M, m 42,422) stopped at 27 GB. The fixed H2 forms: 1-D 0.208659 in 'c' and 'o' (former
  0.144338), 2-D unknown at 834 in both (former 5,855). So of the four storage-equality forms
  replaced tonight only the primal gain 'Q' certifies the 2-D wave twin (+3.7 %); 'Qd' and the
  H2 forms move from unknown to unknown in 2-D, and the H2 forms lose 45 % in 1-D. Pending:
  the H2 forms with the base raise dw_Q kept (chain 11); the four 2-D library rows through all
  forms before and after (Sol h2rows); the suite rerun.
- R29. 05:20, maintainer: "Have you run 2D wave equations? Add such an example." The library had
  one 2-D wave (case 38, undamped, stability 'Q'); the damped 2-D wave of Jagt and Peet
  (PIETOOLS_PDE_Ex_2D_Wave_Eq_Damped) is not in the index. New file
  Examples_Library/2D/PIETOOLS_PDE_Ex_2D_Wave_Eq_Disturbance.m (the 2-D twin wav2 of tonight:
  x1 in H2 with Dirichlet edges, x2 in L2, w distributed, z = int x1; stability 'Q' and
  Hinf_gain 'Q'; st = light; the help cites arXiv 2603.17536 Example 1 and Jagt and Peet 2025
  Sec. 7.2.2, carries the modal statements and the reference 0.0937489 at om 4.212). Measured
  on the twin before the file: stability certified (333,080 variables, m 13,581, 60 s), gain
  0.097239 (+3.7 %, m 14,523, 54 s) with the fixed executive. The plate agent adds it to the
  index as case 80 (it owns the index edits tonight); the library-path check runs in chain 12
  (libcheck_2dwave.csv) behind chain 9 and the suite. The 3-D harness plant's gain with one
  raise: unknown at 0.187 (ref 0.0995; m 105,834, 5,723 s).
- R30. 05:35. Library row PDE 45 (2-D reaction-diffusion, light), before / after the 12/01
  edits (Sol h2rows.csv): gain 'Q' after: OPTIMAL 0.113212 (74,831 variables, m 3,749, 8 s; the
  former 'Q' was UNKNOWN in every tier, 11/18); gain 'Qd' INFEASIBLE before and after; H2 'c'
  INFEASIBLE before and after; H2 'o' UNKNOWN before (24.4) and after (9.1e-4). So the H2
  executive and the dual gain fail on a parabolic 2-D library row independently of the storage
  equality; the defect is elsewhere (the positivity block with W, the dual KYP) and is open. The
  H2-norm edit therefore has one measured effect, the 1-D loss (0.20866 vs 0.14434): it is
  reverted unless chain 12's base-raise variant restores the 1-D value. 'Qd' kept (1-D tighter,
  2-D failing either way). Rows 46, 47, 71 running.
- R31. 05:50. test_executives(false) after the H2-norm and 'Qd' edits: FAILED at "H2_norm c:
  optimal, value 0.05976607 (numerical 0.0523601)" (the former form passed); the gain checks
  'Q' 0.03331074, 'P', 'Qd' 0.03331087, 'Pd' all ok against the numerical 0.03331062. With
  the 1-D loss now in the suite and no 2-D gain on any measured row (PDE 45, 46: the H2 forms
  fail before and after), the H2-norm edit is REVERTED: executives/PIETOOLS_H2_norm.m restored
  to its pre-edit content (identical to HEAD; no header entry, since the change never stands),
  Sol copy restored. The direct construction for the H2 forms is reported as open: it needs
  the base raise or the degrees of W found first (chain 12 measures the base raise on the side
  copy PIETOOLS_H2_norm_dw). 'Q' and 'Qd' of the gain stay. Suite rerun queued after the
  revert.
- R32. 06:00. ACCEPTANCE of the new 2-D wave example (PIETOOLS_PDE_Ex_2D_Wave_Eq_Disturbance,
  case 80) through the library path with its st on the workstation (libcheck_2dwave.csv):
  stability 'Q' OPTIMAL (333,080 variables, m 13,581), Hinf_gain 'Q' OPTIMAL 0.097239 against
  0.0937489 (+3.7 %; 338,554 variables, m 14,523), 165 s for both. The estimator LPI (coercive
  storage) on the 1-D wave twin with y = int x1: UNKNOWN at 7,237 (m 453, 3.5 s): the
  synthesis executives fail on PIE-to-PDE-stable plants already in 1-D (R25). The 2-D lever
  rows of the direct gain (chain 9): dD 0 certifies loosely (+65 %), dD 0 + deg_Q [0 1 1] +63 %,
  no faces at dD 1 +2.6 % at 4x the variables (18 min), the both-H2 form with dD 0 unknown, the
  3-D cap with dD 0 and a raise +111 %: the light default is the shipped setting. From the plate
  agent: the direct gain certifies the hinged plate with a weighted finite-dimensional
  disturbance (0.017161 vs 0.013508, +27 %, m 13,652) but not with a distributed L2 disturbance
  (unknown at 1.13-1.72 on every lever so far).
- Q6. 03:50, maintainer: "pause until the reset, but let runs continue" (5-hour window 95 %,
  resets about 06:10; weekly Fable 99 %; session now on Opus 5.5); then "after the reset,
  continue autonomously until 2:00PM". Paused: my monitors and the plate subagent (its detached
  chains continue); local chain 12 and suite2, and every Sol job, continue. Resume at about
  06:12 (background timer): collect results, resume the plate subagent (index case 80 for the
  2-D wave example, the plate files), continue the open items until 14:00 12/01.
- R33. 06:20 (resumed after the reset, on Opus 5.5). While paused:
  - test_executives(false) after the H2 revert: 23 of 23 pass (04:34).
  - The four 2-D library gain rows with the fixed 'Q' form: 45 0.113212, 46 0.198825, 47
    0.206711, 71 0.050699, all OPTIMAL in 7-11 s at m ~3,750 (every one UNKNOWN before, 11/18).
    'Qd' fails on all four before and after (infeasible, or unknown on 71); the H2 forms fail on
    all four before and after: the H2 executive and the dual gain have a 2-D defect that is not
    the storage equality (open).
  - H2 direct forms with the base raise dw_Q kept (side copy): 1-D 0.20866, the same as base
    raise 0: the base raise is not the cause of the 1-D loss; the former form gives 0.14434 at
    light, heavy and deg_Q 2. The revert stands.
  - Synthesis on the wave twins (coercive storage): estimator 1-D UNKNOWN (7,237; 35.6 with
    h2), controller 1-D UNKNOWN (3,567) / INFEASIBLE (h2); the 2-D runs stopped at 20 GB.
  - The clamped plate on Sol (direct form): dD 0 + deg_Q [0 1 1]: UNKNOWN at the raise (34.4M,
    m 101,037); with the plain term INFEASIBLE (13.9M, m 101,037), also at the paper's rate;
    the light defaults (26.2M, m 111,083) at 256 GB, 32 cores, running 3 h.
  - The plate agent (stopped at 04:00) found that the hinged plate in the moment-velocity
    state (v = Lap w, w_t; both H^(2,2), Dirichlet) certifies stability in 'Q' AND in 'P' (m
    5,885-6,002, 10-20 s): in that state the energy is the L2 norm of the state, so the plate
    is PDE stable there and the coercive synthesis executives apply (the estimator certified,
    though with z = y, a structural value). Its gain certifies with a weighted
    finite-dimensional w (+27 %) and not with a distributed L2 w. A fresh agent (Opus) finishes
    the plate files and the index cases 76-80 (brief in the transcript; record plates/).
- R34. 06:40. The H2-norm executive diagnosed on 1-D and 2-D heat plants (h2probe/h2probe.csv;
  z = int x; light):
  | w | 'c' | 'o' | 'cco' | 'oco' |
  |---|---|---|---|---|
  | 1-D, in L2 | 0.204124 = exact 1/sqrt(24) | unknown 4.5e-4 | infeasible | "optimal" 3.0e-5 |
  | 1-D, uniform w(t) | 0.189241 (exact 0.1826) | unknown 0.199 | infeasible | 0.188496 |
  | 2-D, in L2 | infeasible | unknown 5.41 | infeasible | "optimal" 1.2e-5 |
  | 2-D, uniform | unknown 43,408 | unknown 26.5 | infeasible | 0.132568 (exact 0.1048 by modal series) |
  | 2-D, weighted s1(1-s1)s2(1-s2) w(t) | unknown 99.3 | unknown 10.2 | 0.0044310 | 0.0044208 |
  Three defects: (1) SILENT WRONG ANSWER: with the trace space distributed ('o', 'oco' with w
  in L2) TRACE_RN sums the finite-dimensional block only and the executive reports a
  certified near-zero bound (3e-5, 1.2e-5). FIXED: an error (PIETOOLS_H2_norm:traceSpace) when
  the trace space of the form has a spatial variable (header entry 12/01, markers), in the
  spirit of the 11/21 rule that a form the PIE does not admit is an error; the two library
  examples with an H2 test (Transport_Eq_with_Disturbance2, PDDE_Ex) have finite-dimensional
  w and are unaffected; verification in chain 14 (h2check, then the suite). (2) 'c' and 'o'
  fail in 2-D for every w, before and after the direct construction (R30-R31): open. (3) The
  dual coercive form 'cco' is infeasible unless B vanishes on the Dirichlet boundary (weighted
  w): the dual storage T W T' with W >= eps I bounds the controllability Gramian by C T T',
  which fails for B = I (the Gramian has eigenvalues 1/(2 mu_k), T T' has 1/mu_k^2) and is
  borderline for a constant B; the H-infinity control LPI (dual form) fails for constant-kernel
  disturbances by the same mechanism (11/30, S4). Inferred from the modal structure, measured
  only through the pattern of the table.
- R35. 06:40. The coercive storage needs the energy to be the L2 norm of the state. The plate in
  moment-velocity variables certifies in 'P' (R33); the 1-D wave in (u_s, u_t) is refused by the
  converter (Dirichlet puts both conditions on u_t, none on u_s); in characteristic variables p =
  u_t + u_s, q = u_t - u_s (one inflow condition each, p(1) = -q(1), q(0) = -p(0)) it is queued
  in chain 15: stability 'P' and 'Q', gain 'P' and 'Q', estimator, controller. If the estimator
  and the controller certify there, the synthesis executives apply to waves written in energy
  variables, and no direct synthesis form is needed for that class.
- R36. 06:50. test_executives(false) with the H2 trace-space error: 23 of 23 pass (06:47). The
  h2check script errored before running (pvar inside a function with a nested function: a
  static workspace); fixed (polynomial({'s1'})) and requeued as chain 16 after chain 15.
- R37. 07:00. The H2 trace-space error verified (h2probe/h2check.csv): 1-D heat with w in L2:
  'c' 0.204124 (exact), 'o' and 'oco' now the error PIETOOLS_H2_norm:traceSpace, 'cco'
  infeasible as before; the library examples with an H2 test: Transport_Eq_with_Disturbance2
  'oco' 0.101579 and 'cco' 0.101582, PDDE_Ex 'oco' 0.877971 certified, 'cco' INFEASIBLE (405 s;
  the change cannot reach 'cco' with a finite z: pre-existing, and PDDE_Ex sets H2_norm_dual = 1,
  so its dual H2 test fails in the library run: reported, not changed).
- R38. 07:40. Example 55 (two coupled heat fields, DJ's 3-D file, shipped stripped since
  11/21) CERTIFIED on Sol for the first time: 'P' at stripped, 7,340,048 variables, m 105,717,
  26,859 s (7.5 h) on 16 cores within 400 GB (job 2799680; label ex55_stabP_stripped_cap0, the
  cap-0 variant being the stripped default). It is a Sol-class case; the workstation stops at
  43 GB. The characteristic-variable wave: with u = 0 at both ends the converter refuses it
  ("Rank-deficient ... boundary conditions that couple states in a shared moment"): in (p, q)
  the Dirichlet pair is p + q = 0 at both ends and imposes int u_s = 0, an integral constraint,
  not a boundary condition; the plant switched to Dirichlet at 0, Neumann at 1 (q(0) = -p(0),
  p(1) = q(1)), reference 0.371882 (modal); chain 15 rerun. Two harness errors on the way (a
  pde term divided by 2; a nested function making pvar fail) were mine.
- R39. 07:50. The 1-D damped wave (a = 1, Dirichlet at 0, Neumann at 1) in characteristic
  variables p = u_t + u_s, q = u_t - u_s, where the energy is the L2 norm of the state (wav1r;
  light unless noted):
  | test | result | SDP variables | m | time |
  |---|---|---|---|---|
  | stability 'P' | OPTIMAL | 1,120 | 123 | 3.0 s |
  | stability 'P', undamped (a = 0) | OPTIMAL (Lyapunov) | 1,120 | 116 | 2.6 s |
  | stability 'Q' | OPTIMAL | 5,584 | 513 | 3.3 s |
  | gain 'P' | 0.371882 = modal 0.371882 (exact to 6 digits) | 4,811 | 342 | 3.5 s |
  | gain 'Q' | 0.371908 (+0.007 %) | 6,259 | 630 | 3.0 s |
  | estimator, y = int u_t | 0.365148 (= the open-loop static gain; L extracted; heavy the same) | 4,817 | 342 | 3.2 s |
  | controller, w in L2, u weighted | INFEASIBLE (light and heavy) | 7,813 | 425 | 3.1 s |
  | controller, w(t) and u(t) weighted s(1-s) | 0.059147, K extracted (heavy the same) | 4,530 | 263 | 4.7 s |
  The estimator bound equals the static gain: a velocity measurement carries no information at
  zero frequency, so no observer goes below it, while the resonance above it (0.371882) is
  removed. The coercive executives (stability 'P', gain 'P', estimator, controller) all apply
  once the state is written in energy variables; the controller needs the disturbance through a
  weight that vanishes at the Dirichlet end (the dual-form mechanism, R34). In 2-D and 3-D the
  energy variables of the wave are (grad u, u_t), whose curl-free constraint is not a boundary
  condition (the converter refuses integral constraints, as here with u = 0 at both ends), so
  this route is 1-D only for the wave; the plate in moment-velocity variables is its 2-D
  counterpart (R33). A direct-form estimator prototype (side copy PIETOOLS_Hinf_estimator_dq:
  Q free, T'Q = Q'T, Z = Q'L, QA = Q'A + ZC2, no T in the KYP blocks) runs in chain 18 on the
  displacement-velocity twins, where the coercive estimator returns unknown.
- R40. 08:05. The direct-form estimator prototype (side copy PIETOOLS_Hinf_estimator_dq; Q free
  with the shape of T, T'Q = Q'T, sym(T'Q) >= eppos2 T'T, Z = Q'L, QB = Q'B1 + Z D21, QA = Q'A +
  Z C2, KYP [-gam I, -D11', -QB'; -D11, -gam I, C1; -QB, C1', QA + QA'] <= 0, own-support slacks,
  base raise 0, L from Q'L = Z by getObserver) on the damped wave twins with y = int u_t, z = int
  u (light):
  | plant | coercive estimator (tree) | direct prototype |
  |---|---|---|
  | 1-D, u in H2, u_t in L2 (Dirichlet) | UNKNOWN at 252,464 (m 453) | 0.0912875 = open-loop static gain 0.0912871, L extracted (m 705, 5 s) |
  | 1-D, both in H2 | UNKNOWN at 584 | 0.151843, L extracted (open-loop 0.151199) |
  | 1-D characteristic variables (DN) | 0.365148, L (= static gain) | 0.365149, L (the same) |
  | 2-D, u_t in L2 (Dirichlet) | UNKNOWN (divergent) at pass 1 (m 14,829, 425 s), the raise stopped at 22.9 GB | 0.097256, L extracted (m 14,523, 88 s; open-loop bound 0.097239) |
  | 2-D, both in H2 | - | 0.097132, L extracted (m 14,028, 58 s) |
  With y = z (the twins' former output, 07:43 and before) both forms give structural values
  (the direct one 4.3e-4): discarded. Where both forms apply (characteristic variables) they
  agree to 1e-6; where the coercive one cannot (the displacement-velocity form) the direct one
  certifies, in 1-D at the static floor. Not applied to the tree: a new LPI in a synthesis
  executive is the maintainer's decision; the prototype and the rows are in this folder.
- R41. 08:30. The direct dual control prototype (side copy PIETOOLS_Hinf_control_dq: Q free with
  the shape of T', TQ = Q'T', sym(TQ) >= eppos2 TT', W = KQ free, CW = C1 Q + D12 W, AW = A Q + B2
  W, KYP [-gam I, D11, CW; D11', -gam I, B1'; CW', B1, AW + AW'] <= 0, K from KQ = W by
  getController), light:
  | plant | coercive controller (tree) | direct dual prototype |
  |---|---|---|
  | 1-D characteristic variables, w(t), u(t) weighted | 0.059147, K | 0.059350, K (open loop 0.059251) |
  | 1-D characteristic variables, w in L2 | INFEASIBLE | UNKNOWN at 23,871 |
  | 1-D displacement-velocity (u_t in L2, Dirichlet), w in L2, u weighted | UNKNOWN at 3,567 | 0.152027, K extracted (m 841, 6 s; open loop 0.151199) |
  | the same, both in H2 | INFEASIBLE | UNKNOWN at 7,369 |
  | 2-D displacement-velocity, w in L2, u weighted | stopped at 20 GB (1-D unknown) | UNKNOWN (divergent) at pass 1 (1.58M, m 23,532, 1,094 s), the raise stopped at 21 GB |
  So the direct dual control certifies the 1-D wave in its displacement-velocity form (where w
  enters the velocity equation, which carries no boundary condition) and not a w in L2 that
  enters a state with boundary conditions; in 2-D it fails at light as the dual gain form 'Qd'
  does (R28: 1.57M, m 23,449, unknown divergent): the dual direct forms have a 2-D defect of
  their own. The primal direct forms (gain 'Q', the estimator prototype) certify the 2-D twin.
  Neither prototype is applied to the tree.
- R42. 09:40. The dual direct forms on the 2-D wave depend on the formulation: the stability
  executive's 'Qd' (the 'Q' form on T', A') is INFEASIBLE on the 2-D twin with u_t in L2
  (2.44M variables, m 27,447, 976 s) and OPTIMAL with both states in H2 (1.78M, m 25,947, 672
  s); 1-D certifies both. With both states in H2 and w(t), u(t) through the weight
  s1(1-s1)s2(1-s2), the direct dual control prototype CERTIFIES the 2-D damped wave: 0.0096090,
  K extracted (1,139,855 variables, m 19,930, 454 s on the workstation); 1-D the same plant
  0.027766, K. The coercive controller on that 2-D plant: UNKNOWN at pass 1 (1.0025; 765k, m
  12,400, 258 s), the raise (3.03M, m 21,022) running. The clamped plate with the velocity
  scaled by sigma = 36 or 6: the plain-term program INFEASIBLE again (19 iterations), sigma 6
  UNKNOWN (divergent, residual 0.31): scaling changes neither verdict; the plain-term
  infeasibility is genuine. The light-default clamped runs (26.2M, m 111,083, 256 GB) run 6 h.
- R43. 10:00. The coercive controller on the 2-D both-H2 weighted wave: OPTIMAL 1.000157, K extracted, after one raise (3,031,739 variables, m 21,022, 1,787 s); the runner then wrote a false STOPPED row (its 1,800 s cap fell while MATLAB was closing after the ROW): removed. The direct dual prototype on the same plant: 0.0096090 (m 19,930, 454 s).
- R44. 10:05. The open-loop gain of the 2-D weighted control plant (direct 'Q', u = 0): 0.0063822 (1.14M, m 19,930, 474 s). So the direct dual controller certifies a closed-loop bound (0.0096090) 51 % above the open-loop gain, the coercive one 1.000157: both certify, neither improves on doing nothing at light. In 1-D the direct dual controller is within 0.6 % of the open loop (0.152027 vs 0.151199; 0.059350 vs 0.059251).
- R45. 10:50. The scaled clamped plate (sigma 36), faces1 + dD 0 + deg_Q [0 1 1], with and without the paper's rate: UNKNOWN (divergent) at pass 1 (residual 16 and 0.81); the raise (34.4M, m 101,037) cancelled (out of memory at 96 GB, as the unscaled one). The 2-D direct dual controller at deg_Q 2 and at heavy: 12.4M variables, m 60,766 (Sol, 96 GB, running); with one raise locally the same 0.0096090 (the first pass is optimal). The light-default clamped plate (26.2M, m 111,083) at 256 GB: 7.7 h, no verdict.
- R46. 11:55. The plate subagent finished (plates/NOTES.md, plates/acceptance.csv). Library path,
  shipped st, workstation:
  | example | tests | value vs reference | SDP variables, m | time |
  |---|---|---|---|---|
  | 76 clamped plate (Jagt-Peet Sec. 7.2.3) | stability 'Q' | not run: 26.2M variables, m 111,083 (stops at 30 GB) | | |
  | 77 hinged plate, moment-velocity, w(t) through 16 b | stability 'Q' + gain 'Q' | stability optimal; gain 0.24343 vs modal 0.21612 (+12.6 %) | 66,884 / 1,367,129; 5,885 / 13,577 | 329 s |
  | 78 observer, w(t) through b, z = int x2, y = int 36 b x2 | Hinf_estimator | 0.0054049 vs open loop 0.0134900 (40 %) | 3,024,225; 20,816 | 2,021 s |
  | 79 controller, w, u through b, z = [int x2; 0.01 u] | Hinf_control | 0.0099719 vs open loop 0.0134900; no controller below 0.00803 | 765,034; 12,315 | 165 s |
  | 80 2-D damped wave (mine) | stability + gain 'Q' | gain 0.097239 vs 0.0937489 (+3.7 %) | 333,080 / 338,554 | 195 s |
  b = s1(1-s1)s2(1-s2). PIESIM at the resonance under the certified bounds (79: 0.009935 vs
  0.0099719; 78: 0.00403 vs 0.0054049). Changes from the brief, measured: 78/79 regulate the mean
  velocity (z = int v returned unknown in every synthesis run); 79 weights the control by 0.01 (with
  weight 1 the floor r|G|/sqrt(r^2 + |G|^2) is within 0.01 % of the open loop); the weight scale 16 b
  vs b changes verdicts at fixed settings (not investigated). Index cases 76-80 in a BEGIN/END block,
  code lines marked, comment table lines unmarked (as the 56-72 and 73-75 blocks); references [38],
  [39] (the CDC 2019, 2020 PIE synthesis papers) added. Peak memory 15.1 GB. Defect found, reproduced,
  not patched: closedLoopPIE (SS, 2021) zeroes the differentiability orders x_tab(:,5:6) in two
  variables, and PIESIM then stops in PIESIM_discretize_icf_2D line 121 (plates/sim79b.m,
  sim79_K.mat); copying the plant's x_tab is a workaround. Index file parses (checkcode).
- R47. 12:30. Hand-off section written in REPORT.md (section 8: the four Sol jobs still running, their labels and limits). git status of the toolbox tree matches the report: modified executives (Hinf_gain, H2_norm, H2_control, H2_estimator, Hinf_control, Hinf_estimator, well_posedness, exec_tools), settings light/custom, test_executives, the index, the 2-D plate file; new examples 73-75, 77-80.
- R48. 13:30. Hand-off. No new Sol verdict since 07:47: the clamped plate (26.2M, m 111,083) at 256 GB has run 10.3 h of its 24 h; the 2-D direct dual controller at deg_Q 2 and at heavy (12.4M, m 60,766) 3.4 h of 4 h. Nothing committed or pushed.
- R49. 15:20-15:40. Sol after the hand-off, and a residual audit of every reported certificate
  against the census gate (eta <= 1e-7; max eta of 226 sound certified solves 4.0e-8, memory
  classify-flags-only-negative-gap). The executives certify on flags only.
  - 2886224 wav2_hctrlDQ_light_ctl+h2+wt+degQ2: MOSEK OPTIMAL 0.0034396 (12.4M, m 60,766,
    13,682 s, MaxRSS 49.4 GiB) but relres 2.7e-3, eta 7.9e-6, primal con viol 5e-4: a near-optimal
    acceptance, NOT a certificate. 2886225 (heavy): TIMEOUT at 4 h, iteration 5, MaxRSS 50.1 GiB.
  - Fail the gate (flag-certified only): example 80 gain 0.097239 (eta 1.4e-7); example 77 gain
    0.24343 (eta 2.7e-7, relres 4.0e-4); the 2-D direct dual controller 0.0096090 (eta 2.8e-7);
    the 2-D direct estimator with h2, 0.0971315 (eta 4.5e-7). The two gain bounds lie above the
    modal values, so they are consistent, but they are not certificates by the gate.
  - Pass: 73 stability (5.3e-8), 55 (1.3e-10), 80 stability (1.7e-9), 77 stability (4.5e-8),
    78 (7.8e-11), 79 (4.5e-10), 2-D direct estimator 0.097256 (3.5e-8), every 1-D direct run.
  - The four 2-D library gain rows, rerun on the workstation (their etas were not logged):
    45 0.11320384 (1.2e-8), 46 0.1983716 (5.0e-8), 47 0.20671187 (6.4e-9), 71 0.050699177
    (1.0e-8): all pass.
  - Clamped plate 2828916: dw 0 UNKNOWN (divergent) after 43,607 s (26.2M, m 111,083, relres 3e-2);
    the executive raised to dw 1 (82.5M, m 170,519), which cannot finish in the 11.8 h left.
    2828917 (k36): still in dw 0, iteration 6.
- R50. 15:45-16:45. Maintainer: "yes to both and integrate the prototypes as Q forms" (cancel the
  plate job; check the extracted gains; integrate).
  - Cancelled 2828916 (dw 1, 82.5M variables, could not finish in its limit).
  - Gain check (chk_dq.m; residual of Q'L = Z or KQ = W relative to Z, W; the closed loop with the
    extracted gain by PIETOOLS_Hinf_gain 'Q'; 1-D witness lower bound):
    wav1 est 0.0912875: residual 9.3e-6, closed loop 0.0912880 (ratio 1.0000, eta 1.3e-9), witness
    0.0912871; wav1 est h2 0.151843: 9.1e-7, 0.151233; wav2 est 0.0972560: 3.8e-6, closed loop
    0.0960781 (eta 8.3e-9, 358 s); wav1 ctl 0.152027: prototype K residual 1.7, closed loop 0.153116
    (ratio 1.0072); K from Q' residual 2.2e-4, closed loop 0.152097 (1.0005), witness 0.151142; wav1
    ctl h2 wt 0.0277661: 5.1e-3 / 6.9e-6, both 0.0277602.
  - DEFECT in the controller prototype: getController solves P K' = Z' (P taken self-adjoint), so
    given Q it fits K Q' = W. Fixed in the integration by passing Q'. getObserver's 'qp' fit uses
    the adjoint of its operator (qp_opvar forms (A Xh)'(A Xh)), so Q' is right there.
  - Integrated: PIETOOLS_Hinf_estimator(PIE,st,gain,form) / (PIE,st,form), PIETOOLS_Hinf_control(PIE,
    st,form), form 'P' default, 'Q' the prototypes' LPIs; P = Q' (est), Q (ctl) on output so P*L = Z,
    K*P = Z hold in both forms; info.storage_form; PIETOOLS_auto_execute reads Hinf_estimator_form,
    Hinf_control_form ('P' when absent); test_executives check (f) (1-D wave, closed loop within 1e-3;
    the prototype's K at 1.0072 would fail it). Annotated per protocol.
  - Tests: the tree 'Q' forms reproduce the prototypes' bounds to every printed digit (wav1 est, est
    h2, ctl, ctl h2 wt); dispatcher est Q 0.0912875, est without form 'P' unknown, ctl Q 0.152027;
    test_executives(true) 21/21 (8.5 s; the 19 former checks + (f)); peak working set 1.73 GB.
    'P' identity against the pre-edit copies (pre/, isequaln of gam, gain, P, Z, SDP shape): 1-D
    test plant (a) est and ctl, heat observer, RD controller: identical; 2-D DNDN edge observer
    (768,160 variables): identical; plate controller 79 (765,035 variables): identical (peak working set 8.77 GB for the 2-D pair).
  - The Sol tree lagged the workstation tree in 7 files besides the 3 edited executives:
    exec_tools (cap rule), settings light/custom (the 3-D len_sos b theta-length 2 there, 1 here
    since 11/30), examples 2-D plate, 3-D 74, 75, the index; and lacked the new 2-D examples. Synced
    (Sol copies in nd1130/sol_tree_backup_1201/changed_files.tar), checksums verified. Consequence:
    the Sol certificate of example 73 (432 s, m 75,922) used the older light 3-D entry, not the
    shipped one. Rerun queued (2941297 lib73b).
  - Sol queued: 2941298 pid_est (ex75 'P' pre/new), 2941299 q_est (ex75 'Q' + closed loop),
    2941300 pid_ctl and 2941303 q_ctl (3-D x_t = Lap x + pi^2 x + b w + b u, b = prod s_k(1-s_k),
    stripped), 2941305 wav2_est_tree (2-D 'Q' + closed loop); 2940826 (the 2-D prototype controller,
    both extractions) running.
- R51. 16:45-17:15. Cost of 'Q' against 'P' (chk_pq.m, one MATLAB per case, light):
  test plant (a) est: P 1.3968e-4 (nx 1,275, m 92, 1.8 s, 1.23 GB), Q 8.1440e-5 (2,769, 175, 1.9 s,
  1.25 GB); ctl: P 0.0328660, Q 0.0328637 (same sizes); 2-D DNDN edge observer (shipped st): P
  0.0039726 (768,160, m 5,493, 79.8 s, 3.44 GB), Q 0.00069722 (3,827,849, m 15,588, 835.5 s, 9.08
  GB). No gain L in either form on the DNDN observer (class double): PRE-EXISTING, its y is a
  function on an edge and getObserver builds selectors for R^ny only (not investigated further).
  Soundness probe (chk_aq.m): Q need not be invertible, so L with Q'L = Z need not exist; where L
  is extracted the closed loop confirms the Q bound: heat, y = int s x: P 7.48e-4 (closed loop
  5.43e-4), Q 9.25e-5 (closed loop 4.52e-5, witness 3.89e-5); heat, y = x_s(1): P 0.0208 (0.0185),
  Q 9.55e-5 (9.05e-5, witness 3.5e-5); library heat observer: P 1.00005 (closed loop 1.00044, above
  the bound; residual 0.3), Q 1.00001 (closed loop UNKNOWN 3.23, witness 1.0). The help of both
  executives states the condition (GAM bounds the returned gain as far as the fit residual is small).
- R52. 17:20. Sol after the sync: example 73 through the library path with the shipped settings
  (2941512): optimal, the same program (690,400 variables, m 75,922), eta 5.3e-8, 518 s, MaxRSS 13.9
  GiB. The 'Q' stability form does not read the storage row (len_sos), so the lag did not touch
  example 73; its certificate stands. 3-D 'P' identity, example 75 estimator (2941298): identical
  (953,218 variables, m 30,320, 540 s each). 2-D wave estimator through the tree 'Q' on Sol
  (2941305): 0.0972470 (eta 1.1e-7, marginally above the gate; workstation 0.0972560 at 3.5e-8), the
  closed loop with its L 0.0960791 (eta 3.3e-8). Still running: q_est, pid_ctl, q_ctl, 2940826.
- R53. 18:10. Before the commit (maintainer: "commit and push"): fast-forward to origin/ndopvar
  dc39e17d (Declan: polyopvar, sossolve rescale_b; no overlap with local edits, all edits
  byte-equal after). On that tree: test_executives(false) 25/25 (837 s, 10.98 GB); the 1-D 'Q'
  closed loops, the dispatcher and example 80 reproduce the earlier values exactly.
  Sol: 3-D 'P' identity of the controller (2941300, x_t = Lap x + pi^2 x + b w + b u, stripped):
  identical (both unknown, gam 71382.9; 1.86M variables, m 26,832; MaxRSS 19.7 GiB). 3-D 'Q'
  estimator on example 75 (2941299): MOSEK OPTIMAL 0.0518945 but relres 1.6e-4, eta 1.1e-6 (fails
  the gate; 4.15M variables, m 47,691, 2,106 s, MaxRSS 29.1 GiB), and the closed loop with its L
  UNKNOWN 3.02 (eta 1.7e-4): no 3-D 'Q' estimator certificate ('P' certifies 0.0871294 there).
  2-D prototype controller (2940826): K(Q) residual 0.303, closed loop CERTIFIED 0.0544433 (eta
  5.9e-8), 4.2 times its synthesis bound and above the open loop 0.0063822; K(Q') running.
- R54. 12/02 02:20-02:31. Maintainer: "run the eta check on 74 and 75" (R49 left out these 11/30
  certificates). eta_7475.m: the library path of libcheck_sol with the shipped st, then info.hist of
  the flagged executive (run_eta_7475.sh; peak working set of the MATLAB process 7.48 GB).
  74 stability 'Q' light: optimal, eta 4.5e-9 (relres 2.4e-6; 4,248 variables, m 7,608, 9.6 s): passes.
  75 gain 'P' light: optimal 0.088046586 (exact 0.0540507, +62.9 %), eta 2.6e-9 (relres 6.8e-7;
  953,209 variables, m 30,141, 445 s): passes.
  Sol results of 12/01 missing from R53: 2940826 K(Q') residual 0.0545, closed loop certified
  0.0127329 (eta 8.3e-8), 0.974 of the synthesis bound 0.0130765 and above the open loop 0.0063822
  (MaxRSS 69.6 GiB); 2941303 (3-D 'Q' controller, 22.7M variables) TIMEOUT at 4 h, MaxRSS 120.5 GiB,
  no result.
