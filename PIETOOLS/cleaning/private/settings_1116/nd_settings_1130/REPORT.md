# 3-D settings closure, the wave and plate examples, the executive fixes – report to the maintainer (11/30–12/01/2026; last update 12/01 16:50: the Q forms of the synthesis executives integrated (section 10))

Requests, in order. 11/30: close the 3-D settings with non-heat 3-D examples, gains and synthesis
tests; remove the dimension guards. 12/01 00:05: "wave equations are not PDE stable, only PIE2PDE
stable, so P forms will never work for them"; 01:50: the explicit certificate of Example 1 of
arXiv 2603.17536 as a settings baseline; 01:55: 2-D plate examples (stability, gain, observer,
controller) linked to the literature; 02:25: the storage-R construction of the gain executive "is
a failure of the code and needs to be fixed"; 02:50: reproduce the clamped plate of Jagt and
Peet; 03:15: a 2-D wave example; 03:50: pause, then autonomous until 14:00. Nothing is
committed. Record: DECISIONS.md (D1–R46, Q1–Q6), RESULTS.md, results.csv, sol/, h2probe/, plates/.
The previous versions of this report: REPORT_1130_draft.md, REPORT_1201_0320.md.

## 1. Code changes in the tree (annotated per protocol)

| file | change | verified |
|---|---|---|
| executives/PIETOOLS_Hinf_gain | form 'Q' posed directly (Q free with the shape of T at sop.deg_Q, T'Q = Q'T, R = sym(T'Q) ≥ 0 by an own-support slack, the KYP slack own-support, base raise 0); form 'Qd' likewise on T'; the Tw-and-B1 error removed (11/30) | the four 2-D library gain rows that were UNKNOWN in every tier now certify (PDE 45 0.11321, 46 0.19882, 47 0.20671, 71 0.05070); test_executives 23/23 |
| executives/PIETOOLS_H2_norm | an error (PIETOOLS_H2_norm:traceSpace) when the trace space of the form has a spatial variable | the 1-D heat with w in L2 returned "certified" 3.0e-5 ('oco') and 4.5e-4 ('o') against the exact 0.2041; now the error; 'c' still 0.204124; the two library H2 examples unchanged; test_executives 23/23 |
| executives/PIETOOLS_Hinf_control, H2_control, H2_estimator, well_posedness, Hinf_estimator | the dimension guards removed (11/30); the estimator extracts L in every dimension | 2-D synthesis certifies (11/30) |
| executives/utility_functions/exec_tools | the slack pair cap Jmax(T) + cap_delta + 2 (len_a − 1) | unchanged on every shipped case |
| settings/settings_PIETOOLS_light, _custom | the 3-D b theta-length 2 → 1 | 11/30 |
| PIETOOLS_examples/Examples_Library/3D/…Damped_Wave_Eq (73) | rewritten: both states twice differentiable, Dirichlet at 0, Neumann at 1 in every direction (option dirichlet = 1); stability 'Q', st light with psatz{3} 'faces1', dD [1 1 0]; Hinf_gain off with the mechanism in the help | certified through the library path on Sol: 690,400 variables, m 75,922, 432 s, within 96 GB |
| PIETOOLS_examples/Examples_Library/2D/…Wave_Eq_Disturbance (80, new) | the 2-D damped wave with a distributed disturbance; stability and gain in 'Q'; st light; cites arXiv 2603.17536 Ex. 1 and Jagt–Peet 2025 Sec. 7.2.2 | library path on the workstation: stability certified, gain 0.097239 against the modal 0.0937489 (+3.7 %), 165 s for both |
| PIETOOLS_examples/Examples_Library/2D plate files (76 the clamped plate, flags set; 77–79 new in Hinf_Gain_, Hinf_Optimal_Observer_, Hinf_Optimal_Controller_Examples) and the index cases 76–80 with references [38], [39] | 76: stability 'Q' (Sol-class); 77: hinged plate in moment-velocity variables, stability + gain 'Q'; 78: observer; 79: controller (plates/NOTES.md) | library path on the workstation: 77 stability certified, gain 0.24343 vs modal 0.21612 (+12.6 %); 78 0.0054049 vs open loop 0.0134900; 79 0.0099719 vs open loop 0.0134900 (no controller below 0.00803); 76 not run (26.2M variables) |
| testing_codes/private/executives/tests/test_executives | the stock-value gain check one-sided (the direct form is 2e-4 tighter in 1-D) | 23/23 |

Reverted: the direct construction in PIETOOLS_H2_norm 'c' and 'o' (it loosened the 1-D value by 45 %
and certified no 2-D row; the file is back to HEAD plus the trace-space error).

## 2. The wave

- **The 'P' form never certifies a wave in the displacement-velocity state** (your 00:05 point): the
  1-D twin showed it in 2 s; 25 h of earlier 3-D 'P' runs were structurally infeasible.
- **The direct form in 3-D.** Example 73 as shipped certifies (section 1). Levers measured: the tier's
  own 3-D term set ('auto') gives 11.1M variables; 'faces1' + dD 0 gives 1.19M; the plain term alone
  certifies too. Any cap below Jmax(T) is infeasible from 2-D on. All-Dirichlet faces: unknown after
  3.3 h at 256 GB (m 160,751). The paper's formulation (velocity in L2) at the construction's settings:
  unknown at 400 GB (m 171,877). No decay rate from 0.001 up certifies on the example's plant at Q
  degree 1, so the shipped certificate is Lemma 7 (epneg 0). No 3-D gain bound certifies at the
  reachable lift (fixed gamma 0.3 and 1 infeasible, 3 unknown).
- **The explicit certificate as a baseline.** Example 1 of arXiv 2603.17536 extends to n variables
  with Q = diag(I, −L), L = Σ_k Π_{j≠k} T_j (DECISIONS Q5). The settings that contain it (deg_Q
  [0 1 1], plain term, dD 0, cap Jmax(T)) certify the damped 2-D twin at 65,636 variables, m 5,637,
  11.5 s, a fifth of the light default (333,080, m 13,581). The undamped twin returns unknown there:
  its derivative inequality holds with equality, so the SDP has no strictly feasible point.
- **Energy variables make the coercive executives apply.** The 1-D damped wave in characteristic
  variables p = u_t + u_s, q = u_t − u_s (Dirichlet at 0, Neumann at 1; u = 0 at both ends imposes
  ∫u_s = 0, which the converter refuses as a shared-moment constraint): stability 'P' certified (m 123,
  3 s); gain 'P' 0.371882, equal to the modal 0.371882; estimator 0.365148 with L, the open-loop
  static gain, which no velocity-based observer can go below; controller 0.059147 with K when w
  enters through a weight vanishing at the Dirichlet end (infeasible with w in L2). In 2-D and 3-D the
  wave's energy variables (∇u, u_t) carry a curl-free constraint, not a boundary condition, so this
  route is 1-D only; the plate in moment-velocity variables is its 2-D counterpart.

## 3. The synthesis executives on PIE-to-PDE-stable plants (prototypes, not in the tree)

The estimator and the controller of the tree pose their LPIs on a coercive storage. Two side copies
in this folder pose them directly (PIETOOLS_Hinf_estimator_dq.m: Q free, T'Q = Q'T, Z = Q'L, no T in
the KYP blocks; PIETOOLS_Hinf_control_dq.m: Q with the shape of T', TQ = Q'T', W = KQ):

| plant (damped wave, light) | coercive (tree) | direct prototype |
|---|---|---|
| estimator, 1-D, u_t in L2, y = ∫u_t | unknown | 0.0912875 = the static floor, L extracted, 5 s |
| estimator, 2-D, u_t in L2 | unknown (raise > 20 GB) | 0.097256, L extracted, 88 s |
| estimator, 1-D characteristic variables | 0.365148, L | 0.365149, L |
| controller, 1-D, u_t in L2, w in L2 | unknown | 0.152027, K extracted |
| controller, 2-D, both in H2, w and u weighted (open loop 0.0063822) | 1.000157, K, after one raise (3.03M variables, m 21,022, 30 min) | 0.0096090, K extracted (1.14M variables, m 19,930, 454 s): a valid closed-loop bound, 51 % above the open-loop gain |

The primal direct estimator certified on every plant tested. The dual direct forms (control, gain
'Qd', stability 'Qd') depend on the formulation in 2-D: infeasible or unknown with the velocity in L2,
certified with both states in H2. A disturbance with a constant kernel that enters a state carrying
boundary conditions defeats every dual form tested, coercive or direct; a weight vanishing on that
boundary restores them. Applying the prototypes is your decision.

## 4. The H2 executive (diagnosis, h2probe/)

| w | 'c' | 'o' | 'cco' | 'oco' |
|---|---|---|---|---|
| 1-D, in L2 | 0.204124 (exact) | now an error (was 4.5e-4) | infeasible | now an error (was 3.0e-5 "certified") |
| 1-D, uniform | 0.189241 (exact 0.1826) | unknown | infeasible | 0.188496 |
| 2-D, in L2 | infeasible | now an error | infeasible | now an error |
| 2-D, uniform | unknown | unknown | infeasible | 0.132568 (exact 0.1048) |
| 2-D, weighted | unknown | unknown | 0.0044310 | 0.0044208 |

Open: 'c' and 'o' fail in 2-D for every disturbance, before and after a direct construction; 'cco'
needs B to vanish on the Dirichlet boundary (the dual storage TWT' bounds the Gramian by C·TT').
PDDE_Ex (library) sets H2_norm_dual = 1 and its 'cco' is infeasible (pre-existing).

## 5. The plates

- **The clamped plate of Jagt and Peet 2025 (Sec. 7.2.3, alp0 = 0.2, rate ≥ 3.6328): not reproduced.**
  The paper's own listing was certified infeasible at d = 0 and d = 1 in October (memory
  jp-2508-wave-plate-repro). Tonight in the direct form: deg_Q [0 1 1] + dD 0 unknown (divergent, 2.6–3.3
  h per solve, m 64,817), the plain term infeasible, with and without scaling the velocity by the first
  natural frequency (σ = 36, 6). The light defaults (26.2M variables, m 111,083) are solving at 256 GB
  (pending).
- **The hinged plate in moment-velocity variables** (v = Δw, w_t, both in H^(2,2) Dirichlet; Loyola 2025,
  Lagnese 1989): stability certifies in 'Q' and in 'P' (m ~5,900, 10–20 s), so the coercive synthesis
  executives apply. Example 77: stability + gain with w(t) through 16 b, gain +12.6 %; a disturbance
  distributed over the plate is not certified at light. Example 78 (observer, z = ∫x2, y = ∫36 b x2):
  0.0054049, 40 % of the open loop. Example 79 (controller, z = [∫x2; 0.01 u]): 0.0099719 against the
  open loop 0.0134900 and the floor 0.00803 of any controller. PIESIM at the resonance stays under
  both bounds. Regulating the mean moment (z = ∫v) returned unknown in every synthesis run.
- **Defect found (not patched):** closedLoopPIE (SS, 2021) zeroes the differentiability orders of the
  closed loop in two variables, so PIESIM stops (REPORT_ITEMS_closedLoopPIE.md).

## 6. Other 3-D items

- Example 55 (DJ's two coupled heat fields, shipped stripped) certified on Sol for the first time:
  7.34M variables, m 105,717, 7.5 h on 16 cores at 400 GB.
- Transport (74) ships the direct form at lam 1/4; the reaction–diffusion gain (75) is +59 % at light.
- Reports for the other developers: REPORT_ITEMS_DJ.md (converter), REPORT_ITEMS_DB.md (Hinf_OFcontrol
  carries the storage-equality construction).

## 7. Open for your decision

1. The commit of everything above.
2. The direct estimator and the direct dual controller (section 3) into the tree.
3. The H2 executive's 2-D failure of 'c' and 'o' (open; the trace-space error is in).
4. The 3-D light entry psatz 'faces1' (measured only on the wave's direct form).
5. The multiplier theta-length 2 in the 2-D and 3-D entries (11/30, recommended).
6. Example 73's certificate: Lemma 7 now; no Lemma-8 rate certifies on its plant at Q degree 1.
7. The closedLoopPIE defect in two variables (its maintainer).
8. The index comment-table lines of cases 76–80 carry no markers (as the 56–72 and 73–75 blocks); add them if wanted.

## 8. Still running at the hand-off (Sol, /scratch/mpeet/pietools/nd1130/jobs; rows land in results.csv there, diaries <label>_diary.log)

| job | label | what it decides | limit |
|---|---|---|---|
| 2828916 | plate_stabQ_light | the clamped plate (example 76) at the light defaults, 26.2M variables, m 111,083, 256 GB | 24 h (started 03:07) |
| 2828917 | plate_stabQ_light_k36 | the same at the paper's rate 3.6328 | 24 h |
| 2886224 | wav2_hctrlDQ_light_ctl+h2+wt+degQ2 | the 2-D direct dual controller with Q degree 2 (12.4M, m 60,766): whether the bound tightens below the open loop 0.0063822 | 4 h (to ~14:05) |
| 2886225 | wav2_hctrlDQ_heavy_ctl+h2+wt | the same at heavy | 4 h |

Fetch: `scp sol:/scratch/mpeet/pietools/nd1130/jobs/results.csv sol/results_sol.csv`.
The tree's changed files: the executives (Hinf_gain, H2_norm, the four synthesis executives, well_posedness,
exec_tools), the light and custom settings, test_executives, the library index, the 2-D plate file 76;
new: examples 73–75 (3-D), 77–80 (2-D). Line endings: the inserted lines are LF in CRLF files
(git normalizes them on commit).

## 9. After the hand-off: Sol results and a residual audit (12/01 15:40)

The executives report "certified" from the solver flags alone. The census gate (eta at most 1e-7; the largest eta among 226 sound certified solves is 4.0e-8) rejects four results reported above as certified:

| Result | eta | Status under the gate |
|---|---|---|
| example 80 gain 0.097239 (modal 0.0937489) | 1.4e-7 | fails; the bound lies above the modal value |
| example 77 gain 0.24343 (modal 0.21612) | 2.7e-7 | fails; the bound lies above the modal value |
| 2-D direct dual controller 0.0096090 (section 3) | 2.8e-7 | fails |
| 2-D direct estimator with h2, 0.0971315 | 4.5e-7 | fails |
| Sol 2886224, the same controller at deg_Q 2: 0.0034396 | 7.9e-6 (relres 2.7e-3) | fails; MOSEK near-optimal acceptance |

Every other certificate in this report passes: 74 stability 4.5e-9 and 75 gain 2.6e-9 (audited 12/02), 73 stability 5.3e-8, 55 1.3e-10, 80 stability 1.7e-9, 77 stability 4.5e-8, 78 7.8e-11, 79 4.5e-10, the 2-D direct estimator 0.097256 3.5e-8, every 1-D direct run, and the four 2-D library gain rows rerun on the workstation (45 1.2e-8, 46 5.0e-8, 47 6.4e-9, 71 1.0e-8).

Sol jobs of section 8: 2886225 (heavy controller) timed out at 4 h; the clamped plate 2828916 ended dw 0 UNKNOWN after 12.1 h (relres 3e-2) and is now at dw 1 (82.5M variables, m 170,519), which cannot finish in the time left; 2828917 (k36) is still in its first solve.

## 10. The synthesis executives gain the direct form 'Q' (12/01 16:50; maintainer: "integrate the prototypes as Q forms")

**What changed in the tree** (annotated per protocol; nothing committed):

| File | Change |
|---|---|
| executives/PIETOOLS_Hinf_estimator.m | input FORM ('P' default; 4th, or 3rd in place of GAIN); 'Q': Q free with the shape of T at sop.deg_Q, T'Q = Q'T ≥ eppos2 T'T, Z = Q'L, no T in the KYP blocks, own-support slack, base raise 0; Tw = 0 only; P = Q' on output; info.storage_form |
| executives/PIETOOLS_Hinf_control.m | input FORM ('P' default); 'Q': Q free with the shape of T', TQ = Q'T' ≥ eppos2 TT', Z = KQ, no T in the KYP blocks; K from KQ = Z by getController(Q', Z); P = Q on output; info.storage_form |
| executives/PIETOOLS_auto_execute.m | workspace variables Hinf_estimator_form, Hinf_control_form ('P' when absent) |
| testing_codes/.../test_executives.m | check (f): both 'Q' forms on the 1-D damped wave, the closed loop within 1e-3 of the synthesis bound |

**A defect of the prototype controller, fixed in the integration.** getController solves P K' = Z' and takes P self-adjoint. Given Q, it fits K Q' = W instead of K Q = W: relative residual 1.7 on the 1-D damped wave, with the closed loop 0.7 % above the bound. With Q' the residual is 2.2e-4 and the closed loop is 0.05 % above the bound.

**The extracted gains, checked by the closed loop** (the residual of Q'L = Z or KQ = W; the closed loop by PIETOOLS_Hinf_gain 'Q'; damped wave, light):

| Case | Synthesis bound (eta) | Residual | Closed loop (eta) | 1-D witness |
|---|---|---|---|---|
| estimator 1-D | 0.0912875 (2.6e-10) | 9.3e-6 | 0.0912880 (1.3e-9) | 0.0912871 |
| estimator 1-D, both in H2 | 0.151843 (1.4e-9) | 9.1e-7 | 0.151233 (2.5e-9) | 0.0912871 |
| estimator 2-D | 0.0972560 (3.5e-8) | 3.8e-6 | 0.0960781 (8.3e-9) | – |
| controller 1-D | 0.152027 (7.5e-10) | 2.2e-4 | 0.152097 (1.5e-9) | 0.151142 |
| controller 1-D, both in H2, weighted w | 0.0277661 (4.2e-11) | 6.9e-6 | 0.0277602 (1.9e-10) | 0.0275764 |

The 'P' form returns no certificate on these plants. The 2-D controller has no certificate: 0.0096090 on the workstation (eta 2.8e-7) and 0.0130765 on Sol (eta 3.6e-7) for the same program, both above the gate.

**'P' unchanged.** The pre-edit copies (folder pre/) and the tree return identical gam, gain, P, Z and SDP shape (isequaln) on the 1-D test plant (estimator and controller), the 1-D heat observer and reaction-diffusion controller examples, the 2-D DNDN edge observer (768,160 variables) and the 2-D plate controller, example 79 (765,035 variables). test_executives(true): 21 of 21 (8.5 s, peak working set 1.73 GB).

**The Sol copy of the tree lagged.** Besides the three edited executives, the Sol copy differed from the workstation tree in seven files: exec_tools, the light and custom settings, three example files and the index. The light 3-D storage entry differs (b theta-length 2 on Sol, 1 in the tree since 11/30). The Sol certificate of example 73 (432 s, m 75,922) was therefore computed with settings the shipped file does not use. Sol is now synced (checksums verified; Sol copies backed up in nd1130/sol_tree_backup_1201). Rerun with the synced settings, example 73 builds the same program (690,400 variables, m 75,922) and certifies (eta 5.3e-8, 518 s, 13.9 GiB): the Q stability form does not read the storage row, so its certificate stands.

**Queued on Sol** (results in nd1130/jobs, diaries chk3d_<label>_diary.log, chk_<label>_diary.log, libcheck_73_diary.log):

| Job | What it tests |
|---|---|
| 2941297 lib73b | example 73 through the library path with the shipped settings |
| 2941298 pid_est | example 75 estimator, 'P' pre-edit against the tree (3-D identity) |
| 2941299 q_est | example 75 estimator 'Q', with the closed loop |
| 2941300 pid_ctl | 3-D x_t = Δx + π²x + b w + b u (b = Π s_k(1−s_k)), stripped, 'P' identity |
| 2941303 q_ctl | the same plant, 'Q', with the closed loop |
| 2941305 wav2_est_tree | the 2-D wave estimator through the tree 'Q' form, with the closed loop |

**Cost of 'Q' against 'P'** (light; one MATLAB process per row; the 3-D rows are on Sol):

| Plant | Form | Bound | Variables | Rows m | Time | Peak memory |
|---|---|---|---|---|---|---|
| 1-D test plant (a), estimator | P | 1.3968e-4 | 1,275 | 92 | 1.8 s | 1.23 GB |
| | Q | 8.1440e-5 | 2,769 | 175 | 1.9 s | 1.25 GB |
| 1-D test plant (a), controller | P | 0.0328660 | 1,275 | 92 | 1.8 s | 1.23 GB |
| | Q | 0.0328637 | 2,769 | 175 | 1.9 s | 1.25 GB |
| 2-D DNDN edge observer (shipped st) | P | 0.0039726 | 768,160 | 5,493 | 79.8 s | 3.44 GB |
| | Q | 0.00069722 | 3,827,849 | 15,588 | 835.5 s | 9.08 GB |

**Where the gain exists, 'Q' is sound and can be far tighter than 'P' on PDE-stable plants.** Q need not be invertible, so a gain L with Q'L = Z need not exist. On every plant where L was extracted, the closed loop confirms the 'Q' bound:

| Plant | 'P' bound, closed loop | 'Q' bound, closed loop, witness |
|---|---|---|
| heat, y = ∫s x | 7.48e-4, 5.43e-4 | 9.25e-5, 4.52e-5, 3.89e-5 |
| heat, y = x_s(1) | 0.0208, 0.0185 | 9.55e-5, 9.05e-5, 3.5e-5 |
| library heat observer | 1.00005, 1.00044 | 1.00001, unknown, witness 1.0 |

Neither form extracts a gain for the DNDN observer, whose y is a function on an edge; this limitation predates the change. The help of both executives states the condition.

**Added 18:10.** Before committing, the tree was fast-forwarded to origin dc39e17d (Declan: polyopvar, sossolve rescale_b); test_executives(false) passes 25 of 25 on it. On Sol:

| Run | Result |
|---|---|
| 3-D controller, 'P' identity | identical to the bit (both uncertified on that plant) |
| 3-D 'Q' estimator, example 75 | no certificate: 0.0519 at eta 1.1e-6, and the closed loop of its L returns unknown ('P' certifies 0.0871) |
| 2-D wave, prototype controller extraction | the closed loop certifies 0.0544, 4.2 times the synthesis bound and above the open loop 0.0064 |

The direct forms of the synthesis executives are therefore verified in 1-D (estimator and controller) and for the 2-D estimator; the 2-D controller and the 3-D estimator are not certified.
