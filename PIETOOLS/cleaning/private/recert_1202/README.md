# Recertifying marginal results with the certificate fixed – 12/02/2026

Maintainer, 12/02 04:40-05:00: "for marginal cases, have you tried recertifying by fixing the certificate values
and rerunning?"; "for that last comment, and fixing gains where relevant"; "yes, try that"; "optimizing gains
tends to amplify errors. Back off on the gain slightly when running these."; then "Continue to run autonomously
for 10 hours" (05:00).

Marginal = MOSEK optimal with eta above the gate 1e-7 by a small factor: the gains of examples 77 (eta 3.0e-7) and
80 (1.4e-7); the 2-D wave estimator with both states in H2 (4.5e-7); the 2-D wave controller in 'Q' (2.8e-7
workstation, 3.6e-7 Sol); the 3-D 'Q' estimator on example 75 (1.1e-6).

## Summary (12:40)

Gate: MOSEK optimal, eta <= 1e-7 and the harness test |feasratio - 1| <= 0.3. Results that pass the eta gate only
(feasratio near -0.8) are in the sections below.

| Marginal result | Recertified | Certified value |
|---|---|---|
| example 80 gain, 0.0972393 (eta 1.4e-7) | yes, two ways: gam fixed +0.3 % with Q free; Q fixed (projected onto every row in Q alone) with gam +0.3 % | 0.0975310 (modal 0.0937489) |
| example 77 gain, 0.2434269 (eta 2.7e-7) | not at the file st: its storage is no certificate up to +10 %, and fixed-gam solves give eta 1.0e-7 to 1.6e-7; yes with dD 1 (gam fixed +1 %, Q free) | 0.2253046 at dD 1 (modal 0.21612) |
| 2-D wave estimator, both states in H2, synthesis 0.0971839 (eta 2.2e-7) | the closed loop with the extracted L: gam fixed +3 %, Q free | 0.0988884 |
| 2-D wave controller, synthesis 0.0130765 (eta 3.6e-7) | the closed loop with the extracted K passes the gate as solved (eta 8.3e-8); its fixed-Q checks pass the eta gate only | 0.0127329 (above the open loop 0.0063822) |
| 3-D 'Q' estimator on example 75, 0.0518945 (eta 1.1e-6) | no: the closed loop with its L is infeasible up to +3 % over the synthesis bound | none ('P' estimator 0.0871294 is certified) |
| example 50 H2 'oco' (eta 5.3e-7) | not attempted: its dual test is infeasible, so the example stays uncertified | – |

## Method (recert_gain.m)

1. The gain LPI in the direct form 'Q', PIETOOLS_Hinf_gain_rc: the tree executive (12/02) with its internals
   returned (info.aux: Q, the options and slacks of R >= 0 and -K >= 0; info.parts: T, A, B1, C1, D11); the program
   is unchanged (diff: only lines marked recert_1202).
2. Q of the solve projected onto T'Q = Q'T: the minimum-norm correction of its coefficients (lsqr on the equality
   rows), so the storage equality the bound needs holds to round-off.
3. gam backed off to gam*(1+delta), delta = 1e-3, 3e-3, 1e-2, 3e-2 in turn (the first that passes).
4. A program of slacks only: R = sym(T'Qp) >= 0 and -K(Qp,gf) >= 0, each slack rebuilt as the solve built it,
   with the coefficients no slack variable reaches set to zero within the residual of the solve (post_verify.m,
   11/21); the gate of post_verify (solver exit certified, |feasratio-1| <= 0.3; optimal; eta <= 1e-7).
Synthesis cases fix the extracted gain (L or K) and recertify the closed loop this way (recert_run.m).
Slacks sized from the fixed operators alone (first version, 04:58) left unreachable residue rows: infeasible in
seconds at every back-off; the rebuilt slacks are the fix.

## Results (back-offs tried in turn; the slacks rebuilt at each, the fallback only at the last)

| Case | Solve | Recertified (Q fixed, gam backed off) |
|---|---|---|
| example 80 gain ('Q', light) | optimal 0.097239253, eta 1.4e-7 (338,554 variables, m 14,523, 53 s) | +1e-3: optimal, eta 6.8e-10, but feasratio -0.892: not certified; **+1e-2: 0.098211645 CERTIFIED** (fr 0.899, eta 8.8e-9; residues R 0, K 1.4e-9 within 3.9e-8; 338,153 variables, m 13,376, 23 s). Modal value 0.0937489. Workstation, peak 5.3 GB. |
| example 77 gain ('Q', light, deg_Q{2} [0 1 1], dD 0) | optimal 0.24342693, eta 2.7e-7, relres 4.0e-4 (1,367,129 variables, m 13,577, 170 s) | projection |T'Q-Q'T| 1.7e-5 -> 1.8e-16 with |dQ| 2.6e-4 of |Q| 0.44; +1e-3 (first run, stopped by the 40-min cap during its fallback), +3e-3, +1e-2, +3e-2: slacks rebuilt (1,366,804 variables, m 12,040, 200-280 s each), status unknown, MOSEK infeasible (fr -1) at eta 2.4e-8 to 5.7e-8; +1e-1: the same, and the fallback (3,964,884 variables, 1,676 s) infeasible. **Not recertifiable with its own storage** at any back-off up to 10 %. Workstation, peak 12.5 GB. |

77: the minimizing solve is inaccurate (relative residual 4.0e-4 against 8.9e-6 for 80), and the projection moves Q by
6e-4 of its size; a back-off of gam relaxes only the w and z blocks of the KYP operator, not its state block or
R >= 0. Next (06:30): re-solve with gam fixed at gam*(1+delta) and Q free (recert_fixgam.m: the solution lies inside
the feasible set, not on its boundary), on 77 and on 80.

**Sol, 05:14-07:22 (recert1202, the first recert_gain: the costly fallback at every back-off):**

| Case | Synthesis | Closed loop with the extracted gain fixed | Recertified (closed-loop Q fixed, gam backed off) |
|---|---|---|---|
| 3-D estimator 'Q' on example 75 | 0.051894476, eta 1.1e-6 (3,386 s) | unknown, gam 3.02, eta 1.7e-4, relres 1.1 (2,252,448 variables, m 48,091, 1,229 s) | no: the storage of that solve leaves K residue 7.4 (tolerance 7.4e-7); +1e-3 to +3e-2 infeasible. MaxRSS 34.3 GiB |
| 2-D estimator 'Q', both states in H2 | 0.097183946, eta 2.2e-7 (61 s) | optimal 0.096008152, eta 2.6e-7, relres 2e-5 (3,159,961 variables, m 36,537, 2,111 s) | +1e-3, +3e-3: rebuilt slacks optimal, fr -0.85, eta 1e-9 to 4e-9, but K residue 1.2e-7 above its tolerance 2.5e-8 (the projection, |dQ| 8.6e-6, moves coefficients no slack reaches); fallback 12,961,265 variables infeasible; larger back-offs running |
| 2-D controller 'Q' (w, u weighted) | 0.013076543, eta 3.6e-7 (342 s) | optimal 0.012732875, **eta 8.3e-8: certified as solved** (2,065,982 variables, m 49,378, 4,871 s); open loop 0.0063822 | running (not needed: the closed loop passes the gate) |

Projection lesson: the coefficients of K that no slack variable reaches are linear in Q; a projection onto
T'Q = Q'T alone can move them above the residual of the solve. A projection onto every row in Q alone (those rows
and T'Q = Q'T) would keep them at zero; not implemented. Next (07:30): gam fixed above a base with Q free on the
closed loops (rc_wav2estfix 2999740, base 0.096008152; rc_ex75estfix 2999741, base the synthesis bound).

**Second method (06:30-07:30, recert_fixgam.m): gam fixed at gam*(1+delta), Q free (a feasibility LPI whose
solution lies inside the feasible set), the same gate.** Workstation:

| Case | +1e-3 | +3e-3 |
|---|---|---|
| example 80 gain | 0.097336492: optimal, eta 3.2e-9, relres 3.4e-7, but feasratio 4.01 (harness: unknown) | **0.097530971 CERTIFIED**: optimal, fr 0.967, eta 7.2e-9 (338,553 variables, m 14,522, 49 s; 4.0 % above the modal 0.0937489) |
| example 77 gain | 0.24367036: optimal, eta 9.9e-8, relres 3.3e-5, fr 0.417 (2 passes, 3,965,208 variables, m 21,816, 1,529 s) | 0.24415721: optimal, eta 7.8e-8, fr -0.51 (1,139 s) |

So by the eta gate of the 12/01 audit (optimal, eta <= 1e-7) example 77 certifies 0.24367 (+0.1 %) and 0.24416; by
the harness gate, which also needs |feasratio - 1| <= 0.3, it does not. Peak 6.7 GB (80), 15.9 GB (77). The 77 run
stopped at its 60-min cap; +1e-2 and +3e-2 queued (07:35), with recert_gain2 on 80 and 77.

**Sol, to 08:20:**
- 2-D estimator, both states in H2, closed loop with L fixed (rc_wav2est, first recert_gain): +1e-3, +3e-3, +1e-2,
  +3e-2: the rebuilt slacks solve OPTIMAL with eta 1.3e-9 to 2.2e-8 but feasratio -0.82 to -0.89, and the zeroed K
  residue 1.2e-7 exceeds its tolerance 2.5e-8: not certified; the fallbacks (12,961,265 variables) infeasible.
  Peak (job) in the summary below.
- the same, gam fixed with Q free (rc_wav2estfix): +1e-3: OPTIMAL, eta 2.2e-8, relres 2.6e-5, feasratio -0.78
  (3,159,960 variables, m 36,536, 2,487 s): passes the eta gate, not the harness gate. Running.
- the same with recert_gain2 (rc_wav2estv2): 1,647 rows in Q alone on 400 Q variables (residual at the solve
  2e-6); projected at +1e-3: rows residual 3.5e-17, |dQ| 8.6e-6. Result: the 15:32 entry at the end.
- 3-D estimator on example 75, closed loop with L fixed, gam fixed above the synthesis bound 0.051894476 with Q
  free (rc_ex75estfix): +1e-3, +3e-3: INFEASIBLE (MOSEK infeasibility certificate; 2,252,447 variables, m 48,090,
  560-620 s): the extracted L does not attain the synthesis bound. Running +1e-2, +3e-2.
- 2-D controller, closed loop with K fixed (rc_wav2ctl): +1e-3: rebuilt slacks OPTIMAL, eta 4.9e-9, residues within
  tolerance, feasratio -0.86: not certified by the harness gate; fallback (14,913,405 variables) infeasible. The
  closed-loop solve itself passes the gate (0.012732875, eta 8.3e-8). Running.

Recurring pattern: MOSEK OPTIMAL with eta well below 1e-7 and feasratio (MSK_DINF_INTPNT_OPT_STATUS) near -0.8.
Such a point passes the eta gate of the 12/01 audit (optimal, eta <= 1e-7) and fails the harness gate (|fr-1| <= 0.3),
which was added on 11/20 against MOSEK statuses that read as optimal without being sound.
- 08:38, rc_ex75estfix done: +1e-2 and +3e-2 also INFEASIBLE (MOSEK infeasibility certificates): the observer L of
  the 3-D 'Q' synthesis leaves a closed loop whose gain exceeds 1.03 times its synthesis bound 0.051894476. The 3-D
  'Q' estimator has no certificate in either form of recertification; the certified 3-D result is the 'P' estimator,
  0.0871294 (eta 2.4e-8).

**Workstation, 07:35-09:04:**

| Case | Result |
|---|---|
| example 80, recert_gain2 (projection onto the 1,146 rows in Q and gam alone; residues after it 1e-23) | +1e-3: optimal, eta 8.4e-10, fr -0.879: not certified; **+3e-3: 0.09753097 CERTIFIED** (fr 0.786, eta 3.0e-9; 338,153 variables, m 13,376, 26 s). Peak 6.7 GB. |
| example 77, gam fixed, Q free | +1e-2: optimal, fr 1.07, eta 1.3e-7; +3e-2: optimal, fr 0.722, eta 1.6e-7 (both 2 passes, 3,965,208 variables, m 21,816, about 1,530 s). Eta stays just above the gate. Peak 15.3 GB. |
| example 77, recert_gain2 (1,536 rows in Q alone on 324 Q variables; |dQ| 2.6e-4) | +1e-3, +3e-3, +1e-2: MOSEK infeasible (fr -1); +3e-2: infeasible, fallback infeasible. Peak 13.2 GB. |

So example 80's gain is certified at 0.0975310 (+0.3 % on the minimizing 0.0972393) by both methods: gam fixed with Q
free, and Q fixed (recert_gain2). Example 77's gain is not: its minimizing solve is inaccurate (relres 4e-4), its
storage is not a certificate at any back-off up to 10 %, and its fixed-gam solves stay at eta 1e-7 to 1.6e-7 (only +1e-3,
eta 9.9e-8 with fr 0.42, passes the eta gate). Next (09:05): example 77's gain under other settings (ex77alt).
- 09:30: the 2-D estimator closed loop (both states in H2, L fixed) passes the eta gate in every form tried (gam fixed,
  Q free: +1e-3 eta 2.2e-8, +3e-3 eta 2.8e-8; Q fixed after the full projection, residues 1e-18: +1e-3 eta 6.3e-9)
  with feasratio -0.77 to -0.82 throughout; the 2-D controller closed loop the same (+1e-3, +3e-3: fr -0.86, -0.84).
- 10:07, rc_wav2estfix done: the 2-D estimator closed loop (both states in H2, L fixed), gam fixed with Q free:
  +1e-2 (0.096968234): optimal, eta 7.6e-8, fr -0.49 (eta gate only); **+3e-2: 0.098888397 CERTIFIED** (optimal,
  fr 0.777, eta 3.3e-8, relres 4.1e-7; 3,159,960 variables, m 36,536, 1,461 s; MaxRSS 29.9 GiB). The extracted L
  attains 0.0989, 1.8 % above its synthesis bound 0.097183946.
- example 77, the gain under other settings (ex77alt, minimizing solves; workstation): file st 0.24342693 (eta 2.7e-7,
  fr 0.33); dD 1: 0.2230739 (eta 7.4e-7, relres 6.6e-5, fr 1.0; 1,449,945 variables, m 21,021, 324 s); deg_Q{2}
  [1 1 1]: 0.23121898 (eta 1.1e-6, relres 6.2e-4). None passes the eta gate; dD 1 is 3.2 % above the modal 0.21612.
- 11:02, rc_wav2ctl done: the 2-D controller closed loop (K fixed), Q fixed (first recert_gain), +1e-3 to +3e-2: the
  rebuilt slacks OPTIMAL with eta 4.9e-9 to 7.7e-9, residues within tolerance, feasratio -0.83 to -0.86 (eta gate
  only); the fallbacks (14,913,405 variables) infeasible. MaxRSS 71.5 GiB. The closed-loop minimizing solve itself
  passes the eta gate (0.012732875, eta 8.3e-8), above the open loop 0.0063822.
- example 77, deg_Q{2} [0 2 2]: 15,984,506 variables, m 53,747 (27 GB working set); stopped by the 2-h cap before
  its solve ended, so the psatz-none variant did not run; both queued again with dD 1 at gam fixed (ex77alt2).

**11:30, example 77 under other settings, concluded (workstation):**

| Setting (the file st otherwise) | Gain, minimizing solve | Recertified, gam fixed with Q free |
|---|---|---|
| file st (dD 0) | 0.24342693, eta 2.7e-7, relres 4e-4 | not at +0.1 % to +3 % (eta 9.9e-8 to 1.6e-7, fr 0.42 to 1.07; 3.97M variables after a raise) |
| **dD 1** (the tier lift) | 0.2230739, eta 7.4e-7, relres 6.6e-5, fr 1.0 (1,449,945 variables, m 21,021, 324 s) | **+1e-2: 0.22530464 CERTIFIED** (optimal, fr 1.05, eta 5.3e-8, relres 3e-7; 1,449,944 variables, m 21,020, 277 s) |
| deg_Q{2} [1 1 1] | 0.23121898, eta 1.1e-6, relres 6.2e-4 | – |
| deg_Q{2} [0 2 2] | 15,984,506 variables, m 53,747: stopped by the 2-h cap | – |
| psatz{2} none | unknown, gam 2.66 (2 passes) | – |

Stability of 77 at dD 1: optimal, eta 1.8e-8, relres 2.3e-6, fr 1.37 (288,324 variables, m 13,629, 70 s; at dD 0:
66,884 variables). So with dD 1 (dropping st.lpi.ineq.dD = 0 from the file) the gain bound of 77 is certified at
0.2253 (+4.2 % on the modal 0.21612; the file st gives 0.2434, +12.6 %, not certified), and stability certifies by the
eta gate at 4.3 times the variables. A change of example 77 for approval; not applied.

**15:32, rc_wav2estv2 ended (Sol job 3000416, stopped by the 8-h limit in its fallback):** the 2-D estimator closed
loop (both states in H2, L fixed), minimizing solve 0.096008152 (eta 2.6e-7, relres 2e-5), Q fixed after the
projection onto the 1,647 rows in Q alone (rows residual 3.5e-17, |dQ| 8.6e-6 of |Q| 0.19), the rebuilt slacks solved
(3,159,560 variables, m 34,889, 2,300-3,400 s each):

| Back-off | gam | Result |
|---|---|---|
| +1e-3 | 0.09610416 | optimal, eta 6.3e-9, fr -0.819: eta gate only |
| +3e-3 | 0.096296176 | MOSEK ILL_POSED (PRIMAL_ILLPOSED_CER), fr -1, eta 0.97 |
| +1e-2 | 0.096968233 | optimal, eta 1.4e-8, fr -0.82: eta gate only |
| +3e-2 | 0.098888396 | MOSEK ILL_POSED, fr -1.001, eta 0.98 |
| +3e-2, fallback (slacks sized from the operator) | 0.098888396 | 12,961,265 variables (6,485,305 scalarized), m 61,574, factor 1.3e9 nonzeros: PRSTATUS -0.83 at iteration 20 after 13,700 s, stopped by the time limit |

Peak host memory 60.4 GiB (MaxRSS, the fallback included); no GPU. The fixed storage of the minimizing solve
certifies no back-off up to +3 %, while gam fixed at the same +3 % with Q free certifies (0.0988884, rc_wav2estfix,
10:07). The certified closed-loop value of the 2-D estimator stays 0.0988884.

Diaries of the Sol runs (rc_wav2est, rc_wav2estfix, rc_wav2estv2, rc_wav2ctl, rc_ex75est, rc_ex75estfix) copied to
sol_logs/; the workstation diaries are in this folder.
