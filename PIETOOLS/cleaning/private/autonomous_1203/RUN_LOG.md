# Autonomous run of 12/03/2026: certify the remaining examples – RUN LOG (read first after a context reset)

Request (maintainer, 12/03 ~04:50): "continue autonomously after the reset for 8 hours trying to certify remaining
examples. using variations on the settings. Use Sol for problems which don't run on this workstation".
Window 04:52 – 12:52. Rules: at most two MATLAB processes; Sol only for programs the workstation cannot run, each job
capped to end inside the window; no commit, no push; certifying settings go to patches (not applied to the example
files); formulation changes are the maintainer's call; 76 waits for D. Jagt's lpivar_2d_new; the pending example 77
change (st.lpi.ineq.dD = 1, uncommitted) stays as it is. Another session is editing the executives (unit box,
PIETOOLS_positivity; uncommitted): leave its files alone.

Targets (12/03 status): 44, X3 (formulation), 50 (primal H2 'oco' eta 4.5e-7; fixed-bound recert failed), 56
(infeasible at light; twin 43 needs deg_Q [1 2 2], 56 at [1 2 2] = 7.86M variables), the own runs of the 77 gain
(eta 7.4e-7 at dD 1) and the 80 gain (eta 1.4e-7).

Work folder (scratch): C:/Users/mpeet/AppData/Local/Temp/claude/363c499c6332a503/af90e0a1-bcff-4e8d-9a24-9aa4c52491cc/scratchpad/auto1203
- av.csv: variants, '|'-separated: tag|id|file|index|mods (statements on st)|flags (base overrides)|stop|tree.
- av_one.m TAG: one variant through the library path with the eta gate; appends av_results.csv; logs/TAG.log.
- av_queue.sh QUEUE MAXGB: runs the tags of a queue file ("tag cap"), watchdog per run; logs/QUEUE.progress.
- Tree 'ndopvar' = ../platedj/ndopvar/PIETOOLS: export of b4924d60 with the examples as at HEAD c4557f5e plus the
  pending 77 change; code identical to HEAD (a2edcf65 changed get_lift_degs only for operators without spatial
  variables). The other session's uncommitted unit-box executives are NOT in it.

## Log
- 04:57 runner smoke test: d43_122 (43 as shipped) certified, 132,609 variables, eta 2.9e-9, 33 s.
- 04:58 queue A (43 degree probes, 80 gain, 50 H2, 44/X3) and queue B (56 sizing at [1 2 2], [1 1 2], [1 2 1]
  stopped before the solver; then the 77 gain) started.
- 05:01 tree 'unitbox' = 'ndopvar' with the other session's uncommitted unit-box executives (9 files + exec_unitbox.m, snapshot 05:00:57; H2_norm 94545a01, stability f215ba55, Hinf_gain a64f07d9, exec_unitbox 632d15b0); variants u50_*, u56_base queued (qC, after queue A).
- 05:02 43 degree probes (light 'Q' dD 0 cap_inc auto): [1 2 2] certified 132,609 (eta 2.9e-9); [1 2 1] certified
  273,135 (eta 1.4e-10); [0 2 2] unknown 525,062; [1 1 2], [0 1 2], [0 2 1] infeasible. [1 2 2] is the smallest.
- 05:02 56 sized at deg_Q{3} [1 2 2] (dD 0, cap_inc auto; stopped before the solver): m 135,522, n 7,857,280, nnz
  43.9M, K.f 10,000, K.s 7 x 612 + 7 x 864 (plain + face terms of two slacks), rows per block 14.8k-24.3k, none
  touching two blocks, 75,633 rows in Q alone. Above this workstation.
- 05:05 Sol job 3079084: x56_122 (56 at [1 2 2], dD 0, cap_inc auto, 'Q' light), public, 64 cores, 384 GB, 7 h
  cap (ends inside the window); /scratch/mpeet/pietools/auto1203 (tree.tar sha256 05232d9a, av_files c5efb3ab).
  d43_122_psn (43 at [1 2 2] with psatz 'none') appended to queue B: a cheaper 56 variant if it certifies.
- 05:16 80 gain (stability off): base 0.0972393 eta 1.36e-7 refused (338,554); dD 0 CERTIFIED 0.1543955 (eta 2.3e-8,
  609,151; loose); **dD 2 CERTIFIED 0.0961074 (eta 1.2e-8, 948,378, 514 s, 10.1 GB)** – the own run certifies, tighter
  than the fixed-bound 0.0975310; deg_Q{2} [0 1 1] refused (1.5e-7). Full run at dD 2 (f80_dD2) appended to queue A.
  77 gain base (dD 1): 0.2230739 eta 7.4e-7 refused (as before).
- 05:18 Sol job: g77_dD2 (77 gain at dD 2, stability off), 32 cores, 128 GB, 3 h cap.
- 05:35 80 gain: psatz{2} 'none' CERTIFIED 0.0961421 (eta 2.6e-8, 1,365,315, 860 s); 'faces1' and dw_Q 1 = the
  shipped program (refused). 77 gain at dD 2 (Sol 3079868, 4 min, MaxRSS 13.4 GiB): optimal 0.22478049, eta 3.3e-6,
  refused (599,385 variables, m 22,865; Gram [642 162 x4]). Sol 3079084 (56 at [1 2 2]): built, MOSEK started 05:36.
- 05:46 80 gain heavy tier CERTIFIED 0.0961119 (eta 5.1e-9, 949,742, 497 s). 77 gain psatz 'none' stopped by the
  1,500 s cap. 50 control (h50_base) refused, eta 4.5e-7 (125 s).
- 05:47 Sol 3079084 (56 at [1 2 2]) MOSEK log (diary x56_122.log on Sol): presolve 135,522 -> 61,751 rows (7,999
  linear dependencies); factor 8.38e8 nonzeros, 2.26e13 flops; ~116 s per iteration; PFEAS 5.7, 1.8, 0.49, 0.093,
  0.020 at iterations 0-4, PRSTATUS ~0.98: converging, about 1 h projected.
- 05:55 77 gain: dw_Q 1 = shipped (refused, 7.4e-7); deg_Q{2} [1 1 1] optimal 0.22217624 eta 4.3e-6 refused. 50 H2
  form 'o': unknown (1,585,445), refused. Queued on B: 77 at the heavy tier (with and without deg_Q{2} [0 1 1]).
- 06:11 **50 CERTIFIED with dD 1** (h50_dD1: H2 'oco', light, st.lpi.ineq.dD = 1 in place of 0): bound 0.80734369
  (shipped 0.878, eta 4.5e-7), eta 2.6e-8, 2,158,561 variables, m 18,134, 1,163 s. A settings-only patch candidate.
- 06:11 Sol 3079084 (56 at [1 2 2]) ended: MOSEK stall from iteration 15 (PFEAS 1.8e-5, PRSTATUS -0.76), UNKNOWN,
  eta 3.4e-6, refused; 48 min, MaxRSS 44 GB. 77: dD 2 on the workstation 0.2256071 eta 3.3e-6 (agrees with Sol),
  heavy + deg_Q{2} [0 1 1] = the shipped program (refused). 43 with psatz 'none': unknown (faces needed).
- 06:12 Next for 56: in 43 the PDE state (one variable) gets light deg_Q{1} = [4 2 2]; in 56 the PDE state (two
  variables) gets deg_Q{2} = 1. Sizing 56 at deg_Q{3} [1 2 2] with deg_Q{2} [2 2 2] (s56_q2a) and [4 2 2] (s56_q2b),
  stopped before the solver, appended to queue B; Sol runs x56_q2a/b to follow.
- 06:14 Sol jobs x56_q2a (deg_Q{2} [2 2 2]) and x56_q2b ([4 2 2]), deg_Q{3} [1 2 2], dD 0, cap_inc auto; 64 cores, 384 GB, 4 h cap each.
- 06:22 56 sized with deg_Q{2} [2 2 2] and [4 2 2]: identical to [1 2 2] (same m, n, K.f 10,000): deg_Q is indexed
  by the number of variables of the PIE, not per space (43 uses deg_Q{2} for its whole Q). Sol 3083546/7 cancelled
  before start. 77 heavy tier stopped on the workstation at 30.2 GB (352 s).
- 06:24 Sol: 3084216 x56_122_dD1 (56 [1 2 2], dD 1), 3084217 x56_222 (56 [2 2 2], dD 0), both 64 cores, 384 GB,
  5 h; 3084218 g77_heavy (77 gain, heavy tier), 32 cores, 256 GB, 3 h. Workstation queue B2: sizes of the two 56.
  Patch prepared (not applied): patches/example_50_dD1.patch + pfiles/PIETOOLS_PDDE_Ex.m (dD 1, memory 9 GB,
  settings comment corrected, header log).
- 06:37 56 sizes: [1 2 2] dD 1: m 130,614, n 4,156,352 (half of dD 0), K.s 7 x 456 + 7 x 620; [2 2 2] dD 0: m 138,686,
  n 7,859,628, K.f 12,348. 50 'o' with dD 1 stopped by the 1,500 s cap. f80_dD2 (full example 80 at dD 2) started on
  queue B3 (also still at the end of queue A: a second run there is a repeat).
- 06:51 **80 CERTIFIED at dD 2, full example run** (f80_dD2): stability optimal eta 1.1e-9 (939,320), gain 0.096107362
  eta 1.2e-8 (948,378), 848 s, peak 13.91 GB. Patch prepared (not applied): patches/example_80_dD2.patch +
  pfiles/PIETOOLS_PDE_Ex_2D_Wave_Eq_Disturbance.m (st.lpi.ineq.dD = 2, memory 14 GB, header log).
  50: psatz 'none' unknown (0.828); dw_P 1 = shipped program. Sol 56 jobs resubmitted smaller: 3085758 x56_122_dD1
  (32 cores, 128 GB, 4 h), 3085759 x56_222 (32 cores, 160 GB, 4 h); 3084218 g77_heavy running.
- 07:12 50: **stripped tier CERTIFIED 0.86858353** (eta 2.9e-8, 404,021 variables, 69 s) – the cheapest certificate,
  looser than dD 1 (0.80734369, 2.16M, 19 min); heavy tier unknown 0.267 (4.19M, eta 1.5e-7; not a certificate).
  44 with psatz{1} 'faces1': unknown. Sol: 3085758 (56 [1 2 2] dD 1) at iteration 5, PFEAS 6.0e-3; 3085759 (56
  [2 2 2]) running; 3084218 (77 heavy) running 48 min.
- 07:13 queue B4: 77 gain at the stripped tier (with and without deg_Q{2} [0 1 1]).
- 07:28 Sol 3085758 (56 [1 2 2] dD 1) ended UNKNOWN, eta 3.7e-7, 32 min: iteration 17 PFEAS 9.5e-7, PRSTATUS -0.99,
  DOBJ rising to 17.4 – heading to primal infeasibility, as at dD 0. 77 stripped: 0.22217624 eta 4.3e-6 refused.
  f80_dD2 repeated (queue A): identical. Queue A done; queue C (unit box) started. Submitted x56_122_dw1 (slack
  weight +1) and x56_133 (deg_Q{3} [1 3 3]), dD 1, cap_inc auto, 32 cores, 192/256 GB, 4 h.
- 07:32 Unit box (tree 'unitbox'): 50 shipped (dD 0) CERTIFIED 1.0828709 (eta 8.4e-9, 503,633, 68 s) – but larger
  than the original-domain values; 50 'o' unknown. 77 stripped + deg_Q{2} [0 1 1] = the shipped program (refused).
- 07:36 **Reference H2 norm of 50** (h2ref50.m: sine modes of the heat equation on [0,pi], each a scalar DDE; impulse
  response by Heun steps; converged in h, T and modes): ||G||_2 = 0.802197. Every certificate is above it: light
  dD 1 0.80734369 (+0.6 %), stripped 0.86858353 (+8.3 %), unit box dD 0 1.0828709 (+35 %). No false certificate;
  the dD 1 patch is valid and nearly tight. The unit-box map is sound here but looser at the same degrees.
- 07:37 tree 'final' = 'ndopvar' with the patched files of 50 (dD 1) and 80 (dD 2); queue B5: F50, F80 (the patched files through the library path).
- 08:00 **F50 (the patched 50 file) CERTIFIED through the library path: 0.80734369, eta 2.6e-8, 2,158,561, 1,064 s.**
  Unit box 50 dD 1: CERTIFIED 0.86557772 (eta 3.1e-8; valid, looser). Sol 56: [2 2 2] dD 0 UNKNOWN (eta 9.7e-8 but
  PRSTATUS -0.88, 50 min), [1 2 2] dD 1 + dw_Q 1 identical to [1 2 2] dD 1 (dw_Q not read by this test), [1 3 3]
  dD 1 = 25.9M variables, m 445,000 (cancelled, cannot finish in 4 h). Every degree to [2 2 2] trends infeasible.
  Submitted 3087336 u56_122_dD1: 56 [1 2 2] dD 1 on the unit-box snapshot (Sol tree unitbox, hashes as on 05:01).
- 08:08 **F80 (the patched 80 file) CERTIFIED through the library path: stability eta 1.1e-9, gain 0.096107362 eta
  1.2e-8, 790 s.** Unit box 56 light: infeasible (2,524,300). 44 heavy dD 0: unknown. pX3_psf failed in av_one
  (the id X3 read as a number; fixed: text columns read as text) and requeued. Sol 3084218 (77 heavy): 15.2M
  variables, m 63,591, ~12 min per iteration, iteration 8 at 1 h 42 min (will hit its 3 h cap). Workstation queues
  B6/B7: 77 gain at dD 0/1 with deg_Q{2} [1 1 1], [0 1 2], [0 2 1] and psatz 'none'.
- 08:33 77 gain: dD 0 psatz 'none' unknown (bound 2.66, eta 3.1e-7); dD 0 deg_Q{2} [1 1 1] 0.23121898 eta 1.1e-6
  refused; dD 1 [0 1 2] stopped by the 1,500 s cap (15.8 GB). Queued: g77_P (gain form 'P') on B6; Sol
  x56_122_dD1_nocap (56 [1 2 2] dD 1 without cap_inc 'auto'), 32 cores, 192 GB, 3.5 h.
- 08:58 56: unit box [1 2 2] dD 1 UNKNOWN (eta 4.6e-8; iteration 26 PRSTATUS -1.00, DOBJ 2.0e4: near a certificate of
  infeasibility); without cap_inc 'auto' the same program as with it. Every Q degree to [2 2 2] on both domains:
  infeasible trend; [1 3 3] is 25.9M variables. 77: dD 0 [0 1 2] 0.22315729 eta 7.9e-6 refused (3,965,561); dD 1
  [0 2 1] stopped by the cap. Soundness controls (ctl.m, chained after queue B6): 80 gain fixed 0.090 (< modal
  0.0937489) at dD 2; 50 H2 fixed 0.790 (< 0.802197) at dD 1; 77 gain fixed 0.210 (< modal 0.21612) at dD 1.
- 09:25 77: gain form 'P', dD 0 [0 2 1], dD 1 [0 2 1] all stopped by the 1,500 s cap; heavy tier (Sol 3084218)
  TIMEOUT at 3 h, MaxRSS 57 GiB. X3 faces1: infeasible. Sol g77_P submitted (3 h). Workstation queue B8: sizes of
  56 at [1 2 3] and [1 3 2] (dD 1). Soundness control 80 running (ctl.m).
- 09:30 ctl 80 on the workstation stopped at 33.4 GB (the fixed gain below the modal value raises the slack); moved
  to Sol as ctl80 (av_one with st.sop.gam_fixed = 0.090, dD 2). 56 sizes at dD 1: [1 2 3] m 243,629, n 14.5M;
  [1 3 2] m 234,281, n 6.8M (K.s 7 x 600 + 7 x 780). Sol: x56_132_dD1 (64 cores, 256 GB, 3 h 15) and ctl80.
- 09:57 Soundness control 50 (H2 fixed 0.790 < 0.802197, dD 1, patched file): pass dw 0 (2,158,561, the certified
  program) UNKNOWN, residual 360, eta 2.0e-7: refused, as a sound LPI must; the dw 1 pass was stopped by the
  1,500 s cap (21.6 GB). Sol ctl80 (gain fixed 0.090 < 0.0937489, dD 2): iteration 19 PRSTATUS -0.92, DOBJ rising
  (heading to infeasible). Sol g77_P (gain form 'P'): heading to infeasible (waves have no 'P' certificate).
- 10:16 Soundness control 77 (gain fixed 0.210 < 0.21612, dD 1): pass dw 0 (1,449,944, the certified program)
  UNKNOWN (divergent), refused; dw 1 stopped by the cap (20.5 GB). g77_P (Sol): unknown, value 29.0 (gain form 'P'
  fails, as for waves). x56_132_dD1 still pending: time limit cut to 2 h 20 min so it ends inside the window.
- 10:19 Queues B9/B10: 77 gain (dD 1) with MOSEK tolerances PFEAS/DFEAS/REL_GAP 1e-10 (tolA), plus NEAR_REL 1 (tolB), and rescale_b false (nores).
- 10:43 77 with MOSEK tolerances 1e-10 (tolA, tolB): both stopped by the 1,500 s cap. Sol x56_132_dD1 cancelled
  before it started (it could not end inside the window; ~3 h estimated). Queue B11: 50 at the stripped tier with
  dD 1 and dD 2 (a cheaper tight certificate?).
- 10:54 50 stripped dD 1: the program of h50_strip (every tier sets dD 1; the shipped 50 file overrides it with 0),
  CERTIFIED 0.86858353. 50 stripped dD 2: CERTIFIED 0.85266316 (eta 9.6e-8, 1,160,145 variables, 575 s) – between
  stripped dD 1 (0.8686) and light dD 1 (0.8073). 77 gain with rescale_b false: 0.2228251, eta 2.2e-6, refused.
  Sol ctl80 (80 gain fixed 0.090 < modal 0.0937489, dD 2): UNKNOWN, eta 2.7e-8, refused (sound); 6,862,510
  variables, m 58,219, 69 min, MaxRSS 44.1 GiB. All three soundness controls refuse.
- 10:56 56 delay diagnostics (for r = 2.9 the system is stable if and only if tau < tau* = 1.034726; the example
  uses 0.9 tau*): copies e56_tau25.m, e56_tau50.m with tau = 0.25 tau*, 0.50 tau*. Sol 3090899 t56_25, 3090900
  t56_50 at deg_Q{3} [1 2 2], dD 1 (4,156,352 variables, m 130,668), 32 cores, 128 GB; 3090900 time limit cut to
  1 h 10 min (ends inside the window). Workstation queue B12: the two copies at the shipped light settings (w56_25L,
  w56_50L; the light run of 56 peaked at 19.0 GB, 1,145 s).
- 11:13 56 light at 0.25 tau* (w56_25L): UNKNOWN, eta 3.3e-8, PRSTATUS -0.999 from iteration 16 (2,524,300
  variables, 883 s, peak 19.6 GB): the light settings refuse even at a quarter of tau*, so the delay does not bind
  at light. The 1-D twin 43 certifies at 0.966 tau* with the same first-mode equation; at tau -> 0 the 2-D margin
  is 0.1 of the first Dirichlet eigenvalue 2 (5 %), the 1-D margin 0.1 of 1 (10 %). Queue B13 (parallel, small):
  w56_0L = e56_tau0.m, the tau -> 0 limit x_t = Lap x + 1.9 x on [0,pi]^2 at light.
- 11:15 w56_0L (tau -> 0 limit, light): CERTIFIED, eta 1.1e-10, 72,100 variables, m 3,281, 8.7 s. Sol t56_25 (0.25
  tau*, [1 2 2] dD 1): UNKNOWN (divergent), eta 1.1e-5, residual 0.27, PRSTATUS -0.50 stalled from iteration 13;
  4,156,352 variables, m 130,668, 20 min, MaxRSS 31.6 GiB. 56 fails at every delay tried while its delay-free limit
  and its 1-D twin certify: the obstacle is the coupling of the 2-variable state x1 with the 3-variable state x2.
  Queued: w56_cascL (e56_casc.m: the states and BCs of 56, x1_t = Lap x1 + 1.9 x1 without the feedback
  x2(s3=tau), a stable cascade) at light after w56_50L (queue B14); sizes of 56 in the form 'P' with patterns{3}
  'uniform' (the tiers) and 'separable' (mixed letters such as aab: multiplier in s1, s2, integral in s3, the
  shape of the delay cross term), queue B15.
- 11:19 Sizes of 56 in the form 'P' (stopped before the solver): 'uniform' 829,508 variables, m 19,116, K.s 34 + 7 x
  344; 'separable' 831,056, m 24,104, K.s 52 + 7 x 344 – a third of the 'Q' form at light. Both solved on the
  workstation (queue B16, nominal tau).
- 11:20 Sol t56_50 (0.50 tau*, [1 2 2] dD 1): UNKNOWN (divergent), eta 5.2e-5, PRSTATUS -0.99; 20 min, MaxRSS
  31.5 GiB.
- 11:30 56 in the form 'P' (nominal tau): 'separable' INFEASIBLE (certificate of infeasibility, PRSTATUS -1.00;
  305 s, peak 12.5 GB), 'uniform' INFEASIBLE (354 s, 12.5 GB). The 3-D storage of the tiers is small (lengths
  d2 2, d3(a,b) [1 2]: constant multipliers). Queue B17: 43 in the form 'P' (does 'P' at these lengths certify the
  1-D delay structure?) and the cascade e56_casc in the form 'P'.
- 11:34 w56_50L (light, 0.50 tau*): INFEASIBLE (certificate, PRSTATUS -1.00; 1,264 s, peak 19.3 GB). 43 in the form
  'P' (tier storage): INFEASIBLE at dw 0 and 1 (4,825 and 8,173 variables) – the 'P' storage at the tier lengths
  fails on the 1-D twin too, so the 'P' failures of 56 are not specific to three variables. Started: w56_cascL
  (cascade, 'Q', light) on the workstation; Sol 3092630 t56_casc122 (cascade, deg_Q{3} [1 2 2], dD 1), 32 cores,
  128 GB, 1 h limit (expected about 20 min).
- 11:36 Cascade in the form 'P' (w56_cascP, tier storage): UNKNOWN (divergent), eta 1.9e-3, 829,508 variables, m
  19,093, 312 s, peak 12.5 GB. With 43 in 'P' infeasible, the 'P' storage at the tier lengths is too small for a
  delay coupling in any dimension; the 'Q' cascade decides.
- 11:37 Sol 3092669 t56_decL: e56_dec.m, the states of 56 decoupled (x2(s3=0) = 0; block diagonal, stable), light,
  32 cores, 96 GB, 50 min limit – does the presence of a 3-variable state beside a 2-variable one defeat the LPI?
- 11:47 **Cascade CERTIFIED in 'Q' at light** (w56_cascL: e56_casc.m, the states and BCs of 56 without the delayed
  feedback): eta 8.4e-9, 2,524,300 variables, m 51,558, 753 s. The boundary coupling x2(s3=0) = x1 between the
  2- and 3-variable states is not the obstacle; the delayed feedback -x2(s3=tau) in the x1 equation is. 56 refuses
  at 0.25 tau*, where the rightmost root is about -0.135 (s = 0.9 - exp(-s tau), first order in tau: -0.1/(1-tau)),
  further left than at tau -> 0 (-0.1), which certifies in 9 s – consistent with a defect in the conversion of
  that term. Tests: e56_flip.m (feedback +x2(s3=tau): unstable for every tau; a certificate would expose a sign
  error), light, queue B18; 43 (ships at tau = 1 exactly, so an error scaling with tau is invisible there) at
  tau = 0.5 and 0.25 (copies e43_tau50.m, e43_tau25.m), queue B19.
- 11:50 43 at tau = 0.5: CERTIFIED (eta 2.0e-8, 132,609 variables, 11.5 s); at tau = 0.25: CERTIFIED (eta 4.9e-10,
  9.9 s): in two variables the delayed term converts correctly at any tau. Queue B20 (parallel, cap 16 GB):
  w56_nos2L = e56_nos2.m, 56 without derivatives in s2 (for each s2 the 1-D twin 43; a PIE in three variables
  with the delay structure of 43), light.
- 11:53 w56_nos2L (light default degrees): INFEASIBLE (certificate), 937,960 variables, m 23,914, 185 s, peak 9.5 GB –
  not yet comparable: 43 itself is infeasible at low Q degrees ([1 1 2], [0 1 2], [0 2 1]) and certifies with its
  shipped settings. The comparable run: e56_nos2 with deg_Q{3} [1 2 2], dD 0, cap_inc 'auto' (43 as shipped in
  deg_Q{3}): Sol 3093241 t56_nos2_122 (32 cores, 128 GB, 55 min) and, after the flip run, the workstation
  (w56_nos2_122, queue B21); the first to finish counts.
- 11:55 Sol 3092669 t56_decL (states of 56 decoupled, light): CERTIFIED, eta 9.1e-9, 2,524,300 variables, m 50,196,
  12.6 min, MaxRSS 41.3 GiB. With the cascade certified, every structure of 56 except the delayed feedback
  certifies at light. Sol 3093241 (nos2 at the 43 settings) started 11:55.
- 12:07 w56_flipL (feedback +x2(s3=tau), unstable for every tau): INFEASIBLE (certificate), 2,524,300 variables,
  1,108 s – no sign error in the conversion. Workstation: w56_nos2_122 started.
- 12:08 **e56_nos2 at the settings of 43 (deg_Q{3} [1 2 2], dD 0, cap_inc 'auto'): INFEASIBLE** (MOSEK certificate,
  PRSTATUS -1.00), 869,824 variables, m 60,888: Sol 3093241 89 s (MaxRSS 10.4 GiB), workstation w56_nos2_122 92 s
  (identical). For each s2 the system is 43, which these settings certify in two variables (132,609 variables, m
  5,086); the lifted certificate P_43 (x) I_s2 of 43 is not in the three-variable program. Sol 3092630 (cascade,
  [1 2 2] dD 1): optimal but eta 1.8e-7, refused (the light cascade certifies). Submitted Sol 3093606
  t56_nos2_222, 3093607 t56_nos2_133 (does degree rescue it?); workstation: e56_nos2b.m, the same system ordered
  as 43 (s1 space, s2 delay) with the trivial direction last (w56_nos2b_122).
- 12:11 w56_nos2b_122 (reordered): INFEASIBLE, 869,824 variables, m 60,888, 95 s – not an ordering effect. The slack
  default wmin is [2 2 0] (2 in one and two variables, 0 in three or more): 43 runs with wmin 2, its
  three-variable lift with wmin 0. Workstation: w56_nos2_122w = nos2 at the 43 settings with wmin [2 2 2].
  Sol 3093606 (nos2 [2 2 2]): 872,172 variables, slacks the same size as at [1 2 2].
- 12:14 wmin [2 2 2]: the same program (869,824, identical iterates), INFEASIBLE – wmin is not the cause. Slack
  Gram blocks: 43 (two variables, certified) [234 84 84 84 84] and [165 74 74 74 74]; nos2 (three variables)
  [216 x 7] and [276 x 7]: the plain block of the three-variable lift (216) is smaller than that of 43 (234), so
  it cannot hold the lifted basis of 43 even at degree 0 in s2; the face terms stay at the plain degree. Queue
  B24: nos2 at the 43 settings with dD 2 and dD 3.
- 12:17 nos2 at the 43 settings: dD 2 INFEASIBLE (blocks [220 x 7], [266 x 7], 844,092 variables); dD 3 INFEASIBLE
  ([132 x 7], [282 x 7], 688,636): in three variables the lift does not grow with dD. Sol 3093606 nos2 [2 2 2]:
  INFEASIBLE (872,172, slacks as at [1 2 2]; 2.3 min, MaxRSS 10.3 GiB).
- 12:33 nos2 [1 2 2] dD 0 with cap_inc off: INFEASIBLE with a larger lift ([324 x 7], [402 x 7]; 1,876,060
  variables, m 67,753, 296 s, peak 15.2 GB); dD 2 with cap_inc off (4,066,332 variables, blocks 500, 574) stopped
  at the 600 s cap. Sol 3093607 nos2 [1 3 3] (blocks 360, 432): UNKNOWN (divergent), PRSTATUS -1.00, eta 9.5e-9
  refused; 2,258,652 variables, m 226,667, 5.7 min, MaxRSS 27.1 GiB. No Sol job remains.
- 12:36 1-D heat x_t = x_{s1s1} + 0.9 x with trivial directions (e2_heat1d.m, e3_heat1d.m), light: CERTIFIED in two
  (83,400, eta 4.4e-12) and three variables (139,348, eta 1.6e-12) – the defect needs the delay coupling.
- 12:38 **Minimal case.** The scalar delay equation a' = 0.9 a - a(t-tau), tau = 0.9 tau* (first mode of 43 and
  56), as a family over trivial directions, no spatial derivatives: e2_dde.m (x1 in one trivial variable, x2 in
  two; PIE in two variables) CERTIFIED at light (76,002, eta 6.3e-12) and at the 43 settings (25,000, eta
  1.7e-12); e3_dde.m (x1 in two trivial variables, x2 in three) INFEASIBLE at light (670,175, m 13,616, 38 s) and
  at the 43 settings (115,035, m 27,592, 12 s). One extra direction without derivatives turns a certified
  program into an infeasible one. The dual form 'Qd' splits the same way (e3_dde
  INFEASIBLE, 115,035; e2_dde CERTIFIED, 37,016, eta 1.3e-11): the defect does not depend on the direction of the
  cross-dimension map. End of the experiments (12:39).
