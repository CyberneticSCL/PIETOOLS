# 2-D Kirchhoff plate examples 76-79 (and 80) – notes, 12/01/2026

Record of the runs behind the example files of the PDE library cases 76-80.
Workstation: 64 GB, MATLAB R2025b, MOSEK 11.0.30, one MATLAB of this study
at a time (another session ran one MATLAB beside it). Rows: `results.csv`
(harness `plate_study.m`, labels `<plant>_<exec>_<tier>[_<variants>]`),
`acceptance.csv` (library path, `libcheck.m`: the example file, its flags and
st, `convert_PIETOOLS_PDE`, `PIETOOLS_auto_execute`), peaks in `peaks.log`,
the order of the runs in `chain.log`. Modal references: 20 odd modes per
direction (`plate_study.m`, `plate_refs.m`; the weighted references and the
static-estimate bound recomputed in Wolfram, 12/01).

Plant labels of the harness (all hinged, moment-velocity form v = Lap x,
x2 = x_t in H^(2,2), Dirichlet on every edge, a = 1):

| label | input | outputs |
|---|---|---|
| mv | w(t,s) in L2 | z = int v |
| mvw | w(t) through b | z = int v (the plant of example 77) |
| mvobs | w(t,s) in L2, noise w2 | z = int v, y = int v + w2 |
| mvobs2 | w(t) through b | z = int v, y = int x2 |
| mvctl | w(t), u(t) through b | z = [int v; u] |
| mvv | w(t) through b | z = int x2 |
| mvvobs | w(t) through b | z = int x2, y = int v |
| mvvobsb | w(t) through b | z = int x2, y = int 36 b x2 |
| mvvctl | w(t), u(t) through b | z = [int x2; u] |

b = s1(1-s1)s2(1-s2); variant `b16` scales it to 16 b (maximum 1); `mr0`
sets `sop.max_raise(2) = 0` (first pass only).

## What each example ships

| case | file | tests (form) | plant | st | library-path result (`acceptance.csv`) | variables, m | time |
|---|---|---|---|---|---|---|---|
| 76 | `2D/PIETOOLS_PDE_Ex_2D_Plate_Eq.m` | stability ('Q') | clamped plate, structural damping, u = [w; w_t] in H^(4,4) (Jagt and Peet 2025, Sec. 7.2.3) | light | not run: does not fit 64 GB (harness `cl_stabQ_light` stopped at 30.1 GB after 263 s) | 26,195,600, 111,083 | – |
| 77 | `2D/Hinf_Gain_Examples/PIETOOLS_PDE_Ex_2D_Plate_Eq_Hinged.m` | stability ('Q'), gain ('Q') | hinged, moment-velocity; w(t) through 16 b; z = int v | light, `sop.deg_Q{2} = [0 1 1]`, `lpi.ineq.dD = 0` | stability optimal; gain optimal 0.24342693 vs modal 0.216124 (+12.6 %) | 66,884, 5,885; 1,367,129, 13,577 | 328.5 s (both) |
| 78 | `2D/Hinf_Optimal_Observer_Examples/PIETOOLS_PDE_Ex_2D_Plate_Eq_with_Observed_Output.m` | H-infinity estimator | w(t) through b; z = int x2; y = int 36 b x2 | light | optimal 0.0054049387 (first pass unknown 0.052572333, certified after the raise); open loop 0.0134900, static-estimate error 0.000295 | 3,024,225, 20,816 | 2,020.8 s |
| 79 | `2D/Hinf_Optimal_Controller_Examples/PIETOOLS_PDE_Ex_2D_Plate_Eq_with_Controlled_Input.m` | H-infinity controller | w(t), u(t) through b; z = [int x2; r u], r = 0.01 | light | optimal 0.0099719142 at the first pass; open loop 0.0134900 (73.9 %), lower bound of every controller 0.00803 | 765,034, 12,315 | 164.7 s |
| 80 | `2D/PIETOOLS_PDE_Ex_2D_Wave_Eq_Disturbance.m` (not edited) | stability ('Q'), gain ('Q') | 2-D damped wave, distributed w | light | stability optimal; gain optimal 0.097239253 vs 0.0937489 (+3.7 %) | 333,080, 13,581; 338,554, 14,523 | 194.7 s (both) |

b = s1(1-s1)s2(1-s2). Every result above is solver status `optimal` from
MOSEK through the executive, at the light tier with the deltas listed, on
the workstation. Simulations of the extracted gains: Open items.

## Measured rows behind each choice

**76 (clamped, Jagt and Peet 2025, Sec. 7.2.3).** `cl_stabQ_light`: 26,195,600
decision variables, m = 111,083 (Gram blocks [3200 1800 1800 1800 1800] and
[1440 480 480 480 480], sized from the operator); stopped at 30.1 GB after
263 s, after the SDP was built (no solver iteration logged). The file ships stability = 1, 'Q', light,
with the comment that the program does not fit a 64 GB workstation. Not run
through the library path.

**77 (hinged, gain).** Stability 'Q' at light + `deg_Q{2} = [0 1 1]` +
`dD = 0`: optimal, 66,884 variables, m 5,885, 9.5 s (`mv_stabQ_light_dD0+degQ011`;
identical in acceptance: 66,884, m 5,885). Gain 'Q' with the same settings:
unscaled weight, `mvctl_hinfQ_light_dD0+degQ011` optimal 0.017161242 vs modal
0.013507727 (+27.0 %), 1,372,146 variables, m 13,652, 401 s; weight 16 b
(shipped), acceptance optimal 0.24342693 vs modal 0.216124 (+12.6 %),
1,367,129 variables, m 13,577; both tests 328.5 s in the library path.

**80 (2-D damped wave, not edited).** Acceptance: stability 'Q' optimal,
333,080 variables, m 13,581; gain 'Q' optimal 0.097239253 vs modal 0.0937489
(+3.7 %), 338,554 variables, m 14,523; both tests 194.7 s.

**78 (observer).** Sequence: y = int x2, z = int v (`mvobs2`): unknown at
both passes (34.04, 36.51); y = int v, z = int x2 (`mvvobs`): unknown at the
first pass (0.0906), optimal 0.015522442 after the raise – above the open
loop 0.0134900 (+15.1 %); y = int 36 b x2, z = int x2 with the weight 16 b
(harness `mvvobsb_hest_light_b16`, then library path): unknown at the first
pass (0.17767803) and after the raise (0.068312364; open loop 0.215840),
3,024,225 variables, m 20,816, 2,207 s; the same plant with the weight b
(shipped, library path): unknown at the first pass (0.052572333; 761,409
variables, m 12,220, 283.5 s), **optimal 0.0054049387** after the raise
(3,024,225 variables, m 20,816, 1,708.3 s; 2,020.8 s in all, peak 14.65 GB).
Open loop (L = 0) 0.0134900, so the certified bound is 40.1 % of the open
loop and 18 times the error of the best static estimate z_hat = c y
(0.000295 at c = 0.69; Wolfram, dense grid in om up to 3000 rad/s). A lower
bound for the dynamic estimator was not derived.

**79 (controller).** Sequence: z = [int v; u], weight b (`mvctl_hctrl_light`,
rerun `_r60`): unknown 0.51386864, then 0.3526209 after the raise (3,031,738
variables, m 20,937, 1,442 s, peak 15.1 GB); dD 0 (mr0): unknown 8.4263494.
z = [int x2; u]: weight b, first pass (`mvvctl_hctrl_light_mr0`) unknown
0.15857156; weight 16 b, library path: unknown 0.83911237, then optimal
0.25947329 after the raise, above the open loop 0.215840 (+20.2 %; 2,444 s,
15.01 GB); weight b, library path: unknown 0.15857156, then optimal
0.016727187 after the raise, above the open loop 0.0134900 (+24.0 %; 1,585 s,
15.03 GB). Mechanism of the bound above the open loop (derived, not a
solver limit): w and u enter through the same b, so int x2 = G (w + u) for
every controller, and |T(i om)|^2 >= min_t (|G|^2 |1 + t|^2 + r^2 |t|^2) =
r^2 |G|^2 / (r^2 + |G|^2); at the peak of |G| this is 0.0134888 for r = 1,
0.009 % below the open loop – control of unit weight cannot improve on
u = 0. With the control weight r = 0.01 in z (lower bound 0.00803, shipped):
**optimal 0.0099719142 at the first pass** (765,034 variables, m 12,315,
155.7 s solve, 164.7 s in all, peak 6.51 GB), between the lower bound and
the open loop.

## What did not certify, and why (measured)

- **Distributed disturbance w(t,s) in L2, gain 'Q' (mv).** Unknown on every
  lever: 1.1259758 (dD 0, `deg_Q` [0 1 1], 499,405 variables), 0.57660182
  (dD 1, 2,121,165), 1.7224945 (cap 0), 6.6074129 (no face terms), a = 2:
  1.0432083, a = 5: 0.65441385; modal 0.405827 (a = 1). The weighted
  disturbance certifies (77). Mechanism not identified beyond this
  measurement.
- **Storage form P >= eppos I on the moment output z = int v.** Gain 'P'
  (`mvw_hinfP_light_mr0`): unknown 57.342865 (761,401 variables, m 12,240);
  gain 'Pd' on the controller plant (`mvctl_hinfPd_light`): unknown 1.429275
  at the first pass (765,026, m 12,315), the raise stopped by hand (3,031,730
  variables, a raise of that size takes about 22 min); estimator with
  y = int x2 (`mvobs2_hest_light`): unknown 34.037083 then 36.508269 after
  the raise (3,024,225 variables, m 20,836, 1,518 s); controller
  (`mvctl_hctrl_light_r60`): unknown 0.51386864 then 0.3526209 after the
  raise (3,031,738, m 20,937, 1,442 s). Modal 0.0135077. The direct form 'Q'
  certifies the same open loop (77); the synthesis LPIs have only the
  storage form.
- **Earlier estimator plants with y = z (mvobs).** y = int v + w2: optimal
  0.99999932, the noise gain of the estimate z_hat = y; y = int v (no noise):
  0.00085916931 – both fixed by the choice y = z, not by the plate.
- **Velocity output z = int x2.** For w = 0 the energy E = ||v||^2 + ||x2||^2
  obeys dE/dt = -4a||x2||^2, so with |z| <= ||x2|| the storage P = I bounds
  the gain by (1 + ||b||^2)/(4a) (0.2503 at a = 1, unscaled b): a feasible
  point of the storage form exists. Measured: gain 'P' (`mvv_hinfP_light_mr0`)
  unknown 0.072951746 at the first pass; estimator y = int v (`mvvobs`)
  unknown 0.090601275, then OPTIMAL 0.015522442 after the raise (3,024,225
  variables, m 20,836, 1,277 s) – above the open-loop 0.0134900 (+15.1 %);
  controller (`mvvctl_hctrl_light_mr0`) unknown 0.15857156 at the first pass.
- **Settings levers at the first pass (mr0).** dD 0: estimator unknown
  7.1949788 (154,209 variables), controller unknown 8.4263494 (155,834);
  stripped tier: estimator unknown 2.7175541 (107,169), controller unknown
  0.98821585 (108,346); weight 16 b: estimator (y = int v) unknown 0.36145069
  vs open loop 0.21584 (ratio 1.67, against 6.7 unscaled), controller unknown
  0.83911237 (ratio 3.9, against 11.8 unscaled). Among the settings levers
  only the raise of the slack weight (dw 1) certified a synthesis LPI on
  this plate; the control weight r = 0.01 of 79, a change of the plant,
  certifies the controller at the first pass.

## Peak memory

Largest run of this session: `mvctl_hctrl_light_r60`, 15.1 GB host working
set (3,031,738 variables, m 20,937). The clamped plate (76) reached 30.1 GB
at 263 s before it was stopped (previous session). No GPU was used. Peaks of
every run: `peaks.log`.

## Changes to the 04:00 drafts

- 77: the deflection-form switch (`moment = 0`, x in H^(4,4)) removed – its
  direct-form program was 2.79M-3.57M variables at m ~41.6k and did not
  finish in 20 min; the distributed disturbance replaced by w(t) through
  b = 16 s1(1-s1)s2(1-s2).
- 78: regulated output the mean velocity z = int x2, sensed output the
  b-weighted mean velocity y = int 36 b x2 (the draft had z = int v and
  y = int v + w2, whose estimate z_hat = y fixes the bound at the noise
  gain).
- 79: regulated output z = [int x2; r u] with r = 0.01 (the draft had
  z = [int v; u], unknown; with r = 1 no controller improves on u = 0).
- 78, 79: the citations of Guo and Zhou (2014, 2016) removed (checked at title
  level only); the CDC 2019 and 2020 LPI papers cited with title and pages.
- Index: references [38] (Das, Shivakumar, Weiland, Peet, CDC 2019,
  pp. 262-267) and [39] (Shivakumar, Das, Weiland, Peet, CDC 2020,
  pp. 5689-5696) added; titles confirmed by web search (NSF PAR, researchr).

## Simulation checks

- Simulation of 79 (`sim79.m`, `sim79b.m`; PIESIM, N = 8, dt = 1e-3,
  tf = 8, w = sin(19.739 t), zero initial state): open loop |z| = 0.0134841
  (modal 0.0134900, -0.04 %); closed loop with the extracted K: amplitudes
  int x2 8.83e-5, r u 0.00993467, |T(i om0)| = 0.00993506, below the
  certified 0.0099719 (by 0.37 %) and above the lower bound 0.00803. The
  controller nearly cancels int x2 at the resonance. Simulation of 78
  (`sim78.m`; the same settings; L from `PIETOOLS_Hinf_estimator`, optimal
  0.0054049387 again, 1,826.9 s; observer loop by `closedLoopPIE(PIE,L,
  'observer')` with the state-table copy below): amplitudes z 0.0134841,
  z_hat 0.0094567, error z - z_hat 0.00402748 at om0 – below the certified
  0.0054049 and 29.9 % of the error of L = 0 (0.0134841). Both checks are
  at the one frequency om0; they bound |T(i om0)|, not the H-infinity norm.

## Open items

- **Defect (reported, not patched): `closedLoopPIE` in two variables drops
  the differentiability orders from the state table** (`PIEcl.x_tab(:,5:6)`
  = 0 where `PIE.x_tab(:,5:6)` = 2; it resets the PDE maps, line ~182-186),
  and PIESIM on the closed loop then stops in `PIESIM_discretize_icf_2D`
  line 121, "Index in position 2 exceeds array bounds. Index must not exceed
  1". Reproduction: `sim79b.m` (example 79 PIE, K from
  `PIETOOLS_Hinf_control`, saved in `sim79_K.mat`; `PIEcl =
  closedLoopPIE(PIE,K)`; `PIESIM(PIEcl,opts,uinput)`); copying
  `PIE.x_tab` into `PIEcl.x_tab` (environment XTAB=1) runs it. The open-loop
  PIE simulates without the copy. The observer loop of 78 has the same
  table (four rows, orders 0); `sim78.m` copies the orders.
- 76 is not tested on this workstation: its light 'Q' program (26.2M
  variables, m 111k) needs a compute node.
- The weight differs across the hinged files: 77 uses 16 b (its library
  run certified at +12.6 %; unscaled, on the controller plant, +27.0 %), 78
  and 79 use b. At fixed settings the scale changed the verdict: 78
  certifies with b and returns unknown with 16 b, while the first-pass
  bounds of the estimator and the controller lay closer to the open loop
  with 16 b; 79 at r = 1 certifies with either, above the open loop. Not
  investigated further.
- A distributed disturbance w(t,s) in L2 on the plate is not certified by
  the gain LPI 'Q' at light (all levers above); a moment output z = int v is
  not certified by any storage-form LPI at light ('P', 'Pd' at the first
  pass; estimator, controller after the raise). Both left open.
- The estimator bound (0.0054) is 18 times the static-estimate error
  (0.000295); no lower bound for the dynamic estimator was derived.
- Index markers: BEGIN/END lines around cases 76-80 and a marker at column
  77 on every new code line; comment lines of the table carry no marker
  (the convention of the 73-75 and 56-72 blocks).
- Files backed up in this folder: the 04:00 drafts (`draft0400_*.m.bak`),
  intermediate versions (`v1_*`-`v4_*`), the index before each edit
  (`index_0850.m.bak`, `index_0855.m.bak`), the harness before each edit
  (`plate_study_*.m.bak`).
