# 3-D settings closure – report to the maintainer (11/30/2026; draft, blanks filled at the end of the run)

Request (11/30, 03:00): close the 3-D settings; add representative non-heat 3-D examples; test
H-infinity gains; add controller and observer synthesis tests; optimize; Sol as necessary; light
should run one-field stability and H-infinity gain on the workstation. Mid-run: "Why do the
control executives refuse 2+ variables???" – "remove the guards before you proceed". Defaults
taken when you went offline (DECISIONS.md D1–D4): nothing committed, a 10 % gain target for
light, PIETOOLS_PDE.m reported not edited. Everything below is uncommitted on ndopvar.

## 1. Code changes (annotated per protocol)

| file | change |
|---|---|
| executives/PIETOOLS_Hinf_control, PIETOOLS_H2_control, PIETOOLS_H2_estimator | the `nv >= 2` errors removed |
| executives/PIETOOLS_well_posedness | the `dim >= 2` error removed; the margin on R posed as a scalar (the 1-D pair [1;1] errored in N-D) |
| executives/PIETOOLS_Hinf_estimator | the gain L extracted in every dimension (getObserver 'qp'); the Tw-and-B1 error removed |
| executives/PIETOOLS_Hinf_gain | the Tw-and-B1 error removed (your words via the cleanup session: a relic) |
| executives/utility_functions/exec_tools | the pair cap of the slack is Jmax(T) + cap_delta + 2 (len_a − 1), len_a the multiplier theta-length of the storage row; unchanged for every shipped case |
| settings/settings_PIETOOLS_light, _custom | 3-D entry of len_sos: the b theta-length 2 → 1 |
| PIETOOLS_examples/Examples_Library/3D | new: 73 damped wave, 74 transport with reaction, 75 reaction–diffusion with disturbance and sensed output; the library index cases 73–75, n_examples 75 |
| testing_codes/private/executives/tests/test_executives | check (e), quick false: the 3-D examples 74 (direct form), 53 (stripped), 75 (gain) |

Why the guards existed: placed on 10/29 when the N-D executives were built, before getController
and getObserver had the N-D 'qp' method; the LPIs were generic all along. Measured after removal:
test_executives(true) 19/19; 2-D at light: H-infinity control 0.00378 (K extracted), H2 control
0.00655, H-infinity estimator 0.000174 (L), H2 estimator 0.000252 (L), all optimal.

## 2. What the non-heat examples taught

- **Transport with reaction (first order).** Every tier's 2-D and 3-D storage carries a constant
  multiplier (len_sos a-row 1), with which no transport with lam > 0 certifies in any dimension; a
  multiplier of theta-length 2 certifies lam 1 in 2-D at the same rows. In 3-D the slack cap
  Jmax(T) + cap_delta is 0 for a first-order plant and forbids the theta_k s_k monomials the
  target needs; with the length-2 multiplier and cap 2 the storage form certifies lam 1/4, 1/2, 1
  (5.15M variables, 2 h on 16 Sol cores) and bounds the gain at lam 1/4 by 0.470 (exact 0.337,
  3.7 h). Hence the cap rule in exec_tools. The example ships with the direct form at lam 1/4
  (certified in 2.9 s on the workstation; the direct form's reach is lam 1/4 only).
- **Damped wave (two states, all Dirichlet).** 7.5M SDP variables at stripped and at light
  (the lift and the s-length set them); out of memory at 96 GB; the direct form out of memory at
  128 GB; with mixed conditions the storage form is infeasible at stripped (m 48k) and light (m 81k)
  and the direct form is 23.4M variables (out of memory at 128 GB).
  No shipped tier certifies it; the file says so. Open.
- **Reaction–diffusion with disturbance.** The gain at light is +59 % above exact on the
  workstation (340 s, 9 GB; +63 % with the new light entry at 423 s); stripped +294 %. The 10 %
  target is out of reach: the accuracy is set by cap_delta 0, and delta 1 or 2 are 21M-variable
  programs (out of memory at 128 GB).
- **Reference convention.** With a distributed w(t,s) the exact gain is the induced norm (for a
  positive system the L2 norm of the static kernel), not the static gain for w = 1; the 1-D
  witness settled it (0.6355 vs 0.5444 on the transport). The 11/05 value 0.0442 for the 3-D
  heat is the w = 1 convention; the L2 one is 0.0541.

## 3. Reach of the tiers in 3-D (this workstation, 64 GB)

| plant | stripped | light (new entry) |
|---|---|---|
| ex53 reaction–diffusion (DD, DN, ND) | certified, 117 s | certified, 228 s (m 22,508; was 270 s, m 41,951) |
| ex54 advection–diffusion (all Dirichlet) | certified, 677 s, 16.5 GB | 7.0M variables, m 61,419: over the hour cap here, certified on Sol in 5.8 h (ships stripped) |
| ex55 two coupled fields | 7.3M variables, stops at 43 GB | stops at 41 GB |
| ex73 wave | stops at 40 GB | stops at 45 GB |
| ex74 transport | infeasible (constant multiplier) | infeasible; direct form 2.9 s |
| ex75 gain | 0.213 (+294 %), 325 s | 0.0881 (+63 %), 423 s |
| ex75 estimator | certified 0.2121, L extracted, 256 s, 9.5 GB | certified 0.0868, L extracted, 338 s (m 30,320) |
| 3-D control | unknown (m 26.8k, 19 min) | – |

The 25 bytes per m^2 memory model of 11/17 overstates these programs 8x (9 GB at m 53k).

## 4. Synthesis in 3-D

The estimator certifies at stripped and light on the mixed plant with L extracted. The H-infinity
control LPI (dual form) does not certify a plant whose disturbance enters with a constant kernel
in any dimension (uniform w(t): unknown at gamma 1e4; w in L2: infeasible, 1-D included), while
the weighted prod s_k(1−s_k) w(t) of the test certifies in 1-D and 2-D; in 3-D that weight's
degree exceeds the cap (gain and control infeasible at cap 0, 21M variables at cap 2). Open items
for you: the dual LPI's slack for constant-kernel disturbances (a 1-D matter) and a support-read
cap.

## 5. Open for your decision

1. Commit of everything above (held).
2. The multiplier theta-length 2 in the 2-D and 3-D entries of every tier (recommended; the 2-D
   library pass with it changes no verdict and one case's size; the 2-D entries are the sister's).
3. PIETOOLS_PDE.m calls PIESIM in every dimension (reported); the 2-D converter drops a
   finite-dimensional boundary input (REPORT_ITEMS_DJ.md).
4. The wave and the two-field plant need a form change or a Sol-class budget.

## 6. Acceptance

- test_executives(false): 23 of 23 checks pass (the 20 of 1-D and 2-D, plus the three 3-D checks: example 74 in the direct form, example 53 at stripped, the gain of example 75 at light), 487 s on the workstation, 10:22.
- libcheck on the 3-D library rows with their shipped settings, the library path (example file, convert, PIETOOLS_auto_execute): 74 certified (4.4 s, direct form), 53 certified (113 s, stripped), 75 gain 0.088047 certified (358 s, light), 54 certified (690 s, stripped); 73 (wave, light) and 55 (two fields, stripped) are the two cases no workstation setting solves (7.5M and 7.3M variables; both documented in the record, 73 in its file).
