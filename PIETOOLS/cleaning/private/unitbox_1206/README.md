# The unit-box map in the executives – 12/06/2026

Maintainer, 12/06: "lets integrate the [0,1] domain normalization into the executives. Consult the stock
executives subagent for where best to do this while keeping code changes minimal"; then "only when |s|>1",
"you can modify this too" (PIETOOLS_Hinf_OFcontrol) and "retune example 41 so it certifies on the unit box".
Every number below is measured unless marked otherwise.

## The change

The patch of `cleaning/private/domain_scaling_1203/patches/exec_unitbox.patch` (12/03, the plan of the stock
executives session: no shared helper sees both the PIE and the returned operators), with the gate |s_k| > 1 in place
of 2 and the dates of 12/06 (`harness/exec_unitbox_gate1.patch`, applied to ffb2315d):
- `executives/utility_functions/exec_unitbox.m` (new): for a PIE on a box with some |s_k| > 1, every operator X
  replaced by U*X*U', U the unitary map onto [0,1]^n; returned operators mapped back by U'(.)U. A box within
  [-1,1]^n, [0,1]^n and the DDE boxes [-1,0] included, is not mapped.
- The nine executives that call `exec_pie`, PIETOOLS_Hinf_OFcontrol included: three code lines each (the map after
  `exec_pie`, the map back before `exec_info`, `info.unitbox`), help and log.
- Example 41 (`2D/PIETOOLS_PDE_Ex_Heat_Eq_w_Delayed_Boundary_Input`): MOSEK's relaxation of a stalled solve,
  `st.sos_opts.params.MSK_DPAR_INTPNT_CO_TOL_NEAR_REL = 1e4` (default 1000), in its shipped branch (form 'Q');
  the same line in `Mixed_Domain_Examples/PIETOOLS_PDE_Ex_Damped_Wave_Interior_Delay_Riemann_Fridman` (12/07).

## Tests

Trees: `stock` = an export of ffb2315d without `cleaning/`; `change` = stock plus the ten files (and, for the last
runs, the retuned example 41 in both). Harness of `domain_scaling_1203` (UE_*, LIBCHECK, BLOCKCHECK) and the
additions in `harness/` (UB_*); one MATLAB process of this session at a time, 04:31–04:56, beside another
session's 30 GB job (so no timing is compared); peak 2.9 GB; logs at
`C:\Users\mpeet\cuadmm_out\unitbox_1206\logs` (outside git).

| test | result |
|---|---|
| T1 stability and gain, 1-D and 2-D (`ue_run`, `ue_compare`) | unit box bit-identical (4 cases); the 4 false stability certificates of stock ([10,11], [0,10], Robin [5,7], [2,3]x[3,5]) infeasible; gains 0.083333347 on [10,11] (true 1/12; stock 2.16e-5) and 102.82529 on [5,10] (true 102.82531; stock 0.0026) |
| T2 the nine executives on the heat plant on [a,a+1] (`ue_syn`) | a = 0 bit-identical; a = 2, 10: every bound equal to that at a = 0 within 1e-5 relative (stock at a = 10: H2 norm 0.0027 against 0.2635) |
| T3 library plants on [a,a+1] (`ue_syn2`) | a = 0 bit-identical; a = 2, 10: every bound equal to a = 0, OF included (1.0051671; stock at a = 10: 0.0026) |
| T4 DDE and NDS/DDF blocks (`ue_blocks` 'blocks') | 66 of 66 rows identical (verdict, gamma, decision variables): [-1,0] is not mapped |
| T5 delay-PDE library examples, 1 < max\|s\| <= 2 (`ue_blocks` 'lib') | Heat_Eq_w_Interior_Delay, Coupled_ODE_Heat_Eq_w_Delay certified both; example 41 'unknown' (stock optimal) |
| T6 the map in 2-D and 3-D (`ue_map3d`) | 11.0 and 17.6 ms; round trip 0 and 2.5e-16 |
| T7 `test_executives(true)` | 21 checks passed, both trees |
| T8 library examples with max\|s\| > 2 (LIBCHECK) | Damped_Wave_Interior_Delay_Fridman, Heat_Delayed_Robin_Boundary_Nicaise certified both, same sizes; Damped_Wave_Interior_Delay_Riemann_Fridman 'unknown' (stock optimal); example 50 H2 bound 1.0828709 (stock 0.87797144) |

**Example 41.** On the unit box MOSEK stalls with the duality gap open, at every degree and form tried (16 settings
of tier, form, degrees through st.sop, MOSEK tolerances, margins; `ub_ex41tune*.m`). The stock certificate rests on
the same stall: with NEAR_REL 1 (no relaxation) stock is 'unknown' as well, and at the default 1000 it is accepted.
With NEAR_REL 3e3 or 1e4 the mapped run is 'optimal' at 2,496 decision variables, eta 1.2e-10, and its certificate
has function-space residual B/S 4.2e-10 (stock 1.4e-9): the primal point satisfies the LPI. Retuned (1e4), example
41 certifies through the library path on both trees (2,496 decision variables, 199 rows).

**Damped_Wave_Interior_Delay_Riemann_Fridman** ([0,pi/2]x[0,2.59], form 'Q'): the same mechanism. Mapped, 'unknown'
at the default relaxation; 'optimal' with NEAR_REL 1e4 at dw 1 (266,900 decision variables, B/S 1.4e-7). Stock is
'optimal' at dw 0 (81,604) under the default relaxation and needs dw 1 (266,900) without it. Retuned 12/07
(maintainer: "Retune with NEAR_REL 1e4"): certifies through the library path on the changed tree (266,900 decision
variables, 7,506 rows, 31 s). Example 50: the looser bound accepted (maintainer, 12/07).

**Example 50** (`2D/PIETOOLS_PDDE_Ex`, [0,pi]x[-1,0], H2 'oco'): both bounds lie above the reference 0.802197
(`h2ref50.m`, record `autonomous_1203`): stock 0.878 (+9 %, eta 4.5e-7, above the 1e-7 gate), mapped 1.083 (+35 %),
both 503,633 decision variables. More conservative, not false. With the slack lift dD 1 that another session
committed meanwhile (86fa6754, 12/06 04:47), on both trees: stock 0.80734369 (+0.64 %, eta 2.6e-8), mapped 0.86557772
(+7.9 %, eta 3.1e-8), both 2,158,561 decision variables (equality rows 18,134 and 18,130), 640 and 452 s; both pass
the eta gate. The map is unitary, but the slack bases are read from the monomial support of the operators, which the
affine map changes (inferred from the unequal rows, not traced). Not retuned.

**OF controller on [10,11].** The bound is that of a = 0 (0.1633034), but the closed loop with the returned
controller is 'unknown' in PIETOOLS_Hinf_gain, formed on [10,11] or on the unit box after mapping the controller
forward again (`ub_ofcheck.m`; at a = 2 both forms give 0.16330). Stock returns a bound 99 % low there. The
controller returned on a domain far from the origin is not verified by this check.

## Not run

Example 56 (7.86 M decision variables); the B <= 1e-6 S gate (a separate change); `post_verify` (the call errored
on both trees: the harness call, not a finding).
