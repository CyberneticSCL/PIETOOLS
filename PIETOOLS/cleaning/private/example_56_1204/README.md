# Example 56: the three-variable refusal, located and fixed – 12/04/2026

Request (maintainer, 12/04 01:00): "Can you work on the remaining uncertified examples?"; 02:00: "keep going on
56". Example 56 is `Mixed_Domain_Examples/PIETOOLS_PDE_Ex_2D_Delayed_Heat_Eq_Fridman.m` (form 'Q', light). The
autonomous run of 12/03 (`cleaning/private/autonomous_1203/REPORT.md`, findings 4–5) reduced its refusal to
`e3_dde.m`: the scalar delay equation a' = 0.9a − a(t − tau), tau = 0.9 tau*, over two trivial directions, refused
in three variables (115,035 variables, 12 s), certified over one (`e2_dde.m`, 25,000 variables).

All runs: an export of HEAD 1ab117f4 (scratch, `head/`), MATLAB R2025b, MOSEK 11.0.30, workstation; the 'Q' form
of `PIETOOLS_stability` built with its own calls and options (`tools/t56_lift.m`, `build`), at the settings of 43
(deg_Q [1 2 2], dD 0, cap_inc 'auto') unless stated.

## Where the three-variable program fails

`tools/lift_s1.m` lifts an operator over {s2,s3} to {s1,s2,s3} as the identity in s1 (s1 a multiplier direction
of every block; the old cell gamma at (1,gamma)). With Q2 the solved Q of e2_dde (optimal, eta 1.71e-12) and
Q3 = lift(Q2) (`tools/t56_lift.m`, logs/lift2_diary.log):

| Check | Result |
|---|---|
| T3 − lift(T2), A3 − lift(A2) | 0 (every coefficient): the converter gives the lifted PIE |
| T2'Q2 − Q2'T2; T3'Q3 − Q3'T3 | 4.2e-17; 4.2e-17 (T3'Q3 7.4e-2): composition and adjoint agree |
| A3'Q3 + Q3'A3 − lift(A2'Q2 + Q2'A2) | 0 |
| e3, Q free | infeasible, 115,035 variables |
| e3, Q fixed to Q3 (lpi_eq) | infeasible |
| e3, Q fixed, only P − eppos T'T >= 0 | infeasible, 57,068 variables |
| e3, Q fixed, only −D >= 0 | infeasible, 67,967 variables |

The lifted certificate meets every equality and fails each slack alone. `lpi_ineq` itself certifies positive
operators with these blocks in three variables (`tools/t56_pos.m`, PIETOOLS_positivity: I + T'T >= 0.5 I and
I + A'A >= 0.5 I certified, residual 5e-12 and 1e-13; T'T >= 0.5 I refused), so the failure is in how the
executive sizes the slack.

## The cause: the N-D slack cap is Jmax(T)

`tools/t56_basis.m` (logs/basis1_diary.log) lists the slack bases. For the P inequality:

| | cap | D | w | Gram (plain, faces) | basis on the space of all variables |
|---|---|---|---|---|---|
| e2 | [] | [2 2] | [1 1] | 104, 35 x 4 | 12–18 monomials per basis operator |
| e3 | [0 0 0] | [2 2 2] | [1 1 1] | 82 x 7 | 1 monomial (all exponents 0) per basis operator |

`exec_tools.m` (MMP, 10/29; rule of 11/30) passes every executive the cap
`capfor(X) = Jmax(T) + cap_delta + 2 (len_a − 1)` per direction in three or more variables, Jmax(T) the largest
kernel degree of PIE.T, and `lpi_ineq` imposes theta_k + s_k <= cap_k on the lift basis of every space holding all
registry variables. T of e3_dde has kernels of degree 0 only (the identity in s1 and s2, the extension in s3 and
the integral from 0 to s3), so the cap is 0 in every direction, and the slack on L2[s1,s2,s3] is constants only.
The targets of the form 'Q', P = (T'Q + Q'T)/2 − eppos T'T and −(A'Q + Q'A), carry the degree of Q (int 2) in s3.
In example 56 the delay direction s3 has the same degree-0 kernels in T, hence cap 0 there; the delay-free limit,
the cascade and the decoupled system certify because their certificates need no s3 dependence, and the delayed
feedback needs the cross term of a Lyapunov–Krasovskii functional, a kernel in s3. The 11/30 record
(`cleaning/private/settings_1116/nd_settings_1130`) found the same cap forbidding the monomials of a first-order
plant; its remedy, + 2 (len_a − 1), acts through the storage multiplier of the form 'P' and leaves the form 'Q'
at Jmax(T).

Cap rules on e3_dde, the form 'Q' built by hand (`tools/t56_cap.m`):

| Rule | cap P, D | Gram P, D (per term, 7 terms) | Variables | Result |
|---|---|---|---|---|
| Jmax(T) (now) | [0 0 0] | 82, 91 | 115,035 | infeasible |
| Jmax of the target itself | – | 832, 576 | 7,178,000 | stopped at 600 s, 25 GB |
| Jmax(T), raised to int(Q) in every direction | [2 2 2] | 704, 576 | 5,801,744 | stopped at 900 s, 21 GB |
| Jmax(T), raised to int(Q) where T integrates | [0 0 2] | 154, 136 | 305,484 | **optimal, eta 2.7e-11, 65 s** |
| e2 (no cap in two variables), every rule | [] | 104, 72 | 25,000 | optimal, eta 1.7e-12 |

## The fix (patches/, applied to the scratch export only)

Raised unconditionally, the cap costs example 74 (3-D transport with reaction, form 'Q', degree-0 kernels of T
in every direction): 4,248 variables and 4.3 s become 1,336,040 and 284 s, certified either way. So the raise is
opt-in:

- `exec_sop_settings.m`: new `sop.cap_Q`, logical, default false (`d.cap_Q = false` after the defaults).
- `exec_tools.m`: `capfor(X,QI)`; with QI (a scalar, or one entry per variable of T) the cap in each direction
  where T integrates (a nonzero cell with gamma_d = 2, 3, or d on one side of a block, `int_dirs`) is at least
  QI + cap_delta. Without QI, unchanged; the default `@(X,varargin) []` (no cap) accepts QI too (the first version
  took one argument and broke every two-variable run, `MATLAB:TooManyInputs`).
- `PIETOOLS_stability.m`: the form 'Q' (and 'Qd', 'FQ' in N-D, which run its code) passes the integral degree of
  deg_Q, per direction, only when `sop.cap_Q`.
- `lpivar.m`: a degree specification may carry `byvar`, a struct whose field (a variable name) holds caps for that
  variable alone, e.g. `struct('mult',1,'int',[1 1],'out',1,'in',1,'byvar',struct('s3',struct('int',[2 2])))`:
  Q of degree 1 with integral degree 2 in the delay direction s3. deg_Q is otherwise one degree for every
  direction, and degree 2 in the heat directions of 56 is what made [1 2 2] 39.4M variables.

`PIETOOLS_stability.m` carries uncommitted changes of another session (the unit-box map); the patches are against
HEAD 1ab117f4 and touch other lines.

## Runs (`tools/t56_exec.m`: the executive of the patched export; workstation unless stated)

| Case | Settings | Variables (rows) | Result |
|---|---|---|---|
| e3_dde | 43, cap_Q | 305,484 | optimal, eta 2.7e-11, 46 s |
| e3_dde | 43, default | 115,035 | infeasible (unchanged) |
| e2_dde | 43 | 25,000 | optimal (unchanged) |
| e3_dde | light | 670,175 | infeasible |
| e3_dde | light, cap_Q (cap [0 0 1]) | 881,036 | unknown, eta 1.0e-8 |
| e3_dde | light, cap 2 in s3 (by hand) | 1,085,912 | unknown, eta 3.2e-9 |
| e3_dde | light, cap_Q, Q int 2 in s3 only | 1,221,984 | unknown, eta 3.2e-9 |
| e3_dde | light, cap_Q, Q int 2 in s3 only, dD 0, cap_inc 'auto' | 135,360 | **optimal, eta 3.7e-11, 26 s** |
| 74 | as shipped (default) | 4,248 | optimal, 4 s (unchanged) |
| 73 | as shipped; with cap_Q | 690,400 (75,922) | the same SDP both ways (sized) |
| 56 | light, cap raised (= cap_Q) | 8,961,500 (90,381; 82,842 after presolve) | Sol 3133921, 32 cores: about 500 s per iteration |
| 56, feedback flipped | light, cap raised | as above | Sol 3133922, control |
| 56 | light, cap raised, psatz{3} 'none' | 1,281,500 | Sol 3133923: infeasible (15 min) |
| 56 | 43 ([1 2 2], dD 0, cap_inc 'auto'), cap_Q | 39,355,264 | build stopped at 600 s, 25.5 GB |
| 56 | light, cap_Q, Q int 2 in s3 only | 22,727,300 (152,502) | sized |
| 56 | light, cap_Q, Q int 2 in s3 only, dD 0, cap_inc 'auto' | 6,059,460 (81,909) | Sol 3136266, 64 cores, 8 h cap: running |
| 56, feedback flipped | the same | | Sol 3136267: control, queued |

Per direction of 56, Jmax(T) is [2 2 0] (s1, s2 heat, s3 delay; cap_delta 0): the caps are [2 2 0] now, [2 2 1]
with cap_Q at Q degree 1, [2 2 2] at integral degree 2; the heat directions never change.

## 12/06: the Sol results, and the cap in the heat directions

Sol jobs of 12/04 (public partition; outputs in `/scratch/mpeet/pietools/nd56/logs/nd56_<job>.out` on Sol):

| Job | Case | Variables (rows; after presolve) | Result | Elapsed, MaxRSS |
|---|---|---|---|---|
| 3136266 | 56, cap_Q, Q int 2 in s3 only, dD 0, cap_inc 'auto' | 6,059,460 (81,909; 68,960) | infeasible, MOSEK certificate, 15 iterations | 1.6 h, 52.0 GiB (64 cores) |
| 3136267 | 56 flipped, the same | the same | infeasible, as required | 1.3 h, 52.9 GiB |
| 3133921 | 56, light, cap raised (cap_Q) | 8,961,500 (90,381; 82,842) | time limit 4 h; node sc057 at about 500 s per iteration | 70.5 GiB |
| 3133922 | 56 flipped, light, cap raised | the same | infeasible, as required, 19 iterations | 2.8 h, 70.4 GiB |

Test cases on the workstation (`tools/e2h.m`, `e3h.m`, `e3hu.m`): x_t = x_{s2s2} + 1.9 x - x(t - tau) on [0,pi]
with Dirichlet BCs, whose first mode obeys the equation of e3_dde; `e3h` adds a trivial direction s1, `e3hu` is
`e3h` on the unit box (diffusion 1/pi^2). Executive runs `tools/t56_exec.m`; caps by hand `tools/t56_capm.m`
(the same calls, reproduces the executive program: 947,496 variables, both ways).

| Case | Settings | Caps (s1 s2 s3) | Variables | Result |
|---|---|---|---|---|
| e2h | light | none (2 variables) | 374,827 (second pass) | optimal, eta 1.5e-10 |
| e2h flipped | light | none | 374,827 | infeasible |
| e2h | Q int 2 in s3 only, dD 0, cap_inc 'auto' | none | 132,531 | infeasible |
| e2h | Q int 2 in s2 and s3 ([1 2 2]), the same | none | 132,609 | optimal, eta 4.0e-10 |
| e2h | Q int 2 in s2 only, the same | none | 59,593 | optimal, eta 2.3e-10 |
| e3_dde | Q degree 1, dD 0, cap_inc 'auto', cap_Q | [0 0 1] | 54,728 | optimal, eta 7.4e-13, 12 s |
| e3h | light, cap_Q | [0 2 1] | 1,912,780 | infeasible |
| e3h | Q int 2 in s2, dD 0, cap_inc 'auto', cap_Q | [0 2 1] | 947,496 | unknown, eta 1.6e-7 (stall, PFEAS 3.5e-6) |
| e3hu | the same | [0 2 1] | 947,496 | unknown, eta 1.4e-9 (stall, PFEAS 2.2e-8) |
| e3hu | the same | [0 2 2] | 1,274,088 | unknown, eta 2.4e-9 |
| e3hu | the same | [0 3 1] | 1,443,432 | optimal, eta 2.4e-9 |
| e3h | the same | [0 3 1] | 1,443,432 | **optimal, eta 1.5e-9, 219 s, 13.2 GB** |
| e3h flipped | the same | [0 3 1] | 1,443,432 | infeasible |
| e3h | the same | P [0 2 1], D [0 3 1] | 1,116,840 | optimal, eta 1.1e-8, 140 s, 10.4 GB |
| e3h | the same | P [0 3 1], D [0 2 1] | 1,274,088 | optimal, eta 2.2e-8 |
| e3h | [1 2 2], dD 0, cap_inc 'auto', cap_delta 1, unpatched executive | [1 3 1] | 15,778,256 | stopped at 47 GB |

1. **Correction.** The earlier reading "Q needs integral degree 2 in s3" is wrong. In the delay direction Q of
   degree 1 with cap 1 suffices (e3_dde, 54,728 variables); the light run of e3_dde failed on dD 1, not on the
   degree. The heat direction needs Q of integral degree 2 at dD 0 (e2h: degree 2 in s2 alone certifies, in s3
   alone is infeasible). Job 3136266 raised the delay direction and left the heat directions at degree 1.
2. **The second cap.** With Q of integral degree 2 in a heat direction, the cap Jmax(T) = 2 there is too small:
   cap 3 on either inequality certifies e3h, on [0,pi] as well as on the unit box. The unit box lowers the
   residual of the stalled cap-2 program (1.6e-7 to 1.4e-9) but does not change the verdict.
3. **Sizes of 56** at the settings that certify e3h (build only, the shadow Sedumi2Mosek; workstation):

| Route | Code beyond HEAD | Variables | Rows |
|---|---|---|---|
| deg_Q{3} [1 2 2], dD 0, cap_inc 'auto', cap_delta [NaN NaN 1]: caps [3 3 1] | none | 67,280,000 | 252,326 (build 836 s, 44.1 GB) |
| Q int 2 in s1 and s2 only (lpivar byvar), the same caps | lpivar | 39,062,752 | 177,685 |
| as above, heat cap 3 on the derivative inequality only (P caps [2 2 1]) | lpivar, a cap for each inequality | 24,724,960 | 140,814 |

   From job 3136266 (68,960 rows after presolve: factor 1.06e9 nonzeros, 2.9e13 flops, about 200 s per iteration
   on 64 cores, 52 GiB), the third route at about 125,000 rows after presolve would take roughly 6x the work per
   iteration and 3.5x the factor: about 5–8 h and 170–200 GB on Sol. Estimated, not measured.
