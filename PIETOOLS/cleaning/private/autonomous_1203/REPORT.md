# Autonomous run of 12/03/2026, 04:52 – 12:52: report

Request: "continue autonomously after the reset for 8 hours trying to certify remaining examples. using variations
on the settings. Use Sol for problems which don't run on this workstation".

Gate: status optimal and eta <= 1e-7 on the last pass of the test. Every run follows the library path (example file
-> st -> `initialize_PIETOOLS_PDE` -> `convert_PIETOOLS_PDE` -> `PIETOOLS_auto_execute`) on an export of the code at
HEAD (tree 'ndopvar', RUN_LOG.md), except the runs marked 'unit box'. Nothing in the repository was changed: the two
certifying settings are patches in `patches/`, with the patched example files in `pfiles/`.

## Outcome

Two examples certify by a change of settings alone. In four, no variant certifies the shipped test (for 77 a
fixed-bound solve certifies a bound); one is paused.

| Library index; file under `PIETOOLS_examples/Examples_Library/` | Test | As shipped | After the run |
|---|---|---|---|
| 50; `2D/PIETOOLS_PDDE_Ex.m` | H2 norm, 'oco' | 0.87797144, eta 4.5e-7: refused | **certified 0.80734369** (eta 2.6e-8) at dD 1; 0.64 % above the reference 0.802197 |
| 80; `2D/PIETOOLS_PDE_Ex_2D_Wave_Eq_Disturbance.m` | stability; H-infinity gain, 'Q' | gain 0.097239253, eta 1.4e-7: refused | **certified**: stability eta 1.1e-9, **gain 0.096107362** (eta 1.2e-8) at dD 2; 2.52 % above the modal 0.0937489 |
| 77; `2D/Hinf_Gain_Examples/PIETOOLS_PDE_Ex_2D_Plate_Eq_Hinged.m` | H-infinity gain, 'Q' | 0.2230739, eta 7.4e-7 (dD 1, the uncommitted change) | own run refused in every variant; the fixed bound 0.22530464 certifies (12/03, before the run) |
| 56; `Mixed_Domain_Examples/PIETOOLS_PDE_Ex_2D_Delayed_Heat_Eq_Fridman.m` | stability, 'Q' | infeasible | refused at every Q degree up to [2 2 2]; diagnosis: the three-variable LPI refuses even the s2-free extension of 43 |
| 44; `2D/PIETOOLS_PDE_Ex_Wave_Eq_w_Boundary_Delay.m` | stability | not certified | refused (2 variants) |
| X3; `2D/PIETOOLS_PDE_Ex_Wave_Eq_w_Boundary_Delay_2D.m` | stability | not certified | refused (1 variant) |
| 76; clamped plate of D. Jagt | – | – | paused: waits for `lpivar_2d_new` |

## 50: H2 norm

Reference: ||G||_2 = 0.802197 from `tools/h2ref50.m`, independent of any LPI. The PDE is diagonal in the sine modes,
each mode a scalar DDE; the impulse response is integrated by Heun steps, converged in step, horizon and number of
modes.

| Settings | Bound | Above 0.802197 | eta | Variables | Time | Peak |
|---|---|---|---|---|---|---|
| light, dD 1 (**patch**) | 0.80734369 | 0.64 % | 2.6e-8 | 2,158,561 | 1,163 s | 9.27 GB |
| stripped (dD 1, the tier default) | 0.86858353 | 8.28 % | 2.9e-8 | 404,021 | 69 s | 4.37 GB |
| stripped, dD 2 | 0.85266316 | 6.29 % | 9.6e-8 | 1,160,145 | 575 s | 11.79 GB |
| unit box, light, dD 0 | 1.0828709 | 34.99 % | 8.4e-9 | 503,633 | 68 s | 3.86 GB |
| unit box, light, dD 1 | 0.86557772 | 7.90 % | 3.1e-8 | 2,158,561 | 722 s | 9.29 GB |

Refused: light dD 0 (as shipped), eta 4.5e-7; psatz 'none', unknown; heavy, unknown with value 0.267 – below the
reference, so the gate refusal is required; form 'o', unknown on both domains; dw_P 1, the shipped program. Every
tier sets dD 1, and the shipped file overrides it with 0; the patch restores 1. The patched file through the library
path (F50, tree 'final'): certified, the same bound, 1,064 s, peak 9.28 GB.

## 80: H-infinity gain

Modal value 0.0937489 (`cleaning/private/recert_1202/README.md`).

| Settings | Gain | Above modal | eta | Variables | Time | Peak |
|---|---|---|---|---|---|---|
| light, dD 2 (**patch**) | 0.096107362 | 2.52 % | 1.2e-8 | 948,378 | 514 s | 10.09 GB |
| heavy | 0.096111882 | 2.52 % | 5.1e-9 | 949,742 | 497 s | 9.0 GB |
| light, psatz{2} 'none' | 0.096142091 | 2.55 % | 2.6e-8 | 1,365,315 | 860 s | 9.88 GB |
| light, dD 0 | 0.15439551 | 64.69 % | 2.3e-8 | 609,151 | 112 s | 5.06 GB |

Refused: light dD 1 (as shipped), eta 1.4e-7; deg_Q{2} [0 1 1], eta 1.5e-7; psatz{2} 'faces1' and dw_Q 1, the
shipped program. The full example at dD 2 (stability and gain, f80_dD2): 848 s, peak 13.91 GB. The patched file
(F80, tree 'final'): certified, the same gain, 790 s, peak 13.93 GB.

## 77: H-infinity gain

| Variant (light, dD 1 unless stated) | Result |
|---|---|
| as in the working copy | 0.2230739, eta 7.4e-7 |
| dw_Q 1; stripped + deg_Q{2} [0 1 1]; heavy + deg_Q{2} [0 1 1] | the same program |
| deg_Q{2} [1 1 1]; stripped | 0.22217624, eta 4.3e-6 |
| dD 2 | 0.2256071, eta 3.3e-6 (Sol: 0.22478049, eta 3.3e-6) |
| rescale_b false | 0.2228251, eta 2.2e-6 |
| dD 0, deg_Q{2} [1 1 1] | 0.23121898, eta 1.1e-6 |
| dD 0, deg_Q{2} [0 1 2] | 0.22315729, eta 7.9e-6 (3,965,561 variables) |
| dD 0, psatz{2} 'none' | unknown |
| gain form 'P' (Sol) | unknown, value 29.0 |
| heavy (Sol) | time limit 3 h at 15.2M variables, 57.2 GiB |
| psatz{2} 'none'; deg_Q{2} [0 1 2], [0 2 1] (dD 1); [0 2 1] (dD 0); MOSEK tolerances 1e-10 (two sets) | stopped at the 1,500 s workstation cap |

No variant ending optimal has eta below 7.4e-7. The certified bound remains 0.22530464 from the fixed-bound solve, 4.25 % above
the modal 0.21612 (`cleaning/private/example_77_1203/`).

## 56: stability

For r = 2.9 the system is stable if and only if tau < tau* = 1.034726; the example uses tau = 0.9 tau*. The 1-D
twin 43 (`2D/PIETOOLS_PDE_Ex_Heat_Eq_w_Interior_Delay.m`: c = 1, a0 = 1.9, a1 = 1, tau = 1 = 0.966 tau*) has the
same first-mode equation a' = 0.9 a - a(t - tau) and certifies as shipped (light, dD 0, deg_Q{2} [1 2 2], cap_inc
'auto') with 132,609 variables, closer to tau* than 56.

| deg_Q{3} | dD | Variables | m | Result |
|---|---|---|---|---|
| light | 1 | 2,524,300 (unit box) | 51,544 | infeasible |
| [1 2 2] | 0 | 7,857,280 | 135,522 | unknown, eta 3.4e-6, PRSTATUS -0.76 (Sol 48 min, 42.0 GiB) |
| [1 2 2] | 1 | 4,156,352 | 130,614 | unknown, eta 3.7e-7, PRSTATUS -0.99 (Sol 33 min, 31.2 GiB) |
| [2 2 2] | 0 | 7,859,628 | 138,686 | unknown, eta 9.7e-8, PRSTATUS -0.88 (Sol 51 min, 41.1 GiB) |
| [1 2 2], unit box | 1 | 4,156,352 | 130,435 | unknown, eta 4.6e-8, PRSTATUS -1.00 (Sol 31 min, 32.1 GiB) |
| [1 2 3] | 1 | 14.5M | 243,629 | sized only |
| [1 3 2] | 1 | 6.8M | 234,281 | sized only; about 3 h on Sol |
| [1 3 3] | 1 | 25.9M | about 445,000 | cancelled after 17 min at 126.3 GiB |

PRSTATUS near -1 is MOSEK approaching a certificate of primal infeasibility. At [1 2 2], dD 1, the options dw_Q 1
and cap_inc 'auto' leave the program unchanged. `deg_Q{n}` is indexed by the number of variables of the PIE, so
deg_Q{2} does not reach the two-variable state of 56 separately.

### Diagnosis (11:00 – 12:30)

Each test is a copy of the example in `tools/` with one change, at the light tier unless stated; 'Sol' marks the
runs on Sol, the others ran on the workstation.

| Test (copy) | Change | Variables | Result |
|---|---|---|---|
| `e56_tau0.m` | tau -> 0: x_t = Lap x + 1.9 x | 72,100 | certified, eta 1.1e-10, 9 s |
| `e56_casc.m` | delayed feedback removed: x2 driven by x1, no return path | 2,524,300 | certified, eta 8.4e-9, 753 s |
| `e56_dec.m` | x1, x2 decoupled: x2(s3=0) = 0 | 2,524,300 | certified, eta 9.1e-9 (Sol, 13 min) |
| `e56_tau25.m` | tau = 0.25 tau* | 2,524,300 | unknown, eta 3.3e-8, PRSTATUS -0.999 |
| `e56_tau50.m` | tau = 0.50 tau* | 2,524,300 | infeasible |
| `e56_tau25.m`, [1 2 2], dD 1 | | 4,156,352 | unknown, eta 1.1e-5 (Sol, 20 min) |
| `e56_tau50.m`, [1 2 2], dD 1 | | 4,156,352 | unknown, eta 5.2e-5 (Sol, 20 min) |
| `e56_flip.m` | feedback +x2(s3=tau): unstable for every tau | 2,524,300 | infeasible, as required |
| `e56_nos2.m` | no derivatives in s2: for each s2 the 1-D twin 43 | 937,960 | infeasible |
| `e56_nos2.m`, the settings of 43 in deg_Q{3} ([1 2 2], dD 0, cap_inc 'auto') | | 869,824 | infeasible (certificate; Sol and workstation) |
| `e56_nos2b.m` | as `e56_nos2.m`, ordered as 43 (s1 space, s2 delay, s3 trivial) | 869,824 | infeasible |
| `e56_nos2.m`, the settings of 43 with wmin [2 2 2]; dD 2; dD 3 | | 869,824; 844,092; 688,636 | infeasible (all three) |
| `e56_nos2.m`, deg_Q{3} [2 2 2]; [1 3 3] (Sol) | | 872,172; 2,258,652 | infeasible; unknown, PRSTATUS -1.00 |
| `e56_nos2.m`, the settings of 43 with cap_inc off | | 1,876,060 | infeasible |
| `e43_tau50.m`, `e43_tau25.m` | 43 at tau = 0.5, 0.25 | 132,609 | certified, eta 2.0e-8, 4.9e-10 |
| 56 in the form 'P' | patterns{3} 'uniform', 'separable' | 829,508; 831,056 | infeasible; infeasible |
| 43, cascade in the form 'P' | | 8,173; 829,508 | infeasible; unknown |

1. Every structure of 56 except the delayed feedback certifies at light: the delay-free limit, the cascade, and the
   decoupled system.
2. With the delayed feedback, 56 refuses at every delay tried, 0.25 tau* to 0.9 tau*, at light and at [1 2 2] with
   dD 1. At 0.25 tau* the rightmost root of s = 0.9 - exp(-s tau) is about -0.135, further left than at tau -> 0
   (-0.1), which certifies in 9 s.
3. The converted term has the right sign (the flipped system is infeasible), and in two variables it converts
   correctly at tau = 0.25, 0.5 and 1 (43 certifies).
4. **`e56_nos2.m` isolates the defect class.** Without derivatives in s2, the system is, for each s2, the 1-D twin
   43, and the lifted certificate P_43 (x) I_s2 is a candidate for it. The settings that certify 43 in two
   variables (132,609 variables, eta 2.9e-9) give an infeasible program in three variables, with a MOSEK
   certificate of infeasibility, on both machines. Ordering, wmin, cap_inc, dD 0 to 3, and deg_Q{3} [2 2 2] and
   [1 3 3] change nothing. The plain slack block in three variables is 216 at dD 0, 220 at dD 2, 132 at dD 3 –
   against 234 for 43 – so the lift does not grow with dD. Off the cap it reaches 324, and the program is still
   infeasible. At every setting tried, the three-variable construction (the Q structure from `lpivar`, the lift of
   `lpi_ineq`, or the equality rows) finds no certificate where the two-variable construction finds one for the
   same system. That points to a defect, or a missing term, for the owner of that code. Which part fails is not
   measured.
5. **Minimal case (12:38).** The scalar delay equation a' = 0.9 a - a(t - tau), tau = 0.9 tau*, as a family over
   trivial directions with no spatial derivatives: `tools/e2_dde.m` (x1 in one trivial variable, x2 in two)
   certifies at light (76,002 variables, eta 6.3e-12) and at the settings of 43 (25,000, eta 1.7e-12);
   `tools/e3_dde.m` (x1 in two trivial variables, x2 in three) is infeasible at light (670,175 variables, 38 s)
   and at the settings of 43 (115,035 variables, m 27,592, 12 s). Without the delay, the three-variable LPI
   certifies (`tools/e3_heat1d.m`, the 1-D heat equation with two trivial directions: 139,348 variables, eta
   1.6e-12). One extra direction without derivatives turns a certified delay program into an infeasible one;
   `e3_dde.m` at the settings of 43 is the 12 s test case. The dual form 'Qd' splits the same way (three
   variables infeasible, two certified), so the defect does not depend on the direction of the cross-dimension
   map.
6. The form 'P' at the storage lengths of the tiers fails on 43 as well, so its failures on 56 say nothing about
   three variables.

## 44 and X3

44: psatz{1} 'faces1', unknown (eta 2.2e-9, 93,828 variables); heavy with dD 0, unknown (81,140). X3: psatz{2}
'faces1', infeasible (28,150). Both certify only in the minimal form 'Pd'
(`cleaning/private/problem_cases_1120/pc_lib44x3_edit.pl`), a change of formulation left to the maintainer.

## Soundness controls

Each certifying setting, with the bound fixed below the true value; a sound LPI refuses.

| Example | Settings | Bound fixed at | True value | Result |
|---|---|---|---|---|
| 80 | light, dD 2 | 0.090 | 0.0937489 (modal) | unknown, eta 2.7e-8: refused (Sol, 6,862,510 variables, 69 min, 44.1 GiB) |
| 50 | light, dD 1 | 0.790 | 0.802197 (h2ref50) | unknown, residual 360, eta 2.0e-7: refused |
| 77 | light, dD 1 | 0.210 | 0.21612 (modal) | unknown: refused |

## Unit-box map (another session, uncommitted)

Tree 'unitbox' = 'ndopvar' plus the uncommitted unit-box executives and `exec_unitbox.m` of the other session
(snapshot 05:00:57). On 50 the map is sound but looser: 1.0828709 at dD 0 and 0.86557772 at dD 1, against
0.80734369 on the original domain at dD 1. On 56 it changes no verdict.

## Sol jobs (public partition)

| Job | Variant | Cores, request | Elapsed | MaxRSS | End |
|---|---|---|---|---|---|
| 3079084 | 56 [1 2 2] dD 0 | 64, 384 GB | 48 min | 42.0 GiB | unknown |
| 3079868 | 77 dD 2 | 32, 128 GB | 4 min | 13.4 GiB | refused |
| 3084218 | 77 heavy | 32, 256 GB | 3 h | 57.2 GiB | time limit |
| 3085758 | 56 [1 2 2] dD 1 | 32, 128 GB | 33 min | 31.2 GiB | unknown |
| 3085759 | 56 [2 2 2] dD 0 | 32, 160 GB | 51 min | 41.1 GiB | unknown |
| 3086890 | 56 [1 2 2] dD 1, dw_Q 1 | 32, 192 GB | 32 min | 31.4 GiB | unknown |
| 3086891 | 56 [1 3 3] dD 1 | 32, 256 GB | 17 min | 126.3 GiB | cancelled |
| 3087336 | 56 [1 2 2] dD 1, unit box | 32, 128 GB | 31 min | 32.1 GiB | unknown |
| 3087896 | 56 [1 2 2] dD 1, no cap_inc | 32, 192 GB | 22 min | 31.5 GiB | unknown |
| 3088867 | 77 gain form 'P' | 32, 192 GB | 40 min | 22.3 GiB | unknown |
| 3088950 | control 80 | 32, 160 GB | 69 min | 44.1 GiB | refused (sound) |
| 3090899 | 56 at 0.25 tau*, [1 2 2] dD 1 | 32, 128 GB | 20 min | 31.6 GiB | unknown |
| 3090900 | 56 at 0.50 tau*, [1 2 2] dD 1 | 32, 128 GB | 20 min | 31.5 GiB | unknown |
| 3092630 | cascade, [1 2 2] dD 1 | 32, 128 GB | 21 min | 32.1 GiB | optimal, eta 1.8e-7: refused |
| 3092669 | decoupled, light | 32, 96 GB | 13 min | 41.3 GiB | certified |
| 3093241 | s2-free twin, settings of 43 | 32, 128 GB | 3 min | 10.4 GiB | infeasible |
| 3093606 | s2-free twin, [2 2 2] | 32, 128 GB | 2 min | 10.3 GiB | infeasible |
| 3093607 | s2-free twin, [1 3 3] | 32, 128 GB | 6 min | 27.1 GiB | unknown |

Cancelled before start: 3083546, 3083547 (duplicates of [1 2 2]), 3084216, 3084217 (resubmitted with smaller
requests), 3088951 (56 [1 3 2], could not end inside the window).

## For the maintainer

1. `patches/example_50_dD1.patch`: dD 0 -> 1 (the tier default), memory line 9 GB, settings comment, header log.
2. `patches/example_80_dD2.patch`: dD 2 added, memory 7 -> 14 GB, header log.
3. Example 77 (dD 1, uncommitted): the run changes nothing; the own-run gain stays uncertified, the fixed bound
   certifies.
4. 56: higher degrees are unlikely to help before the three-variable defect of findings 4–5 under 56 is
   resolved. `tools/e3_dde.m` at the settings of 43 reproduces it in 12 s at 115,035 variables, and
   `tools/e2_dde.m` is the certified two-variable control – a test case for the code owner. For scale: [1 3 2] at
   dD 1 is 6.8M variables (about 3 h on Sol at 64 cores); [1 3 3] exceeds 126 GiB.
5. Uncommitted records: this folder, the additions to `cleaning/private/example_50_1203/`, and
   `cleaning/private/example_77_1203/`.

Files: `RUN_LOG.md` (timeline), `av_results.csv` (one row per test), `logs/` (diaries), `tools/` (runner `av_one.m`,
queue `av_queue.sh`, variant table `av.csv`, Sol wrappers, controls `ctl.m`, reference `h2ref50.m`), `patches/`,
`pfiles/`.
