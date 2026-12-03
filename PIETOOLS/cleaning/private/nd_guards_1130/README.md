# N-D guards outside the control executives – 11/30/2026

Request (maintainer, relayed by the session "New Posopvar and Duality", 11/30): list the places that
refuse or special-case two or more spatial variables although the operation beneath them is
dimension-generic; do not remove anything. Excluded, edited by that session: PIETOOLS_Hinf_control,
PIETOOLS_H2_control, PIETOOLS_H2_estimator, PIETOOLS_well_posedness, PIETOOLS_Hinf_estimator.

Tree: HEAD 91e64643. Static survey, nothing run.

## Method

Tracked .m files outside cleaning/, orphaned_file/, testing_codes/, SOSTOOLS400/, PIESOS/, PIESIM/,
GUI/, PIETOOLS_examples/; code lines only. Three greps, every hit read in context:
- `dimension_conditions.txt`: 54 lines, 34 files – nv, nvars, nd, dim, PIE.dim, size(dom,1),
  numel(vars) compared with a number;
- `limit_messages.txt`: 19 lines – messages naming a limit ("1-D only", "at most two spatial
  variables", ...);
- `hardcoded_s1_s2.txt`: 65 lines, 14 files – the names 's1', 's2', s1_dum, s2_dum.
Also: per-dimension cells indexed without `end` (`{nv}`, fixed `{2}`/`{3}`), `switch` on the
dimension, and the error conditions of getController, getObserver, settings2possopvar,
PIETOOLS_auto_execute and @opvar/inv.

## 1. Refusal over generic code: candidate for removal

| File:line | Condition | Beneath it |
|---|---|---|
| executives/PIETOOLS_Hinf_gain.m:147–149 | `nv>=2 && ~Tw0 && ~(PIE.B1==0)`: error `PIETOOLS_Hinf_gain:TwB`, "The PIE takes both the input w and its derivative dw/dt; not supported in two or more variables" | The one form that admits Tw ≠ 0 is 'P' ('Q' errors at 171, the duals at 176, in every dimension). It adds the boundary-disturbance terms by operator composition (300–303: `Twm'*PB`, `on_registry(K11,X)`, `Twm'*PA`), which is dimension-generic. The refusal looks inherited from the 2025 2-D executive [inferred]. |

The same guard is at PIETOOLS_Hinf_estimator.m:130 (excluded above). Removing it needs a 2-D test with
B1 ≠ 0 and Tw ≠ 0 against an independent reference; the witness is 1-D only, so the reference has to
come from elsewhere (a separable product case or a discretization).

Maintainer, 11/30: "this is probably a relic from the old form-specific executives. It can be
removed". The session "New Posopvar and Duality" removes both guards (it had claimed them); this
session edited neither file. Reference passed to it: x_t = x_s1s1 + x_s2s2 + w on [0,1]^2,
x(0,s2) = w, x_s1(1,s2) = 0, x_s2 = 0 at s2 = 0, 1, z = ∫∫x; every reachable state is constant in s2,
so G(λ) = 1/λ + (1 − 1/λ) tanh(√λ)/√λ, G(0) = 4/3, with |G(iω)|² = 16/9 − 0.282ω² + O(ω⁴) near 0
(local maximum at ω = 0; the global supremum not checked).

## 2. Special cases, not refusals (both paths run)

| File:line | Condition | Note |
|---|---|---|
| executives/PIETOOLS_H2_norm.m:299 | `nv==1` | 1-D declares W with the 2025 degrees {1,[1 1 1],[1 1 1]} (poslpivar_legacy); N-D uses the storage `tl.storage` |
| executives/PIETOOLS_stability.m:190 | `dq = nv>=2 && form in {'Qd','FQ'}` | N-D: the direct form of 'Q' (Q free, storage T'*Q); 1-D: declared storage P with T'*Q = P |
| executives/PIETOOLS_stability.m:152 | `PIE.dim>=2` | default tier: 'light' in N-D, 'heavy' in 1-D |
| executives/utility_functions/exec_tools.m:124–182 | `nv==1`; `nv==2 && settings_2d`; `nv==2`; else | 1-D reads the stock fields, 2-D with settings_2d the 16-basis 2-D storage, otherwise settings_nd (any nv); 'stock' slack is an error without stock settings (by design); per-dimension reads use `min(·,end)` |
| lpi_programming/misc/get_lift_degs.m:349, 357 | `nv==1` | psatz 'auto'/'faces1': the product term in 1-D, the faces `3:2*nv+2` otherwise (generic in nv) |

## 3. One- or two-dimensional by construction (keep)

- `executives/utility_functions/pie_witness.m:130` (`PIE.dim~=1`): a 1-D Legendre–Galerkin
  discretization. The executives skip it for nv ≥ 2 without an error (PIETOOLS_H2_norm.m:192,
  PIETOOLS_Hinf_gain.m:234, PIETOOLS_stability.m:250); an N-D witness needs an N-D discretization.
- `sopvar/@opvar/inv.m`: in 1-D at most one R^k and one L2[s] space (line 110); in several variables
  only separable operators (`inv_sep`, lines 102–103). getController and getObserver method 'inv'
  inherit this; method 'qp' is N-D; getObserver 'qp' needs outputs in R^ny.
- PIESIM and `converters/operator_converters/pie2piesim.m` (82, 151, 191: at most 2 variables),
  the GUI.
- The 2-D stock settings: `settings2possopvar.m` (is2D branch), `poslpivar_settings_2d.m`.
- `executives/utility_functions/poslpivar_legacy.m` (the 2025 1-D call form, degrees d{1..3}).
- The 2025 field layouts of @opvar/@dopvar (`subsref`, `subsasgn`, `setfield_opvar1d`,
  `setfield_opvar2d`: "at most one/two spatial variables"; default names {'s1','s2'}).
- DDE/DDF converters and the legacy batch and terms formats (s1, s1_dum): 1-D by definition.

## 4. Generic, no action

Parser: `@pde_struct/diff.m:136` (t and s together), `:236` (Leibniz rule, any nvars),
`@pde_struct/int.m:193` (one variable at a time), `subsasgn.m:127`, `pde_var.m:218–231` (one domain
row expanded to every variable), `display_PDE.m:135` and the two `expand_tderivatives.m` (s versus
s1, s2, ... in printed names). sopvar: `parse_opvar_spaces.m:221–233`, `parse_diff_inputs.m:63`.
LPIs: `lpiprogram.m:199–205` (input normalization), `poslpivar.m:256`, `lift_opvar.m:432`,
`opquadvar.m:815`, `poslpivar_direct.m:1023` (R^n only). Executives: `exec_pie.m:69`,
closedLoopPIE, trace_rn, exec_info, lpi_solve_loop, qp_opvar, PIETOOLS_auto_execute (no dimension
code). `print_convert_summary.m:102` (display). The research demo
`PIETOOLS_demos/lowrank_2d_stability/pielr_solve.m:177` chooses settings by `dim==2` (not release code).

## 5. The opposite case: a missing guard

`PIETOOLS_PDE.m` Step 4 (lines 160–192) builds PIESIM initial conditions for at most 2 variables and
calls PIESIM in every dimension; a 3-D PDE stops inside PIESIM (11/24: `Unrecognized field name "nx"`)
instead of skipping the simulation with a message.

## Found after the survey (11/30)

- The TwB guard is removed from PIETOOLS_Hinf_gain and PIETOOLS_Hinf_estimator by the session "New
  Posopvar and Duality" (uncommitted). Its check of the 1-D twin: gain 1.3333335 at light against the
  exact 4/3, witness 1.3333333; 2-D results go to `settings_1116/nd_settings_1130/DECISIONS.md`.
- Its 2-D plant with Neumann sides in s2 does not convert: `converters/internal/BVP/compose_Tmaps.m:155–156`
  raises `compose_Tmaps:inputsRankDeficient` when the boundary conditions carry inputs and a direction
  is rank deficient (documented in its help, line 84: "Inputs are only supported if all directions are
  admissible"). The condition does not test the dimension, so it is a limit of the converter on the
  structure of the boundary conditions, not an N-D guard, and the greps above do not match it. Code of
  Declan (e53d8801, 11/02/2026): an item for a report, not a patch.

## Not covered

PIESOS, PIESIM and the GUI internals, the example libraries, SOSTOOLS, testing_codes; and any
function that assumes one dimension without a test these greps match (only reading every function
would find those).
