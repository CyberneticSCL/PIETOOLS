# Legacy support in PIETOOLS at 081bd209 – 11/29/2026

Maintainer, 11/29/2026: "create a list of legacy-support functionality built into the new code."

**Compared:** the PIETOOLS 2025 release, tag `v5.0` (commit 79176b29), against branch `ndopvar` at 081bd209
(= `origin/ndopvar`, 11/29/2026).
**Scope:** the files on the path at 081bd209 (`pietools_path_update.m` is `addpath(genpath(...))`), outside
`SOSTOOLS400/`, `cleaning/`, `orphaned_file/` and `testing_codes/`. Edits left uncommitted in the working tree while
this record was compiled (about 100 files, from another session) are not covered.
**Legacy support** is code whose purpose is to make a call, input, object or file written for PIETOOLS 2025 – in
named cases 2021 or 2022 – keep working, or to stop it with an error that names the call of this release.
**Paths** are relative to the toolbox folder `PIETOOLS/`, with the line numbers of 081bd209; *V* marks a path in
the v5.0 tree.
**Compiled** 11/29/2026. No code changed.

**Evidence marks**

| Mark | Meaning |
|---|---|
| [O1], [L3], … | measured by that probe of `measurements/legacy_check.m`: MATLAB R2025b on an export of 081bd209, no other PIETOOLS copy on the path (`legacy_setup.m` asserts that 30 names resolve once, inside the export); log `measurements/legacy_check.log`; in the final run all 44 probes agree with the claims as stated here |
| [read] | read at the cited lines for this record |
| [survey] | reported, with the cited lines, by one of four read-only surveys of the two trees; not re-read |

The surveys covered the operator classes; the LPI functions and settings; the executives and entry scripts; and the
parser, converters and PIESIM. Measurement revised one survey claim: the 2025 field `uinput.ic.PDE` stops PIESIM
with an error rather than being ignored (§6.5).

## Summary

- **Runs unchanged:**
  - the 2025 field syntax on `opvar`/`dopvar` containers (`P.Q1`, `P.R.R0`, `R00` … `R22`) [O1];
  - `lpiprogram`, `lpisolve`, `lpigetsol`, `getsol_lpivar`, `lpi_eq` [L1, L2, L8];
  - `lpisettings` and the six `settings_PIETOOLS_*` functions [S1, S2];
  - `PIETOOLS_Hinf_gain(PIE,settings)`, the 2022 call `PIETOOLS_stability(PIE,settings)`, and
    `lpiscript(PIE,'stability','light')` [E5–E7];
  - the 2025 `pie_struct` names `B1` … `D22`, `T1`, `T2`, `vars`, `x_tab` [E4, P4];
  - batch and legacy-terms PDE structs, in the converter and in PIESIM [P1, P2, P5, P6], and DDE structs [P8].
- **Stops with an error that names the call of this release:**
  - the 21 retired 2025 executives [E1];
  - the 2025 forms of `poslpivar`, `lpivar`, `lpi_ineq` (`pure`, `sep`), `mat2opvar`, and `getController` with
    `tol` [L3, L4, L6, O9, E3];
  - every settings struct carrying the 2025 degree fields (`dd1`, `options1`, …) [S3, S4].
- **Runs with a changed result:** §8. Among the items: the factor on `epneg`, the form posed for 2-D PIEs,
  `lpi_ineq` with `psatz = 1`, the default margins, the gains K and L, and the observer closed loop.
- **Gone, with no stub:**
  - `opvar2d`, `dopvar2d`, and the 2-D LPI and settings functions [O5, E2];
  - PIEs holding 2025 operator objects (no converter, no `loadobj`);
  - the 2022 `state`/`terms` command-line classes [P3];
  - matrix operands in operator arithmetic [O6–O8].

## 1. Operator classes – `opvar`, `dopvar` containers (`sopvar/@opvar`, `sopvar/@dopvar`)

**1.1 Field reads.** 1-D: `P.P, P.Q1, P.Q2, P.R.R0, P.R.R1, P.R.R2, P.dim, P.I, P.var1, P.var2`. 2-D: `P.R00` …
`P.R22`, including indexed reads such as `P.R22{2,3}`.
- **Where:** `subsref.m:85–126`, `getfield_opvar1d.m:94–189`, `getfield_opvar2d.m:109–204`, `is_opvar1d.m`,
  `is_opvar2d.m`, `numArgumentsFromSubscript.m:54–62`.
- **Mechanism:** each component is assembled from the kernels of the blocks in its block row and column.
  - 1-D: `P` is parameter 1 of the R←R blocks; `Q1` comes from the R←L2 blocks and `Q2` from the L2←R blocks;
    `R.R0`, `R.R1`, `R.R2` are parameters 1–3 of the L2←L2 blocks (multiplier, ∫ over [a,s], ∫ over [s,b]).
  - 2-D: `Rij` comes from the blocks that map space j into space i; along shared directions it is a 3-element or
    3×3 cell.
  - On a `dopvar` every component is a `dpvar`.
  - The first read and the first write of a session warn `opvar:opvarField` [O1].
- **Limits** [survey]:
  - Three or more spatial variables, or blocks out of 2025 order (an R row after an L2 row), raise
    `opvar:notOpvar1d`, `notOpvar2d` or `notOpvar` (`subsref.m:103–112`).
  - A one-variable container always uses the 1-D layout, so an operator that depends on s2 alone appears under
    `Rxx` (`is_opvar2d.m:20–22`).
  - With no variable, `I` is 0×2 (2025: [0,1]).

**1.2 Field writes.** `P.Q1 = X`, `P.R.R1 = X`, `P.R = struct(…)`, `P.Rxx = {…}`, `P.R22{2,3} = X`,
`P.Q1(1,2) = X`, and `P.I`, `P.var1`, `P.var2`.
- **Where:** `subsasgn.m:92–155`, `setfield_opvar1d.m:79–107`, `setfield_opvar2d.m:113–372`.
- **Mechanism:** 1-D names map to 2-D components (P→R00, Q1→R0x, Q2→Rx0, R→Rxx). Only the blocks of the written
  component are rebuilt. A missing variable is named from the kernel, otherwise `s` (1-D) or `s1, s2` (2-D), on
  [0,1] [O1, O4].
- **Limits:**
  - `P.dim = X` raises `opvar:setDim` [O2].
  - After `P.I = [0 1]` the variable is `s`, so the 2025 kernel `s1` raises `opvar:badKernelVar` [O3]. The 2025
    class defaulted to `s1, s1_dum` and declared them in the caller (V `opvar/@opvar/opvar.m:59–60, 81`) [read].
  - [survey]: a `var2` other than `<var1>_dum` raises `opvar:dummyName`, and a `dpvar` written into an `opvar`
    raises `opvar:decisionValue`.

**1.3 Declaration `opvar P;`, `opvar P1 P2;`, `dopvar D;`.**
- **Where:** `opvar.m:140–146`, `dopvar.m:137–143`.
- **Mechanism:** assigns empty containers in the caller; the field writes of 1.2 follow [O1].
- **Change:** the 2025 side effect `pvar s1 s1_dum` in the caller is gone [survey].

**1.4 Component indexing.** `P(I,J)`, `P(2:end,:)`, `size(P)`, `[m,n] = size(P)`.
- **Where:** `subsref.m:69–84`, `op_slice.m`, `end.m:46–55`, `size.m:61–100`.
- **Mechanism:** indices count components in block order, which is the 2025 order only when the blocks are in
  2025 order [O11].
- **Limit:** `P(i,:) = []` and `P(I,J) = M` raise `opvar:parenAssign` [O12].

**1.5 `pi4_opvar(P,Q1,Q2,{R0,R1,R2},dim,var1,var2,I)`** (`sopvar/constructors/pi4_opvar.m`) builds a container
from the 2025 component values. R is a cell, not the 2025 struct. The batch, legacy-terms and DDF converters use it
(§5). It is not a 2025 name [survey].

**1.6 `mat2opvar` guard.** The 2025 call `mat2opvar(Pmat,Pdim,vars,dom)` raises `mat2opvar:call2025`, with the
call of this release (`sopvar/constructors/mat2opvar.m:87–102`) [O9]. One 2025 form passes the guard: a scalar
`Pdim`, a variable pair not ending in `_dum`, and a 1×2 domain (comment at 92–94) [survey].

**1.7 2025 method names** (V `opvar/@opvar`, `opvar/2D/@opvar2d`, against `sopvar/@opvar`) [read]:

| Status | Names |
|---|---|
| Same name | blkdiag, ctranspose, diff, display, end, eq, horzcat, inv, minus, mtimes, numArgumentsFromSubscript, op_slice, opvar, plus, size, subs, subsasgn, subsref, uminus, vertcat |
| Same name, changed behaviour [survey] | `diff`, `subs`: 2025 results took the extra inputs [u; ∂u] and [u; u(a)], this release keeps the original inputs, and `diff` takes no `opts`; `inv`: options must be a struct, and `inv(P,tol)` raises `MATLAB:fieldnames:InvalidInput` [O10] |
| Renamed [survey] | isvalid → verify; opvar2dopvar → `dopvar(Q)`; inv_opvar, inv_opvar2d_separable → inv; diff_opvar → diff; subs_op → subs; show → display |
| Gone | blkdiag_legacy, clean, clean_opvar, degbalance (kept for single `sopvar`/`sdopvar` blocks), getdeg, getprop, horzcat_legacy, is_separable, isempty, isempty_opvar, mldivide, mrdivide, opvar2d, set, subsref_obsolete, transl, uplus, vertcat_legacy; outside the class folders, §9 |

**1.8 Not supported.**
- `opvar2d(...)` and `dopvar2d(...)` are undefined [O5].
- Matrix operands:
  - `M*P` raises `mtimes:nonScalarNumeric` [O6];
  - `[P, M]` raises `opvar:horzcatBadOperand` [O7];
  - `P + M` raises `plus:badInput` [O8];
  - `s*P` raises `mtimes:badInput` [survey].
  - 2025 accepted all of these (V `opvar/@opvar/plus.m:69–97`, `horzcat.m:71`) [survey].
- Concatenation keeps block order (`cat_opvar_grid.m:30–32`), whereas a 2025 result put R before L2. After
  `[A;B]` of mixed spaces the 2025 field layout is therefore lost [survey].
- `P.vars` and `P.dom` were 2025 aliases (the polynomial pair and `I`). They are now properties with another
  meaning: a cellstr of names and an nv×2 array of domains [survey].
- A `.mat` file saved with 2025 objects has no `loadobj` or class-name shim to read it: the only `loadobj` in the
  export is `SOSTOOLS400/multipoly/@polynomial/loadobj.m` [read]. The container properties share no name with the
  2025 properties [survey].

## 2. LPI programming (`lpi_programming/`)

**2.1 Unchanged call forms.**
- `lpiprogram` accepts every 2025 form: `(s,dom)`, `(s,s_dum,dom)`, `(s,dom,dec[,free])`, and the five-input
  form. A trailing settings struct or tier name is stored by `lpisetsettings`, default 'light'
  (`lpiprogram.m:82–90`) [L1, L2; survey].
- `lpidecvar` and `lpisetobj` have code lines identical to V [survey].
- `lpisolve` also takes a settings struct and uses its `sos_opts` (`lpisolve.m:59–79`) [survey].
- `lpigetsol` and `getsol_lpivar` keep their calls; `getsol_lpivar` returns an `opvar` [survey].
- `lpi_eq(prog,P[,'symmetric'])` [L8]. Any other third input raises "Third input is not recognized; the only
  supported option is 'symmetric'.", with no identifier, where V ignored it [L9].

**2.2 `lpivar`.**
- The 2025 degree vector `[d1 d2 d3]` maps to mult = out = in = d1 and int = [d3 d2] (`lpivar.m:400–401`) – the
  2025 assignment [survey].
- The 2025 call `lpivar(prog,N,D,opts)` raises `lpivar:call2025` (`:123–141`) [L4].
- A 1×2 D, which 2025 read as [d1 d2 d1], errors [survey].

**2.3 `poslpivar`.**
- The 2025 call `poslpivar(prog,N,D,options)` raises `poslpivar:call2025` (`poslpivar.m:167–185`); the message
  does not name `poslpivar_legacy` [L3].
- [survey], for the forms of this release:
  - psatz 0/1 and a scalar sep keep their 2025 1-D meaning (`:274–285`, `misc/lift_opvar.m:149–155`);
  - `options.exclude`, `diag` and `center_monomials` are neither read nor refused;
  - psatz 2 and a 1×6 sep error;
  - outputs 3–4 are `Qcell` and `basis_list`, not the 2025 `Qmat`, `Zop`, `gs`.

**2.4 `poslpivar_legacy(prog,X,D,OPTIONS[,SIDE[,DOM]])`** (`executives/utility_functions/poslpivar_legacy.m`).
- **Accepts:** the 2025 degrees D – `{d1,d2,d3}`, a scalar, 1×2, 1×3, or `[]` – with gaps filled by the 2025 rules
  (`fill_degrees`, `:167–202`), and `OPTIONS.psatz`, `exclude`, `sep`. A container X replaces the 2025 dimension
  argument N [L5].
- **Mechanism:** maps these onto the include rows, separability index and psatz flag of `poslpivar` [survey].
- **Callers:** `poslpivar_settings.m:104,106` (the 'stock' slack, §3.3) and `PIETOOLS_H2_norm.m:300,304` [survey].
- **Limits** [survey]:
  - one variable per space (`:dim`);
  - `exclude(1)` with an R^q space (`:excludeRn`) and every L2 basis excluded (`:excludeL2`) both error, where V
    allowed them;
  - `diag` is ignored.

**2.5 `lpi_ineq(prog,P,opts)`.**
- A `dpvar` or `polynomial` P still goes to `sosineq` (`lpi_ineq.m:216–225`) [survey].
- `opts.pure` and `opts.sep` raise `lpi_ineq:call2025` (`:206–214`) [L6].
- A numeric psatz is read as term codes [L7]:
  - the 2025 `psatz = 1` (the plain term and the Psatz term) is `'auto'` here, and `psatz = 1` poses the
    box-product term alone (header `:129–132`) [read];
  - with no psatz, the tier default applies (`:250`), which is `'auto'` in 1-D in the light and heavy tiers;
    2025 posed the plain term only [read];
  - psatz 2 errors, and `opts.tol` is not read [survey].

**2.6 `lpiscript(PIE,lpi,opts)`.** The 11 LPI names of 2025 map to `PIETOOLS_stability` ('Q'/'Qd'),
`PIETOOLS_Hinf_gain` ('Q'/'Qd'), `PIETOOLS_H2_norm` ('o'/'c') or a synthesis executive (`lpiscript.m:68–130`).
`info` is appended as the last output, and 'custom' is refused [E7; survey].

## 3. Settings

**3.1 `lpisettings` and the six `settings_PIETOOLS_*`.**
- **Kept:** the names, and the four inputs of `lpisettings`, which adds 'cuadmm' as a solver [S2; survey]. Each
  `settings_PIETOOLS_*` is a function in both releases, called as `settings = settings_PIETOOLS_light;` [S1].
- **Returned struct:** the struct of this release – `lpi.pos`, `lpi.ineq`, `lpi.var`, `sop`, `eppos`, `epneg`,
  `sos_opts` – not the 2025 fields `dd1`, `options1`, `ddZ`, `sosineq_on`, … [S1]. Shared with 2025: `eppos`
  (1e-4), `epneg`, `sos_opts` [survey].
- **Gone:** the six `*_2D` scripts (§9).

**3.2 `exec_sop_settings`**, the first call of every executive and of `lpi_solve_loop`.
- **Refused fields:** `dd1, dd12, options1, options12, override1, ddZ, dd2, dd3, options2, options3, override2,
  sosineq_on`, and `settings_nd.LF_int`, `LF_mult`, `Zop_deg`. Each raises `exec_sop_settings:retired`, naming the
  replacement (`exec_sop_settings.m:132–146`) [S3, S4; read]:
  - `lpi.pos`, or `lpi.var.deg{1}`;
  - `sop.stock` through `lpisettings_stock`;
  - for `sosineq_on`, removal.
- **Consequence:** every 2025 tier set `dd1` and `sosineq_on` [survey], so a struct built by the 2025 `lpisettings`,
  or a script that sets those fields, stops here.
- **Margins:** a scalar `eppos` fills `eppos2`, `settings_2d.eppos` and `settings_nd.eppos`; a scalar `epneg`
  fills `settings_2d.epneg` (`:186–203`) [read].
- **Not read:** `settings.opts`, and `settings_2d.use_bisect`, `bisect_opts`, `ineq_opts`, `Zop_opts` [survey].

**3.3 `lpisettings_stock(type,…)`** (`settings/lpisettings_stock.m:65–97`).
- **Returns:** `lpisettings(type)` with `sop.slack = 'stock'` and `sop.stock` holding the 2025 `override2`,
  `options2`, `dd2`, `options3`, `dd3` [S5; survey].
- **Effect:** with it the executives pose the 2025 equality `D + N == 0`, with N declared as in 2025 through
  `poslpivar_legacy` (`PIETOOLS_stability.m:357–360`). This works in 1-D and 2-D only
  (`exec_tools.m:155–157,169–170`) [survey].
- **Values:** equal to V for light, heavy, veryheavy and extreme; stripped and custom take the light values
  [survey].
- **Test:** `test_executives.m` (b) matches this slack to values recorded from the 2025 executives (0.03333235189 and
  0.05271563553, within 1e-4) [survey].

**3.4 `settings_2d_stock(level)`** (`settings/settings_2d_stock.m:67–160`).
- **Returns:** a struct with the 2025 `settings_2d` field names, without `eppos` or `epneg`. Like V, it reads
  `sosineq_on` and `use_sosineq` from the base workspace [S6; survey].
- **Levels:**

| Level here | 2025 level | Differences from V |
|---|---|---|
| extreme | extreme_2D | none |
| heavy | stripped_2D | none |
| veryheavy | heavy_2D | eq_use_psatz [0;2] (V [0;0]) |
| light, stripped, custom | light_2D | use_sosineq 1 and ineq_opts.psatz 2 (V 0 and 0) |

  [survey]
- `exec_tools.m:134–145` reads a 2025-format `settings.settings_2d` in 2-D, reducing `Zop_deg` to its largest
  entry, where 2025 used one value per role [survey].

**3.5 `get_lpivar_degs(Rop,Top)`** keeps the 2025 name and signature [survey].
- The 1-D output is `[deg1 deg2 max(deg2-1,0)]`; V had no floor at 0.
- The output in more variables is a struct (mult, int, out, in), not V `dx, dy, d2`.

## 4. Executives and entry scripts

**4.1 Kept call forms.** `info` is appended as a new last output; the 2025 outputs keep their positions.
- `[prog,R,gam] = PIETOOLS_Hinf_gain(PIE,settings)` [E6], with default form 'Q', as the 2025 executive of that name
  [survey]. E6 certifies 0.0833347 for `x_t = x_ss + w`, `z = ∫x`, with Dirichlet conditions on [0,1]. The gain
  is 1/12, since `G(s) = Σ_k c_k/(s + k²π²)` with `c_k ≥ 0` gives `‖G‖∞ = G(0) = 1/12`.
- [survey]:
  - `[prog,K,gam,P,Z] = PIETOOLS_Hinf_control(PIE,settings)`;
  - `[prog,L,gam,P,Z] = PIETOOLS_Hinf_estimator(PIE,settings,gain)`;
  - `PIETOOLS_H2_control` and `PIETOOLS_H2_estimator`;
  - `[prog,P,R,omega] = PIETOOLS_well_posedness(PIE,settings)`.
- Operator outputs are containers whose 2025 fields read through §1.1: `P.R.R0` on the output of E5 returns a
  `polynomial` [E5].

**4.2 `[prog,P] = PIETOOLS_stability(PIE,settings)`** – a 2022 name, not a 2025 one [E5; read].
- History: the file was added 11/22/2022 (ba9d8807), is absent from v5.0, and was added again 11/28/2026
  (fe6d3530). v5.0 had `PIETOOLS_PDEstability` and `PIETOOLS_PIE2PDEstability` instead.
- Default form: 'P' (`PIETOOLS_stability.m:145`).

**4.3 The 21 retired 2025 executives** (`executives/retired_2025/`, on the path). Each file is
`varargout = NAME(varargin)`, whose only statement is `error('NAME:retired',…)` naming the call of this release
[E1; read]:

| 2025 names | Call named in the error |
|---|---|
| PDEstability, stability_2D / PDEstability_dual, stability_dual_2D | `PIETOOLS_stability(PIE,settings,'P')` / `'Pd'` |
| PIE2PDEstability / PIE2PDEstability_dual | `PIETOOLS_stability(PIE,settings,'Q')` / `'Qd'` |
| Hinf_gain_coercive, Hinf_gain_2D (with gain) | `PIETOOLS_Hinf_gain(PIE,settings,'P'[,gain])` |
| Hinf_gain_2D_non_coercive (with gain) / Hinf_gain_dual | `'Q'` / `'Qd'` |
| Hinf_gain_dual_coercive, Hinf_gain_dual_2D (with gain) | `'Pd'` |
| H2_norm_o, H2_norm_2D_o_non_coercive / H2_norm_c, H2_norm_2D_c_non_coercive | `PIETOOLS_H2_norm(PIE,settings,'o')` / `'c'` |
| H2_norm_o_coercive, H2_norm_2D_o / H2_norm_c_coercive, H2_norm_2D_c | `'oco'` / `'cco'` |
| Hinf_estimator_2D | `PIETOOLS_Hinf_estimator(PIE,settings,gain)` |

No live code calls these files [survey].

**4.4 `getController(P,Z)`, `getObserver(P,Z)`.**
- **Outputs:** now `[K,Kop,info]`, with `Kop = []` [survey].
- **Guard:** a numeric third input, the 2025 `tol`, raises `getController:call2025` or `getObserver:call2025`
  (`getController.m:93–101`) [E3; read].

**4.5 `closedLoopPIE(PIE,K)` and `closedLoopPIE(PIE,L,'observer')`** keep their calls; the gains must be containers
(`closedLoopPIE.m:122–128`) [read]. The observer rows changed (§8.9).

**4.6 `PIETOOLS_auto_execute`** (script).
- **Routing:** the 2025 flags and names – 'PIE2PDEstability', '_dual', 'H2_norm_o', 'H2_norm_c' – go to the
  executives of this release with `stability_form` (default 'Q'), `Hinf_gain_form` ('Q') and `H2_norm_form` ('o')
  (`:113–147,178–242`) [survey].
- **Workspace:** the 2025 output names plus `info_*`. The script takes `PIE_GUI` or `PDE_GUI` [survey].

**4.7 `PIETOOLS_PDE.m`, `PIETOOLS_DDE.m`, `PIETOOLS_DDF.m`** keep the 2025 steps and flags.
- [read]:
  - each 2025 executive call stays as a `(was)` comment beside the call of this release;
  - the stability form in `PIETOOLS_DDE.m` defaults to 'P' (§8.10).
- [survey]:
  - a dual flag appends 'd' to the form;
  - the `st` of a library example replaces the settings;
  - `options1.sep` became `lpi.pos.sep`.

**4.8 GUI.** `PIETOOLS_PDE_GUI.mlapp` has the MD5 of v5.0. It calls `parsePDEParams` (giving `PDE_GUI`) and
`convert_PIETOOLS_PDE_terms`, now in `converters/legacy/` and returning a container PIE [survey].

## 5. Parser and converters

**5.1 Batch struct** (`PDE.n0, n1, n2, A0, A1, A2, B, Bw, …`).
- **Route:** `convert_PIETOOLS_PDE.m:106–108` calls `legacy/convert_PIETOOLS_PDE_batch.m`, which keeps the 2025
  formulae and builds the operators with `pi4_opvar` and container products. `initialize_PIETOOLS_PDE.m:65–66`
  routes the struct to `legacy/initialize_PIETOOLS_PDE_batch.m` [P1; survey].
- **Limits** [survey]:
  - 1-D only;
  - the ODE count comes from `nx` (or A, E, …), never from `no`;
  - a dummy variable not named `<var>_dum` is renamed.

**5.2 Legacy terms struct** (`PDE.n, PDE.ODE, PDE.PDE, PDE.BC`).
- **Route:** `convert_PIETOOLS_PDE.m:109–111` calls `legacy/convert_PIETOOLS_PDE_terms_legacy.m`; the variables are
  forced to `[s1,s1_dum]` [P2; survey].
- **Limits:** 1-D only. The converter returns a char instead of a PIE when no state is differentiable (`:110`) or
  E_T is singular (`:406`), and no caller checks [survey].
- **Measured:** PIESIM on example 1 of `examples_pde_library_PIESIM_1D` (heat equation on [0.2,0.9]) matches the
  exact solution to 2.64e-6 at t = 0.1 (N = 8), in both formats [P5, P6].

**5.3 Terms-format struct and 2025 `pde_struct`.** The struct is copied field by field into a `pde_struct`
(`initialize_PIETOOLS_PDE.m:54–62`). The `pde_struct` properties are those of V plus the hidden `is_nonlinear` and
`constraint_ID` [survey]. The 2025 `pde_var` syntax builds the PIE of E4–E7.

**5.4 `sys` class** (`parser/legacy/@sys`).
- **Kept:** a `sys` is replaced by its `.params` in `convert_PIETOOLS_PDE.m:114–115`, `PIESIM_input_check.m:127–128`,
  `PIESIM_options_check.m:188`, `PIESIM_disturbance_check.m:66` and `display_PDE.m:72` [survey].
- **Limit:** the 2022 command-line flow cannot start.
  - The classes `state` and `terms` (V `parser/@state`, `@terms`) do not exist [P3].
  - `addequation` throws 'Unknown equation type…', and `params` admits only a `pde_struct` or `pie_struct`
    (`sys.m:43`); only a `sys` that already holds one of these converts [survey].
  - `parser/internal/terms2pde_struct.m:43` refuses 'terms' objects "(a legacy input format)" [survey].

**5.5 DDE struct** (`A0, Ai, Adi, tau, …`).
- **Default route:** `initialize_PIETOOLS_DDE` → `convert_PIETOOLS_DDE` → `minimize_PIETOOLS_DDE2DDF` →
  `convert_PIETOOLS_DDF`, with operators from `pi4_opvar` [P8]. An empty `tau` now errors
  (`initialize_PIETOOLS_DDE.m:71–73`) [survey].
- **Direct route:** `legacy/convert_PIETOOLS_DDE2PIE_legacy.m` [P8], called only from `PIETOOLS_DDE.m:297` (with
  `DDE_minimal_rep = 0`) and `PIETOOLS_DDF.m:288` (with `DDE2DDF = 1`, `DDF_min = 0`) [survey].

**5.6 DDF and NDS structs:** the field sets are unchanged and the operators are containers [survey].

**5.7 2025 operator names on `pie_struct`.** `B1, B2, C1, C2, D11, D12, D21, D22` are Hidden Dependent properties
on `Bw … Dyu` (`pie_struct.m:216–232,317–332`). `T1` and `T2` are renamed to `Tw` and `Tu`
(`subsref.m:56–61`, `subsasgn.m:62–67`) [E4, P4; survey].

**5.8 2025 fields `vars, dom, dim, x_tab, w_tab, u_tab, z_tab, y_tab` on `pie_struct`.**
- **Mechanism:** computed on read from `space` and `pde2pie` by `private/pie_compat_vars.m` and
  `pie_compat_tab.m`. `vars` is the N×2 polynomial `[s, s_dum]`, and `x_tab` is `[idx, dims, depmat, diff]` [P4].
- **Limits** [survey]:
  - dummy names are always `<name>_dum`;
  - a table can be set only after `vars`;
  - setting `x_tab` marks every component as a PDE state.

**5.9 Other constructors** [survey]: `piess(T,A,B,C,D)` keeps the 2025 signature and cell forms but accepts
containers only (`piess.m:124`); `pie_struct(S)` copies the fields that `isprop` accepts, without initializing.

**5.10 Kept with no caller in `.m` code** [survey]:
- `legacy/convert_PIETOOLS_PDE_batch2terms_legacy.m`;
- `legacy/convert_PIETOOLS_PDE_terms.m`, called by the GUI (4.8).

## 6. PIESIM

**6.1 Call forms.** `PIESIM(X,opts,uinput)`, and the 2025 forms `PIESIM(PIE,opts,uinput,ndiff)` and
`PIESIM(PDE,opts,uinput,n_pde)`.
- `opts` and `uinput` are identified by their fields, in any order (`PIESIM_options_check.m:83–128`) [survey].
- A numeric fourth argument is not read [survey]. For a PIE, the differentiability orders come from the last column
  of `x_tab` (`PIESIM_input_check.m:558–566`), so a PIE with no stored `diff` (from `piess`, or built by hand) gets
  order 0 for every state [survey].

**6.2 Batch and legacy-terms inputs** are checked by local functions (`PIESIM_input_check.m:711–956, 959–1147`) and
converted by `convert_PIETOOLS_PDE` [P5, P6].
- Limits: 1-D only, with finite-dimensional inputs and outputs only [survey].
- [survey]: batch `PDE.B21_nonpol` and legacy-terms `PDE.PDE.Bpw_nonpol` are copied to `uinput.Bpw_nonpol`, and a
  non-cell `uinput.w` or `uinput.u` is wrapped in a cell.

**6.3 `pie2piesim`** (`converters/operator_converters/pie2piesim.m`, called at `PIESIM.m:195,205,213` and
`pie_witness.m:121`).
- **Mechanism:** converts a container PIE into plain structs with the 2025 fields: `T, Tw, Tu, A, B1, B2, C1, D11,
  D12, C2, D21, D22`, each holding `P, Q1, Q2, R.R0–R2, I, var1, var2, dim` in 1-D, or `R00 … R22` with a 4×2
  `dim` in 2-D. The PIESIM routines read these fields [survey; exercised by P5–P7b].
- **Limits:** three or more spatial variables (`:81–83`) and a constraint involving `Kw` or `Ku` (`:104–107`) raise
  an error [survey].

**6.4 2025 options:** `opts.N, tf, intScheme, Norder, dt, plot` [P5–P7b]; `opts.ploteig` [survey].

**6.5 Initial conditions.**
- The 2025 field `uinput.ic.PDE` (V `PIESIM/examples_pde_library_PIESIM_1D.m:107`) raises
  `symbolic:sym:sym:errmsg7`, "Unable to convert 'struct' to 'sym'." [P7].
  - The error comes from MATLAB, not PIETOOLS: the branch for a given `uinput.ic` starts with
    `symvar(sym(uinput.ic))` (`PIESIM_input_check.m:329`; the batch and legacy-terms checkers repeat it at `:809`
    and `:1117`), and no test of `isstruct(uinput.ic)` precedes it.
  - The 2025 single-list form `uinput.ic.x` (V `PIESIM_input_check.m:240–254`) fails the same way [read].
  - The single list, the zero default and the three `sym(uinput.ic)` lines all date from 98d89c7c (Yulia,
    02/18/2026, "Updated PIESIM inputs and outputs"). That commit also moved the PIESIM libraries, DEMO1, 5–7 and 9
    and manual Ch. 6 to `uinput.ic`. The entry "YP, MMP, 11/21/2026" in the file header is the condensed note of
    9b7b3121, which changed comments only [read].
- The single list `uinput.ic` of this release reproduces the exact decay: max |x(0.1)| = 0.3727 against 0.3727
  [P7b].
- Missing initial conditions default to zero; 2025 defaulted to sin(πx) for PDEs and 1 for PIEs
  (`PIESIM_input_check.m:86–93`, log entry) [read].

## 7. 2025 usage not supported

1. **No file, no stub** [O5, E2; §9]:
   - the constructors `opvar2d` and `dopvar2d`;
   - `lpivar_2d`, `poslpivar_2d`, `lpi_ineq_2d`, `lpi_eq_2d`, `getsol_lpivar_2d`, `checkdeg_lpi_eq_2d`;
   - the six `settings_PIETOOLS_*_2D` scripts;
   - `getObserver_2D`, `get_eq_opts_2D`;
   - `PIETOOLS_stability_dual`, which is called at V `PIETOOLS_DDF.m:248` but defined in neither tree.
2. **A PIE holding 2025 `opvar` or `opvar2d` objects.** `initialize` raises "PIE.T should be specified as an
   'opvar' object." (`parser/@pie_struct/initialize.m:134–135,159–160`) [read].
   - The conversion of the retired classes was removed 11/25/2026 (`:84–85`) [read].
   - There is no `loadobj` (1.8), and `initialize_PIETOOLS_PIE` is gone (§9).
3. **Settings:** a settings struct with the 2025 degree fields (3.2) [S3, S4].
4. **Operator arithmetic:** matrix and polynomial operands (1.8) [O6–O8]. Also `P.dim = X`, and the default
   variables `s1, s1_dum` (1.2) [O2, O3].
5. **2025 call forms:**
   - `poslpivar`, `lpivar`, `lpi_ineq` with `pure` or `sep`, and `mat2opvar` [L3, L4, L6, O9];
   - `getController` and `getObserver` with `tol` [E3];
   - `inv(P,tol)` [O10];
   - `lpi_eq` with a third input other than 'symmetric' [L9].
6. **Executives:**
   - the 21 retired executives (4.3) [E1];
   - `PIETOOLS_Hinf_gain` in form 'Q' with `PIE.Tw ≠ 0` raises `PIETOOLS_Hinf_gain:formTw`, naming 'P'
     (`PIETOOLS_Hinf_gain.m:169–175`); the 2025 executive passed such a PIE to the coercive executive (V
     `PIETOOLS_Hinf_gain.m:78–86`) [read];
   - the four-output 2-D calls `[prog,Pop,Qop,solve_val]`, and `options.h2` (the fixed H2 bound), have no
     counterpart [survey].
7. **The 2022 `state`/`terms` command-line flow** (5.4) [P3].
8. **`convert_PIETOOLS_PDE(PDE,comp_order,flag)` with a component order** raises "The order of the components in
   the PIE cannot be specified; …" [P9]. Components are no longer reordered (V `convert_PIETOOLS_PDE.m:220–236`)
   [survey].
9. **PIESIM:**
   - `uinput.ic.PDE` (6.5) [P7];
   - [survey]:
     - not read: `uinput.ifexact` (now `opts.ifexact`), `uinput.weighted`, and `PIE.misc.T0, Tu, Tw` (now `Tmap,
       Tumap, Twmap`);
     - renamed outputs: `solution.final.pde` and `.ode` are now `solution.final.primary{2}` and `{1}`, and `grid`
       is an array (1-D) or a 2×1 cell (2-D) rather than a struct with `phys` and `comp`;
     - `psize.no, nro, noo` are now `n0, nr0, no0`.
10. **A PDE state with no terms and no `tdiff` or `is_zero`.** 2025 set `tdiff = 1`, i.e. zero dynamics (V
    `@pde_struct/initialize.m:1446–1447`); this release raises an error (`:603–606, 1448–1456`) [survey].
11. **A spatial variable named `t` in `pde_var`** raises an error (`parser/pde_var.m:204–206`, DJ 11/25/2026)
    [read].

## 8. 2025 calls that run with a changed result

1. **Decay rate.** With V(x) = ⟨Tx, PTx⟩:
   - the 1-D executives of 2025 imposed `T'PA + A'PT + epneg·T'PT ≤ 0` (V `executives/PIETOOLS_PDEstability.m:139`),
     which certifies dV/dt ≤ −epneg·V;
   - this release adds `2·epneg·T'PT` (`executives/PIETOOLS_stability.m:216, 291`; "in every form and dimension",
     comment at `:216`), which certifies dV/dt ≤ −2·epneg·V.

   The same `settings.epneg` therefore certifies twice the decay rate of V [read].
2. **2-D PIEs** [read; survey for the last two names].
   - The 2025 `PIETOOLS_Hinf_gain` passed a 2-D PIE to `PIETOOLS_Hinf_gain_2D` (V `PIETOOLS_Hinf_gain.m:63–71`).
     Its stub names form 'P'.
   - This release poses the default form 'Q' in every dimension.
   - The same holds for 2-D PIEs given to the replacements of `PIE2PDEstability` and `H2_norm_o`, as named by the
     stubs, `lpiscript` and `PIETOOLS_auto_execute` (V `PIE2PDEstability.m:60–67`, `H2_norm_o.m:54–60`).
3. **Form 'Q'** [survey]:
   - this release leaves Q free and imposes `T'Q − eppos2·T'T ≥ 0` with `lpi_ineq` (`PIETOOLS_stability.m:297–325`);
   - 2025 declared P with `poslpivar` and imposed `T'Q = P` (V `PIE2PDEstability.m:112–124`).
4. **Default slack:** 'like', not the 2025 equality `D + N == 0`. The 2025 slack is available through
   `lpisettings_stock` (3.3) [survey].
5. **`lpi_ineq`:** `psatz = 1` and the default terms (2.5) [read].
6. **Margins:** [read, survey]
   - `eppos2` defaults to `eppos` (1e-4), where the 2025 tiers used 1e-6;
   - the 2-D margins are 1e-4 on all four spaces, where 2025 used [1e-4;1e-6;1e-6;1e-6].
7. **Gains K and L** [survey]:
   - this release fits `Z − K*P` by bounded-degree least squares (`getController.m:110–133`);
   - 2025 returned `clean_opvar(Z*inv(P,tol),tol)`;
   - `L = []` in three or more variables.
8. **`gam`** is NaN when the solver returns no value. With a fixed gain it is the gain if certified, else `Inf`
   (`PIETOOLS_Hinf_gain.m:213–216`). An executive solves up to 3 SDPs per call, and `prog` comes from the last one
   (`lpi_solve_loop.m:81–110`) [survey].
9. **`closedLoopPIE(PIE,L,'observer')`** [read].
   - This release builds the closed loop of the observer `T x̂_t + Tu u̇ = A x̂ + Bu u + L(Cy x̂ + Dyu u − y)`,
     `ẑ = Cz x̂ + Dzu u` (`closedLoopPIE.m:162–179`).
   - The 2025 x̂ row was `T x̂_t = −L·C2 x + (A + L·C2) x̂ + L·D21 w + L·D22 u`, with no `Tu u̇` and no `D12 u` in ẑ
     (V `closedLoopPIE.m:181–208`). It equals `(A + L·C2) x̂ − L·y + 2L·D21 w + 2L·D22 u`, so it is the closed loop
     of an observer driven by y and u only when `D21 = 0`.
   - The header log of `closedLoopPIE.m` holds two entries, SS 5/30/2021 and MMP 11/27/2026 ("names only"); none
     records this change.
10. **`PIETOOLS_DDE.m` stability:** the default form is 'P' (`:89, 306`). 2025 called
    `PIETOOLS_PIE2PDEstability` (V `:250`), whose replacement is 'Q' [read]. `sosineq_on = 0` (`:257`) is no longer
    read in 1-D [survey].
11. **PIESIM initial conditions** default to zero (6.5) [read].
12. **`settings_PIETOOLS_stripped` and `custom`:** the degree rows differ from V. The storage row of stripped equals
    that of light; `lpi.var.deg{1}` is [2 2 2], against V [2 2 0] for stripped and [8 8 8] for custom [survey,
    inferred from `row_storage`].

## 9. Name census

Of the 193 function files of v5.0 callable by name – outside class, `private/` and package folders, `SOSTOOLS400/`,
examples, demos and documentation – 134 have a file of the same name on the path at 081bd209, 21 of them the stubs
of 4.3. The other 59 have none (`measurements/census_2025_names.tsv`) [read]:

| 2025 folder | Names with no file at 081bd209 |
|---|---|
| `opvar/` | diff_opvar, dopvar2opvar, inv_opvar, inv_opvar_new, inv_opvar_old, monomialdiff, opvar2dopvar, opvar2logical, opvar_postest, rand_opvar (only in `testing_codes/private`), show, subs_op, subs_vars_op |
| `opvar/2D/` | apply_opvar, dopvar2opvar2d, mrdivide_poly, opvar2d2multiplier, opvar2d2opvar, opvar2dopvar2d, opvar2opvar2d, opvar_postest_2d, poly_opvar2d |
| `lpi_programming/2D/` | checkdeg_lpi_eq_2d, getsol_lpivar_2d, lpi_eq_2d, lpi_ineq_2d, lpivar_2d, poslpivar_2d |
| `settings/2D/` | settings_PIETOOLS_{custom,extreme,heavy,light,stripped,veryheavy}_2D |
| `executives/utility_functions/` | getObserver_2D, get_eq_opts_2D |
| `converters/` | initialize_PIETOOLS_PIE; `internal/2D/` Compute_Tmap_PDE_2D_Separable, PIETOOLS_FTC_Expansion_2D, expand_PIETOOLS_PDE_BCs; `internal/legacy/` convert_PIETOOLS_PDE_terms_internal |
| `PIESIM/` | 13 discretization routines (`PIESIM_PI2Mat_cheb_*`, `PIESIM_9PI2Mat_cheb_*`, `PIESIM_3PI2Mat_cheb_opint_discretize`, `PIESIM_1Dto2D2Mat_cheb`, `PIESIM_2Dto1D2Mat_cheb`, `PIESIM_PIop_discretize`), README |
| `GUI/`, `misc/`, `parser/misc/` | getPDEstructure_old, parsePDEParams_old; poly_decomp_1D; getDifferentiability |

Besides the 21 stubs, ten kept names moved to another top-level folder: for example, `mat2opvar` to
`sopvar/constructors/`, `var_swap` to `converters/legacy/`, and `pielft`, `piess`, `pde_var` to `parser/`.

## 10. Defects and gaps found in passing (not changed)

1. **Wrong comments:** `getfield_opvar1d.m:45–47, 98` and `setfield_opvar1d.m:39–40` (and the `@dopvar` copies)
   call `s`, `s_dum` "the defaults of the 2025 class". The 2025 `opvar` defaults to `s1`, `s1_dum` (V
   `opvar/@opvar/opvar.m:50, 59–60`, DJ 01/23/2025) [read].
2. **Wrong recommendation:** `legacy/convert_PIETOOLS_DDE2PIE_legacy.m:91` displays "convert_PIETOOLS_DDE2PIE is no
   longer supported! … Please use minimize_PIETOOLS_DDE2PIE instead!" through `disp`. Neither name exists; the
   minimizer is `minimize_PIETOOLS_DDE2DDF` [read; P8].
3. **Missing log entry:** the header log of `closedLoopPIE.m` has no entry for the observer rows (8.9) [read].
4. **Incomplete message:** `poslpivar:call2025` does not name `poslpivar_legacy`, which accepts the 2025 degrees
   [L3].
5. **Names that do not exist:** `@opvar/inv.m:63` names `COPVAR2OPVAR`, and `settings2possopvar.m:249–252` names
   `possopvar` [survey].
6. **Unchecked output:** `legacy/convert_PIETOOLS_PDE_terms_legacy.m` returns a char instead of a PIE in two cases
   (`:110`, `:406`), and no caller checks [survey].
7. **Name mismatch:** `legacy/convert_PIETOOLS_PDE_batch2terms_legacy.m` declares the function
   `convert_PIETOOLS_PDE_batch2terms` [survey].
8. **Dead branch:** `PIESIM.m:547` tests `isa(PIE.T,'opvar2d')`, a class absent from the path [survey].
9. **Tests:**
   - No test run of the batch and legacy-terms routes is recorded after their port to containers (batch fe3e3cd2,
     11/04/2026; legacy terms ae991100, 11/05/2026). The recorded `p0_f1`/`p0_f2` passes are at eb5d0600 and
     c81c3d04 [survey], neither of which contains either port [read]. P1, P2, P5 and P6 here exercise one example
     each.
   - `test_retired2025.m`, `test_call2025.m`, `test_settings_prog.m` and `test_executives.m` cover 1.6, §2, §3 and
     §4 [survey].
10. **No type check on `uinput.ic`:** `PIESIM_input_check.m:329, 809, 1117` pass `uinput.ic` to `sym` without
    testing `isstruct`. The 2025 forms `uinput.ic.x`, `.ODE` and `.PDE` therefore end in a Symbolic Math Toolbox
    error rather than a message naming the single list (6.5) [read; P7].
