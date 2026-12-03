# PIESIM without the Symbolic Math Toolbox – 11/29/2026

Question: can PIESIM run without the MATLAB Symbolic Math Toolbox, and what would it take? This was an investigation only. The prototype lived in a scratchpad export, deleted after the runs, and is recorded in full in `proto_context.diff`. It continues `../toolbox_dependencies_1129/README.md`.

Tree: 081bd209, which is a0b8ced0 plus help text in DEMO3 and DEMO14; no PIESIM file differs. Line numbers below are those of 081bd209. Since then two commits moved some lines:
- de9464bf replaced `fnder`: in `PIESIM_initial_setup.m`, lines after 75 move by +4, after 291 by +7, after 323 by +10.
- 362889aa removed comment lines from snippets Ch2 and Ch6.

Only the Symbolic Math Toolbox was removed in these runs; the Curve Fitting Toolbox stayed on the path. MATLAB R2025b.

Tags: **[M]** measured here (script and log in this folder); **[C]** read from code, not run.

(Report written by a subagent on 11/29/2026; the harness kept it from saving this file, so the coordinating session saved the text unchanged. The coordinator re-tallied `cmp_f1.tsv` (73/73 identical), `cmp_demos.tsv` (8/8), `cmp_symfree.tsv` (66/66 PASS, the accuracy bands of §2.2), `cmp_int2.tsv` (max 1.8e-15) and `cmp_cases.tsv` before saving.)

## Verdict

- **Without the toolbox:** PIESIM runs for every input that is not itself `sym` once 87 code lines change in 13 PIESIM files (126 added) and two helper files are added (142 code lines) [M, prototype]. With the toolbox removed (`sd_setup_path` asserts that `syms`, `sym` and `matlabFunction` no longer resolve), these ran:
  - the 15 of 22 hand-built cases that have no sym input (1-D, 2-D, PIE input, DDE; doubles, samples, handles, `{w, dw/dt}` pairs, polynomial objects, `opts.dist` defaults, intScheme 2);
  - all 66 library examples that convert to sym-free inputs.
- **With the toolbox:** sym input keeps working; the prototype matches HEAD bit for bit [M]:
  - fixture F1, 73/73 examples, solution, `Dop` and `coeff` all equal under `isequaln`;
  - 10 cases;
  - the 8 solution variables of DEMO1, 5, 6, 7, 9, 13.
- **Accuracy without the toolbox:** for 65 of the 66 converted examples, the sym-free final state is within 6.3e-7 relative of HEAD, and 59 are within 1e-9 [M].
  - 2-D example 8 differs by 45 %. Its solution grows to 2.0e41 by t = 0.1, which amplifies rounding-level changes [inferred; matches the 11/04 note that it amplifies 1e-8 operator changes].
- **Stays toolbox-bound** (Section 4): sym input; the automatic split of one space-time expression; non-separable distributed inputs; scripts written with syms.

## 1. Every Symbolic Math Toolbox operation in PIESIM [C]

Roles: (a) interface – accepts or checks a user `sym`; (b) internal computation on `sym`; (c) no effect on that path.

### 1.1 The 13 unconditional `syms`

| File:line | Symbols | Use | Role |
|---|---|---|---|
| PIESIM_Setup/PIESIM_input_check.m:101 | st sx sy | none (only the strings 'sx', 'sy' at 329) | (c) |
| PIESIM_input_check.m:725 | st sx | none (batch-format subfunction) | (c) |
| PIESIM_input_check.m:971 | st sx | `0*st` at 1035, 1057 (legacy terms format) | (b) |
| PIESIM_Setup/PIESIM_disturbance_check.m:55 | st sx sy | defaults 90–94, 160–164; split 251–293, 318–360 | (a), (b) |
| PIESIM_Setup/PIESIM_initial_setup.m:79, 81 | st sx sy sym_array | diff, subs, matlabFunction; `sym_array` declared at 79, redefined at 81 | (b) |
| Time_Integrators/PIESIM_int_bdf.m:90 | st | subs at 184, 208, 233, 256 (non-separable, 2-D only) | (b) in 2-D, (c) in 1-D |
| Time_Integrators/PIESIM_int_symbolic.m:71 | tt intsym st | int at 107, 116, 136, 145; `intsym` overwritten before use | (b) |
| Postprocessing/PIESIM_plot_solution.m:99 | sx | exact solution at 307 (only with plot 'yes' and ifexact) | (b) |
| 2D/Discretization_Of_Operators/PIESIM_9PI2Mat_cheb_2D.m:87 | sx sy | labels in the limits `[-1 sx;-1 sy]` (139–148); `PIESIM_integral_projection1D:60` tests only `lim(1)==-1` (measured: `if sx==-1` is false) | (c) |
| 2D/Discretization_Of_Operators/PIESIM_NonPoly2Mat_cheb_2D.m:54 | sx sy | subs at 63 | (b) |
| 2D/Discretization_Of_Operators/PIESIM_discretize_icf_2D.m:65 | sx sy st | subs at 121; 164, 173, 182 | (b) |
| 2D/Postprocessing/PIESIM_plot_solution_2D.m:126 | sx sy | exact solution at 328, 373, 453, 455 | (b) |
| 2D/Postprocessing/PIESIM_transform_to_solution_2D.m:146 | st | subs at 213, 237, 427, 451 (non-separable) | (b) |

### 1.2 The other operations

| File:line | Operation | Role | Reached with non-sym input on HEAD |
|---|---|---|---|
| input_check:329, 809, 1117 | `symvar(sym(uinput.ic))`: ic depends only on sx (sy) | (a) | yes – `sym()` runs on any given ic, a double included |
| input_check:336 | `sym(0)` pads missing ic entries | (a) | yes, if ic is short |
| input_check:345–346, 515–516, 685–686, 829–830, 1137–1138 | `hasSymType` behind `isa(ic_ode,'sym')` | (a) | no |
| input_check:1035, 1057 | `0*st` default inputs (legacy) | (b) | yes |
| disturbance_check:130, 198 | admits only `isdouble` (SOSTOOLS) or `sym`; anything else becomes 0 with a printed warning | (a) | no toolbox call, but a handle or polynomial input is set to 0 [M] |
| disturbance_check:90, 92, 94, 160, 162, 164 | defaults `1+0*st`, `sin(st)`, `sinc(st)` (`opts.control`, `opts.dist`) | (b) | yes |
| disturbance_check:251–293, 318–360 | `has`, `children`, `cell2sym`, `prod`, `/`, `coeffs`: split into the factors in st and the spatial rest; sets wsep, usep | (b) | no |
| disturbance_check:298, 300, 365, 367 | `sym(0)`, `sym(1)`: spatial part of a double input | (b) | yes, every double input |
| initial_setup:121; 132–133 | `diff(ic, sx, p)` (2-D: sx then sy): transform to fundamental states | (b) | yes – a double goes through `@sym/diff` [M] |
| initial_setup:169–170, 233–234 | diff of the spatial part of separable inputs (2-D) | (b) | yes |
| initial_setup:173–174, 237–238; 195, 260 | diff of non-separable inputs; their corner values (2-D) | (b) | no |
| initial_setup:187, 252 | `double(subs(wspace, sym_array(is_bval), dom))`: corner values | (b) | yes |
| initial_setup:277–278, 309–310 | `matlabFunction` of the temporal part and its st-derivative; 278 differentiates the handle made at 277, which `sym` converts back [M] | (b) | no |
| initial_setup:297, 329 | `diff(w, st)` of a non-separable input | (b) | no |
| Discretization_Of_Operators/PIESIM_discretize_icf.m:93 | `double(subs(ic, grid))`: initial condition at the Chebyshev–Gauss–Lobatto nodes | (b) | yes – `subs` of a double goes through `toolbox/symbolic/subs.m` to sym [M] |
| PIESIM_NonPoly2Mat_cheb.m:60 | the same for wspace, uspace, `Bpw_nonpol` | (b) | yes |
| discretize_icf_2D:107, 114, 121 | 2-D: states of x, of y, of (x,y) | (b) | yes |
| discretize_icf_2D:164, 173, 182; PIESIM_NonPoly2Mat_cheb_2D.m:63 | non-separable input at t = 0; tensor-grid projection | (b) | first no, second yes |
| int_bdf:184, 208, 233, 256; transform_to_solution_2D:213, 237, 427, 451 | non-separable input at each step and at output times | (b) | no |
| int_symbolic:107–108, 116–117, 136–137, 145–146 | `int(exp(λ(tt−st)) w(st), st, [0,tt])`, `subs(tt,tf)` | (b) | yes, with intScheme 2 |
| plot_solution:307–308; plot_solution_2D:328–329, 373–374, 453–456 | exact solution on the plot grids | (b) | only with a sym exact solution |

**Static-scan false positives.** `calls_by_product.tsv` attributes these `subs` calls to the toolbox, but they act on `polynomial` kernels (SOSTOOLS `@polynomial/subs`) [C]. The 1-D and 2-D runs without the toolbox pass through them [M]:
- `PIESIM_Poly2Mat_cheb:91`, `PIESIM_PI2Mat_opint_cheb:84`, `PIESIM_PI_discretize:57`, `PIESIM_3PI_opmult_discretize:70`;
- `transl_1D:89`, `transl_3PI:81`, `transl_mod:97`;
- the 2-D routines `1Dto1D2Mat:99`, `2Dto0D2Mat:74`, `3PI_op_discretize_2D:86`, `3PI_op_line_int_discretize_2D:88`, `9PI_opint_area:81`, `9PI_opint_line:102`, `9PI_opmult:65`, `Poly2Mat_cheb_2D:102`.

**`sinc`:** `matlabFunction(sinc(st))` writes `@(st)sin(st.*pi)./(st.*pi)` [M], so there is no Signal Processing Toolbox call. The handle is NaN at t = 0, which BDF never evaluates (t = n·dt with n ≥ 1) [C].

## 2. Replacements and their accuracy [M unless marked]

| Use | Core-MATLAB replacement (prototype) | Effect |
|---|---|---|
| `syms` used as labels, unused, or only in sym branches | delete; pass the names 'st', 'sx', 'sy' (subs, diff, matlabFunction and has all accept a name, `sd_probe2.log`) or create `sym('st')` inside the branch; `sx = NaN; sy = NaN` in the 2-D limits | sym path bit-identical (F1 73/73, DEMOs 8/8, 10 cases) |
| `symvar(sym(ic))`; `sym(0)`, `sym(1)`, `0*st` | check only `isa(ic,'sym')`; doubles 0 and 1 | bit-identical (d1_double, d1_samples) |
| defaults sin, sinc, constant | `{handle, derivative handle}`, written as matlabFunction writes them | bit-identical (d1_dist_sin, d1_dist_sinc) |
| `subs` then `double` on grids | `PIESIM_eval_fun`: constants expanded to the grid (as subs does, `sd_probe.log`); handle `f(X)` or `f(X,Y)` on `ndgrid`; polynomial evaluated by monomials; sym unchanged | handles vs sym 6.6e-16 (d1) |
| diff in sx, sy | `PIESIM_diff_fun`: double, sym and polynomial exact; handle → Chebyshev interpolant on [a,b], 17 to 1025 nodes, stopping when trailing coefficients fall below 1e-14 or stop falling, then dropping coefficients below 10× that level | Table 2.1; polynomial objects vs sym 5.1e-16 |
| matlabFunction and diff in st | handle as given; derivative by central differences (step 6.06e-6·max(1,\|t\|)), or exact from a pair or a polynomial in t | differences 4.3e-11 to 3.4e-9 on 8 library inputs (`fddiff.tsv`); in a solution 1.8e-11 (bc_handle) vs 1.5e-15 with a pair (bc_pair) |
| `int` (intScheme 2) | `integral`, RelTol 1e-12, AbsTol 1e-14 | at most 1.8e-15 on 6 library examples (`cmp_int2.tsv`), 5.4e-17 on d1; 3.4 s instead of 25.4 s total; sampled inputs now run (HEAD: "The interpolation points must be of type double or single") |
| corner values | constant → itself; handle → value at the corner | passed in the converted 2-D library, branch not isolated |
| separability split | none automatic: the user gives w{k} of t and `wspace{k}` of space | used in 11 converted examples |

### 2.1 Spatial derivatives of a handle initial condition (`specdiff.tsv`) [M]

Error against the exact symbolic derivative: maximum over the N−p+1 nodes, relative to max |f^(p)|, N = 16. The last column is the alternative of differentiating the degree-N interpolant on the primary-state grid, compared with HEAD at the coefficient level.

| f | p = 1 | p = 2 | p = 3 | p = 4 | grid-N, p = 4 |
|---|---|---|---|---|---|
| sin(πx), [0.2, 0.9] | 2.0e-14 | 1.2e-12 | 4.4e-11 | 1.1e-9 | 4.1e-10 |
| sin(5πx/4+π/8), [−1, 1] | 4.5e-14 | 2.1e-12 | 5.6e-11 | 1.1e-9 | 2.0e-5 |
| −x², x^10 | ≤ 8.6e-16 | ≤ 8.7e-15 | ≤ 4.5e-14 | ≤ 1.7e-13 | 2.1e-12 |
| Gaussian σ = 0.2, [−1, 1] | 6.3e-14 | 6.0e-12 | 5.1e-10 | 1.8e-8 | 12.7 |
| J0(2.4048x), [1e-4, 1] (example 39) | 6.6e-14 | 4.3e-12 | 1.7e-10 | 4.5e-9 | 3.4e-10 |
| cos x, [0, 2π] | 1.7e-14 | 7.0e-13 | 1.9e-11 | 3.7e-10 | 1.9e-7 |
| beam mode cosh−cos+k(sin−sinh), [0, 2] (examples 14–16) | 1.0e-11 | 3.4e-10 | 8.4e-9 | 1.3e-7 | 4.4e-4 |

At N = 8 the grid-N alternative already deviates by up to 1.9 at p = 2 (Gaussian).

**Beam mode.** cosh(βx) and sinh(βx) reach 3e4 at βx = 11 and largely cancel. The handle carries a 1.9e-12 relative error at p = 0, and differentiation amplifies it to 1.3e-7 at p = 4. The symbolic route evaluates the exact derivative in exact arithmetic.

**Earlier prototype failure.** A first version kept doubling the node count past that rounding level. Library 1-D example 16 (p = 4) then returned 9.3e7 instead of 77 (`run_lib_nosym_before_fix.*`, `outliers_before_plateau_fix.log`). The final version stops at the rounding level.

**Removable singularity.** `subs` of `diff(besselj(0,a*sx),sx,2)` at sx = 0 stops with "Division by zero" (`chainB_proto_stopped_at_specdiff.log`). Library example 39 uses the domain [1e-4, 1].

### 2.2 The library without the toolbox (`cmp_symfree.tsv`) [M]

`sd_convert.m` converts the library inputs:
- `ic` → handles of the right variables per state kind;
- inputs in t → handles;
- separable spatial inputs → a handle of t plus a `wspace`/`uspace` handle of space;
- `Bpw_nonpol` → a cell of handles.

66 of 73 examples convert; 2-D examples 26–32 have non-separable inputs. Run with the F1 options (N 16 in 1-D, 8 in 2-D; tf 0.1; dt 1e-3; BDF order 2), all 66 pass.

Relative difference of the final state against HEAD:
- 0 in 5 examples;
- below 1e-12 in 22;
- 1e-12 to 1e-9 in 32;
- 1e-9 to 1e-6 in 6, with the largest 6.3e-7 (2-D example 22);
- 0.45 in 1 (2-D example 8).

For 1-D examples 14, 15 and 16, the errors against the exact solution agree with HEAD to 2 digits or better (`final_proto.log`).

## 3. The change set

### 3.1 Prototype (`proto_context.diff`, `proto_diff_counts.txt`) [M]

| File | HEAD code lines replaced or removed | Code lines added |
|---|---|---|
| PIESIM_Setup/PIESIM_input_check.m | 13 | 15 |
| PIESIM_Setup/PIESIM_disturbance_check.m | 19 | 28 |
| PIESIM_Setup/PIESIM_initial_setup.m | 18 | 52 |
| PIESIM_discretize_icf.m, PIESIM_NonPoly2Mat_cheb.m | 3 | 4 |
| PIESIM_discretize_icf_2D.m, PIESIM_NonPoly2Mat_cheb_2D.m, PIESIM_9PI2Mat_cheb_2D.m | 11 | 10 |
| PIESIM_int_bdf.m, PIESIM_int_symbolic.m | 14 | 8 |
| PIESIM_plot_solution.m, PIESIM_plot_solution_2D.m, PIESIM_transform_to_solution_2D.m | 9 | 9 |
| new PIESIM_eval_fun.m | – | 42 |
| new PIESIM_diff_fun.m | – | 100 |
| **Total** | **87** | **268** |

There are also 96 comment lines: replaced lines are kept commented. A checkout change would further need the header log and column-77 markers of CLAUDE.md §1, and a rebase over de9464bf; the prototype does not touch the spline branches [C].

### 3.2 Forms the interface would accept

| Field | HEAD (2025 manual, Sec. 6.2) | Prototype adds |
|---|---|---|
| ic | double, or sym in sx (sy) | a cell, one entry per state: double, sym, polynomial (x: s1/sx/s, y: s2/sy), or a vectorized handle `@(x)`, `@(y)` or `@(x,y)` by state kind |
| w, u | sym; 2 × nt samples (finite-dimensional only); `opts.dist`, `opts.control` | handle `@(t)`; `{@(t) w, @(t) dw/dt}` (a single input is written `{{w, dwdt}}`); polynomial in t; spatial part of a non-sym distributed input in `uinput.wspace{k}`, `uspace{k}` |
| exact | sym | 1-D plots: a cell of `@(t,x)` handles |
| `Bpw_nonpol` (batch, legacy) | sym matrix | a cell of doubles and handles (9 converted examples) |

### 3.3 Variant for doubles and samples only [C]

This is the in-place part of 3.1 without the helpers, about 75 lines in the same 13 files:
- **`syms` lines:** remove or replace the 13 (14 lines, counting `initial_setup:81`).
- **Sym-only branches:** about 22 lines switch to names or local symbols.
- **Numeric branches:** about 25 lines that pass doubles through sym functions get one: `input_check` 329, 336, 809, 1035, 1057, 1117; `disturbance_check` 298, 300, 365, 367; `initial_setup` 121, 132–133, 169–170, 187, 233–234, 252; `discretize_icf:93`; `NonPoly2Mat_cheb:60`; `discretize_icf_2D` 107, 114, 121; `NonPoly2Mat_cheb_2D:63`. Each must expand a constant to the grid, as `subs` does.
- **intScheme 2:** `integral` in `int_symbolic` (8 lines become 4).
- **Defaults:** handle pairs (about 10 lines), or leave the defaults sym-only.

### 3.4 User-facing scripts [C]

- **DEMOs:** DEMO1, 5, 6, 7, 9, 13 need 2–5 lines each (the `syms` line, `uinput`, and the plot line `subs(uinput.w,st,tval)`). As written, they stop at their `syms` line without the toolbox (`toolbox_dependencies_1129`).
- **Libraries:** about 5,100 lines.
  - `matlabFunction` converted 66 examples automatically [M], but that conversion itself needs the toolbox.
  - A toolbox-free library means writing the handles into the source and replacing the symbolic derivations by closed forms: 1-D `diff(u,sx,2)` and `subs(…,st,0)`; 2-D `int(int(u_ic,…))`.
- **`PIETOOLS_PDE.m` Step 4** (165–192): about 10 lines.
- **Manual and snippets:** snippets Ch2, Ch6 and Ch11 use sym. The manual lists the toolbox as a requirement in Section 1 and documents only sym or double inputs in Section 6.2.

## 4. What cannot reasonably be made toolbox-free

1. **Sym input itself.** `sym` is a class of the toolbox.
2. **Automatic separation of one space-time expression.** `disturbance_check:251–293` walks the expression tree: `children` lists the factors and `has` sorts them by whether they contain st. A function handle has no expression tree. For a handle, separability can only be tested numerically, via w(t,x)·w(t0,x0) = w(t,x0)·w(t0,x) on samples. That needs a time window and a tolerance, and cannot certify separability. The prototype therefore takes the two parts from the user.
3. **Exact derivatives in exact arithmetic for non-polynomial functions.** A handle can only be differentiated from floating-point values. The loss is below 2e-8 for p ≤ 4 on the analytic library functions, and 1.3e-7 on a formula that cancels [M]. Exact alternatives without the toolbox are polynomials (SOSTOOLS `diff`) and user-supplied derivatives.
4. **Non-separable distributed inputs** (2-D library examples 26–32). There is no obstacle in principle: a handle `@(t,x,y)` could be evaluated at each time step and projected. However, their spatial derivative (`initial_setup:173–174`) would need a 2-D spectral derivative at every step. Not in the prototype [C].
5. **The scripts and records written with syms** (3.4).

## 5. Risks and validation

### 5.1 Paths with no automated test [C]

- **intScheme 2:** no caller sets it (`solver_PIESIM.m:121` sets 1; F1 uses 1).
- **Defaults:** no caller uses `opts.dist` or `opts.control`.
- **Exact-solution plots:** F1 uses plot 'no'.
- **DDE input:** reached only from `PIETOOLS_DDE.m`, snippet Ch6 (line 333) and `solver_PIESIM.m:167`. It is not in F1 and not in the Phase 3 queue (snippets Ch3, Ch5, Ch7).
- **2-D polynomial forms:** no case.

### 5.2 Behavior changes

- **intScheme 2:** quadrature, within 1.8e-15; sampled inputs now work [M].
- **Handle and polynomial inputs:** HEAD replaces them by 0 with only a printed warning (`disturbance_check:130, 198`), and the solution then differs entirely from the intended one [M: d9_handle, pie_handle]. The prototype uses them.
- **Legacy-format defaults:** `uinput.w{1,a:b}=0*st` (`input_check:1035, 1057`) errors when two or more inputs are missing [C].
- **Precedence pitfall:** `x.^d'` parses as `(x.^d)'`. The prototype writes `x.^(d')`; the first run had failed with "incompatible sizes" [M].

### 5.3 Validating a checkout change

1. F1 on exports before and after the change, with the toolbox: about 4 min per tree (`p0_f1.m`).
2. `sd_demos.m` and `sd_cmp_demos.m`: about 1 min per tree.
3. `sd_cases.m` with and without the toolbox, then `sd_cmp_cases.m`.
4. `sd_convert.m`, then `sd_run_lib.m` without the toolbox, then `sd_cmp_lib.m`.
5. `sd_int2.m` on both trees.
6. Not run here: plots with plot 'yes' and an exact solution, and the Phase 3 D batch.

### 5.4 Pre-existing defects seen [C, not run]

- **Exact-solution indexing:** `plot_solution:307` indexes `uinput.exact(n)` over the PDE states only, while `input_check` requires n0+ns entries with the ODE states first. No library example reaches this.
- **1-D non-separable inputs:**
  - For PDE and DDE input, `initial_setup:103–111` marks every 1-D input separable after `disturbance_check` may have found it non-separable, so `matlabFunction(...,'Vars',st)` then meets an expression in sx and errors.
  - For PIE input, `int_bdf` uses `cum_nwg`, which is defined only in 2-D.
  - So non-separable inputs work only in 2-D.

## Files (this folder)

- **Path and probes:** `sd_setup_path.m`; `sd_probe.m`/`.log`, `sd_probe2.m`/`.log`.
- **Cases:** `sd_cases.m`, `cases.tsv`, `sd_cmp_cases.m`, `cmp_cases.tsv`, `cases*.log`.
- **Library:** `sd_convert.m`, `convert.tsv`/`.log`; `sd_run_lib.m`, `run_lib_nosym.tsv`/`.log` (and `*_before_fix`).
- **F1:** `f1_head.log`, `f1_proto.log`, `f1_proto_final.log`; harness copied from `testing_codes/private/baselines/2026-11-02_opvar_phase0/private/p0_f1.m`.
- **Comparisons:** `sd_cmp_lib.m`, `cmp_f1.tsv`, `cmp_symfree.tsv`, `cmp_int2.tsv`.
- **Accuracy:** `sd_specdiff.m`, `specdiff.tsv`, `fddiff.tsv`; `sd_int2.m`, `int2.tsv`.
- **DEMOs:** `sd_demos.m`, `demos.tsv`, `sd_cmp_demos.m`, `cmp_demos.tsv`.
- **Outliers and chains:** `sd_outliers.m`, `final_proto.log`, `outliers_before_plateau_fix.log`, `chainB_*.log`.
- **Prototype:** `proto.diff`, `proto_context.diff`, `proto_diff_counts.txt`.
