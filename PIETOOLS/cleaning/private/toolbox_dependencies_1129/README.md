# MathWorks products called by PIETOOLS – 11/29/2026

Maintainer, 11/29/2026: "does PIETOOLS still require the Matlab symbolic math toolbox", then "are
there other Matlab toolboxes which are silently required?"

Checkout: ndopvar at a0b8ced0 (= origin/ndopvar); MATLAB R2025b with 115 products installed
(`installed_products.tsv`).

## Method

1. Static, `deps_scan.m` (168 s): the 1,688 tracked .m files outside `cleaning/` and
   `orphaned_file/` (`files.txt`), on the factory path plus the tree.
   - `matlab.codetools.requiredFilesAndProducts(files,'toponly')` per top-level folder
     (`products_by_group.tsv`): the products the files call directly.
   - Every external call that `mlintmex -calls` lists, resolved with `which -all`
     (`calls_by_product.tsv`). This table also lists names that a tree class defines as a method
     (`subs`, `initialize`), variables of scripts and local functions; the per-folder analysis
     excludes those, and only the calls in folders it flags were kept below.
2. Runtime, every product except MATLAB off the path: 1,691 entries under
   `matlabroot/toolbox/X`, X other than `matlab`, `local`, `shared`, in 173 folders.
   - `notb_run.m`: DEMO1–DEMO15; PIESIM on the system of DEMO1 with numeric initial values and
     input, then the same call with the full path (`notb_results.tsv`, 82 s).
   - `h2w_run.m`: `PIETOOLS_H2_norm` with default settings on the PIE of DEMO8, full path and no
     products.
   - `cf_run.m`: PIESIM of a heat equation with a sampled disturbance (2 x 21 array [t; w]) at
     x(0) and in the domain, the Curve Fitting Toolbox alone off the path; then the boundary case
     with the full path.

## Products per folder (requiredFilesAndProducts, every product 'Certain')

| Folder | Products besides MATLAB |
|---|---|
| PIESIM | Symbolic Math, Curve Fitting |
| executives | Control System, Optimization |
| SOSTOOLS400 | Optimization, Symbolic Math, Statistics and Machine Learning |
| PIESOS, PIETOOLS_demos, root, testing_codes | Symbolic Math |
| GUI, PIETOOLS_examples, converters, lpi_programming, parser, settings, sopvar | none |

## Findings

| Product | Call | Reached when | Without the product | Documented |
|---|---|---|---|---|
| Symbolic Math | `syms` at `PIESIM_input_check:101`, `PIESIM_initial_setup:79`, `PIESIM_int_bdf:90`, and others | every PIESIM call, numeric inputs included | error, `PIESIM_input_check:101` | manual 2025, Sec. 1; not README.md |
| Symbolic Math | `syms` in the PIESIM libraries, DEMO1/5/6/7/9/13, Step 4 of `PIETOOLS_PDE.m`, manual snippets Ch2, Ch6, Ch11 | the simulation part | error at the `syms` line | as above |
| Curve Fitting | `fnder` at `PIESIM_initial_setup:291`, `:323` | a sampled input [t; w] or [t; u] that enters a boundary condition (`wdot` only when Tw ~= 0) | error, `Undefined function 'fnder'` | no: the manual documents sampled inputs, not the toolbox |
| Control System | `lyap` at `pie_witness:172` | `PIETOOLS_H2_norm`, 1-D, witness on (all tiers except 'extreme', 'stripped') | no error, no warning: `info.h2_num` = `info.gap` = NaN, note `lyap: Undefined function 'lyap' ...` | no |
| Optimization | `quadprog` at `qp_opvar:276` | `qp_opvar` with solver 'quadprog' or 'auto' only; the default is backslash, used by `getController`, `getObserver` and both QP examples | not reached by default; MOSEK supplies its own `quadprog.m`, `linprog.m` | – |
| Optimization, Statistics | `fsolve` in SOSTOOLS `@polynomial/psolve`, `ptrim`; `lhsdesign` in `pfunctionfit` | never from PIETOOLS: no caller in the tree | – | – |

Runtime, no products: DEMO2, 3, 4, 8, 10, 11, 12, 14, 15 pass (2-D: 11, 12, 15); DEMO1, 5, 6, 7, 9,
13 stop at their own `syms` line (lines 105, 178, 171, 160, 112, 252), after their LPI parts. PIESIM
with numeric inputs: FAIL at `PIESIM_input_check:101` without products, PASS (3.3 s) with the full
path.

`PIETOOLS_H2_norm` on the PIE of DEMO8: certified bound 0.10586 in both runs; witness 0.101575
(gap 4.2 %) with the full path, NaN without products (`h2w_run.log`).

Sampled disturbance, no Curve Fitting: boundary FAIL at `PIESIM_initial_setup:291`, domain PASS;
boundary with the full path PASS (`cf_run.log`).

## Limits

- The static analysis does not see calls built from strings (`eval`, `feval` of a char name).
- `toolbox/shared` stayed on the path in the runtime runs (`fmincon` resolves there), and MOSEK
  supplies `quadprog` and `linprog`, so a run with MOSEK on the path cannot show a missing
  `quadprog`.
- The runtime runs cover the 15 DEMOs and the cases above, not the example libraries.

## Fix, 11/29/2026

Maintainer: "Yes, replace both". Commit de9464bf (on 081bd209), pushed 11/29/2026 on "Yes, push
it" (origin/ndopvar 081bd209..de9464bf). Scripts and logs in `fix_1129/`.

- `executives/utility_functions/pie_witness.m`, mode 'h2': `X = sylvester(At,At',-Bt*Bt')` in
  place of `lyap(At,Bt*Bt')`. Where the Lyapunov equation has no unique solution, `lyap` raises
  `Control:foundation:SingularLyap` and `sylvester` returns NaN with no warning (measured on
  A = [0 1; -1 0] and A = diag(1,-1)); a non-finite X is therefore an error, which the catch turns
  into `ok = false` as before. Note prefix 'sylvester: '; the help states the Lyapunov equation.
- `PIESIM/PIESIM_routines/PIESIM_Setup/PIESIM_initial_setup.m`, sampled w and u: the derivative
  spline `mkpp(pp.breaks,pp.coefs(:,1:end-1).*(pp.order-1:-1:1))`, built once, in place of
  `fnder(pp)` evaluated at each call.

| Check | Result |
|---|---|
| `sylvester` against `lyap`, random stable A, n = 25, 100, 400 | relative difference 3.2e-15, 5.6e-15, 1.1e-14 |
| coefficient derivative against `fnder`, spline orders 2, 3, 4 | coefficients identical (`isequal`) |
| H2 witness on 5 PIEs (DEMO8, heat, DEMO1, reaction-diffusion, unstable), new against old | relative difference 3.3e-15 to 6.5e-13; the same values with every product but MATLAB and Symbolic off the path |
| PIESIM, sampled w and u at the boundary, w in the domain | identical to the old code (largest difference 0), full path and products off |
| PIESIM library 1-D example 2 (sampled boundary disturbances), options of fixture F1 | `isequaln` to the old code, full path and products off |
| `test_executives(true)` | 19 of 19 checks, full path and every product but MATLAB off (`lyap`, `fnder` absent) |
| `checkcode` | the messages of HEAD (1 and 9), lines shifted by the header entries |

Cost: neither change touches decision variables. `sylvester` and `lyap` are both O(n^3) in the
size n of the 1-D Galerkin system (not timed); the derivative spline is built once per input.

## Pitfall

`restoredefaultpath` and `pietools_path_update` are scripts. Called in a function that contains a
nested function (a static workspace), each stops with "Attempt to add ... to a static workspace";
call them from a local function, as `deps_scan.m` does.
