# PIESIM changes since PIETOOLS 2025

**Compared:** the PIETOOLS 2025 release, tag `v5.0` (commit 79176b29, 2025-12-13), against branch `ndopvar` at
839e8a79 (2026-11-25).
**Scope:** `PIETOOLS/PIESIM/` – 69 files changed, 7,162 lines added and 3,274 removed, 213 commits – and the
files outside it that call PIESIM or that PIESIM calls.
**Compiled** 2026-11-25. No code changed, nothing committed.

**Evidence marks**

| Mark | Meaning |
|---|---|
| ✓ | Read in the code by the main session of this study, or measured where the entry says *(measured)*. |
| ◇ | Read in the diffs by one of four read-only subagents; not re-read by the main session. |
| *(inferred)* | Deduced; not read in code, a commit message or a header note. |
| *(measured)* | A MATLAB R2025b run of this study, listed in §12. |

**Commits** are given as short hash, author, date. **Authors**, as git records them:

| Initials | Git author |
|---|---|
| YP | Yulia |
| MMP | MATTHEW M PEET |
| DJ | Declan |
| VJ | Varshitha Janavi P |
| SS | Sachin Shivakumar |
| DB | DanBraghini |

Most YP commits of January–May 2026 are GitHub-web pairs, "Delete *file*" followed by "Add files via upload". An
entry therefore cites the first commit whose version of the file contains the change; later re-uploads are not
listed.

---

## 1. Baseline

The release is the commit tagged `v5.0`: 79176b29, SS, 2025-12-13 20:01 −0700, "Added new manual". That commit
changes only the user manual PDF. The evidence:

1. **Last of four release tags.** `v5.0` follows `v2.0` (2022-11-01), `v3.0` (2022-12-15) and `v4.0`
   (2025-01-20). `git ls-remote --tags origin` lists `refs/tags/v5.0` at 79176b29, so the tag is published.
2. **Follows the 2024 release.** The tree of `v4.0` holds `Release_Notes_PIETOOLS_2024.txt`, so `v4.0` is
   PIETOOLS 2024 and `v5.0` is the next release.
3. **Sits on the release branch.**
   - `v5.0` lies on `PIETOOLS-2025` (also on origin).
   - The executives at `v5.0` carry the header "PIETOOLS 2025", e.g. `executives/PIETOOLS_PDEstability.m`,
     line 2.
   - 29f3ab70 (SS, 2025-12-13), three commits before the tag on the release branch, added to `PIESIM.m` the
     release-day guard against infinite-dimensional inputs and outputs (§3.1).
4. **The release notes are later.** `Release_Notes_PIETOOLS_2025.txt` is absent from `v5.0` and from the tip of
   `PIETOOLS-2025`. It arrived with 1373a475 (MMP, 2026-04-29, "updated manual and release notes") on `master`.
   Its PIESIM lines mark two items "(made after PIETOOLS 2025 release)":
   - infinite-dimensional inputs and outputs in 1D;
   - user-defined arrays for finite-dimensional disturbances and control inputs.

   The release-notes commit therefore post-dates the release and is not the baseline.

**The release branch after the tag.** `PIETOOLS-2025` has two commits after `v5.0`:

- 001f7fa0 (SS, 2025-12-13) removes accidentally pushed compressed files;
- fb7f1209 (VJ, 2025-12-29) changes `PIESIM_transform_to_solution.m`.

The tip fb7f1209 was the baseline of the 11/20 classification of new release files
(`cleaning/private/release_new_files_1120`). Against that baseline, this list loses the fb7f1209 entry of §6.1.

**HEAD moved during the study.** `ndopvar` advanced from 839e8a79 to f75d2f6c: five commits, four by DJ and one
by Talitsky. None touches `PIETOOLS/PIESIM/` or a caller in §9, so the PIESIM diff is the same at both.

---

## 2. Summary for users

1. **Infinite-dimensional inputs and outputs.**
   - PIETOOLS 2025 stopped with "PIESIM does not currently support Infinite-dimensional inputs and outputs." for
     every system with a distributed input or a distributed output.
   - In 2-D this includes boundary inputs along an edge.
   - The guard rejected 5 of the 62 examples of the 2025 PIESIM libraries: 1-D example 43, and 2-D examples 2,
     10, 13 and 14 *(measured)*.
   - HEAD simulates such systems in 1-D and 2-D and returns distributed outputs in physical space. All 41 1-D and
     32 2-D library examples run *(measured)*.
2. **2-D.** New: inhomogeneous boundary conditions (edge inputs and their corner values), non-separable inputs,
   and one Chebyshev order per direction, `opts.N = [N_x, N_y]`. The 2-D library grows from 19 to 32 examples.
3. **Input signals.** An input `uinput.w{k}` or `uinput.u{k}` may be:
   - sym in `st` (with `sx`, `sy` for a distributed input);
   - a constant;
   - samples `[t; value]` (2 × m), interpolated by a cubic spline and zero outside the sample times.

   For PDEs in the terms format, DDEs and PIEs, a missing input is zero, or the signal `opts.dist` /
   `opts.control` (`'constant'`, `'sin'`, `'sinc'`).
4. **Container PIEs.** A `pie_struct` with copvar operators, the output of the 2026 converters, is simulated
   without the opvar classes (`pie2piesim`).
5. **Calling sequence:** `[solution, grid] = PIESIM(structure, opts, uinput)`.
   - The argument `ndiff` of a PIE is gone; the orders of differentiability come from `PIE.x_tab`.
   - The third output `time` is gone; the 2025 code never assigned it.
6. **Initial conditions** are one list `uinput.ic`: ODE states first, then PDE states.
   - `uinput.ic.PDE`, `ic.ODE` and `ic.x` are no longer read. A 2025 script that sets `ic.PDE` stops with
     "Unable to convert 'struct' to 'sym'." *(measured)*.
   - Missing initial conditions are zero. PIETOOLS 2025 used sin(πs) for PDE states and 1 for DDE and PIE states.
7. **Exact solutions.** `opts.ifexact` replaces `uinput.ifexact`. A 2025 `uinput.ifexact = true` is ignored and
   the comparison skipped; the only message is the default-option warning for `opts.ifexact`.
8. **Outputs.**
   - `solution.final.primary{...}` and `solution.timedep.primary{...}` replace `ode` and `pde`.
   - `observed` and `regulated` are cells: `{1}` finite-dimensional, `{2}`–`{4}` distributed.
   - `grid` is the (N+1) × 1 array of nodes in 1-D (2025: `grid.phys`), and a 2 × 1 cell {x nodes; y nodes}
     in 2-D.
9. **Weighted (cylindrical) formulation.** `uinput.weight = k` alone switches it on (`uinput.weighted` removed).
   It weights T, Tu and Tw (2025: T, Tw and B2), and works in 1-D only, without ODE states.
10. **Libraries.**
    - 1-D: 43 → 41 examples (two removed).
    - 2-D: 19 → 32 examples (13 new).
    - `solver_PIESIM.m` now runs 1-D example 41 by default.
11. **Fixes of 2025 defects:** 21 entries in §6.1, among them:
    - the 2-D line-integral operators, wrong when the column state has order of differentiability 2 *(measured on
      the isolated routines; order 1 not tested)*;
    - control inputs in the time-dependent 1-D solution;
    - symbolic time integration with inputs *(effect inferred)*;
    - several 2-D and plotting paths.
12. **Open at HEAD:** 16 items in §10, among them:
    - a 2-D plot at tf = 0 that stops *(measured)*;
    - an exchange of the x and y orders of differentiability in two 2-D routines (read).

---

## 3. New capabilities

### 3.1 Infinite-dimensional inputs and outputs

- ✓ **The release-day guard is gone** – `PIESIM.m`.
  - SS added the guard on the release line on release day (29f3ab70, 2025-12-13).
  - The development line of YP never contained it.
  - The merges d4ab7d52 (DJ, 2026-01-09, master into PIETOOLS-2025) and 22a53c05 (SS, 2026-01-13) took the
    development version, so no single commit removed the guard.
  - *(measured)* Under the 2025 release, the guard rejects 1-D example 43 (the weighted example with distributed
    forcing) and 2-D examples 2, 10, 13 and 14. The other 57 of the 62 library examples run.
- ✓ **Every input and output block is discretized** – `PIESIM_3PI2Mat_cheb.m`, `PIESIM_Poly2Mat_cheb.m`,
  `PIESIM_PI2Mat_opint_cheb.m` – 12ba9416 (YP, 2026-01-07).
  - The number of input or output blocks is `length(p)`; in 2025 it was `size(p,2)`.
  - `PIESIM_4PI2Mat_cheb` passes a column `zeros(k,1)`. In 2025 only the first of k ≥ 2 blocks was therefore
    discretized; the guard hid this.
- ◇ **The input maps are discretized in full** – `PIESIM_discretize_ops.m` – 12ba9416.
  - Tu and Tw are discretized to N+1 coefficients per state: `Dop.Tucheb_2PDEstate`, `Dop.Twcheb_2PDEstate`.
  - The reconstruction of the primary state adds Tw·w + Tu·u in coefficient space.
- ◇ **Outputs of every block in 2-D** – `PIESIM_fullPI2Mat_cheb_2D.m` – 9c0fea6a/a11c0be4 (YP, 2026-02-10).
  - Every output row block with a nonempty kernel is discretized.
  - 2025 discretized only the first row block, so outputs had to lie in R^n.
- ◇ **Distributed outputs returned in physical space** – `PIESIM_transform_to_solution.m`,
  `PIESIM_transform_to_solution_2D.m`.
  - 4032eedc (YP, 2026-01-07) added them, first as fields `observed_infd`, `regulated_infd`.
  - 4389dc27 (YP, 2026-01-31) moved them into cells; a11c0be4 (YP, 2026-02-10) did the same in 2-D.
  - Outputs of s, s1 or s2 pass through `ifcht`, outputs of (s1, s2) through `fcgltran2d`.
  - No plot routine plots the distributed outputs.

### 3.2 2-D boundary inputs and inhomogeneous boundary conditions

- ✓ **Corner values** – `PIESIM_initial_setup.m` – a11c0be4 (YP, 2026-02-10).
  - The corner values of edge inputs become separate finite-dimensional inputs, placed first.
  - `psize.nw`, `nw0`, `nu` and `nu0` are updated to count them.
  - Each corner value is the spatial part of its parent input at the corner. For sampled inputs only the value row
    is scaled (588e7082, C50).
- ✓ **Spatial derivatives of the inputs** – `PIESIM_initial_setup.m` – bb188068, 2a30cd61 (YP, 2026-01-22).
  - The spatial part of each input is differentiated as the states it enters.
  - For a non-separable input, the whole input is differentiated.
- ◇ **Discretized input data** – `PIESIM_discretize_icf_2D.m`. `coeff.w` has
  nw0 + (N_x+1)·nwx + (N_y+1)·nwy + (N_x+1)(N_y+1)·nw2 rows, one column per disturbance; `coeff.u` likewise.
- ◇ **Library.** 2-D examples 2, 5 and 21–32 use edge inputs (§5).

### 3.3 One Chebyshev order per direction in 2-D

- ✓ **`opts.N = [N_x, N_y]`** – `PIESIM_input_check.m`. A scalar is copied to both directions; a column is
  transposed.
- ◇ **Grids per direction** – `PIESIM_discretize_domain_2D.m` and the 2-D discretization – 9c0fea6a/a11c0be4,
  e61dd1c9 (YP, 2026-02-10).
  - `gridall.x{i}` holds N_x−i+2 nodes and `gridall.y{i}` holds N_y−i+2.
  - Each 2-D state carries its own pair [p_x; p_y].
  - 2025 used one scalar N, and one order max(p_x, p_y) per state in both directions.
  - §10 item 2 records an index exchange in this pair.

### 3.4 Non-separable inputs (2-D only)

- ✓ **The input check splits each input** – `PIESIM_disturbance_check.m` – 1809e268 (YP, 2026-02-13).
  - The temporal part is the product of the factors that contain `st`; the spatial part is the rest.
  - When the input does not factor, `uinput.wsep{k}` (or `usep{k}`) is false and the input stays sym.
- ◇ **A non-separable input is projected afresh** – `PIESIM_int_bdf.m`, `PIESIM_transform_to_solution_2D.m`,
  `PIESIM_discretize_icf_2D.m` – 1809e268. Its spatial profile is projected at every time step and at every
  reconstruction time.
- ✓ **Not in 1-D.** `PIESIM_initial_setup.m` declares every 1-D input separable. A non-separable 1-D input reaches
  `matlabFunction` with `sx` free *(inferred: an error; not run)*.

### 3.5 Sampled input signals

- ✓ **Sampled inputs accepted** – `PIESIM_disturbance_check.m` – ffef0e70 (YP, 2026-01-07).
  - `uinput.w{k}` and `uinput.u{k}` accept a 2 × m double array `[t; value]`.
  - A vector with m > 1 is replaced by zero, with a warning.
  - An m × 2 array is transposed.
- ✓ **Interpolation** – `PIESIM_initial_setup.m` – ffef0e70.
  - A cubic spline (`spline`, `ppval`) interpolates the samples, and `fnder` gives the derivative.
  - The input is zero outside [min t, max t].
  - A constant becomes a constant function, and a sym in `st` a function handle (`matlabFunction`).
- ✓ **Limit:** symbolic integration (`opts.intScheme = 2`) accepts no sampled inputs (588e7082, "Limit left").
- ◇ **Library.** 1-D example 2 drives its two Dirichlet inputs with samples on t = 0:0.01:2, active since 1809e268.
  27 other 1-D examples carry the sampled form as a comment.

### 3.6 Default signals for missing inputs

- ✓ **Missing control inputs** – `PIESIM_disturbance_check.m` – 8465db30 (YP, 2026-01-16). They are zero, or the
  signal `opts.control` (`'constant'`, `'sin'`, `'sinc'`).
- ✓ **Missing disturbances** – 0d3775f0 (YP, 2026-01-09). They are zero, or `opts.dist`.
- ✓ **Scope.** Both rules apply to PDEs in the terms format, DDEs and PIEs. The batch and legacy terms checks do
  not call `PIESIM_disturbance_check`; a missing `uinput.w` (`uinput.u`) still sets nw (nu) to zero there.
- ✓ **2025 behaviour:**
  - `opts.dist` acted for DDEs only, with a default of sin(t).
  - For a PDE in the terms format, a missing `uinput.w` set `PDE.nw` to zero.
  - For a PIE, `w` and `u` defaulted to zero.

### 3.7 PIEs of the container classes

- ✓ **`pie_struct` converted to kernel structs** – `PIESIM.m` – 754482d4 (MMP, 2026-11-04).
  - A `pie_struct` is converted by `pie2piesim` to structs of its polynomial kernels, for PDE, DDE and PIE input.
  - 754482d4 replaced the conversion to opvar objects (`pie2opvar`) of 3df33dcc (DJ, 2026-10-29).
  - PIESIM needs no operator class.
  - The commit message reports kernels identical to `pie2opvar` on the 73 library PIEs, and a total conversion
    time of 3.4 s against 16.7 s.
- ✓ **Sizes from `dim`** – `PIESIM_input_check.m` – 754482d4. Operator sizes are read from the field `dim`, not
  from the opvar `size` overload.

### 3.8 Exact solutions for DDEs

- ✓ **The comparison is no longer disabled** – `PIESIM_input_check.m`. PIETOOLS 2025 set `uinput.ifexact = false`
  for every DDE. HEAD compares when `opts.ifexact` is true and `uinput.exact` has n0 + nx entries; first version
  ffef0e70 (YP, 2026-01-07).

---

## 4. Changed interfaces

### 4.1 Calling PIESIM

| | PIETOOLS 2025 | HEAD | Commit |
|---|---|---|---|
| Arguments | `(structure, opts, uinput, ndiff)`; for a PIE, `ndiff` is required (error otherwise) | `(structure, opts, uinput)`; a fourth argument is ignored *(measured, PDE input)* | a8d9e617 (YP, 2026-02-22) removed `opts.piesize` |
| Outputs | `[solution, grid, time]`; `time` never assigned | `[solution, grid]` | cd6ca97f (YP, 2026-01-20) |
| Orders of differentiability of a PIE | from `ndiff` | from the last column of `PIE.x_tab`; without `x_tab`, all nx states have order 0 | a8d9e617 |
| Accepted structures | PDE (struct, `pde_struct`, `sys`), DDE, PIE (struct or `pie_struct` with opvar operators) | also `pie_struct` with copvar operators | 754482d4 (MMP, 2026-11-04) |

✓ (all rows).

### 4.2 Options `opts`

- ✓ **`opts.ifexact`** (default false) replaces `uinput.ifexact` – `PIESIM_options_check.m` – ffef0e70 (YP,
  2026-01-07).
- ✓ **`opts.control`** is new; **`opts.dist`** now acts for PDEs in the terms format and for PIEs as well as
  DDEs (§3.6).
- ✓ **`opts.N`**:
  - scalar in 1-D; for a vector, the first entry, with a warning;
  - 1 × 2 in 2-D; a scalar is copied to both directions.
- ✓ **Final time below the time step.** tf < dt with tf ≠ 0 resets tf to 0, with a warning (1809e268, YP,
  2026-02-13).
- ✓ **Unchanged defaults:**
  - N 8, tf 1, intScheme 1, Norder 2, dt 0.01, plot `'no'`, ploteig `'no'`;
  - an intScheme outside {1, 2} or an Norder outside {1, …, 4} is reset.
- ✓ **Help text.** The text of `PIESIM.m` now names two time-integration schemes, BDF and analytical integration.
  The 2025 text named three, adding Gauss integration, although the 2025 options check already accepted only
  intScheme 1 and 2.

### 4.3 Inputs `uinput`

- ✓ **`ic`** – one list: ODE states first, then PDE states – 98d89c7c (YP, 2026-02-18).
  - PIETOOLS 2025 read `ic.ODE` and `ic.PDE`, or the combined list `ic.x`, whose layout the new list keeps.
  - The order inside the list is given in §4.5.
- ✓ **Defaults for missing initial conditions:**
  - HEAD: zero, with a warning.
  - PIETOOLS 2025, PDE: sin(π sx); in 2-D sin(π sx), sin(π sy) and sin(π sx) sin(π sy).
  - PIETOOLS 2025, DDE and PIE: 1 for ODE and history states.
- ✓ **Wrong number of entries:**
  - Fewer entries than states: the rest are zero.
  - More: the extras are dropped, with a warning.
  - In 2025 (PDE terms), more entries set all PDE initial conditions to zero.
  - A non-constant ODE entry becomes zero with a warning (2025: an error).
- ✓ **`w`, `u` are cells** – ffef0e70, 6bc9786d (YP, 2026-01-16).
  - A row array (sym or double) is converted with `num2cell`.
  - An entry that is neither double nor sym becomes zero, with a warning.
  - 2025 accepted for `u` only a double or a sym in `st` (error otherwise).
- ✓ **More inputs than declared.**
  - HEAD, terms format, DDE and PIE: the extras are ignored.
  - PIETOOLS 2025, terms format: `nw = 0`, which dropped every disturbance.
  - Batch format: `nw = 0`, in both versions.
  - Legacy terms format: no check, in either version.
- ✓ **Control inputs reordered** with the disturbances by differentiability (PDE in the terms format;
  `uinput.u_order`, `uinput.w_order`) – ffef0e70.
- ✓ **`weight`** alone switches on the weighted formulation; `weighted` is removed (§4.6).
- ✓ **`exact`** – the form is unchanged; the count is n0 + the number of PDE states. In the 2025 batch format the
  count excluded ODE states.
- ✓ **Recognizing the `uinput` argument** – `PIESIM_options_check.m`. The argument is recognized by the field
  `ic`, `w` or `exact`; 2025 also accepted `ifexact`. A `uinput` that holds only `u` or only `weight` is not
  recognized (§10).
- ✓ **Fields PIESIM adds:** `wspace`, `uspace`, `wsep`, `usep`, `w_order`, `u_order`, `wdot`, `udot` (function
  handles), `a`, `b` (1-D) and `dom` (2-D).

### 4.4 Outputs `solution` and `grid`

✓ The `PIESIM.m` help and the measured 1-D run confirm the field names. ◇ gives the array sizes.

| Quantity | PIETOOLS 2025 | HEAD |
|---|---|---|
| final time | `tf` | `tf` |
| ODE states at tf | `final.ode` | `final.primary{1}` (n0 entries) |
| PDE states at tf, 1-D | `final.pde`, (N+1) × ns | `final.primary{2}`, (N+1) × nx |
| PDE states at tf, 2-D | `final.pde{1}`, (N+1) × (nx+ny), s1 columns first; `final.pde{2}`, (N+1) × (N+1) × n2 | `primary{2}` (N_x+1) × nx; `primary{3}` (N_y+1) × ny; `primary{4}` (N_x+1) × (N_y+1) × n2 |
| outputs at tf | `final.observed`, `final.regulated` (finite-dimensional only) | `final.observed{1..4}`, `final.regulated{1..4}`: `{1}` finite-dimensional, `{2}` of s1, `{3}` of s2, `{4}` of (s1, s2); in 1-D `{1}`, `{2}` |
| histories (BDF, tf ≠ 0) | `timedep.dtime`, `timedep.ode`, `timedep.pde`, `timedep.observed`, `timedep.regulated` | `timedep.dtime`, `timedep.primary{...}`, `timedep.observed{...}`, `timedep.regulated{...}`; time index last |
| `grid`, 1-D | struct: `phys`, `comp` ((N+1) × 1 physical and [−1, 1] nodes) | (N+1) × 1 array of physical nodes *(measured: 9 × 1 double for N = 8)* |
| `grid`, 2-D | struct: `phys` ((N+1) × 2, columns x, y), `comp` | 2 × 1 cell {x nodes (N_x+1) × 1; y nodes (N_y+1) × 1} |

The `primary` fields appeared in 98d89c7c (YP, 2026-02-18); the output cells in 4389dc27 (1-D) and a11c0be4
(2-D); the new `grid` in d9747b14 (YP, 2026-02-13). ◇

### 4.5 Order of the initial conditions

- ✓ **PDE.** One entry per scalar state component, in the order of declaration (`PDE.x_tab`). PIESIM reorders them
  by differentiability and prints "Initial conditions have been reordered…" – `PIESIM_input_check.m`.
- ✓ **PIE (and closed loops).** One entry per state component in the order of the kinds of space: R, then
  L2[s1], L2[s2], L2[s1, s2] – the stacking of `pie2piesim`.
- ✓ **DDE.** The ODE states, then the history states.
- ✓ **Where this is documented.** The commit messages of 39cd8398 and 393d15ee (MMP, 2026-11-05) give the rule;
  `PIETOOLS_PDE.m` Step 4 follows it (§9.1).

### 4.6 Weighted (cylindrical) formulation – `PIESIM.m`

- ✓ **Switch.** `uinput.weight = k` switches it on – 52c68041 (YP, 2026-01-07). PIETOOLS 2025 required
  `uinput.weighted = true` as well.
- ✓ **Weighted operators.** HEAD multiplies T, Tu and Tw by s^k: the left side of
  T ẋ + Tw ẇ + Tu u̇ = A x + B1 w + B2 u. PIETOOLS 2025 multiplied T, Tw and B2 (§6.1, item 14).
- ✓ **Unweighted maps.** They are kept in `PIE.misc.Tmap`, `Tumap`, `Twmap`; 2025 used `PIE.misc.T0`, `Tu`, `Tw`.
- ✓ **ODE states.** "The weight requires a PIE without ODE states." is an error (754482d4).
- ✓ **2-D.** The weight is ignored, with a warning – fc1c3123 (YP, 2026-01-16).
- ✓ **Implementation:**
  - ffef0e70 (YP, 2026-01-07) added `weightPIE.m` with opvar products.
  - 754482d4 (MMP, 2026-11-04) multiplies the kernels Q2, R0, R1 and R2 instead.
  - 78641839 (MMP, 2026-11-20) moved it into `PIESIM.m` as a local function.

### 4.7 Legacy batch and terms formats – `PIESIM_input_check.m`

- ✓ **Batch format.** PIESIM reads the converter field names `nz`, `ny` – fc709fbc (YP, 2026-02-23).
  - PIETOOLS 2025 read its own names `nro` and `noo`, and overwrote the converter fields `nx`, `ny`, `nz` with
    `no`, `noo`, `nro`.
  - The number of ODE states is `no`, else `nx`, else the count the converter takes from `A`, `E`, `Bx`, …
    (336b5fdc, MMP, 2026-11-24). Different `no` and `nx` are an error.
- ✓ **Legacy terms format.** PIESIM reads `n.nx`, `n.nz`, `n.ny` (2025: `n.no`, `n.noo`, `n.nro`) – fc709fbc.
  Control inputs are now checked: a cell, missing ones zero.
- ✓ **Both formats.** `w` and `u` are cells (§4.3). The exact-solution count includes the ODE states.

### 4.8 Internal interfaces (for developers)

**Renamed `psize` fields** – a8d9e617 (YP, 2026-02-22) ✓:

| PIETOOLS 2025 | HEAD |
|---|---|
| `no` | `n0` |
| `nro` | `nr0` |
| `noo` | `no0` |

**New `psize` fields** ✓:

- `nw0`, `nwx`, `nwy`, `nw2`, and the same four for `nu`: inputs by domain;
- `nrx`, `nry`, `nr2` and `nox`, `noy`, `no2`: distributed outputs by domain. `v5.0` has no count of distributed
  outputs; intermediate 2026 versions named them `nrox`, `noox`.
- `x_tab`.

**`psize.n` in 2-D** ✓ is the matrix of counts by order in x and y. PIETOOLS 2025 collapsed it to a vector by
max(p_x, p_y). The collapse was removed in a11c0be4 (YP, 2026-02-10).

**Renamed `Dop` fields** – 12ba9416, 9caa15f5, 2081c49e (YP, 2026-01) ◇:

| PIETOOLS 2025 | HEAD |
|---|---|
| `Mcheb_inv` | `Tcheb_inv` |
| `Mcheb_nonsquare` | `Tcheb_2PDEstate` |
| `Tucheb_nonsquare` | `Tucheb_2PDEstate` |
| `Twcheb_nonsquare` | `Twcheb_2PDEstate` |
| `Mcheb0_nonsquare` | `Tchebmap_2PDEstate` |
| `Tucheb0` | `Tuchebmap_2PDEstate` (N+1 rows per state, was N−p+1) |
| `Twcheb0` | `Twchebmap_2PDEstate` (N+1 rows per state, was N−p+1) |

**Output `A_nonsquare` → `A_2PDEstate`** ◇ in `PIESIM_3PI2Mat_cheb`, `PIESIM_4PI2Mat_cheb`,
`PIESIM_Poly2Mat_cheb`, `PIESIM_9PI2Mat_cheb_2D`, `PIESIM_Poly2Mat_cheb_2D` and `PIESIM_fullPI2Mat_cheb_2D`.

**Signatures:**

- ✓ `PIESIM_input_check` returns `[structure, uinput, opts, psize]` (adds `opts`).
- ✓ `PIESIM_initial_setup(uinput, psize, PIE, type)` returns `[uinput, psize]`.
- ✓ `PIESIM_disturbance_check(structure, uinput, psize)` is new.
- ◇ `PIESIM_discretize_all` and `_2D` return `[Dop, coeff, gridall]`.
- ◇ `PIESIM_discretize_domain` and `_2D` return `gridall` only.
- ◇ `PIESIM_time_integrate` and `PIESIM_int_bdf` take `(psize, opts, uinput, coeff, gridall, Dop)`.
- ◇ `PIESIM_transform_to_solution(psize, PIE, Dop, uinput, solcoeff, opts)` drops `grid`.
- ◇ `PIESIM_transform_to_solution_2D` takes `gridall`.
- ◇ `PIESIM_integral_projection1D(N, Rcheb, lim)` returns the square matrix.
- ◇ `PIESIM_fullPI2Mat_cheb_2D`: flags 1 and 2 swap meaning; 1 is now states to outputs.
- ◇ `PIESIM_NonPoly2Mat_cheb`: its fourth input is renamed `grid`.
- ✓ `transl_mod` accepts a struct of kernels.

---

## 5. Example libraries and `solver_PIESIM.m`

The library signatures are unchanged in both versions: `[PDE, uinput] = examples_pde_library_PIESIM_1D(example)`,
and the same for `_2D`. No example of either version sets `uinput.u`. ◇ unless marked ✓.

### 5.1 1-D library: 43 cases → 41 (✓ counts)

| PIETOOLS 2025 | HEAD |
|---|---|
| 1–38 | 1–38 |
| 39, 40 | removed |
| 41, 42, 43 | 39, 40, 41 |

- **Removed** – 5d4fed88 (YP, 2026-01-07) – 2025 examples 39 and 40: the substitution (r = s²) forms of
  axisymmetric diffusion and diffusion–reaction. Both PDEs remain in the weighted form as HEAD examples 39 and 40.
- **Example 1** – 5d4fed88 – The domain changed from [−1, 1] to [0.2, 0.9]. The PDE and the exact solution are
  unchanged, so the Dirichlet inputs are now nonzero.
- **Example 2** – 1809e268 – The Dirichlet inputs are now 2 × 201 sample arrays with the same values.
- **Example 35** – 0d0c657b (YP, 2026-02-23) – The PDE initial condition changed from 0 to x², which violates the
  boundary condition u(1) = 0 *(inferred; not run)*.
- **Examples 39–41 (2025 41–43)** – 5d4fed88 – `uinput.weighted` removed.
- **Examples 3–34 and 36–38** – only the `uinput.ic` and `uinput.w` syntax changed.

### 5.2 2-D library: 19 cases → 32 (✓ counts)

| PIETOOLS 2025 | HEAD |
|---|---|
| 1 | 1 |
| 2 | 5 (changed) |
| 3, 4 | 3, 4 |
| 5–19 | 6–20 |
| – | 2, 21–32 (new) |

**New examples** – a11c0be4 to 98d89c7c (YP, 2026-02-10 to 02-18). Each gives an exact solution.

| HEAD | System | Inputs |
|---|---|---|
| 2 | heat equation | Dirichlet inputs on four edges |
| 21 | heat equation | Dirichlet input on one edge |
| 22 | heat equation | Neumann input on one edge |
| 23 | reaction–diffusion | Dirichlet and Neumann inputs |
| 24 | heat equation | four Dirichlet inputs and one distributed input |
| 25 | wave equation | Neumann inputs |
| 26, 27 | transport | inflow data |
| 28 | two transport equations of a vortex velocity | sensed output |
| 29–32 | scalar transport by four velocity fields | inflow data |

In 26–32 the inflow data are restrictions of the exact solution and do not separate into a function of t times a
function of space *(inferred: they use non-separable inputs)*.

**Changed examples:**

- **Example 5 (2025 2)** – The domain changed from [0, 1]² to [0.2, 1.1] × [0.1, 0.9]. The homogeneous Dirichlet
  conditions became two Dirichlet and two Neumann inputs, so the inputs go from 1 to 5.
- **Example 7 (2025 6)** – `lam` changed from 19 to 0; the exact solution still holds.
- **Example 20 (2025 19)** – 7cbf41b8 (YP, 2026-02-15) – The declaration order of the states changed to match the
  order of `uinput.ic` and `uinput.exact` (§6.1).

### 5.3 `solver_PIESIM.m` (✓)

| Setting | PIETOOLS 2025 | HEAD | Commit |
|---|---|---|---|
| `dim` | 1; any other value ran the 2-D branch | 1; error unless 1 or 2 | 94c348d5 (YP, 2026-02-23) |
| `example` | 1 | 41 (◇: tokamak flux, weight 2) | a8d9e617 (YP, 2026-02-22) |
| accepted range 1-D / 2-D | 1–38 / 1–19 | 1–41 / 1–32 | b1989f50 (YP, 2026-01-07); 9c0fea6a/a11c0be4 |
| `opts.tf` | 1.6 | 0.1 | 9c0fea6a/a11c0be4 |
| `opts.dt` | 0.02 | 1e-3 | 1809e268 |
| `plot`, `ploteig`, `N`, `intScheme`, `Norder` | `'yes'`, `'yes'`, 16, 1, 2 | unchanged | – |

- **Order of the steps.** The options, including `opts.ifexact`, are now set before the library call – b1989f50.
- **PIE call.** A PIE is simulated by `PIESIM(PIE, opts, uinput)`; 2025 called
  `PIESIM(PIE, opts, uinput, PDE.n.n_pde)` – a8d9e617.
- **PDE call.** A PDE returns `[solution, grid]` (2025: `solution` only).

---

## 6. Bug fixes

### 6.1 Defects of PIETOOLS 2025, fixed at HEAD

Each entry gives the file, what was wrong and what the code does now.

1. ✓ **`solver_PIESIM.m`** – b1989f50 (YP, 2026-01-07).
   - Wrong: the 1-D range check accepted 1–38 against 43 library cases, so a request for example 39–43 silently
     ran example 1.
   - Now: the ranges equal the case counts.
2. ✓ **`solver_PIESIM.m`** – 94c348d5 (YP, 2026-02-23).
   - Wrong: any `dim` other than 1 ran the 2-D branch.
   - Now: an error.
3. ✓ **`PIESIM_PI_discretize.m`** (2025: `PIESIM_PIop_discretize.m`) – 588e7082 (MMP, 2026-11-21; C48).
   - Wrong: a kernel in one variable was taken as a function of s if the variable name had at most 2 characters
     (`length(var)<=2`), else as a function of the dummy variable. A kernel in a longer name such as `eta` or
     `theta` was therefore sampled along the wrong variable.
   - Now: the test is the suffix `'_dum'`.
4. ✓ **`fcgltran2d.m`, `fcgltran2dperm.m`** – 9c0fea6a (YP, 2026-02-10).
   - Wrong: the spectral-to-nodal transform of N × M data kept `F(1:N,:)` after the second transform.
   - Now: `F(1:M,:)`.
   - In 2025 the defect was latent: the only caller passed square data.
5. ✓ **`rescalePIE_2D.m`** – eec2cbc7 (YP, 2026-05-22).
   - Wrong: `nargin<3` replaced any given domain by [−1, 1]².
   - Now: `nargin<2`.
   - In 2025 the defect was latent: the only caller passes that default.
6. ✓ **`PIESIM_3PI2Mat_cheb.m`, `PIESIM_Poly2Mat_cheb.m`, `PIESIM_PI2Mat_opint_cheb.m`** – 12ba9416 (YP,
   2026-01-07).
   - Wrong: the block count `size(p,2)` of a column `p` discretized only the first of k ≥ 2 input or output blocks
     (§3.1).
   - Now: `length(p)`.
7. ✓ *(measured)* **2-D line-integral operators** – 9c0fea6a/a11c0be4 (YP, 2026-02-10). 2025
   `PIESIM_9PI2Mat_cheb_opint_discretize_line.m`, now `PIESIM_9PI_opint_line_discretize_2D.m` +
   `PIESIM_Mat_Truncate.m`.
   - Test: kernel 1, N = 6, p ∈ {0, 2}, against exact Chebyshev integration matrices.
   - Wrong in 2025: the matrix that rebuilds the primary state (`A_nonsquare`) is off by 3.62 in ∞-norm for every
     x-line integral and by 1.58 for every y-line integral when the column state has p = 2. The PIE matrix (`A`)
     is off by 1.58–1.69 for y-line integrals when the row and column orders differ.
   - Now: HEAD agrees to 3e-16 in all 16 line-integral cases. The area integrals agree to 1e-15 in both versions.
   - No commit message mentions the fix.
   - Effect on full simulations: not established.
     - *(measured)* On 2-D examples 1, 3 and 4, whose PDEs are the same in both libraries, the errors at
       tf = 0.1 (N = 8, dt = 1e-3) are equal in 2025 and HEAD to four digits: 2.078e-3, 6.968e-7 and 1.045e-3.
     - These three heat equations have no line-integral term with a nonzero kernel *(inferred)*.
8. ◇ **`PIESIM_Poly2Mat_cheb_2D.m`** – 1bb86734 (YP, 2026-01-25), 9c0fea6a.
   - Wrong: 2025 copied the coefficients with stride N−p+1 instead of N+1, which misplaces them for p > 0.
9. ◇ **`PIESIM_discretize_icf_2D.m`** – 9c0fea6a.
   - Wrong: the control-input loops ran over `nwy`, `nw2`, and the row count was `(N+1)^2^nu2`.
   - Now: `nuy`, `nu2` and `prod(N+1)*nu2`.
10. ◇ **`PIESIM_9PI2Mat_cheb_2D.m`, `PIESIM_1Dto2D2Mat_cheb_2D.m`, `PIESIM_2Dto1D2Mat_cheb_2D.m`** – 588e7082
    (C59).
    - Wrong: the sums read an unassigned term for an empty kernel, as in the 2025 predecessors.
    - Now: they start at zero.
11. ✓ **`PIESIM_transform_to_solution.m`** – 4032eedc (YP, 2026-01-07).
    - Wrong: in the 2025 time loop, the control term was filled by `for b=1:length(bc)` with
      `bcu_input(…,n)=bc(n)`, where `n` was left over from an earlier loop.
    - Effect: with a constant `Tu.Q2`, the time-dependent solution of every PDE state but the last kept the
      contribution of u(tf) at all times *(read; not run)*.
    - Now: the rewrite adds the input terms in coefficient space.
12. ✓ **`PIESIM_transform_to_solution.m`** – 588e7082 (C57).
    - Wrong: the diverged branch set the misspelled field `solution.timepde.pde = []`.
    - Now: `timedep.primary{2} = []`.
13. ✓ **`PIESIM_plot_solution.m`** – 98d89c7c (YP, 2026-02-18).
    - Wrong: with BDF and tf = 0, the evolution plots read the absent `solution.timedep` when ODE states or outputs
      existed and `opts.plot = 'yes'` *(read; not run)*.
    - Now: the flags are false at tf = 0.
14. ✓ **`PIESIM.m`, weighted formulation** – 52c68041 / ffef0e70 (YP, 2026-01-07).
    - Wrong: 2025 multiplied B2, a right-hand-side operator, by s^k, and left Tu unweighted.
    - Now: Tu is weighted and B2 is not.
    - No 2025 weighted example (1-D 41–43) has a control input, so the library is unaffected *(inferred from the
      2025 example code)*.
15. ◇ **`PIESIM_transform_to_solution.m`, weighted formulation with disturbances** – e89b6db6 on master and
    fb7f1209 on `PIETOOLS-2025` (VJ, 2025-12-29; the same change, ✓); superseded by 4032eedc.
    - Wrong: the reconstruction combined the unweighted state map with the weighted `PIE.Tw`.
    - The only 2025 weighted example with a disturbance, 1-D 43, stopped at the guard anyway *(measured)*.
16. ✓ **`PIESIM_plot_solution_2D.m`** – 16ed1258 (YP, 2026-01-07), 1fcbc25b (YP, 2026-02-03).
    - Wrong: the titles of the final states of s1 or of s2 read `solution.timedep.dtime(end)`, which is absent
      for `intScheme = 2` *(read; not run)*.
    - Now: they read `solution.tf`.
17. ✓ **`PIESIM_int_symbolic.m`** – 588e7082 (C52).
    - Wrong: 2025 returned no `solcoeff.w`, `solcoeff.u`. The 2025 transforms read them: in 2-D for any
      disturbance or control input, in 1-D for D-terms of the outputs.
    - Effect: symbolic integration stopped in those cases *(inferred; not run)*.
    - Now: both fields are returned.
18. ✓ **`PIESIM_discretize_icf.m`** – 85cc5a64 (MMP, 2026-11-05).
    - Wrong: the non-polynomial forcing `B1_nonpol` was formed even when the batch or legacy terms check had set
      nw = 0 (no `uinput.w`), so the sum with the 0 × 0 `B1cheb` failed.
    - The same code paths exist in 2025 *(read; 2025 not run)*.
    - Now: `B1_nonpol = []` when nw = 0.
19. ✓ **`PIESIM_input_check.m`, legacy terms format** – ffef0e70 (YP, 2026-01-07).
    - Wrong: 2025 padded missing disturbances from index `size(uinput.w,2)`, not `+1`, which overwrote the last
      given disturbance with 0.
    - Now: the index starts after the last given entry; see §10 item 6 for the assignment form.
20. ✓ **`PIESIM_input_check.m`, batch format** – a8d9e617, fc709fbc (YP, 2026-02); 336b5fdc (MMP, 2026-11-24).
    - Wrong: 2025 overwrote the converter fields `nx`, `ny`, `nz` with its own `no`, `noo`, `nro`. A batch PDE that
      declared `nx`, `ny` or `nz` but not the PIESIM names had them reset to 0 *(effect inferred; not run)*.
    - Now: §4.7.
21. ◇ **`examples_pde_library_PIESIM_2D.m`, example 20 (2025 19)** – 7cbf41b8 (YP, 2026-02-15), 98d89c7c.
    - Wrong: 2025 paired s2-dependent initial data with s1-dependent states *(inferred; not run)*.
    - Now: the states are declared in the order of the data.

### 6.2 Defects introduced after the release and fixed before HEAD (no net effect against PIETOOLS 2025)

**0cfe0f24 (MMP, 2026-11-04)** ✓

- DDE extra initial conditions read the undefined `ns`.
- `uinput.u{1:nu}=0` failed for nu > 1; now `deal`.

**588e7082 (MMP, 2026-11-21)** ✓

| Item | File | Defect |
|---|---|---|
| C49 | `PIESIM_input_check.m` | `nux` of a PIE tested `w_tab` |
| C50 | `PIESIM_initial_setup.m` | 2-D corner values of sampled inputs scaled the time row |
| C51 | `PIESIM_discretize_icf_2D.m` | `nu` unset; the line dates from 2025 but became reachable once `PIESIM_disturbance_check` set `uinput.uspace` |
| C52 | `PIESIM_int_symbolic.m` | read `psize.no`; called the input handles without t |
| C53(b) | `PIESIM_input_check.m` | 2-D default initial condition indexed the unset `n` |
| C55 | `PIESIM_time_integrate.m` | the BDF2 fallback passed `Dop` for `gridall` |
| C56 | `PIESIM_input_check.m` | exact-solution counts: DDE `ns`; legacy terms vector `psize.n` |
| C57(a) | `PIESIM_transform_to_solution.m` | read `ns` (renamed `nx`) |
| C61 | `PIESIM_disturbance_check.m` | an assignment to `nargin` |
| C14 | `PIETOOLS_PDE.m` | Step 4b indexed the 2-D solution cells |

**Other fixes:**

- ✓ 8e48c8ca (MMP, 2026-11-22):
  - `PIESIM_Poly2Mat_cheb_2D.m` kept Chebyshev orders above N for kernels of degree ≥ N (since 02-10; error 0.25
    on s1²s2² with N = [3 3]).
  - The final-time warning reads "does not match" again; a rename had made it "n0t".
- ✓ 336b5fdc (MMP, 2026-11-24): after a8d9e617, PIESIM read only `no` and the converter only `nx`; 1-D library
  example 32 failed.
- ✓ 4e605ca6, 393d15ee, 39cd8398 (MMP, 2026-11-05): `PIETOOLS_PDE.m` Step 4 after the copvar PIE and the
  single-list `ic` (§9.1).
- ◇ cef7dd2a (YP, 2026-02-17), 587b1a11, 53ff89d6 (YP, 2026-02-15), 98d89c7c: index fixes in the new 2-D
  routines.

**History only (absent at both ends; relevant to bisecting)** ◇:

- Conflict markers were committed in 9c0fea6a and six further commits of 2026-02-10, and resolved in a11c0be4 the
  same day.
- Merge 841f8b4d duplicated a block; 285153a7 removed it.
- Merge 2c353242 left conflict markers; c07b6284 and 48aa39c6 removed them.
- A duplicate `case 25` existed from 1809e268 to 332627e7.
- 1-D example 31 mixed `w{k}` and `w(k)` from 5d4fed88 to 9a21964e.

---

## 7. Removed, moved and renamed files

- ✓ **`PIESIM/README.m`** – deleted in a11c0be4 (YP, 2026-02-10). It described running `solver_PIESIM.m`, the
  two libraries and how to add an example. No file in `PIETOOLS/PIESIM/` replaces it.
- ✓ **`PIESIM_Setup/PIESIM_disturbance_check.m`** – new in ffef0e70 (YP, 2026-01-07). It checks the inputs and
  splits them into temporal and spatial parts; the code moved here from `PIESIM_input_check.m`.
- ◇ **1-D discretization (series 9c0fea6a–a11c0be4).** New routines return the full (N+1) × (N+1) matrices, and
  the callers truncate.

  | PIETOOLS 2025 | HEAD | Signature |
  |---|---|---|
  | `PIESIM_PIop_discretize.m` | `PIESIM_PI_discretize.m` | unchanged until C48 |
  | `PIESIM_PI2Mat_cheb_opmult_discretize.m` | `PIESIM_3PI_opmult_discretize.m` | `[A, A_nonsquare] = f(N, rsize, Rop, p)` → `A = f(N, Rop)` |
  | `PIESIM_3PI2Mat_cheb_opint_discretize.m` | `PIESIM_3PI_opint_discretize.m` (git R059) | `A = f(N, R1, R2, p)` → `A = f(N, R1, R2)` |
  | `PIESIM_PI2Mat_cheb_opint_discretize.m` | `PIESIM_PI2Mat_opint_cheb.m` (git R050) | unchanged |

- ◇ **2-D discretization: 9 files deleted, 10 added** (9c0fea6a added, a11c0be4 deleted; YP, 2026-02-10).

  | PIETOOLS 2025 | HEAD | Terms |
  |---|---|---|
  | `PIESIM_PI2Mat_cheb_opmult_discretize_2D` | `PIESIM_9PI_opmult_discretize_2D` | R00 of R22 |
  | `PIESIM_9PI2Mat_cheb_opint_discretize_line` | `PIESIM_9PI_opint_line_discretize_2D` | R10, R20, R01, R02 |
  | `PIESIM_9PI2Mat_cheb_opint_discretize_area` | `PIESIM_9PI_opint_area_discretize_2D` | R11, R21, R12, R22 |
  | `PIESIM_PI2Mat_cheb_opint_discretize_1to1_line` | `PIESIM_1Dto1D2Mat_cheb_2D` | Rxy, Ryx |
  | `PIESIM_PI2Mat_cheb_opint_discretize_2to0` | `PIESIM_2Dto0D2Mat_cheb_2D` | R02 |
  | `PIESIM_1Dto2D2Mat_cheb` | `PIESIM_1Dto2D2Mat_cheb_2D` | R2x, R2y |
  | `PIESIM_PI2Mat_cheb_opmixed_discretize_1to2` (helper) | `PIESIM_3PI_op_discretize_2D` | helper of R2x, R2y |
  | `PIESIM_2Dto1D2Mat_cheb` | `PIESIM_2Dto1D2Mat_cheb_2D` | Rx2, Ry2 |
  | `PIESIM_PI2Mat_cheb_opmixed_discretize_2to1` (helper) | `PIESIM_3PI_op_line_int_discretize_2D` | helper of Rx2, Ry2 |
  | – | `PIESIM_Mat_Truncate` (new) | keeps orders k_x ≤ N_x−p_x, k_y ≤ N_y−p_y, by rows or by columns |

  No code outside the folder names the deleted routines, in either version.
- ✓ **`pie2piesim.m`** – added in `PIESIM_Setup/` (754482d4, MMP, 2026-11-04), moved to
  `converters/operator_converters/` (ea1a1e9d, MMP, 2026-11-04). It has two callers: PIESIM and the executive
  witness `pie_witness_sop`.
- ✓ **`PIESIM_Setup/weightPIE.m`** – added in ffef0e70 (YP, 2026-01-07), folded into `PIESIM.m` as a local function
  in 78641839 (MMP, 2026-11-20).
- ✓ **`Third_Party_Supporting_Files/clencurt.m`** – added in 9c0fea6a (YP, 2026-02-10). It has no caller and was
  moved to `cleaning/private/dead_code/` in 78641839.
- ✓ **Added and removed inside the period (no net change):**
  - a copy of PIESIM at the repository root (`PIESIM/`, including `Store/solver_PIESIM_new.m`), removed in
    a11c0be4;
  - `PIETOOLS/PIESIM/Store/` (nine plot files and `solver_PIESIM_new.m`);
  - `PIETOOLS/PIESIM/Plots/Stability_0.001.pdf`;
  - `PIETOOLS/PIESIM/PIESIM.m`;
  - `Postprocessing/PIESIM.m`, `Postprocessing/file.m` and `Postprocessing/myfile.m`, and a file named
    `Postprocessing`.

---

## 8. Internal refactors (no user-visible effect)

- ✓ **Initial conditions in one place** – `PIESIM_input_check.m`.
  - Each branch (terms, batch, legacy terms, DDE, PIE) applies the same rules to the single list.
  - The disturbance reordering moved to `PIESIM_disturbance_check.m`.
  - The 2025 `psize.nw = max(psize.nw, length(uinput.w))` was removed.
- ✓ **Sizes from `dim`** (754482d4) and **inputs as function handles of t** (ffef0e70).
  - `PIESIM_int_bdf` calls the handles at each step; 2025 called `subs` on sym arrays.
  - A speed-up is *(inferred; not measured)*.
- ◇ **1-D operator blocks.**
  - `PIESIM_3PI2Mat_cheb` cuts each block from the (N+1) × (N+1) matrices; the entries equal the 2025 ones.
  - `PIESIM_Poly2Mat_cheb` and `PIESIM_NonPoly2Mat_cheb` use a local 2-D array.
  - `p = repelem(0:length(psize.n)-1, psize.n)` replaces cumsum loops.
- ◇ **1-D domain fields.** `rescalePIE.m`, `rescalePIE_2D.m` and `transl_2D.m` set `PIE.dom = I` and `T.I = I`
  (2026-04-07) and dropped both again (2026-05-02): no net change. `transl_mod` no longer sets `T.I = I`
  (8d717205, YP, 2026-05-02).
- ◇ **2-D blocks.**
  - The 2-D routines build untruncated blocks and truncate columns by `pcol` (to `A_2PDEstate`), then rows by
    `prow` (to `A`).
  - Degree arrays come from `repelem` and `meshgrid`.
  - `PIESIM_NonPoly2Mat_cheb_2D`: the function line was corrected from `PIESIM_NonPOLy2Mat_cheb_2D`.
- ✓ **Comment passes.** The comment-only commits 98790f2e (MMP, 2026-11-20) and 9b7b3121 (MMP, 2026-11-21)
  revised the help and comments of every file. For files of the 2025 release, the developer notes since 2025 are
  condensed into one note, "Changes since PIETOOLS 2025".

  These files changed in comments only: `transl_1D.m`, `transl_3PI.m`, `vec_order2elem_order.m`,
  `fcgltran4d.m` and `PIESIM_stability_check.m`. `transl_2D.m` has no net code change against 2025 (◇).

---

## 9. Files outside PIESIM

### 9.1 Callers

**`PIETOOLS_PDE.m`, Step 4 (✓)**

- **98d89c7c (YP, 2026-02-18)**
  - `uinput.ic` is one vector.
  - `PIESIM(PIE, opts, uinput)` is called without `ndiff`.
  - Step 4b plots `solution.timedep.primary` against `grid`.
- **4e605ca6 (MMP, 2026-11-05)**
  - The initial conditions are sized from `PIE.space.x` (`dims`, `depmat`).
  - Before, they were sized from opvar fields, which a copvar PIE lacks.
- **393d15ee (MMP, 2026-11-05)**
  - In an estimator closed loop, the zero initial estimate follows each kind of space.
  - Before, the estimate was appended to `ic.ODE` and `ic.PDE`.
- **39cd8398 (MMP, 2026-11-05)**
  - For `PIESIM(PDE, ...)`, the entries are laid out in `PDE.x_tab` order.
  - Before, 2-D examples 19 and 20 stopped.
- **588e7082 (C14, C31)**
  - The 2-D Step 4b reads `primary([2,4])` and the middle node of `grid{2}`.
  - The description of the script was corrected.

**`PIETOOLS_DDE.m` (✓)** – 98d89c7c

- `uinput.ic = [5,5,5]` replaces `uinput.ic.ODE`.
- The description of the solution fields was shortened.

**Demos (✓)** – `DEMO1_stability_and_simulation.m`, `DEMO5_Hinf_optimal_estimator.m`,
`DEMO6_Hinf_optimal_control.m`, `DEMO7_observer_based_control.m`, `DEMO9_L2_gain_analysis.m`.

- `uinput.ic` is one list, and there is no `ndiff`.
- The demos read `solution.timedep.primary{...}` and `regulated{1}`.
- DEMO9 reads the 2-D state from `primary{4}`.

**`DEMO13_Hinf_OFcontrol.m` (✓)** – new: 7764389f, DB, 2026-11-18.

- It calls `PIESIM(PIEcl, opts_sim, uinput)`.
- It sets `uinput.ifexact = false`, a field PIESIM no longer reads (no effect: the default is false).

**`snippets_from_manual/PIETOOLS_Code_Illustrations_Ch6_PIESIM.m` (✓)**

- New section 6.4.2: the radial heat equation, 1-D example 39, compared with its exact solution.
- The 2-D example moved from library 9 to 10 (renumbering).
- The DDE block sets `uinput.ic = [1,1]`. The 2025 block set `uinput.x = [0,0]`, a field 2025 PIESIM did not
  read, so 2025 ran with its default initial conditions 1 *(inferred: the same values)*.
- The PIE block calls `lpiscript_sop` and no `ndiff`.
- A semicolon added in 8e48c8ca stops the snippet from printing an axes object.

**Other snippets (✓)**

- `snippets_from_manual/PIETOOLS_Code_Illustrations_Ch2_Introduction.m`: one-list `ic`, no `ndiff`, `grid` used
  directly.
- `snippets_from_manual/PIETOOLS_Code_Illustrations_Ch11_Demos.m`: `grid` used directly.

### 9.2 Called by PIESIM

- ✓ **`converters/operator_converters/pie2piesim.m`** – new.
  - 754482d4 added it; ea1a1e9d moved it; 7d0acf2c (DJ, 2026-11-18) changed it to `size(Pc,'block')`.
  - An error is raised for a constraint K x = 0 that involves the inputs, and for more than 2 spatial variables.
- ✓ **Converters and parser** – `convert_PIETOOLS_PDE.m` (27 commits since `v5.0`), `initialize_PIETOOLS_DDE.m`
  (4), `convert_PIETOOLS_DDF.m` (4), `convert_PIETOOLS_DDE.m` (2), `@pde_struct/reorder_comps.m` (3).
  - Their changes are outside this list and reach PIESIM only through the PIE they return.
  - The five commits after 839e8a79 change parser files upstream of PIESIM (`@pie_struct/initialize.m`, `piess.m`,
    `terms2pde_struct.m`); they are not covered.

---

## 10. Open items at HEAD (not fixed; reported, not changed)

1. ✓ *(measured)* **`PIESIM_plot_solution_2D.m` at tf = 0.** With BDF, tf = 0, `opts.plot = 'yes'` and an ODE
   state or a finite-dimensional output, the routine stops with: Unrecognized field name "timedep".
   - Reproduced on 2-D example 10, which has an ODE state; with `opts.plot = 'no'` the run completes.
   - The output case is read in the code, not run.
   - Origin: 16ed1258 (YP, 2026-01-07), which made tf = 0 plot the final states. 2025 returned without plots.
2. ✓ **x and y orders exchanged in 2-D.**
   - `PIESIM_input_check.m` stores in `psize.n(i,j)` the states with (p_x, p_y) = (i−1, j−1).
   - `PIESIM_discretize_icf_2D.m` (lines 88–89) and `PIESIM_fullPI2Mat_cheb_2D.m` (lines 85–86) build `p(1,:)`,
     which they use for x, from the column index (`meshgrid`).
   - So a state with p_x ≠ p_y gets the x and y truncations exchanged *(read; effect not run)*.
   - The library sweep runs every 2-D example, but no library state was checked for p_x ≠ p_y.
3. ✓ **2-D control inputs of (x, y).** `PIESIM_discretize_icf_2D.m` passes `uinput.uspace(k)`, a 1 × 1 cell, to
   `PIESIM_NonPoly2Mat_cheb_2D`. Disturbances use `uinput.wspace{k}`.
   - A subagent measured the `subs` error on the isolated call.
   - No library example sets `uinput.u`, so the sweep does not reach this line.
4. ✓ **`PIESIM_transform_to_solution_2D.m`, `timedep.observed{4}`.** The offset reads `psize.n0` (ODE states); the
   final-time loop reads `psize.no0`. Wrong block whenever n0 ≠ no0 *(read; not run)*.
5. ✓ **`PIESIM_plot_solution.m`, diverged 1-D run.** With nr0 > 0 or no0 > 0, the routine brace-indexes
   `solution.final.regulated` or `observed`, which the transform sets to `[]` *(read; not run)*. 2025 printed
   "… is infinite".
6. ✓ *(statement measured)* **`PIESIM_input_check.m`, padding of missing inputs.**
   - The batch check (`u`) and the legacy terms check (`w`, `u`) pad missing inputs with
     `c{k1:k2} = value`.
   - In MATLAB R2025b this errors for two or more elements: "Assigning to 2 elements using a simple assignment
     statement is not supported…".
   - So a PIESIM call with two or more missing inputs in these formats stops *(inferred; PIESIM path not run)*.
   - 2025 used parenthesis indexing on sym arrays. Origin: ffef0e70, 6bc9786d (YP, 2026-01).
7. ✓ **Vector-valued distributed inputs and outputs are miscounted.**
   - `psize.nwx`, `nux` (1-D), `nrx` and `nox` count rows of `w_tab`, `u_tab`, `z_tab`, `y_tab` (components).
   - `nw`, `nu`, `nr0 + nrx` and `no0 + nox` count scalar entries.
   - So a vector-valued distributed input or output is miscounted *(read; effect inferred; not run)*.
     `PIESIM_initial_setup.m` expands the multiplicities; the input check does not.
8. ✓ **The PIE constraint K is not imposed.**
   - `rescalePIE.m`, `rescalePIE_2D.m` translate `PIE.K` (as in 2025), and `pie2piesim` returns it.
   - No discretization or time-integration routine reads it, so a PIE with an algebraic constraint (for example
     periodic boundary conditions) is simulated without the constraint *(inferred; not run)*.
9. ✓ **Non-separable 1-D inputs** are not supported (§3.4).
10. ✓ **Symbolic integration accepts no sampled inputs** (§3.5).
11. ◇ **After the symbolic-to-BDF2 fallback,** `opts.intScheme` stays 2 outside the integrator, so the transforms
    build no `timedep` (same in 2025).
12. ✓ **Help text out of date.**
    - The help of `PIESIM.m` still lists the 2025 sub-fields `ic.pde`, `ic.ode` and a new `ic.pie`.
    - It gives the `uinput` fields as {'ic', 'w', 'exact'}, without `u` and `weight`.
    - ◇ The help of `PIESIM_NonPoly2Mat_cheb.m` still names `grid.phys`.
13. ✓ **`PIESIM_options_check.m` recognizes `uinput` by `ic`, `w` or `exact` only.** A `uinput` that holds only
    `u`, or only `weight`, is replaced by an empty struct. The same rule held in 2025, with `ifexact`.
14. ✓ **`DEMO13_Hinf_OFcontrol.m`** sets `uinput.ifexact`, which PIESIM no longer reads.
15. ◇ **1-D example 35** – the initial condition x² violates u(1) = 0 *(inferred)*.
16. ✓ *(measured)* **Sampled inputs need the Curve Fitting Toolbox.** They call `fnder`, which resolves to
    `toolbox/curvefit/splines/fnder.m` (Curve Fitting Toolbox 25.2). Without that toolbox, sampled inputs stop
    *(inferred)*. `spline` and `ppval` belong to base MATLAB.

---

## 11. Commit census

Commits that touch `PIETOOLS/PIESIM` between `v5.0` and 839e8a79: 213.

| Author | Commits | Dates | Notes |
|---|---|---|---|
| YP | 194 | 2026-01-07 to 2026-05-22 | 72 are uploads, deletions or creations |
| MMP | 10 | 2026-11-04 to 2026-11-24 | |
| DJ | 2 | 2026-01-10, 2026-10-29 | 48905ac4 (a revert of a master merge); 3df33dcc (`pie_struct`) |
| VJ | 2 | 2025-12-29 | fb7f1209 on `PIETOOLS-2025`; e89b6db6 on master |
| merges | 5 | | |

**Key YP commits:**

- **ffef0e70 and the uploads of 2026-01-07:**
  - `PIESIM_disturbance_check.m`;
  - `opts.ifexact`;
  - inputs as handles, sampled inputs;
  - `weightPIE.m`;
  - discretized Tu and Tw;
  - distributed outputs.
- **6bc9786d, 8465db30 (2026-01-16):** unified disturbances and control inputs.
- **bb188068, 2a30cd61 (2026-01-22):** 2-D input differentiation and inhomogeneous boundary conditions.
- **2026-01-31:** operator naming convention.
- **9c0fea6a … a11c0be4 (2026-02-10):**
  - the 2-D rewrite;
  - per-direction N;
  - corner values;
  - `README.m` removed;
  - root copy removed.
- **1809e268 (2026-02-13):** non-separable inputs.
- **d9747b14 (2026-02-13):** grids.
- **98d89c7c (2026-02-18):** single-list `ic`, `primary` outputs, demos.
- **a8d9e617 (2026-02-22):** `psize` renames; no `ndiff`.
- **fc709fbc (2026-02-23):** legacy formats.
- **ed2fa4fc (2026-04-09):** double to cell.
- **eec2cbc7 (2026-05-22):** `rescalePIE_2D`.

**MMP commits:**

- 754482d4 and ea1a1e9d (2026-11-04): `pie2piesim`.
- 0cfe0f24 (2026-11-04) and 85cc5a64 (2026-11-05): fixes.
- 98790f2e and 9b7b3121: comment passes.
- 78641839: folds.
- 588e7082 and 8e48c8ca: bug batches.
- 336b5fdc: batch ODE count.

---

## 12. Method, measurements and working tree

**Method**

- `git diff -M v5.0 HEAD -- PIETOOLS/PIESIM` and `git log --follow` per file.
- Attribution by `git log -S` (pickaxe), and by tabulating the presence of key strings in every version of a file.
- The header notes "Changes since PIETOOLS 2025" (11/21/2026) were used as summaries and checked against the code.
- Four read-only subagents read the 1-D discretization, the 2-D discretization, the postprocessing and
  time-integration routines, and the example libraries. Their load-bearing claims were re-read (✓) or re-measured.

**Measurements** – MATLAB R2025b. The scripts and their outputs are in `measurements/` next to this file
(`line_area/` holds M7 with its copies of the routines). The 2025 runs read an export of the release, made with
`git archive v5.0 PIETOOLS | tar -x -C v50` in the folder the scripts run from. The scripts change nothing in the
repository.

| # | Run | Result |
|---|---|---|
| M1 | The statement `c = {1}; c{1,2:3} = 0` | Error "Assigning to 2 elements using a simple assignment statement is not supported…"; `c{2:2} = 0` succeeds |
| M2 | HEAD, 1-D example 1 (N = 8, tf = 0.1) | List `ic` runs: `grid` is a 9 × 1 double; `solution.final` has `primary`, `regulated`, `observed`. `uinput.ic.PDE` stops: "Unable to convert 'struct' to 'sym'.". A fourth argument `[0 1]` is ignored |
| M3 | 2025 release (export of `v5.0`), 1-D examples 41 and 43 | 41 runs; 43 stops at the guard |
| M4 | 2025 release, 2-D example 2, intScheme 2 and 1 | Both stop at the guard |
| M5 | HEAD, 2-D example 10, tf = 0, BDF | `plot = 'no'` runs; `plot = 'yes'` stops: Unrecognized field name "timedep" |
| M6 | Library sweeps (1-D N = 6, 2-D N = 4; tf = 0.01, dt = 0.002; no plots) | 2025: 42 of 43 1-D and 15 of 19 2-D run (1-D 43, 2-D 2, 10, 13, 14 stop at the guard). HEAD: 41 of 41 and 32 of 32 run |
| M7 | The isolated 2025 and HEAD 2-D line- and area-integral routines, against exact integration matrices | §6.1 item 7. A subagent first ran it; re-run by the main session after confirming its copies of the routines are identical to `v5.0` and HEAD |
| M8 | 2025 release and HEAD, 2-D examples 1, 3, 4 (N = 8, tf = 0.1, dt = 1e-3, BDF2): max error at tf against `uinput.exact` | Equal in both versions: 2.078e-3, 6.968e-7, 1.045e-3 |
| M9 | `which fnder`; `ver('curvefit')` | `toolbox/curvefit/splines/fnder.m`; Curve Fitting Toolbox 25.2 |

**Working tree**

`git status` shows no differences in `PIETOOLS/PIESIM/`, `PIETOOLS_PDE.m`, `PIETOOLS_DDE.m`, `PIETOOLS_demos/`,
`pie2piesim.m` or `pie_witness_sop.m`, checked at the start and at the end of the study. At the end HEAD is
f75d2f6c, and 839e8a79..f75d2f6c changes none of these files.

The untracked paths are:

- `cleaning/private/PIETOOLS_clone_wcomments/`, present before the study;
- `cleaning/private/piesim_changes_since_2025/`, this record. It is not committed.
