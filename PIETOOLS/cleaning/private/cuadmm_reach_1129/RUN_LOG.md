# cuADMM reach study – 11/29/2026

Maintainer, 11/29/2026 04:5x: "verify we can run coupled 3D problems, since heavy tiers aren't the
use case. Larger problem sizes are. Also, what about the non-stability executives? Run autonomously
for the next 10 hours to try and size out what problems this method can reach."

Window 05:00–15:00 MST (no runs 22:00–24:00 does not apply). Workstation: RTX 4090 24 GB (about 19.7
GB free: 4.9 GB held by other processes), 64 GB RAM (about 35 GB free at the start: two interactive
MATLAB sessions open). One GPU run at a time until 08:10; from then on up to three cuADMM runs at
once (each iteration is a one-core CPU solve, the GPU about 80% idle), noted where timings overlap.

## Method

- Standard user path: `st = lpisettings('light')`, `st.sos_opts.solver = 'cuadmm'`, the executive
  as a user calls it (`cr_run.m`). cuADMM options through `st.sos_opts.params` (tol, maxit, timeout).
  MOSEK on the same case where it fits, as the reference.
- Cases (`cr_case.m`): `hs3d_N<n>_f<p>`, n coupled 3-D heat fields on the unit cube, Dirichlet on
  every face, x_t = Lap(x) + A x, A = r I + tridiag(1,0,1), r such that max eig(A) = (p/100) 3 pi^2
  (stable iff p < 100); `hs2d_N<n>_f<p>` the same in 2-D (2 pi^2); `lib3d_coupled` the library example
  PIETOOLS_PDE_Ex_3D_Coupled_Heat_Eq (two fields, stable iff |lam| < 16.2174, lam = 1); the plants of
  the baseline suite for the non-stability executives (`io1d`, `io2d` with its exact gain, `syn1d`),
  and `io3d_N<n>`, the 3-D H-infinity analogue; from 10:08 `hs1d_N<n>_f<p>` (the ladder on [0,1],
  pi^2) and `io1d_N<n>_f<p>` (with w in R^n on [0,1], z = int x).
- Records: `results/runs.tsv` (one row per run), `results/<tag>.mat`, `results/<tag>_cuadmm.log`
  (cuADMM's residual trajectory), `results/gpu.log` (GPU memory MiB, utilisation %, WSL used MB, every
  2 s), `results/ram.log` (free RAM GB, MATLAB batch working sets GB, every 5 s).

## Reach summary

Workstation: RTX 4090 (24 GB), 64 GB RAM, WSL 31 GB. PIETOOLS at 362889aa (ndopvar), standard tiers,
`st.sos_opts.solver = 'cuadmm'`. "Converged" is cuADMM's own test (max of pinf, dinf, gap below 1e-6),
not a certificate. Times are the executive's, end to end (build, export, setup, iterations); the
1-D and the four-field 2-D rows used the supernodal build of cuADMM for the setup.

| problem | m | factor nnz(L) (CHOLMOD's, where cuADMM ran) | cuADMM | MOSEK here |
|---|---|---|---|---|
| 1-D, 16 coupled fields | 11,280 | 1.2e7 | converged, 3,916 it., 93 s | certified, 34 s |
| 1-D, 32 coupled fields | 45,088 | 6.7e7 | converged, 3,872 it., 6.4 min | not run (a 1-D program of m 47,985 peaked at 22.9 GB, 382 s) |
| 1-D, 64 coupled fields | 180,288 | 3.9e8 | converged, 4,768 it., 31.6 min | Schur alone 260 GB |
| 1-D, 96 coupled fields | 405,600 | 1.06e9 | converged, 4,731 it., 1.8 h | – |
| 1-D, 128 coupled fields | 721,024 | 2.098e9 (CHOLMOD's count; 2^31 - 1 = 2.147e9) | supernodal setup fails; simplicial untried | – |
| 1-D gain 'Q', 16 coupled fields | 47,985 | 1.5e7 | converged, 24,039 it., 15 min; gam -7e-6 | certified, 6.4 min, 22.9 GB |
| 1-D gain 'Q', 32 coupled fields | 191,713 | 1.0e8 | converged, 18,764 it., 49 min; gam -4e-6 | Schur alone 294 GB |
| 2-D, 1 field (dw + 1) | 2,990 | – | 2.1e-6 at the 50,000 cap | certified, 8.9 s |
| 2-D, 2 coupled fields (dw + 1) | 12,420 | – | converged, 48,749 it., 33 min | certified, 88 s |
| 2-D, 4 coupled fields (dw + 1) | 49,755 | 1.5e8 | converged, 48,369 it., 3.3 h | died at 33.7 GB |
| 2-D, 8 coupled fields (dw + 1) | 204,321 | 1.1e9 | setup 192 s, 1.75 s/it.: ~24 h for 50,000 it. | – |
| 2-D, 1 field, 'Q' form | 3,281 | – | converged, 8,312 it., 166 s | certified at the first pass, 2.3 s |
| 2-D, 2 coupled fields, 'Q' form | 13,117 | – | converged, 7,787 it., 5.5 min | certified at the first pass, 33 s |
| 2-D, 4 coupled fields, 'Q' form | 52,454 | 4.9e7 | converged, 7,693 it., 10.4 min | not run ('P' at m 49,755 died) |
| 3-D, 1 field, stripped | 26,429 | 1.2e8 | runs, 0.13 s/it. | INFEASIBLE, also at r = 0 |
| 3-D, 2 coupled fields, stripped | 105,717 | 7.4e8 | runs, 0.63 s/it. | – (one field infeasible) |
| 3-D, 3 coupled fields, stripped | 239,373 | 7.3e9 (COLAMD bound; 3-D: within 2%) | beyond: > 2^31 entries | – |
| 3-D, 1 field, light | 108,272 | 5.3e9 (COLAMD bound) | beyond: segfault in CHOLMOD forming A A' | > 36 GB, stopped |
| 3-D, 1 field, 'Q' form | 120,749 | 1.6e9 (COLAMD bound) | fails at load on any GPU: int truncation in cuADMM (Finding 24; fixed copy on Sol) | – |

1. **Coupled 3-D: no program certifies through cuADMM here.** The stripped tier builds and runs one
   and two fields but is infeasible even for the pure heat equation and for the 3-D gain (MOSEK
   certificates); the light tier puts 5.3e9 entries in the factor of A A' for ONE field, past the
   int32 CHOLMOD inside cuADMM (Finding 8). Three fields are past it even at stripped (Finding 10).
   The 'Q' form of one field is inside the int32 range (1.6e9) but does not load on the 24 GB GPU
   (11/30: nor on an 80 GB A100; an int truncation in cuADMM, Finding 24).
2. **Larger problems in 1-D and 2-D: cuADMM reaches past MOSEK.** The iteration count is flat in
   the number of fields (1-D about 4,000-4,800, Finding 16; 2-D about 48,500, Finding 19), so a run
   costs (iterations) x (time per iteration), and the time per iteration follows nnz(L). 1-D: 64
   fields (m 180,288) in 32 min; 96 fields (m 405,600, nnz(L) 1.06e9) in 1.8 h; at 128 fields the
   factor is 2.3% under the int32 limit and the supernodal setup fails. 2-D: four fields (m 49,755), which MOSEK cannot hold here (Finding 15), in
   3.3 h; eight fields fit (nnz(L) 1.1e9) but would take about 24 h.
   The form matters as much as the size: in 2-D the 'Q' stability form certifies at its first pass
   and cuADMM converges in about 7,700-8,300 iterations at one to four fields, 6x fewer than the
   'P' form; four coupled 2-D fields take 10.4 min instead of 3.3 h (Finding 21).
3. **Non-stability executives: the 'Q' gain and feasibility LPIs converge; 'P'-form objectives do
   not.** Well-posedness converges in 495 iterations; the gain in the 'Q' form converges at one
   field and at 16 and 32 coupled 1-D fields (m 191,713, beyond MOSEK here: gam within 4e-6 of
   the exact gain, 49 min; Finding 18).
   The 'P'-form gain, the estimator and H2 stall at a gap within 30,000 iterations, and on the 2-D
   gain ('P', the only 2-D form) more iterations make it worse (0.2437 at 30,000, 2.25 at 200,000;
   exact 0.1711; Finding 13). Route there: the pinned-gamma bisection (bl_bisect, 09/26). 3-D
   gain: as 3-D stability (infeasible at stripped).
4. **What sets the reach.** Every iteration solves (A A') y = r on ONE CPU core with the Cholesky
   factor (about 1 ns per factor entry); the GPU is busy about 20% of the time. The setup is the
   factorization, simplicial in upstream cuADMM (3.2 GFLOP/s). Limits: nnz(L) < 2^31 and 12 B per
   entry within WSL's 31 GB.
5. **What would move it (measured on copies; not in the build PIETOOLS calls).**
   - Supernodal factorization ('super', ~/cuADMM_chol): setup 3,130 s to 65 s on two 3-D fields,
     time per iteration equal within the 2% run-to-run spread on the 2-D 'Q' two-field program;
     'superresym' (final_resymbol) stores the same L as upstream (Findings 9, 11, 22, 23;
     Corrections). Two settings in cholesky_cpu.h (supernodal, final_resymbol).
   - Splitting the 2,145 storage-Gram entries off A A' (rank-2,145 Woodbury): the light one-field
     factor falls from 5.3e9 to 5.3e8 entries (Finding 12). Fill measured; the solve is not written.
   - A parallel or GPU solve with L: the per-iteration floor (one core) is untested.
6. **Hazards for a cuADMM user of the executives.** cuADMM decides no infeasibility, so the tiers'
   raise loop never runs and the user must set the pass that certifies (Finding 1). It hides GPU
   failures: an out-of-memory at load leaves A empty and the run still "completes" (Finding 20).
   Past the int32 range it segfaults inside CHOLMOD instead of reporting the size (Finding 8).

## Runs

### Smoke, 2-D one field at 0.1 lam* (05:02–05:15)

| run | program | result | time |
|---|---|---|---|
| MOSEK, tier raise | pass 1 (m 1434, Ks [25 144 36 36 36 36]) infeasible; pass 2 m 2990, Ks [25 324 144x4], nnz 700,425 | optimal, relres 1.8e-7 | 8.9 s |
| cuADMM | pass 1 only (m 1434): cuADMM decides no infeasibility, so the raise loop never runs | residual 1.9e-4 at the 20,000 cap | 159 s |
| cuADMM, dw_feas(2) + 1 | the program MOSEK certifies (m 2990) | residual 2.1e-6, eta 9.4e-7 at the 50,000 cap: not at tol 1e-6 | 574 s (11.5 ms/it) |

**Finding 1.** On the standard path cuADMM cannot use the executives' raise loop: the loop raises on
'unknown'/'infeasible', and cuADMM returns 'residual' whether the program is infeasible or only slow.
The light 2-D first pass is infeasible even at 0.1 lam*, so a cuADMM user must set the weight the
loop would have reached (here dw_feas(2) + 1). The study runs cuADMM on the pass MOSEK certifies.

**Finding 2.** On the feasible 2-D program (m 2990, largest block 324) cuADMM needs more than 50,000
iterations for tol 1e-6; MOSEK solves it in seconds.

### 3-D one field, 'P' form, light, 0.1 lam* (05:15–05:46): STOPPED

- The light 'P' program in 3-D is m = 108,272 rows, 7,004,225 variables: the slack of lpi_ineq has
  seven 1000 x 1000 Gram blocks (7.0M variables, "sized from opts.like"). On 10/29 the one-field 3-D
  program (older light-like settings: weight 1, cap delta 0) was m 28,956.
- Build: about 3 min; the MATLAB batch process reached 26 GB at t+216 s and 30 GB at t+362 s (ram.log).
- MOSEK on it: its dense Schur complement alone is m^2 x 8 B = 94 GB. The process grew to 35.9 GB,
  free RAM fell to 0.5 GB (swapping); stopped by hand at 05:46. No row was written. Not priced before
  launch: the m was unknown until the build printed it.
- **Finding 3** (wrong on the memory; see Corrections). At the light tier the 'P' form of a single
  3-D field already costs about 26 GB of MATLAB memory to assemble. A coupled program is several times larger (m grows roughly with the
  square of the number of fields, 10/29 measurements), so coupled 3-D in the light 'P' form cannot be
  ASSEMBLED on this 64 GB workstation, whatever the solver.
- Safeguard from here on: `ram_watchdog.ps1` stops a study MATLAB process when free RAM stays below
  2.5 GB (two checks 5 s apart), logged in results/watchdog.log; and size probes (cuADMM capped at
  20 iterations) before any long run.

### Size probes, 3-D one field at 0.1 lam* (05:48–06:28; cuADMM, 20 iterations)

| form, tier | m | Gram blocks | nnz(At) | build | cuADMM setup | s/iteration |
|---|---|---|---|---|---|---|
| 'P', light (above) | 108,272 | 7 x 1000 (slack) | – | ~3 min, ~26 GB | – | – |
| 'Q', light | 120,749 | 7 x 1000 + 7 x 1600 | 186.1M | 218 s | 1.4 s: A not loaded (Finding 20) | – |
| 'Q', stripped | 120,749 | same | same | 58 s | 1.3 s: A not loaded (Finding 20) | – |
| 'P', stripped | 26,429 | 2 + 7 x 512 | 17.8M | 16 s | 292 s | 0.15 |

- The 'Q' form sizes both slacks from their own support, so the tier does not change it in 3-D
  (light = stripped, 24.9M variables).
- The 'Q' program kept (`dumpQ`, 10:21–10:34): blk.txt "u 1000, s 1000 x 7, s 1600 x 7" (1,000 free
  variables), nnz(At) 186M, nnz(L) 1.59e9 (21.8% of dense lower), flops 3.3e13. Inside the int32
  range; the upstream simplicial factorization would take about 10,300 s (flops / 3.2e9). So the
  1.4 s setup of 05:48 did not factor A A'.
- Instrumented rerun (12:08–12:14, `chol_ab.sh`, simplicial = upstream; 15-21 GB of the 24 GB GPU in
  use by other processes and the two other cuADMM runs): "CUDA API failed at memory.h:270 with
  error: out of memory (2)" while loading A, then "cuSPARSE error invalid value (3)"; A A' with 0
  entries; a diagonal "factor" (nnz(L) = m = 120,749); 20 iterations at pinf 0.5, dual objective
  1.2e11; CUADMM_TIMING printed, exit 0. The 05:48 runs (4.9 GB in use by others) ended in the same
  state; their logs were not kept, so their failure point is inferred, not read.
- Rerun with no other cuADMM process (14:40–14:50; dump rebuilt, 7.9 GB of the GPU in use by other
  processes at launch; superkeep): the same out-of-memory at load, init 1.39 s (the 1.4 s of 05:48),
  pinf 0.5. **The 3-D 'Q' program does not fit the 24 GB RTX 4090** beside the desktop's own GPU
  use; its factor (1.59e9 by COLAMD) is inside the int32 range, so an 80 GB GPU would remove this
  wall. (WRONG, 11/30: the same failure on a dedicated A100 80 GB holding 0.4 GB; the cause is an
  int truncation of a buffer size in cuADMM, not GPU memory; Finding 24.) At about 1 ns per factor entry and the 2-D 'Q' iteration count (about 8,000), a run would
  take about 3.5 h (projection; feasibility of the 3-D 'Q' program unknown: MOSEK cannot hold it).
- **Finding 20.** The 'Q' runs failed on GPU memory, and cuADMM hid it: its CHECK_CUDA,
  CHECK_CUBLAS, CHECK_CUSOLVER and CHECK_CUSPARSE macros (include/cuadmm/check.h) print and
  continue, so a failed allocation leaves A empty and the solver iterates on nothing, ending with
  the completion line cuadmm_sedumi accepts. PIETOOLS then sees an unconverged run (relres 1.0), not
  the cause. Two guards would catch it (proposed, not made): cuadmm_sedumi.m rejecting a log with
  "CUDA API failed", "cuBLAS error", "cuSOLVER error" or "cuSPARSE error"; or the macros exiting.
- The two 'Q' rows end at cuADMM's initial values (pinf 0.5, relres 1.0 after 20 iterations) with a
  1.4 s setup; their logs were not kept (cuadmm_sedumi deletes its folder unless keep; cr_run keeps
  it from 06:3x on). Written at 06:00 as a suspect factorization; resolved at 12:14 above: the GPU
  ran out of memory loading A (Finding 20).
- **Finding 4.** The cheapest 3-D build is the 'P' form at the stripped tier: 10x fewer nonzeros
  than light 'Q', 16 s to build, 0.15 s per cuADMM iteration on the 4090 after a 292 s setup. At
  that rate 50,000 iterations take about 2.1 h; the 2-D case above needed more than 50,000.

### Coupled 3-D, two fields, 'P' stripped: the library example (06:00–06:56; 20 iterations)

PIETOOLS_PDE_Ex_3D_Coupled_Heat_Eq at its defaults (C1 = 1, C2 = 0.3, lam = 1; stable iff
|lam| < 16.2174).

| m | Gram blocks | nnz(At) | build + export | text problem | cuADMM setup | s/iteration | GPU |
|---|---|---|---|---|---|---|---|
| 105,717 | 4 + 7 x 1024 | 71.5M (cuADMM svec 71.5M) | ~12 min (wrong: 114-163 s, see Corrections) | 2.5 GB | 3,130 s (52 min), one CPU core | 0.75 | ~3 GB above idle |

- **Finding 5.** A two-field coupled 3-D program BUILDS (MATLAB peak 10.6 GB), FITS on the 4090 and
  ITERATES. The wall is time, in two places: cuADMM's setup runs on ONE CPU core for 52 min (its log
  stops after "Loaded problem" for that whole time: the factorization of A A' before the first
  iteration; inferred from the single busy core and the log, not instrumented), and each iteration
  costs 0.75 s, so 50,000 iterations would take about 10.4 h.
- The duplicate `hs3d_N2_f10` probe (same structure) was stopped at 07:02 to free the window.

### 3-D one field, 'P' stripped: MOSEK reference (07:04–07:17)

- MOSEK on the stripped 'P' program (m 26,429, Ks [2 512x7], nnz 17.8M): **infeasible** (16
  iterations, 740 s); the stripped tier does not raise. At 0.1 lam*.
- The cuADMM run on the same program (up to 1.5 h) was stopped at 07:20: on an infeasible program it
  can only stall (Finding 1).
- **Finding 7.** The cheapest 3-D build that fits (stripped 'P') certifies nothing even at 10% of the
  stability limit: its storage is a 2 x 2 block. The light 'P' program (m 108,272) is the smallest
  3-D candidate left, and its feasibility could not be checked here (MOSEK needs ~94 GB). For a
  cuADMM user this matters twice: cuADMM gives no infeasibility verdict, and the raise loop does
  not run, so the tier must produce a feasible program at its first pass.

### 3-D one field at r = 0 (pure heat), 'P' stripped: MOSEK (09:08–09:22)

- `hs3d_N1_f0`: m 26,429, Ks [2 512x7], nnz 17.8M (the program of 07:04 with r = 0). MOSEK:
  PRIMAL_INFEASIBLE, certificate (PRIMAL_INFEASIBLE_CER), 16 iterations, 810 s, 8 threads (TBB cap).
- **Finding 14.** At HEAD the stripped tier certifies no 3-D field, not even the pure heat equation.
  This differs from the 10/30 record (one field, constant storage, dD 1: certified at r = 0 with
  13,456 rows); the HEAD program is a different one (26,429 rows). So every 3-D program within
  cuADMM's factorization limits here (stripped: one and two fields) is infeasible, and the light
  programs, the smallest whose feasibility is open, are beyond those limits (Finding 8).
- A first attempt (08:11–09:07) ran MATLAB restricted to logical processors 16-31 (to keep cores
  for cuADMM): 55 min with one busy thread and no MOSEK worker start, stopped. Without the
  restriction MOSEK started its workers at once. Processor affinity is not used again.

### 3-D H-infinity gain at r = 0, 'P' stripped: MOSEK (09:30–10:07)

- `io3d_N1_f0` (one field, scalar input and output): m 30,074, Ks [2 521x7 1], nnz 17.8M. MOSEK:
  infeasible (eta 0.98), 38 iterations, 2,157 s. The 3-D gain executive meets the same wall as
  stability: at the stripped tier nothing certifies (Finding 14); at light the stability program of
  one field is already beyond cuADMM (Finding 8), and the gain program is about as large (rows
  30,074 against 26,429 for the stripped pair here; 31,154 against 28,956 on 10/29). Inferred, not
  built at light.

### Non-stability executives, 1-D and 2-D (06:40–07:00; cuADMM capped at 30,000 iterations)

Light tier, MOSEK then cuADMM on the same case (MOSEK with the tier raise; cuADMM on the first pass).

| executive (case) | MOSEK | cuADMM | cuADMM residual, iterations, time |
|---|---|---|---|
| Hinf_gain 'Q', 1-D (m 195) | gam 0.182482, 2.3 s | gam 0.182481 | relres 3.8e-7, 30,000, 63 s |
| Hinf_gain 'P', 1-D (m 138) | gam 0.182481, 0.4 s | gam 0.182856 (+0.2%) | 6.8e-5, 30,000, 79 s |
| Hinf_estimator, 1-D (m 153) | gam 3.577e-4, 0.7 s | gam 5.065e-3 (14x) | 1.3e-4, 30,000, 79 s |
| Hinf_control, 1-D | infeasible (m 170) | no solve: sossolve finds the first pass (m 141) "Primal program infeasible" before calling the solver | – |
| Hinf_OFcontrol, 1-D | 'unknown', gam 34.29 (m 808, raised) | gam 0.1808 (m 680, first pass) | 3.3e-5, 30,000, 153 s |
| well_posedness, 1-D (m 91) | optimal, 0.3 s | converged | 1.7e-6, 495, 1.3 s |
| H2_norm 'c', 1-D (m 224) | 0.287756, 0.6 s | 0.28864 (+0.3%) | 7.0e-5, 30,000, 85 s |
| Hinf_gain 'P', 2-D (m 3983; exact 0.1711) | gam 0.171737, 12.1 s | gam 0.243664 (+42%) | 5.4e-3, 30,000, 352 s |

- **Finding 6.** The objective executives do not converge within 30,000 iterations (except the 1-D
  'Q' gain, which lands within 5e-6 relative); the error grows with dimension (1-D +0.2%, 2-D +42%)
  and is largest where gamma is small (estimator 14x). The feasibility LPI (well-posedness)
  converges in 495 iterations. This is the 10/30 split (feasibility converges, objectives stall at
  the gap), now on the renamed executives: an objective executive on cuADMM needs the pinned-gamma
  bisection (bl_fix/bl_bisect), which no executive does on its own.

2-D H-infinity gain to 200,000 iterations (08:12–08:51, `hinf2d_long`, upstream cuADMM): gam 2.25001
(exact 0.1711; MOSEK 0.171737), relres 2.3e-3, eta 1.2e-6. Trace (max of pinf, dinf; gap):

| iteration | 10,000 | 30,000 | 50,000 | 70,000 | 100,000 | 150,000 | 200,000 |
|---|---|---|---|---|---|---|---|
| pinf | 1.2e-3 | 2.7e-3 | 9.7e-4 | 8.1e-3 | 3.1e-3 | 1.7e-3 | 1.1e-3 |
| dinf | 6.9e-3 | 9.2e-3 | 4.3e-2 | 2.3e-1 | 8.5e-2 | 5.7e-2 | 4.3e-2 |
| gap | 0.15 | 0.25 | 0.44 | 0.88 | 0.83 | 0.81 | 0.80 |

- **Finding 13.** On the 2-D gain program cuADMM does not converge: after 20,000 iterations its
  penalty sigma sits at its floor 1e-2, the dual residual grows, and the reported gain moves away
  from the answer (0.2437 at 30,000 iterations, 2.25 at 200,000). More iterations do not repair an
  objective executive on cuADMM; the pinned-gamma bisection (feasibility programs) is the route.

### What sets cuADMM's cost: the Cholesky factor of A A' (07:18–07:40)

The problem files cuADMM receives were kept (`dump3d` list: the executive builds and exports, the run
is cut after 1 s) and the fill of chol(A A') measured by COLAMD + SYMBFACT on the pattern of A'
(`cr_fill.m`, results/fill.tsv). cuADMM source (~/cuADMM, cholesky_cpu.h, solver.cu): before the first
iteration it forms A A' (cholmod_aat), orders it (cholmod_analyze) and factors it with CHOLMOD fixed at
CHOLMOD_SIMPLICIAL (no BLAS, one core); EVERY iteration then solves (A A') y = r on the CPU
(cholmod_solve2, two triangular solves with L), between GPU steps.

| program | m | nnz(At) | nnz(L) | % of dense lower | flops (sum of squared column counts) | cuADMM setup | s/iteration |
|---|---|---|---|---|---|---|---|
| 3-D one field, 'P' stripped | 26,429 | 17.8M | 121M | 34.7% | 9.6e11 | 292 s | 0.15 |
| 3-D two fields (library), 'P' stripped | 105,717 | 71.5M | 749M | 13.4% | 1.0e13 | 3,130 s | 0.75 |
| 3-D one field, 'P' light | 108,272 | 89.3M | 5.29e9 | 90.2% | 3.5e14 | – | – |
| 3-D three fields, 'P' stripped | 239,373 | 161.2M | 7.31e9 | 25.5% | 4.8e14 | – | – |

- Setup = flops / 3.2e9 on both measured programs (3.3 and 3.2 GFLOP/s): the setup IS the simplicial
  factorization. Time per iteration tracks nnz(L): 1.24 and 1.00 ns per factor entry. The GPU sets
  neither.
- **Finding 8.** The light 3-D program of ONE field is out of cuADMM's reach on any machine without a
  change to cuADMM: its factor has 5.29e9 entries, past 2^31 - 1 (the index limit of the int32
  CHOLMOD that cuADMM calls), and as a simplicial factor (12 B per entry) it needs 63 GB, against 31 GB
  for the WSL machine here. The factor is 90% dense; Finding 12 traces the density to the 2,145
  entries of the storage Gram block.
- Observed (12:14–12:19, instrumented build, superkeep, the kept dump): cuADMM loads the problem and
  dies with a segmentation fault inside libcholmod.so.5.3.4 (dmesg: "segfault ... error 6 in
  libcholmod"), exit 139, before the line printed after cholmod_aat returns. The int32 limit does
  not stop the run with a message: it crashes it while forming A A' (whose own entry count past
  2^31 is inferred, not counted). Through cuadmm_sedumi this reads "cuADMM returned no solution".
- Where the density comes from (`cr_aat.m`, 08:13–08:33): single svec entries appear in up to 14,103
  of the 108,272 equality rows of the light one-field program (2,212 of 105,717 for the two-field
  stripped, 7,625 of 239,373 for three fields). Each such entry makes its rows a dense clique of
  A A' (14,103^2 = 2.0e8 entries from one entry). The count of A A' itself was not formed (the bound
  sum over entries of (rows per entry)^2 exceeded the 6e8 limit set for the shared RAM).
- Splitting off the dense couplers (`cr_split.m`, 08:34–): A A' = Ms'Ms + Md'Md, Md the svec entries
  in more than kmax equality rows, so a solve with A A' is a sparse factor of Ms'Ms plus a dense
  Woodbury system of order r = number of those entries. Fill of chol(Ms'Ms) (COLAMD + SYMBFACT):

| program | kmax | r | nnz(L) | % of dense lower | flops |
|---|---|---|---|---|---|
| 3-D one field, light | Inf | 0 | 5.29e9 | 90.2% | 3.5e14 |
| 3-D one field, light | 3000 | 2,126 | 5.92e8 | 10.1% | 9.1e12 |
| 3-D one field, light | 1000 | 2,145 | 5.33e8 | 9.1% | 8.2e12 |
| 3-D two fields, stripped | Inf | 0 | 7.49e8 | 13.4% | 1.0e13 |
| 3-D two fields, stripped | 1000 | 6 | 7.07e8 | 12.7% | 9.4e12 |
| 3-D two fields, stripped | 300 | 10 | 7.00e8 | 12.5% | 9.4e12 |
| 3-D one field, stripped | 300 | 3 | 1.21e8 | 34.5% | 9.4e11 |

- **Finding 12.** The light one-field wall is 2,145 svec entries: r = 2,145 = 65 x 66 / 2, the entries
  of the 65 x 65 storage Gram block, each in up to 14,103 equality rows. Split off, the factor falls
  9.9x to 5.3e8 entries (inside cuADMM's index range and memory; about the two-field stripped
  program) and the factorization flops 43x. A rank-2,145 Woodbury correction is cheap: a dense
  2,145 x 2,145 system, plus S^{-1}U (108,272 x 2,145, 1.9 GB) formed once. Measured: the fill.
  Not implemented: the split solve in cuADMM. In the stripped programs (storage Gram 2 to 6) the
  storage is not the cause: removing the densest entries leaves 12.5-34.5% fill.
- **Finding 10.** Three coupled fields are out of reach even at the stripped tier: nnz(L) 7.31e9
  (past 2^31 - 1; 88 GB as a simplicial factor). The factor grows much faster than m with the number
  of fields: 121M, 749M, 7.31e9 for one, two, three fields (m 26k, 106k, 239k). The PIETOOLS side is
  not the limit there: the three-field program built and exported within the workstation's RAM
  (text problem 5.4 GB).

### Supernodal factorization: a separate cuADMM build (07:33–07:37)

A copy of cuADMM (~/cuADMM_chol; ~/cuADMM, the build PIETOOLS calls, is untouched), patched by
`chol_variant_patch.py`: the environment variable CUADMM_CHOL selects the factorization, and the setup
prints its times, nnz(L) and flop count. "super": supernodal LL' (BLAS-3 through the threaded OpenBLAS
that cuADMM already links) converted to simplicial LDL' for the solves, so the iterations are those of
upstream; "superkeep": supernodal kept for the solves. 3-D one field, 'P' stripped:

| mode | A A' | analyze | factorize | nnz(L) (AMD) | flops (CHOLMOD) |
|---|---|---|---|---|---|
| simplicial (the probe of 05:48) | – | – | ~280 s (setup 292 s) | – | – |
| super | 2.6 s | 2.5 s | 9.8 s | 118M | 8.3e11 |
| superkeep | 2.6 s | 2.5 s | 8.5 s | 118M | 8.3e11 |

3-D two fields (library example), 'P' stripped, 07:42–07:45:

| mode | A A' (nnz) | analyze | factorize | nnz(L) (CHOLMOD) | flops (CHOLMOD) | whole setup incl. reading 2.4 GB of text |
|---|---|---|---|---|---|---|
| simplicial (the probe of 06:00) | – | – | – | – | – | 3,130 s |
| superkeep | 9.9 s (116M) | 19.6 s | 58.4 s (150 GFLOP/s) | 738M | 8.8e12 | ~94 s |

- **Finding 9.** The 52-min setup of the two-field program is a build choice of cuADMM: the supernodal
  factorization runs at 148-279 GFLOP/s here (A/B below, machine otherwise idle; 85-150 GFLOP/s with
  the 2-D ladder running) against 3.2 GFLOP/s simplicial. It does not move the limits of Findings 8
  and 10 (index range and memory).
- cuADMM's closing "time per iteration" is (setup + iterations) / iterations; the times per
  iteration in this log are its CUADMM_TIMING solve time over the iteration count, or the slope of
  the time column of its trace.

A/B with the GPU free, 300 iterations each, 07:51–08:08 (`chol_ab.sh`, results/chol_*.log):

| program | mode | setup (CUADMM_TIMING init) | of which factorize | s/iteration | ns per factor entry |
|---|---|---|---|---|---|
| 3-D one field, stripped | simplicial (upstream) | 296.5 s | 290.6 s | 0.131 | 1.11 |
| 3-D one field, stripped | superkeep | 11.8 s | 5.6 s | 0.167 | 1.42 |
| 3-D two fields, stripped | simplicial (06:00 probe, 20 it.) | 3,130 s | – | 0.75 | 1.02 |
| 3-D two fields, stripped | superkeep | 63.8 s | 31.5 s | 0.617 | 0.84 |
| 3-D two fields, stripped | super | 64.7 s | 32.8 s + conversion | 0.634 | 0.86 |

- **Finding 11.** 'super' (supernodal factorization, simplicial solves) is the right setting: setup
  48x shorter on the two-field program (3,130 s to 65 s); time per iteration not established
  (see Corrections and Finding 22). Keeping the
  supernodal factor for the solves (superkeep) gains nothing per iteration (two fields 3%, one field
  -27%): one right-hand side per iteration makes the solve a pass over L either way, about 1 ns per
  factor entry on one core.
- So the time per iteration of cuADMM on these programs is set by the CPU pass over L, not by the
  GPU: 0.63 s for 738M entries. Mean GPU utilisation over the two-field iteration windows: 18% and
  19% (gpu.log, nvidia-smi every 2 s).

### The 'Q' stability form in 2-D (14:20–)

`hs2d_N1_f10`, light, form 'Q' (`q2d_N1`): m 3,281, Ks [144 36x4 192 48x4], 72,100 variables.

| solver | pass | result | iterations | time |
|---|---|---|---|---|
| MOSEK | first (dw 0) | optimal, eta 7.5e-10 | 13 | 2.3 s |
| cuADMM (upstream) | first | converged, relres 2.0e-6, eta 9.3e-7 | 8,312 | 166 s |
| cuADMM, form 'P' (05:15, for comparison) | dw + 1 | 2.1e-6 at the cap | > 50,000 | 574 s |

`hs2d_N2_f10`, form 'Q' (`q2d_N2N4`): m 13,117, Ks [288 72x4 384 96x4]. MOSEK: first pass optimal
(eta 7.3e-10), 16 iterations, 32.5 s. cuADMM (supernodal build): converged at 7,787 iterations,
329.8 s end to end, relres 1.8e-6, eta 7.7e-7; the 'P' program (dw + 1, m 12,420) took 48,749
iterations and 1,968 s.

`hs2d_N4_f10`, form 'Q': m 52,454, Ks [576 144x4 768 192x4], nnz 3.4M, 1,153,600 variables; A A' 16.2M
entries, nnz(L) 4.9e7 (the 'P' program: 1.5e8), factorize 3.1 s; converged at 7,693 iterations,
626.7 s end to end, relres 2.0e-6, eta 7.7e-7. The 'P' program took 48,369 iterations and 3.3 h.
MOSEK not run: its feasibility is inferred from one and two fields, not certified.

- **Finding 21.** In 2-D the 'Q' stability form suits cuADMM: its first pass certifies (MOSEK, one and
  two fields), so the raise loop cuADMM cannot drive is not needed (Finding 1); cuADMM converges in
  8,312, 7,787 and 7,693 iterations at one, two and four fields (flat in the number of fields)
  against more than 50,000, 48,749 and 48,369 for the 'P' programs, and its factor is 3x smaller at
  four fields: 6x faster end to end at two fields, 19x at four (10.4 min against 3.3 h). As with the gain (Finding 18), the 'Q' form converges
  within thousands of iterations and the 'P' form needs tens of thousands, or does not converge.

### Coupled 2-D, two fields, light with dw + 1, cuADMM (07:18–07:50)

`hs2d_N2_f10` (two coupled 2-D heat fields at 0.1 lam*): m 12,420, Ks [50 648 288x4], nnz(At) 3.1M,
754,180 variables; build 3.2 s; cuADMM setup 20.6 s.

| max(pinf, dinf, gap) below | 1e-2 | 1e-3 | 1e-4 | 1e-5 | 1e-6 (tol, converged) |
|---|---|---|---|---|---|
| iteration | 50 | 200 | 1,300 | 8,000 | 48,749 |
| time | 23 s | 29 s | 74 s | 346 s | 1,958 s |

- PIETOOLS reads relres 2.0e-6, eta 9.1e-7. 40 ms per iteration (the 07:35–07:37 and 07:42–07:45 runs
  shared the GPU; the effect on the total is at most those 5 min).
- The last decade of residual costs 6x the iterations of all earlier ones together.
- The N = 4 row of the batch was stopped at 07:50 during its build, to free the GPU for the
  factorization timings below.
- MOSEK on the same case (08:08–08:10, tier raise): first pass (m 6,535) infeasible in 12.1 s; second
  pass (dw + 1, the program above) optimal in 88.2 s, 13 iterations, eta 1.3e-9. On this program
  MOSEK certifies 22x faster than cuADMM converges.

### Coupled 2-D, four fields: MOSEK (09:22–09:31)

- First pass (dw 0, m 26,326, 424,720 variables): PRIMAL_INFEASIBLE, 318 s.
- Second pass (dw + 1, m 49,755, 3,016,720 variables, the program cuADMM runs below): MATLAB grew
  from 12 GB to 25.2 GB in 70 s inside MOSEK, then 33.7 GB with 0.12 GB of RAM free, and died
  (exit 0xffffffff) 15 s after the solve began. The watchdog (two checks 5 s apart below 2.5 GB)
  did not fire: the last 9 GB came within one sampling interval. Recovered: 32.8 GB free 6 s later.
- **Finding 15.** MOSEK cannot solve the four-field 2-D program on this workstation (more than the
  ~37 GB it had). Its dense Schur complement alone is 49,755^2 x 8 B = 19.8 GB.

### Coupled 2-D, eight fields: size and fill (10:07–10:11)

`hs2d_N8_f10`, light with dw + 1 (`dump2d_N8`): m 204,321, 12,066,880 variables, Gram [2592 1152x4],
nnz(At) 55.1M; build and export within RAM; nnz(L) 1.24e9 (5.9% of dense lower), flops 1.7e13
(`cr_fill`). Inside cuADMM's index range (2^31 - 1); 13-15 GB as a simplicial factor (WSL 31 GB).
Feasibility unknown (MOSEK cannot run the four-field program here, Finding 15).

Supernodal build on the dump ('superkeep', 20 iterations, 10:13–10:18; the four-field 2-D and the
1-D runs shared the machine): A A' 429M entries in 19.9 s; analyze 50.8 s; factorize 103.2 s; nnz(L)
1.11e9 (CHOLMOD's ordering); flops 1.2e13; setup 192 s; 1.75 s per iteration. 50,000 iterations would
take about 24 h; with the upstream simplicial factorization the setup alone would be about 1 h
(flops / 3.2e9).

### Coupled 1-D ladder (10:08–10:13)

`hs1d_N<n>_f50`: n coupled 1-D heat fields at half the stability limit, light, first pass.
cuADMM size probes (supernodal build, 20 iterations; the four-field 2-D run shared the GPU) and MOSEK:

| n | m | Ks | nnz(At) | A A' | nnz(L) | factorize | cuADMM setup | s/iteration | MOSEK |
|---|---|---|---|---|---|---|---|---|---|
| 8 | 2,824 | [80 96 48] | 0.23M | 1.05M | 1.5M | 0.4 s | 0.6 s | 0.015 | optimal, 2.2 s |
| 16 | 11,280 | [160 192 96] | 1.0M | 5.0M | 11.9M | 2.6 s | 3.2 s | 0.026 | optimal, 33.6 s |
| 32 | 45,088 | [320 384 192] | 4.2M | 21.6M | 66.7M | 12.2 s | 16.3 s | 0.080 | not run (RAM, Finding 15) |
| 64 | 180,288 | [640 768 384] | 17.1M | 89.7M | 389M | 50.6 s | 70.3 s | 0.40 | not run |

- The first pass certifies (MOSEK, n = 8 and 16): the 1-D ladder needs no raise, so cuADMM runs the
  program that certifies.
- m grows as n^2 (4x per doubling); nnz(L) 5.6-8x per doubling. In 1-D the factor stays far inside
  cuADMM's limits up to n = 64 (389M at m 180,288).

cuADMM to convergence (tol 1e-6; supernodal build; the four-field 2-D run shared the machine):

| n | m | converged at iteration | setup | iterations | s/iteration | relres, eta (PIETOOLS) | MOSEK |
|---|---|---|---|---|---|---|---|
| 16 | 11,280 | 3,916 | 2.7 s | 86.8 s | 0.022 | 1.9e-6, 2.1e-6 | 33.6 s |
| 32 | 45,088 | 3,872 | 16.0 s | 359.0 s | 0.093 | 1.7e-6, 2.2e-6 | not run (would fit: see the 1-D gain below) |
| 64 | 180,288 | 4,768 | 83.4 s | 1,761.9 s | 0.37 | 1.3e-6, 2.0e-6 | not run: Schur alone 260 GB |
| 96 (superkeep) | 405,600 | 4,731 | 127.2 s | 6,095.6 s | 1.29 | 1.3e-6, 2.0e-6 | not run: Schur alone 1.3 TB |

- **Finding 16.** On the coupled 1-D ladder the iteration count barely grows with the number of
  fields: n = 16 and 32 pass max(pinf, dinf, gap) < 1e-2, 1e-3, 1e-4, 1e-5 at iterations 200, 400,
  900, 1,900 and converge at 3,916 and 3,872; n = 64 at 300, 400, 900, 2,100 and 4,768. The cost
  of the run is then the cost of an iteration, which follows nnz(L): the 64-field program (m
  180,288) converged in 31.6 min end to end (build, export, setup, iterations).
- n = 128 (`dump1d_N128`, 10:54–10:57): m 721,024, 4,587,520 variables, Ks [1280 1536 768], nnz(At)
  68.9M, built and exported in 3 min; nnz(L) 5.22e9 (2.0% of dense lower), flops 7.3e13: past 2^31 - 1.
  **Finding 17** (revised 14:19). The 1-D ladder fits cuADMM at n = 96 (CHOLMOD: 1.06e9; converged
  in 1.8 h) and reaches the int32 limit at n = 128 (CHOLMOD counts 2.098e9; the supernodal setup
  fails; measured below).
- n = 96 (`dump1d_N96`, 11:39–11:45): m 405,600, 2,580,480 variables, Ks [960 1152 576], nnz(At)
  38.6M; nnz(L) 2.37e9 by COLAMD (2.9% of dense lower), flops 2.5e13: at the index limit 2^31 - 1 =
  2.15e9, where CHOLMOD's own ordering (1.5-11% below COLAMD on the programs above) decides.
- Instrumented build on that dump (superkeep, 20 iterations, 12:19–12:22): A A' 204M entries, 7.1 s;
  analyze 34.8 s; factorize 61.6 s; **nnz(L) 1.06e9, flops 5.3e12 under CHOLMOD's ordering**, 2.2x
  and 4.7x below the COLAMD estimate; setup 110.5 s; 1.17 s per iteration. The 96-field program is
  inside cuADMM's reach; run to convergence from 12:23 (`cu_1d_N96_sk`).
- **Correction to the method (12:22).** COLAMD + SYMBFACT on A' (`cr_fill`) bounds CHOLMOD's factor
  from above, by 1.5-11% on the 3-D and 2-D programs and by 2.2x on the 1-D ladder at n = 96.
  Verdicts that rest on it: three 3-D fields (7.31e9) and 1-D n = 128 (5.22e9). Re-measured with
  AMD and nested dissection on A A' (`cr_fill2.m`, the orderings CHOLMOD chooses between):

| dump | A A' entries | nnz(L), AMD | nnz(L), nested dissection | CHOLMOD in cuADMM |
|---|---|---|---|---|
| 1-D, n = 96 | 2.04e8 | 2.16e9 | 1.059e9 (flops 5.287e12) | 1.0588e9 (flops 5.2863e12) |
| 3-D, two fields, stripped | 1.16e8 | 8.57e8 | 7.377e8 (flops 8.78e12) | 7.3766e8 (flops 8.7797e12) |

- Nested dissection on A A' reproduces CHOLMOD's factor exactly on both (CHOLMOD chose it), so
  `cr_fill2` is the measure to use. Against COLAMD on A' it is 1.5% smaller in 3-D and 55% smaller
  on the 1-D ladder.
- 1-D n = 128: forming A A' (12:30–12:34) took MATLAB to 19.6 GB beside the 96-field run, free RAM to
  0.03 GB, and MATLAB died (0xffffffff) before a value; the watchdog (5 s) was too slow again. Not
  repeated while that run holds 17 GB. Three 3-D fields keep the COLAMD bound only: 7.31e9 (3-D
  calibration -1.5%: past 2^31 either way).
- 1-D n = 128, machine free (14:10–14:19): A A' 3.66e8 entries; nnz(L) AMD 4.82e9, nested
  dissection **2.098e9**, 2.3% under 2^31 - 1. The instrumented build (superkeep): A A' in 13.3 s;
  cholmod_analyze counted lnz 2.0984e9 (flops 1.30e13) in 69.5 s but returned no factor; cuADMM
  stopped with "Factorization fails!" (status -4, CHOLMOD_INVALID, set by the factorize call on the
  missing factor, which overwrote analyze's own status). Inferred cause: the supernodal factor's
  storage, padded beyond the 2.098e9 entries, passes the int32 range. The simplicial path
  (upstream) was not tried: about 68 min of factorization (flops / 3.2e9) and 25 GB in WSL.
  (A first attempt at 14:13 crashed in the instrumentation itself: its print read the missing
  factor; fixed in ~/cuADMM_chol and chol_variant_patch.py, 14:16.)

### H-infinity gain, coupled 1-D, 16 fields, 'Q' (10:58–)

`io1d_N16_f50` (the 1-D ladder with w in R^16 on [0,1], z = int x in R^16): m 47,985, Ks [160 400 272 1],
nnz 0.57M, 270,593 variables. MOSEK: optimal, gam 0.182481 (equal to the one-field io1d gain: A is
symmetric, so the gain is that of its largest eigenvalue, 0.5 pi^2, as in io1d), 11 iterations,
382 s, MATLAB peak 22.9 GB.

cuADMM (supernodal build, cap 30,000 iterations; the four-field 2-D run shared the machine): nnz(L)
1.5e7, setup 6.6 s; converged at 24,039 iterations, 906.5 s (0.038 s per iteration), 918 s end to
end; gam 0.18248011 (MOSEK 0.18248145: -7.3e-6 relative), relres 7.2e-7, eta 8.4e-8.

32 fields (`hinf1d_N32`, 11:22–12:11): m 191,713, Ks [320 800 544 1], 1,082,369 variables; nnz(L) 1.0e8,
setup 31.6 s (probe); converged at 18,764 iterations, 2,905.7 s solve, 2,921.9 s end to end; gam
0.18248068 (the exact gain is that of 16 fields and of one: -4.2e-6 against MOSEK's 0.18248145),
relres 6.0e-8, eta 3.8e-9. MOSEK: not run, its dense Schur complement alone is 294 GB.

- **Finding 18.** The gain executive in the 'Q' form converges on cuADMM at scale in 1-D (16 and 32
  coupled fields, m 47,985 and 191,713), as it did for one field (5e-6, nonstab_small). The failures are the 'P' form:
  +0.2% at 30,000 iterations in 1-D, and divergence in 2-D (Finding 13). In 2-D the 'Q' form of
  the gain is not an option as of 11/18: MOSEK returns UNKNOWN on the four 2-D gain rows of the
  example library in every tier (settings_1116/studies_1118/G_gainform.md).

### Coupled 2-D, four fields: cuADMM to convergence (08:52–12:07, `gpu_queue_1`)

`hs2d_N4_f10`, light with dw + 1, supernodal build ('super'): m 49,755, Ks [100 1296 576x4], nnz
13.3M; setup 23.7 s; converged (cuADMM's test) at 48,369 iterations, 11,758.9 s (0.243 s per
iteration; the 1-D runs, MOSEK and the dumps shared the machine at times); 11,816.5 s end to end;
PIETOOLS reads relres 2.0e-6, eta 8.3e-7.

| max(pinf, dinf, gap) below | 1e-2 | 1e-3 | 1e-4 | 1e-5 | 1e-6 (converged) |
|---|---|---|---|---|---|
| iteration, N = 4 | 50 | 200 | 1,200 | 8,100 | 48,369 |
| iteration, N = 2 | 50 | 200 | 1,300 | 8,000 | 48,749 |

- **Finding 19.** On the coupled 2-D ladder, too, the iteration count does not grow with the number
  of fields (48,749 at N = 2, 48,369 at N = 4, the same milestones), but it is 10-12x the 1-D
  count (3,900-4,800). The four-field program, which MOSEK cannot hold here (Finding 15), converged
  in 3.3 h. Its feasibility is not certified: MOSEK did not finish, and cuADMM decides none.

### Coupled 2-D, four fields: size and setup (08:09–08:11, stopped)

`hs2d_N4_f10`, light with dw + 1, the supernodal build ('super'): m 49,755, 3,016,720 variables, Gram
[1296 576x4]; A A' 74M entries; nnz(L) 149M; flops 7.7e11; factorize 15.6 s; 0.23 s per iteration
(it. 150-200). The 2-D factor stays sparse as the fields multiply (149M at m 49,755 against 738M at
m 105,717 for the two-field 3-D program). Stopped at it. 200 to rerun with a 4 h cap (`gpu_queue_1`):
N = 2 needed 48,749 iterations, which here is about 3.1 h.

## Records and cleanup (14:50)

- results/summary.tsv: every run (57 rows) with its GPU, WSL and RAM peaks over its time window
  (`cr_summary.m`). Windows overlap from 08:10 on, when runs shared the machine: a peak there belongs
  to the window, not to one run. ram.log ends at 14:10 (the sampler's 11 h ran out).
- Deleted: the kept problem dumps in %TEMP% (cr_dump_*, about 31 GB) at 14:21 and 14:50.
- Kept: ~/cuADMM_chol in WSL (the supernodal build, wrappers cuadmm_super.sh and
  cuadmm_superkeep.sh; ~/cuADMM untouched). Samplers and watchdog stopped at 14:50.
- Nothing committed; this folder is untracked.

## Corrections (11/29, after the report; from results/summary.tsv and results/chol_*.log)

- **"Iterations unchanged" under 'super' (summary point 5, Finding 11) overstated.** Measured: the
  same factor size from the analysis (cc.lnz) and flops. The time per iteration was compared only
  against a 20-iteration upstream probe (two fields: 0.63 s 'super', 0.75 s upstream): not
  established; see the last section. Iterates: on the one-field stripped program upstream and superkeep
  print identical residuals at iteration 300 (3.49e-03 3.39e-03, gap 3.14e-03). On the two-field
  program 'super' and superkeep already differ at iteration 300 (pinf 8.02e-03 vs 8.34e-03, gap
  4.36e-06 vs 1.15e-05), and no upstream run of that length exists. The effect of the factorization
  choice on the iteration count to convergence is unmeasured. (Measured at 17:25 on one
  program: unchanged; see the last section.)
- **Build of the two-field 3-D program (table above Finding 5): not ~12 min.** t_exec - setup - solve
  = 163 s in the probe (build, conversion, export, import); the dump run took 114 s wall.
- **Finding 3: the 26 GB was not assembly.** It was read at t+216 s, after the ~3 min build, on the
  MOSEK path. The cuADMM path's build and export of the same program (dump_hs3d_N1_P_light,
  07:20-07:23) peaked at 16.9 GB. No two-field light program was built, so "cannot be assembled on
  this workstation" is an extrapolation. Build-and-export peaks, stripped: 4.1 GB (one field),
  13.5 GB (two), 32.0 GB (three).
- **3.2 GFLOP/s (point 4, line "Setup = flops / 3.2e9") uses the COLAMD flop count.** CHOLMOD's own
  count gives 2.85 GFLOP/s (one field: 8.29e11 flops in 290.6 s).

## Installed against supernodal, to convergence (17:25–17:34)

`ab_q2d_N2` (cr_lists): `hs2d_N2_f10`, 'Q' stability form, light, caps as `q2d_N2N4` (tol 1e-6, cap
50,000 iterations); m 13,117, 145,072 variables, nnz(At) 844,096, nnz(L) 8.8e6. Machine otherwise
idle (desktop GPU use 4 GB, 39 GB RAM free). Compared with `ab_compare.sh`.

| build | setup (CUADMM_TIMING init) | solve | converged at | dual objective | relres, eta (PIETOOLS) |
|---|---|---|---|---|---|
| installed (~/cuADMM, simplicial) | 4.6 s | 240.0 s | 7,787 | 2.62112556e-07 | 1.76e-6, 7.68e-7 |
| supernodal copy ('super') | 1.5 s | 244.4 s | 7,787 | 2.62112556e-07 | 1.76e-6, 7.68e-7 |

- Input identical: At.txt, b.txt, C.txt, blk.txt and con_num.txt hash the same in both work folders.
- All 81 printed trace lines (iteration, pinf, dinf, objectives, gap) identical, and identical to the
  supernodal run of the same program at 14:2x (`q2d_N2_cuadmm_super`): cuADMM is deterministic run
  to run on this program.
- Beyond the printed digits: X_opt differs by 1.2e-12 and S_opt by 1.3e-11 (relative 2-norm). y_opt
  differs by 2.2e-4, but ||A'(y_installed - y_super)|| = 2.3e-11 against ||A'||_F ||dy|| = 0.11: the
  difference lies in the null space of A' (this program's equality rows are linearly dependent),
  which the iteration does not see; it uses y only through A'y.
- **Finding 22.** On this program the factorization changes neither the iterates, to printed
  precision, nor the iteration count. Limit: one program, with a small factor (8.8e6 entries). The
  program on which the two supernodal variants diverged by iteration 300 (two 3-D fields, stripped)
  is infeasible, so it cannot be compared at convergence.
- The kept work folders were deleted after the comparison.
- **Time: 'super' was slower overall on this program.** Setup 3.1 s shorter, iterations 4.4 s longer
  (0.03138 against 0.03082 s, +1.8%), total 1.2 s longer. One pair of back-to-back runs; the timing
  spread between repeats is unmeasured (the 14:24 'super' run, 323.5 s for the same iterations, shared
  the GPU with another process: 12.6-15.8 GB in use, 68-98% utilisation in gpu.log). With superkeep
  27% slower than simplicial per iteration on one 3-D field (0.167 against 0.131 s, 300 iterations,
  above), "time per iteration unchanged" (summary point 5, Finding 11) is not established.
  Candidate mechanism, untested: CHOLMOD's relaxed supernodal amalgamation stores explicit zeros in
  L, the conversion to simplicial keeps them (cuADMM sets final_asis and final_super false and leaves
  final_resymbol at its default, false), and every iteration's solve passes over them;
  final_resymbol = true removes them after the conversion. (Measured 18:54: within the run-to-run
  spread; Finding 23.)

## Factorization builds: stored entries and time per iteration (18:54–19:00)

The program of `ab_q2d_N2`, kept (`dump_q2d_N2`); `ab_time.sh dump_q2d_N2 1000 3`: three rounds of
installed (~/cuADMM), 'super' and 'superresym' (~/cuADMM_chol after `chol_resymbol_patch.py`:
supernodal factorization, then CHOLMOD's final_resymbol on the conversion to simplicial), 1,000
iterations each, alternating within each round; machine otherwise idle (desktop GPU use 3.3 GB).
Logs: results/time_dump_q2d_N2_*.log.

| build | entries stored in L | setup (s) | solve, 1,000 it. (s) | per iteration (mean) | total (mean) |
|---|---|---|---|---|---|
| installed (simplicial) | 8.81645e6 (copy in simplicial mode) | 4.61, 4.37, 4.34 | 30.71, 30.33, 30.09 | 30.38 ms | 34.82 s |
| 'super' | 9.46588e6 (+7.4%) | 1.02, 1.01, 1.44 | 30.52, 30.45, 30.20 | 30.39 ms | 31.55 s |
| 'superresym' | 8.81645e6 | 1.03, 1.08, 1.05 | 30.22, 29.96, 30.26 | 30.15 ms | 31.20 s |

- **Finding 23.** The padding is real: the conversion of the supernodal factor keeps 649,430 explicit
  zeros of relaxed amalgamation (7.4% of L), and final_resymbol removes all of them (stored = the
  analysis count) at no measurable setup cost (1.05 s against 1.16 s).
- On this program the padding costs no measurable time: the three per-iteration means differ by
  less than the spread of the installed build over its own three runs (30.09-30.71 s, 2%). The
  +1.8% of the converged pair above lies inside that spread. The supernodal builds are faster in
  total by their setup: 3.3 s ('super') and 3.6 s ('superresym') per run.
- Iterates: the iteration-1,000 trace line is identical in all nine runs.
- Limit: one small program. At about 1 ns per stored entry the solve would be about 9 ms of the
  30 ms iteration; where the solve dominates (3-D, the large 1-D ladder) 'super' would carry its
  padding fraction into every iteration, and that fraction is unmeasured there. 'superresym'
  stores the same L as the installed build, so it cannot carry any.

## Sol, 3-D (11/30, from 00:26)

Maintainer, 11/30 00:15: "run the 3D cases on Sol"; 00:2x, approving the proposed jobs 0-2: "VPN is
back up. I think you can run the jobs concurrently, no?" Not run (proposed as options): MOSEK on the
one-field 'Q' and light 'P' programs; the stripped programs (MOSEK certified one field infeasible,
also at r = 0 and for the gain); three stripped fields (7.3e9 > 2^31).

Setup (00:26-00:35):
- Tree: `git archive HEAD:PIETOOLS` at 362889aa plus this folder's cr_*.m and sol_*.slurm, in
  /scratch/mpeet/pietools/reach_1130 (sha256 equal on both ends; VERSION there).
- cuADMM: the Sol source of 09/21 (/scratch/mpeet/pietools/solvers/cuADMM) equals the workstation
  ~/cuADMM (upstream fcadc30f with cuadmm_exe.patch) except comments and the SuiteSparse paths in
  CMakeLists.txt (38 sources compared with CRs stripped). The copy cuADMM_chol is that source with
  the cholesky_cpu.h of the workstation ~/cuADMM_chol (sha256 00b46484), so CUADMM_CHOL selects the
  same factorizations; wrapper cuadmm_superresym.sh. Sol's SuiteSparse is built without METIS
  (CHOLMOD_PARTITION=OFF), so CHOLMOD orders A A' by AMD alone; the factor count can differ from
  the workstation's (which matched nested dissection, Corrections).
- Billing per hour: job 1 68 CHE (cpu 8 + mem 32 + a100 25 + gres/gpu 3), job 2 80, job 0 12.

| job | Slurm id | script | resources | estimate |
|---|---|---|---|---|
| 0 build cuADMM_chol | 2714050 | sol_build_chol.slurm | 8 cores, 16 GB, 30 min | 5 min |
| 1 one field 'Q', cuADMM (afterok 0) | 2714052 | sol_q3d.slurm, cr_lists 'sol_q3d_N1' | a100, 8 cores, 128 GB, 10 h; cap 12,000 it. | 4.5-6 h |
| 2 two coupled fields 'Q', size | 2714051 | sol_size3d.slurm, cr_lists 'sol_dump3d_N2_Q' + cr_fill | 16 cores, 256 GB, 2.5 h | 1-1.5 h |

### Job 1, first attempt (2714052, 00:39–00:51): the 'Q' wall is an int truncation, not GPU memory

- Node sg025, A100-SXM4-80GB (full device, no MIG), 128 GB, tempdir on scratch. Build + export
  00:39–00:48 (At.txt 6.51 GB; blk "u 1000, s 1000 x 7, s 1600 x 7", m 120,749, nnz(At) 186,091,580,
  vec_len 12,470,100: the workstation program).
- cuADMM: "CUDA API failed at memory.h:270 with error: out of memory (2)", then "cusparseCsr2cscEx2()
  parameter number 15 (d_buffer) had an illegal value: NULL pointer"; nnz(AAt) 0, a diagonal
  "factor", pinf 0.5 at iterations 0 and 50: the workstation failure. GPU memory in use at the
  failure: 427 MiB of 81,920 (nvidia-smi every 30 s; 10,159 MiB after it). Cancelled at 11.6 min.
- **Finding 24.** cuADMM's src/solver.cu:118 allocates the work buffer of cusparseCsr2cscEx2 (the
  CSC-to-CSR transpose of At) with `DeviceDenseVector::allocate(const int gpu_id, const int size,
  bool as_byte)`, passing a size_t. memory.h:270 is the cudaMalloc of that int overload. A buffer
  above 2^31 - 1 bytes wraps to a negative int; Release builds drop its `assert(size >= 0)`;
  `(size + sizeof(T) - 1) / sizeof(T)` promotes it to a size_t near 2^64, and cudaMalloc reports
  out of memory. Measured: the failing line and its overload, a free 80 GB device. Inferred: the
  buffer exceeds 2^31 - 1 bytes at nnz(At) 1.86e8 (the largest program loaded before had 8.9e7).
  So the 11/29 "does not fit the 24 GB GPU" was this truncation; no GPU size removes it.
  The other buffers passed to the int overload (SpMV, SpVV, eigensolver workspaces) are tens of MB
  here; upstream already uses allocate_size_t for the large eigensolver buffer.
- Fix (Sol copy cuADMM_chol only; solver.cu.before_size_t kept): line 118 calls allocate_size_t.
  Rebuilt as 2714200; job 1 resubmitted as 2714201 (afterok). The installed builds (~/cuADMM in WSL,
  solvers/cuADMM on Sol) and SOSTOOLS400/internal/processing/cuadmm_exe.patch are unchanged.

### Job 1, second attempt (2714201, 00:59–01:12): the supernodal analysis fails in int32 under AMD

- The fix holds: A loads (GPU 9,741 MiB in use with the program loaded: the program needs under
  10 GB of GPU memory, so it would fit the 24 GB 4090 too), cholmod_aat 44.5 s, nnz(AAt) 3.50134e8.
- cholmod_analyze (supernodal, superresym) 9.5 s: cc.lnz 1.90985e9, flops 5.18e13, and NO factor
  returned (L NULL, no CHOLMOD message); cholmod_factorize then "argument missing", status -4;
  cuADMM exits ("Factorization fails!"), cr_run records the error and deletes the work folder.
  Log: results/sol_hs3d_N1_Q_cuadmm.log on Sol.
- **Finding 25.** Sol's SuiteSparse was built with CHOLMOD_PARTITION=OFF (09/21), so CHOLMOD orders
  A A' by AMD alone: 1.91e9 entries, 20% above the COLAMD count of the same program (1.589e9,
  fill.tsv) and 89% of 2^31 - 1. The supernodal factor stores more than lnz (the explicit zeros of
  relaxed amalgamation, +7.4% on the 2-D 'Q' program, and the full rectangle of each supernode),
  which plausibly passes 2^31 - 1; inferred, since CHOLMOD printed no status for the analysis.
  The simplicial factor (1.91e9 < 2^31 - 1) would fit, but its setup is flops / 2.85e9 = 5.0 h on
  one core (Sol ~1.2x slower), against an approved run of ~5 h.
- Third attempt (submitted 01:15): SuiteSparse v7.8.3 rebuilt with CHOLMOD_PARTITION=ON into
  solvers/prefix_metis (2714344; solvers/prefix untouched); cuADMM_chol repointed there
  (CMakeLists.txt.before_metis kept) and rebuilt (2714345); cuADMM run directly on the problem files
  kept from 2714052 (sol_q3d_direct.slurm, 2714346; no MATLAB, 96 GB, 60 CHE/h). CHOLMOD's default
  analysis tries METIS after AMD when the fill is high and keeps the smaller factor.
- Spent so far on job 1: 2714052 11.6 min, 2714201 13.3 min at 68 CHE/h, about 28 CHE; builds about 2.

### Job 1, third attempt (2714346, from 01:25): CHOLMOD with METIS factors the one-field 'Q' program

- SuiteSparse with METIS built in 7 min (2714344: the Partition module, cholmod_metis and
  cholmod_nesdis, in libcholmod); cuADMM_chol rebuilt against prefix_metis (2714345; ldd checked).
- Node sg010, A100-SXM4-80GB. Load 2.2 min; cholmod_aat 42.8 s, nnz(AAt) 3.50134e8; analyze 50.4 s
  (AMD, then METIS): **nnz(L) 1.36073e9, flops 2.28e13**, against 1.91e9 and 5.18e13 under AMD
  alone and the COLAMD count 1.589e9; supernodal factorize + conversion + final_resymbol 135.1 s
  (169 GFLOP/s); status 0; stored entries 1.36073e9 (no padding left). Iteration 0 at 249.7 s.
- 1.49 s per iteration (iterations 0-50: 74.3 s): 1.09 ns per factor entry, the workstation rate
  (1.0-1.24), with the GPU eigendecompositions of 7 x 1000 and 7 x 1600 inside it. Residuals at
  iteration 50: pinf 1.8e-3, dinf 3.4e-5, gap 1.3e-6.
- **Finding 26.** The fill-reducing order decides both walls here: nested dissection cuts the factor
  29% and the factorization flops 2.3x against AMD, which puts the program inside int32 for the
  supernodal analysis. Sol's 09/21 SuiteSparse (no METIS) is the wrong library for these programs;
  the workstation's Ubuntu libcholmod has METIS.
- Result (read out 11/30 14:05): COMPLETED, exit 0, 07:04:08, elapsed 5:38:52. cuADMM stopped at
  the 12,000-iteration cap, **not at tolerance** (1e-6): pinf 1.50e-6, dinf 1.10e-6, gap 1.0e-7,
  PSD violation of X 1.7e-13. The 05:15 convergence projection of 03:25 was wrong.
  pinf by iteration: 8.1e-5 at 1,000 (1,901 s), 2.6e-5 at 2,000, 1.2e-5 at 3,000 (5,230 s),
  7.6e-6 at 4,000, 4.9e-6 at 5,000 (8,560 s), 6.9e-6 at 6,000, 2.1e-6 at 9,000, 2.1e-6 at
  11,000, 1.5e-6 at 12,000 (20,220 s): not monotone; a factor 2.2-2.3 per 4,000 iterations from
  4,000 on (7.6e-6, 3.3e-6, 1.5e-6 at 4,000, 8,000, 12,000), so tolerance would need ~2,000 more
  iterations (~1 h; extrapolated). 1.665 s per iteration over iterations 1,000-12,000.
- Peak memory: host MaxRSS 28.6 GiB (sacct, 30,037,500 KiB; Slurm samples every 30 s); GPU
  13,023 MiB (nvidia-smi every 30 s, whole device; cuADMM reports 12,594 MiB after setup).
  GPU utilization 19.7% on average; TotalCPU 5:51 h of 45:11 allocated core-hours, one core busy
  on average: the one-core triangular solves set the pace and the GPU waits.
- Cost: 5.65 h at 60 CHE/h = 339 CHE; job 1 in all (three attempts, builds) about 369 CHE,
  inside the approved estimate (4.5-6 h at 68 CHE/h, 306-408 CHE).
- The solution is kept (tmp/2714052/cr_sol_hs3d_N1_Q: X_opt.txt, S_opt.txt, 07:03) and has not
  been scored by PIETOOLS: the run bypassed MATLAB.

### Workstation builds: size_t fix applied, METIS already present (01:35–01:42)

Maintainer, 01:3x: "apply the METIS and size_t fixes to the workstation build too".
- METIS: the WSL libcholmod (Ubuntu libcholmod5 1:7.12.2, linked by ~/cuADMM and ~/cuADMM_chol)
  embeds METIS (614 SuiteSparse_metis symbols), and CHOLMOD's default analysis tries it: the
  11/29 factor counts matched nested dissection. Nothing to change.
- size_t: src/solver.cu, the CSC-to-CSR buffer through allocate_size_t, with a two-line comment
  (scratchpad size_t_fix.py, which refuses unless the old line occurs once), in ~/cuADMM and
  ~/cuADMM_chol. Rebuilt 01:41 (solver.cu.o and libcuadmm_lib.so newer than the edit); both solve
  the test SDP of cuadmm_install.sh (objective -1.99999953, exact -2).
- SOSTOOLS400/internal/processing/cuadmm_exe.patch: the src/solver.cu section (git diff of
  ~/cuADMM), an entry under Changes and a Log line, in SOSTOOLS terms (grep: no PIETOOLS terms).
  Checked: (a) it reverse-applies on ~/cuADMM, so cuadmm_install.sh reports "applied already";
  (b) on a clean export of fcadc30 it reproduces the six patched files of ~/cuADMM byte for byte;
  (c) the patch of HEAD followed by `git apply --include=src/solver.cu` of the new one gives the
  same six files, so an earlier install upgrades with that one command (cuadmm_install.sh itself
  stops at the apply step on such a tree). Committed 91e64643 (approved 11/30), not pushed.
- Not run on the workstation: a load of an At with >= 1.86e8 nonzeros. The identical change loaded
  one on Sol (2714201, 2714346). On that program the installed (simplicial) build would then factor
  for ~2.2 h (2.28e13 flops at 2.85 GFLOP/s), and the supernodal copy's peak is projected above
  WSL's 31 GB (16 GB simplicial L, ~11 GB supernodal L during the conversion, A A', A).

### Job 2 (2714051, 00:35–02:13): two coupled 3-D fields, 'Q' form, measured

- lib3d_coupled (PIETOOLS_PDE_Ex_3D_Coupled_Heat_Eq at its defaults), 'Q', light (= stripped for
  'Q'): lpi_ineq slacks 7 x 2000 (28.0M) and 7 x 3200 (71.7M), 99,684,000 variables in the
  program; blk "u 4000, s 2000 x 7, s 3200 x 7"; **m 493,339**; vec_len 49,862,200;
  **nnz(At) 745,908,814**. Build 27 min, export 15 min (At.txt 27.1 GB), MATLAB MaxRSS 128.3 GiB.
- cr_fill (COLAMD + SYMBFACT): **nnz(L) 9.515e9** (7.82% of dense lower), flops 3.02e14; read
  855 s, symbolic 2,473 s. Elapsed 1:37:36 at 80 CHE/h: about 130 CHE.
- Against the one-field 'Q' program: m x4.09, nnz(At) x4.01, nnz(L) x5.99 (COLAMD to COLAMD), flops
  x9.2. The projection of 00:15 (m ~480k, nnz(L) ~1e10, from the stripped one-to-two-field growth)
  holds within 3% and 5%.
- **Finding 27.** Two coupled 3-D fields in the 'Q' form are 4.4x past the int32 index range of the
  CHOLMOD inside cuADMM (COLAMD count; METIS cut the one-field count 14% below COLAMD, which would
  leave ~3.8x). Inferred requirements for a cuADMM run: CHOLMOD's int64 interface (cholmod_l_*) in
  cholesky_cpu.h; a simplicial L of 9.5e9 x 16 B = 152 GB (int64 indices) on the host; GPU memory
  ~4x the one-field 9.5 GB; at the one-field rate (1.09 ns per entry, x16/12 for int64 indices)
  ~14 s per iteration on one core, ~31 h for 8,000 iterations. Not attempted.
- The problem files are kept: /scratch/mpeet/pietools/reach_1130/tmp/2714051/cr_sol_dump_lib3d_coupled_Q.

## Head-to-head of GPU first-order solvers on the 2-D 'Q' programs (11/30, 02:37–03:25, paused)

Maintainer: "check which of these first order methods would scale well with size of A ... poor
memory scaling with number of constraints is disqualifying"; then "run the head-to-head on the
2-D Q programs"; "run phase 2 now, don't wait for 4:30"; "always also report peak memory usage";
03:25: "pause and schedule resumption of tests for 2:00PM".

Setup: the programs of q2d_N2N4 exported as cuADMM input files (cr_lists 'h2h_dump_q2d', /bin/true
as the solver; %TEMP%/cr_h2h_q2d_N2, _N4) and converted to SDPA (h2h_cu2sdpa.m; the free block split
into an LP block x = x+ - x-; one-block variant h2h_cu2sdpa1.m for cuHALLaR, which reads one
spectraplex variable). Conversion checked at a random point against At'*svec(X): relative
difference 1.2e-15 (two fields), 1.4e-15 (four); one-block files 1.2e-15. Two fields: m 13,117,
PSD [288 72x4 384 96x4], 400 free; four fields: m 52,454, PSD [576 144x4 768 192x4], 1,600 free;
both c = 0, ||b|| = 1. Scoring (h2h_eval.m): relres = ||At'x - b||/||b|| in cuADMM's coordinates,
and min eig / max eig per PSD block, the same for every solver. Runs: h2h_run.sh (one solver on
the GPU at a time; GPU memory.used every 1 s minus the pre-run reading, whole device under WSL;
host peak from GNU time -v from 03:00).

| run | wall | result | GPU peak above base | host peak |
|---|---|---|---|---|
| cuADMM, two fields | 239.1 s | converged it. 7,787 (setup 4.3 s); relres 1.76e-6, min eig/max -1.3e-11 | +1,401 MiB | (not measured; queued) |
| cuADMM, four fields | 652.5 s | converged it. 7,712 (setup 39.5 s); relres 1.99e-6, -1.4e-11 | +2,027 MiB | (not measured; queued) |
| cuLoRADS, four fields | 720 s (killed) | 600 s of phase I: DIMACS primal infeasibility 2.1e-4, then a re-optimization that ignores timeSecLimit; no solution written | +7,266 MiB | 2,856 MiB |
| CARDAL, four fields | 660 s (killed) | overran -T 600; block-buffered log lost | +816 MiB | 671 MiB (VmHWM) |
| cuHALLaR, four fields | stopped at 3.7 min by the pause | – | – | – |
| first pass, two fields | – | invocation failures: cuLoRADS needs an existing output folder; cuHALLaR reads one PSD block (BoundsError); CARDAL (debug build) CUBLAS_STATUS_MAPPING_ERROR in its Lanczos loop (solver_core_op.cuh:907) | – | – |

- cuADMM reached the cuLoRADS level (pinf 2.1e-4) at 121 s on four fields (it. 900; 1e-5 at 246 s).
  Metric caveat: cuADMM's pinf divides by 1 + ||b||_2, DIMACS by 1 + ||b||_1; the scored rerun
  settles it.
- Trace bounds for cuHALLaR: twice the trace of cuADMM's solution: 29.7741, 41.3598.
- Left (h2h_resume.sh, ~55-65 min): cuHALLaR, cuLoRADS (--reoptLevel 0), CARDAL (line-buffered,
  Release build) on four fields; the three on two fields (CARDAL falls back to the CUDA 13 build);
  cuADMM 50-iteration runs for host peak (dump_sol 0, converged logs kept as *_full). Then
  h2h_import.m scores each saved solution.

### Resumed (14:00:04–14:45:18) and scored

Scheduled resumption: h2h_resume.sh on an idle GPU (3,434 MiB in use by the desktop). Logs, GPU
samples, GNU time files and the saved solutions are copied to h2h_results/; scores in
h2h_results/scores_1130.txt.

Common metric: relres = ||At'x - b||_2 / ||b||_2 with ||b||_2 = 1 on both programs. Each solver's
own primal residual converts to it exactly: cuLoRADS (DIMACS err1, "P Infea 1"), CARDAL ("pres")
and cuHALLaR ("feas") print relres / (1 + ||b||_1), with 1 + ||b||_1 = 9 (two fields) and 12.31
(four); cuADMM prints relres / (1 + ||b||_2) = relres / 2. Checked on every scored point: cuLoRADS
2.268e-3 x 9 = 2.04e-2 and 1.211e-4 x 12.31 = 1.49e-3; cuHALLaR 2.476e-3 x 9 = 2.23e-2 and 9.29e-5 x
12.31 = 1.14e-3; CARDAL absolute residual 9.398e-4 = scored 9.4e-4. Times below are each solver's
own clock (cuADMM's includes its setup, 4.3 s and 39.5 s; the others exclude file reading, under
8 s; CARDAL prints two significant digits). Every returned X is PSD to rounding (factor solvers:
min eig / max eig -1e-16; cuADMM -1.3e-11).

Two fields (m 13,117, nnz(At) 844,096), cap 240 s:

| solver | time to relres 1e-2 / 1e-3 / 1e-4 / 1e-5 | returned point (scored) | wall | GPU peak above base | host peak RSS |
|---|---|---|---|---|---|
| cuADMM | 10 / 20 / 47 / 107 s; converged 238 s | relres 1.76e-6 | 239.1 s | +1,283 MiB | 548 MiB |
| CARDAL | 120 / 246 / – / – s | 9.4e-4, rank 380 | 247.7 s | +491 MiB | 458 MiB |
| cuLoRADS | 25 / 192 / – / – s (best 7.2e-4 at 209 s) | 2.04e-2, rank 100 | 248.3 s | +2,133 MiB | 2,430 MiB |
| cuHALLaR | no per-iteration time in its log | 2.23e-2, rank 34 | 252.3 s | +9,190 MiB | 2,538 MiB |

Four fields (m 52,454, nnz(At) 3,411,752), cap 600 s:

| solver | time to relres 1e-2 / 1e-3 / 1e-4 / 1e-5 | returned point (scored) | wall | GPU peak above base | host peak RSS |
|---|---|---|---|---|---|
| cuADMM | 56 / 73 / 177 / 362 s; converged 648 s | relres 1.99e-6 | 652.5 s | +1,512 MiB | 1,177 MiB |
| CARDAL | 330 / – / – / – s | none written; trace 1.48e-3 at 600 s, rank 416 | 660.1 s (killed) | +695 MiB | 670 MiB |
| cuLoRADS | 102 / – / – / – s | 1.49e-3, rank 111 | 614.0 s | +7,093 MiB | 2,808 MiB |
| cuHALLaR | no per-iteration time in its log | 1.14e-3, rank 66 | 629.2 s | +11,990 MiB | 3,008 MiB |

- cuADMM memory from the 50-iteration runs (14:44, 14:45): its own count is the same in both runs
  (894 and 1,126 MiB after setup, +2 MiB by the end), so the peak is set at setup. The converged
  runs of 02:47 and 02:58 read +1,401 and +2,027 MiB whole-device: other processes add up to
  ~0.5 GB of noise to the whole-device deltas. The CUDA context is ~0.4 GB of every GPU figure.
- **Finding 28.** On both 2-D 'Q' programs cuADMM reaches every residual level first (relres 1e-3
  in 20 s and 73 s, against 192 s or more for the others) and is the only solver below 1e-3 on
  four fields in 600 s, and below 1e-4 on either program. At these sizes the factor of A A' is
  small, so this measures the regime that favours cuADMM; it says nothing where the factor does
  not fit.
- **Finding 29.** CARDAL holds the least memory on both programs: GPU 38-46% of cuADMM, host
  57-84%. cuLoRADS and cuHALLaR hold 1.7-7.9x the GPU memory of cuADMM (Julia binaries: CUDA.jl
  keeps a memory pool, so these are memory held, not the live working set) and 2.4-4.6x its host
  memory (the Julia runtime). Two points per solver cannot separate fixed from proportional cost,
  and no solver is near a limit at these sizes: these programs do not test the memory criterion.
- cuLoRADS is not monotone: two fields reached 7.2e-4 at 209 s and returned 2.0e-2 at 240 s
  (penalty and rank updates).
- CARDAL checks its time limit (CPU clock, clock()) only between outer iterations; an outer
  iteration took 210 s on four fields, so -T 600 ran past the harness kill at 660 s and wrote
  nothing (internal/outer_loop.cuh, check_termination). Its trace value converts exactly, as the
  two-field run shows, so the four-field relres 1.48e-3 stands without the file.
- cuHALLaR reads one spectraplex: the blocks and the split free variables are merged into one
  matrix of order 2,144 (two fields) and 5,888 (four; 3,200 of it the LP diagonal), so its dense
  work scales with the merged order, not with the blocks.
- h2h_import.m corrected (14:50): cuLoRADS stores the factor R of each block (X = R*R'), not X;
  its LP part is stored as values (the factor reading gives relres 11 and 13).
- The test that decides the memory criterion is the 3-D one-field 'Q' program (m 120,749,
  nnz(At) 1.86e8), where cuADMM held 28.6 GiB host and 13.0 GB GPU (2714346). Not run.

## CARDAL on the 3-D one-field 'Q' program (11/30, from 21:17)

Maintainer, 21:1x: "try CARDAL. 10^-6 can count as converged" (on the proposal of 14:50: the test
that decides the memory criterion). Constraint: no runs 22:00-24:00, so tonight only a probe
that ends before 22:00; the convergence run after midnight.

- Program: cr_lists 'h2h_dump_q3d' (hs3d_N1_f10, 'Q', light; /bin/true as the solver), built and
  exported 21:20-21:25 (383 s, MATLAB peak working set 32.7 GB) to %TEMP%/cr_h2h_q3d_N1: m
  120,749, blk "u 1000, s 1000 x 7, s 1600 x 7", At.txt 6,510,544,775 bytes. Against Sol 2714346's
  files: blk.txt and con_num.txt identical (md5), At.txt the same byte count, b.txt equal to the
  17th digit (-0.062499999999999986 here, -0.062499999999999993 on Sol: platform roundoff in the
  normalization). The same program up to roundoff.
- SDPA conversion: h2h_cu2sdpa.sh (new), a streaming mawk version of h2h_cu2sdpa.m, since the
  MATLAB converter holds the 1.86e8 triplets several times and sorts them (estimated 35-45 GB
  peak). On q2d_N2 it reproduces h2h_cu2sdpa.m: header and b identical, the 894,530 entry lines
  identical as sets (CARDAL stores entries as an unsorted coordinate list). On the 3-D program:
  3:13 wall, 7.7 MB peak RSS; ~/h2h/q3d_N1.dat-s, 5.81 GB, 186,640,188 entries (186,091,580
  nonzeros of At plus 548,608 for the second half of the split free block).
- Probe (21:29, h2h_run.sh cardal q3d_N1 1500: -e 1e-6, -T 1500, killed at 1,560 s):
  killed at 21:55 (exit 124, 1,562 s wall) inside outer iteration 17, so no solution written.
  CARDAL stores 371,939,008 nonzeros (both triangles of each off-diagonal entry; 24,922,000
  "active variables" = full n^2 per cone + 2,000 LP), so A takes ~4.5 GB per copy.
  relres (= 17 x pres here: 1 + ||b||_1 = 17, ||b||_2 = 1): 75 at iteration 1, 16 at 250 s
  (iteration 7), 1.1 at 370 s, 3.1 at 690 s, **0.36 at 780 s** (iteration 16, rank
  741, dres 0.42; the last line printed). 24-28 inner iterations per second (2-D four fields:
  450-530). cuADMM on Sol: relres 1e-2 by 324 s, 1e-3 at 905 s.
- **Peak memory: host 15.5 GiB (GNU time, 16,294,976 KiB), of which the SDPA text held in memory
  by CARDAL's reader is 5.4 GiB; GPU +11,601 MiB above the desktop base (15,064 MiB whole
  device).** cuADMM on the same program (Sol 2714346): host 28.6 GiB, GPU 13.0 GB whole device.
- **Finding 30.** CARDAL's memory on this program is set by A: GPU ~2 copies of the symmetrized
  A (2 x 4.5 GB) plus ~2 GB; host the parsed coordinate list plus the file buffer. Both scale
  with nnz(A), not with the factor of A A' that sets cuADMM's host memory (1.36e9 entries here,
  5.99x for 4.09x m at two fields). Inferred for two coupled 3-D fields (nnz(At) 7.46e8, 4.0x):
  GPU ~45 GB (above the 4090's 24 GB, inside an 80 GB A100), host ~60 GB. Not measured.
- **Finding 31.** At equal elapsed time CARDAL is far behind: relres 0.36 at 13 min against
  cuADMM's 1e-3 at 15 min, on GPUs of unequal FP64 throughput (vendor peak: RTX 4090 1.3
  TFLOPS, A100 9.7). Inferred, not profiled: if each inner iteration evaluates A(R R') at every
  stored nonzero (~4e10 flops at rank ~53 per cone), CARDAL is FP64-bound on the 4090, and the
  A100 would run it several times faster.
  **Refuted 12/01 02:26 (Sol 2819611, measured).** The two runs print identical lines through
  iteration 3 (3 inner iterations each, rank 336). Iteration 4 is still at rank 336 but takes
  1,347 inner iterations on the A100 against 1,535 on the 4090. Speeds: iterations 1-3, 22-23
  inner iterations/s on the A100 against 15-16 on the 4090; through iteration 4, 37 against 28.
  The A100 is 1.3-1.45x faster per inner iteration, not ~7x. This is the memory-bandwidth
  signature measured for cuADMM (1.45x, HBM2e 2039 against GDDR6X 1008 GB/s), not FP64. From
  iteration 5 the ranks differ (random augmentation: 538 against 560).
- Convergence run scheduled for 00:05 12/01 (one-shot session cron 10068bc3): KILL_MARGIN=5400
  h2h_run.sh cardal q3d_N1 16200 (-T 4.5 h, hard kill 6 h, ends by ~06:10). h2h_run.sh: the
  CARDAL kill margin is now KILL_MARGIN (default 60 s).
- 00:05: not started. Another session's MATLAB queues (settings_1116/nd_settings_1130:
  batch_w1, batch_w2, batch_q1, batch_q2, all started 23:59-00:07) were running. Probe files
  renamed cardal_q3d_N1_probe.*. While checking, found that their run_study.sh watches every
  study3d MATLAB, so the parallel queues block each other and would have killed each other's
  runs from ~00:25. Reported to that session, which cut the queues at 00:09:58 and fixed the
  match. From 00:11 the run is gated by the scratchpad script cardal_wait.sh (with busy.ps1). It
  starts the same command once there has been no MATLAB -batch process and no queue shell for 10
  consecutive minutes and the GPU is idle. No start after 05:00.
- 00:13, agreed with that session: its single chain (batch_chain.sh, about 40 1-D and 2-D cases,
  one MATLAB at a time, at most 20 GB each) ends about 01:15, then batch_chain2.sh (9 cases;
  its waiting shell from 00:12:50 counts as busy, so no gap opens the gate) ends about 01:30. It
  starts no local MATLAB before 08:00 without messaging first, and its 3-D cases run on Sol.
  Expected CARDAL start ~01:40, end by ~07:40 (hard stop at 6 h). At 00:12: 36.3 GB of 63.7 GB
  free, the chain's MATLAB at 7.2 GB. 00:48 update from that session: the maintainer redirected
  the wave study at 00:05, and chains 3-5 (2-D gain cases, up to 6 min each) were added. Local
  end ~02:30, all in waiting shells batch_chain2-5.sh that keep the gate closed. CARDAL from
  ~02:40; it ends between ~07:10 (-T) and 08:40 (hard stop). That session was told to check
  for CARDAL before any local MATLAB after 08:00.
- 01:50, from that session: the maintainer (directing it since 00:05) added verification of the
  fixed gain executive and a subagent building 2-D plate examples here. Up to two MATLABs at
  20 GB each, likely until 04:00 or later. Not run alongside them: at 01:52, 36.7 GB was free with
  a 4.4 GB MATLAB, so ~22.6 GB is in use outside both studies. Two capped MATLABs plus CARDAL
  (15.5 GiB resident plus up to the 5.8 GB file in the WSL page cache) come to ~82 GB, against
  63.7 GB. The 10-minute idle gate was stopped (watcher bash PID 157452 killed, no CARDAL
  started), since the subagent's gaps between runs could open it. CARDAL now starts on that
  session's message that its local MATLAB work is done for the night, if the message comes
  before 05:00.
- 01:55, maintainer: "run CARDAL on Sol". The workstation run is cancelled, and that session
  was told. Sol folder /scratch/mpeet/pietools/reach_1130/cardal:
  - Build job sol_cardal_build.slurm (2819609; 8 cores, 32G, no GPU). Source is CARDAL
    a4347f3f by git archive (sha256 542a6f2f...), the commit of the workstation build_rel. The
    workstation tree also carries a 09/20 edit of src/solver_state.cu that postdates build_rel
    and changes only how the factor of a problem without LP or free variables is reported; it
    is left out. Configuration: Release, MPI off, sm_80, matio off (SDPA input), QUBO off;
    gcc 13.4.0, nvhpc 25.7 (CUDA 12.9), cmake 3.30.2.
  - Conversion job sol_cardal_conv.slurm (2819610; 1 core, 8G): h2h_cu2sdpa.sh, now with
    $AWK (Sol has gawk only), applied to job 2714346's own input
    (tmp/2714052/cr_sol_hs3d_N1_Q), so CARDAL and cuADMM read the same files. Workstation
    file for comparison: 186,640,193 lines; md5 of lines 2-4 c416d797..., of the b line
    4ae8412e..., of the entries 03c76631....
  - GPU job sol_cardal_q3d.slurm (2819611; public, a100, 2 cores, 32G, 6:20 limit), after both
    succeed: -e 1e-6 -T 16200, timeout 21600 s, GNU time for the host peak, nvidia-smi on the
    allocated GPU every second.
  - Billing 2 + 8 + 25 (a100) + 3 (gpu) = 38 CHE/h, so at most ~232 CHE at the 6 h kill, plus
    ~2 CHE for the build and conversion. The maintainer approved it at the quoted ~200-240 CHE.
  - Build: 19 s on sc006, all libraries resolved (cudart and math libs of CUDA 12.9, libstdc++
    of gcc 13.4.0). Conversion: 18:12 wall with gawk, 4.4 MB peak RSS, 5,807,056,545 bytes,
    186,640,193 lines. md5 of the header lines 2-4 and of all 186,640,188 entry lines equal the
    workstation conversion's, so A is identical. b differs in 311 of 120,749 entries, by at most
    2.78e-17, ||db||_2 1.47e-16 (||b||_2 = 1).
  - GPU job 2819611 started 02:18:15 on sg011.
- Result (read 07:08): COMPLETED, exit 0, elapsed 4:41:33 (16,888 s). CARDAL stopped on its time
  limit (TIME_LIMIT; -T is checked between outer iterations, so after iteration 23 at 16,556 s of
  its clock; 332 s before iteration 1 for the 5.8 GB read and the 95 s rescaling). 23 outer and
  474,143 inner iterations, rank 696 (43-53 per cone). **relres 3.89e-3** (its summary: absolute
  primal residual 3.887e-3 = 17 x relative 2.287e-4). Dual residual not evaluated at the end
  (1e+30 printed; 1.1e-2 at iteration 22). pobj 0 (c = 0).
- relres (17 x pres) by outer iteration, CARDAL's clock: 0.95 at 720 s (16), 0.36 at 1,600 s
  (18), 2.4e-2 at 3,900 s (19), 1.2e-2 at 7,100 s (20), 7.3e-3 at 10,000 s (21), 5.1e-3 at
  13,000 s (22), 3.9e-3 at 16,556 s (23). First below 1e-1 at 3,900 s, below 1e-2 at 10,000 s;
  1e-3 not reached. cuADMM (2714346): 1e-2 by 324 s, 1e-3 at 905 s, 1e-4 at 2,234 s, 1.7e-5 at
  6,397 s, 3e-6 at 16,389 s. CARDAL takes ~31x cuADMM's time to 1e-2 and ends ~1,300x above
  cuADMM's relres at equal elapsed time.
- Why it stalls (log and source): outer iterations 20-23 ran 90,000 inner iterations each, so
  every L-BFGS solve in them stopped at its cap (3 middle iterations x 30,000:
  internal/outer_loop.cuh max_middle_iters = 3, inner_solvers.cuh bound inner_iterations_limit).
  rho stayed 650 from iteration 17: rho grows only when the LANCELOT gate fails
  (outer_loop.cuh:286-308; the suppression applies below 1e-6 only), so the gate passed at
  iterations 18-23. pres fell by 0.52, 0.59, 0.70, 0.77 per outer iteration of ~3,100 s (29 inner
  iterations/s). At 0.77 per 3,100 s, relres 1.7e-5 needs ~21 more outer iterations, ~18 h
  (extrapolated; the ratio was rising).
- Peak memory: host 15.7 GiB (sacct MaxRSS 16,425,708 KiB; GNU time 15,989 MiB); GPU 14,759 MiB
  whole device at 4.3 min (setup; base 0), then 11,137-11,201 MiB from 10 min to exit; GPU
  utilization 100% (nvidia-smi every second). cuADMM 2714346: host 28.6 GiB, GPU 13,023 MiB,
  utilization 19.7%. CARDAL / cuADMM: host 55%, GPU 113% at peak, 86% steady.
- Score (sol_cardal_score.slurm, 2884444, 07:12-07:20; h2h_import -> h2h_eval against 2714346's
  input files): **CARDAL relres 3.89e-3**, worst min eig / max eig -1.46e-15; **cuADMM X_opt
  relres 2.99e-6**, worst -1.68e-10, trace 4.872. Each equals the conversion of the solver's own
  trace (17 x pres; 2 x pinf 1.50e-6). 8:00 wall, peak RSS 12.9 GiB (GNU time); one At.txt parse
  per score, ~226 s each.
- Billing: 2819611 38 CHE/h x 4.69 h = 178.3; build 0.1; conversion 1.0; scoring 1.5 (11 CHE/h).
  Total 180.8 CHE of the approved ~234.
- **Finding 32.** On the one-field 3-D 'Q' program CARDAL saves memory on the host only and fails
  on accuracy. Host 55% of cuADMM (no factor of A A'); GPU 86-113% of cuADMM (both hold A on the
  device, Finding 30). In 4.6 h on an A100 it reaches relres 3.89e-3, a level cuADMM passed
  before 905 s; from outer iteration 20 every L-BFGS solve runs to its cap. The 2-D ranking
  (CARDAL GPU 38-46% of cuADMM) does not carry to 3-D.
