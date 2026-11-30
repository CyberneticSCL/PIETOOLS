# PIESIM_input_check, 11/30/2026 – dimension check and 2-D PIE input

**Change** (uncommitted when written) to `PIESIM/PIESIM_routines/PIESIM_Setup/PIESIM_input_check.m`, at
HEAD 91e64643.

1. **PDE branch.** A PDE in 3 or more spatial variables is an error: "PIESIM simulates PDEs in at most 2
   spatial variables; this PDE has n." It used to stop with `Unrecognized field name "nx"`.
2. **PIE branch, 2-D PIEs.** It used to stop with `Unrecognized field name "Q1"`: the output counts were read
   from Q1, and only 1-D sizes were set. Now:
   - `nr0` and `no0` come from the R rows of `dim`;
   - in 2-D, `nx`, `ny` and `n` come from `x_tab`;
   - in 2-D, the distributed outputs (`nrx`, `nry`, `nr2`, `nox`, `noy`, `no2`) come from rows 2–4 of `dim`;
   - `N` is 1 × 2 in 2-D;
   - `uinput.dom = PIE.dom`;
   - the local `nx` counts all PDE states.

**Tests** (MATLAB R2025b). `headfile/` holds the HEAD version of the file, for the before/after runs.

| Script | Result file | Result |
|---|---|---|
| `dim3_probe.m` | `before.txt`, `after2.txt` | 3-D and 4-D heat PDE: the "nx" error becomes the new message. 3-D PIE: the `pie2piesim` error, unchanged |
| `paths_probe.m`, `paths_head.m` | `paths_after.txt`, `paths_head.txt` | DDE (manual Ch. 6), 1-D PDE and PIE, 2-D PDE run. The 2-D PIE fails with the HEAD file as well |
| `test2d.m` | `test2d_after.txt` | 32 of 32 2-D library examples: sizes and `dom` of the PIE branch equal those of the PDE branch. 10 of 10 without inputs: `PIESIM(PIE)` equals `PIESIM(PDE)` exactly. A scalar N becomes [N N] |
| `test1d_run.m`, `test1d_cmp.m` | `test1d_cmp.txt` | 41 of 41 1-D library PIEs (nonzero initial conditions, input signal `'sin'`): solution and grid `isequaln`, HEAD against edited |
| `lib_sweep.m` | `after_fix2d_sweep.txt` | 73 of 73 library examples run |
| `test2d_inputs.m` | `test2d_inputs.txt` | 32 of 32 2-D library examples, 22 with inputs (up to 9, with corner values; edge, distributed and non-separable inputs): `PIESIM(PIE)` equals `PIESIM(PDE)` exactly (difference 0) in the final states, time histories, observed and regulated outputs, and the grids |

**How `test2d_inputs.m` works.**

- The PDE path runs with `capture/PIESIM_initial_setup.m` first on the path: the live file plus one `assignin`
  line before the inputs become function handles.
- That copy records the initial conditions and inputs the PDE path builds: fundamental-state initial conditions,
  corner values as extra inputs, and spatial parts differentiated.
- The PIE path then receives the PIE that PIESIM converts from the PDE returned by `PIESIM_input_check`, with
  those initial conditions and inputs as sym.

Run the scripts from this folder; they add the main checkout to the path by absolute path.

**Pitfall.** Calling `clear functions` to switch file versions inside one MATLAB session broke the symbolic
initial conditions ("Invalid operand"). Compare versions in separate MATLAB processes.
