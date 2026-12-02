# Closing the 3-D settings – plan of 11/30/2026

Maintainer, 11/30: "So the 3D settings question is still open? The settings in the examples don't
seem to have been optimized. We need to close this. First add a couple more representative PDEs
which are not the heat equation. Also test Hinf gains. Maybe add a controller synthesis and
observer synthesis test. Then do the optimization. Use Sol as necessary, but ideally basic 1 PDE
stability tests and probably Hinf gain should run on this workstation at light settings."

State at HEAD 91e64643 (storage_row_4d_1124/NOTE_4D_PIPELINE.md, section "3-D tiers at HEAD"):
the 3-D examples 53–55 are diffusion types, stability only, shipped with the stripped tier;
light on the mixed-condition example 53 is m 41,951 (about 44 GB here), on the all-Dirichlet heat
m 105,850 (Sol only); heavy 29.2M variables. Controllers refuse two or more variables; the
H-infinity estimator runs in N-D and returns P and Z without a gain.

## Phases

1. **Plants.** Three new 3-D library examples (new files, no markers): a damped wave equation
   (hyperbolic, two states, stability and H-infinity gain), a transport equation with reaction
   (first order, nilpotent semigroup: stability reach in the reaction coefficient), and a
   reaction–diffusion equation with a distributed disturbance (H-infinity gain, exact static
   gain by the modal series; positive system, so the H-infinity norm is the static gain).
   Library index: cases 73–75, n_examples 75. References computed before any LPI.
2. **Matrix on this workstation** (one MATLAB slot; each run under 20 min, 24 GB watchdog):
   plants 53, 54, 55, 73, 74, 75; executives stability 'P' and 'Q', Hinf_gain 'P',
   Hinf_estimator; tiers stripped, light, heavy and variants of the light 3-D entries
   (lift raise dD, weight floor, cap_delta, storage lengths, deg_Q, term set). Record per run:
   certificate estimate, SDP variables, m, build and solve time, peak memory, verdict or gain
   against the reference.
3. **Sol** for what exceeds the workstation (m above about 45k): the accuracy ceiling of heavy
   and the light candidates that do not fit, each job sized from the Schur model
   (25 bytes per m²) and the 10/30–11/17 timings.
4. **Entries.** Choose the 3-D entries of stripped, light and heavy from the matrix: light
   must certify stability of each one-field plant and bound its H-infinity gain on this
   workstation; set each example's shipped st; extend test_executives with 3-D checks; run
   libcheck on the 3-D rows; report; hold every commit for the maintainer.
5. **Synthesis.** Observer: PIETOOLS_Hinf_estimator on a 3-D plant with a sensed output (runs,
   no gain extraction). Controller: the executive refuses nv >= 2; feasibility of lifting the
   guard tested in 2-D first on a scratch copy (TEST 1-D BEFORE 2-D), reported, not shipped.

Records: this folder (RESULTS.md, run logs, harness). Decisions for the maintainer are listed
in DECISIONS.md as they arise.
