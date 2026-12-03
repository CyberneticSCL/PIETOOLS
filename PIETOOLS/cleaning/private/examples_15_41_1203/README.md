# Examples 15 and 41: patched and certified – 12/03/2026

Request (maintainer, 12/03 02:00): "OK patch and certify" (optional_15_primal_Q.patch, optional_41_form_P.patch of
settings_rerun_1121/patches). For 41, after the measurements below: "set =true, but put different settings in each
path. For False, make a note that the resulting certificate may read as marginal but can be verified a posteriori.
But memory estimates for both".

Tree: export of ndopvar HEAD b4924d60 (the main checkout carries another session's uncommitted get_lift_degs.m);
the edited files were tested there and then copied into the main checkout byte for byte (cmp). Acceptance: the
library path (libcheck_st: example file, its st, convert, PIETOOLS_auto_execute) plus the eta gate – status optimal
and eta <= 1e-7 – read from info.aux.hist (tools/lc_eta.m). Peak memory: working set of the MATLAB process.

| Case | Test | Result | Variables, rows | Peak |
|---|---|---|---|---|
| 15 as shipped | dual 'Qd', veryheavy, dD 0 | optimal, eta 6.0e-7: refused | 74,593, 6,765 | – |
| 15 patched | primal 'Q', deg_Q{1} [0 1 1] | **certified**, eta 1.15e-9 | 3,229, 818 | – |
| 41 as shipped | 'Q' light, the parser's delay expansion | unknown (divergent) at dw 0-2: refused | 19,776, 797 | – |
| 41, approved patch | 'P', reduced storage | infeasible at dw 0, unknown (divergent) at dw 1 | 324, 64 | – |
| 41, patch + expand_delays = true | 'P' | unknown (divergent) | 1,604, 73 | – |
| 41, expand_delays = true | 'Q' light | **certified**, eta 1.95e-10 | 2,496, 199 | 1.37 GB |
| 41, the same + st.eppos 1e-2 (11/20) | 'Q' light | certified, eta 1.96e-10 | 2,496, 199 | – |
| 41 final, expand_delays = false branch | 'P', reduced storage | unknown (divergent); post_verify (storage fixed, slack alone) **certified**, eta 3.4e-9, 320 variables; shifted by 10: infeasible | 324, 64 | 1.34 GB |

Applied (uncommitted):
- PIETOOLS_PDE_Ex_Timoshenko_Beam_2.m: stability = 1 in place of stability_dual = 1 ((was) kept), st.sop.deg_Q{1} =
  [0 1 1], header log entry (tools/patch1541.pl 15).
- PIETOOLS_PDE_Ex_Heat_Eq_w_Delayed_Boundary_Input.m: expand_delays = true ((was) kept); st light with the memory
  line (about 1 GB); under expand_delays = false, form 'P', len_com{1} 0, len_sos{1} [1;2;0], max_raise_feas
  [1 1 0], the note that the result may read as unknown and can be verified a posteriori, and its memory line
  (about 1 GB); header log entry (tools/edit41.pl FILE 1 1).

Final check from the final files (logs/diary_final.log): 15 certified, 41 certified, the false branch as in the
table. testing_codes/private/converters/tests/test_convert_PIETOOLS_PDE_static_constraint.m (builds example 15)
passes. No other code reads the flags of either example.
