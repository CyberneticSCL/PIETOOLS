# Examples 69 and 70 in the mixed position-strain forms – 12/03/2026

Request (maintainer, 12/03 02:20): "apply the 69 and 70 mixed forms" – the forms '69mix2' and '70mix' certified
on 11/20 through worktree copies only (problem_cases_1120: pc_lib69_edit.pl, pc_lib70_edit.pl, REPORT section 2
item 9). The scripts no longer match the files (lpisettings_sop -> lpisettings on 11/28), so the same rewrite is
applied by tools/edit6970.pl to the current files: the PDE block replaced (old block kept as (was)), a body
comment on the states, st.lpi.ineq.dD = 0, the memory line, a header log entry. Help text unchanged: the model it
states is the same system.

The forms: 69, e1 = u_{s1} a state, u of order (0,2), e1 of order (1,2), e1(t,0,s2) = -w_{s1}(t,0,s2),
e1 = 0 at s2 = 0, 1; 70, e2 = phi_{s2} a state, phi of order (2,0), e2 of order (0,1), e2(t,s1,0) = -eta(t,s1).
Each drops the Dirichlet condition of the position in the strain direction (u(t,1,s2), phi(t,s1,1)); the velocity
condition there holds it at its initial value, and every solution of the form as written, with the strain
appended, solves the mixed form (11/20 REPORT item 9), so the certificate covers the example as written.

Tree: export of ndopvar b4924d60 (69 and 70 unchanged to f278b0b7); the edited files tested there and copied into
the main checkout byte for byte. Acceptance: library path + eta gate (tools/lc_eta.m). Peak = MATLAB working set.

| Case | Result | Variables, rows | Time | Peak |
|---|---|---|---|---|
| 69 as shipped (12/02 mem1202) | infeasible at dw 0 | – | – | – |
| 69 mixed, dD 0 | **certified**, eta 4.3e-8 | 267,060, 23,714 | 66-78 s | 7.41 GB |
| 69 mixed, default dD | certified, eta 7.9e-8 | 1,150,980, 54,558 | 1,020 s | ~29 GB (run peak) |
| 69 mixed, dD 0, epneg 0.1 (control) | infeasible at dw 0 (the dw 1 pass stopped by the 15-min cap) | 267,060 | 98 s | – |
| 70 as shipped (12/02) | not certified | – | – | – |
| 70 mixed, dD 0 | **certified**, eta 7.1e-10 | 187,116, 14,833 | 32-47 s | 3.96 GB |
| 70 mixed, default dD | stopped by the 19-min cap | – | – | – |
| 70 mixed, dD 0, epneg 0.1 (control) | infeasible at dw 0 and dw 1 | 187,116; 1,288,544 | 371 s | – |

Both examples are stable but not exponentially stable (their headers), so a decay rate must fail: it does. The
a posteriori check (post_verify) on the certified 69 solve did not finish within the 19-min window (24 GB);
not repeated.

Applied (uncommitted): PIETOOLS_PDE_Ex_Wave_Heat_Transmission_2D_Batty.m (memory line about 7 GB) and
PIETOOLS_PDE_Ex_2D_Wave_Acoustic_Boundary_Beale.m (about 4 GB), Mixed_Domain_Examples. No other code reads their
states; the library case comments state the model, unchanged.
