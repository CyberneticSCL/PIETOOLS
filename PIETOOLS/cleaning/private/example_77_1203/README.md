# Example 77: slack lift dD = 1 – 12/03/2026

Request (maintainer, 12/03): "apply dD = 1 to example 77" (PIETOOLS_PDE_Ex_2D_Plate_Eq_Hinged, the proposal of
settings_search_1202 and recert_1202). Applied (edit77.pl): st.lpi.ineq.dD = 1 in place of 0 ((was) kept), the
memory line of the new settings (about 12 GB), header log entry. Tested on the export of ndopvar b4924d60 (example
77 and the executives as at c4557f5e); the working copy keeps its LF line endings.

| Run | Result | Variables, rows | Time | Peak |
|---|---|---|---|---|
| library path, stability 'Q' | **certified**, eta 1.8e-8 | 288,324, 13,629 | 47 s solve | 12.16 GB (both tests) |
| library path, gain 'Q' (minimization) | optimal 0.2230739, eta 7.4e-7: refused | 1,449,945, 21,021 | 561 s solve | (same run) |
| gain with the bound fixed at +1 %, Q free (rc77.m) | **certified** 0.22530464: optimal, eta 5.3e-8, residual 3.0e-7, feasratio 1.05 | 1,449,944, 21,020 | 255 s | 9.85 GB |

As on 12/02: the certified gain bound is 0.22530 (modal 0.21612), reached by fixing the bound 1 % above the minimum
of the example run; the example run itself reports 0.2230739 with eta 7.4e-7. At dD 0 the same check passed the eta
gate only (0.24367 at +0.1 %, feasratio 0.42).
