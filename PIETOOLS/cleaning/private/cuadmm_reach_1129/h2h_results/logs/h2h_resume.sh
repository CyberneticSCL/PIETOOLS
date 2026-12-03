#!/bin/bash
# h2h_resume.sh: the head-to-head runs left at the 03:25 pause of 11/30/2026
# (maintainer: "pause and schedule resumption of tests for 2:00PM"), in
# sequence on the workstation GPU, with the fixed invocations of h2h_run.sh.
# Estimated 55-65 min. Result lines start with H2H (log: ~/h2h/resume.log).
H=~/h2h
tau() { tr -d '\r\n ' < $H/tau_$1.txt; }
echo "H2H RESUME START $(date +%T)"
# four fields: cuHALLaR (stopped by the pause at 3.7 min), cuLoRADS with
# re-optimization off (the 03:09 run was killed unsaved), CARDAL with a
# line-buffered log (the 02:59 run overran -T and lost its log)
bash $H/h2h_run.sh cuhallar q2d_N4 600 --trace_bound $(tau q2d_N4)
mv -n $H/culorads_q2d_N4.log $H/culorads_q2d_N4_reopt4.log
bash $H/h2h_run.sh culorads q2d_N4 600
mv -n $H/cardal_q2d_N4.log $H/cardal_q2d_N4_unbuffered.log
bash $H/h2h_run.sh cardal q2d_N4 600
# two fields: the three again (the 02:47 pass failed on invocation)
for f in cardal culorads cuhallar; do mv -n $H/${f}_q2d_N2.log $H/${f}_q2d_N2_first.log; done
bash $H/h2h_run.sh cardal q2d_N2 240
if grep -q "CUBLAS_STATUS\|rror" $H/cardal_q2d_N2.log; then
    echo "H2H cardal q2d_N2: Release build failed; CUDA 13 build"
    mv $H/cardal_q2d_N2.log $H/cardal_q2d_N2_rel.log
    CARDAL_BIN=$HOME/solvers/CARDAL/build13/cardal bash $H/h2h_run.sh cardal q2d_N2 240
fi
bash $H/h2h_run.sh culorads q2d_N2 240
bash $H/h2h_run.sh cuhallar q2d_N2 240 --trace_bound $(tau q2d_N2)
# cuADMM's host peak (set at setup): 50 iterations, solution not written;
# the converged runs' logs kept as *_full
for p in q2d_N2 q2d_N4; do
    for e in log gpu; do mv -n $H/cuadmm_$p.$e $H/cuadmm_${p}_full.$e; done
    CUADMM_MAXIT=50 CUADMM_DUMP=0 bash $H/h2h_run.sh cuadmm $p 300
done
echo "H2H RESUME DONE $(date +%T)"
