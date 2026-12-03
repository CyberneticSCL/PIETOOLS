#!/bin/bash
# h2h_chain2.sh: the two-field runs of CARDAL, cuLoRADS and cuHALLaR again
# with the fixed invocations of h2h_run.sh (02:52), after h2h_chain.sh ends.
# CARDAL: if the Release build fails, the CUDA 13 build.
H=~/h2h
until grep -q "H2H CHAIN DONE" $H/chain.log; do sleep 15; done
echo "H2H CHAIN2 START $(date +%T)"
bash $H/h2h_run.sh cardal q2d_N2 240
if grep -q "CUBLAS_STATUS\|error" $H/cardal_q2d_N2.log; then
    echo "H2H cardal q2d_N2: Release build failed ($(grep -m1 -o 'CUBLAS_STATUS_[A-Z_]*\|error[^.]*' $H/cardal_q2d_N2.log)); CUDA 13 build"
    CARDAL_BIN=$HOME/solvers/CARDAL/build13/cardal bash $H/h2h_run.sh cardal q2d_N2 240
fi
bash $H/h2h_run.sh culorads q2d_N2 240
TAU=/mnt/c/Users/mpeet/AppData/Local/Temp/claude/363c499c6332a503/a69ac9db-6cc4-4fd1-9dcb-b003878763dd/scratchpad/h2h
bash $H/h2h_run.sh cuhallar q2d_N2 240 --trace_bound $(tr -d '\r\n ' < $TAU/tau_q2d_N2.txt)
echo "H2H CHAIN2 DONE $(date +%T)"
