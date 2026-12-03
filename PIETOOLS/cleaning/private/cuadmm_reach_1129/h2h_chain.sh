#!/bin/bash
# h2h_chain.sh: the head-to-head runs of 11/30/2026 after the cuADMM
# two-field baseline, in sequence (one solver on the GPU at a time). Caps:
# 240 s on the two-field program (cuADMM's solve to 1e-6 there), 600 s on
# the four-field one. cuHALLaR needs a trace bound; it is read from
# tau_<PROG>.txt, written from cuADMM's solution (H2H_EVAL), waiting up to
# 30 min for the file.
H=~/h2h
TAU=/mnt/c/Users/mpeet/AppData/Local/Temp/claude/363c499c6332a503/a69ac9db-6cc4-4fd1-9dcb-b003878763dd/scratchpad/h2h
run() { bash $H/h2h_run.sh "$@"; }
tau() { local f=$TAU/tau_$1.txt i
        for i in $(seq 1 180); do [ -s $f ] && { tr -d '\r\n ' < $f; return; }; sleep 10; done; }
echo "H2H CHAIN START $(date +%T)"
run cardal   q2d_N2 240
run culorads q2d_N2 240
t=$(tau q2d_N2)
if [ -n "$t" ]; then run cuhallar q2d_N2 240 --trace_bound $t; else echo "H2H cuhallar q2d_N2 skipped: no trace bound"; fi
run cuadmm   q2d_N4 900
run cardal   q2d_N4 600
run culorads q2d_N4 600
t=$(tau q2d_N4)
if [ -n "$t" ]; then run cuhallar q2d_N4 600 --trace_bound $t; else echo "H2H cuhallar q2d_N4 skipped: no trace bound"; fi
echo "H2H CHAIN DONE $(date +%T)"
