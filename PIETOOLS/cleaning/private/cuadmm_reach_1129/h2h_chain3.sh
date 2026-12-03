#!/bin/bash
# h2h_chain3.sh: after h2h_chain2.sh, the four-field cuLoRADS run again with
# --reoptLevel 0 (h2h_run.sh, 03:22), so it stops at its limit and writes its solution.
H=~/h2h
until grep -q "H2H CHAIN2 DONE" $H/chain2.log 2>/dev/null; do sleep 15; done
echo "H2H CHAIN3 START $(date +%T)"
mv $H/culorads_q2d_N4.log $H/culorads_q2d_N4_reopt4.log 2>/dev/null
bash $H/h2h_run.sh culorads q2d_N4 600
echo "H2H CHAIN3 DONE $(date +%T)"
