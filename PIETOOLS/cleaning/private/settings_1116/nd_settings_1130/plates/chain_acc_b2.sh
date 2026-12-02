#!/bin/bash
# chain_acc_b2.sh (after chain_acc_bc): example 78 again through the library
# path, with the weight unscaled (b = s1(1-s1)s2(1-s2); the velocity-output
# estimator certified at that scale with y = int v), 60-min cap; the row
# supersedes the b16 row of 78 in acceptance.csv (libcheck_redo.txt).
P="C:/Users/mpeet/OneDrive/Documents/GitHub/PIETOOLS/PIETOOLS/cleaning/private/settings_1116/nd_settings_1130/plates"
cd "$P" || exit 1
while ps -ef | grep -v grep | grep -qE "chain_acc_bc.sh"; do sleep 15; done
echo "chain_acc_b2 start $(date)" >> chain.log
bash "$P/run_lib.sh" acceptance lib_accept_b.csv 3600 30 >> chain.log 2>&1
rm -f "$P/libcheck_redo.txt"
echo "chain_acc_b2 end $(date)" >> chain.log
