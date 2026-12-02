#!/bin/bash
# chain_acc_bc.sh (after chain_acc_a): library-path acceptance of example 78
# (estimator, shaped velocity sensor, weight b16) and 79 (controller, velocity
# output, weight b16), each with a 60-min cap, written to acceptance.csv.
P="C:/Users/mpeet/OneDrive/Documents/GitHub/PIETOOLS/PIETOOLS/cleaning/private/settings_1116/nd_settings_1130/plates"
cd "$P" || exit 1
while ps -ef | grep -v grep | grep -qE "chain_acc_a.sh"; do sleep 15; done
echo "chain_acc_bc start $(date)" >> chain.log
bash "$P/run_lib.sh" acceptance lib_accept_b.csv 3600 30 >> chain.log 2>&1
bash "$P/run_lib.sh" acceptance lib_accept_c.csv 3600 30 >> chain.log 2>&1
echo "chain_acc_bc end $(date)" >> chain.log
