#!/bin/bash
# chain_acc_a.sh (after chain13b): library-path acceptance of examples 77
# and 80 (libcheck: the example file, its flags and st, convert,
# PIETOOLS_auto_execute), written to acceptance.csv.
P="C:/Users/mpeet/OneDrive/Documents/GitHub/PIETOOLS/PIETOOLS/cleaning/private/settings_1116/nd_settings_1130/plates"
cd "$P" || exit 1
while ps -ef | grep -v grep | grep -qE "chain13b.sh"; do sleep 15; done
echo "chain_acc_a start $(date)" >> chain.log
bash "$P/run_lib.sh" acceptance lib_accept_a.csv 2400 30 >> chain.log 2>&1
echo "chain_acc_a end $(date)" >> chain.log
