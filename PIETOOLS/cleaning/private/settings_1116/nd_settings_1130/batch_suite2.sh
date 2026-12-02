#!/bin/bash
# batch_suite2.sh: test_executives(false) after the H2-norm revert (after chain 12)
ROOT="C:/Users/mpeet/OneDrive/Documents/GitHub/PIETOOLS/PIETOOLS"; REC="$ROOT/cleaning/private/settings_1116/nd_settings_1130"
while ps -ef | grep -v grep | grep -qE "batch_chain1?[0-9]*.sh"; do sleep 30; done
cd "$ROOT/testing_codes/private/executives/tests" || exit 1
echo "$(date) test_executives(false) after the H2-norm revert (gain Q and Qd direct)" > "$REC/test_executives_1201c_stdout.log"
"/c/Program Files/MATLAB/R2025b/bin/matlab.exe" -batch "run('$ROOT/pietools_path_update.m'); diary('$REC/test_executives_1201c_diary.log'); test_executives(false); diary off" >> "$REC/test_executives_1201c_stdout.log" 2>&1
echo "$(date) suite done" >> "$REC/test_executives_1201c_stdout.log"
