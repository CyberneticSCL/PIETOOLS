#!/bin/bash
# batch_suite.sh: test_executives(false) after the H2-norm and dual-gain edits (after the twin chains end; one MATLAB beside the plate agent's)
ROOT="C:/Users/mpeet/OneDrive/Documents/GitHub/PIETOOLS/PIETOOLS"; REC="$ROOT/cleaning/private/settings_1116/nd_settings_1130"
while ps -ef | grep -v grep | grep -qE "batch_chain[23456789]?.sh"; do sleep 30; done
cd "$ROOT/testing_codes/private/executives/tests" || exit 1
echo "$(date) test_executives(false) after the H2_norm c/o and Hinf_gain Qd edits" > "$REC/test_executives_1201b_stdout.log"
"/c/Program Files/MATLAB/R2025b/bin/matlab.exe" -batch "run('$ROOT/pietools_path_update.m'); diary('$REC/test_executives_1201b_diary.log'); test_executives(false); diary off" >> "$REC/test_executives_1201b_stdout.log" 2>&1
echo "$(date) suite done" >> "$REC/test_executives_1201b_stdout.log"
