#!/bin/bash
# batch_chain14.sh: verify the H2 trace-space error (h2check), then test_executives (after chain 13)
ROOT="C:/Users/mpeet/OneDrive/Documents/GitHub/PIETOOLS/PIETOOLS"; REC="$ROOT/cleaning/private/settings_1116/nd_settings_1130"
cd "$REC" || exit 1
while ps -ef | grep -v grep | grep -q "batch_chain13.sh"; do sleep 20; done
echo "batch_chain14 start $(date)" >> batch.log
"/c/Program Files/MATLAB/R2025b/bin/matlab.exe" -batch "run('$ROOT/pietools_path_update.m'); cd('$REC/h2probe'); diary('h2check_diary.log'); h2check('h2check.csv'); diary off" > h2probe/h2check_stdout.log 2>&1
echo "== h2check done $(date +%H:%M:%S)" >> batch.log
cd "$ROOT/testing_codes/private/executives/tests" || exit 1
echo "$(date) test_executives(false) after the H2 trace-space error" > "$REC/test_executives_1201d_stdout.log"
"/c/Program Files/MATLAB/R2025b/bin/matlab.exe" -batch "run('$ROOT/pietools_path_update.m'); diary('$REC/test_executives_1201d_diary.log'); test_executives(false); diary off" >> "$REC/test_executives_1201d_stdout.log" 2>&1
echo "$(date) suite done" >> "$REC/test_executives_1201d_stdout.log"
echo "batch_chain14 end $(date)" >> "$REC/batch.log"
