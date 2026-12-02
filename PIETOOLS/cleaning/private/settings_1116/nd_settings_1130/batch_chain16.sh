#!/bin/bash
# batch_chain16.sh: the H2 trace-space check (after chain 15)
ROOT="C:/Users/mpeet/OneDrive/Documents/GitHub/PIETOOLS/PIETOOLS"; REC="$ROOT/cleaning/private/settings_1116/nd_settings_1130"
cd "$REC" || exit 1
while ps -ef | grep -v grep | grep -q "batch_chain15.sh"; do sleep 20; done
"/c/Program Files/MATLAB/R2025b/bin/matlab.exe" -batch "run('$ROOT/pietools_path_update.m'); cd('$REC/h2probe'); diary('h2check_diary.log'); h2check('h2check.csv'); diary off" > h2probe/h2check_stdout.log 2>&1
echo "== h2check done $(date +%H:%M:%S)" >> batch.log
