#!/bin/bash
# queue_final.sh: waits for pass 3 to end, then runs probe_final (the executive
# test with the 3-D checks, and libcheck on the 3-D library examples) on the
# workstation slot under the runner's watchdog (7200 s, 55 GB).
REC="C:/Users/mpeet/OneDrive/Documents/GitHub/PIETOOLS/PIETOOLS/cleaning/private/settings_1116/nd_settings_1130"
SCR="C:/Users/mpeet/AppData/Local/Temp/claude/363c499c6332a503/af90e0a1-bcff-4e8d-9a24-9aa4c52491cc/scratchpad/poscopvar4d"
SLOTS="C:/Users/mpeet/AppData/Local/Temp/claude/363c499c6332a503/af90e0a1-bcff-4e8d-9a24-9aa4c52491cc/scratchpad/matlab_slots"
cd "$REC" || exit 1
echo "queue_final start $(date)" >> batch.log
until grep -q "batch3 end" batch.log; do sleep 30; done
while ls "$SLOTS"/af90_*.lock >/dev/null 2>&1; do sleep 20; done
echo "queue_final: slot free $(date)" >> batch.log
cp "$REC/probe_final.m" "$SCR/probe_final.m"
bash "$SCR/run_probe.sh" probe_final final 7200 55 99 >> batch.log 2>&1
cp "$SCR/final_diary.log" "$REC/final_diary.log" 2>/dev/null
grep -E "^\((i|ii)\)|checks passed|^--- " "$REC/final_diary.log" >> batch.log
echo "queue_final end $(date)" >> batch.log
