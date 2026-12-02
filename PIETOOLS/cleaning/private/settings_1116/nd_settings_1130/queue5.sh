#!/bin/bash
REC="C:/Users/mpeet/OneDrive/Documents/GitHub/PIETOOLS/PIETOOLS/cleaning/private/settings_1116/nd_settings_1130"
SCR="C:/Users/mpeet/AppData/Local/Temp/claude/363c499c6332a503/af90e0a1-bcff-4e8d-9a24-9aa4c52491cc/scratchpad/poscopvar4d"
SLOTS="C:/Users/mpeet/AppData/Local/Temp/claude/363c499c6332a503/af90e0a1-bcff-4e8d-9a24-9aa4c52491cc/scratchpad/matlab_slots"
cd "$REC" || exit 1
echo "queue5 start $(date)" >> batch.log
until grep -q "batch4 end" batch.log; do sleep 30; done
while ls "$SLOTS"/af90_*.lock >/dev/null 2>&1; do sleep 20; done
echo "queue5: slot free $(date)" >> batch.log
bash "$SCR/run_probe.sh" probe_lib lib 7200 55 99 >> batch.log 2>&1
cp "$SCR/lib_diary.log" "$REC/lib_diary.log" 2>/dev/null
grep -E "^\(ii\)" "$REC/lib_diary.log" >> batch.log
echo "queue5 end $(date)" >> batch.log
