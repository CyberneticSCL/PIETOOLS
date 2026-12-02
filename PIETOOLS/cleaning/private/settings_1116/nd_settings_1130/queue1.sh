#!/bin/bash
# queue1.sh: waits for the running probe (slot lock af90_*) to finish, then
# runs probe_guard4 and batch1 one after the other on the one MATLAB slot.
SCR="C:/Users/mpeet/AppData/Local/Temp/claude/363c499c6332a503/af90e0a1-bcff-4e8d-9a24-9aa4c52491cc/scratchpad/poscopvar4d"
SLOTS="C:/Users/mpeet/AppData/Local/Temp/claude/363c499c6332a503/af90e0a1-bcff-4e8d-9a24-9aa4c52491cc/scratchpad/matlab_slots"
REC="C:/Users/mpeet/OneDrive/Documents/GitHub/PIETOOLS/PIETOOLS/cleaning/private/settings_1116/nd_settings_1130"
cd "$REC" || exit 1
echo "queue1 start $(date)" >> batch.log
while ls "$SLOTS"/af90_*.lock >/dev/null 2>&1; do sleep 20; done
echo "queue1: slot free $(date)" >> batch.log
bash "$SCR/run_probe.sh" probe_guard4 guard4 1500 24 99 >> batch.log 2>&1
grep -E "^\((i|ii)\)" "$SCR/guard4_diary.log" >> batch.log
bash "$REC/batch1.sh"
echo "queue1 end $(date)" >> batch.log
