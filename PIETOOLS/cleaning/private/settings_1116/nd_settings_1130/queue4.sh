#!/bin/bash
# queue4.sh: after the acceptance run, reruns the pass-3 cases that failed
# while the light tier file was broken (08:37-08:46): the 3-D estimator at
# stripped and light on the workstation.
REC="C:/Users/mpeet/OneDrive/Documents/GitHub/PIETOOLS/PIETOOLS/cleaning/private/settings_1116/nd_settings_1130"
SLOTS="C:/Users/mpeet/AppData/Local/Temp/claude/363c499c6332a503/af90e0a1-bcff-4e8d-9a24-9aa4c52491cc/scratchpad/matlab_slots"
cd "$REC" || exit 1
echo "queue4 start $(date)" >> batch.log
until grep -q "queue_final end" batch.log; do sleep 30; done
while ls "$SLOTS"/af90_*.lock >/dev/null 2>&1; do sleep 20; done
echo "batch4 start $(date)" >> batch.log
for L in ex75_hest_stripped ex75_hest_light; do
  echo "== $L $(date '+%H:%M:%S')" >> batch.log
  bash "$REC/run_study.sh" "$L" 3600 52 >> batch.log 2>&1
done
echo "batch4 end $(date)" >> batch.log
