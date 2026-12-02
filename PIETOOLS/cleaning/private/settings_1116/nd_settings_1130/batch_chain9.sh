#!/bin/bash
# batch_chain9.sh: which lever makes the 2-D direct-form gain unknown (faces vs dD) (after batch_chain8.sh ends)
REC="C:/Users/mpeet/OneDrive/Documents/GitHub/PIETOOLS/PIETOOLS/cleaning/private/settings_1116/nd_settings_1130"
cd "$REC" || exit 1
while ps -ef | grep -v grep | grep -qE "batch_chain[2345678]?.sh"; do sleep 30; done
echo "batch_chain9 start $(date)" >> batch.log
for L in wav2_hinfQ_light_dD0+tree wav2_hinfQ_light_fnone+tree wav2_hinfQ_light_dD0+degQ011+tree wav2_hinfQ_light_h2+dD0+tree wav2_hinfQ_light_cap0+f1+dD0+r1+tree; do
  echo "== $L $(date +%H:%M:%S)" >> batch.log
  bash "$REC/run_study.sh" "$L" 1500 20 >> batch.log 2>&1
done
echo "batch_chain9 end $(date)" >> batch.log
