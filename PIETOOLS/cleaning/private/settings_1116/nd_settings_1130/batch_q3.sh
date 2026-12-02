#!/bin/bash
# batch_q3.sh: the H-infinity gain of the wave twins in the direct ('Q') form (after batch_q1 ends)
REC="C:/Users/mpeet/OneDrive/Documents/GitHub/PIETOOLS/PIETOOLS/cleaning/private/settings_1116/nd_settings_1130"
cd "$REC" || exit 1
while ps -ef | grep -v grep | grep -q "batch_q1.sh"; do sleep 30; done
echo "batch_q3 start $(date)" >> batch.log
for L in wav1_hinfQ_light wav1_hinfQ_light_h2 wav1_hinfQ_stripped wav1_hinfQ_heavy wav1_hinfP_light wav2_hinfQ_light wav2_hinfQ_light_h2 wav2_hinfQ_light_capm1 wav2_hinfQ_light_fnone wav2_hinfQ_light_h2+capm1+fnone; do
  echo "== $L $(date +%H:%M:%S)" >> batch.log
  bash "$REC/run_study.sh" "$L" 1500 20 >> batch.log 2>&1
done
echo "batch_q3 end $(date)" >> batch.log
