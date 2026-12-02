#!/bin/bash
# batch_chain11.sh: the direct H2 forms with the base raise dw_Q kept, on the twins (accuracy against the former form's 1-D value) (after chain 10)
REC="C:/Users/mpeet/OneDrive/Documents/GitHub/PIETOOLS/PIETOOLS/cleaning/private/settings_1116/nd_settings_1130"
cd "$REC" || exit 1
while ps -ef | grep -v grep | grep -qE "batch_chain([2-9]|10)?.sh|batch_suite.sh"; do sleep 30; done
echo "batch_chain11 start $(date)" >> batch.log
for L in wav1_h2ndw_light wav1_h2ncdw_light wav2_h2ndw_light wav2_h2ncdw_light wav1_h2n_heavy wav1_h2n_light_degQ2; do
  echo "== $L $(date +%H:%M:%S)" >> batch.log
  bash "$REC/run_study.sh" "$L" 1200 20 >> batch.log 2>&1
done
echo "batch_chain11 end $(date)" >> batch.log
