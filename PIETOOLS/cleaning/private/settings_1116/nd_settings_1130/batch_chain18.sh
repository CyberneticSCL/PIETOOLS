#!/bin/bash
# batch_chain18.sh: the direct-form estimator prototype on the wave twins (after chain 17)
REC="C:/Users/mpeet/OneDrive/Documents/GitHub/PIETOOLS/PIETOOLS/cleaning/private/settings_1116/nd_settings_1130"
cd "$REC" || exit 1
while ps -ef | grep -v grep | grep -q "batch_chain17.sh"; do sleep 20; done
echo "batch_chain18 start $(date)" >> batch.log
for L in wav1_hestDQ_light_obs wav1r_hestDQ_light_obs wav1_hestDQ_light_obs+h2 wav2_hestDQ_light_obs wav2_hestDQ_light_obs+h2; do
  echo "== $L $(date +%H:%M:%S)" >> batch.log
  bash "$REC/run_study.sh" "$L" 1500 20 >> batch.log 2>&1
done
echo "batch_chain18 end $(date)" >> batch.log
