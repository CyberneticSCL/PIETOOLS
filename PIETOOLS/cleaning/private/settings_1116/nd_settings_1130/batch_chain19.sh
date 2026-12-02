#!/bin/bash
# batch_chain19.sh: the coercive and the direct-form estimators on the wave twins with y = int u_t (after chain 18)
REC="C:/Users/mpeet/OneDrive/Documents/GitHub/PIETOOLS/PIETOOLS/cleaning/private/settings_1116/nd_settings_1130"
cd "$REC" || exit 1
while ps -ef | grep -v grep | grep -q "batch_chain18.sh"; do sleep 20; done
echo "batch_chain19 start $(date)" >> batch.log
for L in wav1_hest_light_obs+yv wav1_hestDQ_light_obs+yv wav1_hest_light_obs+h2+yv wav1_hestDQ_light_obs+h2+yv wav2_hestDQ_light_obs+yv wav2_hest_light_obs+yv; do
  echo "== $L $(date +%H:%M:%S)" >> batch.log
  bash "$REC/run_study.sh" "$L" 1500 20 >> batch.log 2>&1
done
echo "batch_chain19 end $(date)" >> batch.log
