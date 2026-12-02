#!/bin/bash
# batch_chain10.sh: the estimator and controller LPIs (coercive storage) on the wave twins (after chain 9 and the suite)
REC="C:/Users/mpeet/OneDrive/Documents/GitHub/PIETOOLS/PIETOOLS/cleaning/private/settings_1116/nd_settings_1130"
cd "$REC" || exit 1
while ps -ef | grep -v grep | grep -qE "batch_chain[23456789]?.sh|batch_suite.sh"; do sleep 30; done
echo "batch_chain10 start $(date)" >> batch.log
for L in wav1_hest_light_obs wav2_hest_light_obs wav1_hest_light_obs+h2 wav1_hctrl_light_ctl wav2_hctrl_light_ctl wav1_hctrl_light_ctl+h2; do
  echo "== $L $(date +%H:%M:%S)" >> batch.log
  bash "$REC/run_study.sh" "$L" 1200 20 >> batch.log 2>&1
done
echo "batch_chain10 end $(date)" >> batch.log
