#!/bin/bash
# batch_chain17.sh: the controller on the characteristic-variable wave with the weighted disturbance (after chain 15)
REC="C:/Users/mpeet/OneDrive/Documents/GitHub/PIETOOLS/PIETOOLS/cleaning/private/settings_1116/nd_settings_1130"
cd "$REC" || exit 1
while ps -ef | grep -v grep | grep -q "batch_chain15.sh"; do sleep 20; done
echo "batch_chain17 start $(date)" >> batch.log
for L in wav1r_hctrl_light_ctl+wt wav1r_hctrl_heavy_ctl+wt wav1r_hinfP_light_ctl+wt; do
  echo "== $L $(date +%H:%M:%S)" >> batch.log
  bash "$REC/run_study.sh" "$L" 900 20 >> batch.log 2>&1
done
echo "batch_chain17 end $(date)" >> batch.log
