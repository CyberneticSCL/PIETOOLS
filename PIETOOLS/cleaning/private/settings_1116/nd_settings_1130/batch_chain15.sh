#!/bin/bash
# batch_chain15.sh: the 1-D damped wave in characteristic variables: stability in both forms, the gain in both forms, the estimator, the controller (after chain 14)
REC="C:/Users/mpeet/OneDrive/Documents/GitHub/PIETOOLS/PIETOOLS/cleaning/private/settings_1116/nd_settings_1130"
cd "$REC" || exit 1
true
echo "batch_chain15 start $(date)" >> batch.log
for L in wav1r_stabP_light wav1r_stabQ_light wav1r_hinfP_light wav1r_hinfQ_light wav1r_hest_light_obs wav1r_hctrl_light_ctl wav1r_stabP_light_a00 wav1r_hest_heavy_obs wav1r_hctrl_heavy_ctl; do
  echo "== $L $(date +%H:%M:%S)" >> batch.log
  bash "$REC/run_study.sh" "$L" 900 20 >> batch.log 2>&1
done
echo "batch_chain15 end $(date)" >> batch.log
