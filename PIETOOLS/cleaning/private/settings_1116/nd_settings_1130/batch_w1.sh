#!/bin/bash
# batch_w1.sh: the 1-D twin of the wave (wav1): tiers and the take-away variants
REC="C:/Users/mpeet/OneDrive/Documents/GitHub/PIETOOLS/PIETOOLS/cleaning/private/settings_1116/nd_settings_1130"
cd "$REC" || exit 1
echo "batch_w1 start $(date)" >> batch.log
for L in wav1_stabP_stripped wav1_stabP_light wav1_stabP_heavy wav1_stabQ_light wav1_stabP_stripped_capm1 wav1_stabP_stripped_capm2 wav1_stabP_stripped_dwf0 wav1_stabP_stripped_fnone wav1_stabP_stripped_dD0 wav1_stabP_light_dD0 wav1_stabP_light_capm1 wav1_stabP_stripped_capm1+len3 wav1_stabP_stripped_capm1+a2 wav1_stabP_stripped_capm1+c1+pall wav1_stabP_stripped_capm1+dD2; do
  echo "== $L $(date +%H:%M:%S)" >> batch.log
  bash "$REC/run_study.sh" "$L" 1500 20 >> batch.log 2>&1
done
echo "batch_w1 end $(date)" >> batch.log
