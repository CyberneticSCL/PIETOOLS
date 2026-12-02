#!/bin/bash
# batch_q1.sh: the 1-D twin of the wave: the direct ('Q') form at every tier and take-away variant; 'P' as the control
REC="C:/Users/mpeet/OneDrive/Documents/GitHub/PIETOOLS/PIETOOLS/cleaning/private/settings_1116/nd_settings_1130"
cd "$REC" || exit 1
echo "batch_q1 start $(date)" >> batch.log
for L in wav1_stabQ_light wav1_stabQ_stripped wav1_stabQ_heavy wav1_stabQ_light_h2 wav1_stabQ_stripped_h2 wav1_stabQ_light_capm1 wav1_stabQ_light_fnone wav1_stabQ_light_capm1+fnone wav1_stabQ_light_h2+capm1 wav1_stabQ_light_h2+fnone wav1_stabQ_light_h2+capm1+fnone wav1_stabQ_light_h2+capm2 wav1_stabQ_light_dD0 wav1_stabQ_light_degQ011 wav1_stabP_light wav1_stabP_heavy wav1_stabP_light_h2; do
  echo "== $L $(date +%H:%M:%S)" >> batch.log
  bash "$REC/run_study.sh" "$L" 900 20 >> batch.log 2>&1
done
echo "batch_q1 end $(date)" >> batch.log
