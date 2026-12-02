#!/bin/bash
# batch_chain.sh: the wave twins in the direct ('Q') form, one MATLAB at a time (20 GB cap):
# 2-D tiers and take-away variants, 1-D the same plus 'P' as the control, then the gains
REC="C:/Users/mpeet/OneDrive/Documents/GitHub/PIETOOLS/PIETOOLS/cleaning/private/settings_1116/nd_settings_1130"
cd "$REC" || exit 1
echo "batch_chain start $(date)" >> batch.log
for L in wav2_stabQ_light_h2 wav2_stabQ_stripped wav2_stabQ_stripped_h2 wav2_stabQ_light_capm1 wav2_stabQ_light_h2+capm1 wav2_stabQ_light_fnone wav2_stabQ_light_h2+fnone wav2_stabQ_light_capm1+fnone wav2_stabQ_light_h2+capm1+fnone wav2_stabQ_light_h2+capm2 wav2_stabQ_light_h2+dD0+degQ011 wav2_stabQ_light_dD0 wav2_stabQ_light_degQ011 wav2_stabQ_heavy_h2 \
         wav1_stabQ_stripped wav1_stabQ_heavy wav1_stabQ_light_h2 wav1_stabQ_stripped_h2 wav1_stabQ_light_capm1 wav1_stabQ_light_fnone wav1_stabQ_light_capm1+fnone wav1_stabQ_light_h2+capm1 wav1_stabQ_light_h2+fnone wav1_stabQ_light_h2+capm1+fnone wav1_stabQ_light_h2+capm2 wav1_stabQ_light_dD0 wav1_stabQ_light_degQ011 wav1_stabP_light wav1_stabP_heavy wav1_stabP_light_h2 \
         wav1_hinfQ_light wav1_hinfQ_light_h2 wav1_hinfQ_stripped wav1_hinfQ_heavy wav1_hinfP_light wav2_hinfQ_light wav2_hinfQ_light_h2 wav2_hinfQ_light_capm1 wav2_hinfQ_light_fnone wav2_hinfQ_light_h2+capm1+fnone; do
  echo "== $L $(date +%H:%M:%S)" >> batch.log
  bash "$REC/run_study.sh" "$L" 1500 20 >> batch.log 2>&1
done
echo "batch_chain end $(date)" >> batch.log
